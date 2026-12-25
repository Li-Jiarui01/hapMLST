"""Extract single-molecule observations. Coordinates in the scheme are 1-based inclusive."""
import os, time, csv, sys, json, hashlib
from pathlib import Path
from functools import lru_cache
import numpy as np
import pysam, b62
from coverage_qc import coordinates
ROOT=Path(__file__).resolve().parent
@lru_cache(None)
def layout(sp,dbroot):
    d=b62.db(sp)
    ref=Path(dbroot)/d['code']
    pinned=json.loads((ROOT/'assets/readlink_layout.json').read_text()).get(sp)
    if pinned:
        for name,expected in pinned.items():
            b62.check(ref/name,expected)
    first,inv,loc=coordinates(sp)
    direction={}
    for line in (ref/'gene_directions.tsv').read_text().splitlines()[1:]:
        if not line.strip():continue
        ch,l,r,s=line.split()
        key=ch,int(l),int(r)
        if s not in ('forward','reverse') or key in direction or int(l)<1:
            raise ValueError('Invalid or duplicate reference interval')
        direction[key]=s
    if set(direction)!=set(map(tuple,d['regions'])):
        raise ValueError('Reference intervals do not match the scheme')
    at=[{} for _ in d['regions']]
    bases=[]
    for col,i in zip(d['col'],inv):
        ch,p,alt=col.rsplit('_',2)
        if alt not in ('A','C','G','T'):raise ValueError('Invalid alternate base')
        bases.append(' ACGT'.index(alt))
        at[loc[i]][int(p)-1]=int(i)
    return [(ch,l-1,r,direction[ch,l,r],at[j]) for j,(ch,l,r) in enumerate(d['regions'])],np.array(bases,'u1')
def fragments(path,sp,dbroot):
    loci,bases=layout(sp,dbroot)
    first,inv,loc=coordinates(sp)
    fi=[];pos=[];val=[];nf=0;merged=0;conflicts=0
    with pysam.AlignmentFile(str(path),'rb',require_index=True) as bam:
        lengths=dict(zip(bam.references,bam.lengths))
        for chrom,left,right,orient,targets in loci:
            if lengths.get(chrom,0)<right:
                raise ValueError('BAM reference missing or too short: '+chrom)
            parts={}
            code=' ACGT' if orient=='forward' else ' TGCA'
            for j,a in enumerate(bam.fetch(chrom,left,right)):
                if a.flag & 0xf04 or a.mapping_quality<20:continue
                seq=a.query_sequence
                qual=a.query_qualities
                if not seq:continue
                # Only concordant primary mates within one locus can share a key.
                key=(a.get_tag('RG') if a.has_tag('RG') else '',a.query_name,
                     min(a.reference_start,a.next_reference_start),max(a.reference_start,a.next_reference_start)) if a.is_proper_pair and a.next_reference_id==a.reference_id else j
                calls=parts.setdefault(key,{})
                for q,r in a.get_aligned_pairs(matches_only=True):
                    if r not in targets or (qual is not None and qual[q]<13):continue
                    base=code.find(seq[q])
                    if base<1:continue
                    coord=targets[r]
                    if coord in calls:
                        merged+=1
                        if calls[coord]!=base:
                            calls[coord]=0
                            conflicts+=1
                    else:calls[coord]=base
            for calls in parts.values():
                pairs=[(s,v) for s,v in calls.items() if v]
                if not pairs:continue
                fi.extend([nf]*len(pairs));nf+=1
                pos.extend(i for i,v in pairs);val.extend(v for i,v in pairs)
    return np.array(fi,'i4'),np.array(pos,'i4'),np.array(val,'u1'),merged,conflicts
def counts(sp,dbroot,f):
    _,bases=layout(sp,dbroot)
    first,inv,_=coordinates(sp)
    i,s,v=f[:3]
    n=np.bincount(s,minlength=len(first))[inv]
    b=np.bincount(s*5+v,minlength=len(first)*5)[inv*5+bases]
    return n,np.where(b62.db(sp)['flip'],n-b,b)
def initial(sp,n,b):
    # Symmetric 5% and two-observation filter applied before the B62 expansion.
    if not n.all():return []
    d=b62.db(sp)
    freq=np.divide(b,n)
    lo=(n>2)&((freq<.05)|(b<2))
    hi=(n>2)&((freq>.95)|(n-b<2))
    against=d['X'].dot(lo.astype(float)-hi.astype(float))+hi.sum()
    a=against.min()
    limit=min(10,a+int((against==a).sum()<5))
    idx=np.flatnonzero(against<=limit)
    cap=50 if sp=='ecoli' else 200
    return [d['labels'][j] for j in idx[np.argsort(against[idx],kind='stable')[:cap]]]

