"""Summarize paired predictions. Resample ST groups within species, keeping replicates together."""
import sys,csv
import numpy as np
from pathlib import Path
O,T=map(Path,sys.argv[1:3])
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
if (O/'auto_calls.tsv').exists():
    a,b=read(O/'auto_calls.tsv'),read(T/'auto_calls.tsv')
    assert len(a)==len(b) and len(a)>0
    assert all(all(r[k]==v for k,v in ref.items()) and r['transfer']=='trained_scheme' for r,ref in zip(a,b))
    print('PASS identical original output fields',len(a),'rows')
data=read(O/'predictions.tsv')
keys=['F1','TV','exact','joint05','minor_hit']
rng=np.random.RandomState(20261223)
rows=[];ci=[]
def summarize(panel,sp,depth,arm,z,boot):
    row=dict(panel=panel,species=sp,depth=depth,arm=arm,n=len(z),groups=len(set(r['group'] for r in z)),linked=sum(r['arm']=='linked' for r in z),minor_total=sum(int(r['minor_total']) for r in z))
    assert all(r['minor_total']==r['ref_minor_total'] for r in z)
    strata={}
    for r in z:
        cell=strata.setdefault(r['species'],{}).setdefault(r['group'],np.zeros(12))
        cell+=np.array([1,int(r['minor_total'])]+[float(r[p+k]) for p in ['ref_',''] for k in keys])
    mats=[np.array(list(v.values())) for v in strata.values()]
    x=sum(m.sum(axis=0) for m in mats)
    for i,k in enumerate(keys):
        d=x[1 if i==4 else 0]
        for name,off in [('ref_',2),('',7)]:
            row[name+k]=round(x[i+off]/d,7) if d else 'NA'
            if i>=2:row[name+k+'_n']=int(x[i+off])
        row['delta_'+k]=round((x[i+7]-x[i+2])/d,7) if d else 'NA'
    rows.append(row)
    if not boot:return
    draws=sum(rng.multinomial(len(m),np.full(len(m),1./len(m)),size=4000)@m for m in mats)
    for i,k in enumerate(keys):
        denom=draws[:,1 if i==4 else 0];ok=denom>0
        if not ok.any():continue
        lo,hi=np.percentile((draws[ok,i+7]-draws[ok,i+2])/denom[ok],[2.5,97.5])
        ci.append(dict(panel=panel,species=sp,depth=depth,arm=arm,metric=k,delta=row['delta_'+k],lo=round(lo,7),hi=round(hi,7),valid=int(ok.sum())))
for panel,N in [('cv',2259),('test',1080)]:
    s=[r for r in data if r['panel']==panel]
    assert len(s)==len(set((r['species'],r['sample']) for r in s))==N
    for sp in ['all']+sorted(set(r['species'] for r in s)):
        y=[r for r in s if sp in ['all',r['species']]]
        for depth in ['all']+sorted(set(r['depth'] for r in y),key=int):
            z=[r for r in y if depth in ('all',r['depth'])]
            summarize(panel,sp,depth,'auto',z,True)
        for arm in ['linked','fixed']:
            z=[r for r in y if r['arm']==arm]
            if z:summarize(panel,sp,'all',arm,z,False)
write(O/'summary.tsv',rows);write(O/'paired_ci.tsv',ci)
for r in ci:
    if r['species']=='all' and r['depth']=='all':print(*r.values())
