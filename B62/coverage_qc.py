"""Sample-level evidence grades, not probabilities or clinical thresholds."""
from functools import lru_cache
import numpy as np
NA='NA'
FIELDS=['species','sample','model','ST','prob','relative_abundance','sample_flag','confidence','status','breadth','covered_sites','target_sites','covered_loci','locus_breadths','mean_depth','equivalent_STs','reference_equivalent_STs','tie_source','resolved_ST','resolved_relative_abundance','sample_confidence','confidence_reason','input_status']
def empty(sp,key,mid,status,reason,metrics=None,source='NA'):
 r=dict.fromkeys(FIELDS,NA)
 r.update(species=sp,sample=key,model=mid,sample_flag=reason,confidence='unavailable',sample_confidence='unavailable',status=status,confidence_reason=reason,input_status=source)
 if metrics:r.update(metrics)
 return [r]
@lru_cache(None)
def coordinates(sp):
 from b62 import db
 data=db(sp)
 u,first,inv=np.unique([v.rsplit('_',1)[0] for v in data['col']],return_index=True,return_inverse=True)
 loci=[]
 for x in u:
  chrom,pos=x.rsplit('_',1)
  js=[j for j,(c,a,z) in enumerate(data['regions']) if c==chrom and a<=int(pos)<=z]
  if len(js)!=1:raise ValueError('Invalid locus metadata')
  loci.append(js[0])
 return first,inv,np.array(loci)
def coverage(sp,n):
 first,inv,g=coordinates(sp)
 if n.ndim!=1 or len(n)!=len(inv) or not np.isfinite(n).all() or (n<0).any():raise ValueError('Invalid depth vector')
 v=n[first]
 if not np.array_equal(v[inv],n):raise ValueError('Inconsistent depth within coordinate')
 size=int(g.max())+1
 covered=v>0;frac=np.bincount(g[covered],minlength=size)/np.bincount(g,minlength=size)
 return dict(breadth=float(covered.mean()),covered_sites=int(covered.sum()),target_sites=len(v),covered_loci=int((frac>0).sum()),locus_breadths=','.join('%.6f'%x for x in frac),mean_depth=float(v.mean()))
def equivalence(data,n,ids):
 """Count exact ties over observed columns in the full reference, including the query."""
 X=data['X'];sel=X[[data['index'][i] for i in ids]].toarray()
 obs=(n>0).astype(float)
 # Hamming distance = |a| + |b| - 2*a.b on observed binary columns.
 dots=X.dot((obs*(1.-2.*sel)).T)+(sel@obs)[None,:]
 return (dots==0).sum(axis=0).astype(int)
def grade(sp,key,mid,data,n,raw,source):
 """Preserve original conditional predictions and provide separate, conservative full-sample calls."""
 info=coverage(sp,n)
 if not info['covered_sites']:return empty(sp,key,mid,'no_coverage','no_coverage',info,source)
 if not raw:return empty(sp,key,mid,'no_call','empty_candidates',info,source)
 ids=[r['ST'] for r in raw]
 ties=equivalence(data,n,ids)
 ref=ties if (n>0).all() else equivalence(data,np.ones_like(n),ids)
 if np.any(ties<ref) or np.min(ref)<1:raise ArithmeticError('Reference projection mismatch')
 flags=set(raw[0]['sample_flag'].split('+'))-{'ok'}
 breadth=info['breadth'];loci=info['covered_loci'];depth=info['mean_depth']
 severity=['high','moderate','low','unresolved']
 coverage_bin=round(breadth,3)
 context=[]
 if loci<len(data['regions']):context.append('missing_locus')
 if coverage_bin<.90:context.append('breadth_below_90pct')
 if depth<10:context.append('mean_depth_below_10')
 if source=='missing_S02':context.append('missing_S02')
 if source=='partial_masked_coordinate':context.append('masked_coordinate')
 out=[]
 for i,r in enumerate(raw):
  row=dict(r,**info)
  reasons=context+sorted(flags)
  if r['prob']<.5:reasons.append('weak_score')
  intrinsic=ref[i]>1;added=ties[i]>ref[i]
  ts='both' if intrinsic and added else 'reference' if intrinsic else 'coverage' if added else 'none'
  if intrinsic:reasons.append('reference_tie')
  if added:reasons.append('coverage_tie')
  if ties[i]>1 or 'nonunique' in flags or 'fit_check' in flags:conf='unresolved'
  elif coverage_bin<.50 or loci<len(data['regions']) or 'near_zero' in flags:conf='low'
  elif reasons:conf='moderate'
  else:conf='high'
  row.update(confidence=conf,equivalent_STs=int(ties[i]),reference_equivalent_STs=int(ref[i]),tie_source=ts,confidence_reason='+'.join(reasons) or 'criteria_met',input_status=source)
  out.append(row)
 worst=max((r['confidence'] for r in out),key=severity.index)
 status={'unresolved':'ambiguous','low':'partial'}.get(worst,'estimated')
 for r in out:
  r.update(status=status,sample_confidence=worst,resolved_ST=r['ST'] if status=='estimated' else NA,resolved_relative_abundance=r['relative_abundance'] if status=='estimated' else NA)
 return [{k:r[k] for k in FIELDS} for r in out]

