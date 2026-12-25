"""Pair within a sample, bootstrap whole truth-ST groups within species."""
from pathlib import Path
import csv,collections,numpy as np
d=Path(__file__).resolve().parents[1]/'validation/loso'
rng=np.random.RandomState(20261221)
groups=collections.defaultdict(list)
for r in csv.DictReader((d/'samples.tsv').open(),delimiter='\t'):
 for s in [r['species'],'all']+(['non_ecoli'] if r['species']!='ecoli' else []):
  for dep in ['all',r['depth']]:groups[r['protocol'],r['view'],s,dep].append(r)
fields=['F1','TV','exact','joint05','report','resolved_joint05']
def summarize(key,rows):
 a,b=[np.array([[float(r[tag+'_'+j]) for j in fields] for r in rows]) for tag in ('baseline','loso')]
 diff=b-a;z=np.c_[diff,np.ones(len(diff))]
 species=collections.defaultdict(dict)
 for r,x in zip(rows,z):
  g=species[r['species']]
  g[r['group']]=g.get(r['group'],0)+x
 total=np.zeros((2000,z.shape[1]))
 for g in species.values():
  arr=np.array(list(g.values()))
  for i in range(0,2000,100):
   idx=rng.randint(len(arr),size=(100,len(arr)))
   total[i:i+100]+=arr[idx].sum(1)
 lo,hi=np.percentile(total[:,:-1]/total[:,[-1]],[2.5,97.5],axis=0)
 result=dict(zip(['protocol','view','species','depth'],key))
 result.update(n=len(rows),groups=sum(map(len,species.values())),baseline_hits=int(sum(a[:,3])),loso_hits=int(sum(b[:,3])),gains=int(sum(diff[:,3]>0)),losses=int(sum(diff[:,3]<0)))
 for j,f in enumerate(fields):
  for name,vec in [('baseline',a.mean(0)),('loso',b.mean(0)),('delta',diff.mean(0)),('lo',lo),('hi',hi)]:
   result[f+'_'+name]=round(vec[j],8)
 return result
results=[summarize(k,v) for k,v in sorted(groups.items())]
with (d/'summary.tsv').open('w') as h:
 w=csv.DictWriter(h,fieldnames=list(results[0]),delimiter='\t',lineterminator='\n')
 w.writeheader();w.writerows(results)
print('PASS',len(results),'summaries')
