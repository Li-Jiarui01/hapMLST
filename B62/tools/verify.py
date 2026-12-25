import os,sys,json,csv,collections
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np, joblib
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import b62
front=Path(os.getenv('FRONT',Path.home()/'hapMLST_FrontEval_20261217.QzA04Y'))
ref=root.parent/'reference'
gold=collections.defaultdict(dict)
for r in csv.DictReader(open(ref/'holdout_B_ST.tsv'),delimiter='\t'):
 gold[r['species'],r['sample']][r['ST']]=float(r['abundance'])
truth={(r[0],r[1]):r[4] for r in map(json.loads,open(ref/'holdout.jsonl'))}
manifest=b62.readjson(root/'manifest.json')
rec=[];maxerr=0; maxprob=0
for sp in b62.SPEC:
 A=np.load(front/(sp+'_obs.npz'));N=A['N'];B=A['B'];idx={str(k):i for i,k in enumerate(A['keys'])}
 models={}
 for scope in ['locked','full']:
  for m in ['general','weighted']:
   obj=b62.model(scope,sp,m);name=obj['meta']['id']
   p=root/'models'/(name+'.joblib'); b62.check(p,manifest['models'][name]['joblib_sha256'])
   models[scope,m]=joblib.load(p)
 ex=0
 for line,jline in zip(open(front/(sp+'.expanded')),open(front/(sp+'.joint'))):
  k,ids,fs=json.loads(line);q=(sp,k)
  if q not in gold:continue
  jk,jf=json.loads(jline);assert k==jk
  x=np.column_stack((fs,jf));i=idx[k];n=N[i];b=B[i]
  if sp=='ecoli' and ex==0 and len(gold[q])>1:
   np.savez_compressed(root/'example'/'ecoli.npz',species=sp,sample=k,schema='expanded37_joint25',ids=ids,x=x,n=n,b=b)
   ex=1
  for scope,m in models:
   if scope=='full' and i%20!=0:continue
   obj=b62.model(scope,sp,m)
   p=models[scope,m].predict_proba(x)[:,1];pj=b62.probabilities(x,obj)
   delta=float(np.max(np.abs(p-pj)));maxprob=max(maxprob,delta)
   assert delta<1e-12 and np.array_equal(b62.select(p),b62.select(pj))
   rows=b62._predict_raw(sp,k,ids,x,n,b,scope=scope,mode=m)
   out={row['ST']:row['relative_abundance'] for row in rows}
   assert abs(sum(out.values())-1)<1.e-8 and set(out)=={ids[j] for j in b62.select(p)}
   if scope=='full':continue
   if m=='general':
    assert set(gold[q])==set(out),q
    maxerr=max(maxerr,max(abs(out[t]-gold[q][t]) for t in out))
   t=truth[q];ss=sum(t.values())
   f1=2*len(set(t)&set(out))/(len(t)+len(out));tv=sum(abs(t.get(z,0)/ss-out.get(z,0)) for z in set(t)|set(out))*.5
   rec.append((sp,m,f1,tv,int(set(t)==set(out) and tv<=.050000001)))
 print(sp,len(rec),maxerr,maxprob,flush=True)
assert len(gold)==1080 and len(rec)==2160 and maxerr<1e-8
with open(root/'validation/holdout_check.tsv','w') as out:
 print('species','mode','n','mean_F1','mean_TV','joint05_count',sep='\t',file=out)
 for sp in list(b62.SPEC)+['all']:
  for m in ('general','weighted'):
   a=np.array([r[2:] for r in rec if (sp=='all' or sp==r[0]) and r[1]==m])
   print(sp,m,len(a),*a.mean(axis=0)[:2],int(a[:,2].sum()),sep='\t',file=out)
print('PASS locked/general',len(gold),'maximum_abundance_delta',maxerr,'maximum_score_delta',maxprob)

