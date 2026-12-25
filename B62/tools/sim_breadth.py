"""Paired, deterministic coverage stress test on locked numerical simulations only."""
import os
for s in ['MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[s]='1'
import sys,json,hashlib,time,csv,collections
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE))
import b62
F=Path(os.environ.get('FRONT',Path.home()/'hapMLST_FrontEval_20261217.QzA04Y'))
SCENARIOS=['native','control_no_S02','drop_one','random_95','random_75','random_50','random_25','random_10','block_50','lose_1_gene','lose_3_genes','zero']
def mapping(sp):
 data=b62.db(sp)
 coords=[x.rsplit('_',1)[0] for x in data['col']]
 uniq,first,inv=np.unique(coords,return_index=True,return_inverse=True)
 loci=np.array([next(j for j,(c,a,b) in enumerate(regions[sp]) if loc.rsplit('_',1)[0]==c and a<=int(loc.rsplit('_',1)[1])<=b) for loc in uniq])
 return first,inv,loci
regions=json.load(open(HERE/'assets/regions.json'))
def mask(sp,key,case,n):
 first,inv,loci=maps[sp]
 seed=int(hashlib.sha256(('B62-20261221|'+sp+'|'+key).encode()).hexdigest()[:8],16)
 rng=np.random.RandomState(seed)
 observed=np.flatnonzero(n[first]>0)
 keep=np.ones(len(first),bool)
 if case in ('native','as_received','control_no_S02'):pass
 elif case=='zero':keep[:]=False
 elif case=='drop_one':keep[rng.choice(observed)]=False
 elif case.startswith('random_'):
  p=int(case.split('_')[1])/100.
  keep[rng.permutation(observed)[int(round(len(observed)*p)):]]=False
 elif case=='block_50':
  for j in range(len(regions[sp])):
   r=observed[loci[observed]==j];k=len(r)//2
   a=rng.randint(len(r)-k+1);keep[r[a:a+k]]=False
 elif case.startswith('lose_'):keep[np.isin(loci,rng.permutation(len(regions[sp]))[:int(case.split('_')[1])])]=False
 else:raise ValueError(case)
 return keep[inv]
def work(item):
 sp,idx,case=item
 n,b,keys,old=src[sp]
 key=str(keys[idx]);x=n[idx];y=b[idx];ok=mask(sp,key,case,x)
 x=x*ok;y=y*ok
 base=old[idx] if case=='native' else []
 if not x.any():return [sp,key,case,[],[],[]]
 ids,feat=b62.features(sp,key,x,y,base)
 ans=[]
 for mode in ['general','weighted']:
  rows=b62._predict_raw(sp,key,ids,feat,x,y,scope='locked',mode=mode)
  ans.append([[r['ST'],r['prob'],r['relative_abundance'],r['sample_flag']] for r in rows])
 return [sp,key,case,ids,*ans]
def load():
 global maps,src
 src={};maps={};todo=[]
 frozen={(a[0],a[1]) for a in map(json.loads,open(HERE.parent/'reference/holdout.jsonl'))}
 for sp in b62.SPEC:
  z=np.load(F/(sp+'_obs.npz'));keys=z['keys']
  src[sp]=z['N'],z['B'],keys,json.load(open(F/(sp+'_base.json')))
  maps[sp]=mapping(sp)
  todo.extend((sp,i,c) for i,k in enumerate(keys) if (sp,str(k)) in frozen for c in SCENARIOS)
 assert len(todo)==1080*len(SCENARIOS)
 return todo
if __name__=='__main__':
 start=time.time();todo=load()
 jobs=int(os.environ.get('JOBS',20))
 print('start',len(todo),jobs,flush=True)
 with open(sys.argv[1],'x') as out,ProcessPoolExecutor(max_workers=jobs) as pool:
  for j,r in enumerate(pool.map(work,todo,chunksize=4),1):
   print(json.dumps(r,separators=(',',':')),file=out)
   if j%360==0:out.flush();print(j,round(time.time()-start,1),flush=True)
 print('PASS',j)

