import os,sys,json,collections
from pathlib import Path
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import b62
arch=Path(os.getenv('F3_ARCHIVE','/datapool/bioinfo/lijr/project/20190514_MLST/result2612'))
front=Path(os.getenv('FRONT',Path.home()/'hapMLST_FrontEval_20261217.QzA04Y'))
gold={(r[0],r[1]):r[8] for r in map(json.loads,open(root.parent/'reference/holdout.jsonl'))}
for sp in b62.SPEC:
 def folder(k):
  d=arch/'04_raw_results'/sp/('hapMLST_achtman_tuned' if sp=='ecoli' else 'hapMLST_v3_res')/('hapMLST_out_'+k)
  if sp=='ecoli' and not (d/(k+'.run.log')).exists():
   d=arch/'08_archive/ecoli/tune/hapMLST_grid'/('hapMLST_out_'+k+'__mc50_ab0.08_lf0.05')
  return d
 count=0;match=0;err=0
 for line,jline in zip(open(front/(sp+'.expanded')),open(front/(sp+'.joint'))):
  k,ids,x=json.loads(line)
  if (sp,k) not in gold or not k.endswith('_rep1'): continue
  src=folder(k)
  if not list((src/'tmp').glob('s02_*.first.res')):continue
  _,names,f,n,b=b62.from_dir(src,sp)
  assert ids==names,(sp,k,len(ids),len(names))
  err=max(err,np.max(abs(f-np.column_stack((x,json.loads(jline)[1])))))
  rows=b62._predict_raw(sp,k,names,f,n,b,scope='locked',mode='general')
  match+=int(sorted(r['ST'] for r in rows)==gold[sp,k])
  for mode in ['general','weighted']:
   res=b62._predict_raw(sp,k,names,f,n,b,scope='full',mode=mode)
   assert abs(sum(r['relative_abundance'] for r in res)-1)<1e-8
  count+=1
  if count==5:break
 print(sp,'dirs',count,'calls_match',match,'max_feature_diff',err,flush=True)
 assert count==5 and count==match
print('PASS')

