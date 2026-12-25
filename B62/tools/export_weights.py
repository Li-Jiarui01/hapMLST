"""Export pinned architecture B from the original simulation caches, not raw reads."""
import os
for x in ('OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[x]='1'
import numpy as np, joblib, sklearn, sys, json, hashlib, csv, collections
from pathlib import Path
from sklearn.ensemble import HistGradientBoostingClassifier
ROOT=Path(__file__).resolve().parents[1]
REPO=ROOT.parent
FR=Path(os.getenv('FRONT',Path.home()/'hapMLST_FrontEval_20261217.QzA04Y'))
PRE=Path(os.getenv('F3_PILOT',Path.home()/'hapmlst_F3_eval_20261217.Dw3ZBc'))
SPEC=['ecoli','kpn','efae','sau']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for line in (REPO/'reference/inputs.sha256').read_text().splitlines():
 h,old=line.split(); name=Path(old).name
 f=(PRE if name in ['features.jsonl','decisions.jsonl','alt.jsonl'] else FR)/name
 if sha(f)!=h:raise ValueError('Input mismatch '+str(f))
def read(f):
 with f.open() as r:
  for line in r:yield json.loads(line)
truth={};depth={};features={};names={}
for sp,k,_,(d,_),t,*_ in read(PRE/'features.jsonl'):
 truth[sp,k]=t;depth[sp,k]=d
for sp in SPEC:
 for k,ids,xx in read(FR/(sp+'.expanded')):
  names[sp,k]=ids;features[sp,k]=np.asarray(xx,float)
 for k,z in read(FR/(sp+'.joint')):
  x=features[sp,k]
  assert x.shape==(len(z),37) and len(z[0])==25
  features[sp,k]=np.column_stack((x,z))
qs=sorted(truth)
assert len(qs)==2259 and all(features[q].shape[1]==62 and np.isfinite(features[q]).all() for q in qs)
def group(q):return q[0],tuple(sorted(truth[q]))
test=[q for q in qs if depth[q] in (20,100)]
held=set(map(group,test))
train=[q for q in qs if group(q) not in held]
assert len(train)==1151 and len(test)==1080
ref={(sp,k):b for sp,k,d,m,t,p,ss,a,b,status in read(REPO/'reference/holdout.jsonl')}
assert set(ref)==set(test)
def select(p,ids):
 o=np.argsort(-p,kind='stable');z=p[o]
 j=1+np.argmax(2*np.cumsum(z)/(np.arange(1,len(z)+1)+z.sum()))
 return sorted(ids[i] for i in o[:j])
def portable(model,meta):
 trees=[]
 for stage in model._predictors:
  assert len(stage)==1
  t=[]
  for node in stage[0].nodes:
   if node['is_leaf']:t.append([float(node['value'])])
   else:t.append([int(node['feature_idx']),float(node['num_threshold']),int(node['left']),int(node['right'])])
  trees.append(t)
 return dict(meta=meta,intercept=float(model._baseline_prediction.ravel()[0]),trees=trees)
def dump(path,data):path.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(',',':'))+'\n')
params=dict(learning_rate=.08,max_iter=65,max_leaf_nodes=9,l2_regularization=2,min_samples_leaf=25,early_stopping=False,random_state=42)
manifest=dict(version='B62-20261221',parent='21126851902b280df6691c3704aafce566e5e0cc',sklearn=sklearn.__version__,joblib=joblib.__version__,schema='expanded37_joint25',weight='2 if 0 < truth_fraction <= 0.1 else 1',params=params,models={})
with open(ROOT/'validation/training_split.tsv','w') as out:
 print('species\tsample\tdepth\tlocked_role',file=out)
 for q in qs:print(*q,depth[q],('test' if q in ref else 'excluded' if group(q) in held else 'train'),sep='\t',file=out)
for scope,base in [('locked',train),('full',qs)]:
 dest=ROOT/'models'/scope;dest.mkdir(exist_ok=True)
 for style in ['general']+SPEC:
  tr=[q for q in base if style=='general' or q[0]==style]
  cases=[q for q in test if style=='general' or q[0]==style]
  fraction=np.array([truth[q].get(i,0) for q in tr for i in names[q]])
  mat=np.vstack([features[q] for q in tr])
  h=HistGradientBoostingClassifier(**params).fit(mat,(fraction>0).astype(int),sample_weight=np.where((fraction>0)&(fraction<=.1),2.,1.))
  assert h.n_features_in_==62 and h.n_iter_==65
  mname='general' if style=='general' else 'weighted_'+style
  stem=dest/mname
  meta=dict(id=scope+'/'+mname,species='pooled' if style=='general' else style,scope=scope,n_samples=len(tr),n_rows=len(fraction),n_features=62,depths=dict(collections.Counter(str(depth[q]) for q in tr)))
  dump(stem.with_suffix('.json'),portable(h,meta))
  joblib.dump(h,str(stem.with_suffix('.joblib')),compress=3)
  reloaded=joblib.load(str(stem.with_suffix('.joblib')))
  check=np.vstack([features[q] for q in cases]);p=h.predict_proba(check)[:,1]
  assert np.array_equal(p,reloaded.predict_proba(check)[:,1])
  if scope=='locked' and style=='general':
   split=np.split(p,np.cumsum([len(names[q]) for q in cases])[:-1])
   assert all(select(z,names[q])==ref[q] for q,z in zip(cases,split))
  manifest['models'][meta['id']]=dict(meta,json_sha256=sha(stem.with_suffix('.json')),joblib_sha256=sha(stem.with_suffix('.joblib')))
  print('exported',meta,flush=True)
dump(ROOT/'manifest.json',manifest)
print('SUCCESS')

