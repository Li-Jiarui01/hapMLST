"""Frozen simulation LO(S)O. No use of real samples or full-model predictions."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[name]='1'
import csv,json,hashlib,sys,collections
import numpy as np
from pathlib import Path
from sklearn.ensemble import HistGradientBoostingClassifier
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import b62
from coverage_qc import grade
ref=root.parent/'reference'
out=root/'validation/loso';out.mkdir(exist_ok=True)
front=Path(os.environ.get('FRONT',Path.home()/'hapMLST_FrontEval_20261217.QzA04Y'))
prev=Path(os.environ.get('F3_PILOT',Path.home()/'hapmlst_F3_eval_20261217.Dw3ZBc'))
def table(name,rows):
 with (out/name).open('w',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def tsv(p):return csv.DictReader(p.open(),delimiter='\t')
def read(f):return map(json.loads,f.open())
def group(q):return q[0]+'_'+'_'.join(sorted(truth[q]))
def inputs():
 for line in (ref/'inputs.sha256').read_text().splitlines():
  h,old=line.split();name=Path(old).name
  f=(prev if name in ['features.jsonl','decisions.jsonl','alt.jsonl'] else front)/name
  assert hashlib.sha256(f.read_bytes()).hexdigest()==h
 for sp,k,d,design,t,_,_,_,gold,_ in read(ref/'cv.jsonl'):
  q=sp,k;truth[q]=t;depth[q]=d;original[q]=set(gold)
 for sp,k,_,(d,_),t,*_ in read(prev/'features.jsonl'):
  assert t==truth[sp,k] and d==depth[sp,k]
 for sp in b62.SPEC:
  with np.load(front/(sp+'_obs.npz')) as a:
   for k,n,b,old in zip(a['keys'],a['N'],a['B'],json.load(open(front/(sp+'_base.json')))):
    counts[sp,str(k)]=n,b,old
  for k,ids,x in read(front/(sp+'.expanded')):cached[sp,k]=(ids,np.array(x))
  for k,z in read(front/(sp+'.joint')):
   ids,x=cached[sp,k];cached[sp,k]=ids,np.column_stack((x,z))
 assert set(counts)==set(truth)==set(cached) and len(truth)==2259
def rebuild(q):
 n,b,_=counts[q]
 return q,b62.features(*q,n,b,[])
def fit(train,test,tag,held):
 assert not set(map(group,train))&set(map(group,test))
 if held!='pooled':
  assert all(q[0]!=held for q in train) and all(q[0]==held for q in test)
  assert len(set(q[0] for q in train))==3
 v=np.array([truth[q].get(i,0) for q in train for i in cached[q][0]])
 x=np.vstack([cached[q][1] for q in train])
 h=HistGradientBoostingClassifier(**params).fit(x,(v>0).astype(int),sample_weight=np.where((v>0)&(v<=.1),2.,1.))
 audit.append(dict(model=tag,held=held,train=len(train),test=len(test),train_species=','.join(sorted(set(q[0] for q in train))),train_rows=len(x),group_overlap=0,train_ids_sha256=hashlib.sha256(json.dumps(train).encode()).hexdigest()))
 print(tag,len(train),len(test),flush=True)
 return h
def infer(q,ids,p,tag,view):
 sp,k=q;n,b,old=counts[q]
 sel=b62.select(p);labels=sorted(ids[i] for i in sel);data=b62.db(sp)
 mat=data['X'][[data['index'][i] for i in labels]].toarray()
 a,it,rank,gap=b62.em(n,b,mat)
 assert abs(a.sum()-1)<1e-8 and min(a)>=0 and np.isfinite(a).all()
 pred=dict(zip(labels,a))
 flags=[v for cond,v in [(rank<len(a),'nonunique'),(min(a)<1e-6,'near_zero'),(gap>1e-7,'fit_check')] if cond]
 raw=[dict(species=sp,sample=k,model=tag,ST=ids[i],prob=p[i],relative_abundance=pred[ids[i]],sample_flag='+'.join(flags) or 'ok') for i in sel]
 source='partial_no_S02' if not n.all() else 'missing_S02' if view=='no_S02' else 'complete' if old else 'empty_S02'
 rr=grade(sp,k,tag,data,n,raw,source);report=int(rr[0]['status']=='estimated')
 t={i:v/sum(truth[q].values()) for i,v in truth[q].items()}
 hit=len(set(t)&set(pred));exact=int(set(t)==set(pred))
 tv=.5*sum(abs(t.get(i,0)-pred.get(i,0)) for i in sorted(set(t)|set(pred)))
 joint=int(exact and tv<=.050000001)
 return dict(F1=2*hit/(len(pred)+len(t)),TV=tv,exact=exact,joint05=joint,report=report,resolved_joint05=joint*report,
  confidence=rr[0]['sample_confidence'],abundance=json.dumps(pred,sort_keys=True,separators=(',',':')))
def predict(h,test,dataset,side,view):
 xx=[dataset[q] if view=='no_S02' or not counts[q][0].all() else cached[q] for q in test]
 prob=h.predict_proba(np.vstack([x for _,x in xx]))[:,1]
 for q,(ids,x),p in zip(test,xx,np.split(prob,np.cumsum([len(i) for i,_ in xx])[:-1])):
  r=infer(q,ids,p,side,view)
  if side=='cv' and counts[q][0].all():assert set(json.loads(r['abundance']))==original[q]
  if side=='locked':
   g=gold[q,view]
   for a,name in [('F1','raw_F1'),('TV','raw_TV'),('exact','raw_exact'),('joint05','raw_joint05'),('report','report')]:
    assert abs(r[a]-float(g[name]))<1e-8,(q,a,r[a],g[name])
  results[side,view,q]=r
if __name__=='__main__':
 cached={};truth={};depth={};counts={};original={};results={};audit=[]
 inputs();allq=sorted(truth)
 params=json.loads((root/'manifest.json').read_text())['params']
 fold={(r['species'],r['sample']):int(r['fold']) for r in tsv(ref/'folds.tsv')}
 roles={(r['species'],r['sample']):r['locked_role'] for r in tsv(root/'validation/training_split.tsv')}
 tr=[q for q in allq if roles[q]=='train'];te=[q for q in allq if roles[q]=='test']
 assert (len(tr),len(te))==(1151,1080)
 gold={((r['species'],r['sample']),v):r for r in tsv(root/'validation/breadth/samples.tsv') if r['mode']=='general' for v,case in [('as_received','as_received'),('no_S02','control_no_S02')] if r['scenario']==case}
 todo=sorted(set(te)|{q for q in allq if not counts[q][0].all()})
 print('recompute',len(todo),flush=True)
 with ProcessPoolExecutor(int(os.getenv('JOBS','8'))) as pool:rebuilt=dict(pool.map(rebuild,todo,chunksize=8))
 for j in sorted(set(fold.values())):
  test=[q for q in allq if fold[q]==j]
  h=fit([q for q in allq if fold[q]!=j],test,'cv_'+str(j),'pooled')
  predict(h,test,rebuilt,'cv','as_received')
 h=fit(tr,te,'locked','pooled')
 for view in ['as_received','no_S02']:predict(h,te,rebuilt,'locked',view)
 for sp in b62.SPEC:
  for base,train,test in [('cv',allq,allq),('locked',tr,te)]:
   test=[q for q in test if q[0]==sp]
   h=fit([q for q in train if q[0]!=sp],test,base+'_omit_'+sp,sp)
   for view in (['as_received','no_S02'] if base=='locked' else ['as_received']):
    predict(h,test,rebuilt,base+'_loso',view)
 table('folds.tsv',audit)
 rows=[]
 for base,view,qs in [('cv','as_received',allq),('locked','as_received',te),('locked','no_S02',te)]:
  for q in qs:
   row=dict(protocol=base,view=view,species=q[0],sample=q[1],group=group(q),depth=depth[q],truth=json.dumps(truth[q],sort_keys=True,separators=(',',':')))
   for key,side in [('baseline',base),('loso',base+'_loso')]:
    row.update({key+'_'+k:v for k,v in results[side,view,q].items()})
   rows.append(row)
 table('samples.tsv',rows)
 print('PASS',len(rows),'paired rows, 1080 + 1080 locked controls verified',flush=True)
