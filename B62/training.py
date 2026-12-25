"""Model development and frozen tests. The inference modules never read the truth."""
import os
for var in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[var]='1'
from fragments import *
from linkmath import FEATURES,quantify,score_model
from sklearn.ensemble import HistGradientBoostingClassifier
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
W=Path(sys.argv[1])
def tsv(path):return list(csv.DictReader(open(path),delimiter='\t'))
def write(path,rows):
    with open(path,'w',newline='') as f:
        h=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        h.writeheader();h.writerows(rows)
truth={};roles={};folds={};depth={}
for sp,k,d,m,t,*_ in map(json.loads,open(ROOT.parent/'reference/cv.jsonl')):
    truth[sp,k]={i:v/sum(t.values()) for i,v in t.items()}
    depth[sp,k]=int(d)
for row in tsv(ROOT/'validation/training_split.tsv'):
    roles[row['species'],row['sample']]=row['locked_role']
for row in tsv(ROOT.parent/'reference/folds.tsv'):
    folds[row['species'],row['sample']]=int(row['fold'])
tr=sorted(q for q in roles if roles[q]=='train')
te=sorted(q for q in roles if roles[q]=='test')
def group(q):return q[0]+'_'+'_'.join(sorted(truth[q]))
assert len(tr)==1151 and len(te)==1080 and not set(map(group,tr))&set(map(group,te))
assert set(truth)==set(folds)==set(roles)
params=json.loads((ROOT/'manifest.json').read_text())['params']
def readone(q):
    with np.load(D/('%s__%s.npz'%q)) as a:return {j:a[j] for j in a.files}
def load(qs):
    global data
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(8) as pool:data=dict(zip(qs,pool.map(readone,qs)))
    print('loaded',D,len(qs),flush=True)
def features(a,view):
    return a['x'] if view=='sites' else np.column_stack([a['x'],a[view]])
def portable(model):
    trees=[]
    for stage in model._predictors:
        t=[]
        for u in stage[0].nodes:
            t.append([float(u['value'])] if u['is_leaf'] else [int(u['feature_idx']),float(u['num_threshold']),int(u['left']),int(u['right'])])
        trees.append(t)
    return dict(intercept=float(model._baseline_prediction.ravel()[0]),trees=trees)
def fit(task):
    view,train,test=task
    assert not set(map(group,train))&set(map(group,test))
    v=np.array([truth[q].get(i,0.) for q in train for i in data[q]['ids']])
    x=np.vstack([features(data[q],view) for q in train])
    h=HistGradientBoostingClassifier(**params).fit(x,(v>0).astype(int),sample_weight=np.where((v>0)&(v<=.1),2.,1.))
    obj=portable(h)
    xt=np.vstack([features(data[q],view) for q in test])
    p=h.predict_proba(xt)[:,1]
    assert np.max(abs(score_model(xt[:1000],obj)-p[:1000]))<1e-12
    return view,obj,dict(zip(test,np.split(p,np.cumsum([len(data[q]['ids']) for q in test])[:-1])))
def metrics(t,pred):
    assert min(pred.values())>=0 and abs(sum(pred.values())-1)<1e-6
    hit=len(set(t)&set(pred));exact=int(set(t)==set(pred))
    tv=.5*sum(abs(t.get(i,0)-pred.get(i,0)) for i in set(t)|set(pred))
    return [2*hit/(len(t)+len(pred)),tv,exact,int(exact and tv<=.05),sum(i in pred for i,w in t.items() if w<=.100001),sum(w<=.100001 for w in t.values())]
def evaluate(q):
    a=data[q];sp,k=q;ids=a['ids'];t=truth[q];pr=P['sites'][q]
    out=[]
    for name,p in probabilities(q,a,pr):
        chosen=b62.select(p)
        mat=b62.db(sp)
        labels=ids[chosen]
        aa,flag,nlink=quantify(sp,ids,chosen,a['n'],a['b'],a['m'],a['h'],0.)
        if name in ('link','blend','final','sites'):
            ab,flag2,_=quantify(sp,ids,chosen,a['n'],a['b'],a['m'],a['h'],1.)
        for ratio in (RATIOS if name in ('link','blend') or (name=='sites' and MODE!='dev') else [ALPHA] if name=='final' else [0.]):
            pred=dict(zip(labels,(1-ratio)*aa+ratio*ab if ratio else aa))
            f,tv,e,j,lo,nlo=metrics(t,pred)
            row=dict(species=sp,sample=k,role=roles[q],fold=folds[q],depth=depth[q],group=group(q),
                model=name,alpha=ratio,F1=f,TV=tv,exact=e,joint05=j,minor_hit=lo,minor_total=nlo,
                candidate_hit=len(set(ids)&set(t)),truth_n=len(t),selected_n=len(chosen),linked=int(a['nlinked']),
                informative_linked=nlink,flag=flag2 if ratio==1 else flag,truth=json.dumps(t,sort_keys=True),pred=json.dumps(pred,sort_keys=True))
            out.append(row)
    return out
def probabilities(q,a,p):
    linked=P['z'][q] if a['nlinked'] else p
    if MODE=='dev':return [('sites',p),('link',linked),('blend',.5*(p+linked))]
    orig=b62.probabilities(a['x'],b62.model('locked',q[0],'general'))
    w=CONF['weight']
    return [('locked_B62',orig),('sites',p),('link',linked),('shuffle',(1-w)*p+w*P['nullx'][q]),('final',(1-w)*p+w*linked)]
def summary(rows):
    out=[]
    for name,r in sorted(set((q['model'],q['alpha']) for q in rows)):
        sel=[q for q in rows if q['model']==name and q['alpha']==r]
        row=dict(model=name,alpha=r,n=len(sel))
        for u in ['F1','TV','exact','joint05','minor_hit','minor_total']:row[u]=sum(q[u] for q in sel)/(len(sel) if u in ('F1','TV') else 1)
        print(row,flush=True);out.append(row)
    return out
def dump(p,obj):p.write_text(json.dumps(obj,separators=(',',':'),allow_nan=False)+'\n')
if __name__=='__main__':
    MODE=sys.argv[2];D=W/('remapped_features' if MODE=='fastq' else 'archive_features')
    P={v:{} for v in ['sites','z','nullx']}
    RATIOS=[0.,.5,1.] if MODE=='dev' else [0.,1.]
    ALPHA=0.
    if MODE=='dev':
        todo=tr;load(tr)
        tasks=[(v,[q for q in tr if folds[q]!=i],[q for q in tr if folds[q]==i]) for i in sorted(set(folds.values())) for v in ('sites','z')]
    else:
        CONF=json.loads((W/'lock.json').read_text());ALPHA=CONF['alpha']
        todo=te if MODE=='test' else sorted(q for q in roles if (D/('%s__%s.npz'%q)).exists())
        load(tr+te if MODE=='test' else todo)
        if MODE=='test':tasks=[(v,tr,te) for v in P]
        else:tasks=[]
    if tasks:
        with ProcessPoolExecutor(5) as pool:
            for v,obj,p in pool.map(fit,tasks):
                P[v].update(p)
                if MODE=='test':dump(W/(v+'.json'),obj)
    else:
        for v in P:
            obj=json.loads((W/(v+'.json')).read_text())
            P[v]={q:score_model(features(data[q],v),obj) for q in todo}
    with ProcessPoolExecutor(14) as pool:rows=[r for batch in pool.map(evaluate,todo,chunksize=6) for r in batch]
    write(W/(MODE+'_scores.tsv'),rows);summ=summary(rows)
    write(W/(MODE+'_summary.tsv'),summ)
    if MODE=='dev':
        # Development only. Maximize joint success, break ties by F1 then TV.
        best=max((r for r in summ if r['model']!='sites'),key=lambda r:(r['joint05'],r['F1'],-r['TV']))
        dump(W/'lock.json',dict(alpha=best['alpha'],weight=1. if best['model']=='link' else .5,
             n_train=len(tr),n_test=len(te),features=FEATURES,params=params,train_sha256=hashlib.sha256(json.dumps(tr).encode()).hexdigest()))

