"""Retrospective species holdout for RC2 auto. Linux/fork. See OPEN_LOSO.md."""
import training as trn
from training import *
from linkmath import mismatch
from gate import screen, decide
import sklearn
from schemes import digest
T, OUT, dbroot, front, pilot = map(Path,sys.argv[2:7])
qs=sorted(roles)
species=sorted(set(q[0] for q in qs))
assert set(species)==set(b62.SPEC)
def historical():
    required={sp+suffix for sp in species for suffix in ('.expanded','.joint')}|{'features.jsonl'}
    for line in (ROOT.parent/'reference/inputs.sha256').read_text().splitlines():
        h,name=line.split(); name=Path(name).name
        if name in required:
            assert digest((pilot if name=='features.jsonl' else front)/name)==h,name
            required.remove(name)
    assert not required,required
    for sp,k,_,_,v,*_ in map(json.loads,open(pilot/'features.jsonl')):
        raw[sp,k]=v
    for sp in species:
        for k,ids,x in map(json.loads,open(front/(sp+'.expanded'))):
            if (sp,k) in trainset:old[sp,k]=ids,np.asarray(x,float)
        for k,z in map(json.loads,open(front/(sp+'.joint'))):
            if (sp,k) in trainset:
                ids,x=old[sp,k]; old[sp,k]=ids,np.column_stack([x,z])
    assert set(old)==trainset
    print('Verified original fixed inputs',len(old))
def run(task):
    panel,hold,view,train,test=task
    assert not set(map(group,train))&set(map(group,test))
    if panel=='test' and view=='sites':
        v=np.array([raw[q].get(i,0.) for q in train for i in old[q][0]])
        x=np.vstack([old[q][1] for q in train])
        h=HistGradientBoostingClassifier(**params).fit(x,(v>0).astype(int),sample_weight=np.where((v>0)&(v<=.1),2.,1.))
        obj=portable(h)
        xt=np.vstack([trn.data[q]['x'] for q in test])
        p=h.predict_proba(xt)[:,1]
        ps=dict(zip(test,np.split(p,np.cumsum([len(trn.data[q]['ids']) for q in test])[:-1])))
    else:
        _,obj,ps=fit((view,train,test))
    if hold=='pooled':
        ref=json.loads((ROOT/'models'/('locked/general.json' if view=='sites' else 'readlink/z.json')).read_text())
        assert all(obj[k]==ref[k] for k in ('intercept','trees')),view
    signature=hashlib.sha256(json.dumps(obj,sort_keys=True).encode()).hexdigest()
    if hold in species:
        dest=OUT/'validation_models'
        dest.mkdir(exist_ok=True)
        (dest/('%s_%s_%s.json'%(panel,hold,view))).write_text(json.dumps(obj,sort_keys=True))
    print('fit',panel,hold,view,len(train),len(test),signature[:10],flush=True)
    return signature,ps
def evaluate(job):
    panel,q=job
    sp,k=q;a=trn.data[q];ids=a['ids']
    g=decide(screen(sp,a['n']),a['m'],a['h'])
    arm=g['ranking_mode'];view={'fixed':'sites','linked':'z'}[arm]
    r=base[panel,q]
    assert arm==r['arm'] and g['gate_reason']==r['reason']
    if arm=='fixed':
        with np.load(W/'archive'/('%s__%s.npz'%q)) as ar:f=[ar[i] for i in ('i','s','v')]
    def calc(method):
        ii=b62.select(P[panel,method,view][q]); labels=ids[ii]
        if arm=='fixed':m,h=mismatch(sp,dbroot,labels,f,a['n'])
        else:m,h=a['m'][:,ii],a['h']
        ab,_,_=quantify(sp,labels,np.arange(len(ii)),a['n'],a['b'],m,h,1.)
        return dict(zip(labels,ab))
    ref=calc('ref');expected=json.loads(r['pred'])
    assert set(ref)==set(expected) and max(abs(ref[i]-expected[i]) for i in ref)<1e-8,(panel,q)
    pred=calc('loso')
    row=dict(panel=panel,species=sp,sample=k,depth=depth[q],group=group(q),arm=arm,reason=g['gate_reason'],role=roles[q])
    for prefix,p in [('ref_',ref),('',pred)]:
        for col,v in zip(('F1','TV','exact','joint05','minor_hit','minor_total'),metrics(truth[q],p)):
            row[prefix+col]=v
        row[prefix+'pred']=json.dumps(p,sort_keys=True)
    return row
if __name__=='__main__':
    print('sklearn',sklearn.__version__,params)
    assert not sys.flags.optimize
    b62.configure_root(dbroot)
    trn.D=W/'archive_features';load(qs)
    trainset=set(tr);raw={};old={};historical()
    base={(r['panel'],(r['species'],r['sample'])):r for r in tsv(T/'auto_predictions.tsv') if r['panel'] in ['cv','test']}
    tasks=[];splits=[];P={};audit=[]
    for panel,train,test in [('test',tr,te),('cv',qs,qs)]:
        assert len({q for p,q in base if p==panel})==len(test)
        for sp in species:
            x=[q for q in train if q[0]!=sp];y=[q for q in test if q[0]==sp]
            assert set(q[0] for q in x)==set(species)-{sp} and len(y)
            for role,items in [('train',x),('test',y)]:
                splits.extend(dict(panel=panel,heldout=sp,role=role,species=q[0],sample=q[1],group=group(q)) for q in items)
            tasks.extend((panel,sp,v,x,y) for v in ['sites','z'])
        for i in (['pooled'] if panel=='test' else sorted(set(folds.values()))):
            x,y=(train,test) if i=='pooled' else ([q for q in qs if folds[q]!=i],[q for q in qs if folds[q]==i])
            tasks.extend((panel,i,v,x,y) for v in ['sites','z'])
    write(OUT/'splits.tsv',splits)
    with ProcessPoolExecutor(5) as pool:
        for (panel,hold,view,x,y),(sig,p) in zip(tasks,pool.map(run,tasks)):
            typ='loso' if hold in species else 'ref'
            store=P.setdefault((panel,typ,view),{})
            assert not set(store)&set(p) and set(p)==set(y)
            store.update(p)
            audit.append(dict(panel=panel,method=typ,fold=hold,view=view,n_train=len(x),n_test=len(y),train_species=','.join(sorted(set(q[0] for q in x))),tree_sha256=sig))
    write(OUT/'fits.tsv',audit)
    jobs=[(panel,q) for panel,s in [('test',te),('cv',qs)] for q in s]
    with ProcessPoolExecutor(14) as pool:rows=list(pool.map(evaluate,jobs,chunksize=8))
    write(OUT/'predictions.tsv',rows)
    print('PASS paired',len(rows))
