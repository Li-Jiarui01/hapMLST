"""Secondary out-of-fold assessment. All groups use the pre-existing fold IDs."""
import training as trn
from training import *
from linkmath import mismatch
def paired(q):
    sp,k=q;a=trn.data[q];ids=a['ids']
    t=truth[q]
    p=probs['sites'][q]
    out=[]
    for mode in ('sites','linked'):
        u=p if mode=='sites' or not a['nlinked'] else probs['z'][q]
        sel=b62.select(u)
        ii=ids[sel]
        if mode=='sites':
            with np.load(W/'archive'/('%s__%s.npz'%q)) as ar:f=[ar[i] for i in ('i','s','v')]
            m,h=mismatch(sp,dbroot,ii,f,a['n'])
        else:m,h=a['m'][:,sel],a['h']
        for alpha in ([0,1] if mode=='sites' else [1]):
            ab,flag,nl=quantify(sp,ii,np.arange(len(ii)),a['n'],a['b'],m,h,alpha)
            pred=dict(zip(ii,ab))
            f1,tv,e,j,lo,nlo=metrics(t,pred)
            out.append(dict(species=sp,sample=k,depth=depth[q],fold=folds[q],group=group(q),model=['sites','fixed'][alpha] if mode=='sites' else mode,
                       F1=f1,TV=tv,exact=e,joint05=j,minor_hit=lo,minor_total=nlo,flag=flag,pred=json.dumps(pred,sort_keys=True)))
    return out
if __name__=='__main__':
    dbroot=Path(sys.argv[2]);trn.D=W/'archive_features'
    qs=sorted(roles);load(qs)
    probs={'z':{},'sites':{}}
    tasks=[(v,[q for q in qs if folds[q]!=i],[q for q in qs if folds[q]==i]) for i in sorted(set(folds.values())) for v in probs]
    with ProcessPoolExecutor(5) as pool:
        for v,obj,p in pool.map(fit,tasks):probs[v].update(p)
    with ProcessPoolExecutor(16) as pool:rows=[r for batch in pool.map(paired,qs,chunksize=6) for r in batch]
    write(W/'cv_scores.tsv',rows)
    sm=[]
    for j in [0]+sorted(set(depth.values())):
        for v in ['sites','fixed','linked']:
            sel=[q for q in rows if q['model']==v and j in [0,q['depth']]]
            r=dict(depth=j,method=v,n=len(sel))
            for m in ['F1','TV','exact','joint05','minor_hit','minor_total']:r[m]=round(sum(z[m] for z in sel)/(len(sel) if m in ('F1','TV') else 1),6)
            print(*r.values(),flush=True);sm.append(r)
    write(W/'cv_summary.tsv',sm)
