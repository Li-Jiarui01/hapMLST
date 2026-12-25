"""Post hoc depth sensitivity, drawing whole archived molecules, never individual alleles."""
import sys,hashlib
from readlink_call import *
from training import truth,roles,depth,metrics,group,write,ProcessPoolExecutor
from gate import screen,decide
from collections import defaultdict
W,T,dbroot=map(Path,sys.argv[1:4])
check=len(sys.argv)>4 and sys.argv[4]=="check"
SET="confirm" if check else "stress"
def work(q):
    sp,k=q
    with np.load(W/'archive'/(sp+'__'+k+'.npz')) as ar:
        fi,s,v=[ar[i] for i in ('i','s','v')]
    rng=np.random.RandomState(int(hashlib.sha256(('rc2:'+sp+k).encode()).hexdigest()[:8],16))
    r=rng.random_sample(fi.max()+1)[fi]
    out=[]
    for frac in ([.10,.20,.30,.50,.70] if check else [.10,.20,.40,.50,.60,.65,.70,.75,.80,.90]):
        take=r<frac
        f=(fi[take],s[take],v[take])
        n,b=counts(sp,dbroot,f)
        a=build(sp,k,dbroot,n,b,f,False)
        info=decide(screen(sp,n),a['m'],a['h'])
        for mode in ['fixed','linked']:
            rows=predict(sp,k,a.copy(),mode,f,dbroot)
            p={row['ST']:row['relative_abundance'] for row in rows}
            f1,tv,e,j,lo,nlo=metrics(truth[q],p)
            out.append(dict(species=sp,sample=k,group=group(q),fraction=frac,model=mode,median=info['gate_median_depth'],
                auto=info['ranking_mode'],reason=info['gate_reason'],F1=f1,TV=tv,exact=e,joint05=j,minor_hit=lo,minor_total=nlo))
    return out
if __name__=='__main__':
    poolby=defaultdict(list)
    for q in sorted(roles):
        if roles[q]=='test' and depth[q]==100:
            poolby[q[0],q[1].split('_100x')[0]].append(q)
    samples=[q for sub in poolby.values() for q in sorted(sub,key=lambda a:hashlib.sha256(repr(a).encode()).digest())[5 if check else 0:None if check else 5]]
    print('parents',len(samples),'strata',len(poolby),flush=True)
    with ProcessPoolExecutor(24) as ex:
        rows=[v for batch in ex.map(work,samples) for v in batch]
    write(T/(SET+'.tsv'),rows)
    tab=[]
    for f in sorted(set(v['fraction'] for v in rows)):
        for label in ['fixed','linked','auto']:
            x=[v for v in rows if v['fraction']==f and (v['auto'] if label=='auto' else label)==v['model']]
            assert len(x)==len(samples)
            tab.append(dict(fraction=f,model=label,n=len(x),linked=sum(v['model']=='linked' for v in x),
                F1=round(np.mean([i['F1'] for i in x]),5),TV=round(np.mean([i['TV'] for i in x]),5),
                exact=sum(i['exact'] for i in x),joint05=sum(i['joint05'] for i in x)))
    write(T/(SET+'_summary.tsv'),tab)
    print('done',len(rows),flush=True)
