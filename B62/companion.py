"""Exploratory fixed-selection quantification, including a site-preserving shuffle."""
from training import *
from linkmath import mismatch
from collections import defaultdict
def scale(q):
    sp,k=q
    with np.load(W/folder/('%s__%s.npz'%q)) as ar:
        f=[ar[i] for i in ('i','s','v')];n,b=ar['n'],ar['b']
    out=[]
    for name,original in preds[q].items():
        ids=np.array(sorted(original));ind=np.arange(len(ids))
        for variant in ('source','fragment','shuffle'):
            if variant=='source':p=original;flag='source';nlink=-1
            else:
                m,h=mismatch(sp,dbroot,ids,f,n,variant=='shuffle')
                a,flag,nlink=quantify(sp,ids,ind,n,b,m,h,1.)
                p=dict(zip(ids,a))
            f1,tv,e,j,lo,nlo=metrics(truth[q],p)
            out.append(dict(species=sp,sample=k,depth=depth[q],role=roles[q],group=group(q),model=name+'_'+variant,alpha=0,nlink=nlink,F1=f1,TV=tv,exact=e,joint05=j,minor_hit=lo,minor_total=nlo,flag=flag,pred=json.dumps(p,sort_keys=True)))
    return out
if __name__=='__main__':
    dbroot=Path(sys.argv[2])
    for part,folder in [('test','archive'),('fastq','remapped')]:
        preds=defaultdict(dict)
        if part=='test':
            for r in tsv(ROOT.parent/'reference/holdout_B_ST.tsv'):
                preds[r['species'],r['sample']].setdefault('historical',{})[r['ST']]=float(r['abundance'])
            assert set(preds)==set(te)
        for row in tsv(W/(part+'_scores.tsv')):
            if row['model']=='locked_B62':
                preds[row['species'],row['sample']]['sameinput']=json.loads(row['pred'])
        with ProcessPoolExecutor(14) as pool:
            rows=[r for batch in pool.map(scale,sorted(preds),chunksize=5) for r in batch]
        write(W/(part+'_posthoc.tsv'),rows)
        summary(rows)
