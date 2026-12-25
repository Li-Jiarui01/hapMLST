import os
for var in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[var]='1'
from fragments import *
from linkmath import mismatch,phase_features
import traceback
from concurrent.futures import ProcessPoolExecutor
def build(sp,k,dbroot,n,b,f,null=True):
    start=time.perf_counter()
    base=initial(sp,n,b)
    ids,x=b62.features(sp,k,n,b,base)
    t=time.perf_counter()
    m,h=mismatch(sp,dbroot,ids,f,n)
    z=phase_features(m,h,x)
    end=time.perf_counter()
    nullx=phase_features(*mismatch(sp,dbroot,ids,f,n,True),x) if null else z
    return dict(ids=np.array(ids),x=x,z=z,nullx=nullx,m=m.astype('u2'),h=h.astype('u2'),n=n,b=b,
                ts=t-start,tl=end-t,nbase=len(base),nlinked=int((h>=2).sum()),nf=len(h))
def work(row):
    sp,k,depth,role=row
    tag=sp+'__'+k
    try:
        inp=W/kind/(tag+'.npz')
        dst=out/(tag+'.npz')
        if not inp.exists() or dst.exists():return
        with np.load(inp) as ar:
            f=[ar[j] for j in ('i','s','v')]
            data=build(sp,k,dbroot,ar['n'],ar['b'],f)
            data.update(bam=ar['bam'],extract=ar['secs'],merged=ar['merged'],conflicts=ar['conflicts'])
        np.savez_compressed(out/(tag+'.pending.npz'),**data)
        (out/(tag+'.pending.npz')).rename(dst)
        print(tag,len(data['ids']),data['nlinked'],round(data['ts'],3),round(data['tl'],3),flush=True)
    except Exception:print('FAIL',tag,traceback.format_exc(),flush=True)
if __name__=='__main__':
    R,W=map(Path,sys.argv[1:3]);kind=sys.argv[3]
    dbroot=R/'02_reference_DB/hapMLST_DB'
    out=W/(kind+'_features');out.mkdir(exist_ok=True)
    rows=list(csv.reader(open(ROOT/'validation/training_split.tsv'),delimiter='\t'))[1:]
    with ProcessPoolExecutor(20) as pool:list(pool.map(work,rows,chunksize=4))
