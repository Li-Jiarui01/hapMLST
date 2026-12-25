import os
for var in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[var]='1'
from fragments import *
from concurrent.futures import ProcessPoolExecutor
import traceback
R,W=map(Path,sys.argv[1:3])
dbroot=R/'02_reference_DB/hapMLST_DB'
def archive(sp,k):
    d=R/'04_bam'/sp
    choices=[('hapMLST_achtman_tuned',k),('tune/hapMLST_grid',k+'__mc50_ab0.08_lf0.05'),('hapMLST_achtman',k)] if sp=='ecoli' else [('hapMLST_v3_res',k)]
    for folder,key in choices:
        bam=d/folder/('hapMLST_out_'+key)/(key+'.'+b62.db(sp)['code']+'.sorted.bam')
        if bam.is_file():return bam
    raise FileNotFoundError(str(bam))
def work(row):
    sp,k,depth,role=row
    tag=sp+'__'+k
    try:
        fpath=out/(tag+'.npz')
        if fpath.exists():return
        bam=archive(sp,k) if kind=='archive' else W/'new'/(tag+'.bam')
        t=time.perf_counter()
        f=fragments(bam,sp,dbroot)
        n,b=counts(sp,dbroot,f)
        elapsed=time.perf_counter()-t
        np.savez(out/(tag+'.pending.npz'),i=f[0],s=f[1],v=f[2],merged=f[3],conflicts=f[4],n=n,b=b,bam=str(bam),secs=elapsed)
        (out/(tag+'.pending.npz')).rename(fpath)
        print(tag,len(f[0]),round(n.mean(),2),round(elapsed,3),flush=True)
    except Exception:print('FAIL',tag,traceback.format_exc(),flush=True)
if __name__=='__main__':
    kind=sys.argv[3]
    out=W/kind;out.mkdir(exist_ok=True)
    jobs=list(csv.reader(open(ROOT/'validation/training_split.tsv'),delimiter='\t'))[1:]
    if kind!='archive':jobs=[r for r in jobs if (W/'new'/(r[0]+'__'+r[1]+'.bam')).exists()]
    with ProcessPoolExecutor(16) as pool:list(pool.map(work,jobs,chunksize=3))
