"""Re-map paired simulated reads with pinned BWA-MEM settings. No reuse of archive BAMs."""
import subprocess as sub, csv, time, sys, os, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
CODES={sp:r['code'] for sp,r in json.loads((ROOT/'assets/index.json').read_text())['species'].items()}
def align(ref,f1,f2,dest,threads=3):
    fp=Path(str(dest)+'.part')
    if dest.exists() or fp.exists(): raise FileExistsError(str(dest))
    start=time.perf_counter()
    with open(str(dest)+'.log','w') as log:
        with sub.Popen(['bwa','mem','-t',str(threads),str(ref),str(f1),str(f2)],stdout=sub.PIPE,stderr=log) as a:
            with sub.Popen(['samtools','view','-u','-F','2052','-q','20','-'],stdin=a.stdout,stdout=sub.PIPE,stderr=log) as b:
                a.stdout.close()
                sub.run(['samtools','sort','-m','384M','-o',str(fp),'-'],stdin=b.stdout,check=True,stderr=log)
                b.stdout.close()
                if b.wait()!=0 or a.wait()!=0: raise RuntimeError(str(dest))
        sub.run(['samtools','quickcheck',str(fp)],check=True)
        sub.run(['samtools','index',str(fp),str(dest)+'.bai'],check=True)
        fp.rename(dest)
    return time.perf_counter()-start
def cohort(r):
    sp,k,d,role=r
    prefix=R/'03_simulated_reads/simu_reads'/sp/'mixed_simulated_data'/k
    f1,f2=[Path(str(prefix)+'_R%d.fq.gz'%i) for i in [1,2]]
    dest=OUT/(sp+'__'+k+'.bam')
    try:
        if not (dest.exists() and Path(str(dest)+'.bai').exists()):
            secs=align(R/'02_reference_DB/hapMLST_DB'/CODES[sp]/'ref.fna',f1,f2,dest)
            print(sp,k,role,round(secs,3),f1.stat().st_size+f2.stat().st_size,flush=True)
    except Exception as e:print('FAIL',sp,k,str(e),flush=True)
if __name__=='__main__':
    R,OUT=map(Path,sys.argv[1:3])
    OUT.mkdir(exist_ok=True)
    split=list(csv.reader(open(ROOT/'validation/training_split.tsv'),delimiter='\t'))[1:]
    rows=[r for r in split if r[1].endswith('_rep1') or (r[3]=='test' and r[1].endswith('_rep2'))]
    print('planned',len(rows),flush=True)
    with ThreadPoolExecutor(12) as pool:list(pool.map(cohort,rows))
