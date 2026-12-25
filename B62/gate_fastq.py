"""Direct CLI verification from paired FASTQs across species and depths."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,csv
R,T=map(Path,sys.argv[1:])
out=T/'raw';out.mkdir(exist_ok=True)
def go(q):
    sp,k=q
    f=R/'03_simulated_reads/simu_reads'/sp/'mixed_simulated_data'/k
    p=out/(sp+'__'+k+'.tsv')
    cmd=[sys.executable,'readlink_call.py','--species',sp,'--sample',k,'--db-root',str(R/'02_reference_DB/hapMLST_DB'),
        '--fastq',str(f)+'_R1.fq.gz',str(f)+'_R2.fq.gz','--out',str(p)]
    subprocess.run(cmd,check=True)
    row=next(csv.DictReader(p.open(),delimiter='\t'))
    print(sp,k,row['ranking_mode'],row['gate_reason'],flush=True)
jobs=[(sp,'Uniform2ST_%dx_rep3'%d) for sp in ['ecoli','sau','kpn','efae'] for d in (10,100)]
jobs.extend([('ecoli','Asym_10-90PC_%dx_rep3'%d) for d in (20,50)])
with ThreadPoolExecutor(10) as pool:list(pool.map(go,jobs))
