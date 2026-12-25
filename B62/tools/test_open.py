"""Exercise the public interface with artificial count tables only."""
import tempfile,sys,csv,subprocess,os
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
import b62,schemes,numpy as np
from coverage_qc import coordinates
def sample(folder,sp,k,partial=False):
 d=b62.db(sp);folder.mkdir()
 n=np.full(len(d['col']),20)
 if partial:
  _,inv,g=coordinates(sp)
  n[g[inv]==0]=0
 b=d['X'][0].toarray().ravel().astype(int)
 b[d['flip']]=1-b[d['flip']]
 with (folder/('s01_'+k+'.'+d['code']+'.pos_freq')).open('w') as f:
  for col,i in d['col'].items():
   if n[i]:print(*col.rsplit('_',2),n[i],n[i]*b[i],sep='\t',file=f)
 return len(d['regions'])
def cli(*args,rc=0):
 r=subprocess.run([sys.executable,str(root/'b62.py'),'--scope','full',*map(str,args)],capture_output=True,universal_newlines=True)
 assert r.returncode==rc,r.stderr
 return list(csv.DictReader(r.stdout.splitlines(),delimiter='\t'))
with tempfile.TemporaryDirectory() as tmp:
 home=Path(tmp);custom=home/'toy4';custom.mkdir()
 (custom/'all_ST.pos').write_text(''.join('c\t%d\tA\n'%i for i in range(1,5)))
 (custom/'gene_directions.tsv').write_text('Ref_contig\tStart\tEnd\tDirection\n'+''.join('c\t%d\t%d\tforward\n'%(i,i) for i in range(1,5)))
 (custom/'final_matrix.tsv').write_text('ST\tc_1_A\tc_2_A\tc_3_A\tc_4_A\nST_1\t0\t1\t0\t1\nST_2\t1\t0\t1\t0\n')
 b62.configure_root(home)
 lines=['sample\tspecies\tpath'];expect={}
 for sp in ['salmonella','mitis','sepid','paer','kox','ecoli8','toy4']:
  for partial in (False,True):
   k=sp+str(int(partial));d=home/k;count=sample(d,sp,k,partial)
   expect[k]=count-int(partial)
   lines.append('\t'.join([k,sp,k]))
   ans=b62.run_one(sp,d,'full','general')
   alt=b62.run_one(b62.db(sp)['code'],d,'full','weighted')
   assert [(r['ST'],r['relative_abundance']) for r in ans]==[(r['ST'],r['relative_abundance']) for r in alt]
   assert abs(sum(r['relative_abundance'] for r in ans)-1)<1e-8
   assert all(r['transfer']=='unvalidated_scheme' and r['model']=='full/general' for r in alt)
   assert all(r['covered_loci']==expect[k] and len(r['locus_breadths'].split(','))==count for r in ans)
   assert all(('missing_locus' in r['confidence_reason'])==partial for r in ans)
   assert ans[0]['ST']!='NA'
  print('PASS',sp,b62.db(sp)['code'],count,'loci, full + missing locus')
 assert b62.db('ecoli8')['code']!=b62.db('ecoli')['code']
 assert b62.model('full','Klebsiella_pneumoniae','weighted')['meta']['id']=='full/weighted_kpn'
 path=home/'manifest.tsv';lines.append('absent\tno_db\t-');path.write_text('\n'.join(lines)+'\n')
 result=cli('--manifest',path,'--db-root',home)
 assert set(int(r['manifest_row']) for r in result)==set(range(1,len(lines)))
 assert result[-1]['status']=='reference_missing'
 for r in result[:-1]:
  assert int(r['covered_loci'])==expect[r['sample']] and r['requested_mode']=='general' and r['model']=='full/general'
 print('PASS manifest, reference_missing, general default, weighted routing')
 (custom/'all_ST.pos').write_text('bad\n')
 assert cli('--db-root',home,'--manifest',path,rc=2)[-2]['status']=='input_error'
 print('PASS malformed reference retained as input_error')
