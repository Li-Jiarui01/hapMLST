"""Only simulated counts are used. Check CLI and the deployed directory path."""
import os
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[v]='1'
import sim_breadth as sim
from sim_breadth import HERE,Path,b62,np,json,sys,csv
from coverage_qc import coverage
import tempfile,subprocess,collections,gzip
def run(*args,rc=0):
 r=subprocess.run([sys.executable,str(HERE/'b62.py'),*map(str,args)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,universal_newlines=True)
 assert r.returncode==rc,(r.stderr,r.returncode)
 return list(csv.DictReader(r.stdout.splitlines(),delimiter='\t'))
def save(tmp,sp,key,n,b,base):
 d=b62.db(sp);stem=key+'.'+d['code']
 tmp.mkdir(exist_ok=True)
 f=tmp/('s01_'+stem+'.pos_freq');f2=tmp/('s02_'+stem+'.first.res')
 fy=b.copy();flip=d['flip'];fy[flip]=n[flip]-fy[flip]
 with f.open('w') as h:
  for loc,j in d['col'].items():
   if n[j]>0:print(*loc.rsplit('_',2),n[j],fy[j],sep='\t',file=h)
 f2.write_text(''.join(i+'\t0\t0\n' for i in base))
 return f,f2
def compare(rows,expected):
 assert len(rows)==len(expected)
 for r,s in zip(rows,expected):
  for c in ['ST','confidence','sample_confidence','status','resolved_ST','equivalent_STs','tie_source']:
   assert str(r[c])==str(s[c]),(c,r[c],s[c])
  for c in ['prob','relative_abundance','breadth']:
   if s[c]=='NA':assert r[c]=='NA'
   else:assert abs(float(r[c])-float(s[c]))<1.e-8
if __name__=='__main__':
 sim.load()
 eligible={}
 for r in map(json.loads,open(HERE.parent/'reference/holdout.jsonl')):
  sp,k=r[:2]
  n,b,keys,base=sim.src[sp];ix=list(keys).index(k)
  if (n[ix]>0).all() and len(base[ix]) and sp not in eligible:eligible[sp]=(k,ix)
 gold=collections.defaultdict(list)
 with gzip.open(HERE/'validation/breadth/calls.tsv.gz','rt') as g:
  for r in csv.DictReader(g,delimiter='\t'):
   if r['sample']==eligible[r['species']][0]:gold[r['species'],r['scenario'],r['mode']].append(r)
 with tempfile.TemporaryDirectory() as td:
  home=Path(td);manifest=['sample\tspecies\tpath'];nchecks=0
  for sp,(key,i) in eligible.items():
   N,B,keys,base=sim.src[sp];n=N[i];b=B[i]
   for case in sim.SCENARIOS:
    ok=sim.mask(sp,key,case,n)
    d=home/(sp+'_'+case);f,f2=save(d,sp,key,n*ok,b*ok,base[i])
    if case=='control_no_S02':f2.unlink()
    if case=='random_75':manifest.append(key+'\t'+sp+'\t'+d.name)
    if case=='zero':manifest.append(key+'\t'+sp+'\t'+d.name)
    args,src=b62.from_dir(d,sp,details=True)
    for mode in ('general','weighted'):
     rr=b62.predict(sp,*args,scope='locked',mode=mode,source=src)
     compare(rr,gold[sp,case,mode]);nchecks+=1
     rr=b62.predict(sp,*args,scope='full',mode=mode,source=src)
     if case=='zero':assert rr[0]['ST']=='NA' and rr[0]['status']=='no_coverage'
     else:assert abs(sum(i['relative_abundance'] for i in rr)-1)<1e-8
    if case=='random_75':
     f2.unlink();rr=b62.run_one(sp,d,'locked','general')
     compare(rr,gold[sp,case,'general'])
   print(sp,key,'PASS',nchecks,flush=True)
  key,i=eligible['ecoli'];n,b,keys,base=sim.src['ecoli']
  f,f2=save(home/'invalid','ecoli',key,n[i],b[i],base[i])
  lines=f.read_text().splitlines(True)
  f.write_text(''.join(lines+lines[:1]))
  manifest.extend(['other\tunknown\t-',key+'\tecoli\tinvalid','absent\tkpn\tmissing'])
  mpath=home/'manifest.tsv';mpath.write_text('\n'.join(manifest)+'\n')
  rr=run('--scope','full','--mode','general','--manifest',mpath,rc=2)
  ids=set(r['manifest_row'] for r in rr);assert len(ids)==11
  states=collections.Counter(r['status'] for r in rr)
  assert states['input_error']==2 and states['reference_missing']==1 and states['no_coverage']==4
  print('manifest rows retained',len(ids),'of',len(manifest)-1,'including invalid, missing reference and empty rows')
  f.write_text(''.join(lines[1:]))
  rr=b62.run_one('ecoli',f.parent,'locked','general')
  assert rr[0]['covered_sites']==rr[0]['target_sites']-1
  f.write_text('wrong\t1\tA\t1\t1\n')
  try:b62.run_one('ecoli',f.parent,'locked','general')
  except ValueError:pass
  else:raise AssertionError('reference mismatch ignored')
  print('PASS synthetic input, zero, invalid, mismatched reference, partial positions and batch denominator')

