"""Numerical reference registry. The four training schemes are kept immutable."""
import os,json,re,hashlib
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix
ASSETS=Path(__file__).resolve().parent/'assets'
TRAINED=tuple(json.loads((ASSETS/'index.json').read_text())['species'])
CODES={v['code']:k for k,v in json.loads((ASSETS/'index.json').read_text())['species'].items()}
EXTRA={'kox':'Klebsiella_oxytoca','pae':'Pseudomonas_aeruginosa','sen':'Salmonella_enterica','sep':'Staphylococcus_epidermidis','smit':'Streptococcus_mitis','ecoli8':'Escherichia_coli'}
aliases={k.lower():k for k in TRAINED}
aliases.update({k.lower():v for k,v in CODES.items()})
aliases.update({k.lower():v for k,v in EXTRA.items()})
aliases.update({v.lower():v for v in EXTRA.values()})
aliases.update({alias:EXTRA[key] for alias,key in [('salmonella','sen'),('mitis','smit'),('sepid','sep'),('paer','pae')]})
def canonical(name):
 return aliases.get(name.lower(),name)
def digest(f):
 h=hashlib.sha256()
 with f.open('rb') as fh:
  for chunk in iter(lambda:fh.read(1048576),b''):h.update(chunk)
 return h.hexdigest()
def read_matrix(d):
 mat,pos,genes=[d/i for i in ('final_matrix.tsv','all_ST.pos','gene_directions.tsv')]
 cols=['_'.join(l.split()[:3]) for l in pos.read_text().splitlines() if l.strip()]
 if not cols or len(set(cols))!=len(cols):raise ValueError('Empty or duplicate reference positions')
 regions=[[c,int(a),int(b)] for c,a,b,_ in map(str.split,genes.read_text().splitlines()[1:])]
 if not regions or any(a>z for c,a,z in regions):raise ValueError('Invalid reference intervals')
 covered=set()
 for col in cols:
  c,x,allele=col.rsplit('_',2)
  js=[i for i,(chrom,a,z) in enumerate(regions) if chrom==c and a<=int(x)<=z]
  if len(js)!=1:raise ValueError('Reference position outside unique interval')
  covered.add(js[0])
 if len(covered)!=len(regions):raise ValueError('Reference interval without target positions')
 labels=[];rows=[]
 with mat.open('rb') as f:
  header=f.readline().decode().rstrip(chr(13)+chr(10)).split(chr(9))[1:]
  index={x:i for i,x in enumerate(header)}
  if len(header)!=len(index) or not set(cols)<=set(index):raise ValueError('Incompatible matrix header')
  use=np.array([index[c] for c in cols])
  for line in f:
   label,v=line.rstrip(b'\r\n').split(b'\t',1)
   st=label.decode().replace('_','')
   if not st or len(st.split())!=1 or st=='NA':raise ValueError('Invalid ST')
   a=np.frombuffer(v,dtype=np.uint8)
   if len(a)!=2*len(header)-1 or not np.all(a[1::2]==9) or np.any(a[::2]-48>1):
    raise ValueError('Expected binary TSV reference matrix')
   labels.append(st);rows.append(a[::2][use]-48)
 if not rows or len(set(labels))!=len(rows):raise ValueError('Empty matrix or duplicate ST')
 x=np.vstack(rows)
 sites={}
 for i,col in enumerate(cols):
  site,alt=col.rsplit('_',1)
  if alt not in ('A','C','G','T'):raise ValueError('Invalid alternate base')
  sites.setdefault(site,[]).append(i)
 for group in sites.values():
  if len(group)>1 and (x[:,group].sum(axis=1)>1).any():raise ValueError('Multi-hot ST reference')
 flip=x.mean(0)>.5;x[:,flip]=1-x[:,flip]
 hashes=[digest(f) for f in (mat,pos,genes)]
 return dict(labels=labels,cols=cols,flip=flip,X=csr_matrix(x,dtype=float),regions=regions,
             fingerprint=hashlib.sha256(''.join(hashes).encode()).hexdigest())
@lru_cache(2)
def external(code,root):
 if not re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_.-]*',code):return None
 if code in EXTRA.values():
  p=ASSETS/(code+'.npz')
  if digest(p)!=json.loads((ASSETS/'extra.json').read_text())[code]['sha256']:raise ValueError('Bundled reference mismatch')
  with np.load(p,allow_pickle=False) as a:
   d=dict(labels=a['labels'].tolist(),cols=a['cols'].tolist(),flip=a['flip'],
    X=csr_matrix((a['data'],a['indices'],a['indptr']),shape=tuple(a['shape'])),
    regions=json.loads(a['regions'].item()),fingerprint=a['fingerprint'].item())
 elif root and (Path(root)/code).is_dir():
  d=read_matrix(Path(root)/code)
 else:return None
 cols=d.pop('cols')
 d.update(code=code,col={x:i for i,x in enumerate(cols)},index={x:i for i,x in enumerate(d['labels'])})
 return d
def lookup(name):
 return external(canonical(name),os.getenv('B62_DB_ROOT',''))
if __name__=='__main__':
 import sys
 meta={}
 for code in EXTRA.values():
  d=read_matrix(Path(sys.argv[1])/code);x=d['X'];p=ASSETS/(code+'.npz')
  np.savez_compressed(p,labels=d['labels'],cols=d['cols'],flip=d['flip'],data=x.data,indices=x.indices,indptr=x.indptr,shape=x.shape,regions=json.dumps(d['regions']),fingerprint=d['fingerprint'])
  meta[code]=dict(sha256=digest(p),reference=d['fingerprint'],n_labels=x.shape[0],n_positions=x.shape[1],n_loci=len(d['regions']))
  print(code,x.shape,len(d['regions']))
 (ASSETS/'extra.json').write_text(json.dumps(meta,indent=2)+'\n')
