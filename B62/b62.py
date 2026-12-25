"""B62 standalone inference. The default reader loads plain JSON, never pickle."""
from pathlib import Path
from functools import lru_cache
import os,schemes,argparse,sys,csv,json,hashlib,math
import numpy as np
from b62_math import em,expand,joint
from coverage_qc import grade,empty,coverage,coordinates,FIELDS,NA
ROOT=Path(__file__).resolve().parent
SPEC=schemes.TRAINED
if __name__=='__main__':sys.modules['b62']=sys.modules[__name__]
def route(sp,mode):
 return 'general' if mode=='weighted' and schemes.canonical(sp) not in SPEC else mode
def annotate(rows,sp,mode):
 code=schemes.canonical(sp)
 for r in rows:
  r['requested_mode']=mode
  r['scheme']=next((c for c,k in schemes.CODES.items() if k==code),code)
  r['transfer']='trained_scheme' if code in SPEC else 'unvalidated_scheme'
  if r['status'] in ('reference_missing','input_error'):
   r['transfer']='not_evaluated'
   r['reference_id']=NA
  else:r['reference_id']=db(sp)['fingerprint']
 return rows
def missing(sp,sample):
 return empty(sp,sample,NA,'reference_missing','provide_matching_reference')
def configure_root(root):
 os.environ['B62_DB_ROOT']=str(Path(root).resolve())
 db.cache_clear();schemes.external.cache_clear();coordinates.cache_clear()

def check(p,expected):
 if hashlib.sha256(p.read_bytes()).hexdigest()!=expected:
  raise ValueError('File integrity check failed: '+str(p))
def readjson(p):return json.loads(p.read_text(encoding='utf-8'))
@lru_cache(None)
def model(scope,species,mode):
 species=schemes.canonical(species)
 mode=route(species,mode)
 if scope not in ('locked','full') or mode not in ('general','weighted'):
  raise ValueError('Unknown scope or mode.')
 name=scope+'/'+('general' if mode=='general' else 'weighted_'+species)
 p=ROOT/'models'/(name+'.json')
 meta=readjson(ROOT/'manifest.json')['models'][name]
 check(p,meta['json_sha256']);obj=readjson(p)
 if obj['meta']['id']!=name or obj['meta']['n_features']!=62:raise ValueError('Model mismatch')
 return obj
def probabilities(x,obj):
 x=np.asarray(x,dtype=np.float64)
 if x.ndim!=2 or x.shape[1]!=62 or len(x)==0 or not np.isfinite(x).all():
  raise ValueError('Expected nonempty finite [n,62] array: expanded[37] followed by joint[25]')
 out=[]
 for row in x:
  score=obj['intercept']
  for tree in obj['trees']:
   node=tree[0]
   while len(node)>1:
    feat,cut,left,right=node
    node=tree[left if row[feat]<=cut else right]
   score+=node[0]
  out.append(1./(1.+math.exp(-score)))
 return np.asarray(out)
def select(p):
 o=np.argsort(-p,kind='stable');z=p[o]
 j=1+np.argmax(2*np.cumsum(z)/(np.arange(1,len(z)+1)+z.sum()))
 return o[:j]
@lru_cache(1)
def db(species):
 from scipy.sparse import csr_matrix
 species=schemes.canonical(species)
 if species not in SPEC:
  d=schemes.lookup(species)
  if d is None:raise ValueError('Reference not found: '+species)
  return d
 info=readjson(ROOT/'assets/index.json')['species'][species]
 p=ROOT/'assets'/(species+'.npz')
 check(p,info['asset_sha256'])
 with np.load(p,allow_pickle=False) as a:
  labels=a['labels'].tolist(); cols=a['cols'].tolist()
  X=csr_matrix((a['data'],a['indices'],a['indptr']),shape=tuple(a['shape']))
  return dict(code=info['code'],fingerprint=info['asset_sha256'],regions=readjson(ROOT/'assets/regions.json')[species],labels=labels,index={s:i for i,s in enumerate(labels)},col={s:i for i,s in enumerate(cols)},flip=a['flip'],X=X)
def _predict_raw(species,sample,ids,x,n,b,*,scope,mode='general'):
 """Predict one preprocessed sample. n and b must already use the archived column order and flip."""
 obj=model(scope,species,mode);data=db(species)
 n=np.asarray(n);b=np.asarray(b);ids=list(ids)
 if n.ndim!=1 or b.shape!=n.shape or len(n)!=len(data['col']) or not np.isfinite(n).all() or not np.isfinite(b).all() or not (n>0).any() or (b<0).any() or (b>n).any():
  raise ValueError('Missing, empty or invalid counts')
 if not sample or len(ids)!=len(x) or len(set(ids))!=len(ids) or any(i not in data['index'] for i in ids):
  raise ValueError('Missing sample, unknown or duplicate ST, or mismatched feature count')
 p=probabilities(x,obj);chosen=select(p)
 labels=sorted(ids[i] for i in chosen)
 mat=data['X'][[data['index'][s] for s in labels]].toarray()
 a,it,rank,gap=em(n,b,mat)
 if not np.isfinite(a).all() or np.min(a)<0 or abs(a.sum()-1)>1e-8:raise ArithmeticError('Invalid abundance')
 ab=dict(zip(labels,a))
 flags=[]
 if rank<len(a):flags.append('nonunique')
 if min(a)<1e-6:flags.append('near_zero')
 if gap>1e-7:flags.append('fit_check')
 return [dict(species=species,sample=sample,model=obj['meta']['id'],ST=ids[i],prob=float(p[i]),relative_abundance=float(ab[ids[i]]),sample_flag='+'.join(flags) or 'ok') for i in chosen]
def features(species,sample,n,b,base):
 data=db(species); X=data['X'];ids=data['index']
 if not (n>0).any() or (b<0).any() or (b>n).any():raise ValueError('Invalid or empty counts')
 if any(i not in ids for i in base):raise ValueError('Unknown initial candidate. Verify reference version.')
 if 'dense' not in data:data['dense']=X.astype('uint8').toarray()
 N=n[None,:];B=b[None,:]
 row=expand(N,B,X,data['dense'],ids,[base],[sample],data['labels'])
 jf=joint(N,B,data['dense'],ids,[row])
 return row[1],np.column_stack([row[2],jf])
def model_id(scope,mode,sp):
 mode=route(sp,mode);sp=schemes.canonical(sp)
 if scope not in ('locked','full') or mode not in ('general','weighted'):raise ValueError('Invalid model choice')
 return scope+'/'+('general' if mode=='general' else 'weighted_'+sp)

def predict(species,sample,ids,x,n,b,*,scope,mode='general',source='precomputed'):
 mid=model_id(scope,mode,species)
 if schemes.canonical(species) not in SPEC and schemes.lookup(species) is None:return annotate(missing(species,sample),species,mode)
 n=np.asarray(n);b=np.asarray(b)
 if b.shape!=n.shape or not np.isfinite(b).all() or (b<0).any() or (b>n).any():raise ValueError('Invalid counts')
 info=coverage(species,n)
 if not info['covered_sites']:return annotate(empty(species,sample,mid,'no_coverage','no_coverage',info,source),species,mode)
 raw=_predict_raw(species,sample,ids,x,n,b,scope=scope,mode=mode)
 return annotate(grade(species,sample,mid,db(species),n,raw,source),species,mode)

def read_dir(path,species):
 d=Path(path)
 if (d/'tmp').is_dir():d=d/'tmp'
 data=db(species);suffix='.'+data['code']+'.pos_freq'
 ff=[f for f in d.glob('s01_*') if f.name.endswith(suffix)]
 if len(ff)!=1:raise ValueError('Expected one s01_*'+suffix+' under '+str(d))
 f=ff[0];key=f.name[4:-len(suffix)]
 if not key:raise ValueError('Missing sample ID')
 f2=d/('s02_'+key+'.'+data['code']+'.first.res')
 n=np.zeros(len(data['col']),dtype='i4');b=n.copy();seen=np.zeros(len(n),bool)
 lines=0
 with f.open() as h:
  for line in h:
   if not line.strip() or line.startswith('#'):continue
   r=line.split();lines+=1
   if len(r)<5:raise ValueError('Malformed position record')
   col='_'.join(r[:3])
   if col not in data['col']:continue
   j=data['col'][col]
   if seen[j]:raise ValueError('Duplicate reference column '+col)
   a,v=int(r[3]),int(r[4])
   if not (0<=v<=a<=2147483647):raise ValueError('Invalid depth or count')
   seen[j]=True;n[j]=a;b[j]=v
 if lines and not seen.any():raise ValueError('Reference mismatch: no matching columns')
 first,inv,g=coordinates(species)
 # A missing allele row at an otherwise covered site is not a negative observation.
 bad=np.zeros(len(first),bool);bad[inv[~seen]]=True
 partial_alleles=bool(np.any(seen & bad[inv]))
 n[bad[inv]]=0;b[bad[inv]]=0
 coverage(species,n)
 flip=data['flip'];b[flip]=n[flip]-b[flip]
 if not n.any():return key,n,b,[],('no_complete_coordinate' if partial_alleles else 'empty_observation')
 if not (n>0).all():
  return key,n,b,[],('partial_masked_coordinate' if partial_alleles else 'partial_no_S02')
 if not f2.is_file():return key,n,b,[],'missing_S02'
 with f2.open() as h:base=[l.split()[0].replace('_','') for l in h if l.strip() and not l.startswith('#')]
 if len(base)!=len(set(base)):raise ValueError('Duplicate initial candidate')
 return key,n,b,base,('complete' if base else 'empty_S02')

def from_dir(path,species,*,details=False):
 key,n,b,base,source=read_dir(path,species)
 if n.any():ids,x=features(species,key,n,b,base)
 else:ids,x=[],np.empty((0,62))
 args=(key,ids,x,n,b)
 return (args,source) if details else args

def from_npz(path,species):
 with np.load(path,allow_pickle=False) as a:
  if schemes.canonical(str(a['species'].item()))!=schemes.canonical(species) or str(a['schema'].item())!='expanded37_joint25':
   raise ValueError('Wrong species or feature schema')
  if schemes.canonical(species) not in SPEC and ('reference_id' not in a or a['reference_id'].item()!=db(species)['fingerprint']):
   raise ValueError('External NPZ requires matching reference_id')
  key=str(a['sample'].item());n=a['n'];b=a['b']
  if not key:raise ValueError('Missing sample ID')
  coverage(species,n)
  if b.shape!=n.shape or not np.isfinite(b).all() or (b<0).any() or (b>n).any():raise ValueError('Invalid counts')
  if not n.any():return key,[],np.empty((0,62)),n,b
  if not (n>0).all():
   ids,x=features(species,key,n,b,[])
   return key,ids,x,n,b
  return key,a['ids'].tolist(),a['x'],n,b

def run_one(species,path,scope,mode,is_npz=False,expected=None):
 if schemes.canonical(species) not in SPEC and schemes.lookup(species) is None:return annotate(missing(species,expected or Path(path).name),species,mode)
 if is_npz:
  args=from_npz(path,species)
  source='precomputed' if np.all(args[3]>0) else 'partial_no_S02'
 else:args,source=from_dir(path,species,details=True)
 if expected and expected!=args[0]:raise ValueError('Sample ID mismatch: expected '+expected+', got '+args[0])
 return predict(species,*args,scope=scope,mode=mode,source=source)

def run_manifest(path,scope,mode):
 path=Path(path).resolve()
 with path.open(encoding='utf-8-sig',newline='') as fh:
  records=list(csv.DictReader(fh,delimiter='\t'))
 if not records:raise ValueError('Empty manifest')
 for i,row in enumerate(records,1):
  sp=row.get('species') or NA;k=row.get('sample') or NA
  try:
   if NA in (sp,k):raise ValueError('Missing species or sample')
   if schemes.canonical(sp) not in SPEC and schemes.lookup(sp) is None:out=annotate(missing(sp,k),sp,mode)
   else:
    raw=row.get('path')
    if not raw:raise ValueError('Missing path')
    obj=path.parent/raw
    out=run_one(sp,obj,scope,mode,obj.suffix=='.npz',k)
  except (OSError,ValueError,KeyError,IndexError,ArithmeticError,EOFError) as ex:
   print('manifest row',i,k,ex,file=sys.stderr)
   out=annotate(empty(sp,k,NA,'input_error',type(ex).__name__),sp,mode)
  for r in out:yield dict(r,manifest_row=i)

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--scope',required=True,choices=['locked','full'])
 ap.add_argument('--mode',default='general',choices=['general','weighted'])
 ap.add_argument('--species',help='scheme code or bundled alias')
 ap.add_argument('--db-root',help='reference parent directory for other schemes (or B62_DB_ROOT)')
 g=ap.add_mutually_exclusive_group(required=True)
 g.add_argument('--input',help='preprocessed B62 NPZ')
 g.add_argument('--sample-dir',help='hapMLST directory with s01, optional s02')
 g.add_argument('--manifest',help='TSV with columns sample, species, path')
 ap.add_argument('--out',help='new TSV, default stdout')
 args=ap.parse_args()
 if args.db_root:configure_root(args.db_root)
 if bool(args.species)==bool(args.manifest):ap.error('Use --species for a single input only')
 from threadpoolctl import threadpool_limits
 with threadpool_limits(limits=1):
  if args.manifest:rows=list(run_manifest(args.manifest,args.scope,args.mode))
  else:rows=run_one(args.species,args.input or args.sample_dir,args.scope,args.mode,bool(args.input))
 fh=open(args.out,'x',newline='',encoding='utf-8') if args.out else sys.stdout
 try:
  w=csv.DictWriter(fh,fieldnames=FIELDS+['scheme','reference_id','requested_mode','transfer']+(['manifest_row'] if args.manifest else []),delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(rows)
 finally:
  if args.out:fh.close()
 if any(r['status']=='input_error' for r in rows):return 2
 return 0
if __name__=='__main__':sys.exit(main())

