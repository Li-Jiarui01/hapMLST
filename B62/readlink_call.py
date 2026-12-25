"""hapMLST read-linkage candidate. FASTQ pair or coordinate-sorted indexed BAM."""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
import argparse,tempfile,schemes
from fragments import *
from mapping import align
from linkmath import FEATURES,quantify,score_model,mismatch
from make_panel import build
from gate import screen,decide
from linkmath import phase_features
from coverage_qc import grade,empty,coverage
@lru_cache(None)
def models():
    d=ROOT/'models'/'readlink'
    def read(n):return json.loads((d/n).read_text())
    conf=read('lock.json')
    if conf['features']!=FEATURES:raise ValueError('Incorrect model schema')
    for fn,sha in conf['files'].items():b62.check(d/fn,sha)
    return conf,read('sites.json'),read('z.json')
def predict(sp,k,a,mode='linked',f=None,dbroot=None):
    if mode=='fixed':
        p=b62.probabilities(a['x'],b62.model('locked',sp,'general'))
        w=0.
        chosen=b62.select(p)
        ids=a['ids'][chosen]
        m,h=mismatch(sp,dbroot,ids,f,a['n'])
        ab,flag,nlink=quantify(sp,ids,np.arange(len(ids)),a['n'],a['b'],m,h,1.)
        mid='readlink/fixed'
        a['nlinked']=int((h>=2).sum())
        alpha=1.
    else:
        conf,site,linked=models()
        w=conf['weight'] if a['nlinked']>0 else 0.
        p=score_model(np.column_stack([a['x'],a['z']]),linked) if w==1. else score_model(a['x'],site)
        if 0<w<1:p=(1-w)*p+w*score_model(np.column_stack([a['x'],a['z']]),linked)
        chosen=b62.select(p)
        alpha=conf['alpha']
        ab,flag,nlink=quantify(sp,a['ids'],chosen,a['n'],a['b'],a['m'],a['h'],alpha)
        mid='readlink/locked' if w else 'readlink/site_fallback'
    raw=[dict(species=sp,sample=k,model=mid,ST=a['ids'][i],prob=float(p[i]),relative_abundance=float(v),sample_flag=flag) for i,v in zip(chosen,ab)]
    rows=grade(sp,k,mid,b62.db(sp),a['n'],raw,'complete' if a['n'].all() else 'partial_no_S02')
    for r in rows:
        r.update(linked_fragments=int(a['nlinked']),selected_discriminating_linked=nlink,
            link_weight=w,fragment_abundance_weight=alpha if nlink else 0.,
            n_candidates=len(a['ids']),reference_id=b62.db(sp)['fingerprint'])
    return rows
def call_auto(sp,k,dbroot,n,b,f,info):
    ids,x=b62.features(sp,k,n,b,initial(sp,n,b))
    a=dict(ids=np.array(ids),x=x,n=n,b=b)
    if info['gate_reason']=='evaluate_linkage':
        m,h=mismatch(sp,dbroot,ids,f,n)
        info=decide(info,m,h)
        if info['ranking_mode']=='linked':
            a.update(m=m,h=h,z=phase_features(m,h,x),nlinked=int((h>=2).sum()))
    rows=predict(sp,k,a,info['ranking_mode'],f,dbroot)
    for row in rows:row.update(info)
    return rows

def prepare(sp,dbroot):
    root=Path(dbroot).resolve()
    if os.environ.get('B62_DB_ROOT')!=str(root):
        b62.configure_root(root)
        layout.cache_clear()
    sp=schemes.canonical(sp)
    layout(sp,root)
    return sp,root

def call_bam(sp,k,bam,dbroot,mode='auto'):
    sp,dbroot=prepare(sp,dbroot)
    rows=_call_bam(sp,k,bam,dbroot,mode)
    return b62.annotate(rows,sp,mode)

def _call_bam(sp,k,bam,dbroot,mode):
    if mode not in ('auto','linked','fixed'):raise ValueError('Unknown ranking mode')
    f=fragments(bam,sp,dbroot)
    n,b=counts(sp,dbroot,f)
    if not n.any():
        rows=empty(sp,k,'readlink/fixed' if mode=='fixed' else 'readlink/locked','no_coverage','no_coverage',coverage(sp,n),'empty_observation')
        rows[0].update(linked_fragments=0,selected_discriminating_linked=0,link_weight=0.,fragment_abundance_weight=0.,n_candidates=0,reference_id=b62.db(sp)['fingerprint'])
        if mode=='auto':rows[0].update(screen(sp,n),model='readlink/auto')
        return rows
    if mode=='auto':return call_auto(sp,k,dbroot,n,b,f,screen(sp,n))
    if mode=='fixed':
        ids,x=b62.features(sp,k,n,b,initial(sp,n,b))
        a=dict(ids=np.array(ids),x=x,n=n,b=b)
    else:
        a=build(sp,k,dbroot,n,b,f,False)
    return predict(sp,k,a,mode,f,dbroot)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--species',required=True,help='Scheme alias, registered database name, or custom subdirectory under --db-root')
    parser.add_argument('--sample',required=True)
    parser.add_argument('--db-root',required=True,type=Path)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--bam',type=Path)
    source.add_argument('--fastq',type=Path,nargs=2)
    parser.add_argument('--mode',choices=['auto','linked','fixed'],default='auto',help='auto gates reranking on measured depth and fragment support (default)')
    parser.add_argument('--threads',type=int,default=3)
    parser.add_argument('--out',type=Path,required=True)
    opt=parser.parse_args()
    if opt.out.exists():parser.error('Use a new output filename')
    if opt.threads<1:parser.error('Specify at least one thread')
    try:
        opt.species,opt.db_root=prepare(opt.species,opt.db_root)
    except (OSError,ValueError) as exc:
        parser.error(str(exc))
    with tempfile.TemporaryDirectory() as temp:
        bam=opt.bam
        if opt.fastq:
            bam=Path(temp)/'sample.bam'
            align(opt.db_root/b62.db(opt.species)['code']/'ref.fna',*opt.fastq,bam,threads=opt.threads)
        try:
            rows=call_bam(opt.species,opt.sample,bam,opt.db_root,opt.mode)
        except (OSError,ValueError) as exc:
            parser.error(str(exc))
        with opt.out.open('x',newline='') as fh:
            w=csv.DictWriter(fh,list(rows[0]),delimiter='\t',lineterminator='\n')
            w.writeheader();w.writerows(rows)
