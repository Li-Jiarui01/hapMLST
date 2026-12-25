"""Score frozen model outputs using exactly the shipped quality and reporting policy."""
import sim_breadth as sim
from sim_breadth import HERE,np,sys,csv,collections,json,b62,Path,SCENARIOS
from coverage_qc import grade,NA
from concurrent.futures import ProcessPoolExecutor
def table(p,rows):
 with open(p,'w',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(rows)
def one(row):
 sp,k,case,ids,a,b=row
 nn,bb,keys,base=sim.src[sp];ix=lookup[sp,k]
 n=nn[ix]*sim.mask(sp,k,case,nn[ix])
 depth,design,truth=meta[sp,k]
 true={s:v/sum(truth.values()) for s,v in truth.items()}
 out=[]
 for mode,items in (('general',a),('weighted',b)):
  mid=b62.model_id('locked',mode,sp)
  raw=[dict(species=sp,sample=k,model=mid,ST=z,prob=p,relative_abundance=w,sample_flag=flag) for z,p,w,flag in items]
  v={i['ST']:i['relative_abundance'] for i in raw}
  assert len(items)==len(v)
  if n.any():assert v and abs(sum(v.values())-1)<1e-8 and min(v.values())>=0
  # Check unmodified simulation against the original B62 reference.
  if case=='native' and mode=='general':
   assert set(gold[sp,k])==set(v),(sp,k,case,set(gold[sp,k]),set(v))
   assert max(abs(gold[sp,k][i]-v[i]) for i in v)<1e-8
  status=('complete' if base[ix] else 'empty_S02') if case in ('native','as_received') and (n>0).all() else ('missing_S02' if case=='control_no_S02' and (n>0).all() else 'partial_no_S02')
  if not n.any():status='empty_observation'
  rr=grade(sp,k,mid,b62.db(sp),n,raw,status)
  top=rr[0];report=top['status']=='estimated'
  assert report==all(r['resolved_ST']!=NA for r in rr)
  exact=int(set(v)==set(true));hit=len(set(v)&set(true));f1=2*hit/(len(v)+len(true))
  tv=.5*sum(abs(v.get(j,0.)-true.get(j,0.)) for j in set(v)|set(true)) if v else None
  joint=int(exact and tv<=.050000001)
  for r in rr:
   r.update(correct=int(r['ST'] in true),scenario=case,mode=mode,truth_fraction=true.get(r['ST'],0) if r['ST']!=NA else NA)
  out.append((rr,dict(mode=mode,scenario=case,species=sp,sample=k,depth=depth,design=design,breadth=top['breadth'],loci=top['covered_loci'],confidence=top['sample_confidence'],status=top['status'],reason=';'.join(sorted(set(r['confidence_reason'] for r in rr))),reference_tie=int(any(r['tie_source'] in ('reference','both') for r in rr)),coverage_tie=int(any(r['tie_source'] in ('coverage','both') for r in rr)),report=+report,raw_F1=f1,raw_TV=tv,raw_exact=exact,raw_joint05=joint,reported_F1=f1*report,reported_joint05=joint*report,raw_K=len(v),truth_K=len(true))))
 return out
def summarize(mode,case,sub,rs):
 def avg(col):return round(sum(r[col] for r in rs)/len(rs),7)
 def ratio(x,n):return round(x/n,7) if n else ''
 nr=sum(r['report'] for r in rs);jj=sum(r['reported_joint05'] for r in rs)
 obs=[r['raw_TV'] for r in rs if r['raw_TV']!=None]
 return dict(mode=mode,scenario=case,subset=sub,n=len(rs),mean_breadth=avg('breadth'),reported=nr,report_rate=avg('report'),raw_F1=avg('raw_F1'),raw_TV=ratio(sum(obs),len(obs)),raw_exact=avg('raw_exact'),raw_joint05=avg('raw_joint05'),all_F1=avg('reported_F1'),joint_n=jj,all_joint05=avg('reported_joint05'),among_reported_joint05=ratio(jj,nr),among_reported_TV=ratio(sum(r['raw_TV'] for r in rs if r['report']),nr),reference_tie_n=sum(r['reference_tie'] for r in rs),coverage_tie_n=sum(r['coverage_tie'] for r in rs),**{g:sum(r['confidence']==g for r in rs) for g in ('high','moderate','low','unresolved','unavailable')})
if __name__=='__main__':
 sim.load()
 lookup={(sp,str(k)):i for sp,z in sim.src.items() for i,k in enumerate(z[2])}
 meta={(sp,k):(dep,m,t) for sp,k,dep,m,t,*_ in map(json.loads,open(HERE.parent/'reference/holdout.jsonl'))}
 gold=collections.defaultdict(dict)
 for r in csv.DictReader(open(HERE.parent/'reference/holdout_B_ST.tsv'),delimiter='\t'):gold[r['species'],r['sample']][r['ST']]=float(r['abundance'])
 paths=Path(sys.argv[2]);paths.mkdir(exist_ok=True,parents=True)
 pred=list(map(json.loads,open(sys.argv[1])))
 assert len(pred)==len(set(tuple(r[:3]) for r in pred))==len(meta)*len(SCENARIOS)
 # As deployed, skip S02 on inherently incomplete inputs, including 2 native samples.
 for sp,k,case,ids,a,b in list(pred):
  if case not in ('native','control_no_S02'):continue
  complete=bool((sim.src[sp][0][lookup[sp,k]]>0).all())
  if (case=='native')==complete:pred.append([sp,k,'as_received',ids,a,b])
 SCENARIOS.insert(1,'as_received')
 assert len(pred)==len(meta)*len(SCENARIOS)
 with ProcessPoolExecutor(12) as pool:rows=[x for pair in pool.map(one,pred,chunksize=48) for x in pair]
 by_st=[r for rr,_ in rows for r in rr]
 import gzip
 with gzip.GzipFile(filename=str(paths/'calls.tsv.gz'),mode='wb',mtime=0) as gz:
  import io
  with io.TextIOWrapper(gz,encoding='utf-8',newline='') as f:
   w=csv.DictWriter(f,list(by_st[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(by_st)
 rows=[x for _,x in rows]
 bins=collections.defaultdict(list)
 for r in by_st:
  if r['ST']!=NA:
   for group in [r['scenario'],'pooled_stress_only'] if r['scenario'] not in ('native','as_received','control_no_S02') else [r['scenario']]:
    bins[r['mode'],group,r['confidence']].append(r)
 tall=[]
 for (mode,case,g),lst in sorted(bins.items()):
  tall.append(dict(mode=mode,scenario=case,confidence=g,calls=len(lst),correct=sum(r['correct'] for r in lst),precision=np.mean([r['correct'] for r in lst]),mae_called=np.mean([abs(r['relative_abundance']-r['truth_fraction']) for r in lst])))
 table(paths/'confidence.tsv',tall)
 table(paths/'samples.tsv',rows)
 summ=[]
 for mode in ('general','weighted'):
  sub=[r for r in rows if r['mode']==mode]
  for case in SCENARIOS:
   a=[r for r in sub if r['scenario']==case];assert len(a)==1080
   summ.append(summarize(mode,case,'all',a))
   for col in ('species','confidence','depth'):
    for value in sorted(set(r[col] for r in a)):
     summ.append(summarize(mode,case,col+'='+str(value),[r for r in a if r[col]==value]))
 table(paths/'summary.tsv',summ)
 print('PASS',len(rows),'including controls; raw unmodified B vs frozen reference 1080/1080')

