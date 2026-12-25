"""Replay every held-out BAM and RC1 remapped BAM. Check calls independently against the two reference branches."""
from readlink_call import *
from training import roles,depth,truth,metrics,group,tsv,write,ProcessPoolExecutor
from collections import Counter
W,T,dbroot=map(Path,sys.argv[1:4])
expected={}
for view in ['test','fastq']:
    for suffix,model,arm in [('scores','final','linked'),('posthoc','sameinput_fragment','fixed')]:
        for r in tsv(W/(view+'_'+suffix+'.tsv')):
            if r['model']==model:expected[view,r['species'],r['sample'],arm]=json.loads(r['pred'])
def replay(task):
    view,sp,k=task
    folder='archive' if view=='test' else 'remapped'
    with np.load(W/folder/(sp+'__'+k+'.npz')) as z:
        bam=str(z['bam'])
    t=time.perf_counter()
    rows=call_bam(sp,k,bam,dbroot)
    sec=time.perf_counter()-t
    arm=rows[0]['ranking_mode']
    pred={v['ST']:v['relative_abundance'] for v in rows}
    ref=expected[view,sp,k,arm]
    assert set(pred)==set(ref) and max(abs(v-ref[i]) for i,v in pred.items())<1e-8,(sp,k,arm)
    f,tv,e,j,lo,nlo=metrics(truth[sp,k],pred)
    for v in rows:v.update(panel=view)
    return rows,dict(panel=view,species=sp,sample=k,depth=depth[sp,k],role=roles[sp,k],group=group((sp,k)),
        F1=f,TV=tv,exact=e,joint05=j,minor_hit=lo,minor_total=nlo,seconds=round(sec,4),pred=json.dumps(pred,sort_keys=True),
        **{u:rows[0][u] for u in ('ranking_mode','gate_reason','gate_median_depth','gate_breadth','gate_discriminating','gate_fraction','status')})
if __name__=='__main__':
    tasks=sorted(set(q[:3] for q in expected))
    assert len(tasks)==1175
    with ProcessPoolExecutor(18) as ex:
        results=[]
        for i,v in enumerate(ex.map(replay,tasks,chunksize=3)):
            results.append(v)
            if i%150==0:print(i,flush=True)
    write(T/'auto_calls.tsv',[row for rows,_ in results for row in rows])
    write(T/'auto_replay.tsv',[a for _,a in results])
    for view in ['test','fastq']:
        z=[r for _,r in results if r['panel']==view]
        print(view,len(z),Counter(v['ranking_mode'] for v in z),Counter(v['status'] for v in z),np.median([v['seconds'] for v in z]))
    print('PASS',len(tasks))
