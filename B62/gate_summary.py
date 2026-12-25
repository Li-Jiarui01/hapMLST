"""Retrospective comparison on paired RC1 predictions; held-out calls must match the CLI replay."""
from training import *
from gate import screen,decide,CUT
from collections import defaultdict
from coverage_qc import coordinates
T=Path(sys.argv[2])
def details(q):
    sp,k=q
    with np.load(W/'archive_features'/('%s__%s.npz'%q)) as a:
        g=decide(screen(sp,a['n']),a['m'],a['h'])
        return q,g
def table(x):
    def total(m):return sum(float(a[m]) for a in x)
    return dict(n=len(x),linked=sum(a['arm']=='linked' for a in x),F1=round(total('F1')/len(x),6),
        TV=round(total('TV')/len(x),6),exact=int(total('exact')),joint05=int(total('joint05')),
        minor_hit=int(total('minor_hit')),minor_total=int(total('minor_total')))
def boot(qs,dd,ref):
    rng=np.random.RandomState(20261223)
    r=np.zeros((4000,5))
    for sp in sorted(set(q[0] for q in qs)):
        cl=defaultdict(lambda:np.zeros(5))
        for q in qs:
            if q[0]==sp:
                a=dd[q]['auto'];b=dd[q][ref]
                cl[group(q)]+=np.array([float(a[v])-float(b[v]) for v in metrics4]+[1])
        x=np.stack(list(cl.values()))
        for i in range(0,len(r),100):r[i:i+100]+=x[rng.randint(len(x),size=(100,len(x)))].sum(1)
    return np.quantile(r[:,:4]/r[:,[4]],[.025,.975],axis=0)
metrics4=['F1','TV','exact','joint05']
if __name__=='__main__':
    with ProcessPoolExecutor(12) as pool:info=dict(pool.map(details,sorted(roles),chunksize=8))
    by=defaultdict(lambda:defaultdict(dict))
    for panel in ['test','fastq','cv']:
        if panel=='cv':
            for r in tsv(W/'cv_scores.tsv'):
                if r['model']=='sites':continue
                q=r['species'],r['sample'];by[panel][q][r['model']]=dict(r,arm=r['model'])
        else:
            for f,label,arm in [('scores','final','linked'),('posthoc','sameinput_fragment','fixed')]:
                for r in tsv(W/(panel+'_'+f+'.tsv')):
                    if r['role']=='test' and r['model']==label:by[panel][r['species'],r['sample']][arm]=dict(r,arm=arm)
    replay={(a['panel'],a['species'],a['sample']):a for a in tsv(T/'auto_replay.tsv')}
    sm=[];ci=[];score=[];sens=[];trans=[]
    for panel,d in by.items():
        for q,a in d.items():
            assert set(a)=={'linked','fixed'}
            g=info[q] if panel=='cv' else replay[(panel,)+q]
            a['auto']=a[g['ranking_mode']]
            if panel!='cv':
                assert abs(float(g['TV'])-float(a['auto']['TV']))<1e-8
                assert abs(float(g['F1'])-float(a['auto']['F1']))<1e-8
            score.append(dict(panel=panel,species=q[0],sample=q[1],depth=depth[q],fold=folds[q],arm=g['ranking_mode'],
                median=g['gate_median_depth'],reason=g['gate_reason'],**{v:a['auto'][v] for v in metrics4+['minor_hit','minor_total','pred']}))
        assert len(d)==dict(test=1080,fastq=57,cv=2259)[panel]
        sub={'all':sorted(d)}
        for q in sorted(d):
            for key in [str(depth[q])+'x',q[0],q[0]+'_'+str(depth[q])+'x','below100' if depth[q]<100 else 'high']:
                sub.setdefault(key,[]).append(q)
        for layer,qs in sub.items():
            if layer=='high':continue
            for v in ('fixed','linked','auto'):
                r=dict(panel=panel,layer=layer,method=v,**table([d[q][v] for q in qs]));sm.append(r)
                if layer in ('all','10x','20x','100x','below100'):print(*r.values(),flush=True)
            for ref in ('fixed','linked'):
                a=[d[q]['auto'] for q in qs];b=[d[q][ref] for q in qs]
                changes=[(json.loads(x['pred']),json.loads(y['pred'])) for x,y in zip(a,b)]
                tr=dict(panel=panel,layer=layer,vs=ref,
                    changed_ST=sum(set(x)!=set(y) for x,y in changes),
                    joint_gain=sum(int(x['joint05'])>int(y['joint05']) for x,y in zip(a,b)),
                    joint_loss=sum(int(x['joint05'])<int(y['joint05']) for x,y in zip(a,b)))
                trans.append(tr)
                if panel=='cv' and layer in ('all','10x','100x','below100'):
                    zz=boot(qs,d,ref)
                    for i,m in enumerate(metrics4):
                        ci.append(dict(layer=layer,vs=ref,outcome=m,delta=np.mean([float(x[m])-float(y[m]) for x,y in zip(a,b)]),low=zz[0,i],high=zz[1,i]))
        for threshold in (40,50,60,62,65,70,75,80,85,90,100):
            x=[d[q]['linked' if float(info[q]['gate_median_depth'])<threshold else 'fixed'] for q in sorted(d)]
            sens.append(dict(panel=panel,cut=threshold,**table(x)))
    for name,z in [('summary',sm),('paired',trans),('ci',ci),('cutoff',sens),('auto_predictions',score)]:write(T/(name+'.tsv'),z)
    print('PASS',flush=True)
