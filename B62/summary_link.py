from training import *
from collections import defaultdict
def read(part):
    tbl=defaultdict(dict)
    for src in ['scores','posthoc']:
        for a in tsv(W/(part+'_'+src+'.tsv')):
            if a['role']!='test':continue
            q=a['species'],a['sample']
            name=a['model'] if src=='posthoc' else a['model']+str(int(float(a['alpha'])))
            tbl[name][q]=a
    return tbl
def avg(d,qs):
    x=[d[q] for q in qs]
    def total(u):return sum(float(a[u]) for a in x)
    return dict(n=len(qs),F1=round(total('F1')/len(qs),6),TV=round(total('TV')/len(qs),6),
        exact=int(total('exact')),joint05=int(total('joint05')),minor_hits=int(total('minor_hit')),minor_n=int(total('minor_total')))
def boot(a,b,qs):
    # Whole truth sets are resampled within species.
    rng=np.random.RandomState(20261223)
    k=['F1','TV','exact','joint05']
    r=np.zeros((4000,len(k)+1))
    for s in sorted(set(q[0] for q in qs)):
        groups=defaultdict(lambda:np.zeros(len(k)+1))
        for q in qs:
            if q[0]==s:groups[group(q)]+=np.array([float(a[q][v])-float(b[q][v]) for v in k]+[1])
        c=np.vstack(list(groups.values()))
        for j in range(0,len(r),100):
            r[j:j+100]+=c[rng.randint(len(c),size=(100,len(c)))].sum(1)
    ci=np.quantile(r[:,:-1]/r[:,[-1]],[.025,.975],axis=0)
    return [dict(outcome=m,delta=round(np.mean([float(a[q][m])-float(b[q][m]) for q in qs]),6),low=round(ci[0,i],6),high=round(ci[1,i],6)) for i,m in enumerate(k)]
allrows=[];intervals=[]
for part in ['test','fastq']:
    tbl=read(part)
    bench=tbl['locked_B620']
    qs=sorted(bench)
    assert len(qs)==(57 if part=='fastq' else 1080)
    assert all(set(z)==set(qs) for z in tbl.values())
    for name,d in tbl.items():
        for sub,subq in [('all',qs)]+[(s,[q for q in qs if q[0]==s]) for s in sorted(set(q[0] for q in qs))]+[(str(j)+'x',[q for q in qs if depth[q]==j]) for j in (20,100)]:
            row=dict(panel=part,layer=sub,method=name,**avg(d,subq))
            allrows.append(row)
            if sub=='all' or (part=='test' and name in ('final1','locked_B620','sameinput_fragment')):print(*row.values())
    if part=='test':
        for u,v in [('final1','locked_B620'),('final1','sites0'),('sameinput_fragment','locked_B620'),('link0','shuffle0'),('historical_fragment','historical_source')]:
            for z in boot(tbl[u],tbl[v],qs):
                intervals.append(dict(method=u,baseline=v,**z))
        print('candidate hits',sum(int(r['candidate_hit']) for r in bench.values()),sum(int(r['truth_n']) for r in bench.values()))
        for n in ['final1','sameinput_fragment','historical_fragment']:
            print('flags',n,Counter(r['flag'] for r in tbl[n].values()))
    else:
        original=read('test')
        for n in ['locked_B620','final1','sameinput_fragment']:
            dif=[q for q in qs if set(json.loads(tbl[n][q]['pred']))!=set(json.loads(original[n][q]['pred']))]
            print('re-map set changes',n,len(dif))
write(W/'comparison.tsv',allrows);write(W/'CI.tsv',intervals)

