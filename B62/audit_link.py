import csv,sys,json,hashlib
from pathlib import Path
from collections import Counter
W=Path(sys.argv[1])
def read(n):
    with (W/n).open() as f:return list(csv.DictReader(f,delimiter='\t'))
calls=read('holdout_calls.tsv')
for m,k in [('readlink/fixed','sameinput_fragment'),('readlink/locked','final')]:
    q={(r['species'],r['sample']):r for r in calls if r['model']==m}
    r=[v for v in read('test_posthoc.tsv' if k=='sameinput_fragment' else 'test_scores.tsv') if v['model']==k]
    assert len(r)==1080 and len(q)==1080
    print(m,Counter(v['status'] for v in q.values()),'resolved joint',sum(int(v['joint05']) for v in r if q[v['species'],v['sample']]['status']=='estimated'))
    print('ties',Counter(v['tie_source'] for v in calls if v['model']==m))
    raw=[v for v in read('fastq_posthoc.tsv' if k=='sameinput_fragment' else 'fastq_scores.tsv') if v['model']==k]
    target={v['ST']:float(v['relative_abundance']) for v in read('smoke_fixed.tsv' if k=='sameinput_fragment' else 'smoke.tsv')}
    gold=next(json.loads(v['pred']) for v in raw if v['species']=='ecoli' and v['sample']=='Uniform2ST_20x_rep1')
    assert set(target)==set(gold) and max(abs(target[u]-gold[u]) for u in target)<1e-8
    print('FASTQ CLI identical',len(target))
    pred={(v['species'],v['sample']):json.loads(v['pred']) for v in r}
    dd=[]
    for v in raw:
        if v['role']=='test':
            a=pred[v['species'],v['sample']];b=json.loads(v['pred'])
            dd.append(.5*sum(abs(a.get(u,0)-b.get(u,0)) for u in set(a)|set(b)))
    print('remap vs archive TV',len(dd),sum(dd)/len(dd),max(dd),sum(j>1e-8 for j in dd))

