"""Verify released functions against independently recorded performance outputs."""
from readlink_call import *
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
W=Path(sys.argv[1]);dbroot=Path(sys.argv[2])
def table(n):return list(csv.DictReader(open(W/n),delimiter='\t'))
def one(key):
    sp,k=key;tag=sp+'__'+k
    with np.load(W/'archive_features'/(tag+'.npz')) as ar:
        a={z:ar[z] for z in ar.files}
    with np.load(W/'archive'/(tag+'.npz')) as ar:f=[ar[z] for z in ['i','s','v']]
    out=[]
    for mode in ['fixed','linked']:
        t=time.perf_counter()
        rows=predict(sp,k,a.copy(),mode,f,dbroot)
        z=time.perf_counter()-t
        gold=targets[mode][key]
        assert {r['ST'] for r in rows}==set(gold)
        assert max(abs(gold[r['ST']]-r['relative_abundance']) for r in rows)<1e-8
        out.extend(rows)
        if mode=='fixed':fixed=z
    perf=dict(species=sp,sample=k,bam=str(a['bam']),extract=round(float(a['extract']),5),
        count_features=round(float(a['ts']),5),link_features=round(float(a['tl']),5),
        fixed_fit_qc=round(fixed,5),linked_fit_qc=round(z,5),overlap=int(a['merged']),conflict=int(a['conflicts']))
    return out,perf
targets={'fixed':{(r['species'],r['sample']):json.loads(r['pred']) for r in table('test_posthoc.tsv') if r['model']=='sameinput_fragment'},
         'linked':{(r['species'],r['sample']):json.loads(r['pred']) for r in table('test_scores.tsv') if r['model']=='final'}}
if __name__=='__main__':
    assert len(targets['fixed'])==1080 and set(targets['fixed'])==set(targets['linked'])
    with ProcessPoolExecutor(12) as pool:res=list(pool.map(one,sorted(targets['linked']),chunksize=4))
    rows=[r for batch,p in res for r in batch]
    perf=[p for batch,p in res]
    for name,data in [('holdout_calls',rows),('timings',perf)]:
        with (W/(name+'.tsv')).open('w',newline='') as fh:
            w=csv.DictWriter(fh,list(data[0]),delimiter='\t',lineterminator='\n')
            w.writeheader();w.writerows(data)
    print('holdout candidate IDs and abundance PASS',len(res))
    print(Counter({(r['model'],r['sample'],r['species']):r['status'] for r in rows}.values()))
    for mode in sorted(set(r['model'] for r in rows)):
        sel={(r['species'],r['sample']):r for r in rows if r['model']==mode}
        print(mode,Counter(r['status'] for r in sel.values()),'no link',sum(r['selected_discriminating_linked']==0 for r in sel.values()))
    for fields in [('extract','count_features','fixed_fit_qc'),('extract','count_features','link_features','linked_fit_qc')]:
        print(fields,np.quantile([sum(r[f] for f in fields) for r in perf],[.5,.9]))
    times=[float(l.split()[3]) for file in ('map.log','remap.log') for l in (W/file).read_text().splitlines() if not l.startswith('planned')]
    print('map n median p90',len(times),np.quantile(times,[.5,.9]))

