from readlink_call import *
from concurrent.futures import ProcessPoolExecutor
from linkmath import mismatch,phase_features
import collections
W=Path(sys.argv[1]);dbroot=Path(sys.argv[2])
def table(n):return list(csv.DictReader(open(W/n),delimiter='\t'))
def test_toy():
    # Two observationally identical marginals, different physical phasing.
    sp='ecoli'
    d=b62.db(sp);first,inv,_=coordinates(sp)
    n=np.ones(len(inv),int)*2
    # Find two actual coordinates whose four patterns occur in the scheme.
    cols=[i for i in first[:180] if (inv==inv[i]).sum()==1]
    raw=d['X'][:,cols].toarray().astype('u1')^d['flip'][cols].astype('u1')
    for j in range(1,len(cols)):
        for k in range(j):
            g=raw[:,j]*2+raw[:,k]
            if len(set(g))==4:break
        if len(set(g))==4:break
    assert len(set(g))==4
    sel=[cols[j],cols[k]]
    ids=[d['labels'][np.where(g==i)[0][0]] for i in range(4)]
    _,bases=layout(sp,dbroot)
    A,B=bases[sel]
    c,e=A%4+1,B%4+1
    f=[np.array([0,0,1,1]),inv[sel*2]]
    u=f+[np.array([c,e,A,B])];v=f+[np.array([c,B,A,e])]
    assert all(np.array_equal(s,t) for s,t in zip(counts(sp,dbroot,u),counts(sp,dbroot,v)))
    m,h=mismatch(sp,dbroot,ids,u,n);alt,_=mismatch(sp,dbroot,ids,v,n)
    assert np.array_equal(m.argmin(1),[0,3]) and np.array_equal(alt.argmin(1),[1,2])
    assert (phase_features(m,np.ones(2),np.ones((4,62)))==0).all()
    print('phase parity, allele collapses, singleton fallback PASS',flush=True)
def test_empty():
    with tempfile.TemporaryDirectory() as tmp:
        bam=Path(tmp)/'empty.bam'
        names=sorted(set(c for c,l,r in b62.db('ecoli')['regions']))
        with pysam.AlignmentFile(str(bam),'wb',header={'SQ':[{'SN':s,'LN':9000000} for s in names]}):pass
        pysam.index(str(bam))
        assert call_bam('ecoli','empty',bam,dbroot)[0]['status']=='no_coverage'
        print('zero coverage PASS',flush=True)
def verify(pair):
    key,row=pair
    sp,k=key
    tag=sp+'__'+k
    with np.load(W/'remapped_features'/(tag+'.npz')) as a:
        raw=call_bam(sp,k,str(a['bam']),dbroot,mode)
    pred={r['ST']:float(r['relative_abundance']) for r in raw}
    goal=json.loads(row['pred'])
    assert set(pred)==set(goal) and max(abs(pred[i]-goal[i]) for i in pred)<1e-8,key
    return raw
if __name__=='__main__':
    test_toy();test_empty()
    mode='linked' if len(sys.argv)==3 else sys.argv[3]
    fq={(r['species'],r['sample']):r for r in table('fastq_scores.tsv') if r['model']=='final'}
    if mode=='fixed':fq={(r['species'],r['sample']):r for r in table('fastq_posthoc.tsv') if r['model']=='sameinput_fragment'}
    assert len(fq)==95
    with ProcessPoolExecutor(12) as pool:res=list(pool.map(verify,sorted(fq.items())))
    rows=[r for v in res for r in v]
    with open(W/(mode+'_calls.tsv'),'w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
    print('CLI core from new BAM vs scoring code',len(res),'PASS',collections.Counter(r[0]['status'] for r in res),flush=True)

