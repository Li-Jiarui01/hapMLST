"""Check fresh direct-CLI runs, gate projection, and the non-overlap of stress parents."""
from training import *
from collections import Counter
from gate import CUT
from gate_replay import expected
T=Path(sys.argv[2])
if __name__=='__main__':
    base=set((a['species'],a['sample']) for a in tsv(T/'stress.tsv'))
    extra=set((a['species'],a['sample']) for a in tsv(T/'confirm.tsv'))
    assert len(base)==115 and len(extra)==915 and not base&extra
    assert base|extra==set(q for q in te if depth[q]==100)
    print('Parent sample overlap',len(base&extra),'group overlap',len(set(map(group,base))&set(map(group,extra))))
    diag=[]
    for f in sorted((T/'final/raw').glob('*.tsv')):
        raw=tsv(f);r=raw[0]
        sp,k=r['species'],r['sample'];q=sp,k
        arm=r['ranking_mode'];pred={a['ST']:float(a['relative_abundance']) for a in raw}
        assert (float(r['gate_median_depth'])<CUT)==(arm=='linked')
        f1,tv,e,j,lo,nlo=metrics(truth[q],pred)
        if roles[q]=='test':
            g=expected['test',sp,k,arm]
            assert set(pred)==set(g) and max(abs(pred[i]-g[i]) for i in g)<1e-8
        diag.append(dict(species=sp,sample=k,role=roles[q],depth=depth[q],mode=arm,median=r['gate_median_depth'],status=r['status'],F1=f1,TV=tv,exact=e,joint05=j))
    assert len(diag)==10
    write(T/'direct_cli.tsv',diag)
    print('Direct CLI PASS',len(diag),Counter(r['mode'] for r in diag))
    tab=tsv(T/'auto_replay.tsv')
    h=[a for a in tab if a['panel']=='test']
    print('test resolved joint',sum(int(a['joint05']) for a in h if a['status']=='estimated'),len(h))
    print('complete cases',Counter(a['status'] for a in h))
    print('reason',Counter(a['gate_reason'] for a in h))
    c=tsv(T/'auto_predictions.tsv')
    assert len(c)==3396
    assert all(a['arm']=='fixed' for a in c if int(a['depth'])==100)
    assert all(a['arm']=='linked' for a in c if int(a['depth'])<=30)
    print('CV and locked depth routing PASS')
    print('medians',[(d,min(v),max(v)) for d in sorted(set(depth.values())) for v in [[float(a['median']) for a in c if int(a['depth'])==d]]])
