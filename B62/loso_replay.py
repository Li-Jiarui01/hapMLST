"""Independent BAM replay. Substitute fold trees in isolated validation workers only."""
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
from collections import Counter
import readlink_call as rc
from readlink_call import *
from training import tsv,write
W,O,D=map(Path,sys.argv[1:4])
@lru_cache(None)
def weights(panel,sp):
    def read(view):
        p=O/'validation_models'/('%s_%s_%s.json'%(panel,sp,view))
        b62.check(p,hashes[panel,sp,view])
        return json.loads(p.read_text())
    return read('sites'),read('z')
def replay(r):
    panel,sp,k=r['panel'],r['species'],r['sample']
    with np.load(W/'archive'/(sp+'__'+k+'.npz')) as z:bam=str(z['bam'])
    fixed,linked=weights(panel,sp)
    def general(scope,s,style):
        assert (scope,s,style)==('locked',sp,'general')
        return fixed
    with patch.object(b62,'model',general),patch.object(rc,'models',lambda:(conf,None,linked)):
        calls=rc.call_bam(sp,k,bam,D)
    row=calls[0]
    assert (row['ranking_mode'],row['gate_reason'])==(r['arm'],r['reason'])
    pred={c['ST']:c['relative_abundance'] for c in calls}
    target=json.loads(r['pred'])
    assert set(pred)==set(target),(panel,sp,k,pred,target)
    err=max(abs(pred[i]-target[i]) for i in pred)
    assert err<1e-8,(panel,sp,k,err)
    return dict(panel=panel,species=sp,sample=k,arm=r['arm'],status=row['status'],confidence=row['sample_confidence'],
                max_abs_difference=err,matched=1)
if __name__=='__main__':
    conf=rc.models()[0]
    assert conf['alpha']==conf['weight']==1
    hashes={(r['panel'],r['fold'],r['view']):r['tree_sha256'] for r in tsv(O/'fits.tsv') if r['method']=='loso'}
    assert len(hashes)==16
    tasks=tsv(O/'predictions.tsv')
    with ProcessPoolExecutor(18) as pool:
        rows=[]
        for row in pool.map(replay,tasks,chunksize=6):
            rows.append(row)
            if len(rows)%500==0:print(len(rows))
    assert len(rows)==3339
    write(O/'loso_replay.tsv',rows)
    print(Counter((r['panel'],r['status']) for r in rows))
    print('PASS replay',len(rows),'max abs difference',max(r['max_abs_difference'] for r in rows))
