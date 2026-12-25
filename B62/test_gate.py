"""Deterministic gate, support, sparse-coverage and no-call checks."""
from readlink_call import *
from gate import *
from pathlib import Path
from training import write,tsv
import unittest
W,T,D=map(Path,sys.argv[1:4])
class GateTests(unittest.TestCase):
    def setUp(self):
        self.sp='ecoli'
        self.n=np.full(len(b62.db(self.sp)['col']),10,dtype=int)
    def test_bounds(self):
        for dep,reason in [(0,'no_coverage'),(4,'sparse_depth'),(5,'evaluate_linkage'),(39,'evaluate_linkage'),(40,'high_depth'),(100,'high_depth')]:
            self.assertEqual(screen(self.sp,np.full_like(self.n,dep))['gate_reason'],reason)
    def test_coverage(self):
        first,inv,locus=coordinates(self.sp)
        self.n[locus[inv]==0]=0
        self.assertEqual(screen(self.sp,self.n)['gate_reason'],'missing_locus')
        self.n[:]=10
        self.n[inv%4==0]=0
        self.assertEqual(screen(self.sp,self.n)['gate_reason'],'low_breadth')
        self.n[self.n>0]=100
        self.assertEqual(screen(self.sp,self.n)['gate_median_depth'],100)
    def test_support(self):
        info=screen(self.sp,self.n)
        for count,total,expected in [(0,0,'fixed'),(19,19,'fixed'),(20,20,'linked'),(20,200,'linked'),(20,201,'fixed')]:
            m=np.zeros((total,2));m[:count,1]=1;h=np.full(total,2)
            self.assertEqual(decide(info,m,h)['ranking_mode'],expected)
        self.assertEqual(decide(info,m,np.ones(total))['ranking_mode'],'fixed')
    def test_no_coverage(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=str(Path(tmp)/'q.bam')
            chrom=sorted(set(s[0] for s in b62.db(self.sp)['regions']))
            with pysam.AlignmentFile(p,'wb',header={'SQ':[{'SN':v,'LN':10000000} for v in chrom]}):pass
            pysam.index(p)
            row=call_bam(self.sp,'empty',p,D)[0]
            self.assertEqual((row['ranking_mode'],row['status']),('none','no_coverage'))
    def test_partial_bam_observations(self):
        key='Uniform2ST_10x_rep3'
        with np.load(W/'archive'/('ecoli__'+key+'.npz')) as ar:
            f=[ar[i] for i in ('i','s','v')]
        _,inv,loc=coordinates(self.sp)
        cases=[('missing_locus',loc[f[1]]!=0),('low_breadth',f[1]%4!=0)]
        for reason,mask in cases:
            ff=tuple(i[mask] for i in f)
            n,b=counts(self.sp,D,ff)
            result=call_auto(self.sp,'opaque',D,n,b,ff,screen(self.sp,n))
            self.assertEqual(result[0]['gate_reason'],reason)
            self.assertEqual(result[0]['ranking_mode'],'fixed')
            self.assertAlmostEqual(sum(r['relative_abundance'] for r in result),1.)
if __name__=='__main__':unittest.main(argv=sys.argv[:1],verbosity=2)
