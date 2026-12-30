"""Scientific invariants and failure modes, runnable with the standard library."""
import csv,io,json,os,sys,tempfile,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from allelepeak.solver import ECData,fit,bootstrap
from allelepeak.native import Native
from allelepeak.diagnostics import write_quant
from allelepeak.collect import alignment_loglik

class CoreTests(unittest.TestCase):
    def make(self,backend='numpy'):
        return ECData([0,2,4],[0,1,1,2],[1.,.5,1.,1.],[100.,20.],[10.,4.,1.,20.],[200.,220.,210.,1e6]).configure(backend,2)
    def test_conservation_and_stopping(self):
        d=self.make();f=fit(d,max_iter=3000)
        self.assertTrue(f.converged);self.assertAlmostEqual(f.counts.sum(),d.N,places=9);self.assertTrue((f.counts>=0).all())
        capped=fit(d,max_iter=1);self.assertFalse(capped.converged)
    def test_identical_copies_keep_unresolved_directions(self):
        d=ECData([0,2],[0,1],[1.,1.],[100.],[0.,0.,0.],[100.,100.,10000.]).configure()
        a=fit(d,initial=[90.,10.,0.]);b=fit(d,initial=[10.,90.,0.])
        self.assertAlmostEqual(a.loglik,b.loglik,places=7)
        self.assertGreater(abs(a.counts[0]-b.counts[0]),70)
        sig=d.signatures();self.assertEqual(sig[0],sig[1])
        reps,states=bootstrap(d,a,n=3,max_iter=100)
        self.assertLess(reps[:,0].std(),1e-4)
        with tempfile.TemporaryDirectory() as td:
            ft=[dict(FeatureID='F1',Start=0,End=100,Type='projected',GroupID='HRU_1'),dict(FeatureID='F2',Start=0,End=100,Type='called',GroupID='HRU_1')]
            st=write_quant(td,'SIM',ft,d,{'nbu':np.zeros(2,int),'candidate':np.ones(2,int)*100,'primary':np.zeros(2,int)},a,reps,states)
            self.assertEqual(st['structurally_unresolved_features'],2)
            with open(Path(td)/'SIM.quant.tsv') as handle:
                rows=list(csv.DictReader(handle,delimiter='\t'))
            self.assertTrue(all(r['EM_SD']=='NA' for r in rows))
    def test_native_equivalence(self):
        try:Native()
        except OSError:self.skipTest('Native kernel is not built.')
        a=self.make('numpy');b=self.make('cpp')
        x=fit(a,max_iter=3000);y=fit(b,max_iter=3000)
        np.testing.assert_allclose(x.counts,y.counts,rtol=1e-6,atol=1e-6)
        self.assertAlmostEqual(x.loglik,y.loglik,places=6)
    def test_bootstrap_schedule_independence(self):
        d=self.make();f=fit(d,max_iter=3000)
        a,sa=bootstrap(d,f,n=4,seed=19,workers=1,max_iter=3000)
        b,sb=bootstrap(d,f,n=4,seed=19,workers=2,max_iter=3000)
        np.testing.assert_array_equal(a,b)
        self.assertTrue(all(x['converged'] for x in sa))
    def test_safe_acceleration(self):
        rng=np.random.default_rng(41)
        for trial in range(20):
            d=ECData([0,3,6,9],[0,1,2,1,2,3,0,2,3],rng.uniform(.01,1,9),rng.integers(1,100,3),rng.integers(0,10,5),10**rng.uniform(1,5,5)).configure()
            x=fit(d,accelerate=False,max_iter=3000);y=fit(d,max_iter=3000)
            self.assertGreaterEqual(y.objective,x.objective-1e-5)
    def test_quality_uses_base_quality(self):
        class Read:
            query_sequence='ACGT';query_qualities=[40]*4;reference_name='c';reference_start=0;reference_end=4;cigartuples=[(0,4)]
            def get_aligned_pairs(self,matches_only=False):return [(i,i) for i in range(4)]
        class Ref:
            def __init__(self,s):self.s=s
            def fetch(self,*args):return self.s
        r=Read();match=alignment_loglik(r,Ref('ACGT'));bad=alignment_loglik(r,Ref('ATGT'))
        r.query_qualities=[10]*4;low=alignment_loglik(r,Ref('ATGT'))
        self.assertGreater(match,low);self.assertGreater(low,bad)
    def test_reject_invalid_ec(self):
        with self.assertRaises(ValueError):ECData([0,0],[],[],[1],[0,0],[1,1])
if __name__=='__main__':unittest.main(verbosity=2)
