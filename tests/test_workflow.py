"""Cache invalidation, fragment filtering, projected eligibility and Input isolation."""
import csv,io,json,sys,tempfile,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from allelepeak.collect import collect
from allelepeak.solver import ECData,fit
from allelepeak.cache import recipe,store,load
from allelepeak.util import fingerprint,save_json
from allelepeak.matrix import build
from allelepeak.pipeline import read_config,validate

class WorkflowTests(unittest.TestCase):
    def test_cluster_union_cannot_bridge_through_orphan(self):
        import importlib.util
        spec=importlib.util.spec_from_file_location('features_module',ROOT/'bin/features.py')
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        u=mod.UF(3);u.labels[0].add('A');u.labels[2].add('B')
        self.assertTrue(u.union(0,1));self.assertFalse(u.union(1,2))
        self.assertNotEqual(u.find(0),u.find(2))

    def test_cache_changes_with_content(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);b=p/'a.sam';f=p/'features.tsv';b.write_text('fixture');f.write_text('first')
            key=fingerprint(recipe(b,f,{}));f.write_text('other')
            self.assertNotEqual(key,fingerprint(recipe(b,f,{})))
            d=ECData([0,2],[0,1],[1.,1.],[4.],[2.,1.,5.],[100.,100.,10000.])
            ev={k:np.zeros(2,np.int64) for k in ('nbu','candidate','primary')}
            store(p/'cache',key,d,ev,{'example':1},{})
            q=load(p/'cache',key);self.assertAlmostEqual(q[0].N,12)
            self.assertIsNone(load(p/'cache','wrong'))
            del q
            import gc;gc.collect()
    def test_duplicate_and_orphan_secondary_filtering(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);f=p/'features.tsv'
            f.write_text('FeatureID\tChrom\tStart\tEnd\tGroupID\tClusterID\tGene\tAncestry\tType\nF1\tc\t100\t200\tHRU_1\tC1\tg1\t\tprojected\n')
            def pair(name,start,dup=False,secondary=False):
                extra=(1024 if dup else 0)+(256 if secondary else 0)
                return f'{name}\t{99+extra}\tc\t{start+1}\t30\t50M\t=\t{start+51}\t100\t'+('A'*50)+'\t'+('I'*50)+'\tAS:i:0\tYS:i:0\n'+f'{name}\t{147+extra}\tc\t{start+51}\t30\t50M\t=\t{start+1}\t-100\t'+('A'*50)+'\t'+('I'*50)+'\tAS:i:0\tYS:i:0\n'
            b=p/'a.sam';b.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n'+pair('unique',100)+pair('duplicate',100,True)+pair('duplicate',500,False,True)+pair('secondary_only',100,False,True)+pair('background',700))
            with self.assertRaisesRegex(ValueError,'Excessive missing'):
                collect(b,f,{'temperature':2,'weight_min':.01},threads=1)
            data,ev,st=collect(b,f,{'temperature':2,'weight_min':.01,'max_missing_primary_fraction':.5},threads=1)
            self.assertEqual(data.N,2);self.assertEqual(data.single[0],1);self.assertEqual(data.single[1],1)
            self.assertEqual(st['duplicate_fragments'],1);self.assertEqual(st['missing_or_multiple_primary'],1)
            self.assertEqual(st['background_effective_length'],702)
    def test_projected_is_reviewable_without_claiming_probability(self):
        from allelepeak.diagnostics import write_quant
        with tempfile.TemporaryDirectory() as td:
            d=ECData([0],[],[],[],[8.,10.],[100.,10000.]).configure();f=fit(d)
            ft=[dict(FeatureID='F1',Start=0,End=100,Type='projected',GroupID='HRU_1')]
            write_quant(td,'SIM',ft,d,{'nbu':np.array([8]),'candidate':np.array([8]),'primary':np.array([8])},f)
            with open(Path(td)/'evidence.tsv') as handle:r=next(csv.DictReader(handle,delimiter='\t'))
            self.assertEqual(r['Eligible_For_Review'],'True')
    def test_input_excluded_from_ip_matrix_and_gene_not_duplicated(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);f=p/'features.tsv';f.write_text('FeatureID\tChrom\tStart\tEnd\tGroupID\tClusterID\tGene\tAncestry\tType\nF1\tc\t100\t200\tHRU_1\tC1\tg1,g2\tL\tcalled\nF2\tc\t300\t400\tHRU_2\tC2\tg3\tL\tprojected\n')
            for name in ('IP','INPUT'):
                q=p/'quant'/name;q.mkdir(parents=True)
                (q/(name+'.quant.tsv')).write_text('FeatureID\tEM_Count\tResolved_Frac\nF1\t10\t1\nF2\t20\t1\n')
                save_json(q/(name+'.quant_stats.json'),{'n_fragments':100,'bootstrap':{'sd_valid':False}})
            samples=[dict(sample='IP',role='ip',control='INPUT'),dict(sample='INPUT',role='input',control='')]
            build(f,samples,p/'matrix',p/'quant')
            header=(p/'matrix/feature_counts.tsv').read_text().splitlines()[0]
            self.assertEqual(header,'FeatureID\tIP')
            text=(p/'matrix/gene_counts_float.tsv').read_text();self.assertIn('g3',text);self.assertNotIn('g1',text)
            self.assertTrue((p/'matrix/IP.input_enrichment.tsv').exists())
if __name__=='__main__':unittest.main(verbosity=2)
