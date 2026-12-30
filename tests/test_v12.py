"""Comprehensive unit and integration tests for all AllelePeak v1.2 upgrades."""
import csv, importlib.util, json, os, subprocess, sys, tempfile, unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from allelepeak.collect import collect, IntervalIndex, build_smoothed_log_fld
from allelepeak.solver import ECData, fit, bootstrap
from allelepeak.native import Native
from allelepeak.diagnostics import write_quant
from allelepeak.grouping import build_resolvable_units
from allelepeak.diff import run_contrast, run_diff_pipeline
from allelepeak.pipeline import read_config, run as run_pipeline

# Load bin/features.py and bin/prepare_peak_bam.py as modules
def _load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

FEAT_MOD = _load_mod('features_v12', ROOT / 'bin/features.py')
PEAKBAM_MOD = _load_mod('prepare_peak_bam', ROOT / 'bin/prepare_peak_bam.py')


def _rand_seq(rng, n):
    return ''.join(rng.choice(list('ACGT'), size=n))


def _mutate(rng, seq, snp_rate=0.0, insert_pos=None, insert_len=0, del_pos=None, del_len=0):
    arr = list(seq)
    for i in range(len(arr)):
        if rng.random() < snp_rate:
            alts = [b for b in 'ACGT' if b != arr[i]]
            arr[i] = alts[int(rng.integers(0, 3))]
    s = ''.join(arr)
    if insert_pos is not None and insert_len > 0:
        s = s[:insert_pos] + _rand_seq(rng, insert_len) + s[insert_pos:]
    if del_pos is not None and del_len > 0:
        s = s[:del_pos] + s[del_pos + del_len:]
    return s


def _sam_pair(name, chrom, s, e, score=0, secondary=False, dup=False):
    x = (256 if secondary else 0) + (1024 if dup else 0)
    tlen = e - s
    rlen = min(50, max(10, tlen // 2))
    r2_s = max(s, e - rlen)
    seq = 'A' * rlen
    qual = 'I' * rlen
    return (
        f'{name}\t{99 + x}\t{chrom}\t{s + 1}\t30\t{rlen}M\t=\t{r2_s + 1}\t{tlen}\t{seq}\t{qual}\tAS:i:{score}\n'
        f'{name}\t{147 + x}\t{chrom}\t{r2_s + 1}\t30\t{rlen}M\t=\t{s + 1}\t{-tlen}\t{seq}\t{qual}\tAS:i:{score}\n'
    )


class V12Tests(unittest.TestCase):
    def test_01_spaced_seed_handles_high_divergence_and_large_indel(self):
        rng = np.random.default_rng(1234)
        peak = _rand_seq(rng, 500)
        # 8% SNP divergence + 180 bp insertion right in the middle -> breaks exact15 + band=30
        div_peak = _mutate(rng, peak, snp_rate=0.08, insert_pos=250, insert_len=180)
        target_win = _rand_seq(rng, 1000) + div_peak + _rand_seq(rng, 1000)

        old_idx = FEAT_MOD.kmer_index(target_win, 15, 8)
        old_res = FEAT_MOD.project_exact15(peak, old_idx, 15, 30, 4, 0.3)

        new_idx = FEAT_MOD.spaced_index(target_win, 8)
        new_res = FEAT_MOD.project_spaced(peak, new_idx, 500, 4, 0.3)

        self.assertIsNotNone(new_res, 'spaced_banded should recover 8% SNP + 180bp indel peak')
        sw, ew, na, cov = new_res
        self.assertLess(abs(sw - 1000), 25)
        self.assertLess(abs(ew - (1000 + len(div_peak))), 25)
        # Verify exact15 struggles or misses full span (either None or truncated)
        if old_res is not None:
            self.assertLess(old_res[3], cov)

    def test_02_distal_flanking_synteny_projection_collinear_and_inverted(self):
        rng = np.random.default_rng(77)
        enhancer = _rand_seq(rng, 450)
        enh_copy2 = _mutate(rng, enhancer, snp_rate=0.04, insert_pos=200, insert_len=60)
        enh_copy3 = FEAT_MOD.revcomp(_mutate(rng, enhancer, snp_rate=0.04))

        # Build 3 homoeologous chromosomes: chr1 (+,+), chr2 (+,+), chr3 inverted block (R then L)
        c1 = _rand_seq(rng, 20000)
        c1 = c1[:10000] + enhancer + c1[10000 + len(enhancer):]
        c2 = _rand_seq(rng, 20000)
        c2 = c2[:11200] + enh_copy2 + c2[11200 + len(enh_copy2):]
        c3 = _rand_seq(rng, 20000)
        c3 = c3[:9500] + enh_copy3 + c3[9500 + len(enh_copy3):]

        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            fa = p / 'g.fa'
            fa.write_text(f'>c1\n{c1}\n>c2\n{c2}\n>c3\n{c3}\n', encoding='utf-8')
            # Flanking cluster genes: L at ~2000, R at ~18000 (on c3 inverted: R at 2000, L at 18000)
            gff = p / 'g.gff3'
            gff.write_text(
                'c1\tsim\tgene\t2000\t3000\t.\t+\t.\tID=gL1\n'
                'c1\tsim\tgene\t18000\t19000\t.\t+\t.\tID=gR1\n'
                'c2\tsim\tgene\t2000\t3000\t.\t+\t.\tID=gL2\n'
                'c2\tsim\tgene\t18500\t19500\t.\t+\t.\tID=gR2\n'
                'c3\tsim\tgene\t2000\t3000\t.\t-\t.\tID=gR3\n'
                'c3\tsim\tgene\t18000\t19000\t.\t-\t.\tID=gL3\n',
                encoding='utf-8'
            )
            clu = p / 'c.tsv'
            clu.write_text('CL_L\tgL1,gL2,gL3\nCL_R\tgR1,gR2,gR3\n', encoding='utf-8')
            anc = p / 'a.tsv'
            anc.write_text('gL1\tSOF\ngR1\tSOF\ngL2\tSOF\ngR2\tSOF\ngL3\tSSP\ngR3\tSSP\n', encoding='utf-8')
            pk = p / 'peaks.bed'
            pk.write_text(f'c1\t10000\t{10000 + len(enhancer)}\tPK_DISTAL_1\n', encoding='utf-8')

            out = p / 'feat_out'
            subprocess.run([
                sys.executable, str(ROOT / 'bin/features.py'),
                '--peaks', str(pk), '--gff', str(gff), '--clusters', str(clu),
                '--ancestry', str(anc), '--genome', str(fa), '-o', str(out), '-t', '1'
            ], check=True)

            feats = list(csv.DictReader((out / 'features.tsv').open(), delimiter='\t'))
            # All 3 chromosomes should be grouped into ONE distal HRU with Gene empty!
            self.assertEqual(len(feats), 3)
            self.assertEqual({f['Chrom'] for f in feats}, {'c1', 'c2', 'c3'})
            self.assertEqual(len({f['GroupID'] for f in feats}), 1)
            self.assertTrue(feats[0]['GroupID'].startswith('HRU_'))
            self.assertTrue(all(f['Gene'] == '' for f in feats))
            self.assertEqual(sum(f['Type'] == 'projected' for f in feats), 2)
            # Check ancestry propagated from flanking genes
            anc_by_chr = {f['Chrom']: f['Ancestry'] for f in feats}
            self.assertEqual(anc_by_chr['c1'], 'SOF')
            self.assertEqual(anc_by_chr['c3'], 'SSP')

    def test_03_insert_size_likelihood_resolves_indel_copies(self):
        # Two copies with IDENTICAL read AS scores; library FLD strongly peaks around 150 bp.
        # Give F2 a slightly SHORTER feature length so without FLD, EM prefers F2 (EffLen bias);
        # WITH empirical FLD, F1 (TLEN=150 bp matching FLD) beats F2 (TLEN=270 bp from 120bp insertion).
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            f = p / 'features.tsv'
            f.write_text(
                'FeatureID\tChrom\tStart\tEnd\tGroupID\tClusterID\tGene\tAncestry\tType\n'
                'F1\tc1\t1000\t1600\tHRU_1\tC1\tg1\tSOF\tcalled\n'
                'F2\tc2\t1000\t1550\tHRU_1\tC1\tg2\tSOF\tprojected\n',
                encoding='utf-8'
            )
            lines = ['@HD\tVN:1.6\n@SQ\tSN:c1\tLN:5000\n@SQ\tSN:c2\tLN:5000\n']
            rng = np.random.default_rng(11)
            for i in range(200):
                L = int(np.clip(rng.normal(150, 4), 130, 170))
                lines.append(_sam_pair(f'bg_{i}', 'c1', 3000, 3000 + L, score=0))
            for i in range(40):
                lines.append(_sam_pair(f'amb_{i}', 'c1', 1100, 1250, score=0, secondary=False))
                lines.append(_sam_pair(f'amb_{i}', 'c2', 1100, 1370, score=0, secondary=True))
            sam = p / 'test.sam'
            sam.write_text(''.join(lines), encoding='utf-8')

            # Without FLD: equal AS weights -> shorter EffLen F2 wins (F1 gets ~0)
            d_off, _, _ = collect(sam, f, {'insert_size_model': 'off', 'overlap_mode': 'span'}, threads=1)
            r_off = fit(d_off.configure('numpy'))
            # With empirical FLD: F1 (150 bp) overwhelmingly beats F2 (270 bp)
            d_on, _, st_on = collect(sam, f, {'insert_size_model': 'empirical', 'insert_size_strength': 1.0, 'overlap_mode': 'span'}, threads=1)
            r_on = fit(d_on.configure('numpy'))

            self.assertEqual(st_on['tlen_informative_fragments'], 40)
            self.assertLess(r_off.counts[0], 5.0)
            self.assertGreater(r_on.counts[0], 38.0)
            self.assertLess(r_on.counts[1], 2.0)

    def test_04_tn5_cut_site_overlap_prevents_adjacent_bleedthrough(self):
        # Two adjacent peaks: F1=[1000,1100), F2=[1150,1250).
        # A 400 bp fragment spanning [1020, 1420) has Tn5 cuts at 1024 (in F1) and 1415 (outside both).
        # Under span mode, it wrongly hits F2; under tn5_cuts mode, it hits ONLY F1!
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            f = p / 'features.tsv'
            f.write_text(
                'FeatureID\tChrom\tStart\tEnd\tGroupID\tClusterID\tGene\tAncestry\tType\n'
                'F1\tc1\t1000\t1100\tHRU_1\tC1\tg1\tSOF\tcalled\n'
                'F2\tc1\t1150\t1250\tHRU_2\tC2\tg2\tSOF\tcalled\n',
                encoding='utf-8'
            )
            sam = p / 'atac.sam'
            sam.write_text(
                '@HD\tVN:1.6\n@SQ\tSN:c1\tLN:5000\n'
                + _sam_pair('long_frag', 'c1', 1020, 1420, score=0)
                + _sam_pair('long_frag', 'c1', 3000, 3400, score=-20, secondary=True),
                encoding='utf-8'
            )
            d_span, _, _ = collect(sam, f, {'overlap_mode': 'span', 'insert_size_model': 'off'}, threads=1)
            d_tn5, _, st_tn5 = collect(sam, f, {'overlap_mode': 'tn5_cuts', 'insert_size_model': 'off'}, threads=1)
            # In span mode, fragment hits both F1 and F2 (multi-candidate)
            self.assertEqual(d_span.single[0], 0)
            self.assertEqual(len(d_span.count), 1)
            # In tn5_cuts mode, fragment is pinned exclusively to F1
            self.assertEqual(d_tn5.single[0], 1)
            self.assertEqual(d_tn5.single[1], 0)
            self.assertEqual(st_tn5['overlap_mode'], 'tn5_cuts')
            # Exact Tn5 effective length for W=100, L=400 (L-9=391 > W): 2*W = 200
            self.assertAlmostEqual(d_tn5.eff[0], 200.0, places=6)

    def test_05_native_batch_query_matches_python_reference(self):
        try:
            nat = Native()
        except OSError:
            self.skipTest('Native C++ kernel not compiled.')
        rng = np.random.default_rng(99)
        feats = []
        for c in range(3):
            pos = 100
            for j in range(100):
                pos += int(rng.integers(50, 300))
                w = int(rng.integers(80, 400))
                feats.append({'Chrom': f'chr{c}', 'Start': pos, 'End': pos + w})
        idx_py = IntervalIndex(feats, native=None)
        idx_cpp = IntervalIndex(feats, native=nat)
        q_c = [f'chr{int(rng.integers(0, 3))}' for _ in range(2000)]
        q_s = [int(rng.integers(0, 25000)) for _ in range(2000)]
        q_e = [s + int(rng.integers(60, 500)) for s in q_s]
        for tn5 in (False, True):
            p1, h1 = idx_py.query_batch(q_c, q_s, q_e, 1, tn5_mode=tn5, threads=1)
            p2, h2 = idx_cpp.query_batch(q_c, q_s, q_e, 1, tn5_mode=tn5, threads=2)
            np.testing.assert_array_equal(p1, p2)
            np.testing.assert_array_equal(h1, h2)

    def test_06_resolvable_unit_grouping_collapses_anticorrelated_copies(self):
        # 3 copies in HRU_1: F1 & F2 are strongly anti-correlated (shared ambiguous reads); F3 is independent.
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            ft = p / 'features.tsv'
            ft.write_text(
                'FeatureID\tChrom\tStart\tEnd\tLength\tGroupID\tClusterID\tGene\tAncestry\tType\tPeakIDs\tProjCoverage\n'
                'F1\tc1\t100\t300\t200\tHRU_0000001\tC1\tg1\tSOF\tcalled\tP1\tNA\n'
                'F2\tc2\t100\t300\t200\tHRU_0000001\tC1\tg2\tSOF\tprojected\t\t0.95\n'
                'F3\tc3\t100\t300\t200\tHRU_0000001\tC1\tg3\tSSP\tcalled\tP2\tNA\n',
                encoding='utf-8'
            )
            rng = np.random.default_rng(42)
            for sname in ('S1', 'S2'):
                qd = p / 'quant' / sname
                qd.mkdir(parents=True)
                # Construct 20 replicates where F1+F2 ~ 100 (low variance) while F1, F2 oscillate wildly
                noise = rng.normal(0, 20, size=20)
                f1 = np.clip(50 + noise, 0, 100)
                f2 = np.clip(50 - noise + rng.normal(0, 1, size=20), 0, 100)
                f3 = np.clip(80 + rng.normal(0, 3, size=20), 0, 200)
                bg = np.full(20, 500.0)
                reps = np.column_stack([f1, f2, f3, bg])
                np.save(qd / 'inferential_replicates.npy', reps)
                with (qd / f'{sname}.quant.tsv').open('w', newline='', encoding='utf-8') as fh:
                    w = csv.writer(fh, delimiter='\t')
                    w.writerow(['FeatureID', 'EM_Count', 'Resolved_Frac', 'Evidence_Status', 'Structural_Block', 'Shared_EC_Pattern', 'CrossCluster_Overlap_Fraction', 'Uncertainty_Flags'])
                    w.writerow(['F1', f1.mean(), '0.1', 'model_dominated', '', '', '0', ''])
                    w.writerow(['F2', f2.mean(), '0.1', 'model_dominated', '', '', '0', ''])
                    w.writerow(['F3', f3.mean(), '0.95', 'single_candidate_supported', '', '', '0', ''])
                (qd / f'{sname}.quant_stats.json').write_text(json.dumps({
                    'n_fragments': 680, 'main': {'converged': True}, 'bootstrap': {'sd_valid': True, 'conditional_sd_valid': True}
                }), encoding='utf-8')

            summary = build_resolvable_units(ft, [{'sample': 'S1'}, {'sample': 'S2'}], p / 'quant', p / 'matrix')
            self.assertEqual(summary['n_resolvable_units'], 2)
            self.assertEqual(summary['collapsed_copy_units'], 1)
            self.assertEqual(summary['single_copy_units'], 1)
            self.assertLess(summary['median_var_reduction_ratio_collapsed'], 0.05)

    def test_07_rubin_swish_suppresses_ambiguous_false_positives(self):
        # Simulate 100 features across 3 vs 3 replicates (20 inferential draws each):
        # - Features 0..9: true 4x differential, low inferential noise -> must be significant (q <= 0.05)
        # - Features 10..19: fake noisy 2x shift with huge inferential allocation variance -> suppressed!
        # - Features 20..99: true null background
        rng = np.random.default_rng(2026)
        M, R = 100, 20
        ids = [f'F{i:03d}' for i in range(M)]
        reps_a, reps_b = [], []
        for s in range(3):
            a = np.zeros((R, M))
            b = np.zeros((R, M))
            # True DE (cleanly resolved)
            for j in range(10):
                a[:, j] = rng.normal(200 + s * 5, 4, size=R)
                b[:, j] = rng.normal(40 + s * 2, 2, size=R)
            # Ambiguous oscillating copies (huge between-replicate allocation swing)
            for j in range(10, 20):
                a[:, j] = np.clip(rng.normal(100, 85, size=R), 1, 500)
                b[:, j] = np.clip(rng.normal(50, 75, size=R), 1, 500)
            # Null background
            for j in range(20, M):
                mu = float(rng.uniform(40, 150))
                a[:, j] = np.clip(rng.normal(mu, 8, size=R), 1, 500)
                b[:, j] = np.clip(rng.normal(mu, 8, size=R), 1, 500)
            reps_a.append(a)
            reps_b.append(b)

        rows, summ = run_contrast(ids, reps_a, reps_b, min_mean_count=5.0, max_perms=50, seed=7)
        qvals = [float(r[9]) for r in rows]
        # All 10 true DE features detected
        true_hits = sum(q <= 0.05 for q in qvals[:10])
        ambig_hits = sum(q <= 0.05 for q in qvals[10:20])
        null_hits = sum(q <= 0.05 for q in qvals[20:])
        self.assertGreaterEqual(true_hits, 9)
        self.assertLessEqual(ambig_hits, 1)
        self.assertLessEqual(null_hits, 2)

    def test_08_pooled_peak_bam_filter_retains_top_as_ties(self):
        class Rec:
            def __init__(self, qname, flag, chrom, start, end, score):
                self.query_name = qname; self.flag = flag; self.reference_name = chrom
                self.reference_start = start; self.reference_end = end
                self.next_reference_start = start; self.template_length = end - start
                self._score = score
            def get_tag(self, k):
                if k == 'AS': return self._score
                raise KeyError(k)
        # Fragment with 2 tied best hits (AS=0) and 1 poor hit (AS=-12)
        recs = [
            Rec('q1', 99, 'c1', 100, 200, 0), Rec('q1', 147, 'c1', 150, 200, 0),
            Rec('q1', 99 + 256, 'c2', 100, 200, 0), Rec('q1', 147 + 256, 'c2', 150, 200, 0),
            Rec('q1', 99 + 256, 'c3', 100, 200, -12), Rec('q1', 147 + 256, 'c3', 150, 200, -12),
        ]
        # Fix template lengths so both mates share span (100, 200)
        for r in recs:
            r.reference_start = 100 if (r.flag & 0x40) else 150
            r.next_reference_start = 150 if (r.flag & 0x40) else 100
            r.template_length = 100 if (r.flag & 0x40) else -100
        out = list(PEAKBAM_MOD.filter_records(recs, as_slack=2.0, max_hits=20))
        self.assertEqual(len(out), 4)  # 2 pairs retained (c1 and c2), c3 dropped
        self.assertTrue(all((r.flag & 0x100) == 0 for r in out))
        self.assertEqual(len({r.query_name for r in out}), 2)

    def test_09_parallel_sample_quantification_matches_serial(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            fa = p / 'g.fa'; fa.write_text('>c1\n' + ('ACGT' * 500) + '\n')
            gff = p / 'g.gff3'; gff.write_text('c1\tsim\tgene\t500\t900\t.\t+\t.\tID=g1\n')
            clu = p / 'c.tsv'; clu.write_text('C1\tg1\n')
            ft = p / 'features.tsv'
            ft.write_text('FeatureID\tChrom\tStart\tEnd\tLength\tGroupID\tClusterID\tGene\tAncestry\tType\tPeakIDs\tProjCoverage\nF1\tc1\t400\t600\t200\tHRU_0000001\tC1\tg1\t\tcalled\tP1\tNA\n')
            sam = p / 's.sam'
            sam.write_text('@HD\tVN:1.6\n@SQ\tSN:c1\tLN:2000\n' + ''.join(
                _sam_pair(f'r{i}', 'c1', 420 + (i % 30), 560 + (i % 30), 0) + _sam_pair(f'r{i}', 'c1', 1200, 1340, -10, True)
                for i in range(30)
            ))
            sh = p / 'samples.tsv'
            sh.write_text(f'sample\trole\ttissue\treplicate\tbam\tpeaks\tcontrol\nS1\tip\tT1\t1\t{sam}\t-\t-\nS2\tip\tT1\t2\t{sam}\t-\t-\n')
            outs = []
            for sw in (1, 2):
                od = p / f'out_{sw}'
                cfg = p / f'cfg_{sw}.ini'
                cfg.write_text(
                    f'[project]\noutdir={od}\nthreads=2\n'
                    f'[inputs]\ngenome={fa}\ngff={gff}\nclusters={clu}\nploidy=auto\nsamples={sh}\nfeatures={ft}\n'
                    f'[map]\nassay=atac\npreset=sensitive\n'
                    f'[quant]\nbackend=numpy\nsample_workers={sw}\nbootstrap=3\n'
                    f'[run]\nsteps=quant,matrix,qc\n',
                    encoding='utf-8'
                )
                o, ss = read_config(cfg)
                run_pipeline(o, ss, ['quant', 'matrix', 'qc'], force=True)
                outs.append((od / 'matrix/feature_counts_float.tsv').read_text(encoding='utf-8'))
            self.assertEqual(outs[0], outs[1])


if __name__ == '__main__':
    unittest.main(verbosity=2)
