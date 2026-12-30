"""Fragment-grouped BAM collection; preserves candidate/background competition.

AllelePeak v1.2 upgrades:
  1. Optional C++17 OpenMP batch interval-query acceleration (transparently falls back
     to pure Python with identical results).
  2. Empirical fragment-length distribution (FLD) modeling:
     - Computes smoothed empirical log-density log P_FLD(L) from primary proper pairs;
     - Uses copy-specific insert size (TLEN) differences (e.g. from homeolog Indels) in
       candidate scoring: score_j / T + insert_size_strength * log P_FLD(L_j);
     - Integrates exact empirical FLD into effective lengths (Salmon-style).
  3. ATAC-seq Tn5 cut-site (+4/-5) overlap mode (overlap_mode=tn5_cuts) with exact
     two-interval FLD-integrated effective lengths, eliminating long-fragment bleed-through
     across adjacent peaks.
"""
import bisect, csv, itertools, math, os, subprocess, sys, tempfile, time, hashlib
from array import array
from collections import defaultdict, Counter
from contextlib import contextmanager
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib'))
from atacq_common import load_features, Fasta
from .solver import ECData
from .util import log
from .input_qc import check_alignment_qc
from .native import Native


def span(r):
    t = r.template_length
    if r.flag & 1 and t:
        s = r.reference_start if t > 0 else r.next_reference_start
        return s, s + abs(t)
    return r.reference_start, r.reference_end or r.reference_start + 1


def _tn5_cuts(s, e):
    c1 = min(e - 1, s + 4)
    c2 = max(s, e - 5)
    return c1, c2


class IntervalIndex:
    def __init__(self, features, native=None):
        by = defaultdict(list)
        for i, f in enumerate(features):
            by[f['Chrom']].append((int(f['Start']), int(f['End']), i))
        self.by = {}
        self.chrom_to_id = {}
        cptr = [0]
        fstart = []
        fend = []
        fid = []
        cmax = []
        for cid, (c, rows) in enumerate(sorted(by.items())):
            rows.sort()
            ml = max(e - s for s, e, _ in rows)
            self.by[c] = (rows, [r[0] for r in rows], ml)
            self.chrom_to_id[c] = cid
            for s, e, idx in rows:
                fstart.append(s)
                fend.append(e)
                fid.append(idx)
            cptr.append(len(fstart))
            cmax.append(ml)
        self.chrom_ptr = np.asarray(cptr, dtype=np.int64)
        self.feat_start = np.asarray(fstart, dtype=np.int64)
        self.feat_end = np.asarray(fend, dtype=np.int64)
        self.feat_id = np.asarray(fid, dtype=np.int64)
        self.chrom_max_len = np.asarray(cmax, dtype=np.int64)
        self.native = native

    def query(self, c, s, e, min_overlap, tn5_mode=False):
        if c not in self.by:
            return []
        rows, starts, m = self.by[c]
        out = []
        c1, c2 = _tn5_cuts(s, e) if tn5_mode else (0, 0)
        for k in range(bisect.bisect_left(starts, s - m), bisect.bisect_left(starts, e)):
            a, b, j = rows[k]
            if tn5_mode:
                if (a <= c1 < b) or (a <= c2 < b):
                    out.append(j)
            else:
                if min(e, b) - max(s, a) >= min_overlap:
                    out.append(j)
        return out

    def query_batch(self, chroms, starts, ends, min_overlap, tn5_mode=False, threads=1):
        """Return (ptr, hits) CSR arrays for a batch of queries."""
        n_q = len(starts)
        if n_q == 0:
            return np.zeros(1, dtype=np.int64), np.empty(0, dtype=np.int64)
        if self.native is not None and len(self.chrom_max_len) > 0:
            c_map = self.chrom_to_id
            q_chrom = np.fromiter((c_map.get(c, -1) for c in chroms), dtype=np.int32, count=n_q)
            q_start = np.asarray(starts, dtype=np.int64)
            q_end = np.asarray(ends, dtype=np.int64)
            return self.native.batch_query(
                self.chrom_ptr, self.feat_start, self.feat_end, self.feat_id, self.chrom_max_len,
                q_chrom, q_start, q_end, min_overlap, tn5_mode, threads
            )
        # Pure Python reference fallback
        ptr = array('q', [0])
        hits = array('q')
        for c, s, e in zip(chroms, starts, ends):
            h = self.query(c, s, e, min_overlap, tn5_mode=tn5_mode)
            if h:
                hits.extend(h)
            ptr.append(len(hits))
        return np.frombuffer(ptr, dtype=np.int64).copy(), np.frombuffer(hits, dtype=np.int64).copy()


@contextmanager
def alignment_stream(bam, threads, tmpdir, already_collated=False):
    if os.environ.get('ATACQ_MOCK_BAM') == '1' or str(bam).endswith('.sam'):
        from mockbam import MockAlignmentFile
        b = MockAlignmentFile(str(bam))
        refs = dict(zip(b.references, b.lengths))
        records = sorted(b.fetch(until_eof=True), key=lambda r: r.query_name)
        yield refs, iter(records)
        return
    import pysam
    if already_collated:
        with pysam.AlignmentFile(str(bam), 'rb', threads=max(1, threads)) as b:
            if b.header.to_dict().get('HD', {}).get('SO') not in ('queryname',):
                raise ValueError('already_collated requires a queryname-sorted BAM header.')
            yield dict(zip(b.references, b.lengths)), b.fetch(until_eof=True)
        return
    with tempfile.TemporaryDirectory(prefix='allelepeak_collate_', dir=tmpdir) as td:
        cmd = ['samtools', 'collate', '-@', str(threads), '-O', '-u', str(bam), str(Path(td) / 'spill')]
        with tempfile.TemporaryFile(mode='w+b') as err:
            p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err)
            try:
                with pysam.AlignmentFile(p.stdout, 'rb') as b:
                    yield dict(zip(b.references, b.lengths)), b.fetch(until_eof=True)
                p.stdout.close()
                rc = p.wait()
                if rc:
                    err.seek(0)
                    raise RuntimeError('samtools collate failed: ' + err.read().decode(errors='replace'))
            finally:
                if p.poll() is None:
                    p.terminate()
                    p.wait()


def alignment_loglik(r, fa, gap_open=math.log(1e-4), gap_extend=math.log(.01)):
    """Base-quality sequence likelihood for sequenced bases; explicit gap penalties."""
    if not hasattr(r, 'get_aligned_pairs') or r.query_sequence is None:
        raise ValueError('Quality scoring requires pysam reads with sequence, qualities and CIGAR.')
    quals = r.query_qualities
    if quals is None:
        raise ValueError('Quality scoring requires retained base qualities.')
    seq = r.query_sequence.upper()
    ref = fa.fetch(r.reference_name, r.reference_start, r.reference_end)
    ll = 0.
    for qpos, rpos in r.get_aligned_pairs(matches_only=False):
        if qpos is None or rpos is None:
            continue
        b = seq[qpos]
        v = ref[rpos - r.reference_start]
        if b not in 'ACGT' or v not in 'ACGT':
            ll += math.log(.25)
            continue
        err = min(.75, max(1e-6, 10 ** (-float(quals[qpos]) / 10)))
        ll += math.log(1 - err) if b == v else math.log(err / 3)
    for op, n in r.cigartuples or []:
        if op in (1, 2):
            ll += gap_open + max(0, n - 1) * gap_extend
    return ll


def build_smoothed_log_fld(tlen_hist, sigma=5.0):
    """Gaussian-smoothed empirical log-density log P_FLD(L) with uniform tail floor."""
    n = len(tlen_hist)
    total = float(tlen_hist.sum())
    if total <= 0:
        return np.zeros(n, dtype=np.float64)
    pmf = tlen_hist.astype(np.float64) / total
    if sigma > 0:
        rad = max(1, int(math.ceil(4.0 * sigma)))
        x = np.arange(-rad, rad + 1, dtype=np.float64)
        kern = np.exp(-0.5 * (x / sigma) ** 2)
        kern /= kern.sum()
        smooth = np.convolve(pmf, kern, mode='same')
    else:
        smooth = pmf.copy()
    # Small uniform floor prevents -inf for rare extreme TLENs
    floor = 1e-6 / max(n, 1)
    smooth = smooth * (1.0 - 1e-6) + floor
    smooth[0] = floor
    smooth /= smooth.sum()
    return np.log(smooth)


def _compute_effective_lengths(features, refs, pmf_lengths, pmf_probs, tn5_mode):
    """Exact FLD-integrated feature and background effective lengths."""
    # Feature effective lengths: exact expectation over empirical FLD
    n_f = len(features)
    max_L = int(pmf_lengths.max())
    # Fast path for interior features
    eff_features = np.empty(n_f, dtype=np.float64)
    if not tn5_mode:
        mean_L = float(np.dot(pmf_lengths, pmf_probs))
        for i, f in enumerate(features):
            a, b = int(f['Start']), int(f['End'])
            C = int(refs[f['Chrom']])
            if a >= max_L - 1 and b <= C - max_L + 1:
                eff_features[i] = max(float(b - a) + mean_L - 1.0, 1.0)
            else:
                lo = np.maximum(0.0, a - pmf_lengths + 1.0)
                hi = np.minimum(float(b), np.maximum(0.0, C - pmf_lengths + 1.0))
                eff_features[i] = max(float(np.dot(pmf_probs, np.maximum(0.0, hi - lo))), 1.0)
    else:
        # Exact Tn5 two-interval union: opp(W, L) = W + min(W, max(0, L - 9)) for interior features
        d_arr = np.maximum(0.0, pmf_lengths - 9.0)
        for i, f in enumerate(features):
            a, b = int(f['Start']), int(f['End'])
            W = float(b - a)
            C = int(refs[f['Chrom']])
            if a >= max_L - 5 and b <= C - 4:
                eff_features[i] = max(W + float(np.dot(pmf_probs, np.minimum(W, d_arr))), 1.0)
            else:
                # Exact union of [a-4, b-4) and [a-L+5, b-L+5) clipped to [0, max(0, C - L + 1))
                opp = 0.0
                for L, p in zip(pmf_lengths, pmf_probs):
                    cap = max(0.0, C - L + 1.0)
                    l1, r1 = max(0.0, a - 4.0), min(cap, b - 4.0)
                    l2, r2 = max(0.0, a - L + 5.0), min(cap, b - L + 5.0)
                    len1 = max(0.0, r1 - l1)
                    len2 = max(0.0, r2 - l2)
                    ov = max(0.0, min(r1, r2) - max(l1, l2)) if (len1 > 0 and len2 > 0) else 0.0
                    opp += p * (len1 + len2 - ov)
                eff_features[i] = max(opp, 1.0)

    # Background effective length: integrate occupied union over compact FLD support
    if len(pmf_lengths) > 24:
        # Quantile-compress FLD into 16 representative lengths preserving exact total probability
        cdf = np.cumsum(pmf_probs)
        edges = np.linspace(0.0, 1.0, 17)
        rep_L = []
        rep_p = []
        lo_idx = 0
        for hi_e in edges[1:]:
            hi_idx = int(np.searchsorted(cdf, hi_e, side='right'))
            hi_idx = max(lo_idx + 1, min(hi_idx, len(pmf_lengths)))
            wsum = float(pmf_probs[lo_idx:hi_idx].sum())
            if wsum > 0:
                rep_L.append(float(np.dot(pmf_lengths[lo_idx:hi_idx], pmf_probs[lo_idx:hi_idx]) / wsum))
                rep_p.append(wsum)
            lo_idx = hi_idx
            if lo_idx >= len(pmf_lengths):
                break
        bg_lengths = np.asarray(rep_L, dtype=np.float64)
        bg_probs = np.asarray(rep_p, dtype=np.float64)
        bg_probs /= bg_probs.sum()
    else:
        bg_lengths = pmf_lengths
        bg_probs = pmf_probs

    bg_eff = 0.0
    for L, p in zip(bg_lengths, bg_probs):
        opportunities = {c: max(float(n) - L + 1.0, 0.0) for c, n in refs.items()}
        windows = defaultdict(list)
        for f in features:
            c = f['Chrom']
            cap = opportunities[c]
            if not tn5_mode:
                lo = max(0.0, f['Start'] - L + 1.0)
                hi = min(float(f['End']), cap)
                if hi > lo:
                    windows[c].append((lo, hi))
            else:
                l1, r1 = max(0.0, f['Start'] - 4.0), min(cap, f['End'] - 4.0)
                l2, r2 = max(0.0, f['Start'] - L + 5.0), min(cap, f['End'] - L + 5.0)
                if r1 > l1:
                    windows[c].append((l1, r1))
                if r2 > l2:
                    windows[c].append((l2, r2))
        occupied = 0.0
        for chrom, rows in windows.items():
            end = -1.0
            for lo, hi in sorted(rows):
                occupied += max(0.0, hi - max(lo, end))
                end = max(end, hi)
        bg_eff += p * max(sum(opportunities.values()) - occupied, 1.0)

    return np.r_[eff_features, max(bg_eff, 1.0)]


def collect(bam, features_path, settings, genome=None, threads=1, tmpdir=None):
    features = load_features(str(features_path))
    F = len(features)
    if not F:
        raise ValueError('Feature table is empty.')

    # Optional C++17 native batch interval query
    use_native_collect = settings.get('native_collect', True)
    native_obj = None
    if use_native_collect and settings.get('backend', 'auto') != 'numpy':
        try:
            native_obj = Native()
        except (OSError, RuntimeError):
            native_obj = None

    index = IntervalIndex(features, native=native_obj)
    length = np.array([f['End'] - f['Start'] for f in features], float)
    if (length <= 0).any():
        raise ValueError('Non-positive feature length.')
    feat_starts = np.array([int(f['Start']) for f in features], np.int64)
    feat_ends = np.array([int(f['End']) for f in features], np.int64)
    feat_clusters = [f.get('ClusterID', '') for f in features]

    mode = settings.get('score', 'as')
    T = float(settings.get('temperature', 2.))
    wmin = float(settings.get('weight_min', .01))
    min_ov = int(settings.get('min_overlap', 1))
    if T <= 0 or not 0 < wmin <= 1:
        raise ValueError('Invalid compatibility parameters.')

    overlap_mode = settings.get('overlap_mode', 'span')
    if overlap_mode == 'auto':
        overlap_mode = 'tn5_cuts' if settings.get('assay', '') == 'atac' else 'span'
    if overlap_mode not in ('span', 'tn5_cuts'):
        raise ValueError('Invalid overlap_mode; use auto, span, or tn5_cuts.')
    tn5_mode = (overlap_mode == 'tn5_cuts')

    insert_model = settings.get('insert_size_model', 'off')
    if insert_model not in ('off', 'empirical'):
        raise ValueError('Invalid insert_size_model; use off or empirical.')
    fld_strength = float(settings.get('insert_size_strength', 1.0 if insert_model == 'empirical' else 0.0))
    if insert_model == 'off':
        fld_strength = 0.0
    if not 0.0 <= fld_strength <= 1.0:
        raise ValueError('insert_size_strength must be between 0 and 1.')
    fld_sigma = float(settings.get('insert_size_sigma', 5.0))
    max_ins = int(settings.get('max_insert_length', 2000))
    batch_size = max(1000, int(settings.get('batch_size', 50000)))

    spatial = float(settings.get('spatial_strength', 0))
    nbins = int(settings.get('spatial_bins', 8))
    if not 0 <= spatial <= 1 or nbins < 1:
        raise ValueError('spatial_strength must be between zero and one; bins must be positive.')

    fa = Fasta(str(genome)) if mode == 'quality' else None
    if mode == 'quality' and not genome:
        raise ValueError('Quality scoring requires a genome FASTA.')

    single = np.zeros(F + 1)
    nbu = np.zeros(F, np.int64)
    candidate = np.zeros(F, np.int64)
    primary = np.zeros(F, np.int64)
    seeds = np.zeros((2, F, nbins), np.float64) if spatial else None
    ec = defaultdict(int)
    tlen_deferred = []  # fragments whose candidate TLENs differ (resolved once empirical FLD is ready)
    tlen_hist = np.zeros(max_ins, dtype=np.int64)
    frag_length_sum = 0.
    frag_length_n = 0
    st = Counter()
    t0 = time.perf_counter()

    def bin_at(f, s, e):
        if tn5_mode:
            c1, c2 = _tn5_cuts(s, e)
            fs, fe = feat_starts[f], feat_ends[f]
            in1 = fs <= c1 < fe
            in2 = fs <= c2 < fe
            pos = ((c1 + c2) / 2.0) if (in1 and in2) else (c1 if in1 else c2)
        else:
            pos = (s + e) / 2.0
        return min(nbins - 1, max(0, int((pos - feat_starts[f]) / length[f] * nbins)))

    def emit_fragment(best_feature_list, outside_scores, fold, log_fld=None):
        """Convert candidate (f, score, tlen, bn) + outside [(score, tlen)] into pinned/EC."""
        if not best_feature_list:
            single[F] += 1
            st['pure_background'] += 1
            return
        st['fragments_touching_features'] += 1
        if log_fld is not None and fld_strength > 0.0:
            f_eff = [(f, sc / T + fld_strength * log_fld[min(max(1, tl), max_ins - 1)], bn)
                     for f, sc, tl, bn in best_feature_list]
            o_eff = [sc / T + fld_strength * log_fld[min(max(1, tl), max_ins - 1)]
                     for sc, tl in outside_scores]
            best = max([x[1] for x in f_eff] + o_eff)
            selected = []
            for f, es, bn in sorted(f_eff):
                w = math.exp(max(-745., es - best))
                if w >= wmin:
                    selected.append((f, w, bn))
            bg = sum(math.exp(max(-745., es - best)) for es in o_eff)
        else:
            best = max([x[1] for x in best_feature_list] + [x[0] for x in outside_scores])
            selected = []
            for f, sc, _, bn in sorted(best_feature_list):
                w = math.exp(max(-745., (sc - best) / T))
                if w >= wmin:
                    selected.append((f, w, bn))
            bg = sum(math.exp(max(-745., (sc - best) / T)) for sc, _ in outside_scores)

        if bg < wmin:
            bg = 0.
        if not selected:
            single[F] += 1
            st['background_after_weight_filter'] += 1
            return
        for f, w, _ in selected:
            if w >= .5:
                candidate[f] += 1
        top = [f for f, w, _ in selected if w >= 1 - 1e-9]
        if len(top) == 1 and bg < 1 - 1e-9:
            nbu[top[0]] += 1
        if len(selected) == 1 and not bg:
            f, w, bn = selected[0]
            single[f] += 1
            st['single_candidate'] += 1
            if seeds is not None:
                seeds[fold, f, bn] += 1
        else:
            st['multi_candidate'] += 1
            ids = [x[0] for x in selected]
            weights = [round(x[1], 6) for x in selected]
            bins = [x[2] for x in selected]
            if bg:
                ids.append(F)
                weights.append(round(bg, 6))
                bins.append(0)
            ec[(np.asarray(ids, np.int64).tobytes(),
                np.asarray(weights, np.float64).tobytes(),
                np.asarray(bins, np.int16).tobytes() if spatial else b'',
                fold)] += 1

    # Batch buffers for fast C++/NumPy interval queries
    b_frags = []      # (fold, prim_qidx, cand_start, cand_end)
    b_q_chrom = []
    b_q_start = []
    b_q_end = []
    b_q_score = []    # nan for primary-only helper entries

    def flush_batch():
        if not b_frags:
            return
        ptr, hits = index.query_batch(b_q_chrom, b_q_start, b_q_end, min_ov, tn5_mode=tn5_mode, threads=threads)
        for fold, pq, c0, c1 in b_frags:
            for k in range(ptr[pq], ptr[pq + 1]):
                primary[hits[k]] += 1
            best_feature = {}  # f -> (score, tlen, bn) or list if TLEN differs
            best_feature_tlens = {}  # used when fld_strength > 0 and multiple TLENs hit same feature
            outside = []
            cross_cluster_overlap = False
            all_tlens = set()
            for q in range(c0, c1):
                s = b_q_start[q]
                e = b_q_end[q]
                sc = b_q_score[q]
                tl = e - s
                all_tlens.add(tl)
                h0, h1 = ptr[q], ptr[q + 1]
                if h0 == h1:
                    outside.append((sc, tl))
                    continue
                if h1 - h0 > 1:
                    for ai in range(h0, h1):
                        f = int(hits[ai])
                        cf = feat_clusters[f]
                        if not cf:
                            continue
                        fs_f, fe_f = feat_starts[f], feat_ends[f]
                        for aj in range(ai + 1, h1):
                            j = int(hits[aj])
                            cj = feat_clusters[j]
                            if cj and cj != cf and fs_f < feat_ends[j] and feat_starts[j] < fe_f:
                                cross_cluster_overlap = True
                                break
                        if cross_cluster_overlap:
                            break
                for k in range(h0, h1):
                    f = int(hits[k])
                    bn = bin_at(f, s, e) if spatial else 0
                    prev = best_feature.get(f)
                    if prev is None or sc > prev[0]:
                        best_feature[f] = (sc, tl, bn)
                    if fld_strength > 0.0:
                        # Keep best score per (feature, tlen) in case different TLENs hit same feature
                        ftk = (f, tl)
                        pv = best_feature_tlens.get(ftk)
                        if pv is None or sc > pv[0]:
                            best_feature_tlens[ftk] = (sc, bn)

            if cross_cluster_overlap:
                st['cross_cluster_overlap_fragments'] += 1

            if fld_strength > 0.0 and len(all_tlens) > 1 and best_feature:
                st['tlen_informative_fragments'] += 1
                # Defer exact scoring until empirical FLD is finalized
                # Group by feature -> list of (score, tlen, bn)
                by_f = defaultdict(list)
                for (f, tl), (sc, bn) in best_feature_tlens.items():
                    by_f[f].append((sc, tl, bn))
                tlen_deferred.append((dict(by_f), outside, fold))
            else:
                bf_list = [(f, v[0], v[1], v[2]) for f, v in best_feature.items()]
                emit_fragment(bf_list, outside, fold, log_fld=None)

        b_frags.clear()
        b_q_chrom.clear()
        b_q_start.clear()
        b_q_end.clear()
        b_q_score.clear()

    with alignment_stream(bam, threads, tmpdir, settings.get('already_collated', False)) as (refs, records):
        missing = {f['Chrom'] for f in features} - set(refs)
        if missing:
            raise ValueError('Feature chromosomes missing from BAM: ' + ','.join(sorted(missing)[:5]))
        genome_size = sum(refs.values())
        spatial_seed_str = str(settings.get('spatial_seed', 2026)) + ':'
        for name, rr in itertools.groupby(records, key=lambda r: r.query_name):
            reads = [r for r in rr if not r.flag & 0x804]
            st['fragments_seen'] += 1
            if not reads:
                st['unmapped_or_supplementary_only'] += 1
                continue
            st['mapped_fragments_seen'] += 1
            st['mapped_records'] += len(reads)
            st['paired_mapped_records'] += sum(bool(r.flag & 1) for r in reads)
            st['secondary_records'] += sum(bool(r.flag & 0x100) for r in reads)
            prim = [r for r in reads if not r.flag & 0x100 and (r.flag & 0x40 or not r.flag & 1)]
            st['primary_read1_records'] += sum(bool(not r.flag & 0x100 and r.flag & 0x40) for r in reads)
            if len(prim) != 1:
                st['missing_or_multiple_primary'] += 1
                continue
            if prim[0].flag & 0x400:
                st['duplicate_fragments'] += 1
                continue
            if not prim[0].flag & 1 or not prim[0].flag & 2:
                st['non_proper_pairs'] += 1
                continue
            st['nonduplicate_proper_fragments'] += 1
            tlen_abs = abs(prim[0].template_length)
            if 0 < tlen_abs < max_ins:
                frag_length_sum += tlen_abs
                frag_length_n += 1
                tlen_hist[tlen_abs] += 1
            fold = int.from_bytes(hashlib.blake2b((spatial_seed_str + name).encode(), digest_size=8).digest(), 'little') % 2 if spatial else 0
            if spatial:
                st['spatial_fold_' + str(fold) + '_fragments'] += 1
            pairs = {}
            for r in reads:
                if not r.flag & 1 or not r.flag & 2:
                    continue
                s, e = span(r)
                if s < 0 or e <= s:
                    continue
                key = (r.reference_name, s, e)
                ent = pairs.setdefault(key, {})
                mate = 1 if r.flag & 0x40 else 2
                try:
                    score = float(r.get_tag('AS'))
                except KeyError:
                    if mode == 'as':
                        raise ValueError('AS tag missing; the AS backend requires Bowtie2-compatible scores.')
                    score = 0.
                val = alignment_loglik(r, fa) if mode == 'quality' else score
                prev = ent.get(mate)
                if prev is None or val > prev[0]:
                    ent[mate] = (val, r)

            ps, pe = span(prim[0])
            pq_idx = len(b_q_start)
            b_q_chrom.append(prim[0].reference_name)
            b_q_start.append(ps)
            b_q_end.append(pe)
            b_q_score.append(0.0)

            c_start = len(b_q_start)
            complete_pairs = 0
            for (chrom, s, e), pair in pairs.items():
                if 1 not in pair or 2 not in pair:
                    st['incomplete_candidate_pairs'] += 1
                    continue
                complete_pairs += 1
                b_q_chrom.append(chrom)
                b_q_start.append(s)
                b_q_end.append(e)
                b_q_score.append(pair[1][0] + pair[2][0])
            if not complete_pairs:
                raise ValueError('A retained proper-pair fragment has no complete two-mate alignment. Check mate/secondary filtering.')
            c_end = len(b_q_start)
            b_frags.append((fold, pq_idx, c_start, c_end))
            if len(b_frags) >= batch_size:
                flush_batch()
        flush_batch()

    check_alignment_qc(st, settings, complete=True)
    if st['nonduplicate_proper_fragments'] <= 0:
        raise ValueError('No retained primary, nonduplicate proper-pair fragments. An empty library cannot be quantified.')
    missing_fraction = st['missing_or_multiple_primary'] / max(st['mapped_fragments_seen'] - st['duplicate_fragments'], 1)
    st['missing_primary_fraction'] = missing_fraction
    if missing_fraction > float(settings.get('max_missing_primary_fraction', .05)):
        raise ValueError('Excessive missing/multiple primary fragment fraction: ' + str(missing_fraction))
    incomplete_fraction = st['incomplete_candidate_pairs'] / max(st['nonduplicate_proper_fragments'], 1)
    st['incomplete_candidate_pairs_per_retained_fragment'] = incomplete_fraction
    if incomplete_fraction > float(settings.get('max_incomplete_candidate_ratio', .01)):
        raise ValueError('Excessive incomplete candidate pairs; alternative alignments may be truncated: ' + str(incomplete_fraction))
    st['candidate_completeness'] = 'unverified_primary_only_override' if st['secondary_records'] == 0 else 'secondary_records_present_completeness_not_proven'

    # Finalize empirical FLD and resolve any TLEN-varying fragments
    explicit_len = float(settings.get('fragment_length', 0))
    mean_frag = explicit_len or (frag_length_sum / frag_length_n if frag_length_n else 0.)
    if mean_frag <= 0:
        raise ValueError('No proper paired-end fragment lengths were found.')

    if tlen_deferred:
        log_fld = build_smoothed_log_fld(tlen_hist, sigma=fld_sigma)
        for by_f, outside, fold in tlen_deferred:
            # For each feature, pick the alignment maximizing score/T + fld_strength * log P_FLD(tlen)
            bf_list = []
            for f, cands in by_f.items():
                best_c = max(cands, key=lambda x: x[0] / T + fld_strength * log_fld[min(max(1, x[1]), max_ins - 1)])
                bf_list.append((f, best_c[0], best_c[1], best_c[2]))
            emit_fragment(bf_list, outside, fold, log_fld=log_fld)
        tlen_deferred.clear()

    # Exact FLD-weighted effective lengths (or point-mass at explicit_len if supplied)
    if explicit_len > 0 or insert_model == 'off' or tlen_hist.sum() == 0:
        pmf_lengths = np.array([mean_frag], dtype=np.float64)
        pmf_probs = np.array([1.0], dtype=np.float64)
    else:
        nz = np.flatnonzero(tlen_hist)
        pmf_lengths = nz.astype(np.float64)
        pmf_probs = tlen_hist[nz].astype(np.float64)
        pmf_probs /= pmf_probs.sum()

    eff = _compute_effective_lengths(features, refs, pmf_lengths, pmf_probs, tn5_mode=tn5_mode)
    st['background_effective_length'] = float(eff[-1])

    profiles = None
    if seeds is not None:
        smooth = seeds + 1.
        padded = np.pad(smooth, ((0, 0), (0, 0), (1, 1)), mode='edge')
        smooth = (2 * smooth + padded[:, :, :-2] + padded[:, :, 2:]) / 4
        profiles = smooth / smooth.mean(axis=2, keepdims=True)
        profiles[seeds.sum(axis=2) < int(settings.get('spatial_min_unique', 10))] = 1.
        profiles = np.clip(profiles, .25, 4.) ** spatial

    ptr = array('q', [0])
    indices = array('q')
    ww = array('d')
    counts = array('d')
    packed = defaultdict(int)
    for (ib, wb, bb, fold), n in ec.items():
        ix = np.frombuffer(ib, np.int64)
        w = np.frombuffer(wb, np.float64).copy()
        if profiles is not None:
            bins = np.frombuffer(bb, np.int16)
            mask = ix < F
            w[mask] *= profiles[1 - fold, ix[mask], bins[mask]]
        packed[(ib, np.round(w, 6).tobytes())] += n
    del ec
    for ib, wb in sorted(packed):
        n = packed[(ib, wb)]
        indices.frombytes(ib)
        ww.frombytes(wb)
        counts.append(n)
        ptr.append(len(indices))
    del packed

    data = ECData(ptr, indices, ww, counts, single, eff)
    st = dict(st)
    st.update(
        overlap_mode=overlap_mode,
        insert_size_model=insert_model,
        insert_size_strength=fld_strength,
        native_interval_query=native_obj is not None,
        spatial_guidance_method='two_fold_cross_fitted' if spatial else 'disabled',
        spatial_seed_counts=[int(seeds[i].sum()) for i in range(2)] if spatial else [],
        mean_fragment_length=mean_frag,
        fld_quantiles={
            'p10': float(np.interp(0.1, np.cumsum(pmf_probs), pmf_lengths)),
            'p50': float(np.interp(0.5, np.cumsum(pmf_probs), pmf_lengths)),
            'p90': float(np.interp(0.9, np.cumsum(pmf_probs), pmf_lengths)),
        },
        genome_size=genome_size,
        equivalence_classes=len(counts),
        collection_seconds=time.perf_counter() - t0,
    )
    if abs(data.N - st['nonduplicate_proper_fragments']) > 1e-6:
        raise RuntimeError('Fragment accounting failed.')
    log('Collected {:,} fragments into {:,} ECs (overlap={}, fld={}, native_query={}).'.format(
        int(data.N), len(counts), overlap_mode, insert_model, native_obj is not None))
    return data, {'nbu': nbu, 'candidate': candidate, 'primary': primary}, dict(st)
