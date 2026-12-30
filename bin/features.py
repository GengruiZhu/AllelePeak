#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AllelePeak v1.2 | Step 02: define the quantitative features -- Homeologous Regulatory Unit (HRU)

Upgrades over v1.1:
  1. Divergence- & Indel-tolerant sequence projection (--proj-mode spaced_banded, default):
     Uses two complementary weight-11 / span-15 spaced seeds extracted with vectorized 2-bit
     NumPy encoding + collinear seed-chaining DP (tolerating SNPs inside 15-bp windows and
     large indels up to --proj-max-indel, default 500 bp). Legacy --proj-mode exact15 is kept.
  2. Distal regulatory element homoeologous projection (--distal-projection flanking_synteny):
     Peaks outside TSS -3kb/+1kb are bracketed by flanking cluster genes (or a single nearby
     cluster gene within --distal-max-flank), then projected onto syntenic intergenic windows
     (supporting both collinear and inverted syntenic blocks) on homoeologous copies.
     Distal HRU features keep Gene empty so gene-level summaries are never polluted.
"""
import os
import sys
import bisect
import argparse
import multiprocessing as mp
from collections import defaultdict, Counter
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from atacq_common import (log, die, Fasta, revcomp, parse_gff_genes, load_clusters,  # noqa
                          load_ancestry, parse_lineage_map, read_peaks, write_json,
                          DEFAULT_LINEAGE_MAP, FEATURE_COLS)

# ----------------------------------------------------------------- spaced seeds
# Two complementary weight-11, span-15 seeds for high sensitivity under 3-10% SNP divergence
# while maintaining 4^11 (~4.19M) specificity against random hits in 5-60 kb windows.
SPACED_SEEDS = (
    (0, 1, 2, 4, 5, 7, 9, 10, 12, 13, 14),
    (0, 1, 3, 4, 6, 7, 8, 10, 11, 13, 14),
)
SPACED_SPAN = 15

_BASE_LUT = np.full(256, 255, dtype=np.uint8)
_BASE_LUT[ord("A")] = 0
_BASE_LUT[ord("a")] = 0
_BASE_LUT[ord("C")] = 1
_BASE_LUT[ord("c")] = 1
_BASE_LUT[ord("G")] = 2
_BASE_LUT[ord("g")] = 2
_BASE_LUT[ord("T")] = 3
_BASE_LUT[ord("t")] = 3

# ----------------------------------------------------------------- worker state
W = {}


def init_worker(genome, genes, args):
    W["fa"] = Fasta(genome)
    W["genes"] = genes
    W["args"] = args


def tss_of(g):
    chrom, s, e, strand = g
    return s if strand == "+" else e - 1


def window_of(g, up, down, pad, chrom_len):
    chrom, s, e, strand = g
    t = tss_of(g)
    if strand == "+":
        w0, w1 = t - up - pad, t + down + pad + 1
    else:
        w0, w1 = t - down - pad, t + up + pad + 1
    return max(0, w0), min(chrom_len, w1)


# ----------------------------------------------------------------- legacy exact 15-mer
def kmer_index(seq, k, cap):
    """k-mer -> list of positions; k-mers occurring more than cap times are discarded."""
    idx = {}
    rep = set()
    check_n = "N" in seq
    for j in range(len(seq) - k + 1):
        km = seq[j:j + k]
        if check_n and "N" in km:
            continue
        if km in rep:
            continue
        lst = idx.get(km)
        if lst is None:
            idx[km] = [j]
        else:
            lst.append(j)
            if len(lst) > cap:
                rep.add(km)
                del idx[km]
    return idx


def project_exact15(S, idx, k, band, min_anchor, min_cov):
    """Legacy exact k-mer single-diagonal projector (v1.1 behavior)."""
    L = len(S)
    if L < k:
        return None
    diag = Counter()
    hits = []
    check_n = "N" in S
    for i in range(L - k + 1):
        km = S[i:i + k]
        if check_n and "N" in km:
            continue
        js = idx.get(km)
        if not js:
            continue
        for j in js:
            diag[j - i] += 1
            hits.append((i, j))
    if not diag:
        return None
    D = diag.most_common(1)[0][0]
    best = {}
    for i, j in hits:
        dd = abs((j - i) - D)
        if dd <= band:
            if i not in best or dd < abs((best[i] - i) - D):
                best[i] = j
    if len(best) < min_anchor:
        return None
    covered = 0
    last_end = -1
    for i in sorted(best):
        s0 = max(i, last_end)
        e0 = i + k
        if e0 > s0:
            covered += e0 - s0
        last_end = max(last_end, e0)
    cov = covered / float(L)
    if cov < min_cov:
        return None
    i0 = min(best)
    i1 = max(best)
    start_w = best[i0] - i0
    end_w = best[i1] + (L - i1)
    if end_w <= start_w:
        return None
    return start_w, end_w, len(best), cov


# ----------------------------------------------------------------- v1.2 spaced-seed + collinear DP
def _extract_spaced_keys(seq, offsets, span):
    """Vectorized 2-bit spaced-seed extraction: returns (positions, uint32 keys)."""
    n = len(seq)
    if n < span:
        return np.empty(0, dtype=np.int32), np.empty(0, dtype=np.uint32)
    arr = _BASE_LUT[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]
    m = n - span + 1
    valid = np.ones(m, dtype=bool)
    keys = np.zeros(m, dtype=np.uint32)
    shift = 2 * (len(offsets) - 1)
    for off in offsets:
        sl = arr[off:off + m]
        valid &= (sl < 4)
        keys |= (sl.astype(np.uint32) << shift)
        shift -= 2
    pos = np.flatnonzero(valid).astype(np.int32)
    return pos, keys[pos]


def spaced_index(seq, cap):
    """Build tuple of per-seed dicts {uint32_key: [pos, ...]} discarding repeats > cap."""
    tables = []
    for offsets in SPACED_SEEDS:
        pos, keys = _extract_spaced_keys(seq, offsets, SPACED_SPAN)
        if not len(pos):
            tables.append({})
            continue
        order = np.argsort(keys, kind="mergesort")
        skeys = keys[order]
        spos = pos[order]
        uniq, starts, counts = np.unique(skeys, return_index=True, return_counts=True)
        d = {}
        # Fast build skipping repeated k-mers (> cap)
        for u, st, ct in zip(uniq.tolist(), starts.tolist(), counts.tolist()):
            if ct <= cap:
                d[u] = spos[st:st + ct].tolist()
        tables.append(d)
    return tuple(tables)


def project_spaced(S, idx_tables, max_indel, min_anchor, min_cov):
    """Collinear spaced-seed chaining DP projector tolerant of SNPs and large indels."""
    L = len(S)
    if L < SPACED_SPAN:
        return None
    hit_set = set()
    for offsets, table in zip(SPACED_SEEDS, idx_tables):
        if not table:
            continue
        pos, keys = _extract_spaced_keys(S, offsets, SPACED_SPAN)
        for i, k in zip(pos.tolist(), keys.tolist()):
            js = table.get(k)
            if js:
                for j in js:
                    hit_set.add((i, j))
    if len(hit_set) < min_anchor:
        return None

    hits = sorted(hit_set)
    n_hits = len(hits)
    # Limit extreme hit sets on repetitive regions by keeping top diagonal neighborhood
    if n_hits > 6000:
        # Coarse diagonal binning (bin size = max(100, max_indel))
        bsize = max(100, max_indel)
        bct = Counter((j - i) // bsize for i, j in hits)
        top_bins = {b for b, _ in bct.most_common(3)}
        hits = [(i, j) for i, j in hits if ((j - i) // bsize) in top_bins or ((j - i) // bsize - 1) in top_bins or ((j - i) // bsize + 1) in top_bins]
        n_hits = len(hits)
        if n_hits < min_anchor:
            return None

    max_gap = max(L, max_indel + 400)
    lookback = 64
    scores = [float(SPACED_SPAN)] * n_hits
    prev = [-1] * n_hits

    best_idx = 0
    best_score = scores[0]
    for a in range(n_hits):
        ia, ja = hits[a]
        sa = float(SPACED_SPAN)
        pa = -1
        lo = max(0, a - lookback)
        for b in range(a - 1, lo - 1, -1):
            ib, jb = hits[b]
            di = ia - ib
            if di <= 0:
                continue
            if di > max_gap:
                break
            dj = ja - jb
            if dj <= 0 or dj > max_gap:
                continue
            gap = abs(dj - di)
            if gap > max_indel:
                continue
            gain = min(di, dj, SPACED_SPAN)
            pen = (2.0 + 0.04 * gap) if gap > 0 else 0.0
            cand = scores[b] + gain - pen
            if cand > sa:
                sa = cand
                pa = b
        scores[a] = sa
        prev[a] = pa
        if sa > best_score:
            best_score = sa
            best_idx = a

    chain = []
    cur = best_idx
    while cur != -1:
        chain.append(hits[cur])
        cur = prev[cur]
    chain.reverse()

    if len(chain) < min_anchor:
        return None

    covered = 0
    last_end = -1
    for i, _ in chain:
        s0 = max(i, last_end)
        e0 = min(L, i + SPACED_SPAN)
        if e0 > s0:
            covered += e0 - s0
        last_end = max(last_end, e0)
    cov = covered / float(L)
    if cov < min_cov:
        return None

    i0, j0 = chain[0]
    i1, j1 = chain[-1]
    start_w = j0 - i0
    end_w = j1 + (L - i1)
    if end_w <= start_w:
        return None
    proj_len = end_w - start_w
    if proj_len < max(SPACED_SPAN, int(0.25 * L)) or proj_len > max(int(3.0 * L), L + 2 * max_indel):
        return None
    return start_w, end_w, len(chain), cov


# ----------------------------------------------------------------- generic dispatcher
def build_target_index(seq, args):
    if args.proj_mode == "exact15":
        return kmer_index(seq, args.proj_k, args.proj_cap)
    return spaced_index(seq, args.proj_cap)


def run_project(S, idx, args):
    if args.proj_mode == "exact15":
        return project_exact15(S, idx, args.proj_k, args.proj_band, args.proj_min_anchors, args.proj_min_cov)
    return project_spaced(S, idx, args.proj_max_indel, args.proj_min_anchors, args.proj_min_cov)


def project(S, idx, k, band, min_anchor, min_cov):
    """Backward-compatible helper alias for exact15 projection."""
    return project_exact15(S, idx, k, band, min_anchor, min_cov)


def _check_back_projection(S, target, args):
    back = run_project(target, build_target_index(S, args), args)
    if back is None:
        return False
    return max(0, min(len(S), back[1]) - max(0, back[0])) >= 0.5 * len(S)


def project_cluster(task):
    """One promoter allele cluster: project each anchored peak onto the other copies."""
    cid, gene_list, peaks = task
    fa, genes, a = W["fa"], W["genes"], W["args"]
    out = []
    win = {}
    for g in gene_list:
        gi = genes[g]
        clen = fa.length(gi[0]) if gi[0] in fa.index else 0
        if clen == 0:
            continue
        w0, w1 = window_of(gi, a.tss_up, a.tss_down, a.proj_pad, clen)
        seq = fa.fetch(gi[0], w0, w1)
        if gi[3] == "-":
            seq = revcomp(seq)
        win[g] = (w0, w1, build_target_index(seq, a))
    for pname, chrom, s, e, src in peaks:
        S = fa.fetch(chrom, s, e)
        if not S:
            continue
        if genes[src][3] == "-":
            S = revcomp(S)
        for t in gene_list:
            if t == src or t not in win:
                continue
            w0, w1, idx = win[t]
            r = run_project(S, idx, a)
            if r is None:
                out.append((cid, pname, src, t, None, None, None, 0, 0.0, "promoter"))
                continue
            sw, ew, na, cov = r
            tchrom, _, _, tstrand = genes[t]
            if tstrand == "+":
                gs, ge = w0 + sw, w0 + ew
            else:
                gs, ge = w1 - ew, w1 - sw
            gs, ge = max(gs, w0), min(ge, w1)
            if ge <= gs:
                out.append((cid, pname, src, t, None, None, None, 0, 0.0, "promoter"))
                continue
            if a.projection_check == "back_projection_consistency":
                target = fa.fetch(tchrom, gs, ge)
                if tstrand == "-":
                    target = revcomp(target)
                if not _check_back_projection(S, target, a):
                    out.append((cid, pname, src, t, None, None, None, 0, 0.0, "promoter"))
                    continue
            out.append((cid, pname, src, t, tchrom, gs, ge, na, cov, "promoter"))
    return out


def project_distal_group(task):
    """
    Project distal peaks sharing a flanking-synteny anchor onto homoeologous intergenic windows.
    task = (syn_cid, peaks_info, target_windows)
      peaks_info: [(pname, chrom, s, e, src_orient, src_label), ...]
      target_windows: [(tchrom, w0, w1, invert_bool, target_label, target_anc), ...]
    """
    syn_cid, peaks_info, target_windows = task
    fa, a = W["fa"], W["args"]
    out = []
    # Index each unique target window once for all distal peaks in this syntenic interval
    indexed = []
    for tchrom, w0, w1, invert, tlabel, tanc in target_windows:
        if tchrom not in fa.index:
            continue
        clen = fa.length(tchrom)
        ww0, ww1 = max(0, w0), min(clen, w1)
        if ww1 - ww0 < SPACED_SPAN:
            continue
        seq = fa.fetch(tchrom, ww0, ww1)
        if invert:
            seq = revcomp(seq)
        indexed.append((tchrom, ww0, ww1, invert, tlabel, tanc, build_target_index(seq, a)))

    for pname, chrom, s, e, src_orient, src_label in peaks_info:
        S = fa.fetch(chrom, s, e)
        if not S:
            continue
        if src_orient == "-":
            S = revcomp(S)
        for tchrom, ww0, ww1, invert, tlabel, tanc, idx in indexed:
            # Skip projecting onto overlapping source window on the same chromosome
            if tchrom == chrom and ww0 <= s and e <= ww1:
                continue
            r = run_project(S, idx, a)
            if r is None:
                out.append((syn_cid, pname, src_label, tlabel, None, None, None, 0, 0.0, "distal_syntenic", tanc))
                continue
            sw, ew, na, cov = r
            if not invert:
                gs, ge = ww0 + sw, ww0 + ew
            else:
                gs, ge = ww1 - ew, ww1 - sw
            gs, ge = max(gs, ww0), min(ge, ww1)
            if ge <= gs:
                out.append((syn_cid, pname, src_label, tlabel, None, None, None, 0, 0.0, "distal_syntenic", tanc))
                continue
            if a.projection_check == "back_projection_consistency":
                target = fa.fetch(tchrom, gs, ge)
                if invert:
                    target = revcomp(target)
                if not _check_back_projection(S, target, a):
                    out.append((syn_cid, pname, src_label, tlabel, None, None, None, 0, 0.0, "distal_syntenic", tanc))
                    continue
            out.append((syn_cid, pname, src_label, tlabel, tchrom, gs, ge, na, cov, "distal_syntenic", tanc))
    return out


# ----------------------------------------------------------------- union-find
class UF(object):
    def __init__(self, n):
        self.p = list(range(n))
        self.labels = [set() for _ in range(n)]
        self.rejected_cross_cluster_unions = 0

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            labels = self.labels[ra] | self.labels[rb]
            if len(labels) > 1:
                self.rejected_cross_cluster_unions += 1
                return False
            self.p[max(ra, rb)] = min(ra, rb)
            self.labels[min(ra, rb)] = labels
        return True


def _unanimous_ancestry(gene_ids, anc, lin_default):
    if not anc:
        return lin_default
    lins = sorted({anc.get(g, lin_default) for g in gene_ids if g})
    if not lins:
        return lin_default
    return lins[0] if len(lins) == 1 else "MIXED"


def main():
    ap = argparse.ArgumentParser(description="AllelePeak v1.2 Step 02: build HRU features")
    ap.add_argument("--peaks", required=True, help="consensus_peaks.bed or narrowPeak")
    ap.add_argument("--gff", required=True)
    ap.add_argument("--clusters", required=True, help="GraphAllele my_cluster.tsv")
    ap.add_argument("--ancestry", default="",
                    help="Clean_Gene_Ancestry_Mapping.tsv (may be omitted when ploidy=auto/diploid)")
    ap.add_argument("--ploidy", choices=["diploid", "auto", "allo"], default="allo")
    ap.add_argument("--genome", required=True, help="unmasked genome FASTA (needs .fai)")
    ap.add_argument("--lineage-map", default="")
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("-t", "--threads", type=int, default=8)
    ap.add_argument("--tss-up", type=int, default=3000)
    ap.add_argument("--tss-down", type=int, default=1000)
    ap.add_argument("--proj-pad", type=int, default=500)
    ap.add_argument("--proj-mode", choices=["spaced_banded", "exact15"], default="spaced_banded",
                    help="spaced_banded tolerates higher SNP divergence and large indels; exact15 is legacy v1.1")
    ap.add_argument("--proj-k", type=int, default=15)
    ap.add_argument("--proj-cap", type=int, default=8)
    ap.add_argument("--proj-band", type=int, default=30)
    ap.add_argument("--proj-max-indel", type=int, default=500,
                    help="maximum indel size tolerated in spaced_banded collinear chaining (bp)")
    ap.add_argument("--proj-min-anchors", type=int, default=4)
    ap.add_argument("--proj-min-cov", type=float, default=0.3)
    ap.add_argument("--merge-gap", type=int, default=0)
    ap.add_argument("--no-projection", action="store_true")
    ap.add_argument("--projection-check", choices=["forward", "back_projection_consistency"],
                    default="back_projection_consistency")
    ap.add_argument("--distal-projection", choices=["flanking_synteny", "off"], default="flanking_synteny",
                    help="project distal peaks via flanking syntenic cluster genes")
    ap.add_argument("--distal-max-flank", type=int, default=50000,
                    help="maximum distance from distal peak midpoint to flanking cluster gene TSS (bp)")
    ap.add_argument("--distal-window-pad", type=int, default=5000,
                    help="padding around expected syntenic intergenic target window (bp)")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    lmap = parse_lineage_map(args.lineage_map)

    # ---------------------------------------------------------- 1. Load
    genes = parse_gff_genes(args.gff)
    anc = load_ancestry(args.ancestry, lmap) if args.ancestry else {}
    lin_default = "UNKNOWN" if args.ancestry else ""
    c2g, g2c = load_clusters(args.clusters)
    fa = Fasta(args.genome)
    peaks = read_peaks(args.peaks)
    log("[02] genes {:,} | allele clusters {:,} | lineage table {:,} | peaks {:,} | ploidy={} | proj_mode={} | distal={}".format(
        len(genes), len(c2g), len(anc), len(peaks), args.ploidy, args.proj_mode, args.distal_projection))

    if c2g:
        _sizes = [len(v) for v in c2g.values()]
        _n1 = sum(1 for s in _sizes if s <= 1)
        _frac1 = _n1 / len(_sizes)
        _med = sorted(_sizes)[len(_sizes) // 2]
        if _frac1 >= 0.9 and _med <= 1:
            log("[02] [WARN] {:.1%} of the allele clusters are singletons (median cluster size={}) -> [no separable copies].".format(_frac1, _med))

    n_cg = sum(len(v) for v in c2g.values())
    n_cg_found = sum(1 for g in g2c if g in genes)
    log("[02] cluster genes found in the GFF {:,}/{:,} ({:.1%})".format(
        n_cg_found, n_cg, n_cg_found / max(n_cg, 1)))
    if n_cg_found < 0.5 * n_cg:
        log("[WARN] more than half of the cluster genes are missing from the GFF; please check that the gene IDs are consistent")
    chrom_missing = {g[0] for g in genes.values() if g[0] not in fa.index}
    if chrom_missing:
        log("[WARN] {} GFF chromosomes are not present in the FASTA (e.g. {})".format(
            len(chrom_missing), ",".join(sorted(chrom_missing)[:3])))
    for c, s, e, n in peaks[:1000]:
        if c not in fa.index:
            die("peak chromosome {} is not present in the genome FASTA -- are the peaks and the genome the same version?".format(c))
    n_oob = sum(1 for c, s, e, n in peaks if c in fa.index and e > fa.length(c))
    if n_oob:
        log("[WARN] {} peaks extend past the chromosome length (they will be truncated)".format(n_oob))

    # ---------------------------------------------------------- 2. peak anchoring
    win_by_chrom = defaultdict(list)
    cgenes_by_chrom = defaultdict(list)  # (tss, gene_id, cid, strand) for cluster genes
    for g, gi in genes.items():
        t = tss_of(gi)
        if gi[3] == "+":
            ws, we = t - args.tss_up, t + args.tss_down + 1
        else:
            ws, we = t - args.tss_down, t + args.tss_up + 1
        win_by_chrom[gi[0]].append((max(0, ws), we, t, g))
        if g in g2c and gi[0] in fa.index:
            cgenes_by_chrom[gi[0]].append((t, g, g2c[g], gi[3]))

    wstarts = {}
    maxw = args.tss_up + args.tss_down + 1
    for c in win_by_chrom:
        win_by_chrom[c].sort()
        wstarts[c] = [w[0] for w in win_by_chrom[c]]

    cg_tsss = {}
    for c in cgenes_by_chrom:
        cgenes_by_chrom[c].sort()
        cg_tsss[c] = [row[0] for row in cgenes_by_chrom[c]]

    # Pre-index cluster -> list of (chrom, tss, gene_id, strand) for synteny lookup
    cluster_loci = defaultdict(list)
    for cid, glist in c2g.items():
        for g in glist:
            if g in genes and genes[g][0] in fa.index:
                gi = genes[g]
                cluster_loci[cid].append((gi[0], tss_of(gi), g, gi[3]))

    anchor = []  # (name, chrom, s, e, gene, dist, cid, lin, cls)
    distal_tasks_raw = {}  # key -> {'syn_cid', 'peaks', 'targets'}

    for c, s, e, name in peaks:
        if c in fa.index:
            e = min(e, fa.length(c))
        best, bd, bdist = None, None, None
        wl = win_by_chrom.get(c)
        mid = (s + e) / 2.0
        if wl:
            lo = bisect.bisect_left(wstarts[c], s - maxw)
            hi = bisect.bisect_left(wstarts[c], e)
            for i in range(lo, hi):
                ws, we, t, g = wl[i]
                if we > s and ws < e:
                    d = abs(mid - t)
                    if bd is None or d < bd:
                        bd, best = d, g
                        bdist = (mid - t) if genes[g][3] == "+" else (t - mid)
        if best is not None:
            if best in g2c:
                cls = "cluster_promoter"
                cid, lin = g2c[best], anc.get(best, lin_default)
            else:
                cls = "noncluster_promoter"
                cid, lin = "", anc.get(best, lin_default)
            anchor.append((name, c, s, e, best, bdist, cid, lin, cls))
            continue

        # Distal peak: attempt flanking-synteny anchoring if enabled
        if args.distal_projection == "flanking_synteny" and not args.no_projection and c in cgenes_by_chrom:
            cgl = cgenes_by_chrom[c]
            tlist = cg_tsss[c]
            pos = bisect.bisect_left(tlist, mid)
            left_rec = cgl[pos - 1] if pos > 0 and (mid - cgl[pos - 1][0]) <= args.distal_max_flank else None
            right_rec = cgl[pos] if pos < len(cgl) and (cgl[pos][0] - mid) <= args.distal_max_flank else None

            syn_targets = []
            syn_cid = ""
            src_orient = "+"
            src_label = ""
            syn_lin = lin_default

            # Case A: two distinct flanking clusters bracket this distal peak
            if left_rec is not None and right_rec is not None and left_rec[2] != right_rec[2]:
                lt, lg, lcid, _ = left_rec
                rt, rg, rcid, _ = right_rec
                src_span = max(1, rt - lt)
                max_target_span = max(2 * src_span + 10000, 100000)
                by_chr_r = defaultdict(list)
                for rc_chr, rc_t, rc_g, _ in cluster_loci.get(rcid, []):
                    by_chr_r[rc_chr].append((rc_t, rc_g))
                for lc_chr, lc_t, lc_g, _ in cluster_loci.get(lcid, []):
                    if lc_chr not in by_chr_r:
                        continue
                    best_r = None
                    best_sp = None
                    for rc_t, rc_g in by_chr_r[lc_chr]:
                        if lc_g == lg and rc_g == rg:
                            continue
                        sp = abs(rc_t - lc_t)
                        if sp <= max_target_span and (best_sp is None or sp < best_sp):
                            best_sp = sp
                            best_r = (rc_t, rc_g)
                    if best_r is None:
                        continue
                    rc_t, rc_g = best_r
                    invert = rc_t < lc_t
                    w0 = min(lc_t, rc_t) - args.distal_window_pad
                    w1 = max(lc_t, rc_t) + args.distal_window_pad
                    # Cap extreme target window around fractional position if very wide
                    if w1 - w0 > 80000:
                        frac = (mid - lt) / float(src_span)
                        exp_pos = (lc_t - frac * abs(lc_t - rc_t)) if invert else (lc_t + frac * abs(rc_t - lc_t))
                        half = max(args.distal_window_pad, int(0.35 * best_sp), 15000)
                        w0 = max(w0, int(exp_pos - half))
                        w1 = min(w1, int(exp_pos + half))
                    tanc = _unanimous_ancestry([lc_g, rc_g], anc, lin_default)
                    syn_targets.append((lc_chr, w0, w1, invert, f"{lc_g}|{rc_g}", tanc))
                if syn_targets:
                    c_pair = sorted([lcid, rcid])
                    syn_cid = f"SYN:{c_pair[0]}|{c_pair[1]}"
                    src_orient = "+"
                    src_label = f"{lg}|{rg}"
                    syn_lin = _unanimous_ancestry([lg, rg], anc, lin_default)

            # Case B: single flanking cluster gene (or tandem same-cluster flanks)
            if not syn_targets and (left_rec is not None or right_rec is not None):
                if left_rec is not None and right_rec is not None:
                    pick = left_rec if (mid - left_rec[0]) <= (right_rec[0] - mid) else right_rec
                else:
                    pick = left_rec or right_rec
                at, ag, acid, astrand = pick
                rel_off = (mid - at) if astrand == "+" else (at - mid)
                half_span = abs(rel_off) + (e - s) + args.distal_window_pad
                for tc_chr, tc_t, tc_g, tc_strand in cluster_loci.get(acid, []):
                    if tc_g == ag:
                        continue
                    # Place target search window on the same strand-relative side of tc_g
                    if rel_off >= 0:
                        # downstream side in anchor gene's strand orientation
                        if tc_strand == "+":
                            w0, w1 = tc_t - args.proj_pad, int(tc_t + half_span)
                            invert = False
                        else:
                            w0, w1 = int(tc_t - half_span), tc_t + args.proj_pad
                            invert = True
                    else:
                        # upstream side in anchor gene's strand orientation
                        if tc_strand == "+":
                            w0, w1 = int(tc_t - half_span), tc_t + args.proj_pad
                            invert = False
                        else:
                            w0, w1 = tc_t - args.proj_pad, int(tc_t + half_span)
                            invert = True
                    tanc = _unanimous_ancestry([tc_g], anc, lin_default)
                    syn_targets.append((tc_chr, w0, w1, invert, tc_g, tanc))
                if syn_targets:
                    syn_cid = f"SYN:{acid}"
                    src_orient = astrand
                    src_label = ag
                    syn_lin = _unanimous_ancestry([ag], anc, lin_default)

            if syn_targets:
                # Deduplicate target windows by (chrom, w0, w1, invert)
                tkey = (syn_cid, tuple(sorted((t[0], t[1], t[2], t[3]) for t in syn_targets)))
                if tkey not in distal_tasks_raw:
                    distal_tasks_raw[tkey] = {"syn_cid": syn_cid, "peaks": [], "targets": syn_targets}
                distal_tasks_raw[tkey]["peaks"].append((name, c, s, e, src_orient, src_label))
                anchor.append((name, c, s, e, "", None, syn_cid, syn_lin, "distal_syntenic"))
                continue

        anchor.append((name, c, s, e, "", None, "", lin_default if False else "", "distal"))

    with open(os.path.join(args.outdir, "peak_anchor.tsv"), "w") as fo:
        fo.write("PeakID\tChrom\tStart\tEnd\tAnchorGene\tDistToTSS\tClusterID\tAncestry\tClass\n")
        for r in anchor:
            fo.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
                r[0], r[1], r[2], r[3], r[4], "" if r[5] is None else int(round(r[5])),
                r[6], r[7], r[8]))
    cls_ct = Counter(r[8] for r in anchor)
    log("[02] peak anchoring: " + ", ".join("{}={:,}".format(k, v) for k, v in cls_ct.most_common()))

    # ---------------------------------------------------------- 3. homeologous projection
    tasks = defaultdict(list)
    for r in anchor:
        if r[8] == "cluster_promoter":
            tasks[r[6]].append((r[0], r[1], r[2], r[3], r[4]))

    proj = []
    distal_proj = []
    if not args.no_projection:
        _mctx = "fork" if "fork" in mp.get_all_start_methods() else "spawn"
        if tasks:
            task_list = []
            for cid, pk in tasks.items():
                gl = [g for g in c2g.get(cid, []) if g in genes and genes[g][0] in fa.index]
                if len(gl) >= 2:
                    task_list.append((cid, gl, pk))
            log("[02] promoter projection ({}): {:,} clusters, {:,} anchored peaks ({} threads)".format(
                args.proj_mode, len(task_list), sum(len(t[2]) for t in task_list), args.threads))
            if args.threads > 1 and len(task_list) > 1:
                pool = mp.get_context(_mctx).Pool(args.threads, initializer=init_worker,
                                                  initargs=(args.genome, genes, args))
                for i, res in enumerate(pool.imap_unordered(project_cluster, task_list, chunksize=16)):
                    proj.extend(res)
                    if (i + 1) % 5000 == 0:
                        log("[02]   ... {:,}/{:,} clusters".format(i + 1, len(task_list)))
                pool.close()
                pool.join()
            else:
                init_worker(args.genome, genes, args)
                for t in task_list:
                    proj.extend(project_cluster(t))

        if distal_tasks_raw:
            dlist = [(v["syn_cid"], v["peaks"], v["targets"]) for v in distal_tasks_raw.values()]
            log("[02] distal synteny projection ({}): {:,} syntenic intervals, {:,} distal peaks ({} threads)".format(
                args.proj_mode, len(dlist), sum(len(t[1]) for t in dlist), args.threads))
            if args.threads > 1 and len(dlist) > 1:
                pool = mp.get_context(_mctx).Pool(args.threads, initializer=init_worker,
                                                  initargs=(args.genome, genes, args))
                for res in pool.imap_unordered(project_distal_group, dlist, chunksize=8):
                    distal_proj.extend(res)
                pool.close()
                pool.join()
            else:
                init_worker(args.genome, genes, args)
                for t in dlist:
                    distal_proj.extend(project_distal_group(t))

    n_try = len(proj)
    n_ok = sum(1 for p in proj if p[4] is not None)
    n_dtry = len(distal_proj)
    n_dok = sum(1 for p in distal_proj if p[4] is not None)
    log("[02] promoter projections {:,}/{:,} ({:.1%}) | distal projections {:,}/{:,} ({:.1%})".format(
        n_ok, n_try, n_ok / max(n_try, 1), n_dok, n_dtry, n_dok / max(n_dtry, 1)))

    with open(os.path.join(args.outdir, "projections.tsv"), "w") as fo:
        fo.write("ClusterID\tSourcePeak\tSourceGene\tTargetGene\tChrom\tStart\tEnd\tN_Anchors\tCoverage\tProjectionClass\n")
        for p in proj:
            fo.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3f}\t{}\n".format(
                p[0], p[1], p[2], p[3], p[4] or "", "" if p[5] is None else p[5],
                "" if p[6] is None else p[6], p[7], p[8], p[9]))
        for p in distal_proj:
            fo.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3f}\t{}\n".format(
                p[0], p[1], p[2], p[3], p[4] or "", "" if p[5] is None else p[5],
                "" if p[6] is None else p[6], p[7], p[8], p[9]))

    # ---------------------------------------------------------- 4. build features + groups
    # item: (chrom, s, e, kind, gene, cid, peakname, cov, explicit_lin)
    # Track which distal_syntenic peaks actually found >=1 projected copy (or overlap another)
    distal_projected_peaks = {p[1] for p in distal_proj if p[4] is not None}

    items = []
    peak_item = {}
    for r in anchor:
        name, c, s, e, g, _, cid, lin, cls = r
        if e <= s:
            continue
        if cls == "cluster_promoter":
            kind = "called"
        elif cls == "distal_syntenic" and name in distal_projected_peaks:
            kind = "called"
        elif cls == "noncluster_promoter":
            kind = "orphan_noncluster"
            cid = ""
        else:
            kind = "orphan_distal"
            cid = ""
            lin = ""
        peak_item[name] = len(items)
        items.append((c, s, e, kind, g, cid, name, None, lin))

    proj_links = []
    for p in proj:
        if p[4] is None:
            continue
        cid, pname, src, t, c, s, e, na, cov, _ = p
        proj_links.append((len(items), peak_item[pname]))
        items.append((c, s, e, "projected", t, cid, "", cov, anc.get(t, lin_default) if anc else ""))

    for p in distal_proj:
        if p[4] is None:
            continue
        syn_cid, pname, src_lbl, tgt_lbl, c, s, e, na, cov, _, tanc = p
        proj_links.append((len(items), peak_item[pname]))
        # Gene intentionally empty for distal projected features so gene_counts stays pure
        items.append((c, s, e, "projected", "", syn_cid, "", cov, tanc))

    uf = UF(len(items))
    for i, item in enumerate(items):
        if item[5]:
            uf.labels[i].add(item[5])
    for a, b in proj_links:
        uf.union(a, b)
    by_chrom = defaultdict(list)
    for i, it in enumerate(items):
        by_chrom[it[0]].append(i)
    for c, lst in by_chrom.items():
        lst.sort(key=lambda i: (items[i][1], items[i][2]))
        active = []
        for i in lst:
            s, e = items[i][1], items[i][2]
            gap = max(args.merge_gap, 0) + (1 if args.merge_gap > 0 else 0)
            active = [j for j in active if items[j][2] + gap > s]
            for j in active:
                uf.union(i, j)
            active.append(i)

    comp = defaultdict(list)
    for i in range(len(items)):
        comp[uf.find(i)].append(i)

    feats = []
    groups = []
    rank_kind = {"called": 0, "projected": 1, "orphan_noncluster": 2, "orphan_distal": 3}
    for root, members in comp.items():
        is_hru = any(items[i][3] in ("called", "projected") for i in members)
        cids = sorted({items[i][5] for i in members if items[i][5]})
        per_chrom = defaultdict(list)
        for i in members:
            per_chrom[items[i][0]].append(i)
        gfeats = []
        for c, lst in per_chrom.items():
            lst.sort(key=lambda i: items[i][1])
            block = []
            bend = -1
            for i in lst + [None]:
                if i is not None and block and items[i][1] < bend + max(args.merge_gap, 0) + (1 if args.merge_gap > 0 else 0):
                    block.append(i)
                    bend = max(bend, items[i][2])
                    continue
                if block:
                    gfeats.append((c, block))
                if i is not None:
                    block = [i]
                    bend = items[i][2]
        groups.append((is_hru, cids, gfeats))

    for is_hru, cids, gfeats in groups:
        recs = []
        for c, block in gfeats:
            s = min(items[i][1] for i in block)
            e = max(items[i][2] for i in block)
            kinds = sorted({items[i][3] for i in block}, key=lambda k: rank_kind[k])
            kind = kinds[0]
            if kind == "called" or ("called" in kinds):
                typ = "called"
            elif kind == "projected":
                typ = "called" if any(k.startswith("orphan") for k in kinds) else "projected"
            else:
                typ = kind
            gset = sorted({items[i][4] for i in block if items[i][4]})
            if is_hru:
                cg = sorted({items[i][4] for i in block if items[i][3] in ("called", "projected") and items[i][4]})
                gset = cg or gset
            gene = ",".join(gset)
            if gset:
                lins = sorted({anc.get(g, lin_default) for g in gset})
            else:
                lins = sorted({items[i][8] for i in block if items[i][8]})
            lin = lins[0] if len(lins) == 1 else ("MIXED" if lins else lin_default)
            pids = sorted({items[i][6] for i in block if items[i][6]})
            covs = [items[i][7] for i in block if items[i][7] is not None]
            recs.append([c, s, e, typ, gene, lin, ",".join(pids),
                         "{:.3f}".format(max(covs)) if covs else "NA"])
        feats.append((is_hru, ";".join(cids), recs))

    fa_len = fa.lengths()
    chrom_rank = {c: i for i, c in enumerate(fa.order)}
    flat = []
    for gi, (is_hru, cidstr, recs) in enumerate(feats):
        for r in recs:
            flat.append((chrom_rank.get(r[0], 10 ** 9), r[1], r[2], gi, r))
    flat.sort()
    grp_id = {}
    n_hru = n_og = 0
    for _, _, _, gi, r in flat:
        if gi not in grp_id:
            if feats[gi][0]:
                n_hru += 1
                grp_id[gi] = "HRU_{:07d}".format(n_hru)
            else:
                n_og += 1
                grp_id[gi] = "OG_{:07d}".format(n_og)

    fpath = os.path.join(args.outdir, "features.tsv")
    bpath = os.path.join(args.outdir, "features.bed")
    gstats = defaultdict(lambda: {"cid": "", "n": 0, "called": 0, "projected": 0,
                                  "genes": [], "lin": Counter(), "orphan": 0})
    type_ct = Counter()
    with open(fpath, "w") as fo, open(bpath, "w") as fb:
        fo.write("\t".join(FEATURE_COLS) + "\n")
        for n, (_, _, _, gi, r) in enumerate(flat, 1):
            fid = "F{:08d}".format(n)
            c, s, e, typ, gene, lin, pids, cov = r
            if c in fa_len:
                e = min(e, fa_len[c])
            gid = grp_id[gi]
            cidstr = feats[gi][1]
            fo.write("\t".join(str(x) for x in [fid, c, s, e, e - s, gid, cidstr, gene, lin,
                                               typ, pids, cov]) + "\n")
            fb.write("{}\t{}\t{}\t{}\t0\t.\n".format(c, s, e, fid))
            type_ct[typ] += 1
            st = gstats[gid]
            st["cid"] = cidstr
            st["n"] += 1
            if typ == "called":
                st["called"] += 1
            elif typ == "projected":
                st["projected"] += 1
            else:
                st["orphan"] += 1
            if gene:
                st["genes"].append(gene)
            st["lin"][lin] += 1

    with open(os.path.join(args.outdir, "groups.tsv"), "w") as fo:
        fo.write("GroupID\tClusterID\tN_Features\tN_Called\tN_Projected\tN_Orphan\tLineages\tGenes\n")
        for gid in sorted(gstats):
            st = gstats[gid]
            fo.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
                gid, st["cid"], st["n"], st["called"], st["projected"], st["orphan"],
                ",".join("{}:{}".format(k, v) for k, v in sorted(st["lin"].items())),
                ";".join(st["genes"])))

    hru_sizes = Counter(min(gstats[g]["n"], 15) for g in gstats if g.startswith("HRU_"))
    distal_hru_count = sum(1 for g, st in gstats.items() if g.startswith("HRU_") and st["cid"].startswith("SYN:"))
    stats = {
        "n_peaks": len(peaks),
        "rejected_cross_cluster_union_attempts": uf.rejected_cross_cluster_unions,
        "peak_class": dict(cls_ct),
        "projection_mode": args.proj_mode,
        "distal_projection": args.distal_projection,
        "projection_attempts": n_try,
        "projection_found": n_ok,
        "distal_projection_attempts": n_dtry,
        "distal_projection_found": n_dok,
        "distal_hru_groups": distal_hru_count,
        "n_features": len(flat),
        "feature_types": dict(type_ct),
        "n_hru_groups": n_hru,
        "n_orphan_groups": n_og,
        "hru_group_size_hist": {str(k): v for k, v in sorted(hru_sizes.items())},
        "params": vars(args),
    }
    write_json(stats, os.path.join(args.outdir, "features_stats.json"))
    log("[02] {:,} features: {} | HRU groups {:,} (distal syntenic {:,}), orphan {:,}".format(
        len(flat), ", ".join("{}={:,}".format(k, v) for k, v in type_ct.most_common()),
        n_hru, distal_hru_count, n_og))
    log("[02] output: {}".format(fpath))


if __name__ == "__main__":
    main()
