"""Data-driven minimal resolvable unit grouping (Terminus-style) within HRUs.

Collapses indistinguishable or strongly anti-correlated homoeologous copies within the
same HRU into minimal resolvable units using inferential replicates, while preserving
all cleanly resolved copies as single-copy units and never merging across different HRUs.
"""
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
from .util import load_json, save_json, log


def _read_tsv(path):
    with open(path, encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def _write_tsv(path, header, rows):
    with open(path, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(header)
        w.writerows(rows)


def _compute_infrv(reps_list, pseudocount=5.0):
    """Mean inferential relative variance across samples for a list of (R,) arrays."""
    if not reps_list:
        return 0.0
    vals = []
    for arr in reps_list:
        mu = float(arr.mean())
        var = float(arr.var(ddof=1)) if len(arr) > 1 else 0.0
        vals.append(max(var - mu, 0.0) / (mu + pseudocount))
    return float(np.mean(vals))


def _pair_metrics(reps_u, reps_v):
    """Compute pooled replicate correlation and variance reduction ratio Var(u+v)/(Var(u)+Var(v))."""
    corrs = []
    sum_var_uv = 0.0
    sum_var_sep = 0.0
    for u, v in zip(reps_u, reps_v):
        if len(u) < 2:
            continue
        vu = float(u.var(ddof=1))
        vv = float(v.var(ddof=1))
        if vu <= 1e-12 and vv <= 1e-12:
            continue
        vuv = float((u + v).var(ddof=1))
        sum_var_uv += vuv
        sum_var_sep += (vu + vv)
        if vu > 1e-12 and vv > 1e-12:
            cov = float(np.cov(u, v, ddof=1)[0, 1])
            corrs.append(cov / np.sqrt(vu * vv))
    if sum_var_sep <= 1e-12:
        return 0.0, 1.0
    ratio = sum_var_uv / sum_var_sep
    mean_corr = float(np.mean(corrs)) if corrs else 0.0
    return mean_corr, ratio


def build_resolvable_units(features_path, ip_samples, quant_root, out_dir,
                           corr_threshold=-0.5, var_reduction=0.75,
                           min_infrv=0.1, infrv_pseudocount=5.0):
    """Build minimal resolvable units from per-sample quant outputs and inferential replicates."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    ft = _read_tsv(features_path)
    F = len(ft)
    names = [s['sample'] for s in ip_samples]

    qrows = {}
    counts = []
    reps_by_sample = {}
    conditional = False
    for s in ip_samples:
        name = s['sample']
        qpath = Path(quant_root) / name / (name + '.quant.tsv')
        spath = Path(quant_root) / name / (name + '.quant_stats.json')
        rpath = Path(quant_root) / name / 'inferential_replicates.npy'
        rows = _read_tsv(qpath)
        if [r['FeatureID'] for r in rows] != [f['FeatureID'] for f in ft]:
            raise ValueError('Feature ID mismatch in grouping for sample ' + name)
        qrows[name] = rows
        counts.append(np.array([float(r['EM_Count']) for r in rows], dtype=np.float64))
        st = load_json(spath) if spath.is_file() else {}
        boot = st.get('bootstrap', {})
        if rpath.is_file() and boot.get('conditional_sd_valid', boot.get('sd_valid', False)):
            conditional = conditional or (not boot.get('sd_valid', False))
            reps_by_sample[name] = np.load(rpath, mmap_mode='r')

    X = np.stack(counts, axis=1)  # (F, n_samples)
    rep_samples = [n for n in names if n in reps_by_sample]

    # Pre-index per-sample structural blocks and shared EC patterns with boundary warnings
    exact_groups = defaultdict(list)
    boundary_patterns = defaultdict(list)
    for name in names:
        rows = qrows[name]
        by_blk = defaultdict(list)
        by_pat = defaultdict(list)
        for i, r in enumerate(rows):
            blk = r.get('Structural_Block', '').strip()
            if blk:
                by_blk[blk].append(i)
            pat = r.get('Shared_EC_Pattern', '').strip()
            if pat:
                by_pat[pat].append((i, r.get('Evidence_Status', '')))
        for blk, ix in by_blk.items():
            if len(ix) > 1:
                exact_groups[(name, blk)] = ix
        for pat, items in by_pat.items():
            if len(items) > 1 and any(st == 'boundary_or_weak_fit' for _, st in items):
                boundary_patterns[(name, pat)] = [i for i, _ in items]

    # Group features by GroupID (HRU or OG)
    by_hru = defaultdict(list)
    for i, f in enumerate(ft):
        by_hru[f['GroupID']].append(i)

    # Map each feature to its mandatory merge links (strictly inside the same HRU)
    adj_exact = defaultdict(set)
    adj_boundary = defaultdict(set)
    for ix in exact_groups.values():
        gids = {ft[i]['GroupID'] for i in ix}
        if len(gids) == 1:
            for a in ix:
                for b in ix:
                    if a != b:
                        adj_exact[a].add(b)
    for ix in boundary_patterns.values():
        gids = {ft[i]['GroupID'] for i in ix}
        if len(gids) == 1:
            for a in ix:
                for b in ix:
                    if a != b:
                        adj_boundary[a].add(b)

    def get_rep_list(indices):
        return [reps_by_sample[n][:, indices].sum(axis=1) for n in rep_samples]

    units = []  # dicts describing each minimal resolvable unit
    for gid in sorted(by_hru):
        members = by_hru[gid]
        is_hru = gid.startswith('HRU_')
        if not is_hru or len(members) == 1:
            for i in members:
                rlist = get_rep_list([i])
                iv = _compute_infrv(rlist, infrv_pseudocount)
                units.append({
                    'gid': gid,
                    'cid': ft[i].get('ClusterID', ''),
                    'indices': [i],
                    'type': 'single_copy' if is_hru else 'orphan',
                    'reason': 'none',
                    'infrv_before': iv,
                    'infrv_after': iv,
                    'var_ratio': 1.0,
                })
            continue

        # Stage 1: connected components of mandatory exact/boundary merges inside this HRU
        mem_set = set(members)
        visited = set()
        clusters = []  # list of dict {'indices': [...], 'reasons': set(), 'reps': [...]}
        for start in members:
            if start in visited:
                continue
            stack = [start]
            comp = []
            reasons = set()
            visited.add(start)
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nb in adj_exact.get(cur, ()):
                    if nb in mem_set and nb not in visited:
                        visited.add(nb)
                        stack.append(nb)
                        reasons.add('exact_structural_equivalence')
                for nb in adj_boundary.get(cur, ()):
                    if nb in mem_set and nb not in visited:
                        visited.add(nb)
                        stack.append(nb)
                        reasons.add('boundary_shared_ec_pattern')
            comp.sort()
            rlist = get_rep_list(comp)
            clusters.append({
                'indices': comp,
                'reasons': reasons,
                'reps': rlist,
                'infrv': _compute_infrv(rlist, infrv_pseudocount),
            })

        # Stage 2: greedy Terminus-style negative-covariance merging within this HRU
        if rep_samples and len(clusters) > 1:
            while len(clusters) > 1:
                best_pair = None
                best_ratio = var_reduction + 1e-9
                for a in range(len(clusters)):
                    for b in range(a + 1, len(clusters)):
                        if max(clusters[a]['infrv'], clusters[b]['infrv']) < min_infrv:
                            continue
                        corr, ratio = _pair_metrics(clusters[a]['reps'], clusters[b]['reps'])
                        if corr <= corr_threshold and ratio <= var_reduction and ratio < best_ratio:
                            best_ratio = ratio
                            best_pair = (a, b)
                if best_pair is None:
                    break
                a, b = best_pair
                merged_idx = sorted(clusters[a]['indices'] + clusters[b]['indices'])
                merged_reps = [ru + rv for ru, rv in zip(clusters[a]['reps'], clusters[b]['reps'])]
                merged_reasons = clusters[a]['reasons'] | clusters[b]['reasons'] | {'negative_inferential_covariance'}
                clusters[a] = {
                    'indices': merged_idx,
                    'reasons': merged_reasons,
                    'reps': merged_reps,
                    'infrv': _compute_infrv(merged_reps, infrv_pseudocount),
                }
                clusters.pop(b)

        # Finalize units for this HRU
        clusters.sort(key=lambda c: c['indices'][0])
        for c in clusters:
            idx = c['indices']
            # Compute before/after variance metrics
            indiv_infrvs = [_compute_infrv(get_rep_list([i]), infrv_pseudocount) for i in idx]
            infrv_before = float(np.mean(indiv_infrvs)) if indiv_infrvs else 0.0
            infrv_after = c['infrv']
            var_ratio = 1.0
            if len(idx) > 1 and rep_samples:
                sum_indiv = 0.0
                sum_merged = 0.0
                for s_i, n in enumerate(rep_samples):
                    sub = reps_by_sample[n][:, idx]
                    if sub.shape[0] > 1:
                        sum_indiv += float(sub.var(axis=0, ddof=1).sum())
                        sum_merged += float(sub.sum(axis=1).var(ddof=1))
                if sum_indiv > 1e-12:
                    var_ratio = sum_merged / sum_indiv
            units.append({
                'gid': gid,
                'cid': ft[idx[0]].get('ClusterID', ''),
                'indices': idx,
                'type': 'collapsed_copies' if len(idx) > 1 else 'single_copy',
                'reason': ';'.join(sorted(c['reasons'])) if c['reasons'] else 'none',
                'infrv_before': infrv_before,
                'infrv_after': infrv_after,
                'var_ratio': var_ratio,
            })

    # Write unit annotation and count/SD/replicate matrices
    U = len(units)
    unit_ids = [f'RU_{k:07d}' for k in range(1, U + 1)]
    meta_rows = []
    ux = np.zeros((U, len(names)), dtype=np.float64)
    usd = np.full((U, len(names)), np.nan, dtype=np.float64)
    uinfrv = np.zeros((U, len(names)), dtype=np.float64)

    # Pre-check per-sample pattern containment so unit SD stays scientifically rigorous
    sample_patterns = {}
    for name in names:
        pats = defaultdict(set)
        for j, r in enumerate(qrows[name]):
            k = r.get('Shared_EC_Pattern') or r.get('Structural_Block')
            if k:
                pats[k].add(j)
        sample_patterns[name] = pats

    def unit_sd_allowed(name, idx):
        inside = set(idx)
        rows = qrows[name]
        pats = sample_patterns[name]
        for j in inside:
            r = rows[j]
            flags = r.get('Uncertainty_Flags', '')
            if float(r.get('CrossCluster_Overlap_Fraction', 0) or 0) > 0:
                return False
            if 'no_retained_candidate_evidence' in flags or 'structural_check_not_performed' in flags:
                return False
            if r.get('Evidence_Status') in ('structurally_unresolved', 'boundary_or_weak_fit'):
                k = r.get('Shared_EC_Pattern') or r.get('Structural_Block')
                if not k or not pats[k].issubset(inside):
                    return False
        return True

    unit_reps_dict = {}
    for s_i, name in enumerate(names):
        if name in reps_by_sample:
            R = reps_by_sample[name].shape[0]
            unit_reps_dict[name] = np.zeros((R, U), dtype=np.float64)

    for u_i, (uid, u) in enumerate(zip(unit_ids, units)):
        idx = u['indices']
        ux[u_i] = X[idx].sum(axis=0)
        fids = ','.join(ft[i]['FeatureID'] for i in idx)
        genes = ','.join(sorted({g for i in idx for g in ft[i].get('Gene', '').split(',') if g}))
        lins = ','.join(sorted({ft[i].get('Ancestry', '') for i in idx if ft[i].get('Ancestry', '')}))
        meta_rows.append([
            uid, u['gid'], u['cid'], u['type'], len(idx), fids, genes, lins,
            u['reason'], f"{u['infrv_before']:.6g}", f"{u['infrv_after']:.6g}", f"{u['var_ratio']:.6g}"
        ])
        for s_i, name in enumerate(names):
            if name in reps_by_sample:
                vec = reps_by_sample[name][:, idx].sum(axis=1)
                unit_reps_dict[name][:, u_i] = vec
                mu = float(vec.mean())
                var = float(vec.var(ddof=1)) if len(vec) > 1 else 0.0
                uinfrv[u_i, s_i] = max(var - mu, 0.0) / (mu + infrv_pseudocount)
                if unit_sd_allowed(name, idx) and len(vec) > 1:
                    usd[u_i, s_i] = float(np.sqrt(var))

    _write_tsv(out / 'resolvable_units.tsv', [
        'UnitID', 'GroupID', 'ClusterID', 'UnitType', 'N_Members', 'MemberFeatures',
        'MemberGenes', 'MemberLineages', 'MergeReason', 'Mean_InfRV_Before',
        'Mean_InfRV_After', 'Variance_Reduction_Ratio'
    ], meta_rows)
    _write_tsv(out / 'unit_counts_float.tsv', ['UnitID'] + names,
               ([unit_ids[i]] + [f'{v:.9g}' for v in ux[i]] for i in range(U)))
    _write_tsv(out / 'unit_counts.tsv', ['UnitID'] + names,
               ([unit_ids[i]] + [int(round(v)) for v in ux[i]] for i in range(U)))
    if rep_samples:
        sd_name = 'unit_conditional_sd.tsv' if conditional else 'unit_sd.tsv'
        _write_tsv(out / sd_name, ['UnitID'] + names,
                   ([unit_ids[i]] + [('NA' if np.isnan(v) else f'{v:.6g}') for v in usd[i]] for i in range(U)))
        _write_tsv(out / 'unit_infrv.tsv', ['UnitID'] + names,
                   ([unit_ids[i]] + [f'{v:.6g}' for v in uinfrv[i]] for i in range(U)))
        np.savez_compressed(out / 'unit_replicates.npz', unit_ids=np.asarray(unit_ids), **unit_reps_dict)

    collapsed = [u for u in units if u['type'] == 'collapsed_copies']
    summary = {
        'n_features_input': F,
        'n_resolvable_units': U,
        'single_copy_units': sum(u['type'] == 'single_copy' for u in units),
        'collapsed_copy_units': len(collapsed),
        'orphan_units': sum(u['type'] == 'orphan' for u in units),
        'features_in_collapsed_units': sum(len(u['indices']) for u in collapsed),
        'median_var_reduction_ratio_collapsed': float(np.median([u['var_ratio'] for u in collapsed])) if collapsed else 1.0,
        'median_infrv_before_collapsed': float(np.median([u['infrv_before'] for u in collapsed])) if collapsed else 0.0,
        'median_infrv_after_collapsed': float(np.median([u['infrv_after'] for u in collapsed])) if collapsed else 0.0,
        'params': {
            'corr_threshold': corr_threshold,
            'var_reduction': var_reduction,
            'min_infrv': min_infrv,
            'infrv_pseudocount': infrv_pseudocount,
        },
        'replicates_available': bool(rep_samples),
        'limits': [
            'Grouping merges only within the same HRU; cross-HRU ambiguity is audited separately.',
            'Collapsed units recover reliable aggregate precision across indistinguishable copies without claiming single-copy resolution inside the block.',
        ],
    }
    save_json(out / 'grouping_summary.json', summary)
    log('Resolvable units: {:,} features -> {:,} units ({:,} single-copy, {:,} collapsed, {:,} orphan).'.format(
        F, U, summary['single_copy_units'], summary['collapsed_copy_units'], summary['orphan_units']))
    return summary
