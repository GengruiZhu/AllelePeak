"""Uncertainty-propagating differential accessibility/binding test (Rubin-Swish).

Uses per-sample inferential replicates (inferential_replicates.npy / unit_replicates.npz)
to propagate copy-allocation uncertainty into differential testing via:
  1. Per-replicate median-of-ratios size-factor normalization;
  2. Rubin's total variance decomposition (within-replicate biological variance +
     between-replicate inferential allocation variance) + SAM-moderated log2FC statistic;
  3. Pooled-feature balanced permutation null (Swish/SAMseq paradigm) with Benjamini-Hochberg
     FDR control, plus mean Swish Mann-Whitney U diagnostic.
"""
import csv, itertools, math
from pathlib import Path
import numpy as np
from scipy import stats as sp_stats
from .util import load_json, save_json, log


def _size_factors(mat):
    """Two-step invariant-set median-of-ratios size factors (robust to asymmetric ATAC/ChIP DE)."""
    M, n = mat.shape
    pos = np.all(mat > 0, axis=1)
    if int(pos.sum()) >= 10:
        sub = mat[pos]
        log_m = np.log(sub)
        geo = np.exp(log_m.mean(axis=1, keepdims=True))
        sf0 = np.median(sub / geo, axis=0)
        if np.all(np.isfinite(sf0)) and np.all(sf0 > 0):
            sf0 = sf0 / np.exp(np.mean(np.log(sf0)))
            if len(sub) >= 20:
                # Trim the top 50% most-variable features after rough depth alignment
                # to prevent one-sided global chromatin opening from biasing size factors.
                adj_log = log_m - np.log(sf0)[None, :]
                spread = adj_log.max(axis=1) - adj_log.min(axis=1)
                keep = spread <= np.median(spread)
                if int(keep.sum()) >= 10:
                    sub_k = sub[keep]
                    geo_k = np.exp(np.log(sub_k).mean(axis=1, keepdims=True))
                    sf = np.median(sub_k / geo_k, axis=0)
                    if np.all(np.isfinite(sf)) and np.all(sf > 0):
                        return sf / np.exp(np.mean(np.log(sf)))
            return sf0
    totals = mat.sum(axis=0)
    mean_tot = float(totals.mean())
    if mean_tot <= 0:
        return np.ones(n, dtype=np.float64)
    return np.maximum(totals, 1.0) / mean_tot


def _bh_adjust(pvals):
    """Benjamini-Hochberg FDR adjustment preserving NaNs."""
    p = np.asarray(pvals, dtype=np.float64)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m, dtype=np.float64)
    out[order] = adj
    q[ok] = out
    return q


def _rubin_stat(Y, mask_a, s0=None):
    """
    Compute Rubin-SAM moderated t-statistic across R inferential replicates.
    Y: shape (R, M, n) of log2(norm_counts + 1)
    mask_a: bool array of length n (True = GroupA, False = GroupB)
    Returns: (T, mean_d, sd_d_inf, v_total, swish_u, s0_used)
    """
    R, M, n = Y.shape
    ya = Y[:, :, mask_a]
    yb = Y[:, :, ~mask_a]
    na = ya.shape[2]
    nb = yb.shape[2]

    ma = ya.mean(axis=2)  # (R, M)
    mb = yb.mean(axis=2)  # (R, M)
    d = ma - mb           # (R, M)
    mean_d = d.mean(axis=0)

    # Within-replicate biological variance of the mean difference
    va = ya.var(axis=2, ddof=1) if na > 1 else np.zeros((R, M))
    vb = yb.var(axis=2, ddof=1) if nb > 1 else np.zeros((R, M))
    w_var = (va / na + vb / nb).mean(axis=0)

    # Between-replicate inferential allocation variance (Rubin's rule)
    b_var = d.var(axis=0, ddof=1) if R > 1 else np.zeros(M)
    v_total = w_var + (1.0 + 1.0 / max(R, 1)) * b_var
    se = np.sqrt(np.maximum(v_total, 0.0))
    if s0 is None:
        pos_se = se[se > 0]
        s0 = float(np.median(pos_se)) if len(pos_se) else 0.05
        s0 = max(s0, 0.05)
    T = mean_d / (se + s0)

    # Mean centered Mann-Whitney U across replicates (Swish diagnostic)
    u_sum = np.zeros(M, dtype=np.float64)
    center = 0.5 * na * nb
    for r in range(R):
        # Vectorized ranks along sample axis
        vals = Y[r]  # (M, n)
        # Use scipy rankdata along axis=1 for exact tie handling
        ranks = sp_stats.rankdata(vals, axis=1)
        u_r = ranks[:, mask_a].sum(axis=1) - na * (na + 1) / 2.0 - center
        u_sum += u_r
    swish_u = u_sum / R
    return T, mean_d, np.sqrt(np.maximum(b_var, 0.0)), v_total, swish_u, s0


def run_contrast(ids, reps_a, reps_b, min_mean_count=5.0, max_perms=100, seed=2026):
    """
    Run uncertainty-propagating differential test for GroupA vs GroupB.
    reps_a: list of (R_s, M) arrays for GroupA samples
    reps_b: list of (R_s, M) arrays for GroupB samples
    Returns (rows, summary)
    """
    na, nb = len(reps_a), len(reps_b)
    if na < 2 or nb < 2:
        raise ValueError(f'At least 2 replicates per group are required (got {na} vs {nb}).')
    M = len(ids)
    R = min(r.shape[0] for r in (reps_a + reps_b))
    if R < 2:
        raise ValueError('At least 2 inferential replicates are required for uncertainty-propagating testing.')
    n = na + nb

    # Assemble (R, M, n) and size-factor normalize each replicate independently
    raw = np.stack([arr[:R].T for arr in (reps_a + reps_b)], axis=2)  # (M, R, n) -> transpose to (R, M, n)
    raw = np.transpose(raw, (1, 0, 2)).astype(np.float64)
    norm = np.empty_like(raw)
    for r in range(R):
        sf = _size_factors(raw[r])
        norm[r] = raw[r] / sf[None, :]

    mean_a = norm[:, :, :na].mean(axis=(0, 2))
    mean_b = norm[:, :, na:].mean(axis=(0, 2))
    # Inferential relative variance across all samples in contrast
    per_s_mean = norm.mean(axis=0)  # (M, n)
    per_s_var = norm.var(axis=0, ddof=1)  # (M, n)
    infrv = np.mean(np.maximum(per_s_var - per_s_mean, 0.0) / (per_s_mean + 5.0), axis=1)

    tested = np.maximum(mean_a, mean_b) >= min_mean_count
    n_tested = int(tested.sum())

    # Default arrays for output
    stat = np.full(M, np.nan)
    lfc = np.full(M, np.nan)
    lfc_sd_inf = np.full(M, np.nan)
    swish_u = np.full(M, np.nan)
    pvals = np.full(M, np.nan)
    qvals = np.full(M, np.nan)
    null_mode = 'none'
    n_perms_used = 0
    s0_used = 0.0

    if n_tested > 0:
        Y = np.log2(norm[:, tested, :] + 1.0)  # (R, n_tested, n)
        mask_obs = np.array([True] * na + [False] * nb)
        T_obs, d_obs, sd_inf, v_tot, u_obs, s0_used = _rubin_stat(Y, mask_obs, s0=None)
        stat[tested] = T_obs
        lfc[tested] = d_obs
        lfc_sd_inf[tested] = sd_inf
        swish_u[tested] = u_obs

        # Build balanced non-trivial permutations (excluding observed split and its exact mirror)
        total_comb = math.comb(n, na)
        obs_tuple = tuple(range(na))
        mirror_tuple = tuple(range(na, n)) if na == nb else None
        perms = []
        if total_comb <= max_perms + 2:
            for comb in itertools.combinations(range(n), na):
                if comb == obs_tuple or comb == mirror_tuple:
                    continue
                m = np.zeros(n, dtype=bool)
                m[list(comb)] = True
                perms.append(m)
        else:
            rng = np.random.default_rng(seed)
            seen = {obs_tuple}
            if mirror_tuple is not None:
                seen.add(mirror_tuple)
            tries = 0
            while len(perms) < max_perms and tries < max_perms * 20:
                tries += 1
                comb = tuple(sorted(rng.choice(n, size=na, replace=False).tolist()))
                if comb in seen:
                    continue
                seen.add(comb)
                m = np.zeros(n, dtype=bool)
                m[list(comb)] = True
                perms.append(m)

        n_perms_used = len(perms)
        if n_tested * n_perms_used >= 100:
            null_mode = 'pooled_feature_permutation'
            null_abs = np.empty(n_tested * n_perms_used, dtype=np.float64)
            pos = 0
            for pm in perms:
                T_p, _, _, _, _, _ = _rubin_stat(Y, pm, s0=s0_used)
                null_abs[pos:pos + n_tested] = np.abs(T_p)
                pos += n_tested
            null_abs.sort()
            # Two-sided pooled empirical p-value: (1 + #{|T_null| >= |T_obs|}) / (1 + N_null)
            idx = np.searchsorted(null_abs, np.abs(T_obs), side='left')
            ge = len(null_abs) - idx
            p_t = (1.0 + ge) / (1.0 + len(null_abs))
        else:
            null_mode = 'analytical_t_fallback_small_panel'
            df = max(1, n - 2)
            p_t = 2.0 * sp_stats.t.sf(np.abs(T_obs), df=df)

        pvals[tested] = p_t
        qvals = _bh_adjust(pvals)

    rows = []
    for i in range(M):
        if not tested[i]:
            st_lbl = 'low_count_filtered'
            direction = 'NA'
        else:
            st_lbl = 'tested'
            direction = 'up_in_A' if lfc[i] > 0 else ('down_in_A' if lfc[i] < 0 else 'flat')
        rows.append([
            ids[i], f'{mean_a[i]:.6g}', f'{mean_b[i]:.6g}',
            'NA' if np.isnan(lfc[i]) else f'{lfc[i]:.6g}',
            'NA' if np.isnan(lfc_sd_inf[i]) else f'{lfc_sd_inf[i]:.6g}',
            f'{infrv[i]:.6g}',
            'NA' if np.isnan(stat[i]) else f'{stat[i]:.6g}',
            'NA' if np.isnan(swish_u[i]) else f'{swish_u[i]:.6g}',
            'NA' if np.isnan(pvals[i]) else f'{pvals[i]:.6g}',
            'NA' if np.isnan(qvals[i]) else f'{qvals[i]:.6g}',
            direction, st_lbl
        ])

    n_sig_05 = int(np.sum(np.isfinite(qvals) & (qvals <= 0.05)))
    summary = {
        'n_total': M,
        'n_tested': n_tested,
        'n_replicates_A': na,
        'n_replicates_B': nb,
        'inferential_replicates_used': R,
        's0_exchangeability': float(s0_used),
        'null_mode': null_mode,
        'permutations_used': n_perms_used,
        'significant_q05': n_sig_05,
    }
    return rows, summary


def run_diff_pipeline(features_path, ip_samples, quant_root, matrix_dir, out_dir,
                      contrasts='', min_mean_count=5.0, max_perms=100, seed=2026):
    """Run Rubin-Swish differential testing at both feature and resolvable-unit levels."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    by_tissue = {}
    for s in ip_samples:
        t = s.get('tissue', '').strip()
        if t:
            by_tissue.setdefault(t, []).append(s['sample'])

    # Determine contrast pairs
    pairs = []
    if contrasts.strip():
        for tok in contrasts.split(','):
            tok = tok.strip()
            if not tok:
                continue
            if ':' not in tok:
                raise ValueError('Contrast must have format GroupA:GroupB, got: ' + tok)
            a, b = [x.strip() for x in tok.split(':', 1)]
            pairs.append((a, b))
    else:
        valid_tissues = sorted(t for t, ss in by_tissue.items() if len(ss) >= 2)
        for i in range(len(valid_tissues)):
            for j in range(i + 1, len(valid_tissues)):
                pairs.append((valid_tissues[i], valid_tissues[j]))

    if not pairs:
        summary = {
            'status': 'skipped_no_valid_contrasts',
            'reason': 'Differential testing requires at least two tissues/groups with >=2 IP replicates each.',
            'tissues_found': {k: len(v) for k, v in by_tissue.items()},
        }
        save_json(out / 'diff_summary.json', summary)
        log('Skipping diff step: need >=2 tissues with >=2 replicates each.')
        return summary

    # Load feature IDs and feature replicates
    with open(features_path, encoding='utf-8') as f:
        feat_ids = [r['FeatureID'] for r in csv.DictReader(f, delimiter='\t')]
    F = len(feat_ids)
    feat_reps = {}
    for s in ip_samples:
        name = s['sample']
        rp = Path(quant_root) / name / 'inferential_replicates.npy'
        sp = Path(quant_root) / name / (name + '.quant_stats.json')
        st = load_json(sp) if sp.is_file() else {}
        if rp.is_file() and st.get('bootstrap', {}).get('conditional_sd_valid', st.get('bootstrap', {}).get('sd_valid', False)):
            feat_reps[name] = np.load(rp)[:, :F]

    unit_npz_path = Path(matrix_dir) / 'unit_replicates.npz'
    unit_ids = None
    unit_reps = {}
    if unit_npz_path.is_file():
        with np.load(unit_npz_path, allow_pickle=False) as z:
            unit_ids = z['unit_ids'].tolist()
            for k in z.files:
                if k != 'unit_ids':
                    unit_reps[k] = z[k].copy()

    header = [
        'ID', 'Mean_Norm_A', 'Mean_Norm_B', 'Log2FC_A_vs_B', 'Log2FC_SD_Inferential',
        'Mean_InfRV', 'Rubin_SAM_Stat', 'Swish_Mean_U', 'PValue', 'QValue', 'Direction', 'Status'
    ]

    all_summaries = {'status': 'completed', 'contrasts': {}, 'warnings': [], 'limits': [
        'Inferential replicates propagate read-allocation uncertainty, not reference-assembly or biological batch bias.',
        'Small group sizes (e.g. 3 vs 3) rely on pooled-feature permutation exchangeability (SAMseq/Swish assumption).',
    ]}

    for a_name, b_name in pairs:
        sa = [s for s in by_tissue.get(a_name, []) if s in feat_reps]
        sb = [s for s in by_tissue.get(b_name, []) if s in feat_reps]
        tag = f'{a_name}_vs_{b_name}'
        if len(sa) < 2 or len(sb) < 2:
            all_summaries['warnings'].append(f'{tag}: skipped (need >=2 samples with valid inferential replicates per group; got {len(sa)} vs {len(sb)}).')
            continue
        if len(sa) < 3 or len(sb) < 3:
            all_summaries['warnings'].append(f'{tag}: small group size ({len(sa)} vs {len(sb)}); treat FDR cautiously.')

        # 1. Feature-level diff
        f_rows, f_sum = run_contrast(
            feat_ids, [feat_reps[s] for s in sa], [feat_reps[s] for s in sb],
            min_mean_count=min_mean_count, max_perms=max_perms, seed=seed
        )
        with (out / f'feature_diff_{tag}.tsv').open('w', encoding='utf-8', newline='') as fh:
            w = csv.writer(fh, delimiter='\t')
            w.writerow(['FeatureID'] + header[1:])
            w.writerows(f_rows)

        c_sum = {'feature_level': f_sum}

        # 2. Resolvable-unit-level diff
        if unit_ids is not None and all(s in unit_reps for s in sa + sb):
            u_rows, u_sum = run_contrast(
                unit_ids, [unit_reps[s] for s in sa], [unit_reps[s] for s in sb],
                min_mean_count=min_mean_count, max_perms=max_perms, seed=seed
            )
            with (out / f'unit_diff_{tag}.tsv').open('w', encoding='utf-8', newline='') as fh:
                w = csv.writer(fh, delimiter='\t')
                w.writerow(['UnitID'] + header[1:])
                w.writerows(u_rows)
            c_sum['unit_level'] = u_sum

        all_summaries['contrasts'][tag] = c_sum
        log('Diff {}: feature sig(q<=0.05)={:,}/{:,} | unit sig={}'.format(
            tag, f_sum['significant_q05'], f_sum['n_tested'],
            f"{c_sum['unit_level']['significant_q05']:,}/{c_sum['unit_level']['n_tested']:,}" if 'unit_level' in c_sum else 'NA'
        ))

    save_json(out / 'diff_summary.json', all_summaries)
    return all_summaries
