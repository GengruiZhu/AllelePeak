"""English-only, explicit-role, fingerprinted AllelePeak 1.2 workflow."""
import argparse, configparser, csv, importlib.util, json, os, re, shlex, shutil, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from collections import defaultdict
import numpy as np
from .util import identity, digest, fingerprint, save_json, load_json, log, checkpoint
from .quantify import quantify
from .input_qc import inspect_alignment, check_alignment_qc
from .overlap import audit_features
from .matrix import build as build_matrix, qc
from .grouping import build_resolvable_units
from .diff import run_diff_pipeline

ROOT = Path(__file__).resolve().parents[1]
ALL = ['map', 'peaks', 'features', 'quant', 'matrix', 'diff', 'qc']


def command(cmd, logfile):
    log('Running: ' + subprocess.list2cmdline([str(x) for x in cmd]))
    Path(logfile).parent.mkdir(parents=True, exist_ok=True)
    with open(logfile, 'w', encoding='utf-8') as f:
        env = os.environ.copy()
        env.update(PYTHONUTF8='1', PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1')
        p = subprocess.run([str(x) for x in cmd], stdout=f, stderr=subprocess.STDOUT, env=env)
    if p.returncode:
        raise RuntimeError('Command failed; see ' + str(logfile))


def _quant_worker_task(args):
    """Top-level picklable worker for parallel per-sample quantification."""
    ck_path, spec, outputs, s, feat, genome, qd, cache_dir, collector, solver, force = args
    checkpoint(
        Path(ck_path), spec, [Path(p) for p in outputs],
        lambda: quantify(s['sample'], s['bam'], Path(feat), genome, Path(qd), Path(cache_dir), collector, solver),
        force
    )
    return s['sample']


def read_config(filename):
    config = Path(filename).resolve()
    base = config.parent
    cp = configparser.ConfigParser(interpolation=None, inline_comment_prefixes=('#',))
    if not cp.read(config, encoding='utf-8'):
        raise ValueError('Configuration not found.')

    def get(sec, k, d=''):
        return cp.get(sec, k, fallback=d).strip()

    def loc(v):
        return str((base / Path(v).expanduser()).resolve()) if v else ''

    def flag(sec, k, d=False):
        return get(sec, k, str(d)).lower() in ('true', 'yes', '1', 'on')

    assay = get('map', 'assay')
    backend = get('quant', 'backend', 'auto')
    insert_model = get('quant', 'insert_size_model', 'empirical')
    opts = {
        'config': str(config), 'out': loc(get('project', 'outdir', 'allelepeak_out')),
        'threads': int(get('project', 'threads', '8')), 'tmpdir': loc(get('project', 'tmpdir', '')),
        'steps': get('run', 'steps', 'all'),
        'genome': loc(get('inputs', 'genome')), 'gff': loc(get('inputs', 'gff')),
        'clusters': loc(get('inputs', 'clusters')), 'ancestry': loc(get('inputs', 'ancestry')),
        'features': loc(get('inputs', 'features')), 'index': loc(get('inputs', 'bt2_index')),
        'ploidy': get('inputs', 'ploidy', 'allo'),
        'min_samples': int(get('features', 'min_samples', '1')),
        'feature_extra': get('features', 'extra'),
        'projection_check': get('features', 'projection_check', 'back_projection_consistency'),
        'projection_mode': get('features', 'projection_mode', 'spaced_banded'),
        'proj_max_indel': int(get('features', 'proj_max_indel', '500')),
        'distal_projection': get('features', 'distal_projection', 'flanking_synteny'),
        'distal_max_flank': int(get('features', 'distal_max_flank', '50000')),
        'distal_window_pad': int(get('features', 'distal_window_pad', '5000')),
        'assay': assay, 'preset': get('map', 'preset'),
        'peak_mode': get('map', 'peak_mode', 'primary'),
        'peak_as_slack': float(get('map', 'peak_as_slack', '2')),
        'peak_max_hits': int(get('map', 'peak_max_hits', '20')),
        'k': int(get('map', 'k', '20')), 'maxins': int(get('map', 'maxins', '1000')),
        'gsize': get('map', 'gsize', '1e10'), 'qvalue': get('map', 'qvalue', '.05'),
        'macs_extra': get('map', 'extra'),
        'quantify_input': flag('quant', 'quantify_input', False),
        'sample_workers': int(get('quant', 'sample_workers', '1')),
        'joint_strength': float(get('joint', 'strength', '0')),
        'joint_passes': int(get('joint', 'passes', '1')),
        'enrichment_pseudocount': float(get('report', 'enrichment_pseudocount', '0')),
        'enrichment_min_count': float(get('report', 'enrichment_min_count', '5')),
        'grouping': {
            'enabled': flag('grouping', 'enabled', True),
            'corr_threshold': float(get('grouping', 'corr_threshold', '-0.5')),
            'var_reduction': float(get('grouping', 'var_reduction', '0.75')),
            'min_infrv': float(get('grouping', 'min_infrv', '0.1')),
            'infrv_pseudocount': float(get('grouping', 'infrv_pseudocount', '5.0')),
        },
        'diff': {
            'enabled': flag('diff', 'enabled', True),
            'contrasts': get('diff', 'contrasts', ''),
            'min_mean_count': float(get('diff', 'min_mean_count', '5.0')),
            'max_permutations': int(get('diff', 'max_permutations', '100')),
            'seed': int(get('diff', 'seed', '2026')),
        },
    }
    opts['collector'] = {
        'assay': assay, 'backend': backend,
        'score': get('quant', 'score', 'as'), 'temperature': float(get('quant', 'temperature', '2')),
        'weight_min': float(get('quant', 'weight_min', '.01')), 'min_overlap': int(get('quant', 'min_overlap', '1')),
        'overlap_mode': get('quant', 'overlap_mode', 'auto'),
        'insert_size_model': insert_model,
        'insert_size_strength': float(get('quant', 'insert_size_strength', '1.0' if insert_model == 'empirical' else '0.0')),
        'insert_size_sigma': float(get('quant', 'insert_size_sigma', '5.0')),
        'max_insert_length': int(get('quant', 'max_insert_length', '2000')),
        'batch_size': int(get('quant', 'batch_size', '50000')),
        'native_collect': flag('quant', 'native_collect', True),
        'fragment_length': float(get('quant', 'fragment_length', '0')),
        'already_collated': flag('quant', 'already_collated'),
        'spatial_strength': float(get('quant', 'spatial_strength', '0')),
        'spatial_bins': int(get('quant', 'spatial_bins', '8')),
        'spatial_min_unique': int(get('quant', 'spatial_min_unique', '10')),
        'spatial_seed': int(get('quant', 'spatial_seed', '2026')),
        'allow_primary_only': flag('input_qc', 'allow_primary_only', False),
        'max_missing_primary_fraction': float(get('input_qc', 'max_missing_primary_fraction', '.05')),
        'max_incomplete_candidate_ratio': float(get('input_qc', 'max_incomplete_candidate_ratio', '.01')),
    }
    opts['solver'] = {
        'backend': backend, 'threads': opts['threads'], 'tmpdir': opts['tmpdir'] or None,
        'tol': float(get('quant', 'tolerance', '1e-4')), 'max_iter': int(get('quant', 'max_iterations', '5000')),
        'accelerate': flag('quant', 'accelerate', True), 'prior': float(get('quant', 'numerical_prior', '1e-8')),
        'bootstrap': int(get('quant', 'bootstrap', '20')),
        'bootstrap_max_iter': int(get('quant', 'bootstrap_max_iterations', '500')),
        'bootstrap_workers': int(get('quant', 'bootstrap_workers', '4')),
        'seed': int(get('quant', 'seed', '2026')),
        'full_hash': flag('quant', 'full_hash_bam'),
        'exact_identifiability': flag('quant', 'exact_identifiability', True),
    }
    sheet = loc(get('inputs', 'samples'))
    if not sheet:
        raise ValueError('[inputs] samples is required.')
    samples = []
    with open(sheet, encoding='utf-8') as f:
        for d in csv.DictReader(f, delimiter='\t'):
            s = {k: (v or '').strip() for k, v in d.items() if k is not None}
            if not s.get('sample'):
                continue
            if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_.-]*', s['sample']) or '..' in s['sample']:
                raise ValueError('Unsafe sample identifier.')
            s['role'] = s.get('role', 'ip').lower()
            if s['role'] not in ('ip', 'input'):
                raise ValueError('Role must be ip or input.')
            for k in ('bam', 'r1', 'r2', 'peaks'):
                v = s.get(k, '')
                s[k] = loc(v) if v not in ('', '-', 'NA', 'None') else ''
            for k in ('control', 'tissue', 'replicate', 'batch'):
                s[k] = s.get(k, '') if s.get(k, '') != '-' else ''
            samples.append(s)
    return opts, samples


def validate(o, samples, steps):
    if not samples or not any(s['role'] == 'ip' for s in samples):
        raise ValueError('At least one IP sample is required.')
    ids = [s['sample'] for s in samples]
    if len(set(ids)) != len(ids):
        raise ValueError('Duplicate sample identifiers.')
    lookup = {s['sample']: s for s in samples}
    for key in ('genome', 'gff', 'clusters'):
        if not Path(o[key]).is_file():
            raise ValueError('Missing ' + key + ' input: ' + o[key])
    if o['ploidy'] not in ('auto', 'allo', 'diploid'):
        raise ValueError('Invalid ploidy mode.')
    if o['ploidy'] == 'allo' and not Path(o['ancestry']).is_file():
        raise ValueError('Allopolyploid mode requires an ancestry table.')
    if o['threads'] < 1 or o['min_samples'] < 1 or o['joint_strength'] < 0 or o['joint_passes'] < 1 or o['sample_workers'] < 1:
        raise ValueError('Invalid counts, sample_workers, or joint strength.')
    if o['solver']['bootstrap'] == 1 or o['solver']['bootstrap'] < 0:
        raise ValueError('bootstrap must be zero or at least two.')
    if o['solver']['backend'] not in ('auto', 'cpp', 'numpy'):
        raise ValueError('Invalid backend.')
    if o['collector']['score'] not in ('as', 'quality'):
        raise ValueError('Invalid score model.')
    if o['assay'] not in ('chip', 'atac'):
        raise ValueError('Explicit [map] assay=atac or assay=chip is required, including quantification-only runs.')
    if o['preset'] not in ('sensitive', 'very-sensitive'):
        raise ValueError('Explicit [map] preset=sensitive or preset=very-sensitive is required.')
    if o['peak_mode'] not in ('primary', 'pooled_multimap'):
        raise ValueError('Invalid [map] peak_mode; use primary or pooled_multimap.')
    if o['projection_check'] not in ('forward', 'back_projection_consistency'):
        raise ValueError('Unknown projection check; use forward or back_projection_consistency.')
    if o['projection_mode'] not in ('spaced_banded', 'exact15'):
        raise ValueError('Unknown projection_mode; use spaced_banded or exact15.')
    if o['distal_projection'] not in ('flanking_synteny', 'off'):
        raise ValueError('Unknown distal_projection; use flanking_synteny or off.')
    if o['collector']['overlap_mode'] not in ('auto', 'span', 'tn5_cuts'):
        raise ValueError('Unknown overlap_mode; use auto, span, or tn5_cuts.')
    if o['collector']['insert_size_model'] not in ('off', 'empirical'):
        raise ValueError('Unknown insert_size_model; use off or empirical.')
    if not 0.0 <= o['collector']['insert_size_strength'] <= 1.0:
        raise ValueError('insert_size_strength must be between 0 and 1.')
    if o['enrichment_pseudocount'] < 0 or o['enrichment_min_count'] < 0:
        raise ValueError('Enrichment report thresholds must be nonnegative.')
    c = o['collector']
    if not 0 <= c['max_missing_primary_fraction'] <= 1 or not np.isfinite(c['max_incomplete_candidate_ratio']) or c['max_incomplete_candidate_ratio'] < 0:
        raise ValueError('Invalid missing-primary fraction or incomplete-candidate ratio threshold.')
    if not 0 <= c['spatial_strength'] <= 1 or c['spatial_bins'] < 1 or c['spatial_min_unique'] < 1:
        raise ValueError('Invalid spatial guidance settings.')
    if o['joint_strength'] and o['collector']['spatial_strength']:
        log('WARNING: joint and spatial guidance are experimental; validate their combined effect separately.')
    for s in samples:
        if not s['bam'] and not (s['r1'] and s['r2']):
            raise ValueError(s['sample'] + ': provide BAM or paired FASTQ.')
        for k in ('bam', 'r1', 'r2', 'peaks'):
            if s[k] and not Path(s[k]).is_file():
                raise ValueError(s['sample'] + ': missing ' + k + ' file.')
        if not s['bam'] and 'map' not in steps:
            raise ValueError('FASTQ input requires the map step.')
        if s['role'] == 'ip' and not s['peaks'] and 'map' not in steps and ('peaks' in steps or 'features' in steps):
            raise ValueError('Missing peaks; include map or supply peaks.')
        if s['control'] and (s['control'] not in lookup or lookup[s['control']]['role'] != 'input'):
            raise ValueError('Control must name an Input row in the sample sheet.')
        if o['joint_strength'] and s['role'] == 'ip' and not s['tissue']:
            raise ValueError('Joint fitting requires tissue labels.')
        if s['bam'] and ('map' in steps or 'quant' in steps):
            if not s['bam'].endswith('.sam') and importlib.util.find_spec('pysam') is None:
                raise ValueError('pysam is required for BAM preflight inspection.')
            inspected = inspect_alignment(s['bam'])
            guard = dict(o['collector'])
            if 'quant' not in steps or (s['role'] == 'input' and not o['quantify_input']):
                guard['allow_primary_only'] = True
            check_alignment_qc(inspected, guard, complete=inspected['complete_scan'])
            log(s['sample'] + ': preflight mapped=' + str(inspected['mapped_records']) + ', secondary=' + str(inspected['secondary_records']) + ', complete_scan=' + str(inspected['complete_scan']))
            if inspected['secondary_records'] == 0 and not inspected['complete_scan']:
                log('WARNING: no secondary in the bounded preflight scan; complete collection will enforce the multi-alignment guard.')

    if 'map' in steps:
        needed = ['bash', 'samtools']
        if any(not s['bam'] for s in samples):
            needed += ['bowtie2']
        if any(s['role'] == 'ip' and not s['peaks'] for s in samples):
            needed += ['macs2'] + (['alignmentSieve'] if o['assay'] == 'atac' else [])
        for name in needed:
            if not shutil.which(name):
                raise ValueError('Required program not on PATH: ' + name)
        if any(not s['bam'] for s in samples):
            idx = o['index'] or str(Path(o['genome']).with_suffix(''))
            if not all(Path(idx + f'.{part}.bt2').is_file() for part in ('1', '2', '3', '4', 'rev.1', 'rev.2')) and not all(Path(idx + f'.{part}.bt2l').is_file() for part in ('1', '2', '3', '4', 'rev.1', 'rev.2')):
                raise ValueError('Complete Bowtie2 index not found: ' + idx)
    if 'quant' in steps and any(not s['bam'].endswith('.sam') for s in samples):
        if importlib.util.find_spec('pysam') is None:
            raise ValueError('pysam is required for production BAM input.')
        if not o['collector']['already_collated'] and not shutil.which('samtools'):
            raise ValueError('samtools is required for streamed name collation.')
    if o['solver']['backend'] == 'cpp':
        from .native import Native
        Native()


def run(o, samples, steps, force=False):
    out = Path(o['out'])
    out.mkdir(parents=True, exist_ok=True)
    if o['tmpdir']:
        Path(o['tmpdir']).mkdir(parents=True, exist_ok=True)
    ck = out / 'checkpoints'
    logs = out / 'logs'
    ck.mkdir(exist_ok=True)
    logs.mkdir(exist_ok=True)
    save_json(out / 'run_config.json', {'options': o, 'samples': samples, 'version': '1.2.0'})
    resolved = {s['sample']: dict(s) for s in samples}

    if 'map' in steps:
        for s in sorted(samples, key=lambda s: s['role'] != 'input'):
            name = s['sample']
            control = resolved.get(s['control'], {})
            if s['bam'] and s['peaks'] and s['role'] == 'ip':
                continue
            spec = {
                'sample': s,
                'map': {k: o[k] for k in ('assay', 'preset', 'peak_mode', 'peak_as_slack', 'peak_max_hits', 'k', 'maxins', 'gsize', 'qvalue', 'macs_extra', 'index')},
                'script': digest(ROOT / 'bin/map_call.sh'),
                'helper': digest(ROOT / 'bin/prepare_peak_bam.py'),
            }
            for k in ('bam', 'r1', 'r2'):
                if s[k]:
                    spec[k] = identity(s[k])
            ctl = control.get('peak_control_bam', control.get('bam', ''))
            if ctl:
                spec['control_bam'] = identity(ctl)
            md = out / 'mapped' / name / fingerprint(spec)[:20]
            md.mkdir(parents=True, exist_ok=True)
            cmd = [
                'bash', ROOT / 'bin/map_call.sh', '--sample', name, '--outdir', md,
                '--threads', o['threads'], '--k', o['k'], '--maxins', o['maxins'],
                '--gsize', o['gsize'], '--qvalue', o['qvalue'], '--assay', o['assay'],
                '--preset', o['preset'], '--peak-mode', o['peak_mode'],
                '--as-slack', o['peak_as_slack'], '--max-peak-hits', o['peak_max_hits'],
            ]
            if s['bam']:
                cmd += ['--bam', s['bam']]
            else:
                cmd += ['--r1', s['r1'], '--r2', s['r2'], '--index', o['index'] or str(Path(o['genome']).with_suffix(''))]
            if s['role'] == 'input':
                cmd += ['--skip-peaks']
            elif ctl:
                cmd += ['--control', ctl]
            if o['macs_extra']:
                cmd += ['--extra', o['macs_extra']]
            completion = md / ('pooled_peak.bam' if o['peak_mode'] == 'pooled_multimap' else 'primary.bam')
            products = [md / 'primary.bam', md / 'primary.bam.bai', md / 'quant_bam.txt', md / 'peak_bam.txt', completion]
            if not s['bam']:
                products += [md / 'marked.bam', md / 'marked.bam.bai']
            if s['role'] == 'ip':
                products += [md / (name + '_peaks.' + ('broadPeak' if '--broad' in shlex.split(o['macs_extra']) else 'narrowPeak'))]
            if force and (md / 'done.json').exists():
                (md / 'done.json').unlink()
            checkpoint(md / 'done.json', spec, products, lambda: command(cmd, logs / (name + '.map.log')), force)
            resolved[name]['bam'] = (md / 'quant_bam.txt').read_text().strip()
            resolved[name]['peak_control_bam'] = (md / 'peak_bam.txt').read_text().strip()
            if s['role'] == 'ip':
                peaks = [p for ext in ('narrowPeak', 'broadPeak', 'bed') if (p := md / (name + '_peaks.' + ext)).is_file()]
                if not peaks:
                    raise RuntimeError('No peak file was generated for ' + name)
                resolved[name]['peaks'] = str(peaks[0])

    samples = [resolved[s['sample']] for s in samples]
    ips = [s for s in samples if s['role'] == 'ip']
    feat = Path(o['features']) if o['features'] else out / 'features/features.tsv'

    if not o['features'] and 'peaks' in steps:
        peak_files = [s['peaks'] for s in ips]
        spec = {'inputs': [identity(p, True) for p in peak_files], 'min_samples': o['min_samples'], 'code': digest(ROOT / 'bin/consensus.py')}
        cmd = [sys.executable, ROOT / 'bin/consensus.py', '-o', out / 'peaks', '--min-samples', o['min_samples'], '--peaks'] + [s['sample'] + ':' + s['peaks'] for s in ips]
        checkpoint(ck / 'peaks.json', spec, [out / 'peaks/consensus_peaks.bed'], lambda: command(cmd, logs / 'peaks.log'), force)

    if not o['features'] and 'features' in steps:
        cons = out / 'peaks/consensus_peaks.bed'
        spec = {
            'consensus': identity(cons, True), 'genome': identity(o['genome']),
            'gff': identity(o['gff'], True), 'clusters': identity(o['clusters'], True),
            'ancestry': identity(o['ancestry'], True) if o['ploidy'] == 'allo' else None,
            'ploidy': o['ploidy'], 'projection_check': o['projection_check'],
            'projection_mode': o['projection_mode'], 'proj_max_indel': o['proj_max_indel'],
            'distal_projection': o['distal_projection'], 'distal_max_flank': o['distal_max_flank'],
            'distal_window_pad': o['distal_window_pad'], 'extra': o['feature_extra'],
            'code': digest(ROOT / 'bin/features.py'), 'parser': digest(ROOT / 'lib/atacq_common.py'),
        }
        cmd = [
            sys.executable, ROOT / 'bin/features.py', '--peaks', cons, '--gff', o['gff'],
            '--clusters', o['clusters'], '--genome', o['genome'], '--ploidy', o['ploidy'],
            '--projection-check', o['projection_check'], '--proj-mode', o['projection_mode'],
            '--proj-max-indel', o['proj_max_indel'], '--distal-projection', o['distal_projection'],
            '--distal-max-flank', o['distal_max_flank'], '--distal-window-pad', o['distal_window_pad'],
            '-o', feat.parent, '-t', o['threads'],
        ] + shlex.split(o['feature_extra'])
        if o['ploidy'] == 'allo':
            cmd += ['--ancestry', o['ancestry']]
        checkpoint(ck / 'features.json', spec, [feat, feat.parent / 'groups.tsv', feat.parent / 'projections.tsv'],
                   lambda: command(cmd, logs / 'features.log'), force)

    quant_root = out / 'quant'
    active = [s for s in samples if s['role'] == 'ip' or o['quantify_input']]
    if feat.is_file() and any(s in steps for s in ('features', 'quant', 'matrix', 'diff', 'qc')):
        sys.path.insert(0, str(ROOT / 'lib'))
        from atacq_common import load_features
        fixed_features = load_features(str(feat))
        audit_dir = out / 'features_audit'
        audit_spec = {'features': identity(feat, True), 'code': digest(ROOT / 'allelepeak/overlap.py')}
        checkpoint(ck / 'feature_overlap.json', audit_spec, [audit_dir / 'overlap_summary.json', audit_dir / 'feature_overlap.tsv'],
                   lambda: audit_features(fixed_features, audit_dir), force)
        o['solver']['overlap_audit_dir'] = str(audit_dir)
        nfeature = len(fixed_features)
        repbytes = o['solver']['bootstrap'] * (nfeature + 1) * 8
        resources = {
            'features': nfeature, 'components_including_background': nfeature + 1,
            'active_libraries': len(active), 'ip_libraries': len(ips),
            'input_libraries_quantified': sum(s['role'] == 'input' for s in active),
            'sample_workers': min(len(active), o['sample_workers']),
            'inferential_replicates_data_bytes_per_library': repbytes,
            'inferential_replicates_data_bytes_all_libraries': repbytes * len(active),
            'native_private_accumulator_bytes_upper_bound': o['threads'] * (nfeature + 1) * 8,
            'spatial_seed_array_bytes': 2 * nfeature * o['collector']['spatial_bins'] * 8 if o['collector']['spatial_strength'] else 0,
            'limits': [
                'Array payload estimates exclude NPY headers, EC caches, BAM/collate scratch, Python objects and joint-pass outputs.',
                'Input runtime depends on depth and candidate complexity; no fixed percentage overhead is assumed.',
            ],
        }
        save_json(out / 'resource_plan.json', resources)
        log('Resource plan: ' + str(len(active)) + ' libraries; inferential arrays approx ' + format(repbytes * len(active) / 1e9, '.3f') + ' GB total, excluding caches/scratch.')

    if 'quant' in steps:
        if not feat.is_file():
            raise ValueError('Feature table not found: ' + str(feat))
        code = {p.name: digest(p) for p in (ROOT / 'allelepeak').glob('*.py')}
        code['em_kernel.cpp'] = digest(ROOT / 'cpp/em_kernel.cpp')
        for binary in (ROOT / 'native').glob('allelepeak_core.*'):
            code[binary.name] = digest(binary)

        sw = min(len(active), max(1, int(o['sample_workers'])))
        per_sample_threads = max(1, o['threads'] // sw)
        if sw > 1:
            log(f'Quantifying {len(active)} libraries in parallel ({sw} sample workers x {per_sample_threads} threads each).')
            tasks = []
            for s in active:
                name = s['sample']
                qd = quant_root / name
                s_solver = dict(o['solver'])
                s_solver['threads'] = per_sample_threads
                spec = {'bam': identity(s['bam'], o['solver']['full_hash']), 'features': identity(feat, True),
                        'collector': o['collector'], 'solver': s_solver, 'code': code}
                outputs = [str(qd / (name + '.quant.tsv')), str(qd / (name + '.quant_stats.json')),
                           str(qd / 'evidence.tsv'), str(qd / 'resolution_blocks.tsv'), str(qd / 'shared_ec_patterns.tsv')]
                tasks.append((str(ck / ('quant_' + name + '.json')), spec, outputs, s, str(feat),
                              o['genome'], str(qd), str(out / 'ec_cache'), o['collector'], s_solver, force))
            with ProcessPoolExecutor(max_workers=sw) as pool:
                list(pool.map(_quant_worker_task, tasks))
        else:
            for s in active:
                spec = {'bam': identity(s['bam'], o['solver']['full_hash']), 'features': identity(feat, True),
                        'collector': o['collector'], 'solver': o['solver'], 'code': code}
                name = s['sample']
                qd = quant_root / name
                checkpoint(
                    ck / ('quant_' + name + '.json'), spec,
                    [qd / (name + '.quant.tsv'), qd / (name + '.quant_stats.json'), qd / 'evidence.tsv',
                     qd / 'resolution_blocks.tsv', qd / 'shared_ec_patterns.tsv'],
                    lambda s=s: quantify(s['sample'], s['bam'], feat, o['genome'], quant_root / s['sample'],
                                         out / 'ec_cache', o['collector'], o['solver']),
                    force
                )

        if o['joint_strength']:
            sys.path.insert(0, str(ROOT / 'lib'))
            from atacq_common import load_features
            ft = load_features(str(feat))
            groups = defaultdict(list)
            for i, f in enumerate(ft):
                if f['GroupID'].startswith('HRU_'):
                    groups[f['GroupID']].append(i)
            previous = quant_root
            for iteration in range(o['joint_passes']):
                current = out / 'joint' / ('pass_' + str(iteration + 1))
                profiles = {}
                for s in ips:
                    with (previous / s['sample'] / (s['sample'] + '.quant.tsv')).open() as f:
                        profiles[s['sample']] = np.array([float(r['EM_Count']) for r in csv.DictReader(f, delimiter='\t')])
                for s in ips:
                    peers = [p for p in ips if p['tissue'] == s['tissue'] and p['sample'] != s['sample']]
                    if len(peers) < 2:
                        raise ValueError('Experimental joint fitting requires at least three biological replicates per tissue.')
                    target = np.mean([profiles[p['sample']] / max(profiles[p['sample']].sum(), 1) for p in peers], axis=0)
                    quantify(s['sample'], s['bam'], feat, o['genome'], current / s['sample'], out / 'ec_cache',
                             o['collector'], o['solver'], target, o['joint_strength'])
                previous = current
            save_json(out / 'joint/manifest.json', {
                'method': 'leave-one-replicate-out conditional Dirichlet regularization',
                'strength': o['joint_strength'], 'passes': o['joint_passes'], 'last_pass': str(previous),
                'status': 'experimental; not a fitted biological random-effects model'
            })

    if 'matrix' in steps:
        build_matrix(feat, active, out / 'matrix', quant_root,
                     pseudocount=o['enrichment_pseudocount'], min_count=o['enrichment_min_count'])
        if o['grouping']['enabled']:
            g = o['grouping']
            build_resolvable_units(
                feat, ips, quant_root, out / 'matrix',
                corr_threshold=g['corr_threshold'], var_reduction=g['var_reduction'],
                min_infrv=g['min_infrv'], infrv_pseudocount=g['infrv_pseudocount'],
            )

    if 'diff' in steps and o['diff']['enabled']:
        d = o['diff']
        run_diff_pipeline(
            feat, ips, quant_root, out / 'matrix', out / 'diff',
            contrasts=d['contrasts'], min_mean_count=d['min_mean_count'],
            max_perms=d['max_permutations'], seed=d['seed'],
        )

    if 'qc' in steps:
        qc(active, quant_root, out / 'qc', features_dir=feat.parent, matrix_dir=out / 'matrix', diff_dir=out / 'diff')
    log('Completed. Read ' + str(out / 'qc/qc_report.md'))


def main():
    p = argparse.ArgumentParser(description='AllelePeak 1.2: copy-aware ATAC/ChIP quantification')
    p.add_argument('--config', required=True)
    p.add_argument('--check', action='store_true')
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--steps')
    p.add_argument('--force', action='store_true')
    a = p.parse_args()
    o, samples = read_config(a.config)
    steps = a.steps or o['steps']
    steps = ALL if steps == 'all' else steps.split(',')
    if any(s not in ALL for s in steps):
        p.error('Unknown step.')
    steps = [s for s in ALL if s in steps]
    validate(o, samples, steps)
    log('AllelePeak 1.2 | steps=' + ','.join(steps) + ' | backend=' + o['solver']['backend']
        + ' | assay=' + o['assay'] + ' | preset=' + o['preset'] + ' | peak_mode=' + o['peak_mode']
        + ' | proj=' + o['projection_mode'] + ' | distal=' + o['distal_projection']
        + ' | overlap=' + o['collector']['overlap_mode'] + ' | fld=' + o['collector']['insert_size_model'])
    for s in samples:
        log(s['sample'] + ' | ' + s['role'] + ' | tissue=' + s['tissue'] + ' | control=' + s['control'])
    if a.check or a.dry_run:
        log('Validation complete; no files created.')
        return
    run(o, samples, steps, a.force)
