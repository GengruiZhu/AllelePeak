"""Matrices, nonduplicating gene summaries, and descriptive IP/Input enrichment."""
import csv,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
from .util import load_json,save_json

def table(path):
    with open(path,encoding='utf-8') as f:return list(csv.DictReader(f,delimiter='\t'))
def write_table(path,header,rows):
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(rows)

def build(features_path,samples,out,quant_root,pseudocount=0.,min_count=5.):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);ft=table(features_path)
    ips=[s for s in samples if s['role']=='ip'];names=[s['sample'] for s in ips]
    counts=[];ratios=[];qs={};depth={};qrows={};states={}
    if pseudocount<0 or min_count<0:raise ValueError('Report thresholds must be nonnegative.')
    for stale in list(out.glob('*.input_enrichment.tsv'))+[out/(level+suffix) for level in ('group','gene') for suffix in ('_sd.tsv','_conditional_sd.tsv')]:
        if stale.is_file():stale.unlink()
    for s in samples:
        name=s['sample'];p=Path(quant_root)/name/(name+'.quant.tsv')
        if not p.is_file():continue
        rows=table(p)
        if [r['FeatureID'] for r in rows]!=[f['FeatureID'] for f in ft]:raise ValueError('Feature IDs differ in '+name)
        a=np.array([float(r['EM_Count']) for r in rows]);qs[name]=a
        states[name]=load_json(p.with_name(name+'.quant_stats.json'));qrows[name]=rows
        depth[name]=states[name]['n_fragments']
        if s['role']=='ip':
            counts.append(a);ratios.append([r['Resolved_Frac'] for r in rows])
    missing=set(names)-set(qs)
    if missing:raise ValueError('Missing IP quantifications: '+','.join(sorted(missing)))
    x=np.stack(counts,axis=1)
    write_table(out/'feature_annotation.tsv',list(ft[0]),([r[k] for k in ft[0]] for r in ft))
    write_table(out/'feature_counts_float.tsv',['FeatureID']+names,([f['FeatureID']]+[f'{v:.9g}' for v in x[i]] for i,f in enumerate(ft)))
    write_table(out/'feature_counts.tsv',['FeatureID']+names,([f['FeatureID']]+[int(round(v)) for v in x[i]] for i,f in enumerate(ft)))
    write_table(out/'feature_resolved_frac.tsv',['FeatureID']+names,([f['FeatureID']]+[ratios[j][i] for j in range(len(names))] for i,f in enumerate(ft)))
    gr=defaultdict(list);gl=defaultdict(list);gene=defaultdict(list);amb=[]
    for i,f in enumerate(ft):
        gr[f['GroupID']].append(i)
        if f.get('Ancestry','').strip():gl[(f['GroupID'],f['Ancestry'])].append(i)
        genes=f.get('Gene','').split(',') if f.get('Gene') else []
        if len(genes)==1:gene[genes[0]].append(i)
        elif genes:amb.append([f['FeatureID'],f['Gene'],'Excluded from gene_counts to avoid duplication'])
    def aggregate(filename,keys,mapping):
        write_table(out/filename,keys+names,([*(k if isinstance(k,tuple) else (k,))]+[f'{v:.9g}' for v in x[ix].sum(axis=0)] for k,ix in sorted(mapping.items())))
    aggregate('group_counts_float.tsv',['GroupID'],gr)
    aggregate('group_lineage_counts_float.tsv',['GroupID','Lineage'],gl)
    aggregate('gene_counts_float.tsv',['Gene'],gene)
    write_table(out/'ambiguous_gene_features.tsv',['FeatureID','GeneIDs','Action'],amb)
    # A sum can resolve a shared direction only when the complete flagged pattern is inside it.
    def aggregate_review(name,indices):
        inside=set(indices);rows=qrows[name];patterns=defaultdict(set)
        for j,r in enumerate(rows):
            key=r.get('Shared_EC_Pattern') or r.get('Structural_Block')
            if key:patterns[key].add(j)
        for j in inside:
            r=rows[j];flags=r.get('Uncertainty_Flags','')
            if float(r.get('CrossCluster_Overlap_Fraction',0))>0:return 'cross_cluster_overlap'
            if 'no_retained_candidate_evidence' in flags or 'structural_check_not_performed' in flags:return 'insufficient_diagnostic_evidence'
            if r.get('Evidence_Status') in ('structurally_unresolved','boundary_or_weak_fit'):
                key=r.get('Shared_EC_Pattern') or r.get('Structural_Block')
                if not key or not patterns[key].issubset(inside):return 'partial_or_unbounded_uncertainty_direction'
        return 'aggregate_contains_flagged_shared_directions'
    # Aggregate each inferential replicate before computing an SD; preserve covariance.
    for level,mapping in [('group',gr),('gene',gene)]:
        res={};conditional=False
        for s in ips:
            p=Path(quant_root)/s['sample']/'inferential_replicates.npy'
            st=load_json(Path(quant_root)/s['sample']/(s['sample']+'.quant_stats.json'))
            if p.is_file() and st['bootstrap'].get('conditional_sd_valid',st['bootstrap']['sd_valid']):
                conditional=conditional or not st['bootstrap']['sd_valid']
                b=np.load(p,mmap_mode='r');res[s['sample']]={k:(float(b[:,ix].sum(axis=1).std(ddof=1)) if aggregate_review(s['sample'],ix)=='aggregate_contains_flagged_shared_directions' else 'NA') for k,ix in mapping.items()}
        if res:write_table(out/(level+('_conditional_sd.tsv' if conditional else '_sd.tsv')),[level.capitalize()]+names,([k]+[res.get(s,{}).get(k,'NA') for s in names] for k in sorted(mapping)))
    for s in ips:
        control=s.get('control','')
        if not control or control not in qs:continue
        ip=s['sample'];a=qs[ip];b=qs[control]
        ip_cpm=a/max(depth[ip],1)*1e6;in_cpm=b/max(depth[control],1)*1e6
        report=[]
        for i,f in enumerate(ft):
            status='descriptive_only';value='NA'
            pair=[qrows[ip][i],qrows[control][i]]
            bad=any(r.get('Evidence_Status') in ('structurally_unresolved','boundary_or_weak_fit','not_converged') or
                    float(r.get('CrossCluster_Overlap_Fraction',0))>0 for r in pair)
            fit_ok=all(states[n].get('main',{}).get('converged',False) for n in (ip,control))
            completeness_ok=all(states[n].get('collection',{}).get('candidate_completeness')!='unverified_primary_only_override' for n in (ip,control))
            if not fit_ok:status='fit_not_converged_or_missing_diagnostics'
            elif bad or not completeness_ok:status='allocation_uncertainty_review_required'
            elif min(a[i],b[i])<min_count or min(a[i]+pseudocount,b[i]+pseudocount)<=0:status='low_count_ratio_withheld'
            else:
                value=math.log2(((a[i]+pseudocount)/depth[ip])/((b[i]+pseudocount)/depth[control]))
                if any('experimental_conditional_model' in r.get('Uncertainty_Flags','') for r in pair):status='experimental_conditional_descriptive_only'
            report.append([f['FeatureID'],a[i],b[i],ip_cpm[i],in_cpm[i],value,pseudocount,min_count,status])
        write_table(out/(ip+'.input_enrichment.tsv'),['FeatureID','IP_Count','Input_Count','IP_CPM','Input_CPM',
                    'Log2_Enrichment_Descriptive','Pseudocount_Per_Library_Counts','Minimum_Count_For_Ratio','Report_Status'],report)
    save_json(out/'matrix_manifest.json',{'samples':names,'n_features':len(ft),'n_groups':len(gr),'n_ambiguous_gene_features':len(amb),'enrichment_pseudocount_per_library_counts':pseudocount,
              'enrichment_minimum_count':min_count,'enrichment_formula':'log2(((IP+p)/depth_IP)/((Input+p)/depth_Input)); ratios withheld for low counts or flagged allocation.',
              'limits':['Input enrichment is descriptive, not a calibrated differential test.','Aggregate SD is withheld for partial shared directions, missing diagnostic evidence and cross-cluster overlaps. Whole shared-pattern sums can retain conditional resampling SD; this is not a complete identifiability proof.','No spike-in or absolute histone occupancy calibration is inferred.','Input is quantified on fixed IP-derived features and never contributes peaks to their union.']})

def qc(samples,quant_root,out,features_dir=None,matrix_dir=None,diff_dir=None):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    lines=['# AllelePeak 1.2 quality report','','| Sample | Role | Backend | Overlap | FLD | Converged | Raw E-step audit | Raw mass error | Boundary/weak | Exact unresolved | Bootstrap scope |',
           '|---|---|---|---|---|---|---|---:|---:|---:|---|']
    issues=[]
    for s in samples:
        p=Path(quant_root)/s['sample']/(s['sample']+'.quant_stats.json')
        if not p.is_file():continue
        z=load_json(p);main=z['main'];boot=z['bootstrap'];audit=z.get('allocation_audit',{});c=z.get('collection',{})
        lines.append('| {} | {} | {} | {} | {} | {} | {} | {:.3g} | {} | {} | {} |'.format(
            s['sample'],s['role'],z['backend'],c.get('overlap_mode','span'),c.get('insert_size_model','off'),
            main['converged'],audit.get('passed',False),audit.get('raw_mass_error',float('nan')),
            z.get('boundary_or_weak_features',0),z['structurally_unresolved_features'],boot.get('sd_scope','unavailable')))
        if not main['converged']:issues.append(s['sample']+': main fit did not converge; SD is withheld.')
        if not audit.get('passed'):issues.append(s['sample']+': raw E-step allocation audit failed or unavailable.')
        if z.get('boundary_or_weak_features'):issues.append(s['sample']+': boundary/weak-fit features require interval or resolvable-unit review; their individual SD is withheld.')
        if boot['completed'] and not boot['all_converged']:issues.append(s['sample']+': at least one bootstrap fit/audit failed; SD is withheld.')
        if c.get('candidate_completeness')=='unverified_primary_only_override':issues.append(s['sample']+': primary-only override used; copy candidate completeness is unverified.')
        if c.get('missing_or_multiple_primary',0):issues.append(s['sample']+': missing/multiple-primary fragments dropped: '+str(c['missing_or_multiple_primary']))
    if features_dir and (Path(features_dir)/'features_stats.json').is_file():
        fs=load_json(Path(features_dir)/'features_stats.json')
        lines+=['','## Feature construction summary','',
                f"- Projection mode: `{fs.get('projection_mode','exact15')}` | Distal projection: `{fs.get('distal_projection','off')}`",
                f"- Promoter projections found: {fs.get('projection_found',0):,}/{fs.get('projection_attempts',0):,}",
                f"- Distal syntenic projections found: {fs.get('distal_projection_found',0):,}/{fs.get('distal_projection_attempts',0):,} (distal HRU groups: {fs.get('distal_hru_groups',0):,})"]
    if matrix_dir and (Path(matrix_dir)/'grouping_summary.json').is_file():
        gs=load_json(Path(matrix_dir)/'grouping_summary.json')
        lines+=['','## Minimal resolvable unit grouping','',
                f"- Input features: {gs['n_features_input']:,} -> Resolvable units: {gs['n_resolvable_units']:,} ({gs['single_copy_units']:,} single-copy, {gs['collapsed_copy_units']:,} collapsed, {gs['orphan_units']:,} orphan)",
                f"- Collapsed units median variance-reduction ratio: {gs['median_var_reduction_ratio_collapsed']:.3f} (InfRV {gs['median_infrv_before_collapsed']:.3g} -> {gs['median_infrv_after_collapsed']:.3g})"]
    if diff_dir and (Path(diff_dir)/'diff_summary.json').is_file():
        ds=load_json(Path(diff_dir)/'diff_summary.json')
        lines+=['','## Uncertainty-propagating differential testing (Rubin-Swish)','',f"- Status: `{ds.get('status','unknown')}`"]
        for tag,info in ds.get('contrasts',{}).items():
            fl=info['feature_level'];ul=info.get('unit_level')
            lines.append(f"- `{tag}`: feature sig(q<=0.05) = {fl['significant_q05']:,}/{fl['n_tested']:,}" + (f" | unit sig(q<=0.05) = {ul['significant_q05']:,}/{ul['n_tested']:,}" if ul else ''))
    lines+=['','## Output contract','','- No legacy Tier A-E or screening MDD is produced.',
        '- Resolvable units collapse indistinguishable/anti-correlated copies strictly within HRUs to recover valid aggregate SD.',
        '- Rubin-Swish differential tests propagate inferential read-allocation variance, not reference-assembly or biological batch bias.',
        '- Post-normalization mass_error is not the conservation test. Use allocation_audit (raw E step, row sums, reference components).',
        '- Input enrichment is descriptive; low-count or flagged allocation ratios are withheld.','','## Warnings','']
    lines += ['- '+v for v in issues] if issues else ['No failed fits/audits were recorded; this is not proof of copy identifiability or calibrated inference.']
    (out/'qc_report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
