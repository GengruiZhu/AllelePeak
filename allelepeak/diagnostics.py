"""Separate structural equivalence, weak/boundary fits and conditional uncertainty."""
import csv, math
from collections import defaultdict
from pathlib import Path
import numpy as np
from .util import save_json

def write_quant(out,sample,features,data,evidence,result,replicates=None,boot_stats=None,exact=True,extra=None,overlap=None):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);F=len(features);extra=extra or {};overlap=overlap or {}
    if data.N<=0:raise ValueError('Cannot report an empty library as a successful quantification.')
    n_boot_total=len(boot_stats) if boot_stats else 0
    conv_idx=[idx for idx,x in enumerate(boot_stats or []) if x.get('converged') and x.get('allocation_audit',{}).get('passed',False)]
    n_boot_conv=len(conv_idx)
    min_boot_conv=math.ceil(0.8*n_boot_total) if n_boot_total>0 else 0
    good_boot=bool(result.converged and replicates is not None and n_boot_total>0 and n_boot_conv>=min_boot_conv and n_boot_conv>=2)
    conv_replicates=replicates[conv_idx] if (replicates is not None and n_boot_conv>0) else None
    sd=conv_replicates[:,:F].std(axis=0,ddof=1) if good_boot else np.full(F,np.nan)
    strict=data.signatures() if exact else [None]*data.n
    patterns=data.ec_pattern_signatures(proportional=True) if exact else [None]*data.n
    bysig=defaultdict(list);bypattern=defaultdict(list)
    for i,s in enumerate(strict[:F]):
        if s:bysig[s].append(i)
    for i,s in enumerate(patterns[:F]):
        if s:bypattern[s].append(i)
    unresolved={i for members in bysig.values() if len(members)>1 for i in members}
    shared={i for members in bypattern.values() if len(members)>1 for i in members}
    ec_supported=np.array([s is not None for s in patterns[:F]])
    boundary=(result.counts[:F]<=.5)&ec_supported&(data.single[:F]<5)
    weak=set();boundary_groups=set()
    for sig,ix in bypattern.items():
        if len(ix)<2:continue
        near_boundary=any(boundary[i] for i in ix)
        few_anchors=min(data.single[ix])<5 and data.single[ix].sum()<10
        if near_boundary:boundary_groups.update(ix)
        if few_anchors:weak.update(ix)
    no_data=~data.support[:F]
    unreliable=unresolved|weak|boundary_groups|set(np.flatnonzero(boundary|no_data))
    experimental=bool(extra.get('spatial_guidance_strength',0) or extra.get('joint_regularization_strength',0))
    scope='conditional_on_cross_fitted_spatial_weights_and_peer_target' if experimental else 'read_resampling_given_reference_candidates_and_model'
    status=[];reasons=[];ratios=[];reported=[];eligible=[]
    cols=['FeatureID','Length','EffLen','EM_Count','EM_SD','Conditional_Bootstrap_SD','N_Unique','N_BestUnique','N_Candidate',
          'N_Primary','Resolved_Frac','Density_per_kb','Type','Evidence_Status','Structural_Block','Shared_EC_Pattern',
          'Boundary_Fit','Uncertainty_Flags','CrossCluster_Overlap_Fraction','Main_Converged','Bootstrap_Converged','SD_Scope']
    with (out/(sample+'.quant.tsv')).open('w',encoding='utf-8',newline='') as fh:
        w=csv.writer(fh,delimiter='\t');w.writerow(cols)
        for i,f in enumerate(features):
            c=result.counts[i];nu=data.single[i];nbu=int(evidence['nbu'][i]);ratio=min(1.,nbu/c) if c>.5 else None;ratios.append(ratio)
            flags=[]
            if i in unresolved:flags.append('exact_likelihood_equivalence')
            if i in weak:flags.append('weakly_anchored_shared_ec_pattern')
            if i in boundary_groups or boundary[i]:flags.append('boundary_shared_or_ambiguous_fit')
            if no_data[i]:flags.append('no_retained_candidate_evidence')
            ov=overlap.get(f['FeatureID'],{}).get('fraction',0.)
            if ov:flags.append('cross_cluster_coordinate_overlap')
            if not result.converged:flags.append('main_not_converged')
            if experimental:flags.append('experimental_conditional_model')
            if not exact:flags.append('structural_check_not_performed')
            label=('structurally_unresolved' if i in unresolved else ('boundary_or_weak_fit' if i in unreliable else
                  ('single_candidate_supported' if nu>=5 else ('unique_best_supported' if nbu>=5 else 'model_dominated'))))
            if not result.converged:label='not_converged'
            can_report=exact and i not in unreliable and result.converged and good_boot and np.isfinite(sd[i])
            sd_main=f'{sd[i]:.6g}' if can_report and not experimental else 'NA'
            sd_cond=f'{sd[i]:.6g}' if can_report and experimental else 'NA'
            selected=bool(result.converged and i not in unreliable and nbu>=5 and not ov and exact)
            status.append(label);reasons.append(';'.join(flags));reported.append(can_report);eligible.append(selected)
            block='EQ_'+strict[i][:16] if i in unresolved else ''
            pattern='PATTERN_'+patterns[i][:16] if i in shared else ''
            w.writerow([f['FeatureID'],f['End']-f['Start'],f'{data.eff[i]:.6g}',f'{c:.9g}',sd_main,sd_cond,int(nu),nbu,
                int(evidence['candidate'][i]),int(evidence['primary'][i]),'NA' if ratio is None else f'{ratio:.6g}',
                f'{1000*c/data.eff[i]:.9g}',f['Type'],label,block,pattern,bool(boundary[i]),';'.join(flags),ov,
                result.converged,good_boot,scope])
    with (out/'resolution_blocks.tsv').open('w',encoding='utf-8',newline='') as fh:
        w=csv.writer(fh,delimiter='\t');w.writerow(['BlockID','FeatureIDs','GroupIDs','N_Features','EM_Total'])
        for sig,ix in sorted(bysig.items()):
            if len(ix)>1:w.writerow(['EQ_'+sig[:16],','.join(features[i]['FeatureID'] for i in ix),','.join(sorted({features[i]['GroupID'] for i in ix})),len(ix),sum(result.counts[i] for i in ix)])
    with (out/'shared_ec_patterns.tsv').open('w',encoding='utf-8',newline='') as fh:
        w=csv.writer(fh,delimiter='\t');w.writerow(['PatternID','FeatureIDs','Pinned_Counts','Has_Boundary_Warning','Interpretation'])
        for sig,ix in sorted(bypattern.items()):
            if len(ix)>1:w.writerow(['PATTERN_'+sig[:16],','.join(features[i]['FeatureID'] for i in ix),','.join(str(int(data.single[i])) for i in ix),
                                    any(i in boundary_groups for i in ix),'Shared EC pattern; pinned rows can break full-data equivalence.'])
    with (out/'evidence.tsv').open('w',encoding='utf-8',newline='') as fh:
        w=csv.writer(fh,delimiter='\t');w.writerow(['FeatureID','GroupID','Type','Eligible_For_Review','Status','N_Unique','N_BestUnique',
             'N_Candidate','Resolved_Frac','EM_Count','Boundary_Fit','SD_Reported','SD_Scope','Uncertainty_Flags'])
        for i,f in enumerate(features):
            w.writerow([f['FeatureID'],f['GroupID'],f['Type'],eligible[i],status[i],int(data.single[i]),int(evidence['nbu'][i]),
                        int(evidence['candidate'][i]),'NA' if ratios[i] is None else ratios[i],result.counts[i],bool(boundary[i]),reported[i],scope,reasons[i]])
    audit=result.allocation_audit
    stats={'sample':sample,'backend':data.backend,'native_openmp':bool(data.native and data.native.openmp),
        'main':{'iterations':result.iterations,'converged':result.converged,'loglik':result.loglik,'objective':result.objective,
                'seconds':result.seconds,'max_relative_change':result.max_relative_change},
        'allocation_audit':audit,
        'bootstrap':{'requested':extra.get('bootstrap_requested',0),'completed':0 if replicates is None else len(replicates),
             'bootstrap_converged_count':n_boot_conv,'n_bootstrap':n_boot_total,
             'bootstrap_converged_ratio':f'{n_boot_conv}/{n_boot_total}',
             'min_bootstrap_converged_required':min_boot_conv,
             'all_converged':bool(n_boot_total>0 and n_boot_conv==n_boot_total),'replicates':boot_stats or [],
             'sd_valid':bool(good_boot and result.converged and not experimental),
             'conditional_sd_valid':bool(good_boot and result.converged),'sd_scope':scope,
             'per_feature_sd_withheld':F-int(sum(reported)),'em_sd_withheld':F if experimental else F-int(sum(reported))},
        'n_features':F,'n_ec':len(data.count),'n_fragments':data.N,'feature_total':float(result.counts[:F].sum()),
        'background_total':float(result.counts[F]),'mass_error':float(result.counts.sum()-data.N),
        'mass_error_definition':'Post-normalization numerical diagnostic only; use allocation_audit for conservation.',
        'structurally_unresolved_features':len(unresolved),'shared_ec_pattern_features':len(shared),
        'boundary_or_weak_features':len(weak|boundary_groups|set(np.flatnonzero(boundary))),
        'cross_cluster_overlap_features':sum(overlap.get(f['FeatureID'],{}).get('fraction',0)>0 for f in features),
        'exact_column_check':exact,
        'likelihood_scope':'Fixed-weight optimization objective; not a model-comparison statistic across weighting schemes.',
        'limits':['Resolved_Frac and eligibility are evidence screens, not confidence probabilities.',
                  'No MDD, Tier A-E, group-level p-values or group-level q-values are emitted.',
                  'Boundary/weak-fit warnings are conservative diagnostics, not calibrated confidence intervals.',
                  'Bootstrap conditions on candidate discovery and any spatial/peer-derived weights.']}
    stats.update(extra);save_json(out/(sample+'.quant_stats.json'),stats)
    if good_boot and conv_replicates is not None:np.save(out/'inferential_replicates.npy',conv_replicates,allow_pickle=False)
    elif (out/'inferential_replicates.npy').is_file():(out/'inferential_replicates.npy').unlink()
    return stats
