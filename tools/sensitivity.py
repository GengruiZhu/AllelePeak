#!/usr/bin/env python3
"""Conditional likelihood profile for selected copies, holding outside-group counts fixed.

This is a diagnostic sensitivity curve, not a calibrated confidence interval.
"""
import argparse,csv,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from allelepeak import cache
from allelepeak.solver import fit
from allelepeak.util import load_json

def main():
    p=argparse.ArgumentParser();p.add_argument('--cache-root',required=True);p.add_argument('--cache-key',required=True)
    p.add_argument('--features',required=True);p.add_argument('--quant',required=True);p.add_argument('--feature-id',required=True)
    p.add_argument('--output',required=True);a=p.parse_args()
    loaded=cache.load(a.cache_root,a.cache_key)
    if loaded is None:raise SystemExit('Cache not found or invalid.')
    data,_,_=loaded;data.configure('auto',1)
    with open(a.features) as f:features=list(csv.DictReader(f,delimiter='\t'))
    with open(a.quant) as f:q={r['FeatureID']:float(r['EM_Count']) for r in csv.DictReader(f,delimiter='\t')}
    idx=next(i for i,f in enumerate(features) if f['FeatureID']==a.feature_id)
    group=[i for i,f in enumerate(features) if f['GroupID']==features[idx]['GroupID']]
    if len(group)<2:raise SystemExit('Profile needs a multi-feature group.')
    alpha=np.r_[[q[f['FeatureID']] for f in features],max(0.,data.N-sum(q.values()))]
    total=alpha[group].sum();others=[i for i in group if i!=idx];fractions=np.r_[0.,np.linspace(.01,.99,33),1.]
    baseline=data.evaluate(alpha,data.count,data.single,False)[1];rows=[]
    # Coordinate-constrained EM is deliberately not implied: this curve redistributes the
    # remaining group mass proportionally and holds all other parameters fixed.
    remainder=alpha[others];remainder=remainder/remainder.sum() if remainder.sum() else np.ones(len(others))/len(others)
    for fraction in fractions:
        trial=alpha.copy();trial[idx]=total*fraction;trial[others]=total*(1-fraction)*remainder
        try:
            ll=data.evaluate(trial,data.count,data.single,False)[1] if not ((trial<=0)&(data.single>0)).any() else float('-inf')
        except FloatingPointError:ll=float('-inf') # Impossible zero-probability endpoint under fixed nuisance parameters.
        rows.append([fraction,ll,ll-baseline])
    with open(a.output,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['Fixed_Copy_Share','Conditional_LogLik','Delta_vs_Estimate']);w.writerows(rows)
    print('Saved conditional sensitivity curve; nuisance parameters were not refitted. Do not interpret it as a profile-likelihood confidence interval.')
if __name__=='__main__':main()
