#!/usr/bin/env python3
"""Evaluate feature-count recovery against known fragment origins in simulation."""
import argparse,csv,json,sys
from pathlib import Path
from collections import defaultdict
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from allelepeak.util import save_json

def rows(path):
    with open(path,encoding='utf-8') as f:return list(csv.DictReader(f,delimiter='\t'))
def main():
    p=argparse.ArgumentParser();p.add_argument('--truth-fragments',required=True);p.add_argument('--features',required=True)
    p.add_argument('--quant',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    features=rows(a.features);quant={r['FeatureID']:r for r in rows(a.quant)};by=defaultdict(list)
    for i,f in enumerate(features):by[f['Chrom']].append((int(f['Start']),int(f['End']),i))
    truth=np.zeros(len(features));N=0;background=0
    with open(a.truth_fragments,encoding='utf-8') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['IsDup']=='1' or r['Aligned']=='0':continue
            N+=1;s,e=int(r['Start']),int(r['End']);hit=[i for lo,hi,i in by.get(r['Chrom'],[]) if lo<e and hi>s]
            if not hit:background+=1
            for i in hit:truth[i]+=1/len(hit)
    estimate=np.array([float(quant[f['FeatureID']]['EM_Count']) for f in features]);report={}
    keys=sorted(set(f['Type'] for f in features))
    for key in ['all']+keys:
        mask=np.ones(len(features),bool) if key=='all' else np.array([f['Type']==key for f in features])
        x=estimate[mask];y=truth[mask]
        corr=float(np.corrcoef(x,y)[0,1]) if len(x)>2 and x.std() and y.std() else None
        report[key]={'n':int(mask.sum()),'mae':float(np.abs(x-y).mean()) if len(x) else None,
                     'rmse':float(np.sqrt(np.mean((x-y)**2))) if len(x) else None,'correlation':corr,
                     'positive_estimates_on_zero_truth':int(((x>=5)&(y==0)).sum())}
    save_json(a.output,{'truth_nonduplicate_aligned_fragments':N,'truth_background_fragments':background,'feature_recovery':report,
        'limits':['One simulation is not a calibration guarantee.','Feature truth splits a fragment equally if its true span overlaps several features.','This diagnostic does not calibrate directional hypothesis-test p-values.']})
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
