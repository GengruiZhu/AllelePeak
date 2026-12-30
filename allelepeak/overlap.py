"""Physical overlap audit; shared coordinates do not establish distinct elements."""
import csv
from collections import defaultdict
from pathlib import Path
from .util import save_json

def audit_features(features,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    by=defaultdict(list);intervals=defaultdict(list);partners=defaultdict(set);pairs=0
    for i,f in enumerate(features):by[f['Chrom']].append((int(f['Start']),int(f['End']),i))
    for chrom,rows in by.items():
        active=[]
        for start,end,i in sorted(rows):
            active=[r for r in active if r[1]>start]
            ci=set(x for x in features[i].get('ClusterID','').split(';') if x)
            for lo,hi,j in active:
                cj=set(x for x in features[j].get('ClusterID','').split(';') if x)
                if not ci or not cj or ci==cj:continue
                left,right=max(start,lo),min(end,hi)
                if left<right:
                    pairs+=1;partners[i].add(j);partners[j].add(i)
                    intervals[i].append((left,right));intervals[j].append((left,right))
            active.append((start,end,i))
    details={}
    for i,f in enumerate(features):
        bp=0;edge=-1
        for lo,hi in sorted(intervals[i]):bp+=max(0,hi-max(lo,edge));edge=max(edge,hi)
        length=int(f['End'])-int(f['Start'])
        details[f['FeatureID']]={'partners':len(partners[i]),'shared_bp':bp,'fraction':bp/max(length,1)}
    with (out/'feature_overlap.tsv').open('w',encoding='utf-8',newline='') as fh:
        w=csv.writer(fh,delimiter='\t');w.writerow(['FeatureID','CrossCluster_Partners','CrossCluster_Shared_BP','CrossCluster_Overlap_Fraction'])
        for f in features:
            d=details[f['FeatureID']];w.writerow([f['FeatureID'],d['partners'],d['shared_bp'],d['fraction']])
    affected=sum(d['partners']>0 for d in details.values())
    summary={'features':len(features),'cross_cluster_overlap_pairs':pairs,'affected_features':affected,
        'affected_feature_fraction':affected/max(len(features),1),
        'limit':'Overlap is physical coordinate sharing, not proof that annotations represent distinct regulatory elements.'}
    save_json(out/'overlap_summary.json',summary)
    return details,summary

def read_audit(directory):
    details={}
    with (Path(directory)/'feature_overlap.tsv').open(encoding='utf-8') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            details[r['FeatureID']]={'partners':int(r['CrossCluster_Partners']),'shared_bp':int(r['CrossCluster_Shared_BP']),
                                    'fraction':float(r['CrossCluster_Overlap_Fraction'])}
    return details
