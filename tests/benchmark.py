#!/usr/bin/env python3
"""Same-data, same-operation native-kernel benchmark. Not a production prediction."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from allelepeak.solver import ECData
from allelepeak.util import save_json

def main():
    p=argparse.ArgumentParser();p.add_argument('--rows',type=int,default=200000);p.add_argument('--features',type=int,default=20000)
    p.add_argument('--width',type=int,default=6);p.add_argument('--threads',type=int,default=4);p.add_argument('--repeats',type=int,default=7);p.add_argument('--output');a=p.parse_args()
    if a.features<=a.width or a.rows<1:raise SystemExit('Invalid dimensions.')
    rng=np.random.default_rng(73);base=rng.integers(0,a.features,size=a.rows);step=rng.integers(1,max(2,a.features//a.width),size=a.rows)
    ix=((base[:,None]+step[:,None]*np.arange(a.width))%a.features).ravel();ptr=np.arange(a.rows+1,dtype=np.int64)*a.width
    weights=rng.uniform(.02,1,len(ix));counts=rng.integers(1,5,a.rows).astype(float);single=rng.integers(0,5,a.features+1).astype(float)
    eff=rng.uniform(100,600,a.features+1);alpha=rng.uniform(.1,100,a.features+1)
    results={};reference=None
    for backend,threads in [('numpy',1),('cpp',1),('cpp',a.threads)]:
        d=ECData(ptr,ix,weights,counts,single,eff).configure(backend,threads)
        out,ll=d.evaluate(alpha,d.count,d.single)
        if reference is None:reference=(out.copy(),ll)
        np.testing.assert_allclose(out,reference[0],rtol=1e-11,atol=1e-9)
        np.testing.assert_allclose(ll,reference[1],rtol=1e-11,atol=1e-7)
        times=[]
        for j in range(a.repeats):
            t=time.perf_counter();d.evaluate(alpha,d.count,d.single);times.append(time.perf_counter()-t)
        results[backend+'_'+str(threads)]={'median_seconds':float(np.median(times)),'threads':threads}
    baseline=results['numpy_1']['median_seconds']
    for r in results.values():r['speedup_vs_numpy']=baseline/r['median_seconds']
    report={'rows':a.rows,'features':a.features,'width':a.width,'repeats':a.repeats,'results':results,
       'scope':'Expectation-kernel microbenchmark on synthetic packed ECs; excludes BAM I/O, collection, convergence and bootstrap scheduling. Not an end-to-end speed claim.'}
    if a.output:save_json(a.output,report)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
