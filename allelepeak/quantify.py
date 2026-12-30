"""Cached collection and backend-independent fitting orchestration."""
import csv,time
from pathlib import Path
from collections import defaultdict
import numpy as np
from . import cache
from .collect import collect
from .solver import fit,bootstrap
from .diagnostics import write_quant
from .util import fingerprint,log
from .overlap import read_audit
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from atacq_common import load_features

def quantify(sample,bam,features,genome,out,cache_dir,settings,solver,prior_target=None,prior_strength=0.):
    start=time.perf_counter();spec=cache.recipe(bam,features,settings,genome,solver.get('full_hash',False));key=fingerprint(spec)
    cached=cache.load(cache_dir,key)
    if cached is None:
        data,ev,accounting=collect(bam,features,settings,genome,solver.get('threads',1),solver.get('tmpdir'))
        cache.store(cache_dir,key,data,ev,accounting,spec);hit=False
    else:data,ev,accounting=cached;hit=True;log('Reusing EC cache: '+key[:16])
    prepare_seconds=time.perf_counter()-start
    data.configure(solver.get('backend','auto'),solver.get('threads',1));ft=load_features(str(features))
    by=defaultdict(list)
    for i,f in enumerate(ft):
        if f['GroupID'].startswith('HRU_'):by[f['GroupID']].append(i)
    kw=dict(tol=solver.get('tol',1e-4),max_iter=solver.get('max_iter',5000),accelerate=solver.get('accelerate',True),
            prior=solver.get('prior',1e-8),groups=list(by.values()),target=prior_target,strength=prior_strength,
            convergence_mode=solver.get('convergence_mode','identifiability_aware'),
            ll_tol=solver.get('ll_tol',1e-10),l1_tol=solver.get('l1_tol',1e-5),bg_tol=solver.get('bg_tol',1e-6),
            anchored_floor=solver.get('anchored_floor',10.0),streak_required=solver.get('streak_required',2))
    main=fit(data,**kw);log('{}: main EM {} after {} rounds ({})'.format(sample,'converged' if main.converged else 'NOT CONVERGED',main.iterations,data.backend))
    reps=None;bst=[];n=int(solver.get('bootstrap',20));boot_seconds=0.
    if n and main.converged and data.N>0:
        workers=min(n,max(1,int(solver.get('bootstrap_workers',1))),max(1,int(solver.get('threads',1))))
        worker_threads=max(1,int(solver.get('threads',1))//workers)
        bkw=dict(accelerate=kw['accelerate'],prior=kw['prior'],groups=kw['groups'],target=kw['target'],strength=kw['strength'],
                 convergence_mode=kw['convergence_mode'],anchored_floor=kw['anchored_floor'],
                 tol=solver.get('boot_tol',1e-3),l1_tol=solver.get('boot_l1_tol',1e-4),
                 bg_tol=solver.get('boot_bg_tol',1e-5),ll_tol=solver.get('boot_ll_tol',1e-8),
                 streak_required=solver.get('boot_streak_required',2),
                 max_iter=solver.get('bootstrap_max_iter',500),
                 anchored_mask=(data.single[:data.n-1]>0))
        t=time.perf_counter()
        reps,bst=bootstrap(data,main,n=n,seed=solver.get('seed',2026),workers=workers,threads=worker_threads,**bkw)
        boot_seconds=time.perf_counter()-t
    elif n:log('Skipping bootstrap: main nonconvergence or an empty retained library.')
    extra={'cache_key':key,'cache_hit':hit,'preparation_seconds':prepare_seconds,'collection':accounting,'bootstrap_requested':n,'bootstrap_seconds':boot_seconds,
           'joint_regularization_strength':prior_strength,'score_model':settings.get('score','as'),
           'spatial_guidance_strength':settings.get('spatial_strength',0),
           'spatial_guidance_method':accounting.get('spatial_guidance_method','disabled'),'runtime_seconds':time.perf_counter()-start}
    diagnostic_start=time.perf_counter()
    overlap=read_audit(solver['overlap_audit_dir']) if solver.get('overlap_audit_dir') else {}
    stats=write_quant(out,sample,ft,data,ev,main,reps,bst,solver.get('exact_identifiability',True),extra,overlap)
    stats['diagnostics_seconds']=time.perf_counter()-diagnostic_start
    stats['runtime_seconds']=time.perf_counter()-start
    from .util import save_json
    save_json(Path(out)/(sample+'.quant_stats.json'),stats)
    return main.counts,stats
