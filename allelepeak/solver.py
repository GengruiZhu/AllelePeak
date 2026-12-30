"""Packed EC data, safeguarded SQUAREM, and independent inferential replicates."""
from dataclasses import dataclass, field
from concurrent.futures import ThreadPoolExecutor
import hashlib, time
import numpy as np
from .native import Native

@dataclass
class Fit:
    counts: np.ndarray
    iterations: int
    converged: bool
    loglik: float
    objective: float
    seconds: float
    max_relative_change: float
    allocation_audit: dict = field(default_factory=dict)

class ECData:
    def __init__(self,ptr,idx,weight,count,single,eff):
        self.ptr=np.ascontiguousarray(ptr,dtype=np.int64)
        self.idx=np.ascontiguousarray(idx,dtype=np.int64)
        self.weight=np.ascontiguousarray(weight,dtype=np.float64)
        self.count=np.ascontiguousarray(count,dtype=np.float64)
        self.single=np.ascontiguousarray(single,dtype=np.float64)
        self.eff=np.ascontiguousarray(eff,dtype=np.float64)
        self.inv_eff=1/self.eff;self.n=len(self.single);self.N=float(self.single.sum()+self.count.sum())
        if self.eff.shape!=self.single.shape or (self.eff<=0).any():raise ValueError('Invalid effective lengths.')
        if len(self.ptr)!=len(self.count)+1 or self.ptr[0]!=0 or self.ptr[-1]!=len(self.idx):raise ValueError('Invalid EC offsets.')
        if len(self.idx)!=len(self.weight) or (np.diff(self.ptr)<=0).any():raise ValueError('Empty or malformed EC.')
        if len(self.idx) and (self.idx.min()<0 or self.idx.max()>=self.n):raise ValueError('EC index out of range.')
        if (self.weight<=0).any() or (self.count<0).any() or (self.single<0).any():raise ValueError('Invalid EC weights or counts.')
        if not all(np.isfinite(x).all() for x in [self.eff,self.weight,self.count,self.single]):raise ValueError('Non-finite EC data.')
        self.rowid=None;self.native=None;self.backend='numpy';self.threads=1
        self.support=(self.single>0)
        if len(self.idx):self.support[self.idx]=True
    def configure(self,backend='auto',threads=1):
        if backend not in ('auto','cpp','numpy'):raise ValueError('Unknown backend.')
        self.threads=max(1,int(threads))
        if backend!='numpy':
            try:self.native=Native();self.backend='cpp'
            except (OSError,RuntimeError):
                if backend=='cpp':raise RuntimeError('C++ kernel unavailable. Run python build_native.py or select backend=numpy.')
                self.native=None;self.backend='numpy'
        else:self.native=None;self.backend='numpy'
        if self.native is None:self.rowid=np.repeat(np.arange(len(self.count)),np.diff(self.ptr))
        return self
    def evaluate(self,a,count,single,expect=True,threads=None):
        a=np.ascontiguousarray(a,dtype=np.float64)
        if self.native:return self.native.evaluate(self,a,count,single,threads or self.threads,expect)
        rate=a*self.inv_eff;ll=float(np.dot(single,np.log(np.maximum(rate,1e-300))))
        out=single.copy() if expect else None
        if len(self.count):
            v=self.weight*rate[self.idx];den=np.add.reduceat(v,self.ptr[:-1])
            bad=(den<=0)|~np.isfinite(den)
            if (bad & (count>0)).any():raise FloatingPointError('Nonpositive or non-finite positive-mass EC denominator.')
            den=np.where(bad,1.,den)
            ll+=float(np.dot(count,np.log(den)))
            if expect:
                v=(v/den[self.rowid])*count[self.rowid]
                out+=np.bincount(self.idx,weights=v,minlength=self.n)
        return out,ll
    def ec_pattern_signatures(self, proportional=False):
        """Shared EC patterns include pinned features; they are not full-data equivalence."""
        hs=[None]*self.n;first=np.zeros(self.n)
        for r in range(len(self.count)):
            if self.count[r]<=0:continue
            for k in range(self.ptr[r],self.ptr[r+1]):
                j=int(self.idx[k]);coefficient=float(self.weight[k]*self.inv_eff[j])
                if hs[j] is None:
                    hs[j]=hashlib.sha256();first[j]=coefficient
                if proportional:coefficient=round(coefficient/first[j],12)
                hs[j].update(np.int64(r).tobytes()+np.float64(coefficient).tobytes())
        return [None if h is None else h.hexdigest() for h in hs]

    def signatures(self):
        """Equal observed-likelihood columns, including the distinguishing pinned rows."""
        hs=self.ec_pattern_signatures()
        return [None if self.single[j]>0 else s for j,s in enumerate(hs)]

    def audit(self,alpha,count=None,single=None,threads=None,chunk_rows=50000):
        """Independent reference E-step audit, before pseudocounts/regularization/scaling."""
        count=self.count if count is None else count;single=self.single if single is None else single
        rate=np.asarray(alpha)*self.inv_eff;reference=single.astype(float).copy()
        max_row_error=0.;bad_rows=0
        for a in range(0,len(count),chunk_rows):
            b=min(a+chunk_rows,len(count));lo,hi=self.ptr[a],self.ptr[b]
            indices=self.idx[lo:hi];v=self.weight[lo:hi]*rate[indices]
            local_ptr=self.ptr[a:b+1]-lo;den=np.add.reduceat(v,local_ptr[:-1])
            live=count[a:b]>0;bad=(den<=0)|~np.isfinite(den);bad_rows+=int((bad&live).sum())
            if (bad&live).any():raise FloatingPointError('Invalid positive-mass EC denominator in allocation audit.')
            den=np.where(bad,1.,den);row=np.repeat(np.arange(b-a),np.diff(local_ptr))
            probability=v/den[row];row_sum=np.add.reduceat(probability,local_ptr[:-1])
            if live.any():max_row_error=max(max_row_error,float(np.max(np.abs(row_sum[live]-1.))))
            reference+=np.bincount(indices,weights=probability*count[a:b][row],minlength=self.n)
        observed,_=self.evaluate(alpha,count,single,True,threads)
        N=float(count.sum()+single.sum());error=float(observed.sum()-N)
        limit=max(1e-7,1e-9*N);component_difference=np.abs(observed-reference)
        component_ok=bool(np.all(component_difference<=1e-6+1e-8*np.maximum(np.abs(reference),np.abs(observed))))
        ok=bool(abs(error)<=limit and max_row_error<=1e-10 and bad_rows==0 and component_ok)
        return {'passed':ok,'input_mass':N,'raw_expected_mass':float(observed.sum()),'raw_mass_error':error,
                'raw_mass_tolerance':limit,'max_row_probability_error':max_row_error,'invalid_rows':bad_rows,
                'max_component_difference_vs_reference':float(component_difference.max(initial=0)),
                'reference_component_check_passed':component_ok,
                'scope':'Unnormalized E step, before numerical prior and model regularization.'}

def fit(data,initial=None,tol=1e-4,max_iter=5000,min_iter=10,accelerate=True,
        prior=1e-8,count=None,single=None,groups=None,target=None,strength=0.,threads=None,
        convergence_mode='identifiability_aware',ll_tol=1e-10,l1_tol=1e-5,bg_tol=1e-6,
        anchored_floor=10.0,streak_required=2,anchored_mask=None):
    t0=time.perf_counter();count=data.count if count is None else np.ascontiguousarray(count,dtype=float)
    single=data.single if single is None else np.ascontiguousarray(single,dtype=float)
    N=float(count.sum()+single.sum()); eps=prior*data.support
    if N<=0:raise ValueError('No retained fragments: an empty library cannot be fitted or called converged.')
    if tol<=0 or max_iter<1 or prior<0 or strength<0:raise ValueError('Invalid solver parameters.')
    if convergence_mode not in ('identifiability_aware','legacy'):raise ValueError('Unknown convergence_mode.')
    a=(.5*data.eff*(N/data.eff.sum())+.5*single+1e-8) if initial is None else np.asarray(initial,dtype=float).copy()
    a=np.maximum(a,1e-300);a*=N/a.sum()
    gspec=[]
    if strength and target is not None and groups is not None:
        for ix in groups:
            ix=np.asarray(ix,dtype=np.int64);p=np.maximum(np.asarray(target)[ix],0)
            if len(ix)>1 and p.sum()>0:gspec.append((ix,p/p.sum()))
    def penalty(x):
        value=float(np.dot(eps,np.log(np.maximum(x/N,1e-300))))
        for ix,p in gspec:value+=strength*float(np.dot(p,np.log(np.maximum(x[ix]/max(x[ix].sum(),1e-300),1e-300))))
        return value
    def objective(x):return data.evaluate(x,count,single,False,threads)[1]+penalty(x)
    worst_raw_error=0.;e_step_evaluations=0
    def step(x):
        nonlocal worst_raw_error,e_step_evaluations
        v,_=data.evaluate(x,count,single,True,threads)
        raw_error=float(v.sum()-N);worst_raw_error=max(worst_raw_error,abs(raw_error));e_step_evaluations+=1
        if not np.isfinite(v).all() or (v<0).any() or abs(raw_error)>max(1e-7,1e-9*N):
            raise FloatingPointError('Raw E-step mass/finite-value audit failed before normalization: '+str(raw_error))
        v+=eps
        for ix,p in gspec:
            total=v[ix].sum()
            if total>0:v[ix]=(v[ix]+strength*p)*(total/(total+strength))
        v*=N/max(v.sum(),1e-300)
        return v
    F=data.n-1
    anchored_mask=(single[:F]>0) if anchored_mask is None else np.asarray(anchored_mask,dtype=bool)[:F]
    use_anchored=bool(anchored_mask.any())
    streak=0;converged=False;change=float('inf')
    for it in range(1,max_iter+1):
        x1=step(a)
        if convergence_mode=='legacy':
            change=float(np.max(np.abs(x1-a)/np.maximum(x1,1.)))
            if it>=min_iter and change<tol:
                a=x1;converged=True;break
        else:
            diff=np.abs(x1-a)
            if use_anchored:
                change=float(np.max(diff[:F][anchored_mask]/np.maximum(a[:F][anchored_mask],anchored_floor)))
            else:
                change=float(np.max(diff[:F]/np.maximum(a[:F],anchored_floor)))
            l1_rel=float(diff.sum()/max(1.0,float(a.sum())))
            bg_rel=float(diff[-1]/max(1.0,abs(float(a[-1]))))
            if it>=min_iter and (change<tol) and (l1_rel<l1_tol) and (bg_rel<bg_tol):
                ll_a=data.evaluate(a,count,single,False,threads)[1]
                ll_x1=data.evaluate(x1,count,single,False,threads)[1]
                rel_ll=abs(ll_x1-ll_a)/max(1.0,abs(ll_a))
                if rel_ll<ll_tol:
                    streak+=1
                else:
                    streak=0
                if streak>=streak_required:
                    a=x1;converged=True;break
            else:
                streak=0
        if accelerate and len(count):
            x2=step(x1);r=x1-a;v=x2-2*x1+a
            rn=np.linalg.norm(r);vn=np.linalg.norm(v)
            if rn>0 and vn>0:
                step_length=min(1000.,max(1.,rn/vn));base=objective(x1);accepted=False
                for _ in range(5):
                    xs=np.maximum(a+2*step_length*r+step_length**2*v,1e-300);xs*=N/xs.sum()
                    x3=step(xs)
                    if objective(x3)>=base-1e-10:
                        x1=x3;accepted=True;break
                    step_length=(step_length+1)/2
        a=x1
    ll=data.evaluate(a,count,single,False,threads)[1]
    audit=data.audit(a,count,single,threads)
    audit['worst_raw_mass_error_during_fit']=worst_raw_error
    audit['e_step_evaluations']=e_step_evaluations
    if not audit['passed']:raise FloatingPointError('Independent final E-step allocation audit failed.')
    return Fit(a,it,converged,ll,ll+penalty(a),time.perf_counter()-t0,change,audit)

def bootstrap(data,main,n=20,seed=2026,workers=1,threads=1,**fit_kw):
    """Generate each draw inside its worker; share immutable EC arrays."""
    if n<2:raise ValueError('At least two inferential replicates are required.')
    base=np.r_[data.single,data.count];p=base/base.sum();nfrag=int(round(base.sum()))
    kw=dict(tol=1e-3,l1_tol=1e-4,bg_tol=1e-5,ll_tol=1e-8,max_iter=500,streak_required=2,
            convergence_mode='identifiability_aware',anchored_mask=(data.single[:data.n-1]>0))
    kw.update(fit_kw)
    def one(i):
        rng=np.random.default_rng(np.random.SeedSequence([seed,i]))
        draw=rng.multinomial(nfrag,p).astype(float)
        res=fit(data,initial=main.counts,count=draw[data.n:],single=draw[:data.n],threads=threads,**kw)
        print(f"[boot {i+1}/{n}] iters={res.iterations}, converged={res.converged}, time={res.seconds:.2f}s, max_rel_change={res.max_relative_change:.3e}",flush=True)
        return res
    if workers>1:
        with ThreadPoolExecutor(max_workers=workers) as pool:out=list(pool.map(one,range(n)))
    else:out=[one(i) for i in range(n)]
    estimates=np.stack([x.counts for x in out])
    return estimates,[{'iterations':x.iterations,'converged':x.converged,'loglik':x.loglik,'seconds':x.seconds,'max_relative_change':x.max_relative_change,'allocation_audit':x.allocation_audit} for x in out]