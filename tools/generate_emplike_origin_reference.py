#!/usr/bin/env python3
"""Independent primal EL reference (SciPy SLSQP); optional statsmodels comparisons.

Optimize probabilities and free slopes jointly, rather than the Fortran dual/profile.
Requires NumPy, SciPy, statsmodels. Does not run as part of FPM tests.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import chi2
from statsmodels.emplike.originregress import ELOriginRegress

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(2392026)

def primal(y, x, idx=(), null=(), stochastic=True, initial=None, endpoint=None, cutoff=None):
    n,p=x.shape
    sx=np.max(np.abs(x),axis=0); sy=max(np.max(np.abs(y)),1e-100)
    xs=x/sx; ys=y/sy; design=np.column_stack([np.ones(n),xs])
    idx=np.asarray(idx,dtype=int); free=np.setdiff1d(np.arange(p),idx)
    fixed=np.zeros(p); fixed[idx]=np.asarray(null)*sx[idx]/sy
    extra=np.empty((n,0))
    if not stochastic:
        raw=np.column_stack([xs-xs.mean(axis=0),xs**2-(xs**2).mean(axis=0)])
        u,s,_=np.linalg.svd(raw,full_matrices=False)
        extra=u[:,s>1e-11*s[0]]*np.sqrt(n)
    def unpack(z):
        b=fixed.copy(); b[free]=z[n:]; return z[:n],b
    def lr(z): return -2*np.log(z[:n]).sum()
    def lrjac(z): return np.r_[-2/z[:n],np.zeros(len(free))]
    def eq(z):
        w,b=unpack(z); g=design*(ys-xs@b)[:,None]
        return np.r_[w.mean()-1,g.T@w/n,extra.T@w/n]
    def jac(z):
        w,b=unpack(z); g=design*(ys-xs@b)[:,None]
        return np.block([[np.full((1,n),1/n),np.zeros((1,len(free)))],
                         [g.T/n,-(design.T*w)@xs[:,free]/n],
                         [extra.T/n,np.zeros((extra.shape[1],len(free)))]])
    if endpoint is None:
        obj=lr; grad=lrjac
    else:
        k,sign=endpoint; k=n+np.where(free==k)[0][0]
        def obj(z): return sign*z[k]
        def grad(z):
            out=np.zeros_like(z);out[k]=sign;return out
    constraints=[dict(type='eq',fun=eq,jac=jac)]
    if cutoff is not None:
        constraints.append(dict(type='ineq',fun=lambda z:cutoff-lr(z),jac=lambda z:-lrjac(z)))
    init=np.linalg.lstsq(xs[:,free],ys-xs@fixed,rcond=None)[0]
    starts=[np.r_[np.ones(n),init]]
    if initial is not None:
        b,w=initial; starts.insert(0,np.r_[w*n,b[free]*sx[free]/sy])
    good=[]
    for start in starts:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sol=minimize(obj,start,jac=grad,constraints=constraints,method='SLSQP',
                         bounds=[(1e-10,None)]*n+[(None,None)]*len(free),
                         options={'ftol':2e-12,'maxiter':600})
        # Verify first-order stationarity, including an active LR bound. SLSQP
        # occasionally reports line-search status 8 at a numerically resolved endpoint.
        a=jac(sol.x).T
        if cutoff is not None: a=np.column_stack([a,lrjac(sol.x)])
        mult=np.linalg.lstsq(a,-grad(sol.x),rcond=None)[0]
        kkt=np.max(np.abs(a@mult+grad(sol.x)))
        if (np.max(np.abs(eq(sol.x)))<3e-9 and kkt<2e-5 and
            (cutoff is None or (abs(lr(sol.x)-cutoff)<1e-7 and mult[-1]>=-1e-8))):
            good.append(sol)
        elif not sol.success:
            print('unresolved candidate',sol.message,'eq',np.max(np.abs(eq(sol.x))), 'kkt',kkt,
                  'lr',lr(sol.x),'cutoff',cutoff,flush=True)
    if not good: raise RuntimeError('Independent optimization unresolved')
    sol=min(good,key=lambda s:s.fun); w,b=unpack(sol.x)
    return b*sy/sx,w/n,lr(sol.x)

def line(f,v):
    f.write(' '.join(f'{a:.17g}' for a in np.ravel(v))+'\n')

# Each fixture: mode, dimensions, stochastic/compat, restrictions, alpha; data;
# baseline params/weights/LR; restricted params/weights/absolute LR/test LR/p;
# for CI mode: endpoints, endpoint weights, cutoff.
counts={'fit':0,'test':0,'ci':0,'python_fit':0,'python_test':0,'python_ci':0}
with (ROOT/'test/fixtures/emplike_origin_reference.dat').open('w') as f:
    for case in range(18):
        p=1+case%3;n=32+case%5*4
        x=RNG.normal(size=(n,p))+.45
        if case==15: x[:,0]=np.tile([0.,1.],n//2) # redundant fixed-exog first/second moments
        y=x@np.linspace(.6,-.4,p)+.15+RNG.normal(scale=.8,size=n)
        if case%6==5: x=x*np.geomspace(.01,30,p);y*=4
        for stochastic in [True,False]:
            base=primal(y,x,stochastic=stochastic)
            b,w,lr=base
            # Fixed-regressor baseline differs from the upstream stochastic baseline.
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore'); sm=ELOriginRegress(y,x).fit()
                if stochastic and np.allclose(sm.params[1:],b,rtol=1e-4,atol=2e-5) and abs(sm.llr-lr)<3e-5:
                    counts['python_fit']+=1
            except Exception: sm=None
            def write(mode,idx,vals,compat=False,alpha=.05,ref=None,ci=None):
                baseline=primal(y,x,stochastic=True) if compat and not stochastic else base
                bb,bw,bl=baseline
                f.write(f'{mode} {n} {p} {int(stochastic)} {int(compat)} {len(idx)} {alpha:.17g}\n')
                line(f,np.asarray(idx)+2 if len(idx) else [0]);line(f,vals if len(idx) else [0.])
                for row in np.column_stack([y,x]): line(f,row)
                line(f,np.r_[0.,bb]);line(f,bw);line(f,[bl])
                if mode==2:
                    lb,lw,ub,uw,cut=ci;line(f,[lb,ub,cut]);line(f,lw);line(f,uw)
                elif mode==1:
                    b2,w2,l2=ref;df=p if compat else len(idx);stat=max(0,l2-bl)
                    line(f,np.r_[0.,b2]);line(f,w2);line(f,[l2,stat,chi2.sf(stat,df),df])
            write(0,[],[]);counts['fit']+=1
            idx=np.array([case%p]); vals=b[idx]+.18*np.std(y)/np.std(x[:,idx],axis=0)
            # All slopes fixed on alternate cases, with small feasible deviations.
            if case%3==2: idx=np.arange(p);vals=b+.11*np.std(y)/np.std(x,axis=0)
            ref=primal(y,x,idx,vals,stochastic,initial=(b,w))
            write(1,idx,vals,ref=ref);counts['test']+=1
            if case%4==0:
                write(1,idx,vals,compat=True,ref=ref);counts['test']+=1
            if sm is not None and case!=15:
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        s,pv=sm.el_test(vals,idx+1,stochastic_exog=stochastic)
                    if abs(s-(ref[2]-sm.llr))<4e-5 and abs(pv-chi2.sf(max(0,ref[2]-sm.llr),p))<4e-5:
                        counts['python_test']+=1
                except Exception: pass
            if case in (0,1,2,6,7,8):
                k=case%p;alpha=.1 if case%2 else .05;cut=chi2.ppf(1-alpha,1)
                def bound(sign):
                    def value(t):
                        return primal(y,x,[k],[t],stochastic,initial=(b,w))[2]-lr-cut
                    inside=b[k]; step=.12*np.std(y)/np.std(x[:,k]); outside=inside+sign*step
                    for _ in range(50):
                        try: v=value(outside)
                        except RuntimeError:
                            outside=(inside+outside)/2
                            continue
                        if v>=0: break
                        inside=outside;step*=1.5;outside+=sign*step
                    else: raise RuntimeError('Reference CI not bracketed')
                    root=brentq(value,*sorted([inside,outside]),xtol=1e-12)
                    return primal(y,x,[k],[root],stochastic,initial=(b,w))
                l=bound(-1);u=bound(1)
                write(2,[k],[0.],alpha=alpha,ci=(l[0][k],l[1],u[0][k],u[1],cut));counts['ci']+=1
                if stochastic and sm is not None:
                    try:
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore')
                            lo,hi=sm.conf_int_el(k+1,lower_bound=l[0][k]-.1*abs(b[k])-.02,
                                                 upper_bound=u[0][k]+.1*abs(b[k])+.02,sig=alpha)
                        if np.allclose([lo,hi],[l[0][k],u[0][k]],rtol=1e-4,atol=2e-5): counts['python_ci']+=1
                    except Exception: pass
        print(case+1,counts,flush=True)
print(counts)
