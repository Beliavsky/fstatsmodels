#!/usr/bin/env python3
"""Cox elastic-net references: statsmodels 0.14.6 and independent split-variable optimization."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize
from statsmodels.duration.hazard_regression import PHReg
ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(41215)

def independent_fit(model, alpha, rho, n):
    p = len(alpha)
    l1, l2 = alpha*rho, alpha*(1-rho)
    def fg(uv):
        u, v = uv[:p], uv[p:]
        b = u-v
        f = -model.loglike(b)/n + np.dot(l1,u+v)+0.5*np.dot(l2,b*b)
        g = -model.score(b)/n+l2*b
        return f, np.r_[g+l1, -g+l1]
    opt = minimize(fg, np.zeros(2*p), jac=True, bounds=[(0,None)]*(2*p),
                   method='SLSQP', options={'ftol': 1e-13, 'maxiter': 1000})
    assert opt.success, opt.message
    b = opt.x[:p]-opt.x[p:]
    b[np.abs(b)<1e-7]=0
    active = np.flatnonzero(b)
    for _ in range(20):
        if len(active)==0: break
        g = -model.score(b)/n+l2*b+l1*np.sign(b)
        if max(abs(g[active]))<1e-13: break
        h = -model.hessian(b)/n+np.diag(l2)
        b[active] -= np.linalg.solve(h[np.ix_(active,active)],g[active])
    g = -model.score(b)/n+l2*b
    kkt = np.where(b==0, np.maximum(abs(g)-l1,0), abs(g+l1*np.sign(b)))
    assert max(kkt)<1e-8, (max(kkt), b, alpha, rho)
    return b

def baseline(t,event,x,entry,strata,off,b):
    eta = x@b+off
    times, groups, hazards = [], [], []
    for group in np.unique(strata[event==1]):
        h=0.
        for ti in np.unique(t[(event==1)&(strata==group)]):
            risk=(entry<ti)&(t>=ti)&(strata==group)
            d=np.sum((event==1)&(t==ti)&(strata==group))
            h += d/np.exp(eta[risk]).sum()
            times.append(ti); groups.append(group); hazards.append(h)
    return np.array(times),np.array(groups),np.array(hazards)

def write(f,a):
    a=np.asarray(a)
    if a.ndim<2: a=a.reshape(1,-1)
    np.savetxt(f,a,fmt='%.17g')

rows=[]; n_up=0; n_ind=0; maxdiff=0.; upstream_kkt=0.
for case in range(48):
    wide = case>=42
    correlated = case>=36
    n=26+(case*11)%35 if not wide else 18+case%5
    p=3+case%4 if not wide else n+3
    x=rng.normal(size=(n,p))
    if correlated:
        x[:,1]=0.94*x[:,0]+0.25*x[:,1]
        if p>3: x[:,3]=0.8*x[:,2]+0.45*x[:,3]
    beta=np.zeros(p); beta[:3]=[0.7,-0.45,0.35]
    entry=rng.uniform(0,0.45,n) if case%3==1 else np.zeros(n)
    off=rng.normal(0,.25,n) if case%4 in (1,3) else np.zeros(n)
    strata=rng.choice([-2,4],n) if case%4>=2 else np.ones(n,dtype=int)
    failure=entry+rng.exponential(np.exp(-x@beta-off))
    censor=entry+rng.uniform(.3,2.6,n)
    t=np.minimum(failure,censor)+.05
    event=(failure<=censor).astype(int)
    ties='efron' if case%2 else 'breslow'
    if case%3!=0: t=np.ceil(t*5)/5
    rho=[0.,.35,1.][case%3]
    alpha=np.full(p,[.08,.15,.10,.24][case%4])
    vector=case%2==1 or wide
    if vector:
        alpha*=np.linspace(.65,1.35,p)
        if not wide and case%5==1: alpha[0]=0
    if case in (12,24): alpha[:]=0
    if case in (15,27): alpha[:]=5; rho=1.
    refit=(case%4==3 or case in (12,15,24,27)) and not wide and np.sum(event)>p
    start=rng.normal(0,.15,p) if case%5==0 else np.zeros(p)
    model=PHReg(t,x,status=event,entry=entry,strata=strata,offset=off,ties=ties)
    b=independent_fit(model,alpha,rho,n)
    upstream=0
    if case<36:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            fit=model.fit_regularized(alpha=alpha if vector else float(alpha[0]),L1_wt=rho,
                        start_params=start.copy(),maxiter=400,cnvrg_tol=1e-11,zero_tol=1e-10)
        diff=np.max(np.abs(fit.params-b))
        g=-model.score(fit.params)/n+alpha*(1-rho)*fit.params
        kkt=np.max(np.where(fit.params==0,np.maximum(abs(g)-alpha*rho,0),abs(g+alpha*rho*np.sign(fit.params))))
        upstream_kkt=max(upstream_kkt,kkt)
        if diff<3e-7 and kkt<1e-7:
            upstream=1; n_up+=1; maxdiff=max(maxdiff,diff); b=fit.params.copy()
        else:
            print(f'Case {case}: upstream differs by {diff:.3g}, KKT {kkt:.3g}; independent optimum used')
    if not upstream: n_ind+=1
    active=np.flatnonzero(b)
    out=b.copy(); cov=np.zeros((p,p))
    if refit and len(active):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            mod=PHReg(t,x[:,active],status=event,entry=entry,strata=strata,offset=off,ties=ties)
            fit=mod.fit(disp=False,tol=1e-11,maxiter=300)
        out[active]=fit.params
        cov[np.ix_(active,active)]=fit.cov_params()
        assert np.max(abs(mod.score(fit.params)))<1e-6
    bt,bg,bh=baseline(t,event,x,entry,strata,off,out)
    ll=model.loglike(b)
    obj=-ll/n+np.dot(alpha,rho*abs(b)+.5*(1-rho)*b*b)
    rows.append((n,p,int(ties=='efron'),int(vector),int(refit),upstream,t,event,entry,strata,off,x,
                alpha,rho,start,b,out,cov,bt,bg,bh,ll,obj,model.loglike(out)))
    print(f'Case {case+1:2d}/48: p={p:2d} selected={len(active):2d} refit={int(refit)} upstream={upstream}',flush=True)
path=ROOT/'test/fixtures/phreg_regularized_reference.dat'
with path.open('w') as f:
    f.write(f'{len(rows)}\n')
    for n,p,efron,vector,refit,upstream,t,e,entry,strata,off,x,a,rho,start,b,out,cov,bt,bg,bh,ll,obj,final_ll in rows:
        write(f,[n,p,efron,vector,refit,upstream,len(bt)])
        write(f,np.column_stack([t,e,entry,strata,off,x]))
        for arr in (a,rho,start,b,out,cov,np.column_stack([bt,bg,bh]),[ll,obj,final_ll]): write(f,arr)
print(f'{n_up} direct statsmodels, {n_ind} independent; max confirmed upstream coefficient difference {maxdiff:.3g}; max upstream KKT {upstream_kkt:.3g}')
