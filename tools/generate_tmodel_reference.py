#!/usr/bin/env python3
"""Deterministic Student-t regression reference cases (statsmodels 0.14.6/SciPy).

The mathematical likelihood/score is evaluated independently using scipy.stats
and scipy.special. A small sample also checks Python's TLinearModel likelihood.
"""
from __future__ import annotations
import contextlib
import io
from pathlib import Path
import numpy as np
from scipy import optimize, special, stats
from scipy.optimize._numdiff import approx_derivative
from statsmodels.miscmodels.tmodel import TLinearModel

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test'/'fixtures'/'tmodel_reference.dat'
RNG=np.random.default_rng(20261123)


def model(y,x,params,fix_df=None):
    k=x.shape[1]
    nu=fix_df if fix_df is not None else params[k]
    s=params[-1]
    r=y-x@params[:k]
    q=(r/s)**2
    den=nu+q
    ll=np.sum(stats.t.logpdf(r/s,nu))-len(y)*np.log(s)
    gb=x.T@((nu+1)*r/(s*s*den))
    gs=np.sum((-1+(nu+1)*q/den)/s)
    if fix_df is None:
        gv=.5*np.sum(special.digamma((nu+1)/2)-special.digamma(nu/2)-1/nu
                       -np.log1p(q/nu)+(nu+1)*q/(nu*den))
        return float(ll),np.r_[gb,gv,gs]
    return float(ll),np.r_[gb,gs]


def optimize_case(y,x,fix_df):
    k=x.shape[1]
    beta=np.linalg.lstsq(x,y,rcond=None)[0]
    s=np.sqrt(max(np.sum((y-x@beta)**2)/(len(y)-k),1e-6))
    starts=[]
    if fix_df is None:
        for nu0 in (5.,2.,12.):
            starts.append(np.r_[beta,np.log(nu0),np.log(s)])
        bounds=[(None,None)]*k+[(np.log(.05),np.log(500)),(-18,18)]
    else:
        starts=[np.r_[beta,np.log(s)]]
        bounds=[(None,None)]*k+[(-18,18)]
    best=None
    for start in starts:
        def func(z):
            p=z.copy()
            if fix_df is None:
                p[k]=np.exp(p[k])
            p[-1]=np.exp(p[-1])
            f,g=model(y,x,p,fix_df)
            if fix_df is None:
                g[k]*=p[k]
            g[-1]*=p[-1]
            return -f,-g
        res=optimize.minimize(func,start,method='L-BFGS-B',jac=True,bounds=bounds,
                              options={'maxiter':1300,'ftol':1e-14,'gtol':1e-9,'maxls':50})
        if best is None or res.fun<best.fun:
            best=res
    p=best.x.copy()
    if fix_df is None:
        p[k]=np.exp(p[k])
    p[-1]=np.exp(p[-1])
    ll,score=model(y,x,p,fix_df)
    if np.max(np.abs(score))>1e-4:
        return None
    if fix_df is None and not(.4<p[k]<120.):
        return None
    hess=-approx_derivative(lambda pp:model(y,x,pp,fix_df)[1],p,method='3-point',abs_step=1e-5)
    hess=(hess+hess.T)/2
    try:
        if np.linalg.eigvalsh(hess)[0]<1e-5:
            return None
        cov=np.linalg.inv(hess)
    except np.linalg.LinAlgError:
        return None
    return p,ll,hess,cov


def write_vec(f,a):
    f.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel())+'\n')


def generate():
    items=[]
    checked=0
    for trial_i in range(600):
        mode=trial_i%2
        k=2+(trial_i%3==0)
        n=48+(trial_i*13)%68
        x=np.ones((n,k))
        x[:,1:]=RNG.normal(size=(n,k-1))
        beta=RNG.normal(size=k)*.4
        nu=2.0+RNG.random()*5.0
        s=.55+RNG.random()*.75
        y=x@beta+s*RNG.standard_t(nu,size=n)
        fixed_df=nu if mode==1 else None
        fitted=optimize_case(y,x,fixed_df)
        if fitted is None:continue
        p,ll,hess,cov=fitted
        if mode==0 and p[k]>85:continue
        if mode==0:
            trial=p+np.r_[RNG.normal(size=k)*.045,np.log(1.16),.08]
            trial[k]=p[k]*1.16
            trial[-1]=p[-1]*1.08
        else:
            trial=p+np.r_[RNG.normal(size=k)*.045,.08]
            trial[-1]=p[-1]*1.08
        trial_ll,trial_score=model(y,x,trial,fixed_df)
        info=-approx_derivative(lambda pp:model(y,x,pp,fixed_df)[1],trial,
                                 method='3-point',abs_step=2e-5)
        info=(info+info.T)/2
        if not np.isfinite(info).all():continue
        if checked<14:
            with contextlib.redirect_stdout(io.StringIO()):
                py_model=TLinearModel(y,x,**({'fix_df':fixed_df} if fixed_df is not None else {}))
            sm_ll=py_model.loglike(trial)
            if not np.isclose(sm_ll,trial_ll,rtol=1e-12,atol=1e-10):
                raise RuntimeError(f'TLinearModel likelihood mismatch {sm_ll} / {trial_ll}')
            checked+=1
        bse=np.sqrt(np.diag(cov))
        items.append((mode,n,k,nu,y,x,trial,trial_ll,trial_score,info,p,bse,cov,ll))
        if len(items)>=60:
            break
    if len(items)!=60:raise RuntimeError(f'Only {len(items)} qualified fits')
    OUT.parent.mkdir(parents=True,exist_ok=True)
    with OUT.open('w') as f:
        f.write(str(len(items))+'\n')
        for mode,n,k,nu,y,x,trial,trial_ll,trial_score,info,p,bse,cov,ll in items:
            f.write(f'{n} {k} {mode} {nu:.17e}\n')
            write_vec(f,y)
            for row in x:write_vec(f,row)
            write_vec(f,trial)
            write_vec(f,[trial_ll])
            write_vec(f,trial_score)
            for row in info:write_vec(f,row)
            write_vec(f,p)
            write_vec(f,bse)
            for row in cov:write_vec(f,row)
            write_vec(f,[ll,-2*ll+2*len(p),-2*ll+np.log(n)*len(p)])
            write_vec(f,x@p[:k])
            vv=nu if mode==1 else p[k]
            write_vec(f,(vv+1)/(vv+((y-x@p[:k])/p[-1])**2))
    print(f'Wrote {OUT}: {len(items)} cases, {checked} Python TLinearModel likelihood crosschecks')


if __name__=='__main__':generate()
