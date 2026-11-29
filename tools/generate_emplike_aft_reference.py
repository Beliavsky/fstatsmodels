#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Generate AFT references using direct constrained probability optimization."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, brentq
from scipy.stats import chi2
from statsmodels.emplike.aft_el import emplikeAFT
ROOT=Path(__file__).resolve().parents[1]
RNG=np.random.default_rng(238)


def setup(y,x,e):
    order=np.lexsort((-e,y)); eff=e.copy(); eff[order[-1]]=1
    rows=order[eff[order]==1]; m=len(rows); n=len(y)
    censor=order[eff[order]==0]
    tails=np.array([np.count_nonzero(eff[order[:np.where(order==c)[0][0]]]) for c in censor],int)
    a=(np.arange(m)[None,:]>=tails[:,None]).astype(float)
    km=np.empty(m); mass=1.; j=0
    for i,r in enumerate(order):
        if eff[r]:
            km[j]=mass/(n-i); mass-=km[j]; j+=1
    km/=km.sum(); xx=x[rows]; yy=y[rows]
    beta=np.linalg.lstsq(xx*np.sqrt(km[:,None]),yy*np.sqrt(km),rcond=None)[0]
    return rows,eff,a,km,beta,xx,yy


def direct(y,x,e,idx,null):
    rows,eff,a,km,beta,xx,yy=setup(y,x,e); m=len(rows); p=x.shape[1]
    free=np.setdiff1d(np.arange(p),idx); nf=len(free)
    base=beta.copy(); base[idx]=null
    # q=m*w. Nonlinear equality only when nuisance coefficients are present.
    def unpack(v):
        q=v[:m]; par=base.copy(); par[free]=v[m:]; return q,par
    def fun(v):
        q,_=unpack(v); return -np.log(q).sum()-np.log(a@q).sum()
    def grad(v):
        q,_=unpack(v); return np.r_[-1/q-a.T@(1/(a@q)),np.zeros(nf)]
    def cons(v):
        q,par=unpack(v); return np.r_[q.sum()-m,xx.T@(q*(yy-xx@par))]
    def jac(v):
        q,par=unpack(v); g=xx*(yy-xx@par)[:,None]
        return np.block([[np.ones((1,m)),np.zeros((1,nf))], [g.T,-xx.T@(q[:,None]*xx[:,free])]])
    starts=[np.r_[m*km,base[free]],np.r_[np.ones(m),base[free]]]
    opts=[]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for start in starts:
            r=minimize(fun,start,jac=grad,constraints={'type':'eq','fun':cons,'jac':jac},
                       bounds=[(1e-10,None)]*m+[(None,None)]*nf, method='SLSQP',
                       options={'ftol':2e-12,'maxiter':500})
            if np.max(np.abs(cons(r.x)))<2e-7 and np.all(r.x[:m]>0):opts.append(r)
    if not opts: raise ValueError('unresolved reference')
    r=min(opts,key=lambda s:s.fun)
    # Independently refine the primal KKT equations with analytic constraints.
    lag=np.linalg.lstsq(jac(r.x).T,-grad(r.x),rcond=None)[0]
    def kkt(v):
        z=v[:m+nf]; l=v[m+nf:]
        return np.r_[grad(z)+jac(z).T@l,cons(z)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        rr=root(kkt,np.r_[r.x,lag],tol=2e-10)
    z=rr.x[:m+nf]
    if np.min(z[:m])<=0 or np.max(np.abs(kkt(rr.x)))>2e-7: raise ValueError('KKT refinement failed')
    q,par=unpack(z); w=q/m
    ll=lambda t: np.log(t).sum()+np.log(a@t).sum()
    lr=max(0.,2*(ll(km)-ll(w)))
    weights=np.zeros(len(y)); weights[rows]=w
    kw=np.zeros(len(y)); kw[rows]=km
    return beta,kw,par,weights,lr,chi2.sf(lr,len(idx)),eff,ll(km),ll(w)


def main():
    cases=[]; direct_fit=0; direct_test=0; maxdiff=0.; ci_cases=[]
    for i in range(32):
        n=24+i%9; p=1+i%3
        x=RNG.normal(size=(n,p)); x[:,0]=1. if i%5 else RNG.uniform(.5,1.5,n)
        y=x@np.linspace(.9,.3,p)+RNG.normal(0,.65,n)
        if i%4==0: e=np.ones(n,dtype=int)
        else: e=(RNG.uniform(size=n)>.15-(i%3)*.03).astype(int)
        if i%6==0: y=np.round(y,1)
        if i%5==0: e[np.argmax(y)]=0
        else: e[np.argmax(y)]=1
        rows,eff,a,km,beta,xx,yy=setup(y,x,e)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            upstream=emplikeAFT(y,x,e).fit(); pybeta=upstream.params()
        if np.allclose(pybeta,beta,rtol=1e-9,atol=1e-10):direct_fit+=1
        for mode in (0,1):
            idx=np.arange(p) if mode==0 else np.array([i%p])
            # Non-null restrictions of moderate size, both full and partial.
            null=beta[idx]+RNG.uniform(-.12,.12,len(idx))
            try: ref=direct(y,x,e,idx,null)
            except ValueError as err: print('skip',i,mode,err);continue
            cases.append((y,x,e,idx,null,ref))
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    lr,prob=upstream.test_beta(null.tolist(),idx.tolist(),ftol=1e-10,maxiter=300)
                diff=abs(lr-ref[4])/max(1,abs(ref[4]))
                if np.isfinite(diff) and diff<2e-5: direct_test+=1; maxdiff=max(maxdiff,diff)
            except Exception: pass
        if i in (1,4,9,13):
            j=p-1; alpha=.1 if i%2 else .05; cut=chi2.isf(alpha,1); bounds=[]; endpoints=[]
            try:
                for sign in (-1,1):
                    centre=beta[j]; edge=centre; lr=0.; step=.05
                    while lr<cut:
                        edge=centre+sign*step; lr=direct(y,x,e,[j],[edge])[4]; step*=1.3
                        if step>5.: raise ValueError('cannot bracket')
                    endpoint=brentq(lambda b:direct(y,x,e,[j],[b])[4]-cut,min(centre,edge),max(centre,edge),xtol=2e-10)
                    bounds.append(edge); endpoints.append(endpoint)
                ci_cases.append((y,x,e,j,alpha,bounds,endpoints))
            except ValueError as err: print('skip CI',i,err)
    print(f'{len(cases)} LR cases, {len(ci_cases)} CIs; {direct_fit}/32 direct statsmodels fits; {direct_test} LR comparisons, max scaled difference {maxdiff:.4g}')
    out=ROOT/'test/fixtures/emplike_aft_reference.dat'
    def line(f,v):f.write(' '.join(f'{float(z):.17g}' for z in np.ravel(v))+'\n')
    with out.open('w') as f:
        f.write(f'{len(cases)} {len(ci_cases)}\n')
        for y,x,e,idx,null,ref in cases:
            beta,kw,par,w,lr,pv,eff,ll0,ll=ref
            f.write(f'{len(y)} {x.shape[1]} {len(idx)}\n');line(f,y);line(f,x.T);line(f,e)
            line(f,idx+1);line(f,null);line(f,beta);line(f,kw);line(f,par);line(f,w);line(f,eff);line(f,[lr,pv,ll0,ll])
        for y,x,e,j,alpha,bounds,endpoints in ci_cases:
            f.write(f'{len(y)} {x.shape[1]} {j+1}\n');line(f,y);line(f,x.T);line(f,e)
            line(f,[alpha,*bounds,*endpoints])

if __name__=='__main__': main()
