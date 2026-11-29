#!/usr/bin/env python3
"""Independent binary probability contrasts and complex-step Jacobians."""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import ndtr, log_ndtr
from scipy.stats import norm
import statsmodels.api as sm
ROOT=Path(__file__).resolve().parents[1]
AT=['overall','mean','median','zero','all']; METHODS=['dydx','eydx','dyex','eyex']
def values(beta,x,cols,kinds,method,link):
    def pred(z):
        t=z@beta
        if link=='logit':
            p=1/(1+np.exp(-t)); lp=-np.log(1+np.exp(-t)); f=p*(1-p)
        else:
            p=ndtr(t); lp=log_ndtr(t); f=np.exp(-t*t/2)/np.sqrt(2*np.pi)
        return p,lp,f
    p,lp,f=pred(x)
    logy=method[:2]=='ey'; logx=method[2:]=='ex'
    e=(f/p if logy else f)[:,None]*beta[cols][None,:]
    if logx: e*=x[:,cols]
    for j,(h,kind) in enumerate(zip(cols,kinds)):
        if not kind: continue
        a=x.copy(); b=x.copy()
        if kind==1: a[:,h]=0; b[:,h]=1; step=1
        else: a[:,h]-=1; b[:,h]+=1; step=.5
        e[:,j]=step*(pred(b)[int(logy)]-pred(a)[int(logy)])
    return e

def line(f,a): f.write(' '.join(f'{v:.17g}' for v in np.asarray(a).ravel(order='F'))+'\n')
def main():
    rng=np.random.default_rng(8253); total=direct=errors=differ=0
    with (ROOT/'test/fixtures/binary_marginal_effects_reference.dat').open('w') as f:
        f.write('12\n')
        for ds in range(12):
            link=['logit','probit'][ds%2]; n=160+ds*7; added=int(ds%3==0); intercept=ds%3!=2
            x=np.column_stack([rng.normal(size=n),rng.integers(0,2,n),rng.integers(0,5,n),rng.uniform(.2,3,n)])
            if intercept: x=np.column_stack([np.ones(n),x])
            k=x.shape[1]; b=rng.normal(0,.23,k); t=x@b
            p=1/(1+np.exp(-t)) if link=='logit' else ndtr(t)
            y=(rng.random(n)<p).astype(float)
            model=sm.Logit if link=='logit' else sm.Probit
            fit=model(y,x).fit(disp=False,tol=1e-12,maxiter=100)
            assert fit.mle_retvals['converged']
            cases=[(a,m,False,False,.05,None) for a in AT for m in METHODS]
            cases += [(a,m,d,c,.1,None) for a in ['overall','mean','all'] for m in ['dydx','eydx'] for d,c in [(True,False),(False,True),(True,True)]]
            new=x[[0,n//2,-1]].copy(); new[:,int(intercept)]=[-.8,.4,1.1]
            cases += [('overall','dydx',True,True,.01,new),('all','eydx',True,True,.05,new)]
            f.write(f'{n} {k} {ds%2+1} {added} {len(cases)}\n')
            for i in range(n): line(f,[y[i],*x[i]])
            line(f,fit.params);line(f,fit.cov_params())
            for at,method,dummy,count,alpha,new in cases:
                cols=np.flatnonzero(np.ptp(x,axis=0)!=0); kinds=[]
                for h in cols:
                    z=x[:,h]; integer=np.all(z==np.rint(z)); binary=integer and z.min()==0 and z.max()==1
                    kinds.append(1 if dummy and binary else 2 if count and integer and z.min()>=0 and not binary else 0)
                design=x if new is None else new
                if at=='mean': design=design.mean(0,keepdims=True)
                if at=='median': design=np.median(design,axis=0,keepdims=True)
                if at=='zero': design=x[:1].copy();design[:,cols]=0
                def calc(beta):
                    v=values(beta,design,cols,kinds,method,link)
                    return v if at=='all' else v.mean(0)
                eff=calc(fit.params); refs=[eff]
                if at!='all':
                    jac=np.column_stack([calc(fit.params.astype(complex)+1e-24j*v).imag/1e-24 for v in np.eye(k)])
                    cov=jac@fit.cov_params()@jac.T; se=np.sqrt(np.diag(cov)); z=np.divide(eff,se,out=np.full_like(eff,np.nan),where=se>0); pv=2*norm.sf(abs(z)); ci=norm.isf(alpha/2)*se
                    refs += [jac,cov,se,z,pv,eff-ci,eff+ci]
                f.write(f'{AT.index(at)+1} {METHODS.index(method)+1} {int(dummy)} {int(count)} {0 if new is None else len(new)} {len(cols)} {len(design)} {alpha:.17g}\n')
                line(f,cols+1);line(f,kinds)
                if new is not None: line(f,new)
                for v in refs: line(f,v)
                total+=1
                if new is None:
                    try:
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore'); r=fit.get_margeff(at=at,method=method,dummy=dummy,count=count)
                        ok=np.allclose(r.margeff,eff,rtol=2e-8,atol=1e-10)
                        if at!='all': ok=ok and np.allclose(r.margeff_cov,cov,rtol=5e-6,atol=2e-9)
                        direct+=int(ok); differ+=int(not ok)
                    except (ValueError,IndexError,TypeError,FloatingPointError): errors+=1
            print(ds+1,link,n,k,flush=True)
    print(f'{total} cases; {direct} direct matches; {differ} differing; {errors} errors; 24 custom designs')
if __name__=='__main__': main()
