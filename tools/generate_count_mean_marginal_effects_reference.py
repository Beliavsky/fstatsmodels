#!/usr/bin/env python3
"""Count mean contrasts, independent complex-step Jacobians, statsmodels cross-checks."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from scipy.stats import norm
ROOT=Path(__file__).resolve().parents[1]
AT=['overall','mean','median','zero','all']; METHODS=['dydx','eydx','dyex','eyex']

def line(f,a): f.write(' '.join(f'{v:.17g}' for v in np.asarray(a).ravel(order='F'))+'\n')

def effects(beta,design,fixed,cols,kinds,method):
    logy=method[:2]=='ey'; logx=method[2:]=='ex'
    def pred(z):
        eta=z@beta+fixed
        return eta if logy else np.exp(eta)
    e=(np.ones(len(design)) if logy else np.exp(design@beta+fixed))[:,None]*beta[cols]
    if logx: e*=design[:,cols]
    for j,(h,kind) in enumerate(zip(cols,kinds)):
        if not kind: continue
        a=design.copy(); b=design.copy()
        if kind==1: a[:,h]=0; b[:,h]=1; step=1
        else: a[:,h]-=1; b[:,h]+=1; step=.5
        e[:,j]=step*(pred(b)-pred(a))
    return e

def main():
    rng=np.random.default_rng(8258); total=direct=different=errors=0
    with (ROOT/'test/fixtures/count_mean_marginal_effects_reference.dat').open('w') as f:
        f.write('10\n')
        for ds in range(10):
            model=ds%5+1 # Poisson, legacy NB2, NB1, NB2, fixed NB2 GLM
            n=360+ds*9; added=ds%3==0; intercept=ds%3!=2
            x=np.column_stack([rng.normal(size=n),rng.integers(0,2,n),rng.integers(0,5,n),rng.uniform(.2,3,n)])
            if intercept: x=np.column_stack([np.ones(n),x])
            k=x.shape[1]; beta=rng.normal(0,.18,k)
            if intercept: beta[0]=.7
            off=np.zeros(n); expo=np.ones(n)
            if ds>=5 and model!=2:
                off=rng.normal(0,.18,n); expo=rng.uniform(.6,2.1,n)
            fixed=off+np.log(expo); mu=np.exp(x@beta+fixed); a=.65
            power=1 if model==3 else 2
            if model==1: y=rng.poisson(mu)
            else:
                shape=mu**(2-power)/a; y=rng.negative_binomial(shape,shape/(shape+mu))
            kwargs={} if np.all(fixed==0) else dict(offset=off,exposure=expo)
            if model==1: fit=sm.Poisson(y,x,**kwargs).fit(disp=False,tol=1e-12)
            elif model==2:
                fit=sm.NegativeBinomial(y,x,loglike_method='nb2').fit(start_params=np.r_[beta,a],method='newton',maxiter=200,tol=1e-12,disp=False)
            elif model in (3,4):
                fit=sm.NegativeBinomialP(y,x,p=power,**kwargs).fit(start_params=np.r_[beta,a],method='newton',maxiter=200,tol=1e-12,disp=False)
            else:
                fit=sm.GLM(y,x,family=sm.families.NegativeBinomial(alpha=a),**kwargs).fit(tol=1e-12,maxiter=300)
            if model!=5:
                assert fit.mle_retvals['converged'],(ds,fit.mle_retvals)
                assert np.max(abs(fit.model.score(fit.params)))/n<1e-8
            else: assert fit.converged
            params=np.asarray(fit.params); vc=np.asarray(fit.cov_params()); m=len(params)
            assert np.all(np.linalg.eigvalsh(vc)>0), (ds,vc)
            cases=[(at,method,False,False,.05,None,None,None) for at in AT for method in METHODS]
            cases += [(at,method,d,c,.1,None,None,None) for at in ['overall','mean','all'] for method in ['dydx','eydx'] for d,c in [(True,False),(False,True),(True,True)]]
            new=x[[0,n//2,-1]].copy(); new[:,int(intercept)]=[-.8,.4,1.1]
            # Legacy NB2 cannot fit offsets but the standalone engine can evaluate them.
            no=np.array([-.25,.5,1.0]); nex=np.array([1.5,.8,.4]);
            if model==2: no=np.zeros(3); nex=np.ones(3)
            cases += [('overall','dydx',True,True,.01,new,no,nex),('all','eydx',True,True,.05,new,no,nex),('median','dyex',False,False,.05,new,no,nex)]
            f.write(f'{n} {k} {m} {model} {int(added)} {len(cases)} {a}\n')
            for i in range(n): line(f,[y[i],off[i],expo[i],*x[i]])
            line(f,params);line(f,vc)
            for at,method,dummy,count,alpha,new,no,nex in cases:
                cols=np.flatnonzero(np.ptp(x,axis=0)!=0); kinds=[]
                for h in cols:
                    z=x[:,h]; integer=np.all(z==np.rint(z)); binary=integer and z.min()==0 and z.max()==1
                    kinds.append(1 if dummy and binary else 2 if count and integer and z.min()>=0 and not binary else 0)
                design=x if new is None else new
                ff=fixed if new is None else no+np.log(nex)
                if at=='mean': design=design.mean(0,keepdims=True); ff=np.array([ff.mean()])
                if at=='median': design=np.median(design,axis=0,keepdims=True); ff=np.array([np.median(ff)])
                if at=='zero': design=x[:1].copy();design[:,cols]=0;ff=np.array([ff.mean()])
                def calc(b):
                    v=effects(b[:k],design,ff,cols,kinds,method)
                    return v if at=='all' else v.mean(0)
                eff=calc(params); refs=[eff]
                if at!='all':
                    jac=np.column_stack([calc(params.astype(complex)+1e-24j*v).imag/1e-24 for v in np.eye(m)])
                    cov=jac@vc@jac.T; se=np.sqrt(np.diag(cov)); z=np.divide(eff,se,out=np.full_like(eff,np.nan),where=se>0); pv=2*norm.sf(abs(z)); ci=norm.isf(alpha/2)*se
                    refs += [jac,cov,se,z,pv,eff-ci,eff+ci]
                f.write(f'{AT.index(at)+1} {METHODS.index(method)+1} {int(dummy)} {int(count)} {0 if new is None else len(new)} {len(cols)} {len(design)} {alpha:.17g}\n')
                line(f,cols+1);line(f,kinds)
                if new is not None: line(f,new);line(f,no);line(f,nex)
                for v in refs: line(f,v)
                total+=1
                if new is None and np.all(fixed==0):
                    try:
                        with warnings.catch_warnings():
                            warnings.simplefilter('ignore'); r=fit.get_margeff(at=at,method=method,dummy=dummy,count=count)
                        ok=np.allclose(r.margeff,eff,rtol=2e-8,atol=1e-10)
                        if at!='all': ok=ok and np.allclose(r.margeff_cov,cov,rtol=5e-6,atol=2e-9)
                        direct+=int(ok); different+=int(not ok)
                    except (ValueError,IndexError,TypeError,FloatingPointError,NotImplementedError,AttributeError): errors+=1
            print(ds+1,model,n,k,params,flush=True)
    print(f'{total} cases; {direct} direct matches; {different} differing; {errors} unavailable; 30 custom designs')
if __name__=='__main__': main()
