#!/usr/bin/env python3
"""Independent full-stack GMM sandwich using complex-step Jacobians.

Also compares a subset directly with Python statsmodels TreatmentEffect results.
No analytic derivative from the Fortran implementation is used here.
"""
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import norm
from statsmodels.api import OLS, WLS, Logit
from statsmodels.treatment.treatment_effects import TreatmentEffect

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'test/fixtures/teffects_gmm_reference.dat'
METHODS = [(m,g) for m in ('ipw','ra','aipw','aipw_wls','ipw_ra')
           for g in ((-1,) if m in ('aipw','aipw_wls') else (-1,0,1))]


def reference(y,x,z,t,prob,beta,method,group):
    n,k=x.shape
    fit_prob = beta is not None and method != 'ra'
    models = method != 'ipw'
    target = np.ones(n) if group == -1 else (t == group).astype(float)
    def weights(p):
        tar = np.ones(n) if group == -1 else (p if group == 1 else 1-p)
        return (tar*(1-t)/(1-p),tar*t/p)
    def outcome_weights(p):
        if method == 'ipw_ra': return weights(p)
        if method == 'aipw_wls': return ((1-t)*p/(1-p)**2,t*(1-p)/p**2)
        return (1-t,t)
    pars=[]
    if models:
        b=[]
        for h,w in enumerate(outcome_weights(prob)):
            mask=t==h
            b.append(WLS(y[mask],x[mask],weights=w[mask]).fit().params)
        pars.extend(b)
    def means_and_moms(par):
        off=2+2*k*models
        p=1/(1+np.exp(-z@par[off:])) if fit_prob else prob
        if models:
            f=[x@par[2:2+k],x@par[2+k:2+2*k]]
            score=[x*(w*(y-v))[:,None] for w,v in zip(outcome_weights(p),f)]
        else: score=[]
        if method=='ipw':
            mm=[w*(y-par[h]) for h,w in enumerate(weights(p))]
        elif method in ('ra','ipw_ra'):
            mm=[target*(v-par[h]) for h,v in enumerate(f)]
        else:
            mm=[v+w*(y-v)-par[h] for h,(w,v) in enumerate(zip(((1-t)/(1-p),t/p),f))]
        if fit_prob: score.append(z*(t-p)[:,None])
        return np.column_stack(mm+score)
    if method=='ipw': mu=[np.average(y,weights=w) for w in weights(prob)]
    elif method in ('ra','ipw_ra'): mu=[np.average(x@b0,weights=target) for b0 in pars]
    else: mu=[np.mean(v+w*(y-v)) for w,v in zip(((1-t)/(1-prob),t/prob),[x@b0 for b0 in pars])]
    theta=np.concatenate([mu,*pars,*([beta] if fit_prob else [])])
    moms=means_and_moms(theta)
    assert np.max(np.abs(moms.mean(0))) < 1e-8*max(1,np.max(np.abs(y)))
    jac=np.empty((len(theta),len(theta)))
    for j in range(len(theta)):
        par=theta.astype(complex); par[j]+=1e-25j
        jac[:,j]=means_and_moms(par).mean(0).imag/1e-25
    infl=np.linalg.solve(jac,-moms.T).T
    infl-=infl.mean(0)
    v=np.column_stack([infl[:,1]-infl[:,0],infl[:,:2]])
    cov=v.T@v/n**2
    effect=np.array([mu[1]-mu[0],*mu])
    sd=np.sqrt(np.diag(cov))
    zz=effect/sd
    ci=effect[:,None]+sd[:,None]*norm.ppf([.025,.975])
    return effect,cov,sd,zz,2*norm.sf(abs(zz)),ci


def line(f,a):
    f.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel())+'\n')


def main():
    rng=np.random.default_rng(20261130)
    ncases=48; direct=0; err=0.; err_cov=0.
    DEST.parent.mkdir(parents=True,exist_ok=True)
    with DEST.open('w') as f:
        f.write(f'{ncases}\n')
        for i in range(ncases):
            n=96+19*(i%7); k=3+i if i<3 else 1+i%4; q=6 if i<3 else 1+(i%7)
            x=np.column_stack([np.ones(n),rng.normal(size=(n,k-1))])
            z=np.column_stack([np.ones(n),rng.normal(size=(n,q-1))])
            for j in range(1,min(k,q)): z[:,j]=x[:,j]
            gamma=rng.normal(scale=.22,size=q); gamma[0]=-.3+.1*(i%6)
            known=expit(z@gamma)
            t=rng.binomial(1,known)
            y=x@rng.normal(size=k)+t*(1+x@rng.normal(scale=.2,size=k))
            y+=rng.normal(size=n)*(.5+known+t*.3)
            if i>=40: y*=10.**(i-43)
            logit=Logit(t,z).fit(disp=False)
            prob=logit.predict()
            f.write(f'{n} {k} {q}\n')
            for j in range(n): line(f,[y[j],t[j],*x[j],*z[j],known[j]])
            for fitted in (False,True):
                for m,g in METHODS:
                    res=reference(y,x,z,t,prob if fitted else known,logit.params if fitted else None,m,g)
                    for a in res: line(f,a)
                    if fitted and i<3 and prob.min()>.01 and prob.max()<.99:
                        te=TreatmentEffect(OLS(y,x),t,results_select=logit)
                        kw={} if m in ('aipw','aipw_wls') else {'effect_group':'all' if g==-1 else g}
                        rr=getattr(te,m)(**kw)
                        c=rr.results_gmm.cov_params()[:2,:2]
                        a=np.array([[1,0],[0,1],[1,1]])
                        cv=a@c@a.T
                        e=np.max(abs(rr.effect-res[0])/np.maximum(1,abs(res[0])))
                        ec=np.max(abs(cv-res[1])/np.maximum(1,abs(res[1])))
                        err=max(err,e); err_cov=max(err_cov,ec); direct+=1
                        assert e<1e-5 and ec<1e-5,(i,m,g,e,ec)
    print(f'{ncases} datasets, {ncases*2*len(METHODS)} inference configurations; '
          f'{direct} direct Python GMM comparisons, effect discrepancy {err:.3g}, covariance {err_cov:.3g}')

if __name__=='__main__': main()
