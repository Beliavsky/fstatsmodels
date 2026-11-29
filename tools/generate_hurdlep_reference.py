#!/usr/bin/env python3
"""Generate deterministic hurdle-P references with independent likelihood optimization.

statsmodels 0.14.6 ignores pzero when constructing the censored NB model;
therefore the NB1 gate is independently checked against a cloglog GLM.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import gammaln, digamma
from scipy.stats import poisson, nbinom
from scipy.optimize import minimize, root, brentq
from scipy.optimize._numdiff import approx_derivative
from statsmodels.discrete.truncated_model import HurdleCountModel
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]

def terms(y, mu, a, p):
    if not p:
        return poisson.logpmf(y, mu), y-mu, np.zeros_like(mu)
    r=mu**(2-p)/a
    t=mu/r
    ll=gammaln(y+r)-gammaln(r)-gammaln(y+1)-r*np.log1p(t)+y*(np.log(t)-np.log1p(t))
    dr=r*(digamma(y+r)-digamma(r)-np.log1p(t)+(mu-y)/(r+mu))
    return ll, (y-mu)/(1+t)+(2-p)*dr, -dr

def component(theta, y, x, off, p, gate):
    k=x.shape[1]; mu=np.exp(x@theta[:k]+off); a=np.exp(theta[k]) if p else 0
    ll0,se0,sg0=terms(np.zeros_like(y),mu,a,p)
    d=-np.expm1(ll0); ratio=np.exp(ll0)/d
    if gate:
        ll=np.where(y==0,ll0,np.log(d)); se=np.where(y==0,se0,-ratio*se0); sg=np.where(y==0,sg0,-ratio*sg0)
    else:
        ll,se,sg=terms(y,mu,a,p); ll=ll-np.log(d); se=se+ratio*se0; sg=sg+ratio*sg0
    score=se[:,None]*x
    if p: score=np.column_stack((score,sg))
    return ll,score

def fit_component(y,x,off,p,gate,initial):
    def fun(t):
        ll,score=component(t,y,x,off,p,gate)
        return -ll.sum(), -score.sum(0)
    res=minimize(fun,initial,method='L-BFGS-B',jac=True,bounds=[(-6,6)]*x.shape[1]+([(-5,4)] if p else []),options={'ftol':1e-14,'gtol':1e-9,'maxiter':1000})
    rr=root(lambda t:fun(t)[1],res.x,tol=1e-10)
    theta=rr.x
    if np.max(np.abs(fun(theta)[1]))>2e-6 or (p and not -4<theta[-1]<3):
        raise RuntimeError(('not an interior solution',theta,fun(theta)[1]))
    info=np.atleast_2d(approx_derivative(lambda t:fun(t)[1],theta,method='3-point'))
    if np.linalg.eigvalsh((info+info.T)/2).min()<1e-5: raise RuntimeError('indefinite information')
    return theta, np.linalg.inv((info+info.T)/2)

def write(f,*arrays):
    for a in arrays:
        f.write(' '.join(f'{v:.17g}' for v in np.asarray(a).ravel())+'\n')

def dist(mu,a,p):
    if p:
        r=mu**(2-p)/a
        return nbinom(r,1/(1+mu/r))
    return poisson(mu)

def generate():
    rng=np.random.default_rng(90248); cases=[]; direct=0; cloglog=0
    for p in (0,1,2):
        for pz in (0,1,2):
            for variant in range(3):
                for attempt in range(10):
                    n=1800 if pz==2 else 1000
                    u=rng.uniform(-2.2,2.2,n)
                    x=np.column_stack((np.ones(n),u)); beta=np.array([0.75,0.35])
                    z=x.copy(); gamma=np.array([-0.1,1.05])
                    if pz==1:
                        z=u[:,None]; gamma=np.array([0.8])
                        if variant==0: x=z.copy(); beta=np.array([0.32])
                    elif variant==2:
                        z=np.column_stack((np.ones(n),0.65*u+0.35*rng.normal(size=n)))
                    off=np.zeros(n) if variant==0 else rng.uniform(-0.25,0.25,n)
                    expo=np.ones(n) if variant==0 else np.exp(rng.uniform(-0.18,0.18,n))
                    offset=off+np.log(expo)
                    a=1.15 if p==1 else 0.65 if p==2 else 0
                    az=1.7 if pz==1 else 1.25 if pz==2 else 0
                    mu=np.exp(x@beta+offset); lam=np.exp(z@gamma+offset)
                    dz=dist(lam,az,pz); dc=dist(mu,a,p)
                    positive=rng.random(n)>dz.pmf(0); y=np.zeros(n,dtype=int)
                    y[positive]=dc.ppf(dc.cdf(0)+(1-dc.cdf(0))*rng.uniform(1e-9,1-1e-9,n))[positive].astype(int)
                    # discrete inversion can select zero only at exact boundaries; exclude them
                    assert np.all(y[positive]>0)
                    try:
                        tz,cz=fit_component(y,z,offset,pz,True,np.r_[gamma,np.log(az)] if pz else gamma)
                        tc,cc=fit_component(y[positive],x[positive],offset[positive],p,False,np.r_[beta,np.log(a)] if p else beta)
                    except RuntimeError:
                        continue
                    break
                else: raise RuntimeError((p,pz,variant))
                q=z.shape[1]; k=x.shape[1]; ng=q+bool(pz); m=ng+k+bool(p)
                theta=np.r_[tz,tc]; params=theta.copy(); scale=np.ones(m)
                if pz: params[q]=scale[q]=np.exp(tz[-1])
                if p: params[-1]=scale[-1]=np.exp(tc[-1])
                cov=np.zeros((m,m)); cov[:ng,:ng]=cz; cov[ng:,ng:]=cc; cov*=scale[:,None]*scale
                lz,sz=component(tz,y,z,offset,pz,True)
                lc,sc=component(tc,y[positive],x[positive],offset[positive],p,False)
                scores=np.zeros((n,m));scores[:,:ng]=sz;scores[positive,ng:]=sc;scores/=scale
                llobs=lz.copy();llobs[positive]+=lc
                hc=cov@(scores.T@scores)@cov
                lam=np.exp(z@tz[:q]+offset); mu=np.exp(x@tc[:k]+offset)
                az=params[q] if pz else 0; a=params[-1] if p else 0
                dz=dist(lam,az,pz); dc=dist(mu,a,p); p0=dz.pmf(0); c0=dc.pmf(0); d=1-c0
                mean=(1-p0)*mu/d; var=(1-p0)*(mu+mu**2+a*mu**p)/d-mean**2
                pmf=np.column_stack([p0]+[(1-p0)*dc.pmf(j)/d for j in range(1,7)])
                cdf=p0+(1-p0)*(dc.cdf(y)-c0)/d
                _,se0,_=terms(np.zeros(n),mu,a,p); _,sz0,_=terms(np.zeros(n),lam,az,pz)
                mecount=mean*(1+c0*se0/d); megate=-sz0*p0*mu/d
                # Direct upstream comparison for shared design, no offset, supported pzero.
                if variant==0 and pz!=1:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        model=HurdleCountModel(y,x,dist='negbin' if p else 'poisson',zerodist='negbin' if pz else 'poisson',p=p or 2,pzero=pz or 2)
                        a1=model.model1.fit(start_params=params[:ng],method='bfgs',disp=0,maxiter=1000,gtol=1e-8)
                        a2=model.model2.fit(start_params=params[ng:],method='bfgs',disp=0,maxiter=1000,gtol=1e-8)
                    np.testing.assert_allclose(np.r_[a1.params,a2.params],params,rtol=3e-6,atol=3e-6)
                    np.testing.assert_allclose(a1.llf+a2.llf,llobs.sum(),rtol=1e-10)
                    direct+=1
                if pz==1:
                    # NB1 censored gate is exactly a cloglog GLM with extra negative intercept.
                    g=sm.GLM(positive.astype(int),np.column_stack((np.ones(n),z)),offset=offset,family=sm.families.Binomial(link=sm.families.links.CLogLog())).fit(tol=1e-12)
                    az2=brentq(lambda a:np.log(np.log1p(a)/a)-g.params[0],1e-9,1e4)
                    np.testing.assert_allclose(np.r_[g.params[1:],az2],params[:ng],rtol=2e-6,atol=2e-6)
                    cloglog+=1
                cases.append((np.array([p,pz,n,k,q]),y,x,z,off,expo,params,cov,hc,llobs,scores,mu,lam,mean,var,pmf,cdf,mecount,megate))
                print('reference',p,pz,variant,'alpha',a,az,flush=True)
    out=ROOT/'test/fixtures/hurdlep_reference.dat'
    with out.open('w') as f:
        f.write(str(len(cases))+'\n')
        for case in cases: write(f,*case)
    print(f'{len(cases)} independent fits; {direct} statsmodels hurdle comparisons; {cloglog} cloglog cross-checks')

if __name__=='__main__': generate()
