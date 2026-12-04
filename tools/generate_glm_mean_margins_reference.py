#!/usr/bin/env python3
"""Independent complex-step Jacobians and direct Python statsmodels GLM comparisons."""
from pathlib import Path
import numpy as np
import statsmodels.api as sm
from scipy.stats import norm

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test/fixtures/glm_mean_margins_reference.dat'
rng=np.random.default_rng(3632026)
links=['log','identity','inverse','inverse_squared','sqrt','logit','probit']
modes=['overall','mean','median','zero','all']
methods=['dydx','eydx','dyex','eyex']

def mean(eta,link):
    if link=='log': return np.exp(eta)
    if link=='identity': return eta
    if link=='inverse': return 1/eta
    if link=='inverse_squared': return eta**(-.5)
    if link=='sqrt': return eta**2
    if link=='logit': return 1/(1+np.exp(-eta))
    from scipy.special import ndtr
    return ndtr(eta)

def deriv(eta,link):
    if link=='log': return np.exp(eta)
    if link=='identity': return np.ones_like(eta)
    if link=='inverse': return -eta**(-2)
    if link=='inverse_squared': return -.5*eta**(-1.5)
    if link=='sqrt': return 2*eta
    if link=='logit':
        mu=mean(eta,link);return mu*(1-mu)
    return np.exp(-eta**2/2)/np.sqrt(2*np.pi)

def effects(b,d,o,link,method,kinds):
    eta=d@b+o
    ey=method.startswith('ey');ex=method.endswith('ex')
    ans=deriv(eta,link)[:,None]*b[None,1:]
    if ey:ans=ans/mean(eta,link)[:,None]
    if ex:ans=ans*d[:,1:]
    for j,t in enumerate(kinds,1):
        if t==0:continue
        lo,hi=d.copy(),d.copy()
        if t==1:lo[:,j]=0;hi[:,j]=1;factor=1
        else:lo[:,j]-=1;hi[:,j]+=1;factor=.5
        ml,mh=mean(lo@b+o,link),mean(hi@b+o,link)
        if ey:ml,mh=np.log(ml),np.log(mh)
        ans[:,j-1]=factor*(mh-ml)
    return ans

def fmt(a):return ' '.join(format(float(t),'.17g') for t in np.asarray(a).ravel(order='F'))+'\n'

datasets=[];direct=0;configs=0;new_designs=0
# Actual log-linked fit in each of the three families; other links fitted by
# upstream, then evaluated with the standalone Fortran coefficient interface.
for link_id,link in enumerate(links,1):
    families=range(1,4) if link=='log' else [0]
    for fam in families:
        for j in range(8 if fam else 5):
            n=75+j*7;k=4
            d=np.column_stack((np.ones(n),rng.uniform(.05,1.35,n),rng.integers(0,2,n),rng.integers(0,4,n))).astype(float)
            beta=np.array([.65,.12,-.16,.07]) if link in ['log','logit','probit'] else np.array([1.8,.12,-.10,.07])
            off=rng.uniform(-.1,.15,n) if j%3==1 else np.zeros(n)
            exp=rng.uniform(.8,1.25,n) if link=='log' and j%3==1 else np.ones(n)
            fixed=off+np.log(exp);has=bool(j%3==1)
            eta=d@beta+fixed;mu=mean(eta,link)
            p=[0,2,3,1.2+.1*(j%6)][fam]
            phi=.08+.03*(j%4)
            if fam==1:
                family=sm.families.Gamma(link=sm.families.links.Log());y=rng.gamma(1/phi,mu*phi)
            elif fam==2:
                family=sm.families.InverseGaussian(link=sm.families.links.Log());y=rng.wald(mu,np.full(n,1/phi))
            elif fam==3:
                family=sm.families.Tweedie(var_power=p,link=sm.families.links.Log());c=rng.poisson(mu**(2-p)/(phi*(2-p)));y=rng.gamma(c*(2-p)/(p-1),phi*(p-1)*mu**(p-1))
            else:
                if link=='identity':family=sm.families.Gaussian();y=mu+rng.normal(0,.1,n)
                elif link=='inverse':family=sm.families.Gamma();y=rng.gamma(1/phi,mu*phi)
                elif link=='inverse_squared':family=sm.families.InverseGaussian();y=rng.wald(mu,np.full(n,1/phi))
                elif link=='sqrt':family=sm.families.Poisson(link=sm.families.links.Sqrt());y=rng.poisson(mu)
                else:family=sm.families.Binomial(link=sm.families.links.Logit() if link=='logit' else sm.families.links.Probit());y=rng.binomial(1,mu)
            kwargs={}
            if has:
                kwargs['offset']=off
                if link=='log':kwargs['exposure']=exp
            fit=sm.GLM(y,d,family=family,**kwargs).fit(maxiter=300,tol=1e-12)
            assert fit.converged,(link,fam,j)
            b=np.array(fit.params);vc=np.array(fit.cov_params())
            add=int(j%2==0);cases=[]
            for mode in modes:
                for method in methods:
                    options=[(0,0)]
                    if mode in ('overall','mean','all') and method in ('dydx','eydx'):
                        options.extend([(1,0),(0,1),(1,1)])
                    for dummy,count in options:
                        use_new=(j+len(cases))%5==2 and (mode!='zero')
                        if use_new:
                            x=d[::4].copy();x[:,1]+=.07
                            fo=rng.uniform(-.08,.11,len(x))
                            fx=rng.uniform(.85,1.15,len(x)) if link=='log' else np.ones(len(x))
                        else:x=d;fo=off;fx=exp
                        o=fo+np.log(fx)
                        kinds=[0,dummy,2*count]
                        if mode=='mean':e=x.mean(0,keepdims=True);eo=np.array([o.mean()])
                        elif mode=='median':e=np.median(x,axis=0,keepdims=True);eo=np.array([np.median(o)])
                        elif mode=='zero':e=np.array([[1.,0,0,0]]);eo=np.array([o.mean()])
                        else:e=x;eo=o
                        if link in ['identity','inverse','inverse_squared','sqrt']:
                            if np.min(e@b+eo)<=.15:continue
                            if dummy and np.min(e@b+eo-b[2]*e[:,2])<=.15:continue
                            if count and np.min(e@b+eo-abs(b[3]))<=.15:continue
                        vals=effects(b,e,eo,link,method,kinds)
                        a=.02+.01*(j%5);ans=vals if mode=='all' else vals.mean(0)
                        if mode=='all':jac=cov=se=z=pv=low=high=None
                        else:
                            jac=np.column_stack([effects(b.astype(complex)+1e-25j*np.eye(k)[i],e,eo,link,method,kinds).imag.mean(0)/1e-25 for i in range(k)])
                            cov=jac@vc@jac.T;se=np.sqrt(np.diag(cov));z=ans/se;pv=2*norm.sf(abs(z));low=ans-norm.isf(a/2)*se;high=ans+norm.isf(a/2)*se
                        if not has and not use_new:
                            ref=fit.get_margeff(at=mode,method=method,dummy=bool(dummy),count=bool(count))
                            np.testing.assert_allclose(ref.margeff,ans,atol=3e-11,rtol=3e-10)
                            if mode!='all':np.testing.assert_allclose(ref.margeff_cov,cov,atol=2e-7,rtol=2e-5)
                            direct+=1
                        cases.append((modes.index(mode)+1,methods.index(method)+1,dummy,count,len(x) if use_new else 0,len(e),a,x,fo,fx,ans,jac,cov,se,z,pv,low,high))
                        configs+=1;new_designs+=int(use_new)
            datasets.append((fam,link_id,n,k,add,int(has),p,d,off,exp,y,b,vc,cases))
OUT.parent.mkdir(exist_ok=True)
with OUT.open('w') as f:
    f.write(f'{len(datasets)}\n')
    for fam,link_id,n,k,add,has,p,d,off,exp,y,b,vc,cases in datasets:
        f.write(f'{fam} {link_id} {n} {k} {add} {has} {p:.17g} {len(cases)}\n')
        for v in (d,off,exp,y,b,vc):f.write(fmt(v))
        for ia,im,id,ic,nn,ne,a,x,fo,fx,ans,jac,cov,se,z,pv,low,high in cases:
            f.write(f'{ia} {im} {id} {ic} {nn} {ne} {a:.17g}\n')
            if nn:
                for v in (x,fo,fx):f.write(fmt(v))
            f.write(fmt(ans))
            if jac is not None:
                for v in (jac,cov,se,z,pv,low,high):f.write(fmt(v))
print(f'{len(datasets)} datasets, {configs} configurations, {direct} direct statsmodels comparisons, {new_designs} alternate evaluation designs')
