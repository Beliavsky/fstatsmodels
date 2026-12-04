#!/usr/bin/env python3
"""Reference GLM margins: independent inverse-link formulas, complex-step Jacobians,
and direct statsmodels 0.14.6 comparisons without offsets or weights."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from scipy.stats import norm
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'test/fixtures/glm_all_link_margins_reference.dat'
L = sm.families.links
rng = np.random.default_rng(3862026)
# (family, link, exponent, NB2 alpha, safe starting intercept)
specs = [(1, l, 0., 1., b) for l,b in [('logit', .15), ('probit', .15),
    ('cloglog', -.5), ('loglog', .6), ('cauchit', .15), ('identity', .5),
    ('log', -.8), ('logc', -.8)]]
specs += [(2,l,p,a,b) for l,p,a,b in [('log',0.,.7,.7), ('identity',0.,.7,1.8),
    ('cloglog',0.,.7,-.5), ('negative_binomial',0.,.3,-.7),
    ('negative_binomial',0.,1.8,-.7), ('power',.5,.7,1.5), ('power',-1.,.7,1.2),
    ('power',2.,.7,1.5), ('power',-.5,.7,1.2), ('power',1.,.7,1.5)]]
links = ['logit','probit','cloglog','loglog','cauchit','identity','log','logc','negative_binomial','power']
modes = ['overall','mean','median','zero','all']
methods = ['dydx','eydx','dyex','eyex']

def mean_derivative(t, link, p, a):
    if link=='logit':
        mu=1/(1+np.exp(-t)); return mu, mu*(1-mu)
    if link=='probit': return ndtr(t), np.exp(-t*t/2)/np.sqrt(2*np.pi)
    if link=='cloglog':
        u=np.exp(t); return -np.expm1(-u), u*np.exp(-u)
    if link=='loglog':
        u=np.exp(-t); mu=np.exp(-u); return mu,u*mu
    if link=='cauchit': return .5+np.arctan(t)/np.pi,1/(np.pi*(1+t*t))
    if link=='identity': return t,np.ones_like(t)
    if link=='log':
        mu=np.exp(t); return mu,mu
    if link=='logc': return -np.expm1(t),-np.exp(t)
    if link=='negative_binomial':
        mu=np.exp(t)/(a*(-np.expm1(t)));return mu,mu*(1+a*mu)
    if link=='power':
        mu=t**(1/p);return mu,mu/(p*t)
    raise ValueError(link)

def effects(b,d,o,link,p,a,method,kinds):
    mu,der=mean_derivative(d@b+o,link,p,a)
    ey=method.startswith('ey'); ex=method.endswith('ex')
    ans=der[:,None]*b[None,1:]
    if ey:ans=ans/mu[:,None]
    if ex:ans=ans*d[:,1:]
    for j,kind in enumerate(kinds,1):
        if not kind:continue
        lo,hi=d.copy(),d.copy()
        if kind==1:lo[:,j]=0;hi[:,j]=1;factor=1
        else:lo[:,j]-=1;hi[:,j]+=1;factor=.5
        ml=mean_derivative(lo@b+o,link,p,a)[0];mh=mean_derivative(hi@b+o,link,p,a)[0]
        if ey:ml,mh=np.log(ml),np.log(mh)
        ans[:,j-1]=factor*(mh-ml)
    return ans

def fmt(a):return ' '.join(format(float(t),'.17g') for t in np.asarray(a).ravel(order='F'))+'\n'

def generate():
    direct=0; ncfg=0; alt=0; datasets=[]; max_effect=0.;max_cov=0.
    for fam,link,p,a,b0 in specs:
        link_obj={'logit':L.Logit,'probit':L.Probit,'cloglog':L.CLogLog,'loglog':L.LogLog,
                  'cauchit':L.Cauchy,'identity':L.Identity,'log':L.Log,'logc':L.LogC}.get(link)
        if link=='negative_binomial':link_obj=L.NegativeBinomial(alpha=a)
        elif link=='power':link_obj=L.Power(power=p)
        else:link_obj=link_obj()
        family=sm.families.Binomial(link=link_obj) if fam==1 else sm.families.NegativeBinomial(alpha=a,link=link_obj)
        for j in range(3):
            n=60+j*8;k=4;add=int(j!=2);has=int(j==1);robust=int(j==2)
            d=np.column_stack((np.ones(n),rng.uniform(.1,1.3,n),rng.integers(0,2,n),rng.integers(0,4,n))).astype(float)
            b=np.array([b0,.055,-.065,.035]);off=rng.uniform(-.025,.025,n) if has else np.zeros(n)
            mu=mean_derivative(d@b+off,link,p,a)[0]
            # Small perturbations of valid continuous proportions/means ensure interior
            # estimates even for unsafe links and all counterfactuals.
            y=mu+rng.uniform(-.02,.02,n)*np.minimum(mu,1-mu) if fam==1 else mu*(1+rng.uniform(-.04,.04,n))
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                fit=sm.GLM(y,d,family=family,**({'offset':off} if has else {})).fit(
                    start_params=b,maxiter=300,tol=1e-13,cov_type='HC0' if robust else 'nonrobust')
            assert fit.converged,(fam,link,j)
            b=np.array(fit.params);vc=np.array(fit.cov_params());cases=[]
            for mode in modes:
                for method in methods:
                    options=[(0,0)]
                    if mode in ('overall','mean','all') and method in ('dydx','eydx'):
                        options += [(1,0),(0,1),(1,1)]
                    for dummy,count in options:
                        use_new=(j+len(cases))%7==3 and mode!='zero'
                        if use_new:
                            x=d[::3].copy();x[:,1]+=.035;fo=rng.uniform(-.02,.02,len(x))
                        else:x=d;fo=off
                        if mode=='mean':e=x.mean(0,keepdims=True);eo=np.array([fo.mean()])
                        elif mode=='median':e=np.median(x,axis=0,keepdims=True);eo=np.array([np.median(fo)])
                        elif mode=='zero':e=np.array([[1.,0,0,0]]);eo=np.array([fo.mean()])
                        else:e=x;eo=fo
                        kinds=[0,dummy,2*count]; vals=effects(b,e,eo,link,p,a,method,kinds)
                        assert np.isfinite(vals).all()
                        level=.04+.01*j;ans=vals if mode=='all' else vals.mean(0)
                        if mode=='all':jac=cov=se=z=pv=low=high=None
                        else:
                            jac=np.column_stack([effects(b.astype(complex)+1e-25j*np.eye(k)[i],e,eo,link,p,a,method,kinds).imag.mean(0)/1e-25 for i in range(k)])
                            cov=jac@vc@jac.T;se=np.sqrt(np.diag(cov));z=np.divide(ans,se,out=np.full_like(ans,np.nan),where=se>0);pv=2*norm.sf(abs(z));low=ans-norm.isf(level/2)*se;high=ans+norm.isf(level/2)*se
                        if not has and not use_new:
                            ref=fit.get_margeff(at=mode,method=method,dummy=bool(dummy),count=bool(count))
                            max_effect=max(max_effect,np.max(np.abs(ref.margeff-ans)))
                            np.testing.assert_allclose(ref.margeff,ans,atol=2e-10,rtol=2e-9,err_msg=str((fam,link,mode,method,dummy,count)))
                            if mode!='all':
                                max_cov=max(max_cov,np.max(np.abs(ref.margeff_cov-cov)/np.maximum(1,np.abs(cov))))
                                np.testing.assert_allclose(ref.margeff_cov,cov,atol=3e-7,rtol=3e-5,err_msg=str((fam,link,mode,method,dummy,count)))
                            direct+=1
                        cases.append((modes.index(mode)+1,methods.index(method)+1,dummy,count,len(x) if use_new else 0,len(e),level,x,fo,ans,jac,cov,se,z,pv,low,high))
                        ncfg+=1;alt+=int(use_new)
            datasets.append((fam,links.index(link)+1,n,k,add,has,robust,a,p,d,off,y,b,vc,cases))
    with OUT.open('w') as f:
        f.write(f'{len(datasets)}\n')
        for fam,li,n,k,add,has,robust,a,p,d,off,y,b,vc,cases in datasets:
            f.write(f'{fam} {li} {n} {k} {add} {has} {robust} {a:.17g} {p:.17g} {len(cases)}\n')
            for v in (d,off,y,b,vc):f.write(fmt(v))
            for ia,im,id,ic,nn,ne,level,x,fo,ans,jac,cov,se,z,pv,low,high in cases:
                f.write(f'{ia} {im} {id} {ic} {nn} {ne} {level:.17g}\n')
                if nn:
                    for v in (x,fo):f.write(fmt(v))
                f.write(fmt(ans))
                if jac is not None:
                    for v in (jac,cov,se,z,pv,low,high):f.write(fmt(v))
    print(f'{len(datasets)} datasets, {ncfg} configurations, {direct} direct upstream comparisons, {alt} alternate designs')
    print(f'Maximum direct absolute effect difference {max_effect:.5g}, scaled covariance difference {max_cov:.5g}')

if __name__=='__main__':generate()
