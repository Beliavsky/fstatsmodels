#!/usr/bin/env python3
"""Robust positive-response GLM reference fits using statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3722026)
specs = [(2,0,sm.families.links.Log), (2,1,sm.families.links.InversePower),
         (2,2,sm.families.links.Identity), (3,0,sm.families.links.Log),
         (3,1,sm.families.links.InversePower), (3,2,sm.families.links.Identity),
         (3,3,sm.families.links.InverseSquared), (4,0,sm.families.links.Log)]
rows = []
for fam, code, link in specs:
    for j in range(8):
        n = 75 + 4*j
        k = 2+j%2
        p = float(fam) if fam != 4 else 1.25+0.1*(j%6)
        d = np.column_stack((np.ones(n),rng.uniform(-1,1,(n,k-1))))
        add = j%2 == 0
        x = d[:,1:] if add else d
        beta = np.array([1.25 if code else .4, .13, -.08])[:k]
        offset = rng.uniform(-.08,.08,n)
        exposure = np.exp(rng.uniform(-.1,.1,n)) if code==0 and j%3==0 else np.ones(n)
        eta = d@beta+offset+np.log(exposure)
        mu = link().inverse(eta)
        fw = rng.integers(1,5,n).astype(float)
        vw = np.exp(rng.uniform(-1.5,1.5,n))
        mode=j%4
        if mode==0: vw[:]=1
        if mode==1: fw[:]=1
        if mode==2: fw[::7]=0
        if mode==3: fw *= .37
        phi=.04+.02*(j%6)
        if fam==2:
            y=rng.gamma(vw/phi,mu*phi/vw)
            family=sm.families.Gamma(link=link())
        elif fam==3:
            y=rng.wald(mu,vw/phi)
            family=sm.families.InverseGaussian(link=link())
        else:
            # Compound Poisson gamma Tweedie with observation-specific precision.
            disp=phi/vw
            nc=rng.poisson(mu**(2-p)/(disp*(2-p)))
            y=np.zeros(n); ii=nc>0
            y[ii]=rng.gamma(nc[ii]*(2-p)/(p-1),disp[ii]*(p-1)*mu[ii]**(p-1))
            family=sm.families.Tweedie(link=link(),var_power=p)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            model=sm.GLM(y,d,family=family,offset=offset,exposure=exposure if code==0 else None,
                         freq_weights=fw,var_weights=vw)
            fit=model.fit(start_params=beta,maxiter=1000,tol=1e-13,tol_criterion='params',atol=1e-13,rtol=1e-13)
            assert fit.converged, (fam,code,j)
            g1=(rng.permutation(np.arange(n)%13)*11-59).astype(np.int32)
            g2=(rng.permutation(np.arange(n)%11)*17-83).astype(np.int32)
            active=fw>0
            # Upstream hessian_factor divides by zero for zero-frequency rows.
            # Evaluate its exact active-row limit, keeping zero scores in place.
            model_active=sm.GLM(y[active],d[active],family=family,offset=offset[active],
                exposure=exposure[active] if code==0 else None,freq_weights=fw[active],var_weights=vw[active])
            raw=np.zeros_like(d)
            raw[active]=model_active.score_obs(fit.params,scale=1.)
            bread=np.linalg.inv(model_active.hessian(fit.params,scale=1.))
            score=np.zeros_like(raw)
            score[active]=raw[active]/np.sqrt(fw[active,None])
            hc=sw.cov_white_simple((score,bread),use_correction=False)
            hac=sw.cov_hac_simple((score,bread),nlags=3,use_correction=False)
            hac2=sw.cov_hac_simple((score,bread),nlags=3,weights_func=sw.weights_uniform,use_correction=True)
            cluster=sw.cov_cluster((raw,bread),g1,use_correction=True)
            cluster0=sw.cov_cluster((raw,bread),g1,use_correction=False)
            both=sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=True)[0]
            both0=sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=False)[0]
            covs=[hc,hac,hac2,cluster,cluster0,both,both0]
            if active.all():
                specs_cov=[('HC0',{}),('HC1',{}),('HC2',{}),('HC3',{}),
                    ('HAC',{'maxlags':3}),('HAC',{'maxlags':3,'kernel':'uniform','use_correction':True}),
                    ('cluster',{'groups':g1}),('cluster',{'groups':g1,'use_correction':False}),
                    ('cluster',{'groups':np.column_stack((g1,g2))}),
                    ('cluster',{'groups':np.column_stack((g1,g2)),'use_correction':False})]
                for (ct,kw),expected in zip(specs_cov,[hc,hc,hc,hc,*covs[1:]]):
                    actual=model.fit(start_params=fit.params,tol=1e-13,maxiter=500,cov_type=ct,cov_kwds=kw)
                    np.testing.assert_allclose(actual.cov_params(),expected,rtol=1e-7,atol=1e-11)
        rows.append(((fam,code,n,x.shape[1],k,int(add),mode,p),y,x,offset,exposure,fw,vw,g1,g2,fit.params,covs))

def line(f,a): f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a))+'\n')
with (ROOT/'test/fixtures/glm_power_robust_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,exp,fw,vw,g1,g2,params,covs in rows:
        line(f,meta)
        for a in (y,off,exp,fw,vw,g1,g2): line(f,a)
        for row in x: line(f,row)
        line(f,params)
        for cov in covs:
            for row in cov: line(f,row)
print(f'Generated {len(rows)} robust GLM cases')
