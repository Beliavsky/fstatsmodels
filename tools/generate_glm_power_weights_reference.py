#!/usr/bin/env python3
"""Weighted positive-response GLM reference fits using statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3712026)
specs = [(2,0,sm.families.links.Log), (2,1,sm.families.links.InversePower),
         (2,2,sm.families.links.Identity), (3,0,sm.families.links.Log),
         (3,1,sm.families.links.InversePower), (3,2,sm.families.links.Identity),
         (3,3,sm.families.links.InverseSquared), (4,0,sm.families.links.Log)]
rows = []
for fam, code, link in specs:
    for j in range(16):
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
            # Integer frequency replication checks, with the original precision weights.
            if mode in (0,2):
                idx=np.repeat(np.arange(n),fw.astype(int))
                expanded=sm.GLM(y[idx],d[idx],family=family,offset=offset[idx],
                    exposure=exposure[idx] if code==0 else None,var_weights=vw[idx]).fit(
                    start_params=fit.params,tol=1e-12,maxiter=1000)
                np.testing.assert_allclose(expanded.params,fit.params,rtol=2e-7,atol=1e-9)
                np.testing.assert_allclose(expanded.cov_params(),fit.cov_params(),rtol=2e-6,atol=1e-9)
            stats=[fit.scale,fit.pearson_chi2,fit.deviance,fit.llf,fit.aic,fit.bic_llf,fit.df_resid,fw.sum()]
        if fam==4: stats[3:6]=[0.]*3 # Port uses Tweedie quasi-likelihood only.
        rows.append(((fam,code,n,x.shape[1],k,int(add),mode,p), y,x,offset,exposure,fw,vw,beta,fit.params,
                     fit.cov_params(),fit.fittedvalues,fit.scale*fit.fittedvalues**p/vw,stats))

def line(f,a): f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a))+'\n')
with (ROOT/'test/fixtures/glm_power_weights_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,exp,fw,vw,beta,params,cov,mu,var,stats in rows:
        line(f,meta)
        for a in (y,off,exp,fw,vw): line(f,a)
        for row in x: line(f,row)
        line(f,beta); line(f,params)
        for row in cov: line(f,row)
        for a in (mu,var,stats): line(f,a)
print(f'Generated {len(rows)} weighted GLM cases')
