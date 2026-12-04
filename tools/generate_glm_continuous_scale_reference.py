#!/usr/bin/env python3
"""Ordinary and constrained GLM dispersion references (statsmodels 0.14.6).

The zero-frequency robust covariance is computed from active-row scores and
observed Hessian, avoiding the upstream 0/0 in the Hessian factor.
"""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats.sandwich_covariance import cov_white_simple

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3972026)
links = dict(log=sm.families.links.Log, identity=sm.families.links.Identity,
             inverse=sm.families.links.InversePower, inverse_squared=sm.families.links.InverseSquared)
families = [('gamma', sm.families.Gamma, ('log','identity','inverse')),
            ('inverse_gaussian', sm.families.InverseGaussian, ('log','identity','inverse','inverse_squared')),
            ('gaussian', sm.families.Gaussian, ('log','identity','inverse'))]
opts = dict(maxiter=500, tol=1e-13, atol=1e-13, rtol=1e-13, tol_criterion='params')

def put(f, arr):
    f.write(' '.join(format(float(v),'.17g') for v in np.asarray(arr).ravel(order='F'))+'\n')

def robust(family, y, x, off, fw, vw, beta):
    a = fw > 0
    m = sm.GLM(y[a], x[a], family=family, offset=off[a], freq_weights=fw[a], var_weights=vw[a])
    bread = np.linalg.inv(-m.hessian(beta, scale=1.))
    score = m.score_obs(beta, scale=1.) / np.sqrt(fw[a,None])
    return cov_white_simple((score, bread), use_correction=False)

def diagnostics(fit):
    return [fit.scale, fit.df_resid, fit.deviance, fit.pearson_chi2, fit.llf, fit.aic, fit.bic_llf]

rows = []
direct = 0
constraints = 0
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for fam, factory, supported in families:
        for name in supported:
            link = links[name]()
            family = factory(link=link)
            for mode in range(3):
                n = 88 + mode * 5
                x = np.column_stack((np.ones(n),rng.uniform(-1,1,(n,2))))
                off = rng.uniform(-.025,.025,n)
                beta = np.array([.65 if name=='log' else 1.25,.13,-.09])
                mu = link.inverse(x@beta+off)
                if fam=='gamma': y = rng.gamma(shape=12.,scale=mu/12.)
                elif fam=='inverse_gaussian': y = rng.wald(mu, 18.)
                else: y = mu + rng.normal(0,.10,n)
                fw, vw = np.ones(n), np.ones(n)
                if mode==1:
                    fw = rng.uniform(.4,2.6,n); vw = rng.uniform(.6,1.8,n)
                elif mode==2:
                    fw = rng.integers(1,4,n).astype(float); fw[::8] = 0.
                    vw = rng.uniform(.6,1.8,n)
                r = np.array([[0.,0.,1.]])
                q = np.array([beta[-1]+.035])
                restricted_offset = off+x[:,2]*q[0]
                z = np.eye(3)[:,:2]
                for scode, scale in enumerate(('X2','dev',.37),1):
                    m = sm.GLM(y,x,family=family,offset=off,freq_weights=fw,var_weights=vw)
                    fit = m.fit(start_params=beta,scale=scale,**opts)
                    assert fit.converged and np.isfinite(fit.llf)
                    c = robust(family,y,x,off,fw,vw,fit.params)
                    if mode!=2:
                        hc = m.fit(start_params=fit.params,scale=scale,cov_type='HC0',**opts)
                        np.testing.assert_allclose(c,hc.cov_params(),rtol=1e-8,atol=1e-12)
                        direct += 1
                    rm = sm.GLM(y,x[:,:2],family=family,offset=restricted_offset,freq_weights=fw,var_weights=vw)
                    rf = rm.fit(start_params=beta[:2],scale=scale,**opts)
                    assert rf.converged and np.isfinite(rf.llf)
                    rb = np.r_[rf.params,q]
                    rc = z@rf.cov_params()@z.T
                    rhc = z@robust(family,y,x[:,:2],restricted_offset,fw,vw,rf.params)@z.T
                    # Direct constraint checks: the transformed design preserves weights,
                    # and uses the correct free coefficient count for scale and BIC.
                    direct_fit = m.fit_constrained((r,q),start_params=beta,scale=scale,**opts)
                    np.testing.assert_allclose(direct_fit.params,rb,rtol=1e-8,atol=1e-10)
                    np.testing.assert_allclose(direct_fit.cov_params(),rc,rtol=1e-8,atol=1e-12)
                    constraints += 1
                    rows.append((fam,name,mode,scode,n,y,x,off,fw,vw,beta,fit.params,fit.cov_params(),c,
                                 fit.fittedvalues,diagnostics(fit),q,rb,rc,rhc,rf.fittedvalues,diagnostics(rf)))
with (ROOT/'test/fixtures/glm_continuous_scale_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for fam,name,mode,scode,n,*data in rows:
        f.write(f'{fam} {name} {mode} {scode} {n}\n')
        for arr in data: put(f,arr)
print(f'{len(rows)} ordinary and transformed constrained references, {direct} direct HC0, {constraints} direct constraints')
