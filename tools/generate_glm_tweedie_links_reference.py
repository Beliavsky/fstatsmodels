#!/usr/bin/env python3
"""Tweedie GLM non-log power links, weighted quasi-likelihood and robust covariance."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3882026)
rows = []
direct = 0
for case in range(64):
    branch, mode = divmod(case, 8)
    lid = min(branch+1,5)
    vp = [1.2,1.5,1.8,1.35][mode%4]
    a = [1.,.5,-1.,-2.,1.-vp,.25,1.5,-.75][branch]
    link = sm.families.links.Power(a)
    fam = sm.families.Tweedie(link=link,var_power=vp)
    n = 100 + case % 7 * 3
    k = 2 + case % 2
    add = case % 2 == 0
    d = np.column_stack([np.ones(n), rng.uniform(-1., 1., (n,k-1))])
    off = rng.uniform(-.025,.025,n)
    if mode == 0: off[:] = 0.
    true = np.array([1.05, .12*a, -.05*a])[:k]
    x = d[:,1:] if add else d
    fw = rng.integers(1,4,n).astype(float)
    vw = np.exp(rng.uniform(-.7,.7,n))
    if mode in (0,1): fw[:] = 1.
    if mode in (0,2): vw[:] = 1.
    if mode in (4,6): fw[::7] = 0.
    if mode in (5,6,7): fw *= .45
    if mode == 7: vw[:] = 1.
    opts = dict(maxiter=500,tol=1e-13,tol_criterion='params',atol=1e-13,rtol=1e-13)
    # Simulate compound-Poisson-gamma outcomes with variance phi*mu**vp/vw.
    mean = link.inverse(d@true+off)
    phi = .65/vw
    lam = mean**(2-vp)/(phi*(2-vp))
    shape = (2-vp)/(vp-1)
    theta = phi*(vp-1)*mean**(vp-1)
    y = rng.gamma(rng.poisson(lam)*shape,theta)
    y[0] = 0.  # Explicitly exercise the finite zero-response deviance.
    model = sm.GLM(y,d,family=fam,offset=off,freq_weights=fw,var_weights=vw)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fit = model.fit(start_params=true,**opts)
    assert fit.converged and np.all(d@fit.params+off>0),case
    g1 = (rng.permutation(np.arange(n)%9)*11-59).astype(np.int32)
    g2 = (rng.permutation(np.arange(n)%7)*17-83).astype(np.int32)
    active = fw>0
    ma = sm.GLM(y[active],d[active],family=fam,offset=off[active],
                freq_weights=fw[active],var_weights=vw[active])
    bread = np.linalg.inv(-ma.hessian(fit.params,scale=1.))
    raw = np.zeros_like(d); raw[active] = ma.score_obs(fit.params,scale=1.)
    score = np.zeros_like(d); score[active] = raw[active]/np.sqrt(fw[active,None])
    covs = [sw.cov_white_simple((score,bread),use_correction=False),
            sw.cov_hac_simple((score,bread),nlags=3,use_correction=False),
            sw.cov_hac_simple((score,bread),nlags=3,weights_func=sw.weights_uniform,use_correction=True),
            sw.cov_cluster((raw,bread),g1,use_correction=True),
            sw.cov_cluster((raw,bread),g1,use_correction=False),
            sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=True)[0],
            sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=False)[0]]
    if active.all():
        specs = [('HC0',{}),('HC1',{}),('HC2',{}),('HC3',{}),
                 ('HAC',{'maxlags':3}),('HAC',{'maxlags':3,'kernel':'uniform','use_correction':True}),
                 ('cluster',{'groups':g1}),('cluster',{'groups':g1,'use_correction':False}),
                 ('cluster',{'groups':np.column_stack((g1,g2))}),
                 ('cluster',{'groups':np.column_stack((g1,g2)),'use_correction':False})]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            for (ct,kws),expected in zip(specs,[covs[0]]*4+covs[1:]):
                actual = model.fit(start_params=fit.params,cov_type=ct,cov_kwds=kws,**opts)
                np.testing.assert_allclose(actual.cov_params(),expected,rtol=2e-8,atol=1e-11)
                direct += 1
    # Analytic average derivative and Jacobian, also valid with fixed offsets.
    eta = d@fit.params+off
    deriv = link.inverse_deriv(eta)
    curv = link.inverse_deriv2(eta)
    ame = fit.params[1:]*deriv.mean()
    jac = fit.params[1:,None]*(curv[:,None]*d).mean(axis=0)
    jac[:,1:] += np.eye(k-1)*deriv.mean()
    mcov = jac@fit.cov_params()@jac.T
    # Direct unweighted zero-offset upstream marginal-effects comparison.
    if mode==0:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            m = sm.GLM(y,d,family=fam).fit(start_params=fit.params,**opts).get_margeff()
        np.testing.assert_allclose(m.margeff,ame,atol=1e-10,rtol=1e-9)
        np.testing.assert_allclose(m.margeff_cov,mcov,atol=1e-10,rtol=1e-8)
    rows.append(((n,x.shape[1],k,int(add),mode,lid,vp,a),y,x,off,fw,vw,g1,g2,true,fit,covs,ame,mcov))

def put(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel(order='F'))+'\n')

with (ROOT/'test/fixtures/glm_tweedie_links_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,fw,vw,g1,g2,true,fit,covs,ame,mcov in rows:
        put(f,meta)
        for a in (y,x,off,fw,vw,g1,g2,true,fit.params,fit.cov_params(),fit.bse,fit.tvalues,fit.pvalues,
                  fit.fittedvalues,fit.resid_response,fit.scale*fit.fittedvalues**meta[-2]/vw,
                  [fit.deviance,fit.pearson_chi2,fit.df_resid,fit.scale],*covs,ame,mcov):
            put(f,a)
print(f'Wrote {len(rows)} cases; {direct} direct statsmodels robust covariance checks')
