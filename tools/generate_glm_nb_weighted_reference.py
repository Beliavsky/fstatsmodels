#!/usr/bin/env python3
"""Fixed-alpha NB2 GLM references, including score-based robust inference."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3832026)
rows = []
direct = 0
opts = dict(maxiter=500, tol=1e-13, tol_criterion='params', atol=1e-13, rtol=1e-13, scale=1.)
for case in range(64):
    n = 48 + 3*(case % 9)
    k = 2 + (case // 8) % 3
    add = case % 2 == 0
    d = np.column_stack([np.ones(n), rng.uniform(-1., 1., (n,k-1))])
    x = d[:, 1:] if add else d
    alpha = [0.035, .2, .7, 1.4, 2.5, .45, 1., .12][case//8]
    off = rng.uniform(-.3,.3,n)
    expo = np.exp(rng.uniform(-.5,.5,n))
    mode = case % 8
    fw = rng.integers(1, 4,n).astype(float)
    vw = np.exp(rng.uniform(-.8,.8,n))
    if mode in (0,1): fw[:] = 1.
    if mode in (0,2): vw[:] = 1.
    if mode in (4,6): fw[::7] = 0.
    if mode in (5,6,7): fw *= .43
    if mode == 7: vw[:] = 1.
    mu = np.exp(d @ np.array([.8, -.4, .25, -.12])[:k]+off+np.log(expo))
    y = rng.negative_binomial(1./alpha, 1./(1.+alpha*mu)).astype(float)
    # Statsmodels accepts nonnegative real responses. This is a GLM
    # estimating model; the likelihood is not a continuous probability density.
    if case//8 % 2: y /= rng.uniform(.7,1.5,n)
    fam = sm.families.NegativeBinomial(alpha=alpha)
    model = sm.GLM(y,d,family=fam,offset=off,exposure=expo,freq_weights=fw,var_weights=vw)
    fit = model.fit(**opts)
    assert fit.converged
    g1 = (rng.permutation(np.arange(n)%11)*11-59).astype(np.int32)
    g2 = (rng.permutation(np.arange(n)%7)*17-83).astype(np.int32)
    active = fw > 0
    # In upstream 0.14.6 the observed Hessian divides by iweights, and
    # HC/HAC divide by sqrt(freq). Use the active-row limit with zeros at
    # excluded rows, preserving the physical HAC and cluster structure.
    ma = sm.GLM(y[active],d[active],family=fam,offset=off[active],exposure=expo[active],
                freq_weights=fw[active],var_weights=vw[active])
    bread = np.linalg.inv(-ma.hessian(fit.params,scale=1.))
    raw = np.zeros_like(d)
    raw[active] = ma.score_obs(fit.params,scale=1.)
    score = np.zeros_like(d)
    score[active] = raw[active]/np.sqrt(fw[active,None])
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
    rows.append(((n,x.shape[1],k,int(add),mode,alpha),y,x,off,expo,fw,vw,g1,g2,fit,covs))

def put(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel(order='F'))+'\n')

with (ROOT/'test/fixtures/glm_nb_weighted_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,expo,fw,vw,g1,g2,fit,covs in rows:
        put(f,meta)
        for a in (y,x,off,expo,fw,vw,g1,g2,fit.params,fit.cov_params(),fit.bse,fit.tvalues,fit.pvalues,
                  fit.fittedvalues,fit.resid_response,fit.resid_pearson,fit.resid_deviance,
                  np.exp(-np.log1p(meta[-1]*fit.fittedvalues)/meta[-1]),
                  fit.fittedvalues*(1.+meta[-1]*fit.fittedvalues),
                  [fit.llf,fit.deviance,fit.pearson_chi2,fit.aic,fit.bic_llf,fit.df_resid],*covs):
            put(f,a)
print(f'Wrote {len(rows)} cases; {direct} direct statsmodels robust covariance checks')
