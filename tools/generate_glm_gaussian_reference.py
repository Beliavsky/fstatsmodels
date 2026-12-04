#!/usr/bin/env python3
"""Gaussian GLM identity/log/inverse, weighted fits and robust covariance."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3872026)
rows = []
direct = 0
for case in range(40):
    branch, mode = divmod(case, 8)
    lid = min(branch + 1, 3)
    link = [sm.families.links.Identity(), sm.families.links.Log(), sm.families.links.InversePower()][lid-1]
    fam = sm.families.Gaussian(link=link)
    n = 90 + case % 7 * 3
    k = 2 + case % 2
    add = case % 2 == 0
    d = np.column_stack([np.ones(n), rng.uniform(-1., 1., (n,k-1))])
    off = rng.uniform(-.02,.02,n)
    expo = np.ones(n)
    if lid == 2 and mode not in (0,1): expo = np.exp(rng.uniform(-.12,.12,n))
    if mode == 0: off[:] = 0.
    if branch == 0:
        true = np.array([-.1, 1.2, -.3])[:k]
    elif branch == 1:
        true = np.array([-.25,.30,-.15])[:k]
    elif branch == 2:
        true = np.array([.8,.15,-.07])[:k]
    elif branch == 3:
        true = np.array([-.8,.15,-.07])[:k]
    else:
        d[:,1] = np.sign(d[:,1])*(1.+np.abs(d[:,1]))
        true = np.array([.1,.8,.04])[:k]
    x = d[:,1:] if add else d
    fw = rng.integers(1,4,n).astype(float)
    vw = np.exp(rng.uniform(-.7,.7,n))
    if mode in (0,1): fw[:] = 1.
    if mode in (0,2): vw[:] = 1.
    if mode in (4,6): fw[::7] = 0.
    if mode in (5,6,7): fw *= .45
    if mode == 7: vw[:] = 1.
    fixed = .42 if mode in (3,6) else 0.
    opts = dict(maxiter=500,tol=1e-13,tol_criterion='params',atol=1e-13,rtol=1e-13)
    if fixed: opts['scale'] = fixed
    y = link.inverse(d@true+off+np.log(expo)) + rng.normal(0.,.24 if branch<2 else .09,n)/np.sqrt(vw)
    if branch == 1 and mode == 0: y[0] = -.08  # Gaussian log-link supports negative outcomes.
    model = sm.GLM(y,d,family=fam,offset=off,exposure=expo if lid==2 else None,freq_weights=fw,var_weights=vw)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fit = model.fit(start_params=true,**opts)
    assert fit.converged and np.isfinite(fit.llf),case
    if lid==3: assert np.all(np.sign(d@fit.params+off)==np.sign(d@true+off)),case
    g1 = (rng.permutation(np.arange(n)%9)*11-59).astype(np.int32)
    g2 = (rng.permutation(np.arange(n)%7)*17-83).astype(np.int32)
    active = fw>0
    ma = sm.GLM(y[active],d[active],family=fam,offset=(off+np.log(expo))[active],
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
    eta = d@fit.params+off+np.log(expo)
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
    rows.append(((n,x.shape[1],k,int(add),mode,lid,branch,fixed),y,x,off,expo,fw,vw,g1,g2,true,fit,covs,ame,mcov))

def put(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel(order='F'))+'\n')

with (ROOT/'test/fixtures/glm_gaussian_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,expo,fw,vw,g1,g2,true,fit,covs,ame,mcov in rows:
        put(f,meta)
        for a in (y,x,off,expo,fw,vw,g1,g2,true,fit.params,fit.cov_params(),fit.bse,fit.tvalues,fit.pvalues,
                  fit.fittedvalues,fit.resid_response,fit.scale/vw,
                  [fit.llf,fit.deviance,fit.pearson_chi2,fit.aic,fit.bic_llf,fit.df_resid,fit.scale],*covs,ame,mcov):
            put(f,a)
print(f'Wrote {len(rows)} cases; {direct} direct statsmodels robust covariance checks')
