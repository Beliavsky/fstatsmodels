#!/usr/bin/env python3
"""Non-log fixed-alpha NB2 GLM references and robust inference."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import DomainWarning
warnings.filterwarnings("ignore", category=DomainWarning)
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3842026)
rows = []
direct = 0
opts = dict(maxiter=500, tol=1e-13, tol_criterion='params', atol=1e-13, rtol=1e-13, scale=1.)
for case in range(64):
    n = 112 + 3*(case % 9)
    k = 2 + (case // 8) % 2
    add = case % 2 == 0
    d = np.column_stack([np.ones(n), rng.uniform(-1., 1., (n,k-1))])
    x = d[:, 1:] if add else d
    alpha = [.15, .6, 1.2, .35, .8, .45, 1., .12][case//8]
    lid = case // 8 + 1
    power = [1., 1., 1., .5, -1., -2., 1.6, .3][lid-1]
    link = [sm.families.links.Identity(), sm.families.links.CLogLog(),
            sm.families.links.NegativeBinomial(alpha=alpha),
            *[sm.families.links.Power(power=q) for q in [.5,-1.,-2.,1.6,.3]]][lid-1]
    off = rng.uniform(-.018,.018,n)
    expo = np.ones(n)
    mode = case % 8
    fw = rng.integers(1, 4,n).astype(float)
    vw = np.exp(rng.uniform(-.8,.8,n))
    if mode in (0,1): fw[:] = 1.
    if mode in (0,2): vw[:] = 1.
    if mode in (4,6): fw[::7] = 0.
    if mode in (5,6,7): fw *= .43
    if mode == 7: vw[:] = 1.
    # Moderate interior designs. For the cloglog link, the NB count
    # distribution is not truncated; its conditional mean is below one.
    target = .42 if lid == 2 else 1.8
    center = link(np.array([target]))[0]
    true_beta = np.array([center, .035*abs(center), -.025*abs(center)])[:k]
    mu = link.inverse(d@true_beta+off)
    # A mix of genuine counts and noninteger responses; the latter reduce
    # boundary-optimum incidence for the bounded or reciprocal link cases.
    if mode in (0, 2):
        y = rng.negative_binomial(1./alpha, 1./(1.+alpha*mu)).astype(float)
    else:
        y = mu*rng.uniform(.30,1.70,n)
        y[::11] = 0.
    fam = sm.families.NegativeBinomial(alpha=alpha,link=link)
    model = sm.GLM(y,d,family=fam,offset=off,freq_weights=fw,var_weights=vw)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fit = model.fit(start_params=true_beta,**opts)
    assert np.all(np.isfinite(fit.fittedvalues)) and np.all(fit.fittedvalues>0), case
    assert (lid != 2 or np.all(fit.fittedvalues<1)), case
    assert (lid != 3 or np.all(d@fit.params+off<0)), case
    assert (lid <= 3 or np.all(d@fit.params+off>0)), case
    assert fit.converged, case
    g1 = (rng.permutation(np.arange(n)%11)*11-59).astype(np.int32)
    g2 = (rng.permutation(np.arange(n)%7)*17-83).astype(np.int32)
    active = fw > 0
    # In upstream 0.14.6 the observed Hessian divides by iweights, and
    # HC/HAC divide by sqrt(freq). Use the active-row limit with zeros at
    # excluded rows, preserving the physical HAC and cluster structure.
    ma = sm.GLM(y[active],d[active],family=fam,offset=off[active],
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
    rows.append(((n,x.shape[1],k,int(add),mode,alpha,lid,power),y,x,off,expo,fw,vw,g1,g2,fit,covs))

def put(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel(order='F'))+'\n')

with (ROOT/'test/fixtures/glm_nb_links_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,expo,fw,vw,g1,g2,fit,covs in rows:
        put(f,meta)
        for a in (y,x,off,expo,fw,vw,g1,g2,fit.params,fit.cov_params(),fit.bse,fit.tvalues,fit.pvalues,
                  fit.fittedvalues,fit.resid_response,fit.resid_pearson,fit.resid_deviance,
                  np.exp(-np.log1p(meta[5]*fit.fittedvalues)/meta[5]),
                  fit.fittedvalues*(1.+meta[5]*fit.fittedvalues),
                  [fit.llf,fit.deviance,fit.pearson_chi2,fit.aic,fit.bic_llf,fit.df_resid],*covs):
            put(f,a)
print(f'Wrote {len(rows)} cases; {direct} direct statsmodels robust covariance checks')
