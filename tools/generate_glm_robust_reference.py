#!/usr/bin/env python3
"""Robust canonical GLM covariance references from statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3752026)
rows = []
direct = 0
# Bernoulli, grouped binomial, binomial proportions, Poisson counts, Poisson rates.
for family in range(5):
    for j in range(16):
        n = 55 + j * 3
        k = 2 + j % 2
        add = j % 2 == 0
        d = np.column_stack([np.ones(n), rng.uniform(-1., 1., (n, k-1))])
        x = d[:, 1:] if add else d
        off = rng.uniform(-.4, .4, n)
        if j % 8 == 0: off[:] = 0.
        expo = np.exp(rng.uniform(-.8, .8, n)) if family == 3 else np.ones(n)
        fw = rng.integers(1, 5, n).astype(float)
        vw = np.exp(rng.uniform(-1.2, 1.2, n))
        mode = j % 8
        if mode in (0,1): fw[:] = 1.
        if mode in (0,2): vw[:] = 1.
        if mode in (4,6): fw[::7] = 0.
        if mode in (5,6): fw *= .43
        if mode == 7: fw *= .73; vw[:] = 1.
        trials = np.ones(n)
        eta = d @ np.array([.25, -.5, .33])[:k] + off + np.log(expo)
        if family < 3:
            fam = sm.families.Binomial()
            mu = fam.link.inverse(eta)
            if family == 0:
                y = rng.binomial(1, mu).astype(float)
            else:
                counts = rng.integers(2, 21, n)
                successes = rng.binomial(counts, mu)
                if family == 1:
                    trials = counts.astype(float)
                    y = np.column_stack([successes, counts-successes])
                else:
                    y = successes / counts
                    vw *= counts
        else:
            fam = sm.families.Poisson()
            mu = np.exp(eta)
            if family == 3:
                y = rng.poisson(mu).astype(float)
            else:
                vw *= rng.uniform(1., 5., n)
                y = rng.poisson(mu*vw) / vw
        opts = dict(tol=1e-13, maxiter=300, tol_criterion='params', atol=1e-13, rtol=1e-13)
        model = sm.GLM(y,d,family=fam,offset=off,exposure=expo if family==3 else None,
                       freq_weights=fw,var_weights=vw)
        fit = model.fit(**opts)
        assert fit.converged, (family,j)
        g1 = (rng.permutation(np.arange(n)%13)*11-59).astype(np.int32)
        g2 = (rng.permutation(np.arange(n)%11)*17-83).astype(np.int32)
        active = fw > 0
        # statsmodels 0.14.6 divides by zero in observed information for zero
        # frequency; compute the active-row limit and retain zero score rows.
        ma = sm.GLM(y[active],d[active],family=fam,offset=off[active],
                    exposure=expo[active] if family==3 else None,
                    freq_weights=fw[active],var_weights=vw[active])
        bread = np.linalg.inv(ma.hessian(fit.params,scale=1.))
        np.testing.assert_allclose(bread,np.linalg.inv(ma.hessian(fit.params,scale=1.,observed=False)),
                                   rtol=1e-10,atol=1e-12)
        raw = np.zeros_like(d)
        raw[active] = ma.score_obs(fit.params,scale=1.)
        score = np.zeros_like(raw)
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
                    np.testing.assert_allclose(actual.cov_params(),expected,rtol=1e-8,atol=1e-11)
                    direct += 1
        ym = y if family==1 else np.column_stack((y,np.zeros(n)))
        rows.append(((family,n,x.shape[1],k,int(add),mode),ym,x,off,expo,fw,vw,trials,g1,g2,fit.params,covs))

def line(f, a):
    f.write(' '.join(format(float(v), '.17g') for v in np.ravel(a))+'\n')

with (ROOT/'test/fixtures/glm_robust_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,expo,fw,vw,trials,g1,g2,params,covs in rows:
        line(f,meta)
        for col in y.T: line(f,col)
        for a in (off,expo,fw,vw,trials,g1,g2): line(f,a)
        for row in x: line(f,row)
        line(f,params)
        for cov in covs:
            for row in cov: line(f,row)
print(f'Wrote {len(rows)} cases; {direct} direct GLMResults covariance checks')
