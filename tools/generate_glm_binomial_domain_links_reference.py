#!/usr/bin/env python3
"""Weighted probability-constrained binomial GLM reference fits, statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3812026)
links = (sm.families.links.Identity, sm.families.links.Log, sm.families.links.LogC)
opts = dict(tol=1e-13, maxiter=400, tol_criterion='params', atol=1e-13, rtol=1e-13)
rows = []
direct = 0
max_score = 0.
for li, link in enumerate(links, 1):
    for form in range(3):
        for mode in range(8):
            n = 96 + 2*mode
            kp = 2 + mode%2
            add = mode%2 == 0
            d = np.column_stack([np.ones(n), rng.uniform(-1, 1, (n,kp-1))])
            x = d[:,1:] if add else d
            off = rng.uniform(-.06,.06,n) if mode else np.zeros(n)
            fw = rng.integers(1,5,n).astype(float)
            vw = np.exp(rng.uniform(-.7,.7,n))
            if mode in (0,1): fw[:] = 1.
            if mode in (0,2): vw[:] = 1.
            if mode in (4,6): fw[::7] = 0.
            if mode in (5,6,7): fw *= .43
            fam = sm.families.Binomial(link=link())
            true_beta = np.array([.48,-.13,.08])[:kp] if li == 1 else np.array([-.75,-.16,.10])[:kp]
            mu = fam.link.inverse(d@true_beta+off)
            trials = rng.integers(3,18,n) if form else np.ones(n,dtype=int)
            successes = rng.binomial(trials,mu)
            if form==1:
                y = np.column_stack([successes,trials-successes])
                ym = y
            else:
                y = successes/trials
                ym = np.column_stack([y,np.zeros(n)])
                if form==2: vw *= trials
            nt = trials if form==1 else np.ones(n)
            model = sm.GLM(y,d,family=fam,offset=off,freq_weights=fw,var_weights=vw)
            fit = model.fit(start_params=true_beta,**opts)
            assert np.all((fit.fittedvalues>0)&(fit.fittedvalues<1)), (li,form,mode)
            assert np.max(np.abs(model.score(fit.params,scale=1.))) < 1e-7
            assert fit.converged, (li,form,mode)
            active = fw>0
            ma = sm.GLM(y[active],d[active],family=sm.families.Binomial(link=link()),offset=off[active],
                        freq_weights=fw[active],var_weights=vw[active])
            # Zero-frequency upstream observed Hessian divides by zero; active-row limit.
            bread = np.linalg.inv(-ma.hessian(fit.params,scale=1.))
            expected = np.linalg.inv(-ma.hessian(fit.params,scale=1.,observed=False))
            np.testing.assert_allclose(fit.cov_params(),expected,rtol=1e-8,atol=1e-11)
            max_score=max(max_score,np.max(np.abs(ma.score(fit.params,scale=1.))))
            raw = np.zeros_like(d)
            raw[active] = ma.score_obs(fit.params,scale=1.)
            score = np.zeros_like(d)
            score[active] = raw[active]/np.sqrt(fw[active,None])
            g1 = (rng.permutation(np.arange(n)%13)*11-59).astype(np.int32)
            g2 = (rng.permutation(np.arange(n)%11)*17-83).astype(np.int32)
            covs = [expected, sw.cov_white_simple((score,bread),use_correction=False),
                    sw.cov_hac_simple((score,bread),nlags=3,use_correction=False),
                    sw.cov_hac_simple((score,bread),nlags=3,weights_func=sw.weights_uniform,use_correction=True),
                    sw.cov_cluster((raw,bread),g1,use_correction=True),
                    sw.cov_cluster((raw,bread),g1,use_correction=False),
                    sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=True)[0],
                    sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=False)[0]]
            if active.all():
                specs=[('HC0',{}),('HC1',{}),('HC2',{}),('HC3',{}),
                       ('HAC',{'maxlags':3}),('HAC',{'maxlags':3,'kernel':'uniform','use_correction':True}),
                       ('cluster',{'groups':g1}),('cluster',{'groups':g1,'use_correction':False}),
                       ('cluster',{'groups':np.column_stack((g1,g2))}),
                       ('cluster',{'groups':np.column_stack((g1,g2)),'use_correction':False})]
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    for (ct,kw),cv in zip(specs,[covs[1]]*4+covs[2:]):
                        rf=model.fit(start_params=fit.params,cov_type=ct,cov_kwds=kw,**opts)
                        np.testing.assert_allclose(rf.cov_params(),cv,rtol=1e-7,atol=1e-10)
                        direct+=1
            fitted=fit.fittedvalues
            diag=[fit.llf,fit.deviance,fit.pearson_chi2,fit.aic,fit.bic_llf,fit.df_resid,sum(fw)]
            # New-design predictions omit training offsets unless explicitly supplied.
            preds=fam.link.inverse(d@fit.params)
            rows.append(((li,form,mode,n,x.shape[1],kp,int(add)),ym,x,off,fw,vw,nt,g1,g2,
                         fit.params,diag,fitted,fit.resid_response,fitted*(1-fitted)/(vw*nt),preds,covs))

def line(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a))+'\n')

with (ROOT/'test/fixtures/glm_binomial_domain_links_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,fw,vw,nt,g1,g2,beta,diag,mu,resid,var,pred,covs in rows:
        line(f,meta)
        for col in y.T: line(f,col)
        for a in (off,fw,vw,nt,g1,g2): line(f,a)
        for row in x: line(f,row)
        for a in (beta,diag,mu,resid,var,pred): line(f,a)
        for cv in covs:
            for row in cv: line(f,row)
print(f'{len(rows)} reference datasets, {direct} direct robust fits; max absolute score {max_score:.4g}')
