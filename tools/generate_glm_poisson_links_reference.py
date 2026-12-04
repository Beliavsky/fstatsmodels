#!/usr/bin/env python3
"""Positive-branch identity/sqrt Poisson GLMs, statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3792026)
opts = dict(tol=1e-13, maxiter=500, tol_criterion='params', atol=1e-13, rtol=1e-13)
rows = []
direct = 0
max_score = 0.
for li, link in enumerate((sm.families.links.Identity, sm.families.links.Sqrt), 1):
    for form in range(2):
        for mode in range(12):
            n = 80 + 3*mode
            kp = 2 + mode%2
            add = mode%3==0
            constant = mode%3!=2
            if constant:
                d = np.column_stack([np.ones(n),rng.uniform(-1,1,(n,kp-1))])
                truth = np.array([3.5 if li==1 else 2., .45, -.3])[:kp]
            else:
                d = rng.uniform(.65,1.35,(n,kp))
                truth = np.full(kp,(3.5 if li==1 else 2.)/kp)
            x = d[:,1:] if add else d
            off = rng.uniform(-.24,.24,n) if mode else np.zeros(n)
            fw = rng.integers(1,5,n).astype(float)
            vw = np.exp(rng.uniform(-.7,.7,n))
            wm = mode%8
            if wm in (0,1): fw[:] = 1.
            if wm in (0,2): vw[:] = 1.
            if wm in (4,6): fw[::7] = 0.
            if wm in (5,6,7): fw *= .43
            fam = sm.families.Poisson(link=link())
            mu = fam.link.inverse(d@truth+off)
            if form:
                vw *= rng.uniform(1.,5.,n)
                y = rng.poisson(vw*mu)/vw
            else:
                y = rng.poisson(mu).astype(float)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                model = sm.GLM(y,d,family=fam,offset=off,freq_weights=fw,var_weights=vw)
                fit = model.fit(start_params=truth,**opts)
                active = fw>0
                ma = sm.GLM(y[active],d[active],family=sm.families.Poisson(link=link()),offset=off[active],
                            freq_weights=fw[active],var_weights=vw[active])
            assert fit.converged and np.all(d@fit.params+off>0) and np.all(d@fit.params>0), (li,form,mode)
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
            preds=fam.link.inverse(d@fit.params)
            # Independent analytic Jacobian of the unweighted AME (offset fixed).
            idx=np.flatnonzero(np.ptp(d,axis=0)>0)
            jac=np.eye(kp)[idx]
            ame=fit.params[idx].copy()
            if li==2:
                avg=np.mean(d@fit.params+off)
                ame*=2*avg
                jac=2*avg*jac+2*fit.params[idx,None]*np.mean(d,axis=0)[None,:]
            mcov=jac@expected@jac.T
            if mode==0 and form==0:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    margin=sm.GLM(y,d,family=fam).fit(start_params=fit.params,**opts).get_margeff()
                np.testing.assert_allclose(margin.margeff,ame,rtol=1e-9,atol=1e-10)
                np.testing.assert_allclose(margin.margeff_cov,mcov,rtol=1e-7,atol=1e-10)
            rows.append(((li,form,mode,n,x.shape[1],kp,int(add),len(idx)),y,x,off,fw,vw,g1,g2,
                         fit.params,diag,fitted,fit.resid_response,fitted/vw,preds,covs,ame,mcov))

def line(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a))+'\n')

with (ROOT/'test/fixtures/glm_poisson_links_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for meta,y,x,off,fw,vw,g1,g2,beta,diag,mu,resid,var,pred,covs,ame,mcov in rows:
        line(f,meta)
        for a in (y,off,fw,vw,g1,g2): line(f,a)
        for row in x: line(f,row)
        for a in (beta,diag,mu,resid,var,pred): line(f,a)
        for cv in covs:
            for row in cv: line(f,row)
        line(f,ame)
        for row in mcov: line(f,row)
print(f'{len(rows)} reference datasets, {direct} direct robust fits; max absolute score {max_score:.4g}')
