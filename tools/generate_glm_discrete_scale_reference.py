#!/usr/bin/env python3
"""Discrete-family GLM scale references, statsmodels 0.14.6.

Use transformed designs for grouped-binomial constraints and active-row
sandwich scores for zero frequencies.  Preserve physical HAC row order.
"""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw
from generate_glm_general_influence_reference import links

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
rng = np.random.default_rng(3992026)
alpha = .7
specs = [('binomial', sm.families.Binomial, name, 1.) for name in
         ('logit','probit','cloglog','loglog','cauchit','identity','log','logc')]
specs += [('poisson',sm.families.Poisson,name,1.) for name in ('log','identity','sqrt')]
specs += [('negative_binomial',sm.families.NegativeBinomial,name,p) for name,p in
          [('log',1.),('identity',1.),('cloglog',1.),('negative_binomial',1.),('power',.5),('power',-1.),('power',1.6)]]
opts = dict(maxiter=500, tol=1e-13, atol=1e-13, rtol=1e-13, tol_criterion='params')


def make_family(factory, name, p):
    link = L.Power(p) if name=='power' else L.NegativeBinomial(alpha=alpha) if name=='negative_binomial' else links[name]()
    return factory(link=link, **({'alpha':alpha} if factory is sm.families.NegativeBinomial else {}))


def sandwich(fam, endog, x, off, fw, vw, beta):
    active=fw>0
    m=sm.GLM(endog[active],x[active],family=fam(),offset=off[active],freq_weights=fw[active],var_weights=vw[active])
    bread=np.linalg.inv(-m.hessian(beta,scale=1.))
    raw=np.zeros_like(x)
    raw[active]=m.score_obs(beta,scale=1.)
    score=np.zeros_like(x)
    score[active]=raw[active]/np.sqrt(fw[active,None])
    g1=np.arange(len(x))//5
    g2=np.arange(len(x))%7
    return [sw.cov_white_simple((score,bread),use_correction=False),
            sw.cov_hac_simple((score,bread),nlags=3,use_correction=True,weights_func=sw.weights_uniform),
            sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=False)[0]]


def diagnostics(fit):
    return [fit.scale,fit.df_resid,fit.deviance,fit.pearson_chi2,fit.llf,fit.aic,fit.bic_llf]


def put(f, a):
    f.write(' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel(order='F'))+'\n')


rows=[]; direct=0; constraints=0
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for fam,factory,name,p in specs:
        make=lambda: make_family(factory,name,p)
        for mode in range(3):
            n=65+mode*5
            x=np.column_stack([np.ones(n),rng.uniform(-1,1,(n,2))])
            off=rng.uniform(-.008,.008,n)
            link=make().link
            center=.45 if fam=='binomial' or name=='cloglog' else 2.0
            beta=np.array([float(link(center)),.025,-.018])
            mu=link.inverse(x@beta+off)
            y=mu+rng.uniform(-.2,.2,n)*mu
            nt=np.ones(n)
            endog=y.copy()
            if fam=='binomial' and mode:
                nt=rng.integers(10,70,n).astype(float)
                success=np.rint(y*nt)
                endog=np.column_stack([success,nt-success]);y=success/nt
            fw=np.ones(n);vw=np.ones(n)
            if mode==1:
                fw=rng.uniform(.5,2.5,n);vw=rng.uniform(.6,1.8,n)
            elif mode==2:
                fw=rng.integers(1,4,n).astype(float);fw[::9]=0
                vw=rng.uniform(.6,1.8,n)
            r=np.array([[0.,0.,1.]])
            q=np.array([beta[-1]+.012])
            z=np.eye(3)[:,:2]
            roff=off+x[:,2]*q[0]
            for scode,scale in enumerate(('X2','dev',.37),1):
                m=sm.GLM(endog,x,family=make(),offset=off,freq_weights=fw,var_weights=vw)
                fit=m.fit(start_params=beta,scale=scale,**opts)
                assert fit.converged and fit.scale>0 and np.isfinite(fit.llf),(fam,name,mode,scale)
                covs=sandwich(make,endog,x,off,fw,vw,fit.params)
                if mode!=2:
                    g1=np.arange(n)//5;g2=np.arange(n)%7
                    for (ct,kw),ref in zip([('HC0',{}),('HAC',dict(maxlags=3,kernel='uniform',use_correction=True)),
                        ('cluster',dict(groups=np.column_stack([g1,g2]),use_correction=False))],covs):
                        cf=m.fit(start_params=fit.params,scale=scale,cov_type=ct,cov_kwds=kw,**opts)
                        np.testing.assert_allclose(cf.cov_params(),ref,rtol=2e-7,atol=1e-10)
                        direct+=1
                rm=sm.GLM(endog,x[:,:2],family=make(),offset=roff,freq_weights=fw,var_weights=vw)
                rf=rm.fit(start_params=beta[:2],scale=scale,**opts)
                assert rf.converged and rf.scale>0
                rb=np.r_[rf.params,q];rc=z@rf.cov_params()@z.T
                rhc=z@sandwich(make,endog,x[:,:2],roff,fw,vw,rf.params)[0]@z.T
                if not(fam=='binomial' and mode):
                    d=m.fit_constrained((r,q),start_params=beta,scale=scale,**opts)
                    np.testing.assert_allclose(d.params,rb,rtol=1e-7,atol=1e-9)
                    np.testing.assert_allclose(d.cov_params(),rc,rtol=1e-7,atol=1e-10)
                    constraints+=1
                rows.append((fam,name,mode,scode,n,p,y,x,off,fw,vw,nt,beta,fit.params,fit.cov_params(),
                             *covs,fit.fittedvalues,diagnostics(fit),q,rb,rc,rhc,rf.fittedvalues,diagnostics(rf)))
with (ROOT/'test/fixtures/glm_discrete_scale_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for fam,name,mode,scode,n,p,*arrays in rows:
        f.write(f'{fam} {name} {mode} {scode} {n} {p}\n')
        for a in arrays: put(f,a)
print(f'{len(rows)} ordinary and constrained references; {direct} direct robust covariance and {constraints} direct constrained comparisons')
