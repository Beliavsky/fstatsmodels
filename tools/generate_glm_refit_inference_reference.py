#!/usr/bin/env python3
"""Selected-model GLM inference: reduced-model statsmodels 0.14.6 references.

The third column has a sufficiently large L1 penalty to exclude it; the
first two columns remain selected. Robust covariances are independently
assembled from upstream score and Hessian, including zero-frequency rows.
"""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.stats import sandwich_covariance as sw
from generate_glm_general_influence_reference import links, specs

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
rng = np.random.default_rng(4002026)
alpha = .7
opts = dict(maxiter=500, tol=1e-13, atol=1e-13, rtol=1e-13, tol_criterion='params')

def put(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel(order='F'))+'\n')

def expand(a):
    result=np.zeros((3,3)); result[:2,:2]=a
    return result

rows=[]; direct=0
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for fam, cls, names in specs:
        for ilink,name in enumerate(names):
            lp=.7 if ilink%2 else -.5
            for mode,scale in enumerate((.37,'X2','dev')):
                n=72
                x=np.column_stack([np.ones(n),rng.uniform(-1,1,(n,2))])
                off=rng.uniform(-.006,.006,n)
                p=1.5
                link=L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=alpha) if name=='negative_binomial' else links[name]()
                kwargs={'alpha':alpha} if fam=='negative_binomial' else {'var_power':p} if fam=='tweedie' else {}
                make=lambda: cls(link=link,**kwargs)
                center=.45 if fam=='binomial' or name=='cloglog' else 1.7
                if fam=='gaussian' and name=='inverse' and mode==2: center=-1.7
                beta=np.array([float(link(center)),.085,0.])
                mu=link.inverse(x@beta+off)
                y=mu+rng.uniform(-.18,.18,n)*abs(mu)
                nt=np.ones(n); endog=y.copy()
                if fam=='binomial' and mode:
                    nt=rng.integers(25,80,n).astype(float)
                    successes=np.rint(y*nt)
                    y=successes/nt; endog=np.column_stack([successes,nt-successes])
                fw=np.ones(n); vw=np.ones(n)
                if mode==1:
                    fw=rng.uniform(.5,2.5,n); vw=rng.uniform(.6,1.8,n)
                elif mode==2:
                    fw=rng.integers(1,4,n).astype(float); fw[::9]=0; vw=rng.uniform(.6,1.8,n)
                m=sm.GLM(endog,x[:,:2],family=make(),offset=off,freq_weights=fw,var_weights=vw)
                fit=m.fit(start_params=beta[:2],scale=scale,**opts)
                assert fit.converged and fit.scale>0 and (fam=='tweedie' or np.isfinite(fit.llf)),(fam,name,mode,fit.converged,fit.scale,fit.llf)
                active=fw>0
                active_model=sm.GLM(endog[active],x[active,:2],family=make(),offset=off[active],
                                    freq_weights=fw[active],var_weights=vw[active])
                bread=np.linalg.inv(-active_model.hessian(fit.params,scale=1.))
                raw=np.zeros((n,2)); raw[active]=active_model.score_obs(fit.params,scale=1.)
                score=np.zeros_like(raw); score[active]=raw[active]/np.sqrt(fw[active,None])
                g1=np.arange(n)//6; g2=np.arange(n)%7
                covs=[fit.cov_params(),sw.cov_white_simple((score,bread),use_correction=False),
                      sw.cov_hac_simple((score,bread),nlags=3,use_correction=True),
                      sw.cov_hac_simple((score,bread),nlags=2,use_correction=False,weights_func=sw.weights_uniform),
                      sw.cov_cluster((raw,bread),g1,use_correction=True),
                      sw.cov_cluster_2groups((raw,bread),g1,g2,use_correction=True)[0]]
                if mode!=2:
                    for (ct,kw),ref in zip([('HC0',{}),('HAC',dict(maxlags=3,use_correction=True)),
                        ('HAC',dict(maxlags=2,kernel='uniform',use_correction=False)),
                        ('cluster',dict(groups=g1,use_correction=True)),
                        ('cluster',dict(groups=np.column_stack([g1,g2]),use_correction=True))],covs[1:]):
                        cf=m.fit(start_params=fit.params,scale=scale,cov_type=ct,cov_kwds=kw,**opts)
                        np.testing.assert_allclose(cf.cov_params(),ref,rtol=2e-8,atol=1e-11)
                        direct+=1
                # Tweedie reference: evaluate independently with a Poisson-gamma mixture,
                # avoiding occasional loss of accuracy in scipy.special.wright_bessel.
                ll=fit.llf
                if fam=='tweedie':
                    from scipy.special import gammaln, logsumexp
                    ll=0.
                    for yi, mui, fi, vi in zip(y,fit.fittedvalues,fw,vw):
                        if fi==0: continue
                        phi=fit.scale/vi
                        lam=mui**(2-p)/(phi*(2-p)); shape=(2-p)/(p-1); theta=phi*(p-1)*mui**(p-1)
                        # Saturated-density modal count, with very generous tail bound.
                        center_n=yi**(2-p)/(phi*(2-p))
                        js=np.arange(1,max(100,int(center_n+30*np.sqrt(center_n+1)+100))+1,dtype=float)
                        ll+=fi*logsumexp(-lam+js*np.log(lam)-gammaln(js+1)+(js*shape-1)*np.log(yi)-yi/theta-
                                         js*shape*np.log(theta)-gammaln(js*shape))
                d=[fit.scale,fit.df_resid,fit.deviance,fit.pearson_chi2,ll,-2*ll+4.,-2*ll+2*np.log(fw.sum())]
                rows.append((fam,name,mode,n,p,lp,y,x,off,fw,vw,nt,beta,np.r_[fit.params,0.],fit.fittedvalues,d,*map(expand,covs)))
with (ROOT/'test/fixtures/glm_refit_inference_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    for fam,name,mode,n,p,lp,*arrays in rows:
        f.write(f'{fam} {name} {mode} {n} {p} {lp}\n')
        for a in arrays: put(f,a)
print(f'{len(rows)} reduced-model reference datasets, {direct} direct robust covariance comparisons')
