#!/usr/bin/env python3
"""Restricted GLM references from independent SVD and statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
from scipy.linalg import null_space
from scipy.special import gammaln, logsumexp
from scipy.stats import chi2
import statsmodels.api as sm
from generate_glm_general_influence_reference import specs, links

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
rng = np.random.default_rng(396)


def mixture_ll(y, mu, p, phi, fw, vw):
    # Independent compound Poisson gamma sum, moderate intensities only.
    disp = phi / vw
    q, a = 2-p, (2-p)/(p-1)
    lam = mu**q/(disp*q)
    vals = -lam.copy()
    for i in np.flatnonzero((y > 0) & (fw > 0)):
        center = y[i]**q/(disp[i]*q)
        j = np.arange(1, int(max(100, center+20*np.sqrt(center)+100))+1.)
        t = y[i]/(disp[i]*(p-1)*mu[i]**(p-1))
        vals[i] = logsumexp(j*np.log(lam[i])-gammaln(j+1)+j*a*np.log(t)-gammaln(j*a))-lam[i]-t-np.log(y[i])
    return fw @ vals


def generate():
    cases = []
    direct = 0
    for fam, cls, names in specs:
        for ilink, name in enumerate(names):
            for mode in range(3):
                n, k = 48, 4
                x = np.column_stack([np.ones(n), rng.uniform(-1, 1, (n, k-1))])
                alpha, vp = .7, [1., 1.5, 3.1][mode] if fam == 'tweedie' else 1.5
                lp = .7 if ilink % 2 else -.5
                link = L.Power(lp) if name == 'power' else L.NegativeBinomial(alpha=alpha) if name == 'negative_binomial' else links[name]()
                kw = {'alpha': alpha} if fam == 'negative_binomial' else {'var_power': vp} if fam == 'tweedie' else {}
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    family = cls(link=link, **kw)
                    center = .45 if fam == 'binomial' or name == 'cloglog' else 1.6
                    if fam == 'gaussian' and name == 'inverse' and mode == 2:
                        center = -1.6
                    beta = np.array([float(link(center)), .035, -.025, .015])
                    off = rng.uniform(-.01,.01,n) if mode else np.zeros(n)
                    mu = link.inverse(x@beta+off)
                    y = mu + rng.uniform(-.16,.16,n)*abs(mu)
                    fw = np.ones(n) if mode == 0 else rng.uniform(.5,2.5,n)
                    vw = np.ones(n) if mode == 0 else rng.uniform(.5,2.,n)
                    if mode == 2:
                        fw[::11] = 0
                    trials = np.ones(n)
                    endog = y.copy()
                    if fam == 'binomial' and mode:
                        trials = rng.integers(40,100,n).astype(float)
                        successes = np.rint(y*trials)
                        y = successes/trials
                        endog = np.column_stack([successes,trials-successes])
                    # One general equality, and in two modes a second fixed coordinate.
                    R = np.array([[0.,1.,-1.,0.]])
                    q = np.array([.09])
                    if mode:
                        R = np.vstack([R,[0.,0.,0.,1.]])
                        q = np.r_[q,.025]
                    z = null_space(R)
                    part = np.linalg.lstsq(R,q,rcond=None)[0]
                    reduced = x@z
                    fixed = off+x@part
                    start = z.T@(beta-part)
                    start_full = part+z@start
                    cov = 'HC0' if mode == 1 else 'nonrobust'
                    scale_kw = {'scale': .25} if fam == 'tweedie' and mode == 1 else {}
                    m = sm.GLM(endog,reduced,family=family,offset=fixed,freq_weights=fw,var_weights=vw)
                    red = m.fit(start_params=start,tol=1e-12,maxiter=500,cov_type=cov,**scale_kw)
                    assert red.converged,(fam,name,mode)
                    b = part+z@red.params
                    vc = z@red.cov_params()@z.T
                    extra_covs = []
                    if mode == 1:
                        g1, g2 = np.arange(n)//4, np.arange(n)%6
                        opts = [('HC3',{}), ('HAC',{'maxlags':3}),
                                ('HAC',{'maxlags':3,'kernel':'uniform','use_correction':True}),
                                ('cluster',{'groups':g1,'use_correction':True}),
                                ('cluster',{'groups':np.column_stack([g1,g2]),'use_correction':False})]
                        for ctype, ck in opts:
                            other = m.fit(start_params=red.params,tol=1e-12,maxiter=500,
                                          cov_type=ctype,cov_kwds=ck,**scale_kw)
                            extra_covs.append(z@other.cov_params()@z.T)
                    # Explicit upstream fit_constrained sometimes loses grouped trials, since it reconstructs
                    # a GLM from already converted proportions. Do not use that path for grouped counts.
                    full = sm.GLM(endog,x,family=family,offset=off,freq_weights=fw,var_weights=vw)
                    un = full.fit(start_params=b,tol=1e-12,maxiter=500,**scale_kw)
                    assert un.converged,(fam,name,mode,'unrestricted')
                    if not (fam == 'binomial' and mode):
                        cf = full.fit_constrained((R,q),start_params=start_full,tol=1e-12,maxiter=500,cov_type=cov,**scale_kw)
                        np.testing.assert_allclose(cf.params,b,rtol=1e-7,atol=1e-8,err_msg=str((fam,name,mode)))
                        np.testing.assert_allclose(cf.cov_params(),vc,rtol=1e-6,atol=1e-9)
                        direct += 1
                    if fam == 'tweedie' and mode == 1:
                        ll = mixture_ll(y,red.fittedvalues,vp,red.scale,fw,vw)
                        ull = mixture_ll(y,un.fittedvalues,vp,un.scale,fw,vw)
                    else:
                        ll, ull = red.llf, un.llf
                    if np.isfinite(ll) and np.isfinite(ull) and ull >= ll-1e-8*(1+abs(ll)):
                        lr = max(0.,2*(ull-ll)); pv = chi2.sf(lr,len(q)); avail = 1
                    else:
                        lr, pv, avail = np.nan,np.nan,0
                    aic = -2*ll+2*z.shape[1]; bic = -2*ll+np.log(fw.sum())*z.shape[1]
                    diagnostics = [red.scale,red.df_resid,red.deviance,red.pearson_chi2,ll,aic,bic,ull,lr,pv]
                    cases.append((fam,name,mode,n,k,len(q),vp,lp,alpha,avail,cov,
                                  [y,off,fw,vw,trials,start_full,x,R,q,b,vc,red.fittedvalues,diagnostics,*extra_covs]))
    path = ROOT/'test/fixtures/glm_general_constrained_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,name,mode,n,k,m,vp,lp,alpha,avail,cov,arrays in cases:
            f.write(f'{fam} {name} {mode} {n} {k} {m} {vp:.17g} {lp:.17g} {alpha:.17g} {avail} {cov}\n')
            for a in arrays:
                a=np.asarray(a)
                np.savetxt(f,a.reshape(1,-1) if a.ndim==1 else a,fmt='%.17g')
    print(f'{len(cases)} transformed-design references; {direct} direct upstream constrained comparisons')


if __name__ == '__main__':
    generate()
