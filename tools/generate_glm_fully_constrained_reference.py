#!/usr/bin/env python3
"""Offset-only GLM diagnostics, using upstream family/score/likelihood equations.

Statsmodels 0.14.6 cannot fit a design with zero columns through fit_constrained.
Evaluate the known coefficients directly; use the effective residual df (sum of
frequency weights) when estimating scale. Compare LR to an unrestricted fit.
"""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from scipy.stats import chi2
from generate_glm_general_influence_reference import specs, links
from generate_glm_general_constrained_reference import mixture_ll

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
rng = np.random.default_rng(401)


def generate():
    cases = []
    for fam, cls, names in specs:
        for ilink, name in enumerate(names):
            for mode in range(4):
                n, k = 37, 3
                x = np.column_stack([np.ones(n), rng.uniform(-1, 1, (n, k-1))])
                alpha, lp = .7, .7 if ilink % 2 else -.5
                vp = [0.5, 1.5, 2., 1.5 if ilink % 2 else 3.1][mode] if fam == 'tweedie' else 1.5
                eql = fam == 'tweedie' and mode == 3 and vp == 1.5
                link = L.Power(lp) if name == 'power' else L.NegativeBinomial(alpha=alpha) if name == 'negative_binomial' else links[name]()
                kw = {'alpha': alpha} if fam == 'negative_binomial' else {'var_power': vp, 'eql': eql} if fam == 'tweedie' else {}
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    family = cls(link=link, **kw)
                    center = .45 if fam == 'binomial' or name == 'cloglog' else 1.6
                    if fam == 'gaussian' and name == 'inverse' and mode >= 2:
                        center = -1.6
                    beta = np.array([float(link(center)), .035, -.025])
                    off = rng.uniform(-.01,.01,n) if mode else np.zeros(n)
                    eta = x@beta+off
                    mu = link.inverse(eta)
                    y = mu + rng.uniform(-.18,.18,n)*abs(mu)
                    fw = np.ones(n) if mode == 0 else rng.uniform(.5,2.5,n) if mode == 2 else rng.integers(1,4,n).astype(float)
                    vw = np.ones(n) if mode == 0 else rng.uniform(.5,2.,n)
                    if mode >= 2:
                        fw[::11] = 0
                    trials = np.ones(n)
                    endog = y.copy()
                    if fam == 'binomial' and mode:
                        trials = rng.integers(40,100,n).astype(float)
                        successes = np.rint(y*trials)
                        y = successes/trials
                        endog = np.column_stack([successes,trials-successes])
                    scale_arg = [None, .15, 'X2', 'dev'][mode]
                    model = sm.GLM(endog,x,family=family,offset=off,freq_weights=fw,var_weights=vw)
                    model.df_resid = fw.sum()
                    model.scaletype = scale_arg
                    phi = float(model.estimate_scale(mu))
                    dev = family.deviance(y,mu,vw,fw)
                    pearson = np.sum(fw*vw*trials*(y-mu)**2/family.variance(mu))
                    if fam == 'tweedie' and vp == 1.5 and not eql:
                        ll = mixture_ll(y,mu,vp,phi,fw,vw)
                    else:
                        ll = model.loglike(beta,scale=pearson/fw.sum() if fam=='gaussian' and name=='identity' else phi)
                    # Expected-information score statistic, evaluated at fixed beta.
                    s = model.score(beta,scale=phi)
                    info = -model.hessian(beta,scale=phi,observed=False)
                    stat = s @ np.linalg.solve(info,s)
                    pval = chi2.sf(stat,k)
                    # Separate model for unrestricted comparison (ordinary residual df).
                    full = sm.GLM(endog,x,family=family,offset=off,freq_weights=fw,var_weights=vw)
                    opts = {} if scale_arg is None else {'scale':scale_arg}
                    un = full.fit(start_params=beta,tol=1e-10,maxiter=500,**opts)
                    assert un.converged, (fam,name,mode)
                    ull = mixture_ll(y,un.fittedvalues,vp,un.scale,fw,vw) if fam=='tweedie' and vp==1.5 and not eql else un.llf
                    avail = np.isfinite(ll) and np.isfinite(ull) and not eql and ull>=ll-1e-8*(1+abs(ll))
                    lr = max(0.,2*(ull-ll)) if avail else np.nan
                    lr_p = chi2.sf(lr,k) if avail else np.nan
                    # Nontrivial dense full-rank restrictions, not simply an identity matrix.
                    r = np.array([[1.,.25,-.1],[.2,1.,.4],[-.3,.1,1.]])
                    q = r@beta
                    diag = [phi,fw.sum(),dev,pearson,ll,-2*ll,stat,pval,ull,lr,lr_p]
                    cases.append((fam,name,mode,n,k,vp,lp,alpha,int(eql),int(avail),[y,off,fw,vw,trials,beta,x,r,q,mu,diag]))
    path=ROOT/'test/fixtures/glm_fully_constrained_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,name,mode,n,k,vp,lp,alpha,eql,avail,arrays in cases:
            f.write(f'{fam} {name} {mode} {n} {k} {vp:.17g} {lp:.17g} {alpha:.17g} {eql} {avail}\n')
            for a in arrays:
                a=np.asarray(a)
                np.savetxt(f,a.reshape(1,-1) if a.ndim==1 else a,fmt='%.17g')
    print(f'{len(cases)} direct fixed-predictor diagnostics and expected-information score references')


if __name__=='__main__':
    generate()
