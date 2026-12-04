#!/usr/bin/env python3
"""Weighted probability-domain binomial elastic-net references (statsmodels 0.14.6).
Independent split-variable SLSQP with predictor constraints, score-root polishing, and direct upstream
fit_regularized/refit checks. Use physical n in the objective, dropping zero
frequency rows only from the upstream reference model.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, LinearConstraint
import statsmodels.api as sm

OUT = Path(__file__).resolve().parents[1] / 'test/fixtures/glm_binomial_domain_links_regularized_reference.dat'
LINKS = [sm.families.links.Identity, sm.families.links.Log, sm.families.links.LogC]
rng = np.random.default_rng(3822026)
cases = []
direct = different = ridge_direct = ridge_different = refits = 0
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for link_id, link_cls in enumerate(LINKS, 1):
        for fam in range(1, 4):
            for j in range(8):
                n, k = 240 + j, 5
                add = j % 2 == 0
                mode = j % 4
                refit = j not in (1, 4)
                l1 = [1., .55, 0., .8, 0., 1., .65, .8][j]
                scalar = j in (3, 4, 7)
                x = np.c_[np.ones(n), rng.uniform(-.6, .6, size=(n, k-1))]
                offset = rng.uniform(-.035, .035, n)
                center = .48 if link_id == 1 else -.72
                if j == 7: offset += center
                fw = rng.integers(1, 4, n).astype(float)
                vw = rng.uniform(.4, 2., n)
                if mode == 1:
                    fw = rng.uniform(.2, 2.7, n)
                elif mode == 2:
                    fw[::6] = 0.
                elif mode == 3:
                    fw[:] = 1.
                    vw[:] = 1.
                family = sm.families.Binomial(link=link_cls())
                eta = x @ np.array([center if j != 7 else 0., .13, -.09, 0., 0.]) + offset
                prob = family.link.inverse(eta)
                nt = np.ones(n)
                yy = np.zeros((n, 2))
                if fam == 2:
                    nt = rng.integers(2, 10, n).astype(float)
                    yy[:, 0] = rng.binomial(nt.astype(int), prob)
                    yy[:, 1] = nt - yy[:, 0]
                    y = yy[:, 0]/nt
                else:
                    y = rng.binomial(1 if fam == 1 else 7, prob)/(1 if fam == 1 else 7)
                    yy[:, 0] = y
                active = fw > 0
                endog = yy if fam == 2 else y
                def model_for(design):
                    return sm.GLM(endog[active], design[active], family=sm.families.Binomial(link=link_cls()),
                                  offset=offset[active], freq_weights=fw[active], var_weights=vw[active])
                model = model_for(x)
                a = np.full(k, .075 + .025*(j % 4))
                if not scalar:
                    a[0] = 0. if j % 2 == 0 else .01
                    a[1:] *= np.linspace(.65, 1.6, k-1)
                if j == 7:
                    a[:] = 100.  # exactly empty selected-model refit
                l, ridge = a*l1, a*(1-l1)
                start = np.array([center if j != 7 else 0., -.04, .03, 0., .01])
                lo, hi = (1e-9, 1-1e-9) if link_id == 1 else (np.log(1e-9), np.log1p(-1e-9))
                def feasible(b):
                    eta = x@b+offset
                    return np.all(np.isfinite(eta)) and np.all(eta>lo) and np.all(eta<hi)
                def smooth(b):
                    eta = x@b+offset
                    # SLSQP can evaluate trial points outside the constraint.
                    # Reject such trials without asking statsmodels for an invalid likelihood.
                    if not feasible(b):
                        delta = eta-np.clip(eta,lo+1e-10,hi-1e-10)
                        return 1e6+1e6*(delta@delta), 2e6*x.T@delta
                    return (-model.loglike(b, scale=1.)/n + .5*ridge@(b*b),
                            -model.score(b, scale=1.)/n + ridge*b)
                def split(z):
                    b = z[:k]-z[k:]
                    f, g = smooth(b)
                    return f+l@(z[:k]+z[k:]), np.r_[g+l, -g+l]
                opt = minimize(split, np.r_[np.maximum(start, 0), np.maximum(-start, 0)], jac=True,
                               method='SLSQP', bounds=[(0, None)]*(2*k),
                               constraints=[LinearConstraint(np.c_[x,-x],lo-offset,hi-offset)],
                               options={'ftol': 1e-13, 'maxiter': 1000})
                if not opt.success:
                    raise RuntimeError((link_id, fam, j, opt.message))
                b = opt.x[:k]-opt.x[k:]
                sel = (np.abs(b)>1e-6) | (l==0.)
                b[~sel] = 0.
                sign = np.sign(b[sel])
                if sel.any():
                    def embed(t):
                        v = np.zeros(k); v[sel] = t; return v
                    sol = root(lambda t: smooth(embed(t))[1][sel]+l[sel]*sign, b[sel], tol=1e-11)
                    b = embed(sol.x)
                assert feasible(b), (link_id, fam, j, b)
                grad = smooth(b)[1]
                err = np.max(np.where(b!=0, abs(grad+l*np.sign(b)), np.maximum(abs(grad)-l,0)))
                assert err < 2e-8, (link_id, fam, j, err, b)
                pll = model.loglike(b, scale=1.)
                penalty = l@abs(b)+.5*ridge@(b*b)
                # Direct upstream uses coordinate descent (L1) or BFGS (ridge).
                # Preserve alpha*n: upstream divides by the rows actually supplied.
                direct_fit = model.fit_regularized(alpha=a*n/active.sum(), L1_wt=l1,
                    start_params=start, maxiter=1000, cnvrg_tol=1e-12, zero_tol=1e-12)
                u = direct_fit.params
                if not feasible(u):
                    if l1==0: ridge_different += 1
                    else: different += 1
                    print(f'upstream outside domain link={link_id} family={fam} case={j}')
                elif np.allclose(u, b, rtol=3e-6, atol=3e-7):
                    if l1==0: ridge_direct += 1
                    else: direct += 1
                else:
                    excess = smooth(u)[0]+l@abs(u)-(smooth(b)[0]+l@abs(b))
                    assert excess >= -1e-10, (link_id, fam, j, excess)
                    if l1==0:
                        assert abs(excess) < 1e-8, (link_id, fam, j, excess)
                        ridge_different += 1
                    else: different += 1
                    print(f'upstream difference link={link_id} family={fam} case={j}: objective excess={excess:.8g}')
                final = b.copy(); cov = np.zeros((k,k)); m = int(sel.sum())
                if refit and m:
                    selected = model_for(x[:, sel])
                    fit = selected.fit(start_params=b[sel], tol=1e-13, maxiter=500)
                    # Polish upstream score to avoid relying on deviance stopping.
                    sol = root(lambda t: selected.score(t, scale=1.), fit.params, tol=1e-11)
                    assert np.max(abs(selected.score(sol.x, scale=1.))) < 1e-8
                    np.testing.assert_allclose(sol.x, fit.params, rtol=5e-6, atol=5e-7)
                    final[sel] = sol.x
                    assert feasible(final), (link_id,fam,j,final)
                    c = np.linalg.inv(-selected.hessian(sol.x, scale=1., observed=False))
                    np.testing.assert_allclose(c, fit.cov_params(), rtol=1e-5, atol=2e-7)
                    cov[np.ix_(sel,sel)] = c
                    refits += 1
                mu = family.link.inverse(x@final+offset)
                var = mu*(1-mu)
                ll = model.loglike(final, scale=1.)
                dev = model.family.deviance(y[active], mu[active], var_weights=vw[active], freq_weights=fw[active])
                pearson = np.sum(fw*vw*nt*(y-mu)**2/var)
                stats = [ll, dev, pearson, fw.sum(), pll, penalty, -pll/n+penalty]
                stats += [fw.sum()-m,-2*ll+2*m,-2*ll+np.log(fw.sum())*m] if refit else [-1.,0.,0.]
                cases.append((link_id,fam,n,k,int(add),mode,int(refit),int(scalar),int(j%2),l1,yy,x,offset,fw,vw,nt,a,start,
                              b,final,sel.astype(int),cov,mu,nt*(y-mu),var/(vw*nt),stats))
with OUT.open('w') as f:
    def row(a):
        f.write(' '.join(f'{v:.17g}' for v in np.atleast_1d(a))+'\n')
    row(len(cases))
    for lid,fam,n,k,add,mode,refit,scalar,started,l1,yy,x,off,fw,vw,nt,a,start,b,final,sel,cov,mu,resid,var,stats in cases:
        row([lid,fam,n,k,add,mode,refit,scalar,started]); row(l1)
        for v in (yy[:,0],yy[:,1],off,fw,vw,nt,a,start): row(v)
        for v in x: row(v)
        for v in (b,final,sel): row(v)
        for v in cov: row(v)
        for v in (mu,resid,var,stats): row(v)
print(f'{len(cases)} datasets; direct elastic-net agreement {direct}, differences {different}; '
      f'ridge agreement {ridge_direct}, differences {ridge_different}; {refits} nonempty selected refits')
