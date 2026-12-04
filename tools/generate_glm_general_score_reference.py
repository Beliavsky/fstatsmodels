#!/usr/bin/env python3
"""Direct statsmodels score-test references and independently formed Schur complements."""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import chi2
import statsmodels.api as sm
from generate_glm_general_influence_reference import specs, links

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
rng = np.random.default_rng(395)


def reference(model, params, extra, observed, robust, compat, scale):
    x = np.column_stack([model.exog, extra])
    k0 = model.exog.shape[1]
    n = len(x)
    # Use direct mathematical score and Hessian factors, avoiding the upstream
    # observed-factor zero-frequency division. Frequency weights multiply scores.
    mu = model.predict(params)
    d = 1 / model.family.link.deriv(mu)
    dd = -model.family.link.deriv2(mu) * d**3
    v = model.family.variance(mu)
    dv = model.family.variance.deriv(mu)
    a = model.freq_weights * model.var_weights * model.n_trials / scale
    scores = (a * (model.endog - mu) * d / v)[:, None] * x
    factor = a * d**2 / v
    if observed:
        factor -= a * (model.endog - mu) * (dd / v - dv * (d / v)**2)
    h = x.T @ (factor[:, None] * x)
    assert np.linalg.eigvalsh(h).min() > 0
    p = np.linalg.solve(h[:k0, :k0], h[:k0, k0:]).T
    proj = scores[:, k0:] - scores[:, :k0] @ p.T
    s = proj.sum(axis=0)
    if robust:
        cov = n * np.atleast_2d(np.cov(proj.T)) if compat else proj.T @ proj
    else:
        cov = h[k0:, k0:] - p @ h[:k0, k0:]
    stat = s @ np.linalg.solve(cov, s)
    return stat, chi2.sf(stat, len(s)), factor


def generate():
    cases = []
    restricted = []
    restricted_direct = 0
    direct = 0
    negative = 0
    for fam, cls, names in specs:
        for ilink, name in enumerate(names):
            for mode in range(3):
                n, k, m = 43, 3, 2
                x = np.column_stack([np.ones(n), rng.uniform(-1, 1, (n, k-1))])
                extra = rng.uniform(-1, 1, (n, m))
                alpha = 0.7
                power = [0.5, 1.5, 3.1][mode] if fam == 'tweedie' else 1.5
                lp = 0.7 if ilink % 2 else -0.5
                link = L.Power(lp) if name == 'power' else L.NegativeBinomial(alpha=alpha) if name == 'negative_binomial' else links[name]()
                kwargs = {'alpha': alpha} if fam == 'negative_binomial' else {'var_power': power} if fam == 'tweedie' else {}
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    family = cls(link=link, **kwargs)
                    center = 0.45 if fam == 'binomial' or name == 'cloglog' else 1.6
                    if fam == 'gaussian' and name == 'inverse' and mode == 2:
                        center = -1.6
                    beta = np.array([float(link(center)), 0.035, -0.025])
                    offset = rng.uniform(-0.015, 0.015, n) if mode else np.zeros(n)
                    mu = link.inverse(x @ beta + offset)
                    y = mu + (rng.uniform(-0.12, 0.12, n) + 0.07 * extra[:, 0] - 0.03 * extra[:, 1]) * abs(mu)
                    fw = np.ones(n) if not mode else rng.uniform(0.5, 2.5, n)
                    vw = np.ones(n) if not mode else rng.uniform(0.5, 2, n)
                    if mode == 2:
                        fw[::11] = 0
                    trials = np.ones(n)
                    endog = y
                    if fam == 'binomial' and mode:
                        trials = rng.integers(35, 100, n).astype(float)
                        successes = np.rint(y * trials)
                        y = successes / trials
                        endog = np.column_stack([successes, trials-successes])
                    model = sm.GLM(endog, x, family=family, offset=offset, freq_weights=fw, var_weights=vw)
                    fit = model.fit(start_params=beta, tol=1e-11, maxiter=500)
                    assert fit.converged, (fam, name, mode)
                    results = []
                    for obs in (False, True):
                        for robust, compat in ((False, True), (True, True), (True, False)):
                            stat, pv, hess = reference(model, fit.params, extra, obs, robust, compat, fit.scale)
                            negative += int(np.any(hess < 0))
                            # Direct score_test API is valid for nonzero weights or expected Hessian.
                            if compat and (mode != 2 or not obs):
                                a, b, df = fit.score_test(exog_extra=extra, observed=obs, cov_type='HC0' if robust else 'nonrobust')
                                np.testing.assert_allclose(np.asarray([a,b]).reshape(-1), [stat,pv], atol=1e-8, rtol=1e-7, err_msg=str((fam,name,mode,obs,robust)))
                                assert df == m
                                direct += 1
                            results.append([stat, pv])
                    cases.append((fam, name, mode, n, k, m, fit.scale, power, lp, alpha,
                                  [y, fit.params, offset, fw, vw, trials, x, extra, np.array(results)]))
                    if mode == 0:
                        # R beta = q with a nonzero q; Z spans ker(R).
                        R = np.array([[0., 1., -1.]])
                        q = np.array([0.075])
                        particular = np.array([0., q[0]/2, -q[0]/2])
                        Z = np.array([[1.,0.],[0.,1.],[0.,1.]])
                        reduced = x @ Z
                        fixed = offset + x @ particular
                        direction = x @ R.T
                        red_model = sm.GLM(endog,reduced,family=family,offset=fixed)
                        red_fit = red_model.fit(start_params=np.linalg.lstsq(Z,beta-particular,rcond=None)[0],
                                                tol=1e-11,maxiter=500)
                        assert red_fit.converged, (fam,name,'restricted')
                        constrained = model.fit_constrained((R,q),start_params=particular+Z@red_fit.params,
                                                           tol=1e-11,maxiter=500)
                        np.testing.assert_allclose(constrained.params,particular+Z@red_fit.params,atol=1e-7,rtol=1e-7)
                        results_r = []
                        for obs in (False,True):
                            for robust,compat in ((False,True),(True,True),(True,False)):
                                stat,pv,_ = reference(red_model,red_fit.params,direction,obs,robust,compat,red_fit.scale)
                                if compat:
                                    a,b,df = constrained.score_test(observed=obs,cov_type='HC0' if robust else 'nonrobust')
                                    np.testing.assert_allclose(np.asarray([a,b]).reshape(-1),[stat,pv],atol=1e-7,rtol=1e-6,
                                                               err_msg=str((fam,name,'constrained',obs,robust)))
                                    assert df==1
                                    restricted_direct += 1
                                results_r.append([stat,pv])
                        restricted.append((fam,name,mode,n,2,1,red_fit.scale,power,lp,alpha,
                                           [y,red_fit.params,fixed,fw,vw,trials,reduced,direction,np.array(results_r)]))
    for filename, data in [('glm_general_score_reference.dat',cases),('glm_general_score_constrained_reference.dat',restricted)]:
        path = ROOT / 'test/fixtures' / filename
        with path.open('w') as f:
            f.write(f'{len(data)}\n')
            for fam,name,mode,n,k,m,scale,power,lp,alpha,arrays in data:
                f.write(f'{fam} {name} {mode} {n} {k} {m} {scale:.17e} {power:.17e} {lp:.17e} {alpha:.17e}\n')
                for ar in arrays:
                    ar=np.asarray(ar)
                    np.savetxt(f, ar.reshape(1,-1) if ar.ndim==1 else ar, fmt='%.17e')
    print(f'Generated {len(cases)} cases, {direct} direct upstream score-test comparisons, {negative} negative-curvature configurations')
    print(f'Generated {len(restricted)} nonzero restriction cases, {restricted_direct} direct constrained score-test comparisons')

if __name__ == '__main__':
    generate()
