#!/usr/bin/env python3
"""Generate deterministic direct statsmodels GLMInfluence references (0.14.6)."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
F = sm.families
rng = np.random.default_rng(394)
links = {'identity': L.Identity, 'log': L.Log, 'inverse': L.InversePower,
         'inverse_squared': L.InverseSquared, 'sqrt': L.Sqrt, 'logit': L.Logit,
         'probit': L.Probit, 'cloglog': L.CLogLog, 'loglog': L.LogLog,
         'cauchit': L.Cauchy, 'logc': L.LogC}
specs = [
    ('gaussian', F.Gaussian, ['identity','log','inverse']),
    ('binomial', F.Binomial, ['logit','probit','cloglog','loglog','cauchit','identity','log','logc']),
    ('poisson', F.Poisson, ['log','identity','sqrt']),
    ('gamma', F.Gamma, ['log','identity','inverse']),
    ('inverse_gaussian', F.InverseGaussian, ['log','identity','inverse','inverse_squared']),
    ('negative_binomial', F.NegativeBinomial, ['log','identity','cloglog','negative_binomial','power','power']),
    ('tweedie', F.Tweedie, ['log','identity','sqrt','inverse','inverse_squared','power','power']),
]

def generate():
    cases = []
    for fam, cls, names in specs:
        for ilink, name in enumerate(names):
            for mode in range(3):
                n, k = 37, 3
                x = np.column_stack([np.ones(n), rng.uniform(-1,1,(n,k-1))])
                alpha = 0.7
                power = [0.5,1.5,3.1][mode] if fam == 'tweedie' else 1.5
                lp = 0.7 if ilink%2 else -0.5
                link = L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=alpha) if name=='negative_binomial' else links[name]()
                kwargs = {'alpha':alpha} if fam=='negative_binomial' else {'var_power':power} if fam=='tweedie' else {}
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    family = cls(link=link, **kwargs)
                    center = 0.45 if fam=='binomial' or name=='cloglog' else 1.6
                    if fam=='gaussian' and name=='inverse' and mode==2: center=-1.6
                    eta0 = float(link(center))
                    beta = np.array([eta0,0.035,-0.025])
                    offset = rng.uniform(-0.015,0.015,n) if mode else np.zeros(n)
                    mu = link.inverse(x@beta+offset)
                    y = mu + rng.uniform(-0.12,0.12,n)*np.abs(mu)
                    fw = np.ones(n) if not mode else rng.uniform(0.5,2.5,n)
                    vw = np.ones(n) if not mode else rng.uniform(0.5,2,n)
                    if mode==2: fw[::11]=0
                    trials = np.ones(n)
                    endog = y
                    if fam=='binomial' and mode:
                        trials = rng.integers(35,100,n).astype(float)
                        successes = np.rint(y*trials)
                        y = successes/trials
                        endog = np.column_stack([successes,trials-successes])
                    observed = mode==1
                    model = sm.GLM(endog,x,family=family,offset=offset,freq_weights=fw,var_weights=vw)
                    fit = model.fit(start_params=beta,tol=1e-10,maxiter=500,
                                    cov_type="HC0" if mode==1 else "nonrobust")
                    assert fit.converged, (fam,name,mode)
                    # Statsmodels observed factor is undefined on zero-frequency rows;
                    # test those rows using expected information instead.
                    hess = model.hessian_factor(fit.params,observed=observed)
                    assert np.all(hess>=0),(fam,name,mode,hess.min())
                    inf = fit.get_influence(observed=observed)
                    arrays = [y,fit.params,offset,fw,vw,trials,x,fit.cov_params(),fit.fittedvalues,hess,inf.hat_matrix_diag,
                              inf.resid_studentized,*inf.cooks_distance,inf.d_params,inf.dfbetas,
                              inf.params_one,inf.d_linpred,inf.d_linpred_scaled,inf.d_fittedvalues,
                              inf.d_fittedvalues_scaled,fit.bse]
                    assert all(np.all(np.isfinite(v)) for v in arrays),(fam,name,mode)
                    cases.append((fam,name,mode,observed,n,k,fit.scale,power,lp,alpha,fit.df_resid,arrays))
    path=ROOT/'test/fixtures/glm_general_influence_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,name,mode,observed,n,k,scale,power,lp,alpha,df,arrays in cases:
            f.write(f'{fam} {name} {mode} {int(observed)} {n} {k} {scale:.17e} {power:.17e} {lp:.17e} {alpha:.17e} {df:.17e}\n')
            for ar in arrays:
                ar=np.asarray(ar)
                np.savetxt(f, ar.reshape(1,-1) if ar.ndim==1 else ar, fmt='%.17e')
    print(f'Generated {len(cases)} direct upstream cases')

if __name__=='__main__': generate()
