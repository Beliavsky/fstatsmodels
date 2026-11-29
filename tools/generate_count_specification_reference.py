#!/usr/bin/env python3
"""Reference fixtures for count probability and Poisson variance specification tests.

Requires NumPy, SciPy, statsmodels 0.14.6; not a Fortran runtime dependency.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy import stats
import statsmodels.api as sm
from statsmodels.discrete.discrete_model import Poisson, NegativeBinomial
from statsmodels.discrete._diagnostics_count import (
    test_chisquare_prob, _test_poisson_dispersion_generic,
)

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(246180)


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=2e-9, rtol=2e-8)


def prob_reference(y, probs, score, edges, tail):
    m = probs.shape[1]
    if edges is None:
        edges = np.arange(m+1)
    masses = np.column_stack([probs[:, a:b].sum(1) for a,b in zip(edges[:-1], edges[1:])])
    obs = np.column_stack([(y >= a) & (y < b) for a,b in zip(edges[:-1], edges[1:])]).astype(float)
    if tail:
        masses = np.column_stack((masses, np.maximum(0., 1-masses.sum(1))))
        obs = np.column_stack((obs, 1-obs.sum(1)))
    diff = obs-masses
    a = np.column_stack((score, diff[:, :-1]))
    # Independent direct SVD projection, rather than the Fortran sequential QR.
    def project(mat):
        if not mat.shape[1]:
            return 0., 0
        u, s, _ = np.linalg.svd(mat, full_matrices=False)
        rank = np.count_nonzero(s > s[0]*1e-12)
        return np.sum(u[:, :rank].sum(0)**2), rank
    stat, rank = project(a)
    sstat, sr = project(score)
    df = rank-sr
    return np.r_[stat, stats.chi2.sf(stat, df), df, sr, rank, sstat, obs.sum(0), masses.sum(0)]


MODES = [
    # control, score, subtract observed count, covariance, use F, force Wald
    (0,0,1,'HC3',0,0),
    (0,0,0,'HC0',1,0),
    (0,1,1,'HC3',0,0),
    (0,1,0,'nonrobust',1,0),
    (1,0,1,'HC0',0,0),
    (1,0,0,'HC1',1,0),
    (1,1,1,'HC2',0,0),
    (1,1,0,'HC3',1,0),
    (0,0,1,'HC3',0,1),
    (1,1,1,'nonrobust',0,0),
]


def var_reference(y, mu, z, c, score, mode):
    use_c, use_s, use_y, cov, use_f, wald = mode
    g = ((y-mu)**2-(y if use_y else mu))/mu
    a = np.column_stack([z] + ([c] if use_c else []) + ([score] if use_s else []))
    fit = sm.OLS(g, a).fit(cov_type=cov, use_t=bool(use_f))
    rank = fit.model.rank
    rc = rank-z.shape[1]
    if use_c or use_s or wald:
        b = fit.params[:z.shape[1]]
        v = fit.cov_params()[:len(b), :len(b)]
        stat = b @ np.linalg.solve(v, b)
        if use_f:
            stat /= len(b)
            p = stats.f.sf(stat, len(b), fit.df_resid)
        else:
            p = stats.chi2.sf(stat, len(b))
    else:
        stat = len(y)*(1-fit.ssr/(g@g))
        p = stats.chi2.sf(stat, z.shape[1])
    return np.array([stat, p, z.shape[1], rank, rc, fit.df_resid, fit.ssr])


def main():
    path = ROOT/'test/fixtures/count_specification_reference.txt'
    ncases = 60
    ngof_python = nvar_python = 0
    with path.open('w') as f:
        def row(v):
            f.write(' '.join(f'{float(t):.17g}' for t in np.ravel(v))+'\n')
        f.write(f'{ncases}\n')
        for case in range(ncases):
            n = 140 + (case%7)*23
            x = np.column_stack((np.ones(n), RNG.normal(size=n), RNG.uniform(-1,1,n)))
            off = RNG.uniform(-.4,.4,n) if case%2 else np.zeros(n)
            mu0 = np.exp(.6+x[:,1]*.25-x[:,2]*.22+off)
            if case%5==0 or case>=48:
                y = RNG.negative_binomial(2.,2./(2.+mu0))
            elif case%5==1:
                y = RNG.poisson(mu0)*(RNG.random(n)>.25)
            elif case%5==2:
                y = RNG.binomial(7, np.minimum(mu0/7,.9))
            else:
                y = RNG.poisson(mu0)
            with warnings.catch_warnings():
                warnings.simplefilter('error')
                if case<48:
                    fit = Poisson(y,x,offset=off).fit(disp=0,maxiter=100)
                else:
                    fit = NegativeBinomial(y,x,offset=off).fit(disp=0,maxiter=300)
            mu = fit.predict()
            score = fit.model.score_obs(fit.params)
            m = 8
            if case<48:
                probs = stats.poisson.pmf(np.arange(m)[None,:],mu[:,None])
            else:
                size = 1/fit.params[-1]
                probs = stats.nbinom.pmf(np.arange(m)[None,:],size,size/(size+mu[:,None]))
            z = np.column_stack((np.ones(n),mu)) if case%3 else np.column_stack((mu, x[:,2]**2))
            c = np.column_stack((x[:,1]**2, RNG.normal(size=n)))
            f.write(f'{n} {score.shape[1]} {m} {int(case<48)}\n')
            for i in range(n):
                row(np.r_[y[i],mu[i],score[i],probs[i],z[i],c[i]])
            for edges,tail in [(None,False),([0,1,3,m],False),([0,1,3,m],True),(None,True)]:
                ref=prob_reference(y,probs,score,edges,tail)
                row(ref)
                if not tail:
                    py=test_chisquare_prob(fit,probs,bin_edges=edges)
                    check([py.statistic,py.pvalue,py.df],ref[:3]);ngof_python+=1
            if case>=48:
                continue
            for mode in MODES:
                ref=var_reference(y,mu,z,c,score,mode)
                row(ref)
                use_c,use_s,use_y,cov,use_f,wald=mode
                if not use_c and not wald:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        py=_test_poisson_dispersion_generic(fit,z,include_score=bool(use_s),
                            use_endog=bool(use_y),cov_type=cov,use_t=bool(use_f))
                    check([float(np.asarray(t).item()) for t in py],ref[:2]);nvar_python+=1
    print(f'{ncases} datasets; {ncases*4} probability cases ({ngof_python} direct statsmodels); '
          f'{48*len(MODES)} variance cases ({nvar_python} direct statsmodels)')


if __name__=='__main__':
    main()
