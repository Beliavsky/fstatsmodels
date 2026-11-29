#!/usr/bin/env python3
"""Reference diagnostics against statsmodels 0.14.6, plus independent formulas."""
from pathlib import Path
import numpy as np
from scipy import stats
import statsmodels.api as sm
from statsmodels.discrete import _diagnostics_count as dc
from statsmodels.discrete.discrete_model import Poisson

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test'/'fixtures'/'poisson_diagnostics_reference.txt'
rng=np.random.default_rng(2412026)

def check(a,b):
    np.testing.assert_allclose(a,b,rtol=5e-9,atol=1e-10)

def line(f,values):
    f.write(' '.join(f'{float(v):.17e}' for v in np.ravel(values))+'\n')

def normal_test(score,var):
    z=score/np.sqrt(var)
    return np.array([z,2*stats.norm.sf(abs(z)),stats.norm.sf(z),stats.norm.cdf(z),z*z,score,var])

def jh(y,mu,x,z):
    a=np.expm1(mu)
    c=(x.T*mu)@z
    info=(z.T*a)@z-c.T@np.linalg.solve((x.T*mu)@x,c)
    score=z.T@np.where(y==0,a,-1.)
    chi=score@np.linalg.solve(info,score)
    return np.array([chi,stats.chi2.sf(chi,z.shape[1])])

with OUT.open('w') as f:
    f.write('96\n')
    nb1_diffs=0
    nb=0
    for case in range(96):
        n=int(rng.integers(75,241)); style=case%8
        a=rng.uniform(-1,1,n); b=rng.normal(0,.45,n)
        if style==0: x=np.ones((n,1))
        elif style==7: x=np.column_stack([a,b]) # no intercept
        else: x=np.column_stack([np.ones(n),a,b])
        beta=np.array([.4,.55,-.35]) if x.shape[1]==3 else np.array([.5]) if style==0 else np.array([.35,-.4])
        offset=rng.uniform(-.8,.8,n) if style in (2,4,5,6) else np.zeros(n)
        if style==6: offset-=1.3
        lam=np.exp(x@beta+offset)
        if style==1: y=rng.negative_binomial(1.8,1.8/(1.8+lam))
        elif style==2: y=rng.poisson(lam)*rng.binomial(1,.65,n)
        elif style==3: y=rng.binomial(6,np.minimum(lam/6,.9))
        elif style==4: y=rng.poisson(lam*rng.gamma(2,.5,n))
        else: y=rng.poisson(lam)
        fit=Poisson(y,x,offset=offset).fit(disp=False,maxiter=100,tol=1e-12)
        mu=fit.predict(); assert fit.mle_retvals['converged']
        z=np.ones((n,1)) if case%4==0 else np.column_stack([np.ones(n),a]) if case%4==1 else np.column_stack([np.ones(n),a,b]) if case%4==2 else np.column_stack([a,b])
        d=dc.test_poisson_dispersion(fit)
        ds=d.statistic.copy(); dp=d.pvalue.copy()
        g=((y-mu)**2-y)/mu
        nb1=sm.OLS(g,np.ones(n)).fit(use_t=False)
        ds[4]=nb1.tvalues[0]; dp[4]=nb1.pvalues[0]
        nb1_diffs+=int(abs(ds[4]-d.statistic[4])>1e-8)
        p=np.exp(-mu); v=p*mu@x
        score=np.sum(y==0)-p.sum(); variance=p@(1-p)-v@np.linalg.solve((x.T*mu)@x,v)
        zero=normal_test(score,variance)
        s=dc.test_poisson_zeros(fit)
        check(zero[:5],[s.statistic,s.pvalue,s.pvalue_smaller,s.pvalue_larger,s.chi2])
        balanced=int(style!=7)
        if balanced:
            bro=normal_test(np.where(y==0,np.expm1(mu),-1).sum(),np.sum(np.expm1(mu)-mu))
            s=dc.test_poisson_zeroinflation_broek(fit)
            check(bro[:5],[s.statistic,s.pvalue,s.pvalue_smaller,s.pvalue_larger,s.chi2])
            nb+=1
        else: bro=np.zeros(7)
        j0=jh(y,mu,x,np.ones((n,1))); jz=jh(y,mu,x,z)
        r0=dc.test_poisson_zeroinflation_jh(fit); rz=dc.test_poisson_zeroinflation_jh(fit,z)
        check(j0,[r0.statistic,r0.pvalue]); check(jz,[rz.statistic,rz.pvalue])
        if balanced: check(bro[4],j0[0])
        f.write(f'{n} {x.shape[1]} {z.shape[1]} {balanced}\n')
        for i in range(n): line(f,[y[i],mu[i],*x[i],*z[i]])
        line(f,ds); line(f,dp); line(f,zero); line(f,bro); line(f,j0); line(f,jz)
print(f'96 fitted datasets; 96 dispersion/zeros/JH pairs, {nb} Broek; {nb1_diffs} corrected NB1 statistics differ from upstream')
