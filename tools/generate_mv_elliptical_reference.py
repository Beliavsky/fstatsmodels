#!/usr/bin/env python3
"""Independent SciPy/NumPy references for multivariate elliptical laws."""
from pathlib import Path
import numpy as np
from scipy import stats
from scipy.integrate import quad
from statsmodels.sandbox.distributions.mv_normal import MVNormal, MVT
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(731304)
mp.mp.dps = 90

def lp(z, r, s, df):
    # Avoid SciPy's absolute eigensolver tolerance for mixed-unit shapes.
    if np.isinf(df):
        return stats.multivariate_normal.logpdf(z, cov=r)-np.log(s).sum()
    if df < 1e6:
        return stats.multivariate_t.logpdf(z, shape=r, df=df)-np.log(s).sum()
    p = len(z)
    d = mp.mpf(float(df)); q = mp.mpf(float(z @ np.linalg.solve(r,z)))
    return float(mp.loggamma((d+p)/2)-mp.loggamma(d/2)-p/2*mp.log(d*mp.pi)
                 -(d+p)/2*mp.log1p(q/d))-0.5*np.linalg.slogdet(r)[1]-np.log(s).sum()

def line(f, a):
    f.write(' '.join(f'{float(x):.17e}' for x in np.ravel(a))+'\n')

def matrix(f, a):
    for row in a:
        line(f,row)

def main():
    dfs = [np.inf,.3,1.,1.7,2.,2.3,5.,30.,64.,1e7,1e15]
    ncases = 6*len(dfs)*4
    checks = 0
    with (ROOT/'test/fixtures/mv_elliptical_reference.dat').open('w') as f:
        f.write(f'{ncases}\n')
        for n in [1,2,3,4,5,8]:
            for df in dfs:
                for scenario in range(4):
                    a = rng.normal(size=(n,n))
                    r = a @ a.T+np.eye(n)*.7
                    r /= np.sqrt(np.outer(r.diagonal().copy(),r.diagonal().copy()))
                    s = np.exp(rng.uniform(-1,1,n))
                    if scenario==1: s *= 1e-140
                    if scenario==2: s *= 1e140
                    if scenario==3: s *= np.geomspace(1e-140,1e140,n)
                    shape = r*np.outer(s,s)
                    mu = s*rng.normal(size=n)
                    x = mu+s*rng.normal(size=n)
                    z = (x-mu)/s
                    x2 = mu+s*rng.normal(size=n)
                    norm = lp(z,r,s,df)
                    norm2 = lp((x2-mu)/s,r,s,df)
                    if scenario==0 and df<1e6 or scenario==0 and np.isinf(df):
                        obj = MVNormal(mu,shape) if np.isinf(df) else MVT(mu,shape,df)
                        np.testing.assert_allclose(obj.logpdf(x),norm,rtol=3e-12,atol=3e-12)
                        checks += 1
                    idx = rng.permutation(n)[:max(1,n//2)]
                    given = np.array([i for i in range(n) if i not in idx],dtype=int)
                    m = len(idx); g = len(given)
                    marshape = shape[np.ix_(idx,idx)]
                    ml = lp(z[idx],r[np.ix_(idx,idx)],s[idx],df)
                    given_z = z[given]
                    cs = r[np.ix_(idx,idx)].copy()
                    cm = mu[idx].copy()
                    cdf = df
                    if g:
                        rgg = r[np.ix_(given,given)]; rkg = r[np.ix_(idx,given)]
                        sol = np.linalg.solve(rgg,given_z)
                        cm += s[idx]*(rkg@sol)
                        cs -= rkg@np.linalg.solve(rgg,rkg.T)
                        if np.isfinite(df):
                            cs *= (df+given_z@sol)/(df+g)
                            cdf += g
                    cshape = cs*np.outer(s[idx],s[idx])
                    cl = lp((x[idx]-cm)/s[idx],cs,s[idx],cdf)
                    if scenario==0 and np.isinf(df):
                        obj = MVNormal(mu,shape).conditional(idx,x[given]) if g else MVNormal(mu,shape).marginal(idx)
                        np.testing.assert_allclose(obj.mean,cm,rtol=1e-12,atol=1e-12)
                        np.testing.assert_allclose(obj.sigma,cshape,rtol=1e-12,atol=1e-12)
                        checks += 2
                    # Affine transform uses unit-balanced rows, with a signed coefficient.
                    a = rng.normal(size=(m,n))/s[None,:]
                    shift = rng.normal(size=m)
                    amu = shift+a@mu
                    ac = (a*s)@r@(a*s).T
                    ax = shift+a@x
                    al = lp(ax-amu,ac,np.ones(m),df)
                    f.write(f'{n} {m} {df if np.isfinite(df) else -1:.17e}\n')
                    line(f,mu); matrix(f,shape); line(f,x); line(f,x2)
                    line(f,[norm,norm2,z@np.linalg.solve(r,z),2*np.log(s).sum()+np.linalg.slogdet(r)[1]])
                    line(f,np.linalg.solve(np.linalg.cholesky(r),z)); line(f,z)
                    f.write(" ".join(map(str,idx+1))+"\n"); line(f,[ml,cl]); line(f,cm); matrix(f,cshape)
                    line(f,shift); matrix(f,a); line(f,amu); matrix(f,ac); line(f,[al])
        print(f'{ncases} density/transformation cases; {checks} upstream checks')
        f.write('48\n')
        for df in [np.inf,.7,2.5,12.]:
            for rho in [-.75,0.,.8]:
                for k in range(4):
                    mu = rng.normal(size=2); s = np.exp(rng.normal(size=2))
                    lo = rng.uniform(-3,-.1,2); hi = rng.uniform(.1,2,2)
                    def rect(l,u):
                        def func(x):
                            if np.isinf(df):
                                marg = stats.norm.pdf(x); scale=np.sqrt(1-rho*rho)
                                d=stats.norm
                            else:
                                marg=stats.t.pdf(x,df); scale=np.sqrt((df+x*x)/(df+1)*(1-rho*rho)); d=stats.t(df+1)
                            return marg*(d.cdf((u[1]-rho*x)/scale)-d.cdf((l[1]-rho*x)/scale))
                        return quad(func,l[0],u[0],epsabs=1e-12,epsrel=1e-12)[0]
                    vals=[rect(lo,hi),rect(np.full(2,-np.inf),hi),rect(lo,np.full(2,np.inf))]
                    line(f,[df if np.isfinite(df) else -1,rho]); line(f,mu); line(f,s)
                    line(f,mu+s*lo); line(f,mu+s*hi); line(f,vals)

if __name__ == '__main__':
    main()
