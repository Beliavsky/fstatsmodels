#!/usr/bin/env python3
"""Independent SciPy quantile GMM reference plus upstream moment checks."""
from pathlib import Path
import numpy as np
from scipy import stats, optimize, special
from statsmodels.sandbox.regression.gmm import DistQuantilesGMM

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = np.array([.01,.05,.1,.4,.6,.9,.95,.99])

class Distribution:
    def __init__(self, family):
        self.family = family
    def cdf(self, x, *b):
        if self.family == 1:
            return stats.norm.cdf(x, loc=b[0], scale=np.exp(b[1]))
        if self.family == 2:
            return stats.logistic.cdf(x, loc=b[0], scale=np.exp(b[1]))
        if self.family == 3:
            return stats.weibull_min.cdf(x, c=np.exp(b[0]), scale=np.exp(b[1]))
        if self.family == 4:
            return stats.expon.cdf(x, scale=np.exp(b[0]))
        return stats.lognorm.cdf(x, s=np.exp(b[1]), loc=b[2], scale=np.exp(b[0]))

    def jac(self, x, b):
        if self.family in (1,2):
            z = (x-b[0])/np.exp(b[1])
            pdf = stats.norm.pdf(z) if self.family == 1 else stats.logistic.pdf(z)
            return np.column_stack((-pdf/np.exp(b[1]), -pdf*z))
        if self.family == 3:
            shape = np.exp(b[0]); logz = np.log(x)-b[1]
            a = np.exp(shape*logz); t = np.exp(-a)*a
            return np.column_stack((t*shape*logz,-t*shape))
        if self.family == 4:
            a = x/np.exp(b[0]); return (-a*np.exp(-a))[:,None]
        # Shifted lognormal; derivatives are zero below support.
        d = np.zeros((len(x),3)); m = x>b[2]
        z = (np.log(x[m]-b[2])-b[0])/np.exp(b[1]); pdf = stats.norm.pdf(z)
        d[m,0] = -pdf/np.exp(b[1]); d[m,1] = -z*pdf
        d[m,2] = -pdf/(np.exp(b[1])*(x[m]-b[2]))
        return d


def main():
    rng = np.random.default_rng(275276)
    cases = []
    upstream_fits = 0
    for family in range(1,6):
        for rep,n in enumerate((211,503,941) if family != 5 else (941,)):
            if family == 1:
                y = rng.normal(.8-rep,1.3+.2*rep,n); start = np.array([.4-rep,.1])
            elif family == 2:
                y = rng.logistic(-.7+.3*rep,.8+.2*rep,n); start = np.array([-.3+.3*rep,-.1])
            elif family == 3:
                y = (1.5+.2*rep)*rng.weibull(1.4+.3*rep,n); start = np.array([.1,.3])
            elif family == 4:
                y = rng.exponential(1.6+.4*rep,n); start = np.array([.2])
            else:
                y = -.6+np.exp(rng.normal(.3,.65,n)); start = np.array([.15,np.log(.8),-.7])
            k = len(start); dist = Distribution(family)
            just = np.array([.55]) if k==1 else np.linspace(.25,.75,k)
            for grid,p in enumerate((DEFAULT, np.array([.08,.24,.49,.72,.92]), just)):
                x = np.quantile(y,p,method='linear')
                l = len(p); S = np.minimum.outer(p,p)-np.outer(p,p)
                # Upstream 0.14.6 constructor is broken (missing wargs in GMMResults).
                # Initialize precisely the attributes read by momcond and fitgmm.
                upstream = object.__new__(DistQuantilesGMM)
                upstream.distfn, upstream.pquant = dist, p
                upstream.xquant = np.array([stats.scoreatpercentile(y, v*100) for v in p])
                upstream.endog, upstream.nmoms = y, l
                np.testing.assert_allclose(upstream.xquant,x,rtol=1e-13,atol=1e-13)
                np.testing.assert_allclose(upstream.momcond(start).ravel(),dist.cdf(x,*start)-p,rtol=1e-13,atol=1e-13)
                for method in (1,2,3):
                    if method == 1:
                        W = np.linalg.inv(S)
                    elif method == 2:
                        W = np.eye(l)
                    else:
                        A = rng.normal(size=(l,l)); W = np.eye(l)+A.T@A/l
                    L = np.linalg.cholesky(W).T
                    f = lambda b: L@(dist.cdf(x,*b)-p)
                    j = lambda b: L@dist.jac(x,b)
                    r = optimize.least_squares(f,start,jac=j,ftol=1e-14,xtol=1e-14,gtol=1e-13,max_nfev=2000)
                    # Refine the first-order condition without changing the local minimum.
                    root = optimize.root(lambda b: j(b).T@f(b),r.x,tol=1e-11)
                    b = root.x if np.linalg.norm(j(root.x).T@f(root.x))<np.linalg.norm(j(r.x).T@f(r.x)) else r.x
                    assert r.success and np.max(np.abs(j(b).T@f(b)))<2e-8,(family,rep,grid,method,r.message,b)
                    if family == 1 and grid == 0 and method == 2:
                        up = upstream.fitgmm(start,weights=W,optim_args={'disp':False,'gtol':1e-9})
                        np.testing.assert_allclose(up,b,rtol=2e-6,atol=2e-6)
                        upstream_fits += 1
                    g = dist.cdf(x,*b)-p; D = dist.jac(x,b)
                    B = np.linalg.solve(D.T@W@D,D.T@W)
                    cov = B@S@B.T/n; q = n*g@W@g
                    pval = stats.chi2.sf(q,l-k) if method==1 and l>k else -1.
                    bse = np.sqrt(np.diag(cov)); pv = 2*stats.norm.sf(np.abs(b/bse))
                    cases.append(((family,n,k,l,method,grid), (y,start,p,x,W,S,b,g,D,cov,bse,pv,[q,pval])))
    path = ROOT/'test/fixtures/dist_quantiles_gmm_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for meta,values in cases:
            f.write(' '.join(map(str,meta))+'\n')
            for a in values:
                f.write(' '.join(f'{v:.17e}' for v in np.ravel(a,order='F'))+'\n')
    print(f'{len(cases)} independent reference cases; {upstream_fits} direct statsmodels fits, all quantile/moment checks passed.')

if __name__=='__main__':
    main()
