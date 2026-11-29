#!/usr/bin/env python3
"""Independent SciPy and analytic references for transformed distributions."""
from pathlib import Path
import warnings
import numpy as np
from scipy import stats
from statsmodels.sandbox.distributions.extras import Transf_gen, TransfTwo_gen

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/transformed_distribution_reference.dat'

class Reflected:
    def __init__(self, base): self.base = base
    def pdf(self, y): return self.base.pdf(-y)
    def cdf(self, y): return self.base.sf(-y)
    def sf(self, y): return self.base.cdf(-y)
    def ppf(self, p): return -self.base.isf(p)
    def isf(self, p): return -self.base.ppf(p)

class UnequalSquare:
    # X uniform on [mu-scale, mu+2*scale], transform (X-mu)**2.
    def __init__(self, scale): self.s = scale
    def cdf(self, y):
        u = np.sqrt(max(y, 0))/self.s
        return (min(u,1)+min(u,2))/3
    def sf(self, y): return 1-self.cdf(y)
    def pdf(self, y):
        u = np.sqrt(y)/self.s
        return ((1 if u<=1 else 0)+(1 if u<=2 else 0))/(6*self.s*np.sqrt(y))
    def ppf(self, p): return (self.s*(1.5*p if p<=2/3 else 3*p-1))**2
    def isf(self, p): return self.ppf(1-p)

cases=[]
for mu in [-1.2, 0.0, 1.5]:
    for s in [0.45,1.0,2.1]:
        for k in [1,2,3,4,5,10,11]:
            if k in [1,2,10,11]:
                ref=stats.lognorm(s,scale=np.exp(mu),loc=5 if k>=10 else 0)
                if k in [2,11]: ref=Reflected(ref)
            elif k==3: ref=stats.foldnorm(abs(mu)/s,scale=s)
            else:
                ref=stats.ncx2(1,(mu/s)**2,scale=s*s)
                if k==5: ref=Reflected(ref)
            cases.append((k,mu,s,ref))
        for k in [6,7]:
            ref=UnequalSquare(s)
            if k==7: ref=Reflected(ref)
            cases.append((k,mu,s,ref))
for s in [0.3,1.,4.]:
    cases.append((8,0.,s,stats.invweibull(1,scale=s)))
for mu in [-1.,0.,1.]:
    for s in [.3,1.,2.]:
        cases.append((9,mu,s,stats.fisk(1/s,scale=np.exp(mu))))

pvals=np.array([.001,.006,.03,.1,.24,.42,.5,.67,.81,.95,.99,.999])
rows=[]
for k,mu,s,ref in cases:
    for p in pvals:
        y=ref.ppf(p)
        # Test values independent from the inverse-survival target.
        q=.001+.998*(1-p)**1.17
        rows.append([k,mu,s,y,ref.pdf(y),ref.cdf(y),ref.sf(y),p,y,q,ref.isf(q)])
assert np.all(np.isfinite(rows))
np.savetxt(OUT,rows,fmt=['%d']+['%.17e']*10,header=str(len(rows)),comments='')
# Direct moderate-range comparison with upstream. The public monotone PDF
# is numerical; its analytic CDF and PPF are compared instead.
checks=0
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for obj,ref,points in [
        (Transf_gen(stats.norm,np.exp,np.log,a=0),stats.lognorm(1),[.1,.3,1.,2.,10.]),
        (Transf_gen(stats.norm,lambda x:-np.exp(x),lambda y:np.log(-y),b=0,decr=True),
         Reflected(stats.lognorm(1)),[-10.,-2.,-1.,-.3,-.1]),
        (TransfTwo_gen(stats.norm,np.square,np.sqrt,lambda y:-np.sqrt(y),
                       lambda y:.5/np.sqrt(y),lambda y:-.5/np.sqrt(y),a=0,shape='u'),
         stats.chi2(1),[.02,.1,.5,2.,10.]),
        (TransfTwo_gen(stats.norm,lambda x:-x*x,lambda y:np.sqrt(-y),lambda y:-np.sqrt(-y),
                       lambda y:-.5/np.sqrt(-y),lambda y:.5/np.sqrt(-y),b=0,shape='hump'),
         Reflected(stats.chi2(1)),[-10.,-2.,-.5,-.1,-.02])]:
        np.testing.assert_allclose(obj.cdf(points),[ref.cdf(y) for y in points],rtol=1e-12,atol=1e-14)
        checks+=len(points)
        if isinstance(obj,TransfTwo_gen):
            np.testing.assert_allclose(obj.pdf(points),[ref.pdf(y) for y in points],rtol=1e-12,atol=1e-14)
            checks+=len(points)
        else:
            np.testing.assert_allclose(obj.ppf(pvals),[ref.ppf(p) for p in pvals],rtol=1e-12,atol=1e-14)
            checks+=len(pvals)
print(f'{len(rows)} evaluation/quantile rows, {len(cases)} models; {checks} direct upstream comparisons passed')
