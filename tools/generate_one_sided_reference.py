#!/usr/bin/env python3
"""Independent SciPy references for statsmodels 0.15 one-sided CI formulas.
The older 0.14.6 two-sided interfaces are cross-checked at twice alpha when
possible. No Python dependency is needed by the Fortran fixture reader.
"""
from pathlib import Path
import math
import warnings
import numpy as np
from scipy import stats, optimize
from statsmodels.stats.proportion import proportion_confint
from statsmodels.stats.rates import confint_poisson

ROOT = Path(__file__).resolve().parents[1]
PROPM = ('normal','wilson','agresti_coull','beta','jeffreys','binom_test')
RATEM = ('score','wald','waldccv','exact-c','jeffreys','sqrt','sqrt-cent','sqrt-a','sqrt-v','sqrt-centcc','midp-c')
ALTS = ('two-sided','larger','smaller')

def proportion(k,n,a,m):
    p=k/n
    z=stats.norm.isf(a)
    if m=='normal':
        d=z*math.sqrt(p*(1-p)/n); l,u=p-d,p+d
    elif m=='wilson':
        d=1+z*z/n; c=(p+z*z/(2*n))/d
        h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; l,u=c-h,c+h
    elif m=='agresti_coull':
        nn=n+z*z; c=(k+z*z/2)/nn; h=z*math.sqrt(c*(1-c)/nn); l,u=c-h,c+h
    elif m in ('beta','binom_test'):
        l=stats.beta.ppf(a,k,n-k+1) if k else 0.
        u=stats.beta.isf(a,k+1,n-k) if k<n else 1.
    else:
        l=stats.beta.ppf(a,k+.5,n-k+.5); u=stats.beta.isf(a,k+.5,n-k+.5)
    return np.clip([l,u],0,1)

def poisson(k,e,a,m):
    z=stats.norm.isf(a)
    if m=='score':
        c=k+z*z/2; h=z*math.sqrt(k+z*z/4); l,u=c-h,c+h
    elif m in ('wald','waldccv'):
        h=z*math.sqrt(k+(0.5 if m=='waldccv' else 0)); l,u=k-h,k+h
    elif m=='exact-c':
        l=stats.gamma.ppf(a,k) if k else 0.; u=stats.gamma.isf(a,k+1)
    elif m=='jeffreys':
        l=stats.gamma.ppf(a,k+.5); u=stats.gamma.isf(a,k+.5)
    elif m in ('sqrt','sqrt-cent'):
        c=k+z*z/4; h=z*math.sqrt(k+(0.375 if m=='sqrt-cent' else 0)); l,u=c-h,c+h
    elif m in ('sqrt-a','sqrt-centcc','sqrt-v'):
        shift=(z*z+2)/12 if m=='sqrt-v' else .375
        cc=.5 if m=='sqrt-centcc' else 0.
        sub=0. if m=='sqrt-v' else .375
        l=max(math.sqrt(max(0.,k+shift-cc))-z/2,0.)**2-sub
        u=(math.sqrt(k+shift+cc)+z/2)**2-sub
    else:
        # Positive-tail sums avoid subtracting half a PMF from a similar tail.
        def low(mu): return stats.poisson.sf(k,mu)+.5*stats.poisson.pmf(k,mu)-a
        def upp(mu): return stats.poisson.cdf(k-1,mu)+.5*stats.poisson.pmf(k,mu)-a
        hi=max(200.,2*k+200.)
        l=optimize.brentq(low,0.,hi,xtol=5e-324,rtol=1e-14) if k else 0.
        u=optimize.brentq(upp,0.,hi,xtol=5e-324,rtol=1e-14) if k else max(0.,-math.log(a)-math.log(2))
    return max(l/e,0.),u/e

def main():
    rng=np.random.default_rng(355)
    prop=[(0,1),(1,1),(0,100),(100,100),(1,100),(99,100),(5,20),(20,50),(1,100000000),(99999999,100000000),(50000000,100000000)]
    prop += [(int(k),int(n)) for n,k in [(n,rng.integers(n+1)) for n in rng.integers(2,10000,12)]]
    rate=[(0,1.),(0,27.5),(1,.01),(1,1.),(3,5.5),(20,50.),(100,1e-6),(1000,1e6),(1000000,500.),(100000000,2e7)]
    rate += [(int(k),float(e)) for k,e in zip(rng.integers(1,1000,8),np.exp(rng.uniform(-4,4,8)))]
    # Extreme tails are evaluated directly, not through 1-alpha.
    alphas=(0.05,0.2,0.5,0.8,1e-9,1e-20)
    rows=[]
    for k,n in prop:
        for m in PROPM:
            for a in alphas:
                for alt in ALTS:
                    if m=='binom_test' and alt=='two-sided': continue
                    t=a/2 if alt=='two-sided' else a
                    l,u=proportion(k,n,t,m)
                    if t<.5 and t>=1e-9 and m!='binom_test':
                        old=proportion_confint(k,n,alpha=2*t,method=m)
                        np.testing.assert_allclose([l,u],old,rtol=1e-7,atol=1e-9)
                    if alt=='larger': l=0.
                    if alt=='smaller': u=1.
                    rows.append(('prop',k,n,1.,m,a,alt,l,u))
    for k,e in rate:
        for m in RATEM:
            for a in alphas:
                for alt in ALTS:
                    t=a/2 if alt=='two-sided' else a
                    # SciPy's very-large-shape extreme-tail approximations are
                    # not reliable references; use moderate alpha for these.
                    if k>=1000000 and t<1e-6 and m in ('midp-c','exact-c','jeffreys'): continue
                    l,u=poisson(k,e,t,m)
                    if t<.5 and t>=1e-9 and m!='midp-c':
                        old=confint_poisson(k,e,method=m,alpha=2*t)
                        np.testing.assert_allclose([l,u],old,rtol=1e-7,atol=1e-9)
                    if alt=='larger': l,u=0.,max(0.,u)
                    if alt=='smaller': u=float('inf')
                    rows.append(('rate',k,1,e,m,a,alt,l,u))
    with (ROOT/'test/fixtures/one_sided_reference.txt').open('w') as f:
        for family,k,n,e,m,a,alt,l,u in rows:
            f.write(f'{family} {k} {n} {e:.17g} {m} {a:.17g} {alt} {l:.17g} {u:.17g}\n')
    print(f'{len(rows)} reference cases written')
if __name__=='__main__':
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        main()
