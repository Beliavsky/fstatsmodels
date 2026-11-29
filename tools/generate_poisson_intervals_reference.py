#!/usr/bin/env python3
"""Reference discrete quantile and tolerance limits from statsmodels 0.14.6.

Compute an independent integer inverse from SciPy's regularized gamma tails;
check public statsmodels routines separately (they can lose the upper tail near
one). Mid-p rate limits are independently inverted with scipy.optimize.brentq.
The fixture is plain text so Fortran verification needs no Python dependencies.
"""
from pathlib import Path
import warnings
import math
import mpmath as mp
import numpy as np
from scipy import stats, special, optimize
from statsmodels.stats import rates

ROOT = Path(__file__).resolve().parents[1]
METHODS = ('exact-c', 'gamma', 'score', 'wald', 'waldccv', 'jeffreys',
           'jeff', 'sqrt', 'sqrt-cent', 'sqrt-a', 'sqrt-v', 'sqrt-centcc', 'midp-c')
ALTS = ('two-sided', 'larger', 'smaller')

def rate_limits(count, method, alpha):
    if method != 'midp-c':
        return rates.confint_poisson(count, 1., method=method, alpha=alpha)
    tail = alpha/2
    def lower(mu):
        return stats.poisson.sf(count, mu) + .5*stats.poisson.pmf(count, mu) - tail
    def upper(mu):
        return stats.poisson.cdf(count-1, mu) + .5*stats.poisson.pmf(count, mu) - tail
    hi = max(100., 2*count+100.)
    l = 0. if count == 0 else optimize.brentq(lower, 0., hi, xtol=1e-12)
    u = optimize.brentq(upper, 0., hi, xtol=1e-12)
    return l, u

def poisson_upper_recurrence(k, mu):
    # Independent, high-precision log-PMF anchor followed by a positive recurrence.
    # k must be above the mode. The geometric bound makes the omitted tail <1e-16
    # relative to the first included term. Avoid SciPy's large-shape gamma
    # approximation in this extreme-tail region.
    n = k+1
    with mp.workdps(60):
        m = mp.mpf(float(mu))
        pmf = float(mp.exp(-m+n*mp.log(m)-mp.loggamma(n+1)))
    r = mu/(n+1)
    if pmf == 0 or r == 0: return pmf
    steps = max(1, math.ceil(math.log(1e-17*(1-r))/math.log(r)))
    terms = np.cumprod(mu/np.arange(n+1,n+steps+1,dtype=float))
    return pmf*(1.+math.fsum(terms))

def inv(mu, prob, upper=False):
    if mu == 0:
        return 0
    if prob > .5:
        prob = 1.-prob
        upper = not upper
    use_recurrence = upper and mu>=1e5 and prob<1e-8
    def reached(k):
        if use_recurrence:
            # The target is well above the mode. Avoid summing near the mode
            # during bracketing, where a simple geometric bound is inefficient.
            if k<mu+2*math.sqrt(mu): return False
            return poisson_upper_recurrence(k,mu)<=prob
        return (special.gammainc(k+1., mu) <= prob if upper
                else special.gammaincc(k+1., mu) >= prob)
    lo, hi = -1, max(1, int(np.ceil(mu)))
    while not reached(hi):
        hi *= 2
    while hi-lo > 1:
        k = (lo+hi)//2
        if reached(k): hi = k
        else: lo = k
    assert reached(hi) and (hi == 0 or not reached(hi-1))
    return hi

def expected(family, count, exposure, new, method, alpha, prob, alt):
    l, u = rate_limits(count, method, alpha if alt == 'two-sided' else 2*alpha)
    l, u = l*(new/exposure), u*(new/exposure)
    if family == 'quantile':
        low = 0 if alt == 'larger' else inv(l, prob)
        high = -1 if alt == 'smaller' else inv(u, prob)
    else:
        tail = (1.-prob)/(2 if alt == 'two-sided' else 1)
        low = (0 if alt == 'larger' else inv(l, prob, upper=True)
               if alt == 'smaller' else inv(l, tail))
        high = (-1 if alt == 'smaller' else inv(u, prob)
                if alt == 'larger' else inv(u, tail, upper=True))
    return low, high, l, u

rows=[]
direct=0
mismatch=[]

def add(family, count, exposure, new, method, alpha, prob, alt, check=True):
    global direct
    l,u,ml,mu=expected(family, count, exposure, new, method, alpha, prob, alt)
    match=False
    if check:
        fn = rates.confint_quantile_poisson if family=='quantile' else rates.tolerance_int_poisson
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            try:
                py_l,py_u=fn(count, exposure, prob=prob, exposure_new=new, method=method,
                             alpha=alpha, alternative=alt)
                match=(py_l==l and ((u==-1 and np.isposinf(py_u)) or py_u==u))
            except (ValueError, RuntimeError, FloatingPointError):
                match=False
        if match: direct+=1
        else: mismatch.append((family,count,exposure,new,method,alpha,prob,alt,l,u))
    rows.append((family,count,exposure,new,method,alpha,prob,alt,l,u,ml,mu))

# All eleven methods plus two aliases; all alternatives and both interval types.
for method in METHODS:
    for family in ('quantile','tolerance'):
        for alt in ALTS:
            for count,exposure,new,alpha,prob in ((0,2.,1.,.05,.95),
                (1,.7,3.,.1,.8),(3,5.,.8,.025,.5),(12,3.,2.,.01,.975),
                (80,100.,23.,.2,.99),(1500,100.,200.,.05,.9),
                (7,2.,0.,.05,.95)):
                add(family,count,exposure,new,method,alpha,prob,alt)
# Deterministic additional cases with varied inputs and quantile probabilities.
rng=np.random.default_rng(240)
for i in range(160):
    count=int(rng.integers(0,1000)); exposure=float(np.exp(rng.uniform(-2,5)))
    new=float(np.exp(rng.uniform(-3,4))); alpha=float(rng.uniform(.005,.25))
    prob=float(rng.uniform(.001,.999))
    add(('quantile','tolerance')[i%2],count,exposure,new,METHODS[i%len(METHODS)],
        alpha,prob,ALTS[i%3])
# Large counts, stable incomplete-gamma evaluations, and extreme tail probabilities.
for count,exposure,new in ((30,1.,1000000.),(100000,1.,1.),(1000000,10.,10.),
                          (10000000,1.,2.),(100000000,1.,.5), (100000000,1.,.99)):
    for method in ('exact-c','score','jeffreys'):
        for prob in (.025,.5,.999999999999,1e-30):
            add('quantile',count,exposure,new,method,.05,prob,'two-sided')
        for prob in (.99, np.nextafter(1.,0.)):
            add('tolerance',count,exposure,new,method,.01,float(prob),'two-sided')
# Independent direct-tail inversion where upstream PPF rounds a tail to zero.
for count in (0,1,30,1000):
    for alt in ALTS:
        add('tolerance',count,1.,2.,'exact-c',.05,float(np.nextafter(1.,0.)),alt)
        add('quantile',count,1.,2.,'exact-c',1e-12,1e-50,alt)
# One-sided tiny content: never form 1-prob when it rounds to 1.
for count in (30,10000,1000000):
    for alt in ('larger','smaller'):
        add('tolerance',count,1.,2.,'exact-c',.05,1e-50,alt)
# Extreme exposure units, without intermediate overflow or underflow.
for exposure,new in ((1e-300,2e-300),(1e300,2e300),(1e300,1e-300)):
    for family in ('quantile','tolerance'):
        add(family,12,exposure,new,'exact-c',.05,.95,'two-sided',check=False)

path=ROOT/'test'/'fixtures'/'poisson_intervals_reference.txt'
with path.open('w') as f:
    f.write('# family count exposure exposure_new method alpha prob alternative lower upper(-1=inf) lower_mean upper_mean\n')
    for family,count,exp,new,m,alpha,prob,alt,l,u,ml,mu in rows:
        f.write(f'{family} {count} {exp:.17g} {new:.17g} {m} {alpha:.17g} {prob:.17g} {alt} {l} {u} {ml:.17g} {mu:.17g}\n')
print(f'{len(rows)} reference intervals, {direct} direct statsmodels matches, {len(mismatch)} upstream differences')
for row in mismatch[:12]: print('upstream difference:',row)
