#!/usr/bin/env python3
"""Independent references for simple-null EDF statistics and their null laws.

Run with NumPy, SciPy, statsmodels 0.14.6, mpmath. Fixtures store log tails
separately to exercise AD and order-preserving sorting at rounded endpoints.
"""
from pathlib import Path
import math
import numpy as np
import scipy.stats as st
import mpmath as mp
from statsmodels.sandbox.distributions.gof_new import GOF

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/gof_continuous_reference.dat'
rng = np.random.default_rng(2091227)
mp.mp.dps = 100


def fmt(a):
    return ' '.join(format(float(x), '.17e') for x in np.ravel(a))


def reference(lc, ls):
    order = np.argsort(lc-ls)
    lc, ls = lc[order], ls[order]
    n = len(lc)
    u = np.where(lc < -np.log(2), np.exp(lc), -np.expm1(ls))
    i = np.arange(1, n+1)
    plus = np.max(i/n-u)
    minus = np.max(u-(i-1)/n)
    cvm = np.sum((u-(i-0.5)/n)**2)+1/(12*n)
    watson = cvm-n*(u.mean()-0.5)**2
    diff = u[:, None]-u[None, :]
    a = n/4-np.minimum(np.abs(diff), 1-np.abs(diff)).sum()/n
    ad = -np.sum((2*i-1)/n*(lc+ls[::-1]))-n
    return np.array([plus, minus, max(plus,minus), plus+minus,cvm,watson,a,ad])


def kuiper(z):
    x = mp.mpf(float(z))
    if x == 0:
        return 1.
    if x < 1.2:
        return float(1-mp.sqrt(2*mp.pi)*mp.pi**2/x**3*mp.fsum(
            j*j*mp.exp(-mp.pi**2*j*j/(2*x*x)) for j in range(1,101)))
    return float(mp.fsum(2*(4*j*j*x*x-1)*mp.exp(-2*j*j*x*x) for j in range(1,101)))


def circular(a):
    x = mp.mpf(float(a))
    if x == 0:
        return 1.
    if x < .08:
        return float(1-mp.fsum(2*(-1)**j*mp.erfc((2*j+1)/mp.sqrt(8*x)) for j in range(100)))
    return float(mp.fsum(4/mp.pi*(-1)**j/(2*j+1)*mp.exp(-mp.pi**2*(2*j+1)**2*x/2) for j in range(100)))


cases = []
upstream = 0
for n in (1,2,3,5,10,25,50,100,250):
    for _ in range(6):
        u = rng.uniform(size=n)
        for transform in (lambda u:u, lambda u:u**2, lambda u:np.sqrt(u), lambda u:0.2+0.6*u):
            p=transform(u)
            lc,ls=np.log(p),np.log1p(-p)
            ref=reference(lc,ls)
            g=GOF(p,lambda x:x)
            np.testing.assert_allclose(ref, [getattr(g,t) for t in ('d_plus','d_minus','d','v','wsqu','usqu','a','asqu')], rtol=1e-11,atol=1e-12)
            upstream+=8
            cases.append((lc,ls,ref))
    p=(np.arange(n)+.5)/n
    cases.append((np.log(p),np.log1p(-p),reference(np.log(p),np.log1p(-p))))
for x in ([-100.,-50.,-40.,-9.,-1.,0.,1.,8.,9.,20.,50.,100.], [-20., -10., -5., 0.5, 10, 20, 40],
          [8.,9.,10.,11.,12.,20.], [-1000.,-100.,-40.,-20.], [-1000.,1000.], [50.,50.,50.]):
    x=np.array(x); lc,ls=st.norm.logcdf(x),st.norm.logsf(x)
    order=rng.permutation(len(x)); lc,ls=lc[order],ls[order]
    cases.append((lc,ls,reference(lc,ls)))
for p in ([0.,1.], [0.,0.,.5,1.], [.5,.5,.5], [0.], [1.], [0.,.5,1.,.5,0.], [0.1,.6,.2,.7]):
    p=np.asarray(p)
    with np.errstate(divide='ignore'):
        lc,ls=np.log(p),np.log1p(-p)
    cases.append((lc,ls,reference(lc,ls)))
# Standalone finite-sample one-sided probabilities, including very small tails.
ks=[]
for n in (1,2,3,5,10,20,50,100,250,500,1000,5000,10000):
    for d in sorted(set([0.,1.,.5/n,1/n,.5,.9,.999, .01,.03,.1,.2, .5/math.sqrt(n), 1/math.sqrt(n),2/math.sqrt(n),4/math.sqrt(n),10/math.sqrt(n)])):
        if d<=1:ks.append((n,d,st.ksone.sf(d,n)))
# Limiting null laws spanning both theta expansions and tails.
asym=[]
for z in np.r_[0.,np.geomspace(.04,18.,85),.819999,.82,.820001,1.199999,1.2,1.200001]:
    asym.extend([(3,z,1,st.kstwobign.sf(z)),(4,z,1,kuiper(z)),(6,(z/np.pi)**2,1,st.kstwobign.sf(z))])
for a in np.r_[0.,np.geomspace(.0001,140.,90),.079999,.08,.080001]:
    asym.append((7,a,1,circular(a)))
with OUT.open('w') as f:
    print(len(cases),file=f)
    for lc,ls,ref in cases:
        print(len(lc),file=f)
        for a,b in zip(lc,ls):print(fmt([a,b]),file=f)
        print(fmt(ref),file=f)
    print(len(ks),file=f)
    for n,d,p in ks:print(n,fmt([d,p]),file=f)
    print(len(asym),file=f)
    for t,s,n,p in asym:print(t,fmt(s),n,fmt(p),file=f)
print(f'{len(cases)} EDF cases, {len(ks)} exact one-sided KS cases, {len(asym)} asymptotic cases; {upstream} upstream statistic comparisons')

# Independently reproduce the documented local combined generator, but use the
# literal O(n^2) statistic formula above, including the plus-one correction.
def uniform_stream(seed):
    a=seed%2147483562+1
    b=(104729*seed+12345)%2147483398+1
    def raw():
        nonlocal a,b
        a=(40014*a)%2147483563
        b=(40692*b)%2147483399
        z=a-b
        return z if z>=1 else z+2147483562
    while True:
        hi=(raw()-1)/2147483562.
        lo=(raw()-.5)/2147483562.
        yield min(np.nextafter(1.,0.),hi+lo/2147483562.)

mc_cases=[]
for n,b,seed in [(7,300,1),(24,1200,1729),(73,600,-192), (100,500,0)]:
    u=rng.uniform(size=n)**1.5
    stat=reference(np.log(u),np.log1p(-u))
    gen=uniform_stream(seed)
    count=np.zeros(8,dtype=int)
    for _ in range(b):
        z=np.array([next(gen) for j in range(n)])
        count+=reference(np.log(z),np.log1p(-z))>=stat
    mc_cases.append((n,b,seed,u,count))
with OUT.open('a') as f:
    print(len(mc_cases),file=f)
    for n,b,seed,u,count in mc_cases:
        print(n,b,seed,file=f)
        print(fmt(u),file=f)
        print(*count,file=f)
print(f'{len(mc_cases)} Monte Carlo count references, {sum(x[1] for x in mc_cases)} replications')
