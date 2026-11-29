#!/usr/bin/env python3
"""Independent references: conditional quadrature, exact reductions, and SciPy CDFs."""
from pathlib import Path
from inspect import signature
import numpy as np
from scipy import stats, integrate, special

ROOT = Path(__file__).resolve().parents[1]
NINF, INF = -np.inf, np.inf
cases = []

def interval(a, b, dist):
    if a >= 0:
        return dist.sf(a) - dist.sf(b)
    return dist.cdf(b) - dist.cdf(a)

def add(a, b, r, df=INF, ref=None, exact=False, kind=''):
    a, b, r = np.asarray(a), np.asarray(b), np.asarray(r)
    if ref is None:
        if len(a) == 1:
            ref = interval(a[0], b[0], stats.norm if np.isinf(df) else stats.t(df))
            exact = True
        elif len(a) == 2:
            rho = r[0, 1]
            # Independent conditional-density integration over the original x coordinate.
            def f(x):
                if np.isinf(df):
                    d = stats.norm
                    scale = np.sqrt(1-rho*rho)
                else:
                    d = stats.t(df+1)
                    scale = np.sqrt((df+x*x)/(df+1)*(1-rho*rho))
                base = stats.norm if np.isinf(df) else stats.t(df)
                return base.pdf(x)*interval((a[1]-rho*x)/scale,(b[1]-rho*x)/scale,d)
            ref = integrate.quad(f,a[0],b[0],epsabs=2e-13,epsrel=2e-11,limit=250)[0]
        else:
            if np.isinf(df):
                # SciPy versions before the rng keyword use an internal integrator.
                random_options = ({'rng': np.random.default_rng(749)}
                                  if 'rng' in signature(stats.multivariate_normal.cdf).parameters
                                  else {})
                ref = stats.multivariate_normal.cdf(b,cov=r,lower_limit=a,maxpts=1500000,
                    abseps=1e-9,releps=1e-8,**random_options)
            else:
                ref = stats.multivariate_t.cdf(b,shape=r,df=df,lower_limit=a,maxpts=1800000,
                    random_state=np.random.default_rng(749))
    cases.append((a,b,r,df,float(ref),exact,kind))

# Exact univariate, free-coordinate and independent reductions.
for df in [INF,0.5,3.5,12.0]:
    for a,b in [(-1.1,0.75),(3.,4.3),(NINF,-2.),(0.,INF),(NINF,INF)]:
        add([a],[b],[[1.]],df,kind='univariate')
    add([NINF,-.8,NINF],[INF,.2,INF],[[1,.3,-.1],[.3,1,.4],[-.1,.4,1]],df,
        ref=interval(-.8,.2,stats.norm if np.isinf(df) else stats.t(df)),exact=True,kind='free')
for d in [2,3,5,10]:
    a=np.linspace(-2.,-.2,d);b=np.linspace(.3,1.5,d)
    add(a,b,np.eye(d),ref=np.prod([interval(x,y,stats.norm) for x,y in zip(a,b)]),exact=True,kind='independent normal')
for df in [INF,.5,5.]:
    for r in [-.95,-.4,.2,.85,.999]:
        add([0,NINF],[INF,0],[[1,r],[r,1]],df,ref=.25-np.arcsin(r)/(2*np.pi),exact=True,kind='orthant')
    r=np.array([[1,.5,-.2],[.5,1,.35],[-.2,.35,1]])
    s=np.array([-1,1,1]); rs=r*s[:,None]*s[None,:]
    add([NINF,0,0],[0,INF,INF],r,df,ref=.125+np.arcsin(rs[np.tril_indices(3,-1)]).sum()/(4*np.pi),exact=True,kind='orthant')
# Nontrivial bivariate rectangles, including strong correlation, heavy tails,
# unequal limits, and small positive probabilities.
for df in [INF,.5,2.5,10.]:
    for rho in [-.8,-.25,.4,.9]:
        for a,b in [([-1.4,-.7],[.9,1.3]),([NINF,.15],[.6,INF])]:
            add(a,b,[[1,rho],[rho,1]],df,kind='conditional quad')
    add([2.,1.6],[3.5,INF],[[1,.6],[.6,1]],df,kind='tail quad')
# Higher-dimensional references with one-factor conditional independence.
for n in [3,5,8]:
    for rho in [.15,.65]:
        a=np.linspace(-1.3,-.6,n);b=np.linspace(.2,1.1,n)
        r=np.eye(n)*(1-rho)+rho
        def f(x):
            aa=(a-np.sqrt(rho)*x)/np.sqrt(1-rho)
            bb=(b-np.sqrt(rho)*x)/np.sqrt(1-rho)
            return stats.norm.pdf(x)*np.prod(special.ndtr(bb)-special.ndtr(aa))
        ref=integrate.quad(f,-12,12,epsabs=2e-13,epsrel=2e-12)[0]
        add(a,b,r,ref=ref,kind='one-factor quad')
# For higher-dimensional zero-threshold orthants, the t distribution
# has exactly the same signs as the underlying multivariate normal.
for n in [4,6]:
    rho=.55
    r=np.eye(n)*(1-rho)+rho
    ref=integrate.quad(lambda x: stats.norm.pdf(x)*special.ndtr(np.sqrt(rho/(1-rho))*x)**n,
                       -12,12,epsabs=2e-13,epsrel=2e-12)[0]
    for df in [INF,.5,5.]:
        add(np.zeros(n),np.full(n,INF),r,df,ref=ref,kind='scale-independent orthant')
# Even a diagonal t shape does not imply independent marginals.
for n in [3,6]:
    for df in [.8,4.,18.]:
        a=np.linspace(-1.7,-.3,n);b=np.linspace(.1,1.3,n)
        # Integrate over the gamma variable's CDF: no truncation of the tails.
        def f(u):
            scale=np.sqrt(special.gammaincinv(df/2,u)/(df/2))
            return np.prod(special.ndtr(b*scale)-special.ndtr(a*scale))
        ref=integrate.quad(f,0,1,epsabs=1e-12,epsrel=1e-10,limit=300)[0]
        add(a,b,np.eye(n),df,ref=ref,kind='gamma mixture quad')
# Non-equicorrelated dense matrices and mixed open bounds. Independent
# SciPy randomized integration with substantially larger evaluation budgets.
rng=np.random.default_rng(1367)
for n in [3,4,6]:
    q=rng.normal(size=(n,n));r=q@q.T+np.eye(n)*n*.35
    d=np.sqrt(r.diagonal());r=r/d[:,None]/d[None,:]
    a=np.linspace(-1.1,-.3,n);b=np.linspace(.25,1.5,n);a[0]=NINF;b[-1]=INF
    for df in [INF,3.5,15.]:
        add(a,b,r,df,kind='SciPy multivariate cdf')

# Use finite sentinels for infinities in portable list-directed Fortran input.
def val(x):
    if np.isposinf(x): return '1.0e300'
    if np.isneginf(x): return '-1.0e300'
    return f'{x:.17e}'
path=ROOT/'test'/'fixtures'/'multivariate_probability_reference.dat'
with path.open('w') as f:
    print(len(cases),file=f)
    for a,b,r,df,ref,exact,kind in cases:
        print(len(a),val(df),val(ref),int(exact),file=f)
        print(' '.join(map(val,a)),file=f);print(' '.join(map(val,b)),file=f)
        for row in r:print(' '.join(map(val,row)),file=f)
print(f'Generated {len(cases)} cases ({sum(c[5] for c in cases)} exact); {sum(c[6]=="SciPy multivariate cdf" for c in cases)} SciPy multivariate CDF references')
