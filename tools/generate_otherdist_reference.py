#!/usr/bin/env python3
"""Independent SciPy mixture and winsorized-distribution reference calculations."""
from pathlib import Path
import numpy as np
from scipy import stats
from scipy.special import logsumexp
from scipy.optimize import brentq
from statsmodels.sandbox.distributions.otherdist import ParametricMixtureD, ClippedContinuous

ROOT = Path(__file__).resolve().parents[1]
mixtures = {
    1: ([.2,.3,.5], [stats.norm(-2,.7),stats.norm(.5,1.3),stats.norm(3,2)]),
    2: ([1e-250,1.,.1], [stats.norm(-40,1),stats.norm(0,.7),stats.norm(3,2)]),
    3: ([2.,3.,4.], [stats.logistic(-1,2),stats.expon(0,1.5),stats.uniform(-2,5)]),
    4: (stats.poisson(2.5).pmf(np.arange(13)),[stats.norm(k,.4+.1*k) for k in range(13)]),
    5: ([.5,.5],[stats.uniform(-2,1),stats.uniform(3,1)]),
    6: ([1e-300,1e300],[stats.uniform(-2,1),stats.uniform(3,1)]),
}
clipped = {
    1: (stats.norm(.5,1.3),0.,np.inf),
    2: (stats.norm(-1.,2.),-np.inf,1.25),
    3: (stats.norm(0.,1.),-1.5,2.),
    4: (stats.uniform(-2,5),-1.,1.),
    5: (stats.uniform(-2,5),4.,np.inf),
    6: (stats.norm(),.7,.7),
    7: (stats.norm(),-40.,40.),
    8: (stats.uniform(-2,5),-np.inf,-3.),
    9: (stats.logistic(-1,2),-1000.,1000.),
    10: (stats.norm(),-np.inf,np.inf),
}

def mixlog(case,x,method):
    w, ds = mixtures[case]
    lw = np.log(w)
    lw -= logsumexp(lw)
    return float(logsumexp([l+getattr(d,method)(x) for l,d in zip(lw,ds)]))

def mixquant(case,p,upper):
    # Solve the smaller tail, using independent SciPy log-probability functions.
    method = 'logsf' if upper else 'logcdf'
    target = np.log(p)
    if p > .5:
        method = 'logcdf' if upper else 'logsf'
        target = np.log1p(-p)
    return brentq(lambda x: mixlog(case,x,method)-target,-5000,5000,xtol=2e-13,rtol=1e-14)

def cliplog(case,x):
    d,a,b = clipped[case]
    lo,hi = np.clip(d.support(),a,b)
    lp = d.logpdf(x) if a<x<b and lo<hi else -np.inf
    lm = -np.inf
    if lo==hi and x==lo:
        lm = 0.
    elif lo<hi and np.isfinite(x):
        if x==a: lm=d.logcdf(x)
        elif x==b: lm=d.logsf(x)
    if x<lo: lc,ls=-np.inf,0.
    elif x>=hi: lc,ls=0.,-np.inf
    else: lc,ls=d.logcdf(x),d.logsf(x)
    return lp,lm,lc,ls

prob=[]; quant=[]; cprob=[]; cquant=[]
for case in mixtures:
    xs=np.unique(np.r_[np.linspace(-8,12,41),-100.,-40.,-39.,40.,100.,-1.,3.,4.])
    for x in xs:
        prob.append((case,x,*[mixlog(case,x,m) for m in ('logpdf','logcdf','logsf')]))
    if case==6: continue
    for p in [1e-300,1e-100,1e-30,1e-12,1e-6,.001,.05,.2,.4,.51,.75,.95,.999,1-1e-12]:
        # SciPy can round near bounded support, and these roots have no
        # meaningful relative accuracy in x. Avoid the plateau at p=.5.
        for u in [0,1]:
            quant.append((case,p,u,mixquant(case,p,u)))
for case,(d,a,b) in clipped.items():
    xs=np.unique(np.r_[np.linspace(-5,5,41),-1001.,-1000.,-100.,-40.,40.,100.,1000.,1001.,a,b,np.clip(d.support(),a,b)])
    for x in xs[np.isfinite(xs)]: cprob.append((case,x,*cliplog(case,x)))
    for p in [1e-300,1e-100,1e-20,1e-8,.001,.05,.25,.5,.75,.95,.999,1-1e-12]:
        for u in [0,1]:
            cquant.append((case,p,u,np.clip(d.isf(p) if u else d.ppf(p),a,b)))

# Compare finite-discrete upstream mixtures and lower clipped CDF/PDF.
# Upstream PDF intentionally combines the atom and density; compare separately.
up=ParametricMixtureD(stats.binom(5,.35),stats.norm,lambda k:(),lambda k:{'loc':k,'scale':.8+.1*k})
x=np.linspace(-4,10,48)
w=stats.binom(5,.35).pmf(np.arange(6)); ds=stats.norm(np.arange(6),.8+.1*np.arange(6))
np.testing.assert_allclose(up.pdf(x)[0],(ds.pdf(x[:,None])*w).sum(1),rtol=2e-14,atol=1e-15)
np.testing.assert_allclose(up.cdf(x)[0],(ds.cdf(x[:,None])*w).sum(1),rtol=2e-14,atol=1e-15)
upc=ClippedContinuous(stats.norm,0.)
x=np.linspace(-4,5,46)
np.testing.assert_allclose(upc.cdf(x,loc=.5,scale=1.3),np.where(x<0,0,stats.norm.cdf(x,.5,1.3)),rtol=2e-14)
np.testing.assert_allclose(upc.pdf(x,loc=.5,scale=1.3),np.where(x<0,0,np.where(x==0,stats.norm.cdf(0,.5,1.3),stats.norm.pdf(x,.5,1.3))),rtol=2e-14)
# Include upstream-comparison values in the Fortran fixtures.
mixtures[7]=(w,[stats.norm(k,.8+.1*k) for k in range(6)])
for x in np.linspace(-4,10,48): prob.append((7,x,*[mixlog(7,x,m) for m in ('logpdf','logcdf','logsf')]))

def emit(f,rows):
    f.write(str(len(rows))+'\n')
    for row in rows: f.write(' '.join(str(v) if isinstance(v,(int,np.integer)) else f'{v:.17e}' for v in row)+'\n')
with (ROOT/'test/fixtures/otherdist_reference.dat').open('w') as f:
    for rows in (prob,quant,cprob,cquant): emit(f,rows)
print(len(prob),'mixture probabilities,',len(quant),'mixture quantiles,',len(cprob),'clipping probabilities,',len(cquant),'clipping quantiles; 188 upstream scalar comparisons')
