#!/usr/bin/env python3
"""SciPy GPD probabilities and independent fixed-shape profile likelihood references."""
from pathlib import Path
import contextlib
import io
import os
import numpy as np
from scipy import stats, optimize
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/genpareto_reference.dat'
RNG = np.random.default_rng(295)
mp.mp.dps = 100


def reference_fit(data, lo, hi, fixed=None):
    # Independently profile *shape*, solving the scale score at each shape.
    y = data / np.max(data)
    def opt_scale(xi):
        if xi == 0:
            return y.mean()
        # Use a logarithmic scale/gap coordinate; some heavy-tail samples
        # have a scale orders of magnitude smaller than their maximum.
        base = max(0.,-xi)
        a = np.log(np.finfo(float).tiny if base == 0 else 2*np.spacing(base))
        b = 0.
        def score(w):
            return (1.+xi)*np.mean(y/(base+np.exp(w)+xi*y))-1.
        return base+np.exp(optimize.brentq(score, a, b, xtol=5e-14, rtol=9e-16))
    def obj(xi):
        beta = opt_scale(xi)
        return -np.mean(stats.genpareto.logpdf(y, xi, scale=beta))
    if fixed is not None:
        shape = fixed
    else:
        grid = np.linspace(lo, hi, 101)
        vals = np.array([obj(s) for s in grid])
        candidates = [(vals[0], lo), (vals[-1], hi)]
        for i in range(1, len(grid)-1):
            if vals[i] <= min(vals[i-1], vals[i+1]):
                res = optimize.minimize_scalar(obj, bounds=(grid[i-1], grid[i+1]), method='bounded',
                                               options={'xatol': 2e-13})
                candidates.append((res.fun, res.x))
        shape = min(candidates)[1]
    scale = opt_scale(shape)*data.max()
    ll = np.sum(stats.genpareto.logpdf(data, shape, scale=scale))
    return shape, scale, ll


def write_row(f, vals):
    f.write(' '.join(f'{float(x):.17g}' for x in vals)+'\n')


def main():
    evals = []
    shapes = [-3.,-1.,-.9,-.6,-.4,-.01,-1e-12,0.,1e-12,.01,.2,.5,1.,2.,5.]
    for xi in shapes:
        for scale, loc in [(1.,0.), (.02,-3.), (20.,5.)]:
            for p in [1e-7,.001,.1,.5,.9,.99,.999999]:
                x = stats.genpareto.ppf(p,xi,loc=loc,scale=scale)
                if xi < 0 and x >= loc-scale/xi:
                    continue
                d = stats.genpareto(xi,loc=loc,scale=scale)
                vals = [d.logpdf(x),d.logcdf(x),d.logsf(x)]
                if np.all(np.isfinite(vals)):
                    evals.append([xi,scale,loc,x,*vals])
    quant = []
    for xi in shapes:
        for scale in [.01,1.,1e8]:
            for p in [1e-300,1e-100,1e-20,1e-10,1e-4,.1,.5,.99,1.-1e-15]:
                with np.errstate(over='ignore',invalid='ignore'):
                    q = stats.genpareto.ppf(p,xi,scale=scale)
                    r = stats.genpareto.isf(p,xi,scale=scale)
                if np.isfinite(q) and np.isfinite(r):
                    quant.append([xi,scale,p,q,r])
    # Independent high-precision log-tail values for extreme exponential tails.
    for xi,scale,x in [(0.,1.,1000.),(1e-12,1.,1e7),(.1,1e-100,1e100),(-.25,1.,3.999999999)]:
        xx,ss,cc=map(mp.mpf,(x,scale,xi)); z=xx/ss
        ls=-z if cc==0 else -mp.log1p(cc*z)/cc
        lp=ls-mp.log1p(cc*z)-mp.log(ss)
        lc=mp.log(-mp.expm1(ls)) if ls > -100 else mp.mpf(0)
        evals.append([xi,scale,0.,x,float(lp),float(lc),float(ls)])
    fits=[]
    for xi in [-.8,-.4,-.1,0.,.3,.8,1.8,4.]:
        for n in [60,200,600]:
            for scale in [.1,5.]:
                y = stats.genpareto.rvs(xi,scale=scale,size=n,random_state=RNG)
                fits.append((y,-.9,5.,None))
    for xi,lo,hi in [(-.7,-.3,3.),(2.,-.9,.4),(-.2,.05,.5),(.3,-.8,-.1)]:
        y = stats.genpareto.rvs(xi,scale=2.,size=400,random_state=RNG)
        fits.append((y,lo,hi,None))
    for xi in [-.8,-.4,0.,.3,2.]:
        y = stats.genpareto.rvs(xi,scale=1.7,size=150,random_state=RNG)
        fits.append((y,-.9,5.,xi))
    # Actual upstream genpareto2 uses opposite shape sign. Import has demos/plots.
    os.environ.setdefault('MPLBACKEND','Agg')
    with contextlib.redirect_stdout(io.StringIO()):
        from statsmodels.sandbox.distributions import genpareto as upstream
    nup=0
    for c in [-.7,-.2,.2,.7]:
        x=np.array([.03,.1,.3,.6])
        for meth in ['pdf','cdf','sf']:
            np.testing.assert_allclose(getattr(upstream.genpareto2,meth)(x,c),
                                       getattr(stats.genpareto,meth)(x,-c),rtol=2e-13,atol=2e-14)
            nup+=len(x)
        p=np.array([.01,.2,.6,.9])
        for meth in ['ppf','isf']:
            np.testing.assert_allclose(getattr(upstream.genpareto2,meth)(p,c),
                                       getattr(stats.genpareto,meth)(p,-c),rtol=2e-13,atol=2e-14)
            nup+=len(p)
    print('Upstream genpareto2 comparisons:',nup)
    with OUT.open('w') as f:
        f.write(f'{len(evals)}\n')
        for row in evals: write_row(f,row)
        f.write(f'{len(quant)}\n')
        for row in quant: write_row(f,row)
        f.write(f'{len(fits)}\n')
        for y,lo,hi,fixed in fits:
            target=reference_fit(y,lo,hi,fixed)
            f.write(f'{len(y)} {int(fixed is not None)}\n')
            write_row(f,[lo,hi,0. if fixed is None else fixed,*target])
            write_row(f,y)
    print(f'{len(evals)} evaluation cases, {len(quant)} paired quantiles, {len(fits)} fits')

if __name__ == '__main__':
    main()
