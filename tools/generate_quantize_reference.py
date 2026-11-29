#!/usr/bin/env python3
"""Independent cell probabilities and upstream quantize cross-checks."""
from pathlib import Path
from itertools import product
from contextlib import redirect_stdout
from io import StringIO
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad
from statsmodels.sandbox.distributions import quantize as upstream

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(298072)
cases = []
upstream_checks = 0

def cdf(kind, theta, coords):
    if kind == 1:
        return np.prod(np.broadcast_arrays(*[np.clip(x, 0, 1) for x in coords]), axis=0)
    if kind == 2:
        return np.prod(np.broadcast_arrays(*[ndtr(x) for x in coords]), axis=0)
    if kind == 3:
        with np.errstate(divide='ignore', invalid='ignore'):
            return (sum(np.clip(x, 0, 1)**(-theta) for x in coords)-len(coords)+1)**(-1/theta)
    raise ValueError(kind)

def normal_interval(a,b):
    return ndtr(-a)-ndtr(-b) if a >= 0 else ndtr(b)-ndtr(a)

def reference(kind, theta, axes):
    d = len(axes)
    out = np.empty(tuple(len(a)-1 for a in axes))
    for ix in np.ndindex(out.shape):
        lo = np.array([axes[k][ix[k]] for k in range(d)])
        hi = np.array([axes[k][ix[k]+1] for k in range(d)])
        if kind == 1:
            p = np.prod(np.clip(hi,0,1)-np.clip(lo,0,1))
        elif kind == 2:
            p = np.prod([normal_interval(a,b) for a,b in zip(lo,hi)])
        elif kind == 3:
            # Independent explicit corner sum, long double intermediate values.
            p = np.longdouble(0)
            for bits in product((0,1), repeat=d):
                x = np.where(bits,hi,lo).astype(np.longdouble)
                p += (-1)**(d-sum(bits))*cdf(kind,np.longdouble(theta),x)
        elif kind == 4:
            # Correlated normal: direct conditional integral over the rectangle.
            s = np.sqrt(1-theta**2)
            p = quad(lambda x: np.exp(-x*x/2)/np.sqrt(2*np.pi)*normal_interval(
                (lo[1]-theta*x)/s,(hi[1]-theta*x)/s), lo[0], hi[0],
                epsabs=2e-15, epsrel=2e-12)[0]
        out[ix] = max(0,float(p))
    return out

def add(kind,theta,axes):
    global upstream_checks
    p = reference(kind,theta,axes)
    if kind != 4:
        fn = lambda coords: cdf(kind,theta,coords)
        with redirect_stdout(StringIO()):
            # Upstream list-of-slices indexing fails on current NumPy.
            got = upstream.prob_mv_grid(np.array(np.meshgrid(*axes,indexing="ij")),fn)
        np.testing.assert_allclose(got,p,atol=8e-14,rtol=1e-12)
        upstream_checks += 1
        if len(axes)==2:
            np.testing.assert_allclose(upstream.prob_quantize_cdf(*axes,lambda x,y: fn([x,y])),p,atol=8e-14)
            upstream_checks += 1
            np.testing.assert_allclose(upstream.prob_bv_rectangle([a[0] for a in axes],
                [a[-1] for a in axes],lambda x,y: fn([x,y])),p.sum(),atol=8e-14)
            upstream_checks += 1
    cases.append((kind,theta,axes,p))

for d in range(1,6):
    for kind in (1,2,3):
        for i in range(8):
            axes=[]
            for k in range(d):
                n=int(rng.integers(2,6))
                a=np.sort(rng.uniform(.015,.985,n)) if kind!=2 else np.sort(rng.uniform(-3,3,n))
                if i%2==0:
                    a=np.r_[0 if kind!=2 else -np.inf,a,1 if kind!=2 else np.inf]
                axes.append(a)
            add(kind,[.25,.7,1.5,3][i%4],axes)
for rho in (-.85,-.45,0,.35,.75,.95):
    for full in (False,True):
        a=np.array([-2.2,-.8,.15,1.5]); b=np.array([-1.8,-.25,.5,2.1,2.8])
        if full:
            a=np.r_[-np.inf,a,np.inf]; b=np.r_[-np.inf,b,np.inf]
        add(4,rho,[a,b])

with (ROOT/'test/fixtures/quantize_reference.dat').open('w') as f:
    f.write(f'{len(cases)}\n')
    for kind,theta,axes,p in cases:
        f.write(f'{kind} {theta:.17e} {len(axes)}\n')
        for a in axes:
            f.write(str(len(a))+' '+' '.join(f'{x:.17e}' for x in a)+'\n')
        f.write(' '.join(f'{x:.17e}' for x in p.ravel(order='F'))+'\n')
print(f'{len(cases)} grids; {sum(p.size for _,_,_,p in cases)} cells; {upstream_checks} upstream comparisons')
