#!/usr/bin/env python3
"""Independent maximum-t references: analytic rank one/independence and polar integration."""
from pathlib import Path
import numpy as np
from scipy import integrate, optimize, stats, special

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(312)
cases = []
tukey_checks = 0


def angular_tail(a, df, c, two):
    # The radius of an isotropic bivariate t has squared radius 2*F(2,df).
    # Normal radius has squared radius chi2(2). Independent of angle.
    if two and c <= 0:
        return 1.0
    a = np.vstack((a, -a)) if two else a
    # Integrate separately between all crossings of projected loadings.
    cuts = [0., 2*np.pi]
    for i in range(len(a)):
        for v in [a[i], *[a[i]-a[j] for j in range(i)]]:
            if np.linalg.norm(v) < 1e-14:
                continue
            angle = np.arctan2(v[1], v[0]) + np.pi/2
            cuts.extend([angle % (2*np.pi), (angle+np.pi) % (2*np.pi)])
    cuts = sorted(set(cuts))
    def f(angle):
        h = np.max(a @ [np.cos(angle), np.sin(angle)])
        if c == 0:
            return float(h > 0)
        if c > 0 and h <= 0:
            return 0.
        if c < 0 and h >= 0:
            return 1.
        x = (c/h)**2
        logsurv = -x/2 if np.isinf(df) else -df/2*np.log1p(x/df)
        return np.exp(logsurv) if c > 0 else -np.expm1(logsurv)
    return sum(integrate.quad(f, lo, hi, epsabs=2e-12, epsrel=2e-12)[0]
               for lo, hi in zip(cuts[:-1], cuts[1:]) if hi-lo>1e-14)/(2*np.pi)


def append(a, df, alt, alpha, kind, tstat=None):
    global tukey_checks
    n = len(a)
    two = alt == 0
    factor = 2 if two else 1
    dist = stats.norm if np.isinf(df) else stats.t(df)
    if tstat is None:
        tstat = rng.uniform(-3.4, 4.3, n)
    c = np.abs(tstat) if two else tstat if alt == 1 else -tstat
    if kind == 0:
        absolute = two or (np.min(a)<0<np.max(a))
        tail = lambda x: min(1., 2*dist.sf(x)) if absolute else dist.sf(x)
    elif kind == 1:
        def tail(x):
            if two and x <= 0:
                return 1.
            return -np.expm1(n*np.log1p(-factor*dist.sf(x)))
    else:
        tail = lambda x: angular_tail(a, df, x, two)
    low, high = dist.isf(alpha/factor), dist.isf(alpha/(n*factor))
    crit = low if n == 1 else optimize.brentq(lambda x: tail(x)-alpha, low-1e-10, high+1e-10, xtol=1e-12)
    probs = np.array([tail(x) for x in c])
    if two and kind == 3:
        np.testing.assert_allclose(probs, stats.studentized_range.sf(np.sqrt(2)*c, 3, df), atol=2e-10)
        np.testing.assert_allclose(crit, stats.studentized_range.ppf(1-alpha, 3, df)/np.sqrt(2), atol=2e-9)
        tukey_checks += n+1
    cases.append((a@a.T, df, alt, alpha, kind, tstat, factor*dist.sf(c), probs, min(probs), crit, a.shape[1]))

for df in [np.inf, 2.5, 17.]:
    for alt in range(3):
        append(np.ones((1,1)), df, alt, .05, 0)
        append(np.array([[1.],[-1.],[1.],[-1.]]), df, alt, .8 if alt else .1, 0)
for n in [2,5,12]:
    for alt in range(3):
        append(np.eye(n), np.inf, alt, .05, 1)
for df in [np.inf, 3.5, 24.]:
    for alt in range(3):
        for rho in [-.7,.45]:
            append(np.array([[1.,0.],[rho,np.sqrt(1-rho*rho)]]), df, alt, .1 if alt else .05, 2)
# All pairwise differences among three independent group means; rank two.
for df in [np.inf, 5., 30.]:
    angles=np.array([0.,np.pi/3,2*np.pi/3])
    a=np.column_stack((np.cos(angles),np.sin(angles)))
    append(a,df,0,.05,3,np.array([.6,-1.7,2.3]))
    append(a,df,1,.2,3,np.array([-.6,-1.7,-2.3]))
    angles=np.array([0.,.9,2.1,3.5,4.8])
    append(np.column_stack((np.cos(angles),np.sin(angles))),df,0,.05,2)

# Add full rank equicorrelated normal cases, via independent common-factor quadrature.
for n,rho in [(3,.4),(5,.7),(8,.2)]:
    for alt in range(3):
        two=alt==0; factor=2 if two else 1; alpha=.05
        tstat=rng.uniform(-2.5,3.8,n)
        c=np.abs(tstat) if two else tstat if alt==1 else -tstat
        def tail(x):
            if two and x<=0: return 1.
            def f(z):
                u=(x-np.sqrt(rho)*z)/np.sqrt(1-rho)
                l=(-x-np.sqrt(rho)*z)/np.sqrt(1-rho)
                m=stats.norm.cdf(u)-stats.norm.cdf(l) if two else stats.norm.cdf(u)
                return (1-m**n)*stats.norm.pdf(z)
            return integrate.quad(f,-12,12,epsabs=1e-12,epsrel=1e-10)[0]
        probs=np.array([tail(x) for x in c])
        crit=optimize.brentq(lambda x: tail(x)-alpha,stats.norm.isf(alpha/factor)-1e-9,
                             stats.norm.isf(alpha/(factor*n))+1e-9)
        cases.append((rho*np.ones((n,n))+(1-rho)*np.eye(n),np.inf,alt,alpha,4,tstat,
                      factor*stats.norm.sf(c),probs,min(probs),crit,n))

# Full rank Student-t cases: integrate over its common scale and, for
# positive equicorrelation, over a common Gaussian factor by Hermite quadrature.
# Zero correlation is not independence for finite df.
nodes, weights = special.roots_hermitenorm(100)
weights = weights/np.sqrt(2*np.pi)
for n,rho,df in [(3,0.,3.5),(5,0.,12.),(3,.5,7.),(5,.4,20.)]:
    for alt in range(3):
        two=alt==0; factor=2 if two else 1; alpha=.05
        tstat=rng.uniform(-2.5,3.8,n)
        c=np.abs(tstat) if two else tstat if alt==1 else -tstat
        d=stats.t(df)
        def tail(x):
            if two and x<=0: return 1.
            def f(scale):
                up=(scale*x-np.sqrt(rho)*nodes)/np.sqrt(1-rho)
                low=(-scale*x-np.sqrt(rho)*nodes)/np.sqrt(1-rho)
                m=stats.norm.cdf(up)-stats.norm.cdf(low) if two else stats.norm.cdf(up)
                density=stats.chi.pdf(np.sqrt(df)*scale,df)*np.sqrt(df)
                return np.dot(weights,1-m**n)*density
            return integrate.quad(f,0,np.inf,epsabs=2e-12,epsrel=2e-11)[0]
        probs=np.array([tail(x) for x in c])
        crit=optimize.brentq(lambda x: tail(x)-alpha,d.isf(alpha/factor)-1e-9,d.isf(alpha/(factor*n))+1e-9)
        cases.append((rho*np.ones((n,n))+(1-rho)*np.eye(n),df,alt,alpha,4,tstat,
                      factor*d.sf(c),probs,min(probs),crit,n))

path=ROOT/'test/fixtures/multicontrast_reference.dat'
with path.open('w') as f:
    f.write(f'{len(cases)}\n')
    def write(v): f.write(' '.join(f'{x:.17g}' for x in np.asarray(v).ravel())+'\n')
    for r,df,alt,alpha,kind,t,raw,probs,glob,crit,rank in cases:
        f.write(f'{len(t)} {df if np.isfinite(df) else -1} {alt} {alpha} {kind} {rank}\n')
        write(r);write(t);write(raw);write(probs);write([glob,crit])
print(f'{len(cases)} cases, {tukey_checks} studentized-range cross-checks')
