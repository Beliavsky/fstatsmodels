#!/usr/bin/env python3
"""Direct upstream likelihood comparisons plus independent high-precision stress cases.

Existing fit fixtures supply reference means/scales; separate sidecars avoid
changing their historic data formats. Run with statsmodels 0.14.6, scipy, mpmath.
"""
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.special import ive, gammaln, logsumexp
from statsmodels.genmod.families import Tweedie

ROOT = Path(__file__).resolve().parents[1] / 'test/fixtures'
mp.mp.dps = 65

def high_precision(y, mu, p, phi, w):
    y, mu, p, phi, w = map(mp.mpf, (y, mu, p, phi, w))
    phi /= w
    q = 2-p
    lam = mu**q/(phi*q)
    if y == 0:
        return float(-lam)
    r = q/(p-1)
    t = y/(phi*(p-1)*mu**(p-1))
    # Independent uncentered compound-Poisson gamma log terms, in arbitrary precision.
    mode = max(1, int(mp.nint(y**q/(phi*q))))
    def term(j):
        return j*mp.log(lam)-mp.loggamma(j+1)+j*r*mp.log(t)-mp.loggamma(j*r)
    top = term(mode)
    total = mp.mpf(1)
    for direction in [-1, 1]:
        j = mode
        prev = top
        while True:
            j += direction
            if j < 1:
                break
            z = term(j)
            total += mp.exp(z-top)
            if z < prev and z-top < -100:
                break
            prev = z
    return float(top+mp.log(total)-lam-t-mp.log(y))

def upstream(y,mu,p,phi,vw):
    return Tweedie(var_power=p).loglike_obs(np.asarray(y),np.asarray(mu),var_weights=np.asarray(vw),scale=phi)

rng=np.random.default_rng(3912026)
rows=[]; direct=0
for p in (1.08,1.2,1.35,1.5,1.65,1.8,1.93):
    for j in range(24):
        mu=float(np.exp(rng.uniform(-2,2))); y=float(mu*np.exp(rng.uniform(-1.5,1.5))) if j%7 else 0.
        phi=float(np.exp(rng.uniform(-.6,1.2))); w=float(np.exp(rng.uniform(-.7,.7)))
        ref=float(upstream([y],[mu],p,phi,[w])[0])
        hp=high_precision(y,mu,p,phi,w)
        np.testing.assert_allclose(ref,hp,rtol=3e-8,atol=3e-8)
        rows.append((y,mu,p,phi,w,hp)); direct+=1
# Underflow/overflow of ordinary Wright function, very small densities, near endpoints,
# narrow mixtures, and near-saturated means; use the independent high-precision mixture.
for p in (1.00001,1.001,1.01,1.3,1.5,1.9,1.99,1.99999):
    q=2-p
    for lam in (1e-5,.3,3.5,17.1,500.):
        y=1.7; phi=y**q/(q*lam); mu=y*(1.0000003 if lam>1 else .35); w=1.
        rows.append((y,mu,p,phi,w,high_precision(y,mu,p,phi,w)))
# p=3/2: at saturation the exact density is lambda*exp(-2lambda)*I_1(2lambda)/y.
# Scaled I_1 gives an independent large-intensity reference without cancellation.
for lam in (1e-100,1e-20,1e-5,1.,100.,1e4,1e6,1e8,1e9):
    y=2.; phi=2*np.sqrt(y)/lam
    ref=np.log(lam)+np.log(ive(1,2*lam))-np.log(y)
    if not np.isfinite(ref): # scipy ive has a finite large-argument implementation limit
        ref=float(mp.log(lam)+mp.log(mp.besseli(1,2*mp.mpf(lam)))-2*mp.mpf(lam)-mp.log(y))
    rows.append((y,y,1.5,phi,1.,ref))
# Check the mixed measure change of units (density only, not mass at zero).
for y in (0., 1.3):
    for factor in (1e-100,1e-20,1e20,1e100):
        p=1.7; mu=1.1; phi=.65; w=1.3
        ref=high_precision(y,mu,p,phi,w)-(np.log(factor) if y else 0.)
        rows.append((factor*y,factor*mu,p,phi*factor**(2-p),w,ref))
with (ROOT/'glm_tweedie_likelihood_reference.dat').open('w') as f:
    f.write(f'{len(rows)}\n')
    np.savetxt(f,rows,fmt='%.17g')
print(f'{len(rows)} observation references, {direct} direct upstream vs high-precision checks')

# Independent direct Poisson/Gamma mixture for the moderate fit fixtures.
# This avoids the known loss of accuracy of scipy.special.wright_bessel at
# some arguments. The 225 standalone cases use higher precision references.
max_upstream_error=0.
fit_count=0
finite_upstream=0

def fit_ll(y,mu,p,phi,fw,vw):
    global max_upstream_error,fit_count,finite_upstream
    q=2-p; r=q/(p-1); disp=phi/vw
    lam=mu**q/(disp*q); obs=-lam.copy()
    for i in np.flatnonzero((y>0)&(fw>0)):
        center=y[i]**q/(disp[i]*q)
        nmax=int(max(100,center+20*np.sqrt(center)+100))
        j=np.arange(1,nmax+1,dtype=float)
        a=j*r; t=y[i]/(disp[i]*(p-1)*mu[i]**(p-1))
        terms=j*np.log(lam[i])-gammaln(j+1)+a*np.log(t)-gammaln(a)
        obs[i]=logsumexp(terms)-lam[i]-t-np.log(y[i])
    ref=np.sum(fw*obs)
    active=fw>0
    direct=np.sum(fw[active]*upstream(y[active],mu[active],p,phi,vw[active]))
    if np.isfinite(direct):
        finite_upstream+=1
        max_upstream_error=max(max_upstream_error,abs(direct-ref)/(1+abs(ref)))
        np.testing.assert_allclose(direct,ref,rtol=1e-5,atol=1e-5)
    fit_count+=1
    return ref

def read_lines(name):
    with (ROOT/name).open() as f:
        return [np.fromstring(line,sep=' ') for line in f if line.strip()]

# Existing ordinary non-log fits: 7 sandwich covariances after stats; two margins lines.
lines=read_lines('glm_tweedie_links_reference.dat'); ncase=int(lines[0][0]); i=1; out=[]
for _ in range(ncase):
    n,nx,k,add,mode,lid,p,a=lines[i]; y=lines[i+1]; fw=lines[i+4]; vw=lines[i+5]; mu=lines[i+14]
    # header, y, x, off, fw, vw, g1, g2, start, beta, cov, se, z, pv, mu, rr, variance, stats
    phi=lines[i+17][3]; ll=fit_ll(y,mu,p,phi,fw,vw); out.append(ll)
    i+=27
assert i==len(lines),(i,len(lines))
assert np.all(np.isfinite(out))
np.savetxt(ROOT/'glm_tweedie_links_llf_reference.dat',out,fmt='%.17g')

# Existing regularized fits: final (possibly refitted) means and fixed dispersion.
lines=read_lines('glm_tweedie_regularized_reference.dat'); ncase=int(lines[0][0]); i=1; out=[]
for _ in range(ncase):
    fam,power,n,k,ins,phi,l1,rf,p,mode,m=lines[i]; n,k,m=int(n),int(k),int(m)
    y=lines[i+1]; fw=lines[i+4]; vw=lines[i+5]; mu=lines[i+10+n]
    # header; y,off,expo,fw,vw,a,start; n x-rows; b,bf,fm,stats; k cov-rows; optional selection
    ll=fit_ll(y,mu,p,phi,fw,vw); out.append(ll)
    i+=12+n+k+(m>0)
assert i==len(lines),(i,len(lines))
assert np.all(np.isfinite(out))
np.savetxt(ROOT/'glm_tweedie_regularized_llf_reference.dat',out,fmt='%.17g')
print(f'{len(out)} regularized and 64 ordinary fit likelihood references')

# Original log-link fixtures, including the unweighted legacy fitter.
lines=read_lines('glm_power_reference.dat'); i=1; out=[]
for _ in range(int(lines[0][0])):
    fam,n,k,add,kp,p=lines[i]; n,k,kp=int(n),int(k),int(kp)
    y=lines[i+1]; mu=lines[i+6+n+kp]; stats=lines[i+8+n+kp]
    if fam==3:
        out.append(fit_ll(y,mu,p,stats[0],np.ones(n),np.ones(n)))
    i+=9+n+kp
assert i==len(lines),(i,len(lines))
np.savetxt(ROOT/'glm_power_llf_reference.dat',out,fmt='%.17g')
lines=read_lines('glm_power_weights_reference.dat'); i=1; out=[]
for _ in range(int(lines[0][0])):
    fam,code,n,k,kp,add,mode,p=lines[i]; n,k,kp=int(n),int(k),int(kp)
    y=lines[i+1]; fw=lines[i+4]; vw=lines[i+5]
    mu=lines[i+8+n+kp]; stats=lines[i+10+n+kp]
    if fam==4:
        out.append(fit_ll(y,mu,p,stats[0],fw,vw))
    i+=11+n+kp
assert i==len(lines),(i,len(lines))
np.savetxt(ROOT/'glm_power_weights_llf_reference.dat',out,fmt='%.17g')
print(f'{fit_count} fit likelihood references; {finite_upstream} finite upstream values; maximum scaled upstream discrepancy {max_upstream_error:.6g}')
