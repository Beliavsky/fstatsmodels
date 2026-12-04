#!/usr/bin/env python3
"""Independent NumPy/SciPy references for automatic Q and generalized spectral tests.

The spectral reference constructs and centers each lag's dense Gaussian Gram
matrix separately and calculates the quadratic forms for every draw directly;
it never constructs the summed bootstrap matrix used by the Fortran routine.
"""
from pathlib import Path
import math
import numpy as np
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(32800)


def scaled(x):
    if np.max(np.abs(x)) <= np.finfo(float).max/2 or np.min(x) >= 0 or np.max(x) <= 0:
        u = x-x[0]
        u /= np.max(np.abs(u))
    else:
        s = np.max(np.abs(x))
        u = x/s-x[0]/s
    return u-u.mean()


def weights(n, b, seed, method):
    state = seed
    def uniform():
        nonlocal state
        state = (48271*state) % 2147483647
        return state/2147483647
    draws = np.ones((b+1,n))
    for row in draws[1:]:
        if method == 3:
            for i in range(0,n,2):
                radius = math.sqrt(-2*math.log(uniform()))
                theta = 2*math.pi*uniform()
                row[i] = radius*math.cos(theta)
                if i+1<n:
                    row[i+1] = radius*math.sin(theta)
        else:
            for i in range(n):
                v = uniform()
                row[i] = (-1 if v<0.5 else 1) if method==1 else (
                    (1-math.sqrt(5))/2 if v<(1+math.sqrt(5))/(2*math.sqrt(5)) else (1+math.sqrt(5))/2)
    return draws


def aq(x,d,robust,adjusted,q):
    u = scaled(x)
    n = len(u)
    z = []
    for j in range(1,d+1):
        pair = u[j:]*u[:-j]
        m = n-j
        denominator = m if adjusted else n
        gamma = np.sum(pair)/denominator
        tau = np.sum(pair**2)/denominator if robust else np.mean(u**2)**2
        z.append(np.sqrt(n)*gamma/np.sqrt(tau))
    z = np.array(z)
    path = np.cumsum(z*z)
    aic = np.max(abs(z)) > np.sqrt(q*np.log(n))
    penalty = 2 if aic else np.log(n)
    criterion = path-penalty*np.arange(1,d+1)
    lag = np.argmax(criterion)+1
    return lag, int(aic), penalty, path[lag-1], chi2.sf(path[lag-1],1), max(abs(z)), z, path, criterion


def gs(x,d,bw,b,seed,method):
    u = scaled(x)
    u /= np.sqrt(np.mean(u*u))
    n = len(u)
    w = weights(n,b,seed,method)
    stats = np.zeros(b+1)
    lags = []
    for j in range(1,d+1):
        r = u[j:]-u[j:].mean()
        # K-1 avoids cancellation for wide kernels. H(K-1)H=HKH.
        with np.errstate(over='ignore',under='ignore'):
            k = np.expm1(-0.5*((u[:-j,None]-u[None,:-j])/bw)**2)
        h = np.eye(n-j)-np.ones((n-j,n-j))/(n-j)
        kc = h@k@h
        v = w[:,j:]*r
        per = np.einsum('bi,ij,bj->b',v,kc,v)/((n-j)*(np.pi*j)**2)
        per = np.maximum(per,0)
        lags.append(per[0]); stats += per
    tol = 256*np.finfo(float).eps*np.maximum(np.maximum(abs(stats[1:]),abs(stats[0])),np.finfo(float).tiny)
    p = (1+np.count_nonzero(stats[1:]>=stats[0]-tol))/(b+1) if b else 0
    return stats[0],p,np.sqrt(p*(1-p)/(b+1)),lags,stats[1:]


def series(n, kind):
    z = RNG.normal(size=n)
    if kind==0:
        return z
    if kind==1:
        for i in range(1,n): z[i] += 0.7*z[i-1]
    elif kind==2:
        for i in range(1,n): z[i] *= np.sqrt(0.3+0.5*z[i-1]**2)
    elif kind==3:
        z[1:] += 0.6*(z[:-1]**2-1)
    elif kind==4:
        z = RNG.integers(-3,4,size=n).astype(float)
    elif kind==5:
        z = 1.e12+np.round(8*z)/8
    elif kind==6:
        z *= 1.e-250
    elif kind==7:
        z *= 1.e250
    elif kind==8:
        z = np.clip(z,-1,1)*1.7e308
    return z


def main():
    aqs=[]; gss=[]
    for i in range(81):
        n = [12,19,38,75,180,500,1200,7,3][i%9]
        d = min(n-1, [1,5,10,16,25][i%5]); robust = bool(i%3); adjusted=bool(i%2)
        q = [2.4,1.2,8.0,1e200][i%4]
        x = series(n,i%9)
        if i%9==8: x=np.array([-1.6e308,1.7e308,2.0e307])
        # If a tiny discrete sample happens to have a zero product at a lag,
        # use a continuous replacement; the zero denominator is tested separately.
        try:
            with np.errstate(all='raise'):
                ref=aq(x,d,robust,adjusted,q)
        except FloatingPointError:
            # SciPy may underflow a legitimate p-value, so retry with no trap.
            with np.errstate(all='ignore'): ref=aq(x,d,robust,adjusted,q)
            if not np.all(np.isfinite(ref[6])):
                x=RNG.normal(size=n); ref=aq(x,d,robust,adjusted,q)
        aqs.append((n,d,int(robust),int(adjusted),q,x,ref))
    for i in range(63):
        n = [8,13,24,31,48,77,100][i%7]
        d = n-1 if i%3==0 else min(n-1,[1,4,15,33][i%4]); b=[0,19,31,49][i%4]
        method=1+i%3; seed=12345+7919*i
        bw=[0.2,1.,2.7,10.,1e5,1e-6,0.8][(i//3)%7]
        x=series(n,i%9)
        gss.append((n,d,b,seed,method,bw,x,gs(x,d,bw,b,seed,method)))
    # Fully tied predictor at the first lag and a nonconstant response series.
    x=np.array([1.,1.,1.,1.,2.]); gss.append((5,1,31,77,2,1.,x,gs(x,1,1.,31,77,2)))
    def line(f, v):
        f.write(' '.join(str(t) if isinstance(t,(int,np.integer)) else format(float(t),'.17e') for t in np.atleast_1d(v))+'\n')
    p=ROOT/'test/fixtures/serial_dependence_reference.dat'
    with p.open('w') as f:
        line(f,[len(aqs),len(gss)])
        for n,d,r,a,q,x,ref in aqs:
            line(f,[n,d,r,a]); line(f,[q]);line(f,x)
            line(f,ref[:2]); line(f,ref[2:6])
            for v in ref[6:]: line(f,v)
        for n,d,b,seed,method,bw,x,ref in gss:
            line(f,[n,d,b,seed,method]);line(f,[bw]);line(f,x)
            line(f,ref[:3]);line(f,ref[3])
            if b:line(f,ref[4])
    print(f'Wrote {len(aqs)} AQ and {len(gss)} generalized spectral cases to {p}')

if __name__=='__main__': main()
