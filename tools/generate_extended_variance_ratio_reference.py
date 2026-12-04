#!/usr/bin/env python3
"""Direct-window / direct-autocovariance references; NumPy and SciPy required."""
from itertools import permutations, product
from pathlib import Path
from math import erfc, sqrt, sin, cos, log, pi
import numpy as np
from scipy.stats import rankdata
from scipy.special import ndtri
from numpy.lib.stride_tricks import sliding_window_view

OUT=Path(__file__).resolve().parents[1]/'test/fixtures/extended_variance_ratio_reference.dat'
MOD=2147483647
EPS=np.finfo(float).eps
rng=np.random.default_rng(327)

class Generator:
    def __init__(self,seed): self.state=seed
    def integer(self):
        self.state=self.state*48271%MOD
        return self.state
    def uniform(self): return self.integer()/MOD
    def index(self,n):
        while True:
            v=self.integer()-1
            if v<(MOD-1)//n*n: return v%n
    def permutation(self,x):
        y=x.copy()
        for i in range(len(y)-1,0,-1):
            j=self.index(i+1)
            y[i],y[j]=y[j],y[i]
        return y
    def weights(self,n,method):
        if method==1:
            return np.array([1 if self.uniform()>=.5 else -1 for _ in range(n)])
        if method==2:
            lo,hi=(1-sqrt(5))/2,(1+sqrt(5))/2
            return np.array([lo if self.uniform()<hi/sqrt(5) else hi for _ in range(n)])
        a=[]
        for _ in range(0,n,2):
            r,t=sqrt(-2*log(self.uniform())),2*pi*self.uniform()
            a.extend([r*cos(t),r*sin(t)])
        return np.array(a[:n])

def center(x):
    u=np.array(x,dtype=np.longdouble)
    # Safe for systems whose longdouble is equivalent to double.
    if np.max(np.abs(u))>np.finfo(u.dtype).max/2 and u.min()<0<u.max():
        u/=np.max(np.abs(u))
    u-=u[0]; u-=u.mean()
    scale=np.max(np.abs(u))
    if scale==0: return None
    return np.asarray(u/scale,dtype=float)

def wright(x,lags,method,nsim,seed,exact,location):
    n=len(x); g=Generator(seed)
    if method in (1,2):
        r=rankdata(x); ties=n-len(np.unique(x))
        score=r-(n+1)/2 if method==1 else ndtri(r/(n+1))
    else:
        u=x-location if method==3 else center(x)
        score=np.where(u>0,1.,-1.); ties=np.count_nonzero(u==0)
    phi=2*(2*lags-1)*(lags-1)/(3*lags*n)
    def calc(s):
        r=np.array([np.sum(sliding_window_view(s,q).sum(axis=-1)**2)/(q*np.sum(s*s)) for q in lags])
        return r,(r-1)/np.sqrt(phi)
    r,z=calc(score); peak=max(abs(z)); maxima=[]; stats=[]
    if exact:
        if method==3: samples=(np.asarray(s) for s in product([-1.,1.],repeat=n))
        else: samples=(score[list(i)] for i in permutations(range(n)))
    elif method==3:
        samples=(g.weights(n,1) for _ in range(nsim))
    else: samples=(g.permutation(score) for _ in range(nsim))
    for sample in samples:
        _,zz=calc(sample); zz=abs(zz); stats.append(zz); maxima.append(max(zz))
    count=len(maxima)
    if count:
        stats=np.asarray(stats); maxima=np.asarray(maxima)
        threshold=abs(z)-128*EPS*np.maximum(1,abs(z))
        offset=0 if exact else 1
        p=(offset+np.sum(stats>=threshold,axis=0))/(count+offset)
        adj=(offset+np.sum(maxima[:,None]>=threshold,axis=0))/(count+offset)
        joint=(offset+np.sum(maxima>=peak-128*EPS*max(1,peak)))/(count+offset)
    else: p=adj=np.full(len(lags),-1.); joint=-1.
    return ties,count,peak,joint,np.column_stack([r,z,p,adj]),maxima

def avr(x,fixed):
    u=center(x)
    if u is None: return None
    n=len(u)
    rho=np.dot(u[1:],u[:-1])/np.dot(u[:-1],u[:-1])
    rp=np.clip(rho,-.999,.999)
    bw=fixed or np.clip(1.3221*(4*rp**2*n/(1-rp)**4)**.2,1,n)
    # Direct convolution-free autocovariances; independent of Fortran FFT.
    c=np.correlate(u,u,'full')[n-1:]/np.dot(u,u)
    t=6*pi/5*np.arange(1,n)/bw
    # Use long double for independently evaluated small-argument kernel.
    t=t.astype(np.longdouble)
    weights=3*(np.sin(t)/t-np.cos(t))/(t*t)
    delta=float(2*np.dot(weights,c[1:]))
    z=sqrt(n/bw/2)*delta
    return np.array([bw,1+delta,z,rho,delta,erfc(abs(z)/sqrt(2))])

def avr_boot(x,fixed,b,seed,method):
    obs=avr(x,fixed); u=center(x); g=Generator(seed); draws=[]
    for _ in range(b):
        fit=avr(u*g.weights(len(x),method),fixed)
        draws.append([-1.,0.] if fit is None else [fit[0],fit[2]])
    draws=np.asarray(draws).reshape(-1,2)
    valid=draws[:,0]>0; count=np.sum(valid)
    p=-1. if count==0 else (1+np.sum(abs(draws[valid,1])>=abs(obs[2])-128*EPS*max(1,abs(obs[2]))))/(count+1)
    return obs,count,p,draws

wc=[]
for i in range(56):
    n=int(rng.integers(8,96)); method=1+i%4
    x=rng.normal(size=n)*np.exp(rng.normal(0,.5,n))
    if i%3==0:
        for j in range(1,n): x[j]+=.65*x[j-1]
    if i%7==0 and method in (1,2): x=np.round(x)
    if i%9==1: x*=1e-250
    if i%9==2: x*=1e250
    if i%9==3 and method!=4: x=1e12+np.round(x*16)*.0625
    location=0.0 if method!=3 else (0.123*max(abs(x)) if i%2 else 0.)
    if method==3 and any(x==location): continue
    k=min(n-2,1+i%6); lags=rng.choice(np.arange(2,n),k,replace=False)
    wc.append((x,lags,method,0 if i%11==0 else 29+i%20,int(rng.integers(1,MOD)),False,location))
for method in range(1,5):
    for n in (3,5,6):
        x=rng.normal(size=n)
        if method in (1,2) and n==6: x=np.array([1.,1.,2.,3.,3.,4.])
        wc.append((x,np.arange(2,n),method,0,123,True,0.))
wc.extend([(np.array([-2.,1.,-1.,2.]),np.array([2,3]),3,0,1,True,0.),
           (np.array([1.,2.,3.,4.,5.]),np.array([2,4]),4,0,1,True,0.),
           (np.array([-1.6e308,1.6e308,-1e308,8e307,2e307,-4e307]),np.array([2,4]),2,31,95,False,0.)])
ac=[]
for i in range(63):
    n=int(rng.integers(12,300)); x=rng.normal(size=n)*np.exp(rng.normal(0,.6,n))
    ar=[0,.8,-.7,.99][i%4]
    for j in range(1,n): x[j]+=ar*x[j-1]
    if i%8==1: x*=1e-250
    if i%8==2: x*=1e250
    if i%8==3: x=1e12+np.round(x*16)*.0625
    fixed=0. if i%3 else float(rng.uniform(1,n))
    ac.append((x,fixed,0 if i%5==0 else 19+i%12,int(rng.integers(1,MOD)),1+i%3,i%2))
ac.extend([(np.array([-1.,1.,-1.,1.]),0.,127,326,1,0),
           (np.array([-1.6e308,1.6e308,-1e308,8e307,2e307,-4e307]),0.,31,95,2,1),
           (np.array([1.,2.,1.,2.]),4.,100,12,1,1),
           (np.sin(np.arange(2049)*.013),0.,0,1,1,1),
           (np.array([1.,0.,-1.]),0.,0,1,1,0)])
with OUT.open('w') as f:
    def floats(v): f.write(' '.join(f'{float(a):.17e}' for a in v)+'\n')
    f.write(f'{len(wc)} {len(ac)}\n')
    for x,lags,method,nsim,seed,exact,location in wc:
        ties,count,peak,p,rows,maxima=wright(x,lags,method,nsim,seed,exact,location)
        f.write(f'{len(x)} {len(lags)} {method} {nsim} {seed} {int(exact)} {ties} {count}\n')
        floats([location,peak,p]); floats(x)
        f.write(' '.join(map(str,lags))+'\n')
        for row in rows: floats(row)
        # Exact enumeration uses a different ordering for binary masks;
        # compare sorted maxima (the complete distribution) in the test.
        if count: floats(sorted(maxima) if exact else maxima)
    for x,fixed,b,seed,method,spectral in ac:
        obs,count,p,draws=avr_boot(x,fixed,b,seed,method)
        f.write(f'{len(x)} {b} {seed} {method} {spectral} {count}\n')
        floats([fixed,p]); floats(x); floats(obs)
        for row in draws: floats(row)
print(f'Wrote {len(wc)} Wright and {len(ac)} AVR datasets to {OUT}')
