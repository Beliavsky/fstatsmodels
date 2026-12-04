#!/usr/bin/env python3
"""Independent references: direct NumPy/SciPy formulas and high-precision Kuiper tails."""
from pathlib import Path
import numpy as np
from scipy.stats import norm
import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]
mp.mp.dps=70
rng=np.random.default_rng(20261129)

def tails(x):
    x=mp.mpf(float(x))
    if x<=0:
        return 0.,1.
    if x<1.2:
        a=mp.pi**2/(2*x*x)
        p=mp.sqrt(2*mp.pi)*mp.pi**2/x**3*mp.fsum(k*k*mp.exp(-a*k*k) for k in range(1,80))
        return float(p),float(1-p)
    a=2*x*x
    p=2*mp.fsum((2*a*k*k-1)*mp.exp(-a*k*k) for k in range(1,80))
    return float(1-p),float(p)

def rs(u,q):
    n=len(u)
    sq=np.dot(u,u)
    if q<0:
        rho=np.dot(u[1:],u[:-1])/sq
        q=min(n-1,int((1.5*n*(2*rho/(1-rho*rho))**2)**(1/3)))
    r=np.ptp(np.r_[0,np.cumsum(u)])
    long=sq+2*sum((1-j/(q+1))*np.dot(u[j:],u[:-j]) for j in range(1,q+1))
    z=r/np.sqrt(long)
    pl,pu=tails(z)
    return [q,r/np.sqrt(sq/n),long/sq,z,pl,pu,min(1,2*min(pl,pu))]

def vr(u,q,robust):
    n=len(u)
    sq=np.dot(u,u)
    v=np.lib.stride_tricks.sliding_window_view(u,q).sum(axis=1)
    ratio=(v@v)/(q*(n-q+1)*(1-q/n))/(sq/(n-1))
    if robust:
        variance=sum((2*(q-j)/q)**2*np.dot(u[j:]**2,u[:-j]**2)/sq**2 for j in range(1,q))
    else:
        variance=2*(2*q-1)*(q-1)/(3*q*n)
    z=(ratio-1)/np.sqrt(variance)
    return [ratio,variance,z,2*norm.sf(abs(z))]

def dfa(u,scale,scales,degree,two):
    n=len(u)
    p=np.cumsum(u)
    fs=[];ns=[]
    for s in scales:
        starts=list(range(0,n-s+1,s))
        if two: starts+=list(range(n-s,-1,-s))
        design=np.vander(np.linspace(-1,1,s),degree+1,increasing=True)
        y=np.stack([p[i:i+s]-p[i] for i in starts],axis=1)
        resid=y-design@np.linalg.lstsq(design,y,rcond=None)[0]
        fs.append(np.sqrt(np.mean(resid**2))*scale);ns.append(len(starts))
    logs=np.log(fs)
    xx=np.log(scales)
    beta=np.linalg.lstsq(np.column_stack([np.ones(len(xx)),xx]),logs,rcond=None)[0]
    r2=1-np.sum((logs-beta[0]-beta[1]*xx)**2)/np.sum((logs-logs.mean())**2)
    return ns,fs,logs,[beta[1],beta[0],r2]

cases=[]
for i in range(96):
    n=int(rng.choice([17,31,64,127,250,503,1024]))
    x=rng.normal(size=n)
    mode=i%8
    if mode==1:
        for j in range(1,n): x[j]+=.75*x[j-1]
    elif mode==2:
        for j in range(1,n): x[j]-=.7*x[j-1]
    elif mode==3: x*=np.linspace(.1,4,n)
    elif mode==4: x+=2*np.sin(np.arange(n)*.2)
    elif mode==5: x=1.e12+x
    elif mode==6: x*=1.e150
    elif mode==7: x*=1.e-150
    q=int(rng.integers(0,min(15,n-1)+1)); lag=int(rng.integers(2,n))
    degree=1+i%2; two=bool((i//2)%2)
    scales=np.unique(np.linspace(degree+2,n//2,min(8,n//2-degree-1),dtype=int))
    u=x-x[0];scale=np.max(np.abs(u));u=u/scale;u-=u.mean()
    cases.append((n,q,lag,degree,two,scales,x,rs(u,q),rs(u,-1),vr(u,lag,True),vr(u,lag,False),dfa(u,scale,scales,degree,two)))
path=ROOT/'test'/'fixtures'/'long_memory_diagnostics_reference.dat'
xs=np.unique(np.r_[[-1,0,.07,.08,.09,.1,.12,.2,1.1999999,1.2,1.2000001,15,18,19,19.1,19.2,20,100],np.linspace(.25,5,101)])
with path.open('w') as f:
    def line(values): f.write(' '.join(f'{v:.17e}' if isinstance(v,(float,np.floating)) else str(int(v)) for v in values)+'\n')
    line([len(cases),len(xs)])
    for n,q,lag,degree,two,scales,x,r,auto,v1,v2,df in cases:
        line([n,q,lag,degree,two,len(scales)]);line(scales);line(x)
        line(r);line(auto);line(v1);line(v2)
        for v in df: line(v)
    for x in xs: line([x,*tails(x)])
print(f'Wrote {len(cases)} datasets and {len(xs)} tail evaluations to {path}')
