#!/usr/bin/env python3
"""Independent tilted Fourier quadrature and bounded MLE references for Kou."""
from pathlib import Path
import math
import numpy as np
from scipy import integrate, optimize, special, stats
from numpy.polynomial.legendre import leggauss
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test'/'fixtures'/'kou_reference.dat'
RNG=np.random.default_rng(271828)


def reference(par,r,dt):
    m,s,l,p,a,b=par
    s=s*np.sqrt(dt); z=(r-m*dt)/s; a/=s; b/=s; l1=l*dt*p; l2=l*dt*(1-p)
    if l==0:
        return np.array([stats.norm.logpdf(z)-np.log(s),special.log_ndtr(z),special.log_ndtr(-z)])
    mean=l1*a-l2*b
    def derivative(t):
        return t+(l1*a/(1-a*t)**2 if l1 else 0)-(l2*b/(1+b*t)**2 if l2 else 0)-z
    lo=(-1+1e-11)/b if l2 else min(-1.,z-l1*a-1)
    hi=(1-1e-11)/a if l1 else max(1.,z+l2*b+1)
    t=optimize.brentq(derivative,lo,hi,xtol=5e-15)
    la=l1/(1-a*t) if l1 else 0; lb=l2/(1+b*t) if l2 else 0
    aa=a/(1-a*t) if l1 else 0; bb=b/(1+b*t) if l2 else 0
    # Esscher tilt with Gaussian damping. This is independent of the Erlang mixture.
    exponent=.5*t*t+(la-l1)+(lb-l2)-t*z
    def shifted(u):
        return np.exp(-.5*u*u+1j*u*(t-z)+la*(1/(1-1j*u*aa)-1)+lb*(1/(1+1j*u*bb)-1))
    def integ(fn):
        cuts=sorted(set([0.,min(.025,.25/max(1.,aa,bb)),.1,.5,2.,5.,12.]))
        val=err=0.
        for left,right in zip(cuts[:-1],cuts[1:]):
            q,e=integrate.quad(fn,left,right,epsabs=3e-14,epsrel=3e-13,limit=1800)
            val+=q;err+=e
        return val,err
    density,derr=integ(lambda u:shifted(u).real)
    assert density>0 and derr<5e-9*density,(par,r,dt,density,derr)
    logpdf=exponent+np.log(density/(np.pi*s))
    if abs(t)>=.035:
        sign=1 if t>0 else -1
        q,err=integ(lambda u:(shifted(u)/(sign*(t+1j*u))).real)
        assert q>0 and err<5e-9*q,(par,r,dt,q,err)
        small=min(0.,exponent+np.log(q/np.pi)); large=np.log(-np.expm1(small))
        logcdf,logsf=(large,small) if sign>0 else (small,large)
    else:
        def untilted(u):
            if u==0:return mean-z
            return np.exp(-.5*u*u-1j*u*z+l1*(1/(1-1j*u*a)-1)+l2*(1/(1+1j*u*b)-1)).imag/u
        sf=.5+integrate.quad(untilted,0,12,epsabs=1e-13,epsrel=1e-13,limit=2000)[0]/np.pi
        logcdf,logsf=np.log1p(-sf),np.log(sf)
    return np.array([logpdf,logcdf,logsf])


def other_reference(par,dt):
    m,s,l,p,a,b=par
    u=.7/(s*np.sqrt(dt)+a+b)
    c=np.array([m*dt,s*s*dt,0.,0.])
    for k in range(1,5):c[k-1]+=l*dt*math.factorial(k)*(p*a**k+(1-p)*(-b)**k)
    cf=np.exp(dt*(1j*u*m-.5*(s*u)**2+l*(p/(1-1j*u*a)+(1-p)/(1+1j*u*b)-1)))
    return [u,*c,cf.real,cf.imag]


def increment_data(par,n):
    m,s,l,p,a,b=par;dt=RNG.uniform(.15,1.,n)
    np_=RNG.poisson(l*p*dt);nm=RNG.poisson(l*(1-p)*dt)
    dx=m*dt+s*np.sqrt(dt)*RNG.normal(size=n)+RNG.gamma(np_,a)-RNG.gamma(nm,b)
    return np.r_[0.,np.cumsum(dx)],np.r_[0.,np.cumsum(dt)]

# Fixed Gauss-Legendre Fourier grid for independent MLE optimization.
node,weight=leggauss(320);u=6*(node+1);w=6*weight/np.pi*np.exp(-.5*u*u)


def fit_reference(x,t,start,active,lower,upper):
    dx=np.diff(x);dt=np.diff(t);start=np.array(start);active=np.array(active,dtype=bool)
    def fun(p):
        m,s,l,prob,a,b=p;scale=s*np.sqrt(dt);v=u[None,:]/scale[:,None]
        ex=1j*v*(m*dt-dx)[:,None]+(l*dt)[:,None]*(prob/(1-1j*v*a)+(1-prob)/(1+1j*v*b)-1)
        pdf=(np.exp(ex).real@w)/scale
        if np.any(pdf<=0) or not np.all(np.isfinite(pdf)):return 1e100
        return -np.sum(np.log(pdf))
    def decode(q):
        p=start.copy();p[active]=q;return p
    f=optimize.minimize(lambda q:fun(decode(q)),start[active],method='Nelder-Mead',
        bounds=list(zip(np.array(lower)[active],np.array(upper)[active])),
        options={'maxiter':3000,'xatol':2e-9,'fatol':1e-10})
    assert f.success,f
    par=decode(f.x);ll=-f.fun
    ref=sum(reference(par,r,d)[0] for r,d in zip(dx,dt))
    assert abs(ll-ref)<2e-7*(1+abs(ref)),(ll,ref,par)
    return par,ref


def main():
    cases=[]
    families=[(.12,.25,1.8,.65,.42,.23),(-.18,.7,5.,.22,.15,.55),
              (0.,.06,.7,.49,1.1,.6),(.4,1.1,0.,.5,.2,.4),
              (.1,.3,2.,0.,.4,.25),(.1,.3,2.,1.,.4,.25),
              (-.1,1.3,4.,.3,.018,.035),(.12,.2,25.,.74,.3,.45),
              (0.,.3,.004,.95,.7,.12)]
    for par in families:
        for dt in [.2,.8,1.6]:
            m,s,l,p,a,b=par;mu=dt*(m+l*(p*a-(1-p)*b));sd=np.sqrt(dt*(s*s+2*l*(p*a*a+(1-p)*b*b)))
            for z in [-4.,-2.,-.6,0.,.7,2.,4.]:cases.append((par,mu+sd*z,dt))
    for _ in range(100):
        par=(RNG.uniform(-1,1),10**RNG.uniform(-1,.3),10**RNG.uniform(-2,1),RNG.uniform(.01,.99),
             10**RNG.uniform(-1.3,.3),10**RNG.uniform(-1.3,.3))
        dt=10**RNG.uniform(-1,.3);m,s,l,p,a,b=par
        mu=dt*(m+l*(p*a-(1-p)*b));sd=np.sqrt(dt*(s*s+2*l*(p*a*a+(1-p)*b*b)))
        cases.append((par,mu+RNG.uniform(-4,4)*sd,dt))
    for par in [(0.,.2,1.,.5,.3,.15),(0.,.2,1.,1.,.3,.15),(0.,.2,1.,0.,.3,.15)]:
        for r in [-10.,10.,-30.,30.,-100.,100.]:cases.append((par,r,1.))
    print('Generating',len(cases),'transition cases',flush=True)
    rows=[]
    for i,(par,r,dt) in enumerate(cases):
        ref=reference(par,r,dt)
        assert np.all(np.isfinite(ref)),(i,par,r,dt,ref)
        rows.append([*par,r,dt,*ref,*other_reference(par,dt)])
    truth=(.08,.32,2.2,.61,.49,.37);start=(.04,.35,1.9,.55,.45,.42)
    lower=(-.7,.18,.3,.08,.12,.12);upper=(.7,.7,5.,.92,1.2,1.2)
    x,t=increment_data(truth,140);fits=[]
    for active in [[1,1,0,0,0,0],[0,0,1,1,0,0],[0,0,0,0,1,1],[1,1,1,1,1,1]]:
        par,ll=fit_reference(x,t,start,active,lower,upper)
        fits.append((x,t,start,active,lower,upper,par,ll))
        print('Fit',active,par,ll,flush=True)
    with OUT.open('w') as f:
        f.write(f'{len(rows)}\n')
        for row in rows:f.write(' '.join(f'{v:.17e}' for v in row)+'\n')
        f.write(f'{len(fits)}\n')
        for x,t,start,active,lower,upper,par,ll in fits:
            f.write(f'{len(x)}\n');f.write(' '.join(map(str,active))+'\n')
            for row in [start,lower,upper,par,[ll],x,t]:f.write(' '.join(f'{v:.17e}' for v in row)+'\n')
    print('Wrote',OUT,flush=True)

if __name__=='__main__':main()
