#!/usr/bin/env python3
"""Independent SciPy Bessel-K, norminvgauss, invgauss and MLE references."""
from pathlib import Path
import numpy as np
from scipy.special import kve, gammaln
from scipy.stats import norminvgauss, invgauss
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(904321)

def logpdf(f,p,d,x):
    th,s,k,mu=p
    if f==2:
        return invgauss.logpdf(x,k/d,scale=d*d/k)
    y=(x-mu*d)/s; t=th/s
    if f==3:
        alpha=np.sqrt(1/k+t*t)/s; beta=t/s; delta=s*d/np.sqrt(k)
        return norminvgauss.logpdf(x,alpha*delta,beta*delta,loc=mu*d,scale=delta)
    a=1/k+t*t/2; b=y*y/2; r=d/k; nu=r-.5
    z=2*np.sqrt(a*b)
    with np.errstate(all='ignore'):
        out=t*y-np.log(s)-.5*np.log(2*np.pi)-r*np.log(k)-gammaln(r)+np.log(2)+.5*nu*(np.log(b)-np.log(a))+np.log(kve(nu,z))-z
    return out

def vals(f,p,d,x,u):
    th,s,k,mu=p
    if f==2:
        c=d*np.array([1,k,3*k*k,15*k**3]); z=1j*u
        cf=np.exp(d*2*z/(1+np.sqrt(1-2*k*z)))
        cdf=invgauss.cdf(x,k/d,scale=d*d/k)
    else:
        z=1j*u*th-.5*s*s*u*u
        m3,m4=(2,6) if f==1 else (3,15)
        c=d*np.array([mu+th,s*s+k*th*th,3*k*th*s*s+m3*k*k*th**3,3*k*s**4+6*m3*k*k*th*th*s*s+m4*k**3*th**4])
        cf=np.exp(1j*u*mu*d+(-d/k*np.log1p(-k*z) if f==1 else d*2*z/(1+np.sqrt(1-2*k*z))))
        cdf=0
    return [logpdf(f,p,d,x),*c,cf.real,cf.imag,cdf]

rows=[]
for f in (1,2,3):
    for th,s,k,mu in [(0,1,.2,0),(.4,.7,.8,.05),(-1.2,.3,1.5,-.1),(2,1.5,.03,.3),(.1,2,3,-.2)]:
        for d in (.015,.07,.3,1,4):
            for q in (-25,-5,-1,-.02,1e-8,.2,1,5,25):
                p=[th,s,k,mu]
                x=d*np.exp(q/4) if f==2 else mu*d+q*s*np.sqrt(d)
                u=rng.choice([1e-9,.1,1.,5.,20.])
                v=vals(f,p,d,x,u)
                if np.all(np.isfinite(v)):
                    rows.append([f,*p,d,x,u,*v])
# MLE on irregular paths; SciPy Nelder-Mead independent implementation and initial simplex.
fits=[]
for f in (1,2,3):
    for i in range(3):
        n=80 if f!=2 else 120
        d=rng.uniform(.2,1.1,n); t=np.r_[0,np.cumsum(d)]; d=np.diff(t)
        p=np.array([.25,.65,.7,.03]); th,s,k,mu=p
        clock=rng.gamma(d/k,k) if f==1 else rng.wald(d,d*d/k)
        dx=clock if f==2 else mu*d+th*clock+s*np.sqrt(clock)*rng.normal(size=n)
        x=np.r_[0,np.cumsum(dx)]; dx=np.diff(x)
        start=np.array([.1,.8,.55,.03]); mask=np.array([1,1,1]) if i!=1 else np.array([1,0,1])
        lo=np.array([-2.,.2,.07]); hi=np.array([2.,2.,3.]);
        if f==2:
            mask=np.array([0,0,1]); best=start.copy(); best[2]=np.clip(np.mean((dx-d)**2/dx),lo[2],hi[2]); ll=np.sum(logpdf(f,best,d,dx))
        else:
            active=np.flatnonzero(mask)
            def unpack(z):
                pp=start.copy(); pp[active]=z; return pp
            def obj(z):return -np.sum(logpdf(f,unpack(z),d,dx))
            fit=minimize(obj,start[active],method='Nelder-Mead',bounds=list(zip(lo[active],hi[active])),options={'xatol':1e-10,'fatol':1e-10,'maxiter':2000})
            assert fit.success,fit
            best=unpack(fit.x); ll=-fit.fun
        fits.append((f,n,start,mask,lo,hi,best,ll,t,x))
with (ROOT/'test/fixtures/levy_reference.dat').open('w') as out:
    print(len(rows),len(fits),file=out)
    def line(a):print(' '.join(f'{v:.17g}' for v in a),file=out)
    for row in rows:line(row)
    for f,n,start,mask,lo,hi,best,ll,t,x in fits:
        print(f,n,file=out)
        for a in (start,mask,lo,hi,best,[ll],t,x):line(a)
print(len(rows),'transition cases;',len(fits),'fits')
