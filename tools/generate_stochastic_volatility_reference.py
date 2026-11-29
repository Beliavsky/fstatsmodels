#!/usr/bin/env python3
"""SciPy noncentral chi-square transitions, numerical Riccati ODE and MLE references."""
from pathlib import Path
import numpy as np
from scipy.stats import ncx2, chi2, norm
from scipy.special import logsumexp
from scipy.optimize import minimize
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(49872)

def ncvals(x,df,nc):
    rv=ncx2(df,nc) if nc else chi2(df)
    return [rv.logpdf(x),rv.logcdf(x),rv.logsf(x)]

ncrows=[]
for df in [.1,.5,1,2,4,15,100,500]:
    for nc in [0,.001,.2,3,20,100,1000,10000,100000]:
        mean=df+nc; sd=np.sqrt(2*(df+2*nc))
        for x in sorted(set([max(.00001,mean-8*sd),max(.0001,mean-3*sd),mean*.8,mean,mean+sd,mean+5*sd,mean+12*sd])):
            vals=ncvals(x,df,nc)
            if np.all(np.isfinite(vals)): ncrows.append([x,df,nc,*vals])

# df=1: chi-square is a squared shifted standard normal, so we can
# calculate logs even beyond the ordinary probability underflow limit.
for nc,x in [(10000.,1.),(10000.,40000.),(1e6,5e5),(1e6,2e6),(2e6,2e6)]:
    r=np.sqrt(x); m=np.sqrt(nc)
    a=norm.logcdf(r-m); b=norm.logcdf(-r-m)
    lc=a+np.log1p(-np.exp(b-a))
    ls=logsumexp([norm.logsf(r-m),norm.logcdf(-r-m)])
    lp=logsumexp([norm.logpdf(r-m),norm.logpdf(-r-m)])-np.log(2*r)
    ncrows.append([x,1.,nc,lp,lc,ls])

def pars(p,x,d):
    k,th,s=p
    c=s*s*(-np.expm1(-k*d))/(4*k)
    return c,4*k*th/s**2,x*np.exp(-k*d)/c

def cirvals(p,x,d,y):
    k,th,s=p;c,df,nc=pars(p,x,d)
    m=th+(x-th)*np.exp(-k*d)
    var=c*c*2*(df+2*nc)
    lp,lc,ls=ncvals(y/c,df,nc)
    return [m,var,lp-np.log(c),lc,ls]

cirrows=[]
for p in [(1,.04,.4),(2,.08,.15),(.2,.03,.9),(.8,1,.7),(5,2,.25),(.01,.4,.5)]:
    for d in [.01,.05,.3,1,5]:
        for x in [0,.01,.04,.3,1.5]:
            c,df,nc=pars(p,x,d)
            if nc>2e5:continue
            mean=c*(df+nc); sd=c*np.sqrt(2*(df+2*nc))
            for y in [mean*.2,mean,mean+sd,mean+5*sd]:
                vals=cirvals(p,x,d,y)
                if np.all(np.isfinite(vals)):cirrows.append([*p,x,d,y,*vals])
cfrows=[]
for p in [(1,.04,.4),(2,.08,.15),(.2,.03,.9),(.8,1,.7),(5,2,.25),(.5,.1,1e-6)]:
    k,th,s=p
    for rho in [-1,-.7,0,.7,1]:
        for d in [.001,.1,1,4,15]:
            for u in [.0001,.2,2,10,30]:
                v0=.08;mu=.03
                def rhs(t,y):
                    a,b=y
                    return [1j*u*mu+k*th*b,.5*s*s*b*b+(1j*rho*s*u-k)*b-.5*(u*u+1j*u)]
                sol=solve_ivp(rhs,[0,d],np.zeros(2,complex),rtol=3e-12,atol=3e-13,method='DOP853')
                assert sol.success
                a,b=sol.y[:,-1]; cf=np.exp(a+b*v0)
                cfrows.append([*p,mu,rho,v0,d,u,cf.real,cf.imag])
fits=[]
for i in range(9):
    n=160; d=rng.uniform(.15,.65,n);t=np.r_[0,np.cumsum(d)];d=np.diff(t)
    p=np.array([(1.5,.10,.30),(.7,.5,.8),(2.5,1.1,.6)][i%3]);x=[p[1]]
    for dt in d:
        c,df,nc=pars(p,x[-1],dt);x.append(c*rng.noncentral_chisquare(df,nc))
    x=np.array(x);start=p*np.array([.8,1.15,1.2]);mask=np.array([[1,1,1],[1,0,1],[0,1,0]][i//3],bool)
    lo=p*.12;hi=p*5
    def decode(z):
        q=start.copy();q[mask]=np.exp(z);return q
    def fun(z):
        c,df,nc=pars(decode(z),x[:-1],d)
        l=ncx2.logpdf(x[1:]/c,df,nc)-np.log(c)
        if not np.all(np.isfinite(l)):return 1e100
        return -l.sum()
    res=minimize(fun,np.log(start[mask]),method='Nelder-Mead',bounds=list(zip(np.log(lo[mask]),np.log(hi[mask]))),options={'xatol':1e-10,'fatol':1e-10,'maxiter':2000})
    assert res.success,(i,res)
    fits.append((n,start,mask.astype(int),lo,hi,decode(res.x),-res.fun,t,x))
path=ROOT/'test/fixtures/stochastic_volatility_reference.dat'
with path.open('w') as f:
    def write(row):f.write(' '.join(f'{v:.17g}' for v in np.atleast_1d(row))+'\n')
    write([len(ncrows),len(cirrows),len(cfrows),len(fits)])
    for row in ncrows+cirrows+cfrows:write(row)
    for fit in fits:
        for row in fit:write(row)
print('Reference cases:',len(ncrows),len(cirrows),len(cfrows),len(fits))
