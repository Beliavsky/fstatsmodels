#!/usr/bin/env python3
"""Independent split-variable optimizer for binary probit elastic-net references."""
from pathlib import Path
import warnings
import numpy as np
import mpmath as mp
from scipy.special import log_ndtr, ndtr
from scipy.optimize import minimize, root
from statsmodels.discrete.discrete_model import Probit

OUT=Path(__file__).resolve().parents[1]/'test/fixtures/probit_regularized_reference.dat'
RNG=np.random.default_rng(2552026)
class Likelihood:
    def __init__(self,y,x):
        self.y,self.x=y,x
        self.n,self.d=x.shape
    def evaluate(self,b):
        eta=self.x@b
        sign=2*self.y-1; z=sign*eta
        lp=log_ndtr(z)
        r=np.exp(-z*z/2-np.log(2*np.pi)/2-lp)
        g=self.x.T@(sign*r)
        h=self.x.T@((r*(z+r))[:,None]*self.x)
        return lp.sum(),g,h,ndtr(eta)

def solve(ev,a,rho,start):
    l1,l2=a*rho,a*(1-rho); d,n=ev.d,ev.n
    def smooth(b):
        ll,g,h,_=ev.evaluate(b)
        return -ll/n+np.dot(l2,b*b)/2,-g/n+l2*b,h/n+np.diag(l2)
    def split(v):
        f,g,_=smooth(v[:d]-v[d:])
        return f+np.dot(l1,v[:d]+v[d:]),np.r_[g+l1,-g+l1]
    if rho==0:
        r=minimize(lambda b:smooth(b)[:2],start,jac=True,method='BFGS',options={'gtol':1e-11,'maxiter':2000})
        b=r.x
    else:
        r=minimize(split,np.r_[np.maximum(start,0),np.maximum(-start,0)],jac=True,method='L-BFGS-B',
                   bounds=[(0,None)]*(2*d),options={'ftol':1e-15,'gtol':1e-10,'maxiter':3000,'maxls':60})
        b=r.x[:d]-r.x[d:]
        b[np.abs(b)<1e-7]=0.
    sel=np.flatnonzero((b!=0)|(l1==0))
    signs=np.sign(b[sel])
    def eq(v):
        z=b.copy(); z[sel]=v
        _,g,h=smooth(z)
        return g[sel]+l1[sel]*signs,h[np.ix_(sel,sel)]
    if len(sel):
        b[sel]=root(eq,b[sel],jac=True,tol=1e-11).x
    _,g,_=smooth(b)
    kkt=np.max(np.where(b!=0,np.abs(g+l1*np.sign(b)),np.maximum(np.abs(g)-l1,0)))
    assert kkt<2e-9,kkt
    return b

def selected_refit(ev,b,a,rho):
    s=np.flatnonzero((b!=0)|(a*rho==0)); final=np.zeros_like(b); cov=np.zeros((ev.d,ev.d))
    if len(s):
        def eq(v):
            final[s]=v
            ll,g,h,_=ev.evaluate(final)
            return -ll,-g[s],h[np.ix_(s,s)]
        r=minimize(lambda v:eq(v)[:2],b[s],jac=True,method='BFGS',options={'gtol':1e-10})
        v=root(lambda v:eq(v)[1:],r.x,jac=True,tol=1e-11).x
        _,g,h=eq(v)
        assert max(abs(g))<1e-7 and min(np.linalg.eigvalsh(h))>1e-8
        cov[np.ix_(s,s)]=np.linalg.inv(h)
    return final,cov

def make(i):
    n,k=100+i%5*17,3+(i//5)%5
    if i>=42:n,k=18,25
    x=RNG.normal(size=(n,k))
    has_const=i%7!=6
    if has_const:x[:,0]=1.
    if i in (40,41):x[:,-1]=x[:,1]
    b=RNG.normal(scale=.4,size=k);b[:2]+=.4;b[3:]=0.
    y=(RNG.random(n)<ndtr(x@b)).astype(float)
    y[:2]=[0,1]
    rho=[0.,1.,.55,1.,.8,0.][i%6]
    a=np.full(k,[.1,.06,.08,.12,.15,.04][i%6])
    if i%3==1:a*=np.linspace(.6,1.5,k)
    if i%8==3 and has_const:a[0]=0.
    if i in (0,12):a[:]=0.
    if i in (9,27):a[:]=10.;rho=1.
    if i>=40:a[:]=.25;rho=0. if i<46 else .35
    refit=(i%3!=0 or i in (0,9,12,27)) and i<40
    return y,x,a,rho,RNG.normal(scale=.15,size=k) if i%2 else np.zeros(k),refit,has_const and i%2==0

def line(f,v): f.write(' '.join(f'{z:.17g}' for z in np.ravel(v))+'\n')

def main():
    direct=0;attempts=0
    with OUT.open('w') as f,warnings.catch_warnings():
        warnings.simplefilter('ignore'); f.write('48\n')
        for i in range(48):
            y,x,a,rho,start,refit,add=make(i);ev=Likelihood(y,x)
            b=solve(ev,a,rho,start);ll,g,h,_=ev.evaluate(b)
            obj=-ll/ev.n+np.dot(a,rho*abs(b)+(1-rho)*b*b/2)
            final,cov=selected_refit(ev,b,a,rho) if refit else (b,np.zeros((ev.d,ev.d)))
            lf,_,_,prob=ev.evaluate(final)
            mod=Probit(y,x)
            np.testing.assert_allclose(mod.loglike(b),ll,atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(mod.score(b),g,atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(-mod.hessian(b),h,atol=1e-9,rtol=1e-10)
            if rho==1 and i<40:
                attempts+=1
                try:
                    r=mod.fit_regularized(alpha=ev.n*a,disp=False,maxiter=1000,acc=1e-12,trim_mode='size',size_trim_tol=1e-7)
                    if np.max(abs(r.params-b))<1e-5:direct+=1
                except (ValueError,np.linalg.LinAlgError):pass
            f.write(f'{ev.n} {ev.d} {int(add)} {int(refit)} {int(np.all(a==a[0]))}\n')
            line(f,[rho,ll,obj,lf]);line(f,a);line(f,start)
            for yi,xi in zip(y,x):line(f,np.r_[yi,xi])
            line(f,b);line(f,final);line(f,cov.ravel(order='F'));line(f,prob)
            line(f,g);line(f,h.ravel(order='F'))
            print(f'Case {i+1}, active={np.count_nonzero(b)}, refit={refit}',flush=True)
        mp.mp.dps=90
        etas=[-10000,-1000,-100,-40,-36,-31,-30,-20,-10,-8,-2,0,2,8,10,20,30,36,40,100,1000,10000]
        f.write(f'{2*len(etas)}\n')
        for eta in etas:
            for y in (0,1):
                z=mp.mpf(eta)*(2*y-1)
                lp=mp.log(mp.erfc(-z/mp.sqrt(2))/2)
                r=mp.exp(-z*z/2-mp.log(2*mp.pi)/2-lp)
                line(f,[eta,y,float(lp),float((2*y-1)*r),float(r*(z+r))])
    print(f'48 statsmodels likelihood/score/Hessian matches; {direct}/{attempts} direct LASSO coefficient matches; 44 high precision cases')
if __name__=='__main__': main()
