#!/usr/bin/env python3
"""Independent softmax / split-variable optimization references for MNLogit elastic net.

SciPy L-BFGS-B and selected-score root polishing solve a different optimization
problem representation from the Fortran proximal Newton algorithm. Check full
KKT conditions, statsmodels likelihood/score, and its LASSO fits where applicable.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import minimize, root
from statsmodels.discrete.discrete_model import MNLogit

OUT=Path(__file__).resolve().parents[1]/'test/fixtures/mnlogit_regularized_reference.dat'
RNG=np.random.default_rng(2512026)

class Likelihood:
    def __init__(self,y,x,j):
        self.y,self.x,self.j=y,x,j
        self.n,self.k=x.shape
        self.d=self.k*(j-1)
        self.ind=np.eye(j)[y,1:]
    def evaluate(self,b):
        eta=np.c_[np.zeros(self.n),self.x@b.reshape(self.k,self.j-1,order='F')]
        lp=eta-logsumexp(eta,axis=1,keepdims=True)
        p=np.exp(lp); q=p[:,1:]
        ll=lp[np.arange(self.n),self.y].sum()
        g=(self.x.T@(self.ind-q)).ravel(order='F')
        v=q[:,:,None]*(np.eye(self.j-1)[None,:,:]-q[:,None,:])
        info=np.einsum('nij,na,nb->iajb',v,self.x,self.x,optimize=True).reshape(self.d,self.d)
        return ll,g,info,p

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
    sel=np.flatnonzero(b) if rho else np.arange(d)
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

def selected_refit(ev,b):
    s=np.flatnonzero(b); final=np.zeros_like(b); cov=np.zeros((ev.d,ev.d))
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
    j=2+i%4; n=110+i%5*13; k=3+(i//4)%4
    if i>=44:n,k=16,22
    x=RNG.normal(size=(n,k))
    has_const=i%7!=6
    if has_const:x[:,0]=1.
    if i in (40,41):x[:,-1]=x[:,1]
    b=RNG.normal(scale=.4,size=(k,j-1));b[:min(2,k),:]+=0.45
    b[3:,:]=0.
    eta=np.c_[np.zeros(n),x@b];prob=np.exp(eta-logsumexp(eta,axis=1,keepdims=True))
    y=(RNG.random(n)[:,None]>prob.cumsum(axis=1)).sum(axis=1)
    y[:j]=RNG.permutation(j)
    # All-zero support, no-penalty, ridge, L1 and mixed penalties.
    rho=[0.,1.,.55,1.,.8,0.][i%6]
    a=np.full(k*(j-1),[.10,.06,.08,.12,.15,.04][i%6])
    if i%3==1:a*=np.linspace(.6,1.5,len(a))
    if i%8==3 and has_const:a[::k]=0.
    if i in (0,12):a[:]=0.
    if i in (9,27):a[:]=10.;rho=1.
    if i>=40:a[:]=.25;rho=0. if i<46 else .35
    do_refit=(i%3!=0 or i in (0,9,12,27)) and i<40
    return y,x,j,a,rho,RNG.normal(scale=.15,size=len(a)) if i%2 else np.zeros(len(a)),do_refit,has_const and i%2==0

def line(f,v):f.write(' '.join(f'{z:.17g}' for z in np.ravel(v))+'\n')

def main():
    direct=0;attempts=0
    with OUT.open('w') as f,warnings.catch_warnings():
        warnings.simplefilter('ignore');f.write('48\n')
        for i in range(48):
            y,x,j,a,rho,start,refit,add=make(i);ev=Likelihood(y,x,j)
            b=solve(ev,a,rho,start);ll,g,h,_=ev.evaluate(b)
            obj=-ll/ev.n+np.dot(a,rho*abs(b)+(1-rho)*b*b/2)
            final,cov=selected_refit(ev,b) if refit else (b,np.zeros((ev.d,ev.d)))
            lf,_,_,prob=ev.evaluate(final)
            mod=MNLogit(y,x)
            np.testing.assert_allclose(mod.loglike(b),ll,atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(mod.score(b),g,atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(-mod.hessian(b),h,atol=1e-9,rtol=1e-10)
            if rho==1 and i<40:
                attempts+=1
                try:
                    r=mod.fit_regularized(alpha=ev.n*a,disp=False,maxiter=1000,acc=1e-12,trim_mode='size',size_trim_tol=1e-7)
                    if np.max(abs(r.params.ravel(order='F')-b))<1e-5:direct+=1
                except (ValueError,np.linalg.LinAlgError):pass
            f.write(f'{ev.n} {ev.k} {j} {int(add)} {int(refit)} {int(np.all(a==a[0]))}\n')
            line(f,[rho,ll,obj,lf]);line(f,a);line(f,start)
            for yi,xi in zip(y,x):f.write(f'{yi} ');line(f,xi)
            line(f,b);line(f,final);line(f,cov.ravel(order='F'));line(f,prob.ravel(order='F'))
            print(f'Case {i+1}, classes={j}, active={np.count_nonzero(b)}, refit={refit}',flush=True)
    print(f'48 likelihood/score/Hessian matches; {direct}/{attempts} direct statsmodels LASSO coefficient matches')
if __name__=='__main__':main()
