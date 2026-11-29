#!/usr/bin/env python3
"""Independent dense SVD and natural cubic cardinal-basis references."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline, make_smoothing_spline
from scipy.linalg import cholesky, solve_triangular, svd
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import norm
ROOT=Path(__file__).resolve().parents[1]
RNG=np.random.default_rng(3192026)

class Reference:
    def __init__(self,x,y,w,q):
        self.x,self.y,self.w,self.q=x,y,w,q
        active=w>0
        knots,group=np.unique(x[active],return_inverse=True)
        self.knots,self.group=knots,group
        self.n,self.nobs=len(knots),sum(active)
        self.scale=knots[-1]-knots[0]
        self.z=(knots-knots[0])/self.scale
        self.zq=(q-knots[0])/self.scale
        self.zx=(x-knots[0])/self.scale
        self.wmax=w.max()
        self.wn=w/self.wmax
        self.wg=np.bincount(group,weights=self.wn[active])
        self.yg=np.bincount(group,weights=self.wn[active]*y[active])/self.wg
        self.within=np.sum(self.wn[active]*(y[active]-self.yg[group])**2)
        self.sqrtw=np.sqrt(self.wg)
        self.spline=CubicSpline(self.z,np.eye(self.n),bc_type='natural',axis=0)
        if self.n>2:
            h=np.diff(self.z)
            Q=np.zeros((self.n,self.n-2))
            for j in range(self.n-2):
                Q[j:j+3,j]=[1/h[j],-1/h[j]-1/h[j+1],1/h[j+1]]
            R=np.diag((h[:-1]+h[1:])/3)
            R+=np.diag(h[1:-1]/6,1)+np.diag(h[1:-1]/6,-1)
            L=cholesky(R,lower=True)
            A=solve_triangular(L,Q.T/self.sqrtw,lower=True).T
            self.U,s,_=svd(A,full_matrices=True)
            self.e=s*s
        else:
            self.U=np.eye(2); self.e=np.empty(0)
        self.ty=self.U.T@(self.sqrtw*self.yg)
        self.P=self.basis(self.zq,0)
        self.Pd=self.basis(self.zq,1)
        self.P2=self.basis(self.zq,2)
    def basis(self,z,order):
        clipped=np.clip(z,0,1)
        a=self.spline(clipped,order)
        if order==0:a+=(z-clipped)[:,None]*self.spline(clipped,1)
        if order==2:a[z!=clipped]=0
        return a
    def spectrum(self,lam):
        if np.isinf(lam):
            d=np.zeros(len(self.e)); gap=np.ones(len(self.e))
        else:
            d=1/(1+lam*self.e); gap=lam*self.e*d
        return np.r_[d,[1.,1.]],np.r_[gap,[0.,0.]]
    def criteria(self,lam):
        d,gap=self.spectrum(lam)
        df=d.sum(); rss=self.within+np.sum((gap*self.ty)**2)
        gcvden=self.nobs-self.n+gap.sum()
        gcv=rss*self.nobs/gcvden**2 if gcvden>0 else np.inf
        return df,rss,gcv
    def fit(self,lam):
        d,gap=self.spectrum(lam)
        H=(self.U*d)@self.U.T
        S=H/self.sqrtw[:,None]*self.sqrtw[None,:]
        fv=S@self.yg
        fitted=self.basis(self.zx,0)@fv
        hat=np.zeros(len(self.x)); active=self.w>0
        hat[active]=np.diag(H)[self.group]*self.wn[active]/self.wg[self.group]
        df,rss,gcv=self.criteria(lam)
        df2=np.sum(d*d); rdf=self.nobs-self.n+np.sum(gap*gap)
        noise=rss/rdf if rdf>1e-12 else np.nan
        var=np.sum((self.P@S)**2/self.wg,axis=1)*0.7
        mean=self.P@fv; der=self.Pd@fv; der2=self.P2@fv
        return [df,df2,rdf,rss,gcv,noise],fitted,hat,mean,der,der2,var
    def target(self,df):
        if df==2:return np.inf
        if df==self.n:return 0.
        return np.exp(brentq(lambda z:self.criteria(np.exp(z))[0]-df,-80,80,xtol=1e-13))
    def gcv(self):
        logs=np.linspace(-42,24,400)
        scores=np.array([self.criteria(np.exp(z))[2] for z in logs])
        cand=[(self.criteria(0)[2],0.),(self.criteria(np.inf)[2],np.inf)]
        for j in range(1,len(logs)-1):
            if scores[j]<=scores[j-1] and scores[j]<=scores[j+1]:
                r=minimize_scalar(lambda z:self.criteria(np.exp(z))[2],bounds=(logs[j-1],logs[j+1]),method='bounded',options={'xatol':1e-11})
                cand.append((r.fun,np.exp(r.x)))
        j=np.argmin(scores); cand.append((scores[j],np.exp(logs[j])))
        return min(cand,key=lambda p:p[0])[1]

def make_data(i):
    n=14+4*(i%5)
    x=np.r_[0.,np.sort(RNG.uniform(.03,.97,n-2)),1.]
    x=.55*x+.45*np.linspace(0,1,n)
    if i%4==1: y=np.sin(2*np.pi*x)+RNG.normal(0,.12,n)
    elif i%4==2: y=2*x-1+RNG.normal(0,.25,n)
    elif i%4==3: y=np.cos(7*x)+.3*x+RNG.normal(0,.06,n)
    else: y=np.sin(9*x)+RNG.normal(0,.2,n)
    w=np.ones(n) if i%3==0 else np.exp(RNG.uniform(-1.5,1.5,n))
    if i%4==0:
        idx=[2,2,7,n-2]; x=np.r_[x,x[idx]]; y=np.r_[y,y[idx]+RNG.normal(0,.2,4)]; w=np.r_[w,[.4,1.3,.6,2.]]
    if i%4==1:
        x=np.r_[x,[-.3,1.4,.55]]; y=np.r_[y,[12.,-8.,5.]]; w=np.r_[w,[0.,0.,0.]]
    perm=RNG.permutation(len(x)); x=x[perm]; y=y[perm]; w=w[perm]
    q=np.r_[-.2,0.,np.sort(RNG.uniform(0,1,9)),1.,1.2]
    scale=[1.,2.7,1e-40,1e40][i%4] if i%5==0 else 1.
    shift=.4*scale if i%3==1 else 0.
    wscale=[1.,3.2,.1,1e3][i%4]
    return x*scale+shift,y,w*wscale,q*scale+shift

cases=[]; cross=0
for i in range(16):
    x,y,w,q=make_data(i); ref=Reference(x,y,w,q)
    for lam in [0.,1e-9,2e-5,3e-3,.2,np.inf]:
        cases.append((0,lam,ref,lam))
        if np.isfinite(lam) and ref.n==ref.nobs and ref.nobs==len(x) and lam>0 and ref.scale==1.:
            ix=np.argsort(x); sp=make_smoothing_spline(x[ix],y[ix],w=w[ix],lam=lam*ref.wmax)
            np.testing.assert_allclose(sp(x[ix]),ref.fit(lam)[1][ix],atol=3e-9,rtol=3e-9)
            cross+=1
    for goal in [2.,2.5,4.,.65*ref.n,float(ref.n)]:
        cases.append((1,goal,ref,ref.target(goal)))
    cases.append((2,0.,ref,ref.gcv()))
ref=Reference(np.array([2.,0.,2.,0.,1.,-1.,4.]),np.array([5.,1.,3.,0.,2.,9.,-7.]),
              np.array([1.,.5,2.,3.,0.,0.,0.]),np.array([-2.,0.,.5,1.,2.,4.]))
for lam in [0.,.1,np.inf]:cases.append((0,lam,ref,lam))
cases.append((2,0.,ref,ref.gcv()))
path=ROOT/'test/fixtures/smoothing_spline_reference.dat'
with path.open('w') as out:
    def emit(a):out.write(' '.join(f'{x:.17e}' for x in np.asarray(a).ravel())+'\n')
    out.write(f'{len(cases)}\n')
    for mode,arg,r,lam in cases:
        stats,fitted,hat,mean,der,der2,var=r.fit(lam)
        physical=arg*r.scale**3*r.wmax if mode==0 and np.isfinite(arg) else arg
        out.write(f'{mode} {len(r.x)} {len(r.q)} {r.n} {r.nobs}\n')
        emit([physical,lam,r.scale,r.wmax]); emit(r.x); emit(r.y); emit(r.w); emit(r.q)
        emit(stats); emit(fitted); emit(hat); emit(mean); emit(der); emit(der2); emit(var)
        emit(mean-norm.ppf(.975)*np.sqrt(var)); emit(mean+norm.ppf(.975)*np.sqrt(var))
print(f'{len(cases)} reference cases; {cross} direct SciPy smoothing-spline cross-checks: {path}')
