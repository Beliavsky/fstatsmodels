#!/usr/bin/env python3
"""Independent raw-parameter likelihood and constrained L1 reference fits."""
from pathlib import Path
import numpy as np
from scipy.special import gammaln, digamma
from scipy.optimize import minimize, LinearConstraint, Bounds, root
from statsmodels.discrete.truncated_model import HurdleCountModel
RNG=np.random.default_rng(354)
ROOT=Path(__file__).resolve().parents[1]

def base(y,eta,a,p):
    mu=np.exp(eta)
    if not p:return y*eta-mu-gammaln(y+1),y-mu,np.zeros_like(mu)
    r=mu**(2-p)/a; l=np.log1p(mu/r)
    ll=gammaln(y+r)-gammaln(r)-gammaln(y+1)-r*l+y*(np.log(mu/r)-l)
    dr=digamma(y+r)-digamma(r)-l+1-(r+y)/(r+mu)
    return ll,y-(r+y)*mu/(r+mu)+(2-p)*r*dr,-r*dr/a

def likelihood(b,y,x,z,off,p,pz):
    q=z.shape[1]; k=x.shape[1]; iz=q+int(pz>0)
    az=b[q] if pz else 0; a=b[-1] if p else 0
    l0,g0,h0=base(np.zeros(len(y)),z@b[:q]+off,az,pz)
    pos=y>0; d=-np.expm1(l0[pos]); r=np.exp(l0[pos])/d
    g0[pos]*=-r; h0[pos]*=-r; l0[pos]=np.log(d)
    ep=x[pos]@b[iz:iz+k]+off[pos]
    lc,gc,hc=base(y[pos],ep,a,p)
    lp,gp,hp=base(np.zeros(pos.sum()),ep,a,p)
    d=-np.expm1(lp); r=np.exp(lp)/d
    return l0.sum()+np.sum(lc-np.log(d)),np.r_[z.T@g0,[h0.sum()] if pz else [],x[pos].T@(gc+r*gp),[(hc+r*hp).sum()] if p else []]

def reference(start,y,x,z,off,p,pz,a):
    m=len(start); n=len(y); q=z.shape[1]; extra=np.zeros(m,bool)
    if pz:extra[q]=True
    if p:extra[-1]=True
    pen=np.where((a>0)&~extra)[0]; j=len(pen)
    def obj(u):
        ll,sc=likelihood(u[:m],y,x,z,off,p,pz)
        return (-ll+a[extra]@u[:m][extra]+a[pen]@u[m:])/n,np.r_[-sc+a*extra,a[pen]]/n
    C=np.zeros((2*j,m+j)); rows=np.arange(j)
    C[rows,pen]=1; C[rows+j,pen]=-1; C[rows,m+rows]=-1; C[rows+j,m+rows]=-1
    sol=minimize(obj,np.r_[start,abs(start[pen])],jac=True,method='SLSQP',bounds=Bounds(np.r_[np.where(extra,.003,-10.),np.zeros(j)],np.r_[np.where(extra,30.,10.),np.full(j,np.inf)]),constraints=[LinearConstraint(C,-np.inf,0)] if j else [],options={'ftol':1e-13,'maxiter':500})
    b=sol.x[:m].copy(); b[(abs(b)<2e-6)&(a>0)&~extra]=0.
    active=(b!=0)|(a==0); target=np.sign(b)*a
    if np.any(b[extra]<.02) or np.any(b[extra]>20):return None
    def eq(v):
        bv=b.copy();bv[active]=v
        return (likelihood(bv,y,x,z,off,p,pz)[1][active]-target[active])/n
    if active.any():
        opt=root(eq,b[active],tol=1e-11)
        if np.all(np.isfinite(opt.x)) and np.max(abs(eq(opt.x)))<2e-9:b[active]=opt.x
    if np.any(b[extra]<.02):return None
    ll,sc=likelihood(b,y,x,z,off,p,pz)
    err=np.max(np.where(active,abs(sc-np.sign(b)*a),np.maximum(0,abs(sc)-a)))/n
    if not np.isfinite(err) or err>2e-8:return None
    ind=np.where(active)[0]; cov=np.zeros((m,m))
    if len(ind):
        H=np.empty((len(ind),len(ind)))
        for c,i in enumerate(ind):
            h=1e-5*max(1,abs(b[i])); d=np.zeros(m);d[i]=h
            H[:,c]=-(likelihood(b+d,y,x,z,off,p,pz)[1][ind]-likelihood(b-d,y,x,z,off,p,pz)[1][ind])/(2*h)
        H=(H+H.T)/2
        if np.min(np.linalg.eigvalsh(H))<1e-5:return None
        cov[np.ix_(ind,ind)]=np.linalg.inv(H)
    return b,ll,sc,active,cov

def case(p,pz,idx):
    n=180+idx%4*30 if not pz else 500+idx%3*100
    x=np.column_stack([np.ones(n),RNG.normal(size=(n,2))]);z=x.copy() if idx%5==0 and pz!=1 else np.column_stack([np.ones(n),RNG.normal(size=(n,2))])
    if pz==1:z=z[:,1:]
    q=z.shape[1];k=x.shape[1];bg=np.array([-.1,.95,0.]) if q==3 else np.array([.95,-.3]);bc=np.array([.65,.35,0.]);az=.7;a=.8
    off=RNG.normal(scale=.12,size=n) if idx%5 else np.zeros(n)
    lam=np.exp(z@bg+off);mu=np.exp(x@bc+off);pos=RNG.random(n)>np.exp(base(np.zeros(n),np.log(lam),az,pz)[0])
    def draw(mm):
        if not p:return RNG.poisson(mm)
        r=mm**(2-p)/a;return RNG.negative_binomial(r,r/(r+mm))
    y=draw(mu);missing=y==0
    while missing.any():y[missing]=draw(mu[missing]);missing=y==0
    y[~pos]=0
    start=np.r_[bg,[az] if pz else [],bc,[a] if p else []];m=len(start);penalty=np.zeros(m)
    if idx%6==0:
        kind=1;penalty[:]=3.
        if pz:penalty[q]=0.
        if p:penalty[-1]=0.
    else:
        kind=2;penalty[:q]=[0.,2.,12.] if q==3 else [2.,7.];penalty[q+int(pz>0):q+int(pz>0)+k]=[0.,3.,18.]
        if pz:penalty[q]=.35 if idx%2 else 0.
        if p:penalty[-1]=.7 if idx%2 else 0.
        if idx%6==1:penalty[:]=0.
        if p==pz==0 and idx%6==5:penalty[:]=10*n
    ref=reference(start,y,x,z,off,p,pz,penalty)
    if ref is None:return None
    b,ll,score,active,cov=ref;iz=q+int(pz>0);aa=b[-1] if p else 0.;zz=b[q] if pz else 0.
    lm=z@b[:q]+off;mm=x@b[iz:iz+k]+off;lp=base(np.zeros(n),lm,zz,pz)[0]
    mean=-np.expm1(lp)*np.exp(mm)/(-np.expm1(base(np.zeros(n),mm,aa,p)[0]))
    return (p,pz,n,k,q,m,kind,int(p>0 or pz>0),y,x,z,off,start,penalty,b,ll,score,active.astype(int),cov,mean,np.exp(lp))

def main():
    cases=[]
    for p,pz,count in [(0,0,22),(1,0,8),(2,0,8),(0,2,8),(2,2,6),(0,1,4),(1,2,4),(1,1,4),(2,1,4)]:
        got=0
        for idx in range(100):
            c=case(p,pz,idx)
            if c is None:continue
            cases.append(c);got+=1
            if got==count:break
        print(p,pz,got,flush=True);assert got==count
    with (ROOT/'test/fixtures/hurdle_regularized_reference.dat').open('w') as f:
        print(len(cases),file=f)
        for c in cases:
            print(*c[:8],file=f)
            for value in c[8:]:print(' '.join(f'{v:.17g}' for v in np.asarray(value).ravel()),file=f)
    checks=0;err=0.
    for c in cases:
        p,pz,n,k,q,m,kind,_,y,x,z,off,start,penalty,b,*_=c
        if p or pz or not np.array_equal(x,z) or np.any(off):continue
        model=HurdleCountModel(y,x)
        # The combined score is unimplemented in statsmodels 0.14.6.
        # The two component likelihoods do support regularized fitting.
        zero=model.model1.fit_regularized(start_params=start[:q],alpha=penalty[:q],disp=False,maxiter=1000,acc=1e-10)
        main=model.model2.fit_regularized(start_params=start[q:],alpha=penalty[q:],disp=False,maxiter=1000,acc=1e-10)
        err=max(err,np.max(abs(np.r_[zero.params,main.params]-b)));checks+=1
    print('Direct statsmodels Poisson component pairs:',checks,'maximum parameter difference:',err);assert checks and err<2e-4
if __name__=='__main__':main()
