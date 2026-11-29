#!/usr/bin/env python3
"""LP and independently solved split-variable QP references, with dual certificates."""
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize, LinearConstraint
from sklearn.linear_model import QuantileRegressor
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(261)
rows=[]
n_direct=0


def reference(y,x,a,tau,mix):
    n,p=x.shape
    l1=a*mix; l2=a*(1-mix)
    eq=np.c_[x,-x,np.eye(n),-np.eye(n)]
    cost=np.r_[l1,l1,np.full(n,tau/n),np.full(n,(1-tau)/n)]
    lp=linprog(cost,A_eq=eq,b_eq=y,bounds=(0,None),method='highs')
    assert lp.success,lp.message
    w=lp.x
    if np.any(l2):
        def fun(w):
            b=w[:p]-w[p:2*p]
            grad=l2*b
            return cost@w+.5*(l2*b)@b,cost+np.r_[grad,-grad,np.zeros(2*n)]
        opt=minimize(fun,w,jac=True,method='SLSQP',bounds=[(0,None)]*len(w),
                     constraints=[LinearConstraint(eq,y,y)],options={'ftol':1e-13,'maxiter':3000})
        assert opt.success,opt.message
        b=opt.x[:p]-opt.x[p:2*p]
        # Polish the QP by solving the equality-constrained quadratic on the
        # identified active face (zero residuals and L1 coefficient zeros).
        r=y-x@b
        active=(np.abs(b)>2e-6)|(l1==0)
        zero=np.abs(r)<2e-6
        d=np.where(r>0,tau/n,(tau-1)/n)
        d[zero]=0
        xa=x[:,active]
        aeq=xa[zero]
        linear=l1[active]*np.sign(b[active])-xa.T@d
        k=active.sum(); m=zero.sum()
        system=np.block([[np.diag(l2[active]),aeq.T],[aeq,np.zeros((m,m))]])
        if k+m:
            sol=np.linalg.lstsq(system,np.r_[-linear,y[zero]],rcond=1e-12)[0]
            polished=np.zeros(p);polished[active]=sol[:k]
            assert np.max(np.abs(polished-b),initial=0)<2e-5
            b=polished
    else:
        b=w[:p]-w[p:2*p]
    b[np.abs(b)<1e-10]=0
    r=y-x@b
    loss=(tau*np.maximum(r,0)+(tau-1)*np.minimum(r,0)).mean()
    pen=l1@abs(b)+.5*(l2*b)@b
    # Independent dual feasibility system using the KKT equations on the
    # active face. Residual-sign constraints define the box endpoints.
    nz=np.abs(b)>1e-8
    eqmask=nz|(l1==0)
    bounds=[(tau/n,tau/n) if ri>1e-7 else ((tau-1)/n,(tau-1)/n)
            if ri< -1e-7 else ((tau-1)/n,tau/n) for ri in r]
    rhs=l1*np.sign(b)+l2*b
    dual=linprog(np.zeros(n),A_eq=x[:,eqmask].T,b_eq=rhs[eqmask],
        A_ub=np.r_[x[:,~eqmask].T,-x[:,~eqmask].T],b_ub=np.r_[l1[~eqmask],l1[~eqmask]],
        bounds=bounds,method='highs')
    assert dual.success,dual.message
    d=dual.x
    excess=np.maximum(abs(x.T@d)-l1,0)
    assert np.max(excess[l2==0],initial=0)<1e-8
    dobj=y@d-.5*np.sum(excess[l2>0]**2/l2[l2>0])
    assert abs(loss+pen-dobj)<1e-8*(1+loss+pen),(loss+pen,dobj)
    return b,loss,pen


def add(y,xraw,a,tau,mix,ins=False,refit=False,direct=False):
    global n_direct
    n=len(y); x=np.c_[np.ones(n),xraw] if ins else xraw
    b,loss,pen=reference(y,x,a,tau,mix)
    active=np.flatnonzero((abs(b)>1e-8)|(a==0))
    bf=b.copy()
    if refit:
        bf[:]=0
        if len(active):bf[active]=reference(y,x[:,active],np.zeros(len(active)),tau,1)[0]
    if direct:
        # Independent library L1 check, using its mean-loss normalization.
        f=QuantileRegressor(quantile=tau,alpha=float(a[-1]),fit_intercept=ins,solver='highs').fit(xraw,y)
        direct_b=np.r_[f.intercept_,f.coef_] if ins else f.coef_
        assert np.max(abs(b-direct_b))<1e-7
        n_direct+=1
    rows.append((n,xraw.shape[1],int(ins),int(refit),len(active),tau,mix,y,xraw,a,b,bf,x@bf,
                 np.array([loss+pen,loss,pen]),active+1))

with threadpool_limits(limits=1):
    for i in range(36):
        n=29+i%4*12;p=3+i%5
        x=rng.normal(size=(n,p))
        if i%4==0:x[:,1]+=0.8*x[:,0]
        if i%7==0:x[:,0]*=2.5
        ins=i%3!=0
        tau=[.17,.31,.53,.79,.91][i%5]
        mix=[1.,0.,.65][(i//3)%3]
        a=np.full(p+ins,[.025,.07,.16,.35][i%4])
        direct=(mix==1.) and (i%2==0)
        if not direct and i%4==1:a*=rng.uniform(.5,1.5,len(a))
        if ins and (direct or i%2==0):a[0]=0
        b=np.zeros(p);b[:2]=[.8,-.5]
        y=x@b+(.45 if ins else 0.)+rng.normal(size=n)*(.4+.1*abs(x[:,0]))
        add(y,x,a,tau,mix,ins,refit=(i%5==0),direct=direct)
    for i in range(12):
        n=13+i%4;p=n+7
        x=rng.normal(size=(n,p));y=rng.normal(size=n)
        mix=[1.,0.,.55][i%3]
        # Tiny L1 or mixed penalties yield exact interpolation in some cases.
        a=np.full(p,[.006,.045,.12,.25][i%4]);a*=rng.uniform(.8,1.2,p)
        add(y,x,a,[.23,.5,.83][i%3],mix)
    for i in range(4):
        n=37+i*2;p=4;x=rng.normal(size=(n,p));y=x[:,0]*.5+rng.normal(size=n)
        add(y,x,np.zeros(p+1),[.12,.33,.51,.87][i],1.,True)

    # Smooth deterministic design: the unpenalized active face is nearly
    # singular, making basic ADMM convergence slow. The selected refit tests
    # certified active-face polishing against a linear-programming solution.
    t=np.arange(1,81,dtype=float)
    x=np.column_stack((np.sin(.21*t),np.cos(.73*t),np.sin(1.91*t)))
    y=1.5+.8*x[:,0]-.45*x[:,1]+.3*np.cos(1.31*t)
    add(y,x,np.array([0.,.08,.08,.08]),.75,.8,True,refit=True)
    add(y,x[:,:2],np.zeros(3),.75,1.,True)

def line(f,x):f.write(' '.join(f'{v:.17g}' for v in np.asarray(x).ravel())+'\n')
path=ROOT/'test/fixtures/quantile_regularized_reference.dat'
with path.open('w') as f:
    f.write(f'{len(rows)}\n')
    for n,p,ins,rf,m,tau,mix,y,x,a,b,bf,pred,stats,active in rows:
        f.write(f'{n} {p} {ins} {rf} {m} {tau:.17g} {mix:.17g}\n')
        line(f,y)
        for row in x:line(f,row)
        for arr in [a,b,bf,pred,stats]:line(f,arr)
        if m:line(f,active)
print(f'Generated {len(rows)} globally certified LP/QP fits, {n_direct} direct sklearn comparisons: {path}')
