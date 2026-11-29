#!/usr/bin/env python3
"""Independent weighted least-squares and statsmodels 0.14.6 reference cases."""
from pathlib import Path
import numpy as np
import statsmodels.api as sm
from statsmodels.nonparametric.kernel_regression import KernelReg
from statsmodels.sandbox.nonparametric.kernel_extras import SemiLinear, SingleIndexModel
from scipy.optimize import differential_evolution

rng = np.random.default_rng(20261127)
path = Path(__file__).resolve().parents[1] / 'test/fixtures/semiparametric_reference.dat'

def smooth(z, v, q, h, ll, loo=False):
    v = np.asarray(v).reshape(len(z), -1)
    m, d = np.empty((len(q), v.shape[1])), np.empty((len(q), z.shape[1], v.shape[1]))
    for i, qi in enumerate(q):
        a = (z-qi)/h
        lw = -0.5*np.sum(a*a, axis=1)
        if loo:
            lw[i] = -np.inf
        w = np.exp(lw-lw.max()); w /= w.sum()
        if ll:
            design = np.column_stack((np.ones(len(z)), a))
            b = np.linalg.lstsq(np.sqrt(w[:,None])*design, np.sqrt(w[:,None])*v, rcond=1e-13)[0]
            m[i], d[i] = b[0], b[1:]/h[:,None]
        else:
            m[i] = w@v
            d[i] = a.T@(w[:,None]*(v-m[i]))/h[:,None]
    return m,d

def residualize(y,x,z,h,ll,loo):
    v=np.column_stack((y,x))
    return v-smooth(z,v,z,h,ll,loo)[0]

def write(f,a):
    a=np.asarray(a)
    if a.ndim<=1:
        f.write(' '.join(f'{t:.17e}' for t in a.ravel())+'\n')
    else:
        for row in a: write(f,row)

with path.open('w') as f:
    npart, nindex, nauto = 72, 48, 6
    f.write(f'{npart} {nindex} {nauto}\n')
    for i in range(npart):
        n=28+i%13; p=1+i%3; k=1+(i//3)%3; nq=5
        z=rng.uniform(-1,1,(n,k)); x=rng.normal(size=(n,p))+z@rng.normal(size=(k,p))
        beta=rng.uniform(-1.5,1.5,p)
        y=x@beta+np.sin(z@np.arange(1,k+1))+rng.normal(scale=.25,size=n)+2
        zq=rng.uniform(-1.25,1.25,(nq,k)); xq=rng.normal(size=(nq,p))
        ll=bool(i%2); loo=bool((i//2)%2); auto=bool((i//4)%2)
        h=np.full(k,.48)+rng.uniform(0,.25,k)
        factors=np.array([.65,1.,1.5]) if auto else np.array([1.])
        if auto: h=1.06*z.std(0)*n**(-1/(k+4))
        scores=[]
        for fac in factors:
            r=residualize(y,x,z,h*fac,ll,True)
            fit=sm.OLS(r[:,0],r[:,1:]).fit(cov_type='HC0')
            scores.append(np.mean(fit.resid**2))
        best=np.argmin(scores); hh=h*factors[best]
        r=residualize(y,x,z,hh,ll,loo)
        fit=sm.OLS(r[:,0],r[:,1:]).fit(cov_type='HC0')
        partial=y-x@fit.params
        m,d=smooth(z,partial,zq,hh,ll)
        mq=m[:,0]+xq@fit.params
        if ll:
            kr=KernelReg(partial,z,'c'*k,reg_type='ll',bw=hh)
            mm,dd=kr.fit(zq)
            np.testing.assert_allclose(mm,m[:,0],rtol=1e-9,atol=1e-9)
            np.testing.assert_allclose(dd,d[:,:,0],rtol=1e-8,atol=1e-8)
            # Direct upstream criterion at the profiled beta, when LOO fit.
            if loo:
                mod=SemiLinear.__new__(SemiLinear)
                mod.endog=y[:,None]; mod.exog=x; mod.exog_nonparametric=z
                mod.k_linear=p;mod.K=k;mod.nobs=n;mod.var_type='c'*k;mod.data_type=mod.var_type
                mod.ckertype='gaussian';mod.okertype='wangryzin';mod.ukertype='aitchisonaitken';mod.func=mod._est_loc_linear
                np.testing.assert_allclose(float(np.asarray(mod.cv_loo(np.r_[fit.params,hh])).item())/n,scores[best],atol=1e-9)
        f.write(f'{n} {p} {k} {nq} {int(ll)} {int(loo)} {int(auto)} {len(factors)}\n')
        for arr in (y,x,z,xq,zq,h,factors,scores,hh,fit.params,fit.cov_params(),mq,m[:,0],d[:,:,0]):write(f,arr)
    for i in range(nindex):
        n=30+i%13;k=1+i%4;nq=6;ll=bool(i%2)
        x=rng.uniform(-1.5,1.5,(n,k)); b=rng.normal(size=k);b/=np.linalg.norm(b)
        if b[np.argmax(abs(b))]<0:b=-b
        y=np.sin(1.4*x@b)+.4*x@b+rng.normal(scale=.1,size=n)
        q=rng.uniform(-1.3,1.3,(nq,k));h=.35+.1*(i%5)
        t=x@b; tq=q@b
        m,d=smooth(t[:,None],y,tq[:,None],np.array([h]),ll)
        cv=np.mean((y-smooth(t[:,None],y,t[:,None],np.array([h]),ll,True)[0][:,0])**2)
        if ll:
            kr=KernelReg(y,t,'c',reg_type='ll',bw=[h]); mm,dd=kr.fit(tq)
            np.testing.assert_allclose(mm,m[:,0],atol=1e-10)
            np.testing.assert_allclose(dd[:,0],d[:,0,0],atol=1e-10)
            mod=SingleIndexModel.__new__(SingleIndexModel)
            mod.endog=y[:,None];mod.exog=x;mod.K=k;mod.nobs=n;mod.var_type='c';mod.data_type='c'
            mod.ckertype='gaussian';mod.okertype='wangryzin';mod.ukertype='aitchisonaitken';mod.func=mod._est_loc_linear
            np.testing.assert_allclose(float(np.asarray(mod.cv_loo(np.r_[b,h])).item()),cv,atol=1e-10)
        f.write(f'{n} {k} {nq} {int(ll)}\n')
        for arr in (y,x,q,b,[h,cv],m[:,0],d[:,0,0,None]*b):write(f,arr)
    # Independent two-dimensional optimization of the same identified objective.
    for i in range(nauto):
        n=48; ll=bool(i%2);x=rng.uniform(-1.6,1.6,(n,2)); sd=x.std(0);xc=(x-x.mean(0))/sd
        b=np.array([.8,(-1)**i*.6]);y=1.5*np.sin(x@b)+.45*x@b+rng.normal(scale=.12,size=n)
        yc=y-y.mean(); rule=1.06*n**(-.2)
        def obj(a):
            direction=np.array([np.cos(a[0]),np.sin(a[0])]); t=xc@direction; h=np.exp(a[1])*t.std()
            d=(t[None,:]-t[:,None])/h
            lw=-.5*d*d;np.fill_diagonal(lw,-np.inf)
            w=np.exp(lw-lw.max(1,keepdims=True));w/=w.sum(1,keepdims=True)
            m=w@yc
            if ll:
                dm=np.sum(w*d,axis=1); dc=d-dm[:,None]
                var=np.sum(w*dc*dc,axis=1)
                slope=np.divide(np.sum(w*dc*(yc-m[:,None]),axis=1),var,out=np.zeros(n),where=var>1e-300)
                m-=dm*slope
            return np.mean((yc-m)**2)
        ref=differential_evolution(obj,[(0,np.pi),(np.log(.05*rule),np.log(8*rule))],seed=i,popsize=14,tol=1e-9)
        f.write(f'{n} {int(ll)}\n');write(f,y);write(f,x);write(f,[ref.fun]);
print(f'Generated {npart} partially linear, {nindex} fixed-index and {nauto} estimated-index references')
