#!/usr/bin/env python3
"""Generate CUE-IV reference fits with full covariance derivative and complex-step checks."""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, root
from scipy.linalg import eigh
from scipy.stats import chi2
from statsmodels.sandbox.regression.gmm import LinearIVGMM, NonlinearIVGMM

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(27300)

def evaluate(b, y, x, z, model, method, centered, lag):
    n, l = z.shape
    k = len(b)
    eta = x @ b
    fitted = eta if model == 1 else np.exp(eta)
    jac = x if model == 1 else x * fitted[:, None]
    u = y - fitted
    m = z * u[:, None]
    g = m.mean(0)
    d = z.T @ jac / n
    if method == 'iid':
        gram = z.T @ z / n
        s = np.mean(u*u) * gram
        ds = [-2*np.mean(u*jac[:, j])*gram for j in range(k)]
    else:
        if centered:
            m = m-m.mean(0)
        def cross(a, b):
            c = a.T @ b / n
            if method == 'HAC':
                for h in range(1, lag+1):
                    c += (1-h/(lag+1))*(a[h:].T@b[:-h]+a[:-h].T@b[h:])/n
            if method == 'HC1':
                c *= n/(n-k)
            return c
        s = cross(m,m)
        ds = []
        for j in range(k):
            dm = -z*jac[:,j,None]
            if centered:
                dm -= dm.mean(0)
            ds.append(cross(dm,m)+cross(m,dm))
    v = np.linalg.solve(s,g)
    obj = g@v
    grad = -2*d.T@v - np.array([v@a@v for a in ds])
    return obj, grad, d, s, g, fitted

def fmt(f, a):
    a=np.asarray(a)
    if a.ndim<=1:
        f.write(' '.join(format(float(v),'.17g') for v in np.atleast_1d(a))+'\n')
    else:
        for row in a:
            fmt(f,row)

cases=[]
upstream=0
just=0
liml=0
for model in (1,2):
    for method in ('HC0','HC1','HAC','iid'):
        for centered in (False,True):
            for rep in range(3):
                n=72+17*rep
                k=2+(rep==2)
                l=k+1+rep%2
                z=np.column_stack((np.ones(n), rng.normal(size=(n,l-1))))
                e=rng.normal(size=n)
                x=np.column_stack((np.ones(n),0.9*z[:,1]+0.3*z[:,2]+0.35*e))
                if k==3:
                    x=np.column_stack((x,z[:,3]+0.2*rng.normal(size=n)))
                true=np.array([0.4,0.6,-0.25][:k]) if model==1 else np.array([0.2,0.35,-0.2][:k])
                mean=x@true
                if model==2: mean=np.exp(mean)
                u=0.3*e*(1+0.35*abs(z[:,1]))
                if method=='HAC':
                    for i in range(1,n): u[i]+=0.3*u[i-1]
                y=mean+u
                lag=(rep+1) if method=='HAC' else 0
                if model==1:
                    zproj=np.linalg.solve(z.T@z,z.T@x)
                    start=np.linalg.lstsq(z@zproj,y,rcond=None)[0]
                else:
                    start=true+np.array([0.12,-0.1,0.08][:k])
                args=(y,x,z,model,method,centered,lag)
                def fun(b): return evaluate(b,*args)[:2]
                trial=start+np.array([0.15,-0.13,0.08][:k])
                f0, g0=fun(trial)
                cs=np.array([evaluate(trial+1e-25j*ei,*args)[0].imag/1e-25 for ei in np.eye(k)])
                np.testing.assert_allclose(g0,cs,rtol=1e-10,atol=1e-11)
                opt=minimize(fun,start,jac=True,method='BFGS',options={'gtol':1e-11,'maxiter':500})
                sol=root(lambda b:fun(b)[1],opt.x,tol=1e-11)
                b=sol.x
                val, grad,d,s,g, fitted=evaluate(b,*args)
                assert np.max(abs(grad))<2e-9, (model,method,centered,rep,grad)
                assert val<=opt.fun+1e-12
                # Verify local minimum and independently minimize the scalar-only criterion.
                check=minimize(lambda b: fun(b)[0], start, method='Nelder-Mead',
                               options={'xatol':1e-10,'fatol':1e-13,'maxiter':3000})
                np.testing.assert_allclose(check.x,b,atol=2e-7,rtol=2e-7)
                assert val<=check.fun+1e-12
                if model==1 and method=='iid':
                    # Homoscedastic linear CUE equals the minimum LIML Rayleigh quotient.
                    a=np.column_stack((y,x))
                    pa=z@np.linalg.solve(z.T@z,z.T@a)
                    eig,vec=eigh(pa.T@pa,a.T@a)
                    liml_beta=-vec[1:,0]/vec[0,0]
                    np.testing.assert_allclose(liml_beta,b,atol=2e-8,rtol=2e-8)
                    np.testing.assert_allclose(eig[0],val,atol=1e-12,rtol=1e-10)
                    liml+=1
                w=np.linalg.inv(s)
                cov=np.linalg.inv(d.T@w@d)/n
                j=n*val
                pval=chi2.sf(j,l-k)
                # The upstream fit(maxiter='cue') does not forward covariance options.
                # Explicitly evaluate its CUE objective with correct options where conventions coincide.
                if not centered and method!='iid':
                    sm=LinearIVGMM(y,x,z) if model==1 else NonlinearIVGMM(y,x,z,lambda b,x:np.exp(x@b))
                    wargs={'centered':False}
                    if method=='HC1': wargs['ddof']=k
                    if method=='HAC': wargs['maxlag']=lag
                    sm_method='hac' if method=='HAC' else 'cov'
                    def smfun(b):
                        return sm.gmmobjective_cu(b,weights_method=sm_method,wargs=wargs)
                    np.testing.assert_allclose(smfun(trial),f0,rtol=2e-11,atol=1e-12)
                    smopt=minimize(smfun,start,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-13,'maxiter':3000})
                    np.testing.assert_allclose(smopt.x,b,rtol=2e-7,atol=2e-7)
                    upstream+=1
                cases.append((model,n,k,l,method,lag,int(centered),y,x,z,start,trial,f0,g0,b,cov,g,w,s,j,pval,fitted))

# Just-identified regression: all moments can be set to zero, CUE=one-step GMM.
for model in (1,2):
    for rep in range(2):
        n=95;k=l=2
        z=np.column_stack((np.ones(n),rng.normal(size=n)))
        x=np.column_stack((np.ones(n),z[:,1]+0.3*rng.normal(size=n)))
        true=np.array([0.3,0.5])
        y=x@true if model==1 else np.exp(x@true)
        y=y+0.2*rng.normal(size=n)
        start=true+np.array([0.1,-0.12])
        args=(y,x,z,model,'HC0',False,0)
        fun=lambda b:evaluate(b,*args)[:2]
        b=root(lambda b:evaluate(b,*args)[4],start,tol=1e-11).x
        val,grad,d,s,g,fitted=evaluate(b,*args)
        assert np.linalg.norm(g)<1e-12
        start=b+np.array([0.02,-0.015])
        trial=start+0.05
        f0,g0=fun(trial)
        w=np.linalg.inv(s);cov=np.linalg.inv(d.T@w@d)/n
        sm=LinearIVGMM(y,x,z) if model==1 else NonlinearIVGMM(y,x,z,lambda b,x:np.exp(x@b))
        smfit=sm.fit(start_params=start,maxiter='cue',wargs={'centered':False},optim_args={'disp':0,'gtol':1e-9})
        np.testing.assert_allclose(smfit.params,b,atol=2e-7,rtol=2e-7)
        just+=1
        cases.append((model,n,k,l,'HC0',0,0,y,x,z,start,trial,f0,g0,b,cov,g,w,s,n*val,1.,fitted))

path=ROOT/'test'/'fixtures'/'ivgmm_cue_reference.dat'
with path.open('w') as f:
    f.write(f'{len(cases)}\n')
    for model,n,k,l,method,lag,centered,y,x,z,start,trial,f0,g0,b,cov,g,w,s,j,pval,fitted in cases:
        f.write(f'{model} {n} {k} {l} {method} {lag} {centered}\n')
        fmt(f,np.column_stack((y,x,z)))
        for a in (start,trial,f0,g0,b,cov,g,w,s,[j,pval],fitted):fmt(f,a)
print(f'{len(cases)} independent reference fits, {upstream} explicit upstream objective minimizations, {just} direct fit(maxiter="cue") comparisons, {liml} LIML eigenvalue checks')
