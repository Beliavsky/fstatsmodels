#!/usr/bin/env python3
"""Independent score-equation references for Pearson-scale Gaussian GLM ridge.

The statsmodels 0.14.6 _fit_ridge objective and gradient differ by a
scale-dependent normalization. The reference solves its score equation with
an analytically consistent objective, then checks upstream score and loglike
at that solution. Direct upstream optimizer differences are reported separately.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root
import statsmodels.api as sm

OUT = Path(__file__).resolve().parents[1]/'test/fixtures/glm_gaussian_ridge_scale_reference.dat'
rng = np.random.default_rng(3982026)
records = []
up_close = up_warn = 0
max_up_diff = max_up_score = max_ref_grad = max_up_fun_gap = 0.
for lid in range(5):
    cls = [sm.families.links.Identity, sm.families.links.Log,
           sm.families.links.InversePower, sm.families.links.InversePower,
           sm.families.links.InversePower][lid]
    for j in range(8):
        n, k = 65 + j, 4
        ins = int(j % 2 == 0)
        x = np.c_[np.ones(n), rng.uniform(-.6, .6, (n, k-1))]
        off = rng.uniform(-.08,.08,n)
        expo = rng.uniform(.9,1.1,n) if lid==1 else np.ones(n)
        if lid==3:
            off += np.where(np.arange(n)%2==0,1.15,-1.15)
        extra = off + np.log(expo)
        fw = np.ones(n)
        vw = np.ones(n) if j==0 else rng.uniform(.7,1.8,n)
        if j in (1,5,6,7): fw = rng.integers(1,4,n).astype(float)
        if j in (2,4): fw = rng.uniform(.25,2.6,n)
        if j in (3,5,7):
            fw = rng.integers(1,4,n).astype(float)
            fw[::5] = 0.
        if j==6: x[:,-1] = x[:,-2] # physical design rank deficient
        if j==7: x[fw>0,-1] = 0. # rank due to inactive rows only
        iw=fw*vw
        beta=np.array([[-.4,.45,-.25,.12],[.22,.35,-.18,.1],[-.95,.2,-.12,.1],
                       [.04,.17,-.12,.08],[.95,.2,-.12,.08]][lid])
        start = np.array([[-.3,0,0,0],[.18,0,0,0],[-.95,0,0,0],
                          [0.,0,0,0],[.95,0,0,0]][lid],float)
        family=sm.families.Gaussian(link=cls())
        y=family.link.inverse(x@beta+extra)+rng.normal(0,.36/np.sqrt(vw),n)
        a=np.array([0.,.10,.25,.18])*(1+j/12)
        if j in (1,4): a[:]=.12
        df=fw.sum()-np.linalg.matrix_rank(x)
        assert df>0
        def mean_jac(b):
            eta=x@b+extra
            if lid==0: return eta,np.ones(n)
            if lid==1: return np.exp(eta),np.exp(eta)
            return 1/eta,-1/eta**2
        def calc(b):
            mu,der=mean_jac(b)
            ss=np.sum(iw*(y-mu)**2); phi=ss/df
            grad=x.T@(iw*(mu-y)*der)/(n*phi)+a*b
            obj=df/(2*n)*np.log(phi)+.5*np.sum(a*b*b)
            return obj,grad,phi,mu,ss
        def fun(b): return calc(b)[0]
        def grad(b): return calc(b)[1]
        # Independent root solution, initialized by an objective minimization.
        opt=minimize(fun,start,jac=grad,method='BFGS',options={'gtol':1e-10})
        rr=root(grad,opt.x,tol=1e-11)
        b=rr.x
        obj,g,phi,mu,ss=calc(b)
        err=np.max(np.abs(g))
        assert err<1e-9,(lid,j,err,rr.message)
        assert obj<=fun(start)+1e-10
        if lid>=2: assert np.all(np.sign(x@b+extra)==np.sign(x@start+extra))
        # Upstream exact score/scale/likelihood at the independent root.
        model=sm.GLM(y,x,family=sm.families.Gaussian(link=cls()),offset=extra,
                     freq_weights=fw,var_weights=vw)
        model.scaletype=None
        assert abs(model.df_resid-df)<1e-10
        ll=-.5*(ss/phi+np.sum(fw*(np.log(2*np.pi*phi)-np.log(vw))))
        np.testing.assert_allclose(model.loglike(b),ll,rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(model.estimate_scale(mu),phi,rtol=1e-12)
        np.testing.assert_allclose(model.score(b)/n,a*b,atol=1e-9,rtol=1e-9)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            upstream=model.fit_regularized(alpha=a,L1_wt=0,start_params=start)
        up_warn+=any('ridge optimization may have failed' in str(v.message) for v in w)
        diff=np.max(np.abs(upstream.params-b))
        up_close+=diff<1e-4
        max_up_diff=max(max_up_diff,diff)
        max_up_score=max(max_up_score,np.max(np.abs(grad(upstream.params))))
        max_up_fun_gap=max(max_up_fun_gap,abs(fun(upstream.params)-obj))
        max_ref_grad=max(max_ref_grad,err)
        aut=int(lid!=3 and j not in (6,7))
        rep=int(j in (0,1,3,5,6))
        records.append((lid,n,k,ins,aut,rep,y,off,expo,fw,vw,a,start,x[:,ins:],b,mu,
                        np.array([df,phi,ss,ll,obj,.5*np.sum(a*b*b)])))
with OUT.open('w') as f:
    f.write(f'{len(records)}\n')
    def write(a):
        np.savetxt(f,np.atleast_2d(a),fmt='%.17e')
    for r in records:
        f.write(' '.join(map(str,r[:6]))+'\n')
        for v in r[6:]: write(v)
print(f'{len(records)} upstream score, scale and loglike checks at independently optimized roots; max gradient={max_ref_grad:.3g}')
print(f'Direct upstream BFGS: {up_close}/{len(records)} within 1e-4 in coefficients, {up_warn} warnings; '
      f'max coefficient difference={max_up_diff:.6g}, score residual={max_up_score:.6g}, working objective gap={max_up_fun_gap:.6g}')
