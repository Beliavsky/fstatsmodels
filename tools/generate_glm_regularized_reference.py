#!/usr/bin/env python3
"""Reference weighted canonical GLM elastic nets from upstream scores/likelihoods.

Optimize a split-variable objective independently, polish with the exact score,
and compare upstream fit_regularized and selected-column GLM fits. Drop zero
frequency rows from the upstream Hessian, retaining physical n in the penalty.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root
from scipy.special import expit
import statsmodels.api as sm

OUT = Path(__file__).resolve().parents[1] / 'test/fixtures/glm_regularized_reference.dat'
rng = np.random.default_rng(3762026)
cases = []
direct = refits = upstream_dropped = 0
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for fam in range(1, 6):
        for j in range(16):
            n, k = 60 + j, 5
            add = j % 2 == 0
            mode = j % 4
            refit = j % 5 != 1
            l1 = [1., .55, 0., .8][j % 4]
            scalar = j % 4 == 3
            x = np.c_[np.ones(n), rng.normal(size=(n, k-1))*.6]
            offset = rng.uniform(-.2,.2,n)
            expo = rng.uniform(.5,2.0,n) if fam == 4 else np.ones(n)
            fw = rng.integers(1,4,n).astype(float)
            vw = rng.uniform(.4,2.,n)
            if mode == 1:
                fw = rng.uniform(.2,2.7,n)
            elif mode == 2:
                fw[::6] = 0.
            elif mode == 3:
                fw[:] = 1.
                vw[:] = 1.
            eta = x @ np.array([.35,.85,-.6,0.,0.]) + offset
            nt = np.ones(n)
            yy = np.zeros((n,2))
            if fam <= 3:
                prob = expit(eta)
                if fam == 2:
                    nt = rng.integers(2,12,n).astype(float)
                    yy[:,0] = rng.binomial(nt.astype(int),prob)
                    yy[:,1] = nt-yy[:,0]
                    y = yy[:,0]/nt
                elif fam == 3:
                    y = rng.binomial(7,prob)/7.
                    yy[:,0] = y
                else:
                    y = rng.binomial(1,prob).astype(float)
                    yy[:,0] = y
            else:
                rates = np.exp(eta)
                if fam == 4:
                    y = rng.poisson(rates*expo).astype(float)
                else:
                    denom = rng.uniform(1.5,4.,n)
                    y = rng.poisson(rates*denom)/denom
                    vw *= denom
                yy[:,0] = y
            active = fw>0
            family = sm.families.Binomial if fam<=3 else sm.families.Poisson
            endog = yy if fam==2 else y
            base = offset+np.log(expo)
            model = sm.GLM(endog[active],x[active],family=family(),offset=base[active],
                           freq_weights=fw[active],var_weights=vw[active])
            a = np.full(k,.045 + .035*(j%4))
            if not scalar:
                a[0] = 0. if j%2==0 else .025
                a[1:] *= np.linspace(.65,1.6,k-1)
            if j == 15:
                a[:] = 100.  # exactly empty selected model
            l, ridge = a*l1, a*(1-l1)
            start = np.array([.1,-.12,.08,0.,.05]) if j%2 else np.zeros(k)
            def smooth(b):
                return -model.loglike(b,scale=1.)/n + .5*ridge@(b*b), -model.score(b,scale=1.)/n+ridge*b
            def split(z):
                b=z[:k]-z[k:]
                f,g=smooth(b)
                return f+l@(z[:k]+z[k:]),np.r_[g+l,-g+l]
            opt=minimize(split,np.r_[np.maximum(start,0),np.maximum(-start,0)],jac=True,
                         method='SLSQP',bounds=[(0,None)]*(2*k),options={'ftol':1e-13,'maxiter':1000})
            if not opt.success:
                raise RuntimeError((fam,j,opt.message))
            b=opt.x[:k]-opt.x[k:]
            sel=(np.abs(b)>1e-6)|(l==0.)
            b[~sel]=0.
            sign=np.sign(b[sel])
            if sel.any():
                def embed(t):
                    v=np.zeros(k); v[sel]=t; return v
                sol=root(lambda t: smooth(embed(t))[1][sel]+l[sel]*sign,b[sel],tol=1e-11)
                b=embed(sol.x)
            grad=smooth(b)[1]
            err=np.max(np.where(b!=0,abs(grad+l*np.sign(b)),np.maximum(abs(grad)-l,0)))
            assert err<2e-8,(fam,j,err,b)
            pll=model.loglike(b,scale=1.)
            penalty=l@abs(b)+.5*ridge@(b*b)
            # Upstream ridge follows its separate BFGS path. Compare the
            # elastic-net path directly for every non-ridge case (preserve alpha*n).
            if l1>0:
                direct_fit=model.fit_regularized(alpha=a*n/active.sum(),L1_wt=l1,
                    start_params=start,maxiter=1000,cnvrg_tol=1e-12,zero_tol=1e-12)
                if np.allclose(direct_fit.params,b,rtol=2e-6,atol=2e-7):
                    direct+=1
                else:
                    # Upstream can permanently drop temporarily-zero coordinates.
                    u=direct_fit.params
                    uf=smooth(u)[0]+l@abs(u)
                    bf=smooth(b)[0]+l@abs(b)
                    assert uf>=bf-1e-10,(fam,j,uf,bf)
                    upstream_dropped+=1
                    print(f"upstream discrepancy family={fam} case={j}: objective excess={uf-bf:.8g}")
            final=b.copy(); cov=np.zeros((k,k)); m=int(sel.sum())
            if refit and m:
                selected=sm.GLM(endog[active],x[active][:,sel],family=family(),offset=base[active],
                               freq_weights=fw[active],var_weights=vw[active])
                fit=selected.fit(start_params=b[sel],tol=1e-12,maxiter=300)
                final[sel]=fit.params
                cov[np.ix_(sel,sel)]=fit.cov_params()
                refits+=1
            mu=expit(x@final+base) if fam<=3 else np.exp(x@final+base)
            var=(mu*(1-mu) if fam<=3 else mu)
            ll=model.loglike(final,scale=1.)
            dev=model.family.deviance(y[active],mu[active],var_weights=vw[active],freq_weights=fw[active])
            pearson=np.sum(fw*vw*nt*(y-mu)**2/var)
            stats=[ll,dev,pearson,fw.sum(),pll,penalty,-pll/n+penalty]
            if refit:
                stats += [fw.sum()-m,-2*ll+2*m,-2*ll+np.log(fw.sum())*m]
            else:
                stats += [-1.,0.,0.]
            cases.append((fam,n,k,int(add),mode,int(refit),int(scalar),int(j%2),l1,yy,x,offset,expo,fw,vw,nt,a,start,
                          b,final,sel.astype(int),cov,mu,nt*(y-mu),var/(vw*nt),stats))
with OUT.open('w') as f:
    def row(a):
        f.write(' '.join(f'{v:.17g}' for v in np.atleast_1d(a))+'\n')
    row(len(cases))
    for fam,n,k,add,mode,refit,scalar,started,l1,yy,x,off,expo,fw,vw,nt,a,start,b,final,sel,cov,mu,resid,var,stats in cases:
        row([fam,n,k,add,mode,refit,scalar,started]);row(l1)
        for v in (yy[:,0],yy[:,1],off,expo,fw,vw,nt,a,start):row(v)
        for v in x:row(v)
        for v in (b,final,sel):row(v)
        for v in cov:row(v)
        for v in (mu,resid,var,stats):row(v)
print(f'{len(cases)} reference datasets, {direct} direct upstream elastic-net fits, {refits} selected-model fits; {upstream_dropped} upstream discrepancies (objective no better)')
