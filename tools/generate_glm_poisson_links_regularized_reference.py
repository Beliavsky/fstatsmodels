#!/usr/bin/env python3
"""Positive-branch Poisson elastic-net references using statsmodels 0.14.6.
Independent constrained split-variable SLSQP and score-root polishing.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, LinearConstraint
from scipy.special import gammaln
import statsmodels.api as sm

OUT = Path(__file__).resolve().parents[1] / 'test/fixtures/glm_poisson_links_regularized_reference.dat'
LINKS = [sm.families.links.Identity, sm.families.links.Sqrt]
rng = np.random.default_rng(3802026)
cases = []
direct = ridge_direct = diff = ridge_diff = invalid = refits = 0
max_excess = 0.
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for lid, link_cls in enumerate(LINKS, 1):
        for fam in (1,2):
            for j in range(12):
                n, k = 95+j, 5
                add = j%2==0
                mode = j%4
                refit = j not in (1,4,9)
                l1 = [1.,.55,0.,.8,0.,1.,.65,.8,1.,0.,.5,1.][j]
                scalar = j in (3,4,7,9,11)
                x = np.c_[np.ones(n), rng.uniform(-.6,.6,(n,k-1))]
                off = rng.uniform(.7,1.,n) if j in (7,11) else rng.uniform(-.12,.12,n)
                fw = rng.integers(1,4,n).astype(float)
                basevw = rng.uniform(.5,1.8,n)
                if mode==1: fw = rng.uniform(.2,2.7,n)
                elif mode==2: fw[::6]=0.
                elif mode==3: fw[:]=1.; basevw[:]=1.
                expo = rng.uniform(.8,2.5,n) if fam==2 else np.ones(n)
                vw = basevw*expo
                family=sm.families.Poisson(link=link_cls())
                eta=x@np.array([2.2 if lid==1 else 1.6,.35,-.28,0.,0.])+off
                y=rng.poisson(expo*family.link.inverse(eta))/expo
                active=fw>0
                def model_for(design):
                    return sm.GLM(y[active], design[active], family=sm.families.Poisson(link=link_cls()),
                                  offset=off[active],freq_weights=fw[active],var_weights=vw[active])
                model=model_for(x)
                a=np.full(k,.035+.015*(j%4))
                if not scalar:
                    a[0]=0. if j%2==0 else .01
                    a[1:]*=np.linspace(.7,1.7,k-1)
                if j in (7,11): a[:]=100.
                l, ridge=a*l1,a*(1-l1)
                start=np.array([2.0 if lid==1 else 1.5,.1,-.1,0.,.05])
                # Finite continuation for infeasible SLSQP trial evaluations.
                # Linear constraints exclude this region from the solution.
                cut=1e-4
                def smooth(b):
                    lin=x@b+off
                    z=np.maximum(lin,cut)
                    mean=z if lid==1 else z*z
                    f=mean-y*np.log(mean)+gammaln(y+1)
                    g=1-y/z if lid==1 else 2*z-2*y/z
                    f += g*np.minimum(lin-cut,0.)
                    return ((fw*vw)@f/n+.5*ridge@(b*b), x.T@(fw*vw*g)/n+ridge*b)
                def split(z):
                    b=z[:k]-z[k:]; f,g=smooth(b)
                    return f+l@(z[:k]+z[k:]),np.r_[g+l,-g+l]
                opt=minimize(split,np.r_[np.maximum(start,0),np.maximum(-start,0)],jac=True,
                    method='SLSQP',bounds=[(0,None)]*(2*k),
                    constraints=[LinearConstraint(np.c_[x,-x],cut-off,np.inf)],
                    options={'ftol':1e-13,'maxiter':1000})
                assert opt.success,(lid,fam,j,opt.message)
                b=opt.x[:k]-opt.x[k:]
                sel=(abs(b)>1e-6)|(l==0)
                b[~sel]=0.
                sign=np.sign(b[sel])
                if sel.any():
                    def embed(t):
                        v=np.zeros(k); v[sel]=t; return v
                    sol=root(lambda t: -model.score(embed(t),scale=1.)[sel]/n+ridge[sel]*t+l[sel]*sign,b[sel],tol=1e-11)
                    b=embed(sol.x)
                assert np.min(x@b+off)>cut,(lid,fam,j,b)
                grad=-model.score(b,scale=1.)/n+ridge*b
                err=np.max(np.where(b!=0,abs(grad+l*np.sign(b)),np.maximum(abs(grad)-l,0)))
                assert err<2e-8,(lid,fam,j,err)
                pll=model.loglike(b,scale=1.); penalty=l@abs(b)+.5*ridge@(b*b)
                np.testing.assert_allclose(smooth(b)[0]+l@abs(b),-pll/n+penalty,rtol=1e-12)
                # Upstream fit_regularized does not impose positive predictors.
                try:
                    u=model.fit_regularized(alpha=a*n/active.sum(),L1_wt=l1,start_params=start,
                        maxiter=1000,cnvrg_tol=1e-12,zero_tol=1e-12).params
                    if not np.all(np.isfinite(u)) or np.min(x@u+off)<=0:
                        invalid+=1
                        print(f'upstream invalid branch link={lid} response={fam} case={j}')
                    elif np.allclose(u,b,rtol=3e-6,atol=3e-7):
                        if l1==0: ridge_direct+=1
                        else: direct+=1
                    else:
                        excess=smooth(u)[0]+l@abs(u)-(smooth(b)[0]+l@abs(b))
                        assert excess>=-1e-9,(lid,fam,j,excess)
                        max_excess=max(max_excess,excess)
                        if l1==0:
                            assert abs(excess)<1e-8, (lid,fam,j,excess)
                            ridge_diff+=1
                        else: diff+=1
                        print(f'upstream difference link={lid} response={fam} case={j} objective excess={excess:.8g}')
                except (ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
                    invalid+=1
                    print(f'upstream exception {lid} {fam} {j}: {exc}')
                final=b.copy(); cov=np.zeros((k,k)); m=int(sel.sum())
                if refit and m:
                    selected=model_for(x[:,sel])
                    fit=selected.fit(start_params=b[sel],tol=1e-13,maxiter=500)
                    sol=root(lambda t:selected.score(t,scale=1.),fit.params,tol=1e-11)
                    assert np.max(abs(selected.score(sol.x,scale=1.)))<1e-8
                    np.testing.assert_allclose(sol.x,fit.params,rtol=5e-6,atol=5e-7)
                    final[sel]=sol.x
                    assert np.min(x@final+off)>cut
                    c=np.linalg.inv(-selected.hessian(sol.x,scale=1.,observed=False))
                    np.testing.assert_allclose(c,fit.cov_params(),rtol=1e-5,atol=2e-7)
                    cov[np.ix_(sel,sel)]=c; refits+=1
                mu=family.link.inverse(x@final+off)
                ll=model.loglike(final,scale=1.)
                dev=family.deviance(y[active],mu[active],var_weights=vw[active],freq_weights=fw[active])
                pearson=np.sum(fw*vw*(y-mu)**2/mu)
                stats=[ll,dev,pearson,fw.sum(),pll,penalty,-pll/n+penalty]
                stats += [fw.sum()-m,-2*ll+2*m,-2*ll+np.log(fw.sum())*m] if refit else [-1.,0.,0.]
                cases.append((lid,fam,n,k,int(add),mode,int(refit),int(scalar),int(j%2),l1,y,x,off,fw,vw,expo,a,start,
                              b,final,sel.astype(int),cov,mu,y-mu,mu/vw,stats))
with OUT.open('w') as f:
    def row(a): f.write(' '.join(f'{v:.17g}' for v in np.atleast_1d(a))+'\n')
    row(len(cases))
    for lid,fam,n,k,add,mode,refit,scalar,started,l1,y,x,off,fw,vw,expo,a,start,b,final,sel,cov,mu,resid,var,stats in cases:
        row([lid,fam,n,k,add,mode,refit,scalar,started]); row(l1)
        for v in (y,off,fw,vw,expo,a,start): row(v)
        for v in x: row(v)
        for v in (b,final,sel): row(v)
        for v in cov: row(v)
        for v in (mu,resid,var,stats): row(v)
print(f'{len(cases)} datasets; direct elastic-net agreement {direct}, differences {diff}; '
      f'ridge agreement {ridge_direct}, differences {ridge_diff}; {invalid} invalid upstream fits; '
      f'{refits} nonempty selected refits; max objective excess {max_excess:.8g}')
