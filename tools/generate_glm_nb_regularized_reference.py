#!/usr/bin/env python3
"""Fixed-alpha NB2 GLM elastic-net references (statsmodels 0.14.6).
Independent constrained split-variable SLSQP and score-root polishing.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, LinearConstraint
import statsmodels.api as sm

OUT = Path(__file__).resolve().parents[1] / 'test/fixtures/glm_nb_regularized_reference.dat'
rng = np.random.default_rng(3852026)
cases=[]
direct=ridge_agree=ridge_diff=other=refits=0
max_ridge_gap=0.
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for lid in range(1,10):
        power = [0.,0.,0.,0.,.5,-1.,-2.,1.6,.3][lid-1]
        for j in range(8):
            n,k=100+j,5
            add=j%2==0
            mode=j%4
            refit=j not in (1,4)
            scalar=j in (3,4,7)
            l1=[1.,.55,0.,.8,0.,1.,.65,1.][j]
            alpha=[.15,.6,1.2,.35,.8,.45,1.,.12][j]
            link=[sm.families.links.Log(),sm.families.links.Identity(),sm.families.links.CLogLog(),
                  sm.families.links.NegativeBinomial(alpha=alpha),
                  *[sm.families.links.Power(power=q) for q in [.5,-1.,-2.,1.6,.3]]][lid-1]
            family=sm.families.NegativeBinomial(alpha=alpha,link=link)
            x=np.c_[np.ones(n),rng.uniform(-.6,.6,(n,k-1))]
            target=.42 if lid==3 else 1.8
            center=link(np.array([target]))[0]
            off=rng.uniform(-.018,.018,n)
            expo=rng.uniform(.85,1.2,n) if lid==1 and j%2 else np.ones(n)
            if j==7:
                off+=center  # allow an empty selected model for every link
            extra=off+np.log(expo)
            start=np.array([center,.02,-.015,0.,.01]) if j!=7 else np.zeros(k)
            true=np.array([center,.16*abs(center),-.12*abs(center),0.,0.]) if j!=7 else np.zeros(k)
            fw=rng.integers(1,4,n).astype(float)
            vw=rng.uniform(.5,1.8,n)
            if mode==1: fw=rng.uniform(.2,2.7,n)
            elif mode==2: fw[::7]=0.
            elif mode==3: fw[:]=1.; vw[:]=1.
            mean=link.inverse(x@true+extra)
            # Include genuine counts, fractional responses and zeros. Moderate
            # noise for reciprocal and bounded links keeps optima interior.
            if j in (0,4) and lid<=2:
                y=rng.negative_binomial(1./alpha,1./(1.+alpha*mean)).astype(float)
            else:
                y=mean*rng.uniform(.65,1.35,n)
                y[::19]=0.
            active=fw>0
            def model_for(d):
                return sm.GLM(y[active],d[active],family=family,offset=extra[active],
                              freq_weights=fw[active],var_weights=vw[active])
            model=model_for(x)
            a=np.full(k,.008+.004*(j%4))
            if not scalar:
                a[0]=0. if j%2==0 else .003
                a[1:]*=np.linspace(.7,1.7,k-1)
            if j==7: a[:]=100.
            l,ridge=a*l1,a*(1-l1)
            lo,hi=-20.,20.
            if lid==2 or lid>=5: lo,hi=1e-3,100.
            if lid==3: hi=2.5
            if lid==4: lo,hi=-20.,-1e-3
            def smooth(b):
                eta=x@b+extra
                z=np.clip(eta,lo,hi)
                mu=link.inverse(z)
                f=-family.loglike_obs(y,mu,var_weights=vw,scale=1.)
                g=vw*(mu-y)*link.inverse_deriv(z)/(mu*(1+alpha*mu))
                f+=g*(eta-z)
                return fw@f/n+.5*ridge@(b*b),x.T@(fw*g)/n+ridge*b
            def split(z):
                b=z[:k]-z[k:]; f,g=smooth(b)
                return f+l@(z[:k]+z[k:]),np.r_[g+l,-g+l]
            opt=minimize(split,np.r_[np.maximum(start,0),np.maximum(-start,0)],jac=True,
                         method='SLSQP',bounds=[(0,None)]*(2*k),
                         constraints=[LinearConstraint(np.c_[x,-x],lo-extra,hi-extra)],
                         options={'ftol':1e-13,'maxiter':1000})
            assert opt.success,(lid,j,opt.message)
            b=opt.x[:k]-opt.x[k:]; sel=(abs(b)>1e-6)|(l==0); b[~sel]=0.
            sign=np.sign(b[sel])
            def embed(t):
                v=np.zeros(k); v[sel]=t; return v
            if sel.any():
                sol=root(lambda t:-model.score(embed(t),scale=1.)[sel]/n+ridge[sel]*t+l[sel]*sign,b[sel],tol=1e-11)
                b=embed(sol.x)
            assert np.all((x@b+extra>lo)&(x@b+extra<hi)),(lid,j,b)
            grad=-model.score(b,scale=1.)/n+ridge*b
            err=np.max(np.where(b!=0,abs(grad+l*np.sign(b)),np.maximum(abs(grad)-l,0)))
            assert err<2e-8,(lid,j,err)
            pll=model.loglike(b,scale=1.); penalty=l@abs(b)+.5*ridge@(b*b)
            np.testing.assert_allclose(smooth(b)[0]+l@abs(b),-pll/n+penalty,rtol=1e-12)
            try:
                u=model.fit_regularized(alpha=a*n/active.sum(),L1_wt=l1,start_params=start,
                    maxiter=1000,cnvrg_tol=1e-12,zero_tol=1e-12).params
                if not np.all(np.isfinite(u)) or not np.all((x@u+extra>lo)&(x@u+extra<hi)):
                    other+=1; print('upstream outside tested interior',lid,j,flush=True)
                elif np.allclose(u,b,rtol=3e-6,atol=3e-7):
                    if l1==0: ridge_agree+=1
                    else: direct+=1
                else:
                    excess=smooth(u)[0]+l@abs(u)-(smooth(b)[0]+l@abs(b))
                    assert excess>=-1e-9,(lid,j,excess)
                    if l1==0 and abs(excess)<1e-8:
                        ridge_diff+=1; max_ridge_gap=max(max_ridge_gap,abs(excess))
                    else:
                        other+=1; print('upstream difference',lid,j,excess,flush=True)
            except (ValueError,FloatingPointError,np.linalg.LinAlgError) as exc:
                other+=1; print('upstream exception',lid,j,exc,flush=True)
            final=b.copy(); cov=np.zeros((k,k)); m=int(sel.sum())
            if refit and m:
                selected=model_for(x[:,sel]); fit=selected.fit(start_params=b[sel],tol=1e-13,maxiter=500,scale=1.)
                sol=root(lambda t:selected.score(t,scale=1.),fit.params,tol=1e-11)
                assert np.max(abs(selected.score(sol.x,scale=1.)))<1e-8
                np.testing.assert_allclose(sol.x,fit.params,rtol=5e-6,atol=5e-7)
                final[sel]=sol.x
                assert np.all((x@final+extra>lo)&(x@final+extra<hi)),(lid,j,final)
                c=np.linalg.inv(-selected.hessian(sol.x,scale=1.,observed=False))
                np.testing.assert_allclose(c,fit.cov_params(),rtol=1e-5,atol=2e-7)
                cov[np.ix_(sel,sel)]=c; refits+=1
            mu=link.inverse(x@final+extra)
            ll=model.loglike(final,scale=1.)
            dev=family.deviance(y[active],mu[active],var_weights=vw[active],freq_weights=fw[active])
            var=family.variance(mu)
            pearson=np.sum(fw*vw*(y-mu)**2/var)
            stats=[ll,dev,pearson,fw.sum(),pll,penalty,-pll/n+penalty]
            stats += [fw.sum()-m,-2*ll+2*m,-2*ll+np.log(fw.sum())*m] if refit else [-1.,0.,0.]
            cases.append((lid,n,k,int(add),mode,int(refit),int(scalar),j%2,l1,alpha,power,y,x,off,fw,vw,expo,a,start,
                          b,final,sel.astype(int),cov,mu,y-mu,var,np.exp(-np.log1p(alpha*mu)/alpha),stats))
with OUT.open('w') as f:
    def row(a): f.write(' '.join(f'{v:.17g}' for v in np.atleast_1d(a))+'\n')
    row(len(cases))
    for lid,n,k,add,mode,refit,scalar,started,l1,alpha,power,y,x,off,fw,vw,expo,a,start,b,final,sel,cov,mu,resid,var,pzero,stats in cases:
        row([lid,n,k,add,mode,refit,scalar,started]); row([l1,alpha,power])
        for v in (y,off,fw,vw,expo,a,start): row(v)
        for v in x: row(v)
        for v in (b,final,sel): row(v)
        for v in cov: row(v)
        for v in (mu,resid,var,pzero,stats): row(v)
print(f'{len(cases)} datasets; direct elastic-net agreement {direct}; ridge coefficient agreement {ridge_agree}, '
      f'ridge objective agreement {ridge_diff}; other upstream differences {other}; '
      f'{refits} nonempty selected refits; max ridge objective gap {max_ridge_gap:.8g}')
