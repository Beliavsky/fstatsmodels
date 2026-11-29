#!/usr/bin/env python3
"""Independent stable mixture likelihood references, checked against statsmodels 0.14.6.

Use the base distribution's score, not statsmodels' numerical probit mixture score.
The Hessian is a fourth-order finite difference of the independent analytic score.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy import optimize, special, stats
from scipy.optimize._numdiff import approx_derivative
from statsmodels.discrete.count_model import (ZeroInflatedPoisson, ZeroInflatedNegativeBinomialP,
                                             ZeroInflatedGeneralizedPoisson)
from statsmodels.distributions.discrete import genpoisson_p
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(2502026)


def jac(fun, t):
    out = np.empty((len(t), len(t)))
    for j in range(len(t)):
        d = np.zeros_like(t)
        d[j] = 1e-4 * max(1., abs(t[j]))
        out[:, j] = (fun(t-2*d)-8*fun(t-d)+8*fun(t+d)-fun(t+2*d))/(12*d[j])
    return (out+out.T)/2


def write(f, arr):
    a = np.asarray(arr).ravel()
    for j in range(0, len(a), 8):
        f.write(' '.join(f'{v:.17e}' for v in a[j:j+8])+'\n')


def gen_gp(mu, alpha, p):
    # Branching process representation of the generalized Poisson.
    a = alpha * mu**(p-1)
    active = rng.poisson(mu/(1+a))
    y = active.copy()
    while np.any(active):
        active = rng.poisson(active*a/(1+a))
        y += active
    return y


cases = []
direct = 0
for model_id in range(5):
    p = 1 + (model_id-1) % 2 if model_id else 0
    for link in ('probit', 'logit'):
        # Four probit cases and two legacy-link cases per distribution.
        target = 4 if link == 'probit' else 2
        got = 0
        for attempt in range(60):
            if got == target:
                break
            n = 500 + 100*got
            k = 2 + got % 2
            q = 1 + got % 2
            x = np.column_stack((np.ones(n), rng.normal(0, .7, (n,k-1))))
            z = np.column_stack((np.ones(n), rng.normal(0, .7, (n,q-1))))
            off = rng.uniform(-.25,.25,n)
            expo = np.exp(rng.uniform(-.3,.3,n))
            beta = np.array([1.35,.4,-.25])[:k]
            gamma = np.array([-.45,.7])[:q]
            alpha = (.75 if p == 1 else .28) if model_id <= 2 else (.6 if p == 1 else .16)
            mu = np.exp(x@beta+off+np.log(expo))
            pi = special.ndtr(z@gamma) if link == 'probit' else special.expit(z@gamma)
            if model_id == 0:
                y = rng.poisson(mu)
                cls = ZeroInflatedPoisson
            elif model_id <= 2:
                r = mu**(2-p)/alpha
                y = rng.negative_binomial(r,r/(r+mu))
                cls = ZeroInflatedNegativeBinomialP
            else:
                y = gen_gp(mu,alpha,p)
                cls = ZeroInflatedGeneralizedPoisson
            y[rng.random(n)<pi] = 0
            model = cls(y,x,exog_infl=z,offset=off,exposure=expo,inflation=link,**({'p':p} if model_id else {}))
            truth = np.r_[gamma,beta,alpha] if model_id else np.r_[gamma,beta]
            def calc(t):
                eta = z@t[:q]
                if link == 'probit':
                    lp = special.log_ndtr(eta); lq = special.log_ndtr(-eta)
                    ld = -.5*eta**2-.5*np.log(2*np.pi)
                    s1 = np.exp(ld-lp); s0 = -np.exp(ld-lq)
                else:
                    lp = -np.logaddexp(0,-eta); lq = -np.logaddexp(0,eta)
                    s1 = special.expit(-eta); s0 = -special.expit(eta)
                lbase = model.model_main.loglikeobs(t[q:])
                base_score = model.model_main.score_obs(t[q:])
                ll = lq+lbase
                zero = y == 0
                ll[zero] = np.logaddexp(lp[zero],ll[zero])
                u = np.zeros(n); u[zero] = np.exp(lp[zero]-ll[zero])
                w = np.exp(lq+lbase-ll)
                return ll, np.column_stack(((u*s1+w*s0)[:,None]*z,w[:,None]*base_score))
            def score(t):
                return calc(t)[1].sum(axis=0)
            def transform(t):
                return np.r_[t[:-1],np.exp(t[-1])] if model_id else t
            def scaled_score(t):
                a=transform(t); g=score(a)/n
                if model_id: g[-1]*=a[-1]
                return g
            t0=truth.copy()
            if model_id: t0[-1]=np.log(t0[-1])
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                opt = optimize.minimize(lambda t:-calc(transform(t))[0].sum()/n,t0,
                    jac=lambda t:-scaled_score(t),method='BFGS',options={'gtol':1e-10,'maxiter':400})
                refined = optimize.root(scaled_score,opt.x,tol=1e-10)
                params=transform(refined.x)
                if not np.all(np.isfinite(params)) or np.max(np.abs(scaled_score(refined.x)))>1e-8: continue
                if model_id and not .045<params[-1]<3.: continue
                if np.max(np.abs(params[:q]))>2.5: continue
                info = -jac(score,params)
                if not np.all(np.isfinite(info)) or np.min(np.linalg.eigvalsh(info))<.6: continue
                cov = np.linalg.inv(info)
                ll,sobs = calc(params)
                np.testing.assert_allclose(ll,model.loglikeobs(params),rtol=1e-10,atol=1e-10)
                fit = model.fit(start_params=params,method='bfgs',maxiter=300,gtol=1e-7,disp=0)
                if np.max(np.abs(fit.params-params)/(1+np.abs(params)))<2e-4:
                    direct += 1
                else:
                    continue
            trial = params.copy();trial[:q+k] += rng.uniform(-.15,.15,q+k)
            if model_id: trial[-1]*=1.15
            lltrial, strial = calc(trial); htrial=-jac(score,trial)
            eta=z@params[:q];mu=np.exp(x@params[q:q+k]+off+np.log(expo))
            if link=='probit':
                pi=special.ndtr(eta);surv=special.ndtr(-eta);dens=stats.norm.pdf(eta)
            else:
                pi=special.expit(eta);surv=special.expit(-eta);dens=pi*surv
            a=params[-1] if model_id else 0.
            counts=np.arange(7)[None,:]
            if model_id==0:
                base=stats.poisson.pmf(counts,mu[:,None]);vbase=mu
            elif model_id<=2:
                r=mu**(2-p)/a;base=stats.nbinom.pmf(counts,r[:,None],(r/(r+mu))[:,None]);vbase=mu+a*mu**p
            else:
                base=genpoisson_p.pmf(counts,mu[:,None],a,p);vbase=mu*(1+a*mu**(p-1))**2
            pmf=surv[:,None]*base;pmf[:,0]+=pi
            mean=surv*mu;var=surv*(vbase+pi*mu**2)
            robust=cov@sobs.T@sobs@cov
            # Exact AME gradient, checked by numerical differentiation of AMEs.
            def ame(t):
                eta=z@t[:q];mu=np.exp(x@t[q:q+k]+off+np.log(expo))
                if link=='probit':
                    surv=special.ndtr(-eta);dens=stats.norm.pdf(eta)
                else:
                    surv=special.expit(-eta);dens=special.expit(eta)*surv
                return np.r_[np.mean(surv*mu)*t[q:q+k],-np.mean(mu*dens)*t[:q]]
            ameref=ame(params);jacame=approx_derivative(ame,params,method='3-point')
            amese=np.sqrt(np.diag(jacame@robust@jacame.T))
            cases.append((model_id,p,int(link=='probit'),n,k,q,
                [y,x,z,off,expo,trial,lltrial,strial,htrial,params,cov,robust,ll.sum(),mu,pi,mean,var,pmf,ameref,amese]))
            got+=1
            print('case',model_id,link,got,flush=True)
        assert got==target,(model_id,link,got)

# High-precision probit mixture derivatives, including both extreme normal tails.
mp.mp.dps=100
stress=[]
for model_id in range(5):
    p=1+(model_id-1)%2 if model_id else 0
    for y,g,mu in ((0,-38.,2.0),(2,38.,3.0),(0,10.,25.),(4,-12.,4.),(0,-5.,1e-5),(8,1.,5.)):
        a=.5 if p==1 else .2
        theta=[g,float(np.log(mu)),a] if model_id else [g,float(np.log(mu))]
        point=list(map(mp.mpf,theta));m=len(point)
        def fun(*t):
            g,b=t[:2];mu=mp.exp(b)
            if model_id==0:
                l=y*b-mu-mp.loggamma(y+1)
            elif model_id<=2:
                r=mu**(2-p)/t[2]
                l=mp.loggamma(y+r)-mp.loggamma(r)-mp.loggamma(y+1)+r*mp.log(r/(r+mu))+y*mp.log(mu/(r+mu))
            else:
                u=t[2]*mu**(p-1);a=1+u;bb=mu+u*y
                l=b+(y-1)*mp.log(bb)-y*mp.log(a)-mp.loggamma(y+1)-bb/a
            pi=mp.erfc(-g/mp.sqrt(2))/2;surv=mp.erfc(g/mp.sqrt(2))/2
            return mp.log(pi+surv*mp.exp(l)) if y==0 else mp.log(surv)+l
        ll=fun(*point)
        grad=[mp.diff(fun,point,tuple(int(i==j) for i in range(m))) for j in range(m)]
        h=[[-mp.diff(fun,point,tuple(int(i==j)+int(i==k) for i in range(m))) for k in range(m)] for j in range(m)]
        stress.append((model_id,p,y,theta,float(ll),np.array(grad,float),np.array(h,float)))

out=ROOT/'test/fixtures/inflation_probit_reference.dat'
with out.open('w') as f:
    f.write(f'{len(cases)} {len(stress)}\n')
    for mid,p,link,n,k,q,arrays in cases:
        f.write(f'{mid} {p} {link} {n} {k} {q}\n')
        for a in arrays:write(f,a)
    for mid,p,y,theta,ll,grad,h in stress:
        f.write(f'{mid} {p} {y}\n');write(f,theta);write(f,ll);write(f,grad);write(f,h)
print(f'{len(cases)} fitted reference datasets, {direct} direct statsmodels cross-checks, {len(stress)} high-precision cases')
