#!/usr/bin/env python3
"""Generate ZINB-P references using statsmodels, SciPy and high-precision mpmath."""
from pathlib import Path
import warnings
import numpy as np
from scipy import optimize, stats, special
from statsmodels.discrete.count_model import ZeroInflatedNegativeBinomialP
import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test/fixtures/zinbp_reference.dat'
rng=np.random.default_rng(2472026)

def jacobian(fun,x):
    mat=np.empty((len(x),len(x)))
    for j in range(len(x)):
        h=2e-4*max(1,abs(x[j]));e=np.zeros_like(x);e[j]=h
        mat[:,j]=(fun(x-2*e)-8*fun(x-e)+8*fun(x+e)-fun(x+2*e))/(12*h)
    return (mat+mat.T)/2

def write(f,a):
    a=np.asarray(a).ravel()
    for j in range(0,len(a),8):
        f.write(' '.join(f'{v:.17e}' for v in a[j:j+8])+'\n')

cases=[];direct=0
for power in (1,2):
    count=0
    for attempt in range(60):
        if count==16:break
        n=500+30*(count%5);k=2+(count%2);q=1+(count//2%2)
        x=np.column_stack((np.ones(n),rng.normal(size=(n,k-1))))
        z=np.column_stack((np.ones(n),rng.normal(size=(n,q-1))))
        off=rng.uniform(-.35,.35,n) if count%3!=0 else np.zeros(n)
        expo=np.exp(rng.uniform(-.4,.4,n)) if count%3!=1 else np.ones(n)
        beta=np.array([1.25+0.10*(count%4),.45,-.25])[:k]
        gamma=np.array([-.45+.10*(count%3),.65])[:q]
        alpha=(.65+.20*(count%5)) if power==1 else (.30+.09*(count%5))
        mu=np.exp(x@beta+off+np.log(expo));pi=special.expit(z@gamma)
        shape=mu**(2-power)/alpha
        y=rng.negative_binomial(shape,shape/(shape+mu));y[rng.random(n)<pi]=0
        model=ZeroInflatedNegativeBinomialP(y,x,exog_infl=z,offset=off,exposure=expo,p=power)
        initial=np.r_[gamma,beta,alpha]
        def transform(t):return np.r_[t[:-1],np.exp(t[-1])]
        def g(t):
            a=transform(t);s=model.score(a);s[-1]*=a[-1];return s/n
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            opt=optimize.minimize(lambda t:-model.loglike(transform(t))/n,np.r_[initial[:-1],np.log(alpha)],jac=lambda t:-g(t),method='BFGS',options={'gtol':1e-10,'maxiter':300})
            refined=optimize.root(g,opt.x,tol=1e-10)
            params=transform(refined.x)
            if not np.all(np.isfinite(params)) or np.max(np.abs(g(refined.x)))>1e-8 or not (.08<params[-1]<4) or abs(params[0])>2.5:continue
            info=-jacobian(model.score,params)
            if np.min(np.linalg.eigvalsh(info))<.5:continue
            cov=np.linalg.inv(info);ll=model.loglike(params);sobs=model.score_obs(params)
            result=model.fit(start_params=initial,method='bfgs',maxiter=500,gtol=1e-8,disp=0)
            if np.max(np.abs(result.params-params)/(1+np.abs(params)))>2e-5:continue
            direct+=1
        mu=np.exp(x@params[q:q+k]+off+np.log(expo));pi=special.expit(z@params[:q]);a=params[-1];r=mu**(2-power)/a
        pmf=(1-pi[:,None])*stats.nbinom.pmf(np.arange(7),r[:,None],(r/(r+mu))[:,None]);pmf[:,0]+=pi
        cdf=pi+(1-pi)*stats.nbinom.cdf(y,r,r/(r+mu));mean=(1-pi)*mu;var=(1-pi)*(mu+a*mu**power+pi*mu**2)
        np.testing.assert_allclose(model.predict(params,which='mean'),mean,rtol=1e-12)
        np.testing.assert_allclose(model.predict(params,which='prob-zero'),pmf[:,0],rtol=1e-11)
        trial=params.copy();trial[:-1]+=rng.uniform(-.2,.2,len(params)-1);trial[-1]*=1.23
        llobs=model.loglikeobs(trial);sref=model.score_obs(trial);href=-jacobian(model.score,trial)
        # Independent score/information-based HC0 covariance at optimum.
        hc0=cov@sobs.T@sobs@cov
        groups=np.arange(n)%17;group_s=np.array([sobs[groups==i].sum(axis=0) for i in range(17)])
        cluster=cov@group_s.T@group_s@cov
        cases.append((power,n,k,q,[y,x,z,off,expo,params,cov,ll,mu,pi,mean,var,pmf,cdf,trial,llobs,sref,href,hc0,cluster]))
        count+=1
    assert count==16,(power,count)
# Scalar high-precision likelihood derivatives at both zero and positive counts.
mp.mp.dps=80
stress=[]
for p in (1,2):
    for y,mu,alpha,gate in [(0,0.01,.4,-1.7),(0,15.,.001,3.),(1,1e-6,.8,-4.),(800,1200.,.06,.1),
                            (200000000,1.9e8,.1,-2.),(1000000,8e5,1e-5,1.3),(0,1e-6,1e-5,6.),(5,3.,1e-5,-.7)]:
        theta=[float(gate),float(np.log(mu)),float(alpha)];v=list(map(mp.mpf,theta))
        def fun(g,b,a):
            mu=mp.exp(b);r=mu**(2-p)/a
            l=mp.loggamma(y+r)-mp.loggamma(r)-mp.loggamma(y+1)+r*mp.log(r/(r+mu))+y*mp.log(mu/(r+mu))
            pi=1/(1+mp.exp(-g))
            return mp.log(pi+(1-pi)*mp.exp(l)) if y==0 else mp.log(1-pi)+l
        ll=fun(*v);grad=[mp.diff(fun,v,tuple(int(i==j) for i in range(3))) for j in range(3)]
        h=[[-mp.diff(fun,v,tuple(int(i==j)+int(i==k) for i in range(3))) for k in range(3)] for j in range(3)]
        stress.append((p,y,theta,float(ll),np.array(grad,float),np.array(h,float)))
with OUT.open('w') as f:
    f.write(f'{len(cases)} {len(stress)}\n')
    for power,n,k,q,arr in cases:
        f.write(f'{power} {n} {k} {q}\n')
        for a in arr:write(f,a)
    for p,y,theta,ll,g,h in stress:
        f.write(f'{p} {y}\n');write(f,theta);write(f,ll);write(f,g);write(f,h)
print(f'{len(cases)} fitted reference datasets ({direct} direct statsmodels fits), {len(stress)} high-precision cases')
