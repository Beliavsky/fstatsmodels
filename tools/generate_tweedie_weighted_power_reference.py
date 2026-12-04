#!/usr/bin/env python3
"""Reference weighted Tweedie Pearson roots and deviance-scale GLMs against statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(393)
warnings.filterwarnings('ignore', category=RuntimeWarning)


def equation(y, mu, fw, vw, df, p):
    iw = fw * vw
    logs = np.log(mu)
    active = (iw > 0) & (y != mu)
    lw = np.log(iw[active]) + 2*np.log(np.abs(y[active]-mu[active])) - p*logs[active]
    lsum = logsumexp(lw)
    w = np.exp(lw-lsum)
    avg = w @ logs[active]
    score = (df*avg - iw@logs)/fw.sum()
    deriv = -df/fw.sum()*(w@(logs[active]-avg)**2)
    return score, deriv, lsum-np.log(df)


def row(f, v):
    f.write(' '.join(f'{float(x):.17e}' for x in np.ravel(v))+'\n')


fixed = []
for i in range(64):
    n = 30+i%13
    k = 1+i%4
    fw = rng.integers(1, 4, n).astype(float) if i%4 == 0 else rng.uniform(.5, 2.5, n)
    if i%4 == 2: fw[:] = 1
    if i%4 == 3: fw[::5] = 0
    vw = rng.uniform(.65, 1.35, n) if i%4 != 1 else np.ones(n)
    if i%8 == 7: fw *= (k+.4)/fw.sum()
    z = rng.uniform(-1.6, 1.6, n)
    z -= (fw*vw)@z/(fw*vw).sum()
    if i%8 != 7: z += .15*np.sin(i)
    mu = np.exp(z)
    p0 = -.4 + .6*(i%9)
    y = mu + mu**(p0/2)*rng.uniform(.8,1.2,n)
    if i%3 == 0: y[::11] = mu[::11]
    design = np.column_stack([np.ones(n),rng.normal(size=(n,k-1))])
    model = sm.GLM(y,design,family=sm.families.Tweedie(),freq_weights=fw,var_weights=vw)
    df = model.df_resid
    a,b = -2.,7.
    def fun(p): return equation(y,mu,fw,vw,df,p)[0]
    assert fun(a)>0 and fun(b)<0, (i,fun(a),fun(b))
    p = brentq(fun,a,b,xtol=1e-13)
    py = model.estimate_tweedie_power(mu,low=a,high=b)
    np.testing.assert_allclose(p,py,atol=2e-10,rtol=0)
    score,deriv,ls = equation(y,mu,fw,vw,df,p)
    fixed.append((n,df,a,b,y,mu,fw,vw,[p,np.exp(ls),deriv,ls,fun(a),fun(b)]))


powers = [0,.5,1,1.25,1.5,1.75,2,2.5,3,4]
links = [sm.families.links.Log,sm.families.links.Identity,sm.families.links.InversePower,
         lambda: sm.families.links.Power(power=.5)]
ordinary = []
for i in range(40):
    p = powers[i//4]; lk = i%4
    n = 52; x = rng.uniform(-.8,.8,(n,2)); d = sm.add_constant(x)
    beta = np.array([.6,.15,-.12]) if lk==0 else np.array([1.25,.11,-.09])
    off = rng.uniform(-.04,.04,n)
    link = links[lk](); mu = link.inverse(d@beta+off)
    y = mu*np.exp(rng.normal(0,.23,n))
    fw = rng.uniform(.65,2.2,n); vw = rng.uniform(.7,1.4,n)
    if i%5==0: fw[::9]=0
    if p<1 and i%3==0: y[::13]=0
    eql = 1<p<2
    model = sm.GLM(y,d,family=sm.families.Tweedie(var_power=p,link=link,eql=eql),
                   offset=off,freq_weights=fw,var_weights=vw)
    fit = model.fit(scale='dev',maxiter=400,tol=1e-12)
    assert fit.converged and np.all(fit.fittedvalues>0), i
    np.testing.assert_allclose(fit.scale,fit.deviance/fit.df_resid,rtol=1e-12)
    # Evaluate the robust covariance on active rows, since 0.14.6 can divide by zero
    # in the Hessian of a fit with zero frequency weights.
    active=fw>0
    robust = sm.GLM(y[active],d[active],family=sm.families.Tweedie(var_power=p,link=link,eql=eql),
                    offset=off[active],freq_weights=fw[active],var_weights=vw[active]).fit(
                        scale='dev',cov_type='HC0',maxiter=400,tol=1e-12)
    ll=fit.llf if 1<=p<=2 else 0.
    ordinary.append((n,lk+1,p,eql,x,y,off,fw,vw,fit,robust.cov_params(),ll))


outer = []
for attempt in range(500):
    i=len(outer)
    if i==16: break
    n=120; x=rng.uniform(-1.3,1.3,(n,2)); d=sm.add_constant(x)
    a,b=[(0.,1.0),(1.01,1.99),(2.01,3.99),(0.,4.)][i%4]
    start=(a+b)/2; p0=a+.6*(b-a)
    fw=rng.integers(1,4,n).astype(float) if i%4==0 else rng.uniform(.75,2.5,n)
    if i%4==3: fw[::7]=0
    vw=rng.uniform(.8,1.2,n)
    off=rng.uniform(-.05,.05,n); expo=np.exp(rng.uniform(-.1,.1,n))
    lp=d@np.array([.5,.4,-.25])+off+np.log(expo)
    mu=np.exp(lp)
    # Moderate heteroskedasticity, strictly positive responses, so all candidate
    # powers including p >= 2 have a valid response domain.
    y=mu+.16*mu**(p0/2)*rng.normal(size=n)/np.sqrt(vw)
    if min(y)<=0: continue
    p=start; relax=.75 if i%2 else 1.
    scale='dev' if i%2 else 'X2'
    for it in range(100):
        model=sm.GLM(y,d,family=sm.families.Tweedie(var_power=p),offset=off.copy(),
                     exposure=expo.copy(),freq_weights=fw,var_weights=vw)
        fit=model.fit(scale=scale,maxiter=300,tol=1e-12)
        if not fit.converged: break
        try: phat=model.estimate_tweedie_power(fit.fittedvalues,low=a,high=b)
        except ValueError: break
        if abs(phat-p)<=1e-7*max(1,abs(p)):
            score,_,ls=equation(y,fit.fittedvalues,fw,vw,fit.df_resid,phat)
            assert abs(score)<1e-10
            outer.append((n,a,b,start,relax,scale,x,y,off,expo,fw,vw,p,phat,np.exp(ls),fit))
            break
        p+=relax*(phat-p)
assert len(outer)==16, len(outer)

out=ROOT/'test'/'fixtures'/'tweedie_weighted_power_reference.dat'
with out.open('w') as f:
    f.write(f'{len(fixed)} {len(ordinary)} {len(outer)}\n')
    for n,df,a,b,y,mu,fw,vw,ref in fixed:
        f.write(f'{n} {df:.17e} {a:.17e} {b:.17e}\n'); row(f,y); row(f,mu); row(f,fw); row(f,vw); row(f,ref)
    for n,lk,p,eql,x,y,off,fw,vw,fit,cov,ll in ordinary:
        f.write(f'{n} {lk} {p:.17e} {int(eql)}\n')
        for v in x: row(f,v)
        for v in [y,off,fw,vw,fit.params,fit.fittedvalues,fit.bse]: row(f,v)
        for c in fit.cov_params(): row(f,c)
        for c in cov: row(f,c)
        row(f,[fit.df_resid,fit.scale,fit.deviance,fit.pearson_chi2,ll])
    for n,a,b,start,relax,scale,x,y,off,expo,fw,vw,p,phat,pscale,fit in outer:
        f.write(f'{n} {a:.17e} {b:.17e} {start:.17e} {relax:.17e} {int(scale=="dev")}\n')
        for v in x: row(f,v)
        for v in [y,off,expo,fw,vw,fit.params,fit.fittedvalues]: row(f,v)
        for c in fit.cov_params(): row(f,c)
        row(f,[p,phat,pscale,fit.scale,fit.df_resid,fit.deviance])
print(f'PASS: {len(fixed)} upstream weighted roots, {len(ordinary)} deviance scale and HC0 fits, {len(outer)} alternating references')
