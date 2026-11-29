#!/usr/bin/env python3
"""Reference ordered effects using independent SciPy probability derivatives.
Compare model probabilities against statsmodels OrderedModel; use complex-step
parameter differentiation for delta-method inference. No upstream code copied.
"""
from pathlib import Path
from io import StringIO
import itertools
import numpy as np
from scipy.special import ndtr
from scipy.stats import norm
from statsmodels.miscmodels.ordinal_model import OrderedModel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/ordered_marginal_effects_reference.dat'
rng = np.random.default_rng(2542026)

def probabilities(theta, x, link):
    k = x.shape[1]
    b = theta[:k]
    cuts = theta[k] + np.r_[0., np.cumsum(np.exp(theta[k+1:]))]
    z = cuts[None, :] - x @ b[:, None]
    if link == 'logit':
        cdf = 1/(1+np.exp(-z))
        density = cdf*(1-cdf)
    else:
        cdf = ndtr(z)
        density = np.exp(-z*z/2)/np.sqrt(2*np.pi)
    p = np.diff(np.column_stack((np.zeros(len(x)),cdf,np.ones(len(x)))),axis=1)
    d = -np.diff(np.column_stack((np.zeros(len(x)),density,np.zeros(len(x)))),axis=1)
    return p,d

def effects(theta, x, link, method, kinds):
    p,d = probabilities(theta,x,link)
    k=x.shape[1]
    e = d[:,None,:]*theta[None,:k,None]
    if method[:2]=='ey': e=e/p[:,None,:]
    if method[2:]=='ex': e=e*x[:,:,None]
    for h,kind in enumerate(kinds):
        if kind==0: continue
        x0=x.copy(); x1=x.copy()
        if kind==1:
            x0[:,h]=0; x1[:,h]=1; step=1.
        else:
            x0[:,h]-=1; x1[:,h]+=1; step=.5
        p0=probabilities(theta,x0,link)[0]; p1=probabilities(theta,x1,link)[0]
        if method[:2]=='ey': p0=np.log(p0); p1=np.log(p1)
        e[:,h,:]=step*(p1-p0)
    return e

def write_arr(f,a):
    f.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel(order='F'))+'\n')

# 20 continuous cases, 18 discrete cases and 4 custom evaluation cases per model.
standard=[(at,method,False,False,False) for at,method in itertools.product(
    ('overall','mean','median','zero','all'),('dydx','eydx','dyex','eyex'))]
standard += [(at,method,d,c,False) for at,method,(d,c) in itertools.product(
    ('overall','mean','all'),('dydx','eydx'),((True,False),(False,True),(True,True)))]
standard += [('overall','eydx',True,True,True),('mean','dydx',True,False,True),
             ('all','eyex',False,False,True),('median','dyex',False,False,True)]
nd=8; cases=0; probchecks=0
with StringIO() as f:
    f.write(f'{nd}\n')
    for idx in range(nd):
        link=('logit','probit')[idx%2]; n=120+idx*9; j=3+idx%3; k=3
        x=np.column_stack((rng.uniform(-1.5,1.5,n),rng.binomial(1,.4,n),rng.integers(0,4,n))).astype(float)
        latent=x @ np.array([.55,-.6,.24])+ (rng.logistic(size=n) if link=='logit' else rng.normal(size=n))
        y=np.digitize(latent,np.linspace(-1.1,1.3,j-1)); assert min(np.bincount(y))>=2
        model=OrderedModel(y,x,distr=link)
        # Numerical likelihood gradients cannot reliably attain 1e-9 on all
        # supported SciPy/statsmodels versions. Keep the convergence check.
        fit=model.fit(method='bfgs',disp=False,gtol=1e-7,maxiter=2000)
        assert fit.mle_retvals['converged'], fit.mle_retvals
        theta=np.asarray(fit.params); cov=np.asarray(fit.cov_params())
        assert np.all(np.linalg.eigvalsh(cov)>0)
        np.testing.assert_allclose(probabilities(theta,x,link)[0],model.predict(theta,x),rtol=1e-11,atol=1e-14)
        probchecks+=1
        f.write(f'{n} {k} {j} {len(standard)} {link}\n'); f.write(" ".join(map(str,y))+"\n"); write_arr(f,x); write_arr(f,theta); write_arr(f,cov)
        for case,(at,method,dummy,count,custom) in enumerate(standard):
            design=x.copy() if not custom else x[[1,5,10,20,22,37]].copy()
            kinds=np.array([0,int(dummy),2*int(count)])
            if at=='mean': ev=design.mean(axis=0,keepdims=True)
            elif at=='median': ev=np.median(design,axis=0,keepdims=True)
            elif at=='zero': ev=np.zeros((1,k))
            else: ev=design
            alpha=.1 if case%2 else .05
            f.write(f'{at} {method} {int(dummy)} {int(count)} {len(design) if custom else 0} {len(ev)} {alpha}\n')
            if custom: write_arr(f,design)
            np.testing.assert_allclose(probabilities(theta,ev,link)[0],model.predict(theta,ev),rtol=1e-10,atol=1e-14)
            probchecks+=1
            eff=effects(theta,ev,link,method,kinds)
            if at=='all': write_arr(f,eff)
            else:
                avg=eff.mean(axis=0); jac=[]
                for a in range(len(theta)):
                    trial=theta.astype(complex); trial[a]+=1e-25j
                    jac.append(effects(trial,ev,link,method,kinds).mean(axis=0).ravel(order='F').imag/1e-25)
                jac=np.column_stack(jac); cv=jac@cov@jac.T
                se=np.sqrt(np.maximum(0,np.diag(cv))).reshape((k,j),order='F')
                z=np.divide(avg,se,out=np.zeros_like(avg),where=se>0)
                crit=norm.isf(alpha/2)
                for arr in (avg,jac,cv,se,z,2*norm.sf(abs(z)),avg-crit*se,avg+crit*se):write_arr(f,arr)
            cases+=1
    # Publish only a complete fixture; a failed fit must not truncate the old one.
    temporary = OUT.with_suffix('.dat.tmp')
    temporary.write_text(f.getvalue(), encoding='utf-8')
    temporary.replace(OUT)
print(f'Generated {cases} cases from {nd} fitted models; {probchecks} probability comparisons with OrderedModel')
