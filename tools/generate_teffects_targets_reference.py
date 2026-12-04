#!/usr/bin/env python3
"""Full stacked GMM reference for 0.16 target populations and score clipping.

Outcome regressions use NumPy weighted least squares, selection uses statsmodels
Logit, and the full moment Jacobian uses complex-step differentiation. The
clipping mask is held on its local differentiable branch. No Fortran formulas
for the covariance are used. References: upstream PR #10233 and the current
TreatmentEffect ps_bounds API.
"""
from pathlib import Path
import numpy as np
from scipy.stats import norm
from scipy.special import expit, ndtr
from statsmodels.api import Logit

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'test/fixtures/teffects_targets_reference.dat'
METHODS = ['ipw', 'ra', 'aipw', 'aipw_wls', 'ipw_ra']


def reference(y, x, z, t, raw, gamma, method, group, bounds, selection_link="logit"):
    n, k = x.shape
    fitted = gamma is not None and method != 'ra'
    models = method != 'ipw'
    p = np.clip(raw, *bounds)
    target = np.ones(n) if group == -1 else (t == group).astype(float)
    g = (1-t, t)

    def weights(p):
        a = 1 if group == -1 else (p if group == 1 else 1-p)
        return (a*g[0]/(1-p), a*g[1]/p)

    def ow(p):
        if method == 'ipw_ra':
            return weights(p)
        if method == 'aipw_wls':
            return (g[0]*p/(1-p)**2, g[1]*(1-p)/p**2)
        return g

    pars = []
    if models:
        for h, w in enumerate(ow(p)):
            ix = t == h
            sw = np.sqrt(w[ix])
            pars.append(np.linalg.lstsq(x[ix]*sw[:,None], y[ix]*sw, rcond=None)[0])
        f = [x@b for b in pars]
    if method == 'ipw':
        mu = [np.average(y, weights=w) for w in weights(p)]
    elif method in ('ra', 'ipw_ra'):
        mu = [np.average(v, weights=target) for v in f]
    else:
        mu = [np.sum(target*v+w*(y-v))/target.sum() for w,v in zip(weights(p),f)]

    def moments(theta):
        if fitted:
            eta = z@theta[2+2*k*models:]
            uncut = ndtr(eta) if selection_link == "probit" else 1/(1+np.exp(-eta))
            pc = np.where(uncut.real < bounds[0], bounds[0],
                          np.where(uncut.real > bounds[1], bounds[1], uncut))
        else:
            pc = p
        if models:
            f = [x@theta[2:2+k], x@theta[2+k:2+2*k]]
            score = [x*(w*(y-v))[:,None] for w,v in zip(ow(pc),f)]
        else:
            score = []
        if method == 'ipw':
            mm = [w*(y-theta[h]) for h,w in enumerate(weights(pc))]
        elif method in ('ra','ipw_ra'):
            mm = [target*(v-theta[h]) for h,v in enumerate(f)]
        else:
            mm = [target*(v-theta[h])+w*(y-v) for h,(w,v) in enumerate(zip(weights(pc),f))]
        if fitted:
            if selection_link == "probit":
                sign = 2*t-1
                score.append(z*(sign*np.exp(-eta**2/2)/np.sqrt(2*np.pi)/ndtr(sign*eta))[:,None])
            else:
                score.append(z*(t-uncut)[:,None])
        return np.column_stack(mm+score)

    theta = np.concatenate([mu,*pars,*([gamma] if fitted else [])])
    m = moments(theta)
    assert np.max(abs(m.mean(0))) < 1e-8*max(1,np.max(abs(y)))
    jac = np.empty((theta.size,theta.size))
    for j in range(theta.size):
        tc = theta.astype(complex); tc[j] += 1e-25j
        jac[:,j] = moments(tc).mean(0).imag/1e-25
    influence = np.linalg.solve(jac,-m.T).T
    influence -= influence.mean(0)
    v = np.column_stack((influence[:,1]-influence[:,0], influence[:,:2]))
    cov = v.T@v/n**2
    effect = np.array([mu[1]-mu[0],*mu])
    sd = np.sqrt(np.diag(cov)); zz = effect/sd
    ci = effect[:,None]+sd[:,None]*norm.ppf([.025,.975])
    return effect,cov,sd,zz,2*norm.sf(abs(zz)),ci


def line(f,a):
    f.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel())+'\n')


def main():
    rng = np.random.default_rng(3652026)
    ncases = 36
    count_clip = 0
    with DEST.open('w') as f:
        f.write(f'{ncases}\n')
        for i in range(ncases):
            n=110+23*(i%6); k=1+i%4; q=2+i%4
            x=np.column_stack([np.ones(n),rng.normal(size=(n,k-1))])
            z=np.column_stack([np.ones(n),rng.normal(size=(n,q-1))])
            for j in range(1,min(k,q)): z[:,j]=x[:,j]
            gamma=rng.normal(scale=.5,size=q); gamma[0]=-.6+.3*(i%5)
            gamma[1]=.5+.6*(i%5)
            known=expit(z@gamma)
            t=rng.binomial(1,known)
            y=x@rng.normal(size=k)+t*(1+x@rng.normal(scale=.7,size=k))
            y+=rng.normal(size=n)*(.5+known+t*.3)
            if i>=30: y*=10.**(i-32)
            logit=Logit(t,z).fit(disp=False)
            prob=logit.predict()
            bounds=(.08+.04*(i%4),.73+.05*(i%5))
            f.write(f'{n} {k} {q}\n'); line(f,bounds)
            for j in range(n): line(f,[y[j],t[j],*x[j],*z[j],known[j],prob[j]])
            for fitted in (False,True):
                raw=prob if fitted else known
                for clip in (False,True):
                    b=bounds if clip else (0.,1.)
                    count_clip+=int(np.any((raw<b[0])|(raw>b[1])))
                    for m in METHODS:
                        for grp in (-1,0,1):
                            for a in reference(y,x,z,t,raw,logit.params if fitted else None,m,grp,b):
                                line(f,a)
    print(f'{ncases} datasets, {ncases*4*15} configurations; {count_clip} datasets/modes with active clipping')

if __name__=='__main__': main()
