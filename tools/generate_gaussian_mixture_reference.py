#!/usr/bin/env python3
"""Generate fixed-initialization Gaussian mixture benchmarks using scikit-learn.

An independent NumPy/SciPy EM implementation checks the reference and records
initial and final log likelihoods. Component order is preserved by supplying
identical initial parameters. Observations are rows throughout.
"""
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from scipy.stats import multivariate_normal
from sklearn.mixture import GaussianMixture

ROOT = Path(__file__).resolve().parents[1]
MODES = ['full', 'diag', 'tied', 'spherical']

def structure(c, mode, w):
    c = c.copy()
    if mode == 'tied':
        c[:] = np.einsum('k,kij->ij', w, c)
    if mode in ('diag', 'spherical'):
        for i, mat in enumerate(c):
            c[i] = np.diag(np.diag(mat)) if mode == 'diag' else np.eye(mat.shape[0])*np.trace(mat)/mat.shape[0]
    return c

def estep(x, w, mu, c):
    lp = np.column_stack([np.log(wi)+multivariate_normal.logpdf(x, mi, ci) for wi, mi, ci in zip(w,mu,c)])
    score = logsumexp(lp, axis=1)
    return np.exp(lp-score[:,None]), score

def independent_em(x,w,mu,c,mode,reg,limit,tol):
    r, lp = estep(x,w,mu,c)
    hist = [lp.sum()]
    for _ in range(limit):
        mass = r.sum(axis=0)
        w = mass/len(x)
        mu = r.T@x/mass[:,None]
        c = np.array([((x-m).T*ri)@(x-m)/ni for m,ri,ni in zip(mu,r.T,mass)])
        c = structure(c,mode,w)+reg*np.eye(x.shape[1])
        r,lp=estep(x,w,mu,c)
        hist.append(lp.sum())
        if abs(hist[-1]-hist[-2])/len(x)<=tol:
            break
    return w,mu,c,r,lp,np.array(hist)

def precision(c,mode):
    if mode=='full': return np.linalg.inv(c)
    if mode=='tied': return np.linalg.inv(c[0])
    if mode=='diag': return 1/np.diagonal(c,axis1=1,axis2=2)
    return 1/c[:,0,0]

def cov_full(c,mode,p,k):
    if mode=='full': return c
    if mode=='tied': return np.repeat(c[None,:,:],k,axis=0)
    if mode=='diag': return np.array([np.diag(row) for row in c])
    return c[:,None,None]*np.eye(p)

def write(f,x):
    a=np.asarray(x)
    f.write(' '.join(f'{v:.17e}' for v in a.ravel())+'\n')

def main():
    rng=np.random.default_rng(78036)
    cases=[]
    worst=0.
    for p,k in [(1,1),(1,2),(2,2),(2,3),(4,2),(4,3)]:
        for rep in range(3):
            n=95+10*rep+20*k
            true_mu=rng.normal(size=(k,p))*.6
            true_mu[:,0]+=np.arange(k)*5.0
            mat=rng.normal(size=(k,p,p))*.35
            true_c=mat@mat.transpose(0,2,1)+np.eye(p)*(.45+.15*rep)
            labels=rng.choice(k,n,p=np.arange(1,k+1)/sum(range(1,k+1)))
            x=np.array([rng.multivariate_normal(true_mu[j],true_c[j]) for j in labels])
            x+=np.arange(p)*.7
            q=rng.normal(size=(7,p))*2+true_mu.mean(axis=0)+np.arange(p)*.7
            w0=np.ones(k)/k
            m0=true_mu+np.arange(p)*.7+rng.normal(scale=.20,size=(k,p))
            for mode in MODES:
                c0=structure(true_c,mode,w0)+.1*np.eye(p)
                reg=[0.,1e-5,.02][rep]
                tol=1e-10
                limit=500
                w,mu,c,r,lp,h=independent_em(x,w0,m0,c0,mode,reg,limit,tol)
                g=GaussianMixture(n_components=k,covariance_type=mode,weights_init=w0,means_init=m0,
                                  precisions_init=precision(c0,mode),reg_covar=reg,n_init=1,
                                  max_iter=limit+1,tol=tol,random_state=1).fit(x)
                # sklearn stops after an E/M pair based on the previous E-step objective,
                # thus may do one additional update. Compare to its converged estimates.
                assert g.converged_, (p,k,rep,mode)
                gc=cov_full(g.covariances_,mode,p,k)
                err=max(np.max(abs(g.weights_-w)),np.max(abs(g.means_-mu)/(1+abs(mu))),
                        np.max(abs(gc-c)/(1+abs(c))),np.max(abs(g.score_samples(x)-lp)/(1+abs(lp))))
                worst=max(worst,err)
                assert err<3e-5,(p,k,rep,mode,err)
                qr,ql=estep(q,w,mu,c)
                nparams=g._n_parameters()
                aic=2*nparams-2*lp.sum();bic=nparams*np.log(n)-2*lp.sum()
                assert abs(g.aic(x)-aic)<1e-4 and abs(g.bic(x)-bic)<1e-4
                cases.append((n,p,k,MODES.index(mode)+1,reg,tol,limit,nparams,x,w0,m0,c0,q,w,mu,c,r,lp,qr,ql,h,aic,bic))
    path=ROOT/'test'/'fixtures'/'gaussian_mixture_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for n,p,k,mode,reg,tol,limit,npar,x,w0,m0,c0,q,w,mu,c,r,lp,qr,ql,h,aic,bic in cases:
            f.write(f'{n} {p} {k} {mode} {reg:.17e} {tol:.17e} {limit} {npar} {len(h)} {len(q)}\n')
            for v in (x,w0,m0,c0,q,w,mu,c,r,lp,qr,ql,h,[aic,bic]):write(f,v)
    print(f'{len(cases)} reference fits; maximum scaled sklearn discrepancy {worst:.6g}; {path.stat().st_size} bytes')

if __name__=='__main__': main()
