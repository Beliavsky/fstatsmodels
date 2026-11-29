#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Reference EL ANOVA using convex optimization in primal probability coordinates."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, brentq
from scipy.stats import chi2
from statsmodels.emplike.elanova import ANOVA

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(237)


def primal(samples, fixed=None):
    # q_i = n*w_i; each group has mass n_j in these coordinates.
    n = sum(map(len, samples)); k = len(samples)
    labels = np.repeat(np.arange(k), [len(s) for s in samples])
    x = np.concatenate(samples)
    scale = np.max(np.abs(x)); z = x/scale
    counts = np.bincount(labels)
    mass = np.equal.outer(np.arange(k), labels).astype(float)
    moments = mass*z/counts[:,None]
    if fixed is None:
        a = np.vstack([mass, moments[1:]-moments[0]])
        b = np.r_[counts, np.zeros(k-1)]
    else:
        a = np.vstack([mass,moments]); b = np.r_[counts,np.full(k,fixed/scale)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        opt = minimize(lambda q: -np.log(q).sum(), np.ones(n), jac=lambda q: -1/q,
                       constraints={'type':'eq','fun':lambda q:a@q-b,'jac':lambda q:a},
                       bounds=[(1e-12,None)]*n, method='SLSQP',
                       options={'ftol':1e-12,'maxiter':1000})
    q = opt.x
    lag = np.linalg.lstsq(a.T,1/q,rcond=None)[0]
    def kkt(v):
        t=v[:n]; l=v[n:]
        return np.r_[-1/t+a.T@l,a@t-b]
    def jac(v):
        return np.block([[np.diag(1/v[:n]**2),a.T],[a,np.zeros((len(b),len(b)))]])
    r=root(kkt,np.r_[q,lag],jac=jac,tol=1e-11)
    q=r.x[:n]
    assert np.min(q)>0 and np.max(np.abs(kkt(r.x)))<2e-8, (opt.message,r.message)
    m=float((moments@q)[0]*scale) if fixed is None else fixed
    return m, q/n


def binary(samples, fixed=None):
    # Closed form probabilities for groups having exactly two support values.
    lo=np.array([min(s) for s in samples]); hi=np.array([max(s) for s in samples])
    nl=np.array([sum(s==min(s)) for s in samples]); nh=np.array([sum(s==max(s)) for s in samples])
    if fixed is None:
        a=max(lo); b=min(hi)
        # Solve in a fractional coordinate for narrow intersections.
        def score(t):
            m=a+(b-a)*t
            return np.sum(nh/(m-lo)-nl/(hi-m))
        m=a+(b-a)*brentq(score,1e-6,1-1e-6,xtol=1e-14)
    else:
        m=fixed
    n=sum(map(len,samples)); weights=[]
    for j,s in enumerate(samples):
        t=(m-lo[j])/(hi[j]-lo[j]); frac=len(s)/n
        weights.extend(np.where(s==lo[j],frac*(1-t)/nl[j],frac*t/nh[j]))
    return m,np.array(weights)


def main():
    cases=[]; direct=0; maxdiff=0.; total=0
    for i in range(40):
        k=2+i%6; samples=[]
        for j in range(k):
            n=int(RNG.integers(5,17)); s=RNG.normal(RNG.uniform(-.7,.7),RNG.uniform(.45,1.6),n-2)
            s=np.r_[s,-RNG.uniform(1.2,3),RNG.uniform(1.2,3)]
            if i%5==0: s=np.round(s,1)
            samples.append(s)
        m,w=primal(samples)
        fixed=m+RNG.uniform(-.4,.4)
        for mode in (0,1):
            mm,ww=(m,w) if mode==0 else primal(samples,fixed)
            cases.append((samples,mode,mm,ww))
            n=sum(map(len,samples)); lr=-2*np.log(n*ww).sum(); df=k-1
            # Re-evaluate upstream at its fitted mean for meaningful weights.
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                try:
                    obj=ANOVA(samples)
                    if mode==0:
                        start=np.clip(np.mean([s.mean() for s in samples]),max(min(s) for s in samples)+.1,
                                      min(max(s) for s in samples)-.1)
                        py=obj.compute_ANOVA(mu_start=start)
                        pw=obj.compute_ANOVA(mu=py[2],return_weights=1)[3]
                    else:
                        py=obj.compute_ANOVA(mu=mm,return_weights=1); pw=py[3]
                    err=max(abs(py[0]-lr)/max(1,abs(lr)),abs(py[2]-mm)/max(1,abs(mm)),
                            abs(py[1]-chi2.sf(lr,df)),np.max(abs(pw-ww)))
                    if np.isfinite(err) and err<2e-6:
                        direct+=1; maxdiff=max(maxdiff,err)
                except (ValueError, np.linalg.LinAlgError, OverflowError, FloatingPointError):
                    pass
            total+=1
    for samples in [
        [np.array([-1.,1.]),np.array([-1.,1.])],
        [np.array([-3.,-3.,1.]),np.array([-1.,4.,4.,4.]),np.array([-2.,2.])],
        [np.array([-1.,-1.,1e-6]),np.array([0.,1.,1.])],
        [np.repeat([-2.,1.],[60,2]),np.repeat([-1.,2.],[2,70])],
    ]:
        m,w=binary(samples); cases.append((samples,0,m,w))
        a=max(min(s) for s in samples); b=min(max(s) for s in samples)
        m,w=binary(samples,a+.37*(b-a)); cases.append((samples,1,m,w))
    path=ROOT/'test/fixtures/emplike_anova_reference.dat'
    with path.open('w') as f:
        print(len(cases),file=f)
        for samples,mode,m,w in cases:
            k=len(samples); x=np.concatenate(samples); n=len(x); df=k-1+mode
            labels=np.repeat(np.arange(k)*13-17,[len(s) for s in samples]); lr=-2*np.log(n*w).sum(); lr=max(lr,0.)
            perm=RNG.permutation(n)
            print(mode,n,k,df,format(m,'.17g'),format(lr,'.17g'),format(chi2.sf(lr,df),'.17g'),file=f)
            for i in perm: print(labels[i],format(x[i],'.17g'),format(w[i],'.17g'),file=f)
    print(f'{len(cases)} cases; {direct}/{total} direct statsmodels comparisons; max scaled difference {maxdiff:.6g}')

if __name__=='__main__': main()
