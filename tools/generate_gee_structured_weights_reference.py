#!/usr/bin/env python3
"""Independent dense reference for symmetric precision weighted structured GEE."""
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.optimize import root
import statsmodels.api as sm
import warnings

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(271)
FLOOR = 0.18
LAG = 2


def reference(y, x, groups, time, nested, w, off, family, spec):
    n, p = x.shape
    clusters = [np.flatnonzero(groups == g) for g in np.unique(groups)]
    rt = np.sqrt(w)
    occasion = np.unique(time)
    tmap = np.searchsorted(occasion, time)
    q = len(occasion)
    def mean(beta):
        eta = x @ beta + off
        mu = (eta, expit(eta), np.exp(eta))[family]
        var = (np.ones(n), mu*(1-mu), mu)[family]
        z = (y-mu)/np.sqrt(var)
        d = x*np.sqrt(var)[:,None]
        phi = np.dot(w,z*z)/sum(w)*n/(n-p)
        return mu,z,d,phi
    def shrink(raw, min_eig):
        return min(1., (1-FLOOR)/(1-min_eig)) if min_eig < FLOOR else 1.
    def corr(beta):
        _, z, _, phi = mean(beta)
        if spec == 0:
            v=[]; lag=[]
            for c in clusters:
                if len(c)<2: continue
                a=rt[c[1:]]*rt[c[:-1]]
                lag.append(np.dot(a,z[c[1:]]*z[c[:-1]])/sum(a))
                v.append(np.average(z[c]**2,weights=w[c]))
            return np.array([np.clip(sum(lag)/sum(v),-.98,.98)])
        if spec == 1:
            products=[[],[],[]]; masses=[[],[],[]]
            for c in clusters:
                for i, a in enumerate(c):
                    for b in c[:i]:
                        level=0
                        for j in range(2):
                            if nested[a,j]!=nested[b,j]: break
                            level+=1
                        wt=rt[a]*rt[b]
                        products[level].append(wt*z[a]*z[b]);masses[level].append(wt)
            prev=0.; comps=np.zeros(3)
            for j in range(3):
                if not masses[j]: continue
                cur=sum(products[j])/sum(masses[j]);comps[j]=cur-prev;prev=cur
            comps=np.maximum(comps,0)/phi
            return comps*min(1.,(1-FLOOR)/max(sum(comps),1e-300))
        if spec == 2:
            numer=np.zeros((q,q)); mass=numer.copy(); count=np.zeros((q,q),int)
            for c in clusters:
                inds=np.ix_(tmap[c],tmap[c])
                numer[inds]+=np.outer(rt[c]*z[c],rt[c]*z[c])
                mass[inds]+=np.outer(rt[c],rt[c]);count[inds]+=1
            den=np.where(count>p,count-p,count)
            C=np.divide(numer,mass,out=np.zeros_like(numer),where=mass>0)*np.divide(count,den,out=np.zeros_like(numer),where=den>0)
            sd=np.sqrt(C.diagonal()); R=C/np.outer(sd,sd);np.fill_diagonal(R,1.)
            a=shrink(R,np.linalg.eigvalsh(R)[0]);return (np.eye(q)+a*(R-np.eye(q))).ravel()
        vals=[[] for _ in range(LAG+1)]
        for c in clusters:
            t=np.arange(len(c)) if spec==4 else time[c]
            for k in range(LAG+1):
                ii,jj=np.where(t[:,None]-t[None,:]==k)
                if len(ii):
                    a,b=c[ii],c[jj]; wt=rt[a]*rt[b]
                    vals[k].append(np.average(z[a]*z[b],weights=wt))
        den=np.mean(vals[0]) if spec==4 else np.average(z*z,weights=w)
        r=np.array([1.]+[np.mean(vals[k])/den if vals[k] else 0. for k in range(1,LAG+1)])
        low=1.
        for c in clusters:
            t=np.arange(len(c)) if spec==4 else time[c];d=np.abs(t[:,None]-t[None,:]);R=np.where(d<=LAG,r[np.minimum(d,LAG)],0.)
            low=min(low,np.linalg.eigvalsh(R)[0])
        r[1:]*=shrink(r,low);return r
    def matrices(beta,r):
        mu,z,d,phi=mean(beta); B=[]; S=[]
        for c in clusters:
            m=len(c)
            if spec==0: R=r[0]**np.abs(np.arange(m)[:,None]-np.arange(m)[None,:])
            elif spec==1:
                R=np.eye(m)*(1-sum(r))+r[0]
                same=np.ones((m,m),bool)
                for k in range(2):
                    same &= nested[c,k,None]==nested[c,k][None,:]; R+=r[k+1]*same
            elif spec==2: R=r.reshape(q,q)[np.ix_(tmap[c],tmap[c])]
            else:
                t=np.arange(m) if spec==4 else time[c]; l=np.abs(t[:,None]-t[None,:]); R=np.where(l<=LAG,r[np.minimum(l,LAG)],0.)
            D=d[c]*rt[c,None]; Z=z[c]*rt[c]
            B.append(D.T@np.linalg.solve(R,D));S.append(D.T@np.linalg.solve(R,Z))
        return mu,np.array(B),np.array(S),phi
    # Solve the mean score with independence, then solve the complete profiled
    # score (dependence evaluated at each trial coefficient). No Fortran solver used.
    def initial(b):
        _,z,d,_=mean(b);return d.T@(w*z)
    b0=root(initial,np.zeros(p),tol=1e-11).x
    assert np.linalg.norm(initial(b0))<1e-7
    def score(b): return matrices(b,corr(b))[2].sum(axis=0)
    sol=root(score,b0,tol=1e-11); b=sol.x
    if np.linalg.norm(score(b))>1e-7: raise RuntimeError('profile score root')
    r=corr(b);mu,B,S,phi=matrices(b,r);bt=B.sum(axis=0);ib=np.linalg.inv(bt)
    rob=ib@S.T@S@ib; scale=phi if family==0 else 1.;naive=scale*ib
    delta=np.array([np.linalg.solve(bt-bg,sg) for bg,sg in zip(B,S)])
    return b,mu,r,scale,rob,naive,delta.T@delta

cases=[]; upstream=0
for family in range(3):
    for spec in range(5):
        for rep in range(3):
            # Missing visits and variable cluster sizes. For AR1 and grid mode,
            # the actual input order is the temporal order.
            times=[np.sort(rng.choice(8,rng.integers(5,9),replace=False)) for _ in range(26)]
            sizes=[len(t) for t in times]; n=sum(sizes)
            groups=np.repeat(np.arange(len(sizes))*17-25,sizes);time=np.concatenate(times)
            nested=np.column_stack([time//4,time//2])
            x=np.column_stack([np.ones(n),rng.normal(size=(n,2))]);off=rng.normal(0,.12,n)
            eta=x@np.array([.35,.45,-.28])+off+np.repeat(rng.normal(0,.35,len(sizes)),sizes)
            y=(lambda:eta+rng.normal(0,.8,n),lambda:rng.binomial(1,expit(eta)),lambda:rng.poisson(np.exp(eta)))[family]().astype(float)
            w=np.repeat(np.exp(rng.uniform(-.6,.6,len(sizes))),sizes) if rep==2 else np.exp(rng.uniform(-.6,.6,n))
            if rep==0:w[:]=1.
            # Interleave groups while preserving within-group row order.
            perm=np.lexsort((rng.random(n),time)) if spec in (0,4) else rng.permutation(n)
            y,x,groups,time,nested,w,off=(a[perm] for a in (y,x,groups,time,nested,w,off))
            ref=reference(y,x,groups,time,nested,w,off,family,spec)
            b,mu,r,scale,rob,naive,bc=ref
            # For cluster-constant weights, statsmodels' right-weighted scores
            # coincide with symmetric precision scores at fixed association.
            if spec==0 and rep in (0,2):
                cov=sm.cov_struct.Autoregressive(grid=True);cov.dep_params=r[0]
                fam=(sm.families.Gaussian,sm.families.Binomial,sm.families.Poisson)[family]()
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    fit=sm.GEE(y,x,groups,offset=off.copy(),weights=w,family=fam,cov_struct=cov,update_dep=False).fit(start_params=np.zeros_like(b),ctol=1e-10,maxiter=100)
                np.testing.assert_allclose(fit.params,b,rtol=1e-8,atol=1e-9)
                upstream+=1
            cases.append((family,spec,n,x.shape[1],y,x,groups,time,nested,w,off,ref))

def line(f,v): f.write(' '.join(f'{a:.17g}' for a in np.asarray(v).ravel())+'\n')
with (ROOT/'test/fixtures/gee_structured_weights_reference.dat').open('w') as f:
    f.write(str(len(cases))+'\n')
    for family,spec,n,p,y,x,groups,time,nested,w,off,ref in cases:
        b,mu,r,scale,rob,naive,bc=ref
        line(f,[family,spec,n,p,len(r)])
        for i in range(n):line(f,[groups[i],time[i],*nested[i],y[i],off[i],w[i],*x[i]])
        line(f,b);line(f,mu);line(f,r);line(f,[scale])
        for a in (rob,naive,bc):line(f,a.T)
print(f'{len(cases)} dense reference cases; {upstream} fixed-AR1 statsmodels cross-checks')
