#!/usr/bin/env python3
"""Dense independent references for weighted GEE, and upstream fixed-R cross-checks."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.special import expit
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(270)

def reference(y, x, groups, w, off, family, right, fixed, rho0):
    n, p = x.shape
    clusters = [np.flatnonzero(groups == g) for g in np.unique(groups)]
    pairs = [(i, j) for c in clusters for k, i in enumerate(c) for j in c[:k]]
    pairweights = np.array([np.sqrt(w[i]*w[j]) for i,j in pairs])
    lower = -1/(max(map(len, clusters))-1) + 1e-6/(max(map(len, clusters))-1)
    def calc(b, rho):
        eta = x @ b + off
        mu = [lambda: eta, lambda: expit(eta), lambda: np.exp(eta)][family]()
        v = [lambda: np.ones(n), lambda: mu*(1-mu), lambda: mu][family]()
        z = (y-mu)/np.sqrt(v)
        d = x*np.sqrt(v)[:,None]
        B=[]; S=[]
        for c in clusters:
            m=len(c); R=np.eye(m)*(1-rho)+rho
            D=d[c]; W=np.diag(w[c]); H=np.diag(np.sqrt(w[c]))
            M=np.linalg.solve(R,W) if right else H@np.linalg.solve(R,H)
            B.append(D.T@M@D); S.append(D.T@M@z[c])
        B=np.array(B); S=np.array(S)
        phi=np.dot(w,z*z)/sum(w)*n/(n-p)
        rho_new=rho0
        if not fixed:
            cross=np.dot(pairweights,[z[i]*z[j] for i,j in pairs])
            rho_new=np.clip(cross/sum(pairweights)/phi/(1-p/len(pairs)),lower,1-1e-6)
        return mu,B,S,phi,rho_new
    def fun(b): return calc(b,rho0)[2].sum(axis=0)
    b=root(lambda b: calc(b,0)[2].sum(axis=0),np.zeros(p),tol=1e-11).x
    if fixed:
        b=root(fun,b,tol=1e-11).x; rho=rho0
    else:
        sol=root(lambda v: np.r_[calc(v[:-1],v[-1])[2].sum(axis=0),v[-1]-calc(v[:-1],v[-1])[-1]],np.r_[b,calc(b,0)[-1]],tol=1e-11)
        b,rho=sol.x[:-1],sol.x[-1]
    mu,B,S,phi,rnew=calc(b,rho)
    assert np.linalg.norm(S.sum(axis=0))<1e-7 and abs(rho-rnew)<1e-9
    Btot=B.sum(axis=0); inv=np.linalg.inv(Btot)
    robust=inv@S.T@S@inv.T
    scale=phi if family==0 else 1.
    naive=scale*inv
    bc=np.array([np.linalg.solve(Btot-bg,sg) for bg,sg in zip(B,S)])
    return b,mu,rho,scale,robust,naive,bc.T@bc

cases=[]; upstream=0; covmatches=0
for family in range(3):
    for spec in range(6):
        for rep in range(3):
            sizes=rng.integers(4,10,size=20); n=sum(sizes)
            groups=np.repeat(np.arange(20)*17-25,sizes)
            x=np.column_stack([np.ones(n),rng.normal(size=(n,2))])
            off=rng.normal(0,.1,n)
            eta=x@np.array([.35,.45,-.28])+off+np.repeat(rng.normal(0,.40,20),sizes)
            y=[lambda:eta+rng.normal(0,.7,n),lambda:rng.binomial(1,expit(eta)),lambda:rng.poisson(np.exp(eta))][family]().astype(float)
            w=np.exp(rng.uniform(-.9,.9,n)) if spec<4 else np.repeat(np.exp(rng.uniform(-.9,.9,20)),sizes)
            right=spec in (2,3); fixed=spec in (0,2,4); rho0=0 if spec==0 else .23
            if rep==1 and fixed and spec!=0: rho0=-.06
            if rep==2 and fixed and spec!=0: rho0=.48
            perm=rng.permutation(n); y,x,off,w,groups=y[perm],x[perm],off[perm],w[perm],groups[perm]
            ref=reference(y,x,groups,w,off,family,right,fixed,rho0)
            b,mu,rho,scale,rob,naive,bc=ref
            # Compare at a fixed association to isolate upstream's broken weighted association update.
            if spec in (0,2,3,4,5):
                cov=sm.cov_struct.Independence() if spec==0 else sm.cov_struct.Exchangeable()
                if spec!=0: cov.dep_params=rho
                fam=[sm.families.Gaussian,sm.families.Binomial,sm.families.Poisson][family]()
                fit=sm.GEE(y,x,groups,offset=off.copy(),weights=w,family=fam,cov_struct=cov,update_dep=False).fit(start_params=np.zeros_like(b),ctol=1e-10,maxiter=200)
                np.testing.assert_allclose(fit.params,b,rtol=1e-8,atol=1e-9)
                upstream+=1
                if spec in (0,4,5):
                    np.testing.assert_allclose(fit.cov_robust,rob,rtol=1e-8,atol=1e-10)
                    np.testing.assert_allclose(fit.cov_naive,naive,rtol=1e-8,atol=1e-10)
                    covmatches+=1
            cases.append((family,spec,n,x.shape[1],int(fixed),rho0,y,x,off,w,groups,ref))
path=ROOT/'test/fixtures/gee_weighted_reference.dat'
def line(f,v): f.write(' '.join(f'{a:.17g}' for a in np.asarray(v).ravel())+'\n')
with path.open('w') as f:
    f.write(str(len(cases))+'\n')
    for family,spec,n,p,fixed,rho0,y,x,off,w,groups,ref in cases:
        line(f,[family,spec,n,p,fixed,rho0])
        for i in range(n): line(f,[groups[i],y[i],off[i],w[i],*x[i]])
        b,mu,rho,scale,rob,naive,bc=ref
        line(f,[rho,scale]);line(f,b);line(f,mu)
        for a in (rob,naive,bc): line(f,a.T)
print(f'{len(cases)} dense references; {upstream} upstream fixed-association coefficient checks; {covmatches} covariance checks')
