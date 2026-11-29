#!/usr/bin/env python3
"""Independent dense GEE and eigenvalue-based correlation references."""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import expit
from scipy.linalg import cho_factor, cho_solve
from statsmodels.genmod.generalized_estimating_equations import GEE
from statsmodels.genmod import families
from statsmodels.genmod.cov_struct import Unstructured
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]


def reference(y,x,off,group,time,family,floor,ddof,relax):
    n,p=x.shape
    _,ti=np.unique(time,return_inverse=True)
    q=ti.max()+1
    ix=[np.flatnonzero(group==g) for g in np.unique(group)]
    counts=np.zeros((q,q),int)
    for ids in ix:
        t=ti[ids]; counts[np.ix_(t,t)]+=1
    den=np.where(counts>ddof,counts-ddof,np.maximum(counts,1))
    def moments(b):
        eta=x@b+off
        if family==0: mu=eta; v=np.ones(n)
        elif family==1: mu=expit(eta); v=mu*(1-mu)
        else: mu=np.exp(eta); v=mu
        return mu,(y-mu)/np.sqrt(v),x*np.sqrt(v[:,None])
    def assoc(z):
        cov=np.zeros((q,q))
        for ids in ix:
            t=ti[ids]; cov[np.ix_(t,t)]+=np.outer(z[ids],z[ids])
        cov/=den
        sd=np.sqrt(np.diag(cov)); raw=np.divide(cov,np.outer(sd,sd),out=np.zeros_like(cov),where=np.outer(sd,sd)>0)
        np.fill_diagonal(raw,1)
        lam=np.linalg.eigvalsh(raw)[0]
        t=1 if lam>=floor else (1-floor)/(1-lam)
        return raw,t*raw+(1-t)*np.eye(q),1-t
    def system(b,r):
        mu,z,d=moments(b); B=np.zeros((p,p)); s=np.zeros(p); M=np.zeros((p,p))
        for ids in ix:
            t=ti[ids]
            tmp=cho_solve(cho_factor(r[np.ix_(t,t)]),np.column_stack([d[ids],z[ids]]))
            B+=d[ids].T@tmp[:,:p]; sg=d[ids].T@tmp[:,p]; s+=sg; M+=np.outer(sg,sg)
        return mu,z,B,s,M
    b=np.zeros(p); r=np.eye(q)
    for phase in range(2):
        for _ in range(2000):
            mu,z,B,s,M=system(b,r); delta=np.linalg.solve(B,s); b+=delta
            rnew=assoc(moments(b)[1])[1] if phase else r
            diff=np.max(np.abs(r-rnew)); r=(1-relax)*r+relax*rnew
            if max(np.max(np.abs(delta)),diff)<2e-12: break
        else: raise RuntimeError('Reference iteration cap')
        _,r,_=assoc(moments(b)[1])
    raw,r,shrink=assoc(moments(b)[1]); mu,z,B,s,M=system(b,r)
    inv=np.linalg.inv(B); scale=z@z/(n-p)
    return b,mu,raw,r,counts,shrink,scale,inv*(scale if family==0 else 1),inv@M@inv


def writevec(f,a):
    f.write(' '.join(f'{v:.17g}' for v in np.asarray(a).ravel(order='F'))+'\n')


def main():
    rng=np.random.default_rng(2632026); cases=[]; comparisons=0; projected=0; sparse=0
    for fam in range(3):
        for j in range(12):
            q=3+j%4; p=2+j%2; ng=65+j%3*10
            gr=[]; ti=[]
            for g in range(ng):
                if j%4==0: t=np.arange(q)
                elif j%4==1: t=np.flatnonzero(rng.random(q)>.25)
                elif j%4==2: t=np.flatnonzero(rng.random(q)>.15); t=t[t!=q-1] if g>=2 else np.r_[t[t!=q-1],q-1]
                else: t=np.arange(q-1) if g%2==0 else np.arange(1,q)
                if not len(t): t=np.array([g%q])
                gr.extend([g]*len(t)); ti.extend(t)
            group=np.array(gr); time=np.array(ti); n=len(group)
            x=np.column_stack([np.ones(n),rng.normal(size=(n,p-1))]); off=rng.normal(0,.09,n) if j%2 else np.zeros(n)
            eta=x@np.r_[.3,np.linspace(.22,-.12,p-1)]+off
            latent=rng.normal(0,.45,(ng,1)) + rng.normal(0,.35,(ng,2)) @ np.vstack([np.linspace(-1,1,q),np.cos(np.arange(q))])
            re=latent[group,time]
            if fam==0: y=eta+re+rng.normal(0,.75,n)
            elif fam==1: y=rng.binomial(1,expit(eta+re)).astype(float)
            else: y=rng.poisson(np.exp(eta+re)).astype(float)
            order=rng.permutation(n); group,time,x,off,y=[v[order] for v in [group,time,x,off,y]]
            # The sparse cases need stronger regularization to ensure stable iterations.
            floor=.2 if j%4==2 else (.15 if j%4==3 else 1e-6)
            ddof=0 if j==9 else p; relax=.5 if j%4>=2 else 1.
            ref=reference(y,x,off,group,time,fam,floor,ddof,relax)
            b,mu,raw,r,counts,shrink,scale,naive,robust=ref
            projected+=int(shrink>1e-12); sparse+=int(np.any(counts<=ddof))
            if ddof==p and np.all(counts>ddof) and shrink<1e-12:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    m=GEE(y,x,group,time=time[:,None],offset=off,family=[families.Gaussian(),families.Binomial(),families.Poisson()][fam],cov_struct=Unstructured())
                    fit=m.fit(maxiter=500,ctol=1e-11)
                np.testing.assert_allclose(fit.params,b,atol=2e-8,rtol=2e-8)
                np.testing.assert_allclose(m.cov_struct.dep_params,r,atol=2e-8,rtol=2e-8)
                np.testing.assert_allclose(fit.cov_naive,naive,atol=2e-8,rtol=2e-8)
                np.testing.assert_allclose(fit.cov_robust,robust,atol=2e-8,rtol=2e-8)
                comparisons+=1
            # Arbitrary labels test compact indexing and preserve sorted occasion order.
            cases.append((fam,n,p,q,floor,ddof,relax,group*11-120,time*100001-93000,y,off,x,ref))
    with (ROOT/'test/fixtures/gee_unstructured_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,n,p,q,floor,ddof,relax,group,time,y,off,x,ref in cases:
            f.write(f'{fam} {n} {p} {q} {floor} {ddof} {relax}\n')
            for i in range(n): writevec(f,[group[i],time[i],y[i],off[i],*x[i]])
            for a in ref: writevec(f,a)
    print(f'PASS references: {len(cases)} datasets, {comparisons} direct statsmodels comparisons, {projected} projected, {sparse} sparse')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
