#!/usr/bin/env python3
"""Independent dense stationary GEE reference, with eigenvalue shrinkage."""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import expit
from statsmodels.genmod.generalized_estimating_equations import GEE
from statsmodels.genmod import families
from statsmodels.genmod.cov_struct import Stationary
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]

def reference(y,x,off,group,time,fam,L,grid,floor,relax):
    n,p=x.shape
    ix=[np.flatnonzero(group==g) for g in np.unique(group)]
    times=[np.arange(len(ids)) if grid else time[ids].astype(np.int64) for ids in ix]
    distances=[np.abs(t[:,None]-t) for t in times]
    masks=[[np.tril(d==lag,-1) for lag in range(1,L+1)] for d in distances]
    local=np.array([[len(ids),*[m.sum() for m in mm]] for ids,mm in zip(ix,masks)])
    counts=local.sum(axis=0); gc=(local>0).sum(axis=0)
    def moments(b):
        eta=x@b+off
        if fam==0: mu=eta; v=np.ones(n)
        elif fam==1: mu=expit(eta); v=mu*(1-mu)
        else: mu=np.exp(eta); v=mu
        return mu,(y-mu)/np.sqrt(v),x*np.sqrt(v[:,None])
    def assoc(z):
        raw=np.zeros(L+1); raw[0]=1
        den=np.mean([np.mean(z[ids]**2) for ids in ix]) if grid else np.mean(z**2)
        for ids,mm,nn in zip(ix,masks,local):
            zz=np.outer(z[ids],z[ids])
            for j,m in enumerate(mm,1):
                if nn[j]: raw[j]+=zz[m].mean()
        raw[1:]=np.divide(raw[1:],gc[1:]*den,out=np.zeros(L),where=gc[1:]>0)
        lam=min(np.linalg.eigvalsh(np.where(d<=L,raw[np.minimum(d,L)],0.))[0] for d in distances)
        t=1 if lam>=floor else (1-floor)/(1-lam)
        if floor==1 and L: t=0
        r=raw.copy(); r[1:]*=t
        return raw,r,1-t
    def system(b,r):
        mu,z,d=moments(b); B=np.zeros((p,p)); s=np.zeros(p); M=np.zeros((p,p))
        for ids,dist in zip(ix,distances):
            R=np.where(dist<=L,r[np.minimum(dist,L)],0.)
            sol=np.linalg.solve(R,np.column_stack([d[ids],z[ids]]))
            B+=d[ids].T@sol[:,:p]; sg=d[ids].T@sol[:,p]; s+=sg; M+=np.outer(sg,sg)
        return mu,z,B,s,M
    b=np.zeros(p); r=np.r_[1.,np.zeros(L)]
    for phase in range(2):
        for _ in range(1000):
            mu,z,B,s,M=system(b,r); delta=np.linalg.solve(B,s); b+=delta
            rn=assoc(moments(b)[1])[1] if phase else r
            diff=np.max(np.abs(r-rn)); r=(1-relax)*r+relax*rn
            if max(np.max(np.abs(delta)),diff)<2e-12: break
        else: raise RuntimeError('Reference iteration cap')
        _,r,_=assoc(moments(b)[1])
    raw,r,shrink=assoc(moments(b)[1]); mu,z,B,s,M=system(b,r)
    inv=np.linalg.inv(B); scale=z@z/(n-p)
    return b,mu,raw,r,counts,gc,shrink,scale,inv*(scale if fam==0 else 1),inv@M@inv

def writevec(f,a):
    f.write(' '.join(f'{v:.17g}' for v in np.asarray(a).ravel(order='F'))+'\n')

def main():
    rng=np.random.default_rng(2642026); cases=[]; matches=0; projected=0; sparse=0
    for fam in range(3):
        for j in range(12):
            grid=j%2==0; L=1+j%4; ng=48+j%3*6; gr=[]; ti=[]; e=[]
            for g in range(ng):
                if j%6 in (0,1): t=np.arange(6)
                elif j%6 in (2,3): t=np.flatnonzero(rng.random(7)>.35)
                else: t=np.arange(1+g%5)*2 if not grid else np.arange(1+g%5)
                if not len(t): t=np.array([0])
                latent=rng.normal(0,.7,12)
                if j%6>=4: latent=np.repeat(rng.normal(0,.6),12)+rng.normal(0,.1,12)
                gr.extend([g]*len(t)); ti.extend(t); e.extend(latent[t])
            group=np.array(gr); time=np.array(ti); n=len(group); p=2+j%2
            x=np.column_stack([np.ones(n),rng.normal(size=(n,p-1))]); off=rng.normal(0,.08,n) if j%3 else np.zeros(n)
            eta=x@np.r_[.25,np.linspace(.17,-.12,p-1)]+off
            if fam==0: y=eta+np.asarray(e)+rng.normal(0,.4,n)
            elif fam==1: y=rng.binomial(1,expit(eta+e)).astype(float)
            else: y=rng.poisson(np.exp(eta+e)).astype(float)
            order=rng.permutation(n) if not grid else np.arange(n)
            group,time,x,off,y=[a[order] for a in [group,time,x,off,y]]
            floor=.20 if j%6>=4 else .01; relax=.6 if j%6>=4 else 1.
            ref=reference(y,x,off,group,time,fam,L,grid,floor,relax)
            b,mu,raw,r,counts,gc,shrink,scale,naive,robust=ref
            projected+=int(shrink>1e-12); sparse+=int(np.any(gc[1:]<ng))
            if L and shrink<1e-12 and (not grid or np.min(np.bincount(group))>L):
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    m=GEE(y,x,group,time=time[:,None],offset=off,family=[families.Gaussian(),families.Binomial(),families.Poisson()][fam],cov_struct=Stationary(max_lag=L,grid=grid))
                    fit=m.fit(maxiter=500,ctol=1e-11)
                np.testing.assert_allclose(fit.params,b,atol=3e-8,rtol=3e-8)
                np.testing.assert_allclose(m.cov_struct.dep_params[1:],r[1:],atol=3e-8,rtol=3e-8)
                np.testing.assert_allclose(fit.cov_naive,naive,atol=3e-8,rtol=3e-8)
                np.testing.assert_allclose(fit.cov_robust,robust,atol=3e-8,rtol=3e-8)
                matches+=1
            cases.append((fam,n,p,L,int(grid),floor,relax,group*17-50,time-13000,y,off,x,ref))
    with (ROOT/'test/fixtures/gee_stationary_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,n,p,L,grid,floor,relax,group,time,y,off,x,ref in cases:
            f.write(f'{fam} {n} {p} {L} {grid} {floor} {relax}\n')
            for i in range(n): writevec(f,[group[i],time[i],y[i],off[i],*x[i]])
            for a in ref: writevec(f,a)
    print(f'PASS: {len(cases)} independent dense references, {matches} direct statsmodels comparisons, {projected} projected, {sparse} incomplete lag support')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
