#!/usr/bin/env python3
"""Deterministic SUR reference data using dense NumPy GLS and statsmodels GLS.

The statsmodels.sandbox.sysreg.SUR API is currently incompatible with NumPy
2.x (np.column_stack(generator) and sparse-dense interactions).  Validate its
statistical model against statsmodels.GLS with Sigma kron I_n for a subset of
cases, and independent normal equations for all cases.
"""
from pathlib import Path
import numpy as np
from numpy.linalg import solve, inv, slogdet
from statsmodels.api import GLS

ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/'test'/'fixtures'/'sur_reference.dat'
rg=np.random.default_rng(20261123)


def calc(y,x,ks,sigma):
    n,m=y.shape
    cuts=np.r_[0,np.cumsum(ks)]
    invs=inv(sigma)
    p=cuts[-1]
    a=np.zeros((p,p))
    b=np.zeros(p)
    for i in range(m):
        xi=x[:,:ks[i],i]
        for j in range(m):
            xj=x[:,:ks[j],j]
            a[cuts[i]:cuts[i+1],cuts[j]:cuts[j+1]] += invs[i,j]*xi.T@xj
            b[cuts[i]:cuts[i+1]] += invs[i,j]*xi.T@y[:,j]
    covariance=inv(a)
    beta=solve(a,b)
    pred=np.column_stack([x[:,:ks[j],j]@beta[cuts[j]:cuts[j+1]] for j in range(m)])
    resid=y-pred
    quad=np.einsum('ij,jk,ik->',resid,invs,resid)
    ld=slogdet(sigma)[1]
    llf=-0.5*(n*m*np.log(2*np.pi)+n*ld+quad)
    score=0.0
    for i in range(m):
        score=max(score,np.max(np.abs(x[:,:ks[i],i].T@(resid@invs)[:,i])))
    return beta,covariance,pred,resid,np.array([llf,-2*llf+2*p,-2*llf+np.log(n)*p,ld,score])


def fit(y,x,ks,known,iterate,max_iter=100,tol=1e-9):
    n,m=y.shape
    if known is not None:
        sigma=known
    else:
        resid0=np.column_stack([y[:,i]-x[:,:ks[i],i]@np.linalg.lstsq(x[:,:ks[i],i],y[:,i],rcond=None)[0]
                                  for i in range(m)])
        sigma=resid0.T@resid0/n
    beta,cov,pred,resid,metrics=calc(y,x,ks,sigma)
    iterations=1
    if iterate:
        for it in range(2,max_iter+1):
            sig_next=resid.T@resid/n
            beta_next,cov_next,pred_next,resid_next,metrics_next=calc(y,x,ks,sig_next)
            change=np.max(np.abs(beta_next-beta))/max(1,np.max(np.abs(beta)))
            beta,cov,pred,resid,metrics,sigma=beta_next,cov_next,pred_next,resid_next,metrics_next,sig_next
            iterations=it
            if change <= tol: break
        else: raise RuntimeError('reference FGLS did not converge')
    return beta,np.sqrt(np.diag(cov)),sigma,cov,pred,resid,metrics,iterations


def check_statsmodels(y,x,ks,sigma,expected):
    """SUR is mathematically equivalent to GLS on a stacked system."""
    n,m=y.shape
    p=sum(ks)
    bigx=np.zeros((n*m,p))
    c=0
    for j,k in enumerate(ks):
        bigx[j*n:(j+1)*n,c:c+k]=x[:,:k,j]
        c+=k
    res=GLS(y.T.reshape(-1),bigx,sigma=np.kron(sigma,np.eye(n))).fit()
    np.testing.assert_allclose(res.params,expected[0],rtol=2e-9,atol=2e-9)
    np.testing.assert_allclose(res.normalized_cov_params,expected[3],rtol=2e-9,atol=2e-9)


def row(f,*values):
    f.write(' '.join('%.17e'%float(v) for v in values)+'\n')


def arr(f,values):
    row(f,*np.asarray(values).ravel(order='F'))


def main():
    nc=42
    DEST.parent.mkdir(parents=True,exist_ok=True)
    with DEST.open('w') as f:
        f.write(f'{nc}\n')
        for case in range(nc):
            m=2+(case%3==0)  # 2- or 3-equation systems
            n=38+case%9*3
            common=(case%11==0)
            if common: ks=[2]*m
            else: ks=[2+(case+j)%3 for j in range(m)]
            kmax=max(ks)+1
            x=np.full((n,kmax,m),-999.0)
            trend=rg.normal(size=n)
            for j,k in enumerate(ks):
                x[:,0,j]=1
                if common:
                    x[:,1,j]=trend
                else:
                    for c in range(1,k):
                        x[:,c,j]=0.22*trend+rg.normal(size=n)
            t=rg.normal(size=(m,m))
            sig0=t@t.T+0.5*np.eye(m)
            std=np.sqrt(np.diag(sig0))
            sig0=sig0/std[:,None]/std[None,:]
            # unequal equation variances
            s=0.65+np.arange(m)*0.37
            sig0=sig0*s[:,None]*s[None,:]
            cuts=np.r_[0,np.cumsum(ks)]
            beta_true=rg.normal(size=cuts[-1])*0.6
            mu=np.column_stack([x[:,:ks[j],j]@beta_true[cuts[j]:cuts[j+1]] for j in range(m)])
            y=mu+rg.normal(size=(n,m))@np.linalg.cholesky(sig0).T
            mode=0 if case%3==0 else (2 if case%3==2 else 1)
            known=sig0 if mode==0 else None
            ref=fit(y,x,ks,known,iterate=mode==2)
            if case<9: check_statsmodels(y,x,ks,ref[2],ref)
            f.write(f'{n} {m} {kmax} {mode}\n')
            f.write(' '.join(str(k) for k in ks)+'\n')
            # known covariance only; for unknown the initial sigma is inferred
            for j in range(m): row(f,*(sig0[j,:] if mode==0 else np.zeros(m)))
            for i in range(n):
                flat=[*y[i,:]]
                for j in range(m):flat.extend(x[i,:,j])
                row(f,*flat)
            b,bse,sig,cov,pred,resid,metrics,iterations=ref
            arr(f,b)
            arr(f,bse)
            for j in range(m):row(f,*sig[j,:])
            for j in range(len(b)): row(f,*cov[j,:])
            for i in range(n):row(f,*pred[i,:])
            for i in range(n):row(f,*resid[i,:])
            row(f,*metrics)
            f.write(f'{iterations}\n')
    print(f'Wrote {nc} SUR reference datasets to {DEST.relative_to(ROOT)}')

if __name__=='__main__':main()
