#!/usr/bin/env python3
"""Independent RLMDetS core reference: dense least squares and Brent S-scale.
The deterministic start formulas are shared with the existing independent MCD
reference, not with the Fortran implementation. H1 covariance is computed
with statsmodels' RLM formula using the independently obtained S-estimate.
"""
from pathlib import Path
import numpy as np
from scipy.stats import norm
from statsmodels.robust.scale import mad
from generate_detmcd_reference import start_indices
from generate_dets_reference import tuning, rho, solve_scale


def steps(x,y,beta,c,b,limit,tol):
    r=y-x@beta
    s=solve_scale(r*r,c,b)
    for it in range(limit):
        w=1-np.minimum((r/(c*s))**2,1.)
        beta,_,rank,_=np.linalg.lstsq(x*w[:,None],y*w,rcond=None)
        if rank!=x.shape[1]: raise np.linalg.LinAlgError('singular WLS')
        nr=y-x@beta
        ss=solve_scale(nr*nr,c,b)
        conv=max(np.max(np.abs(nr-r)),abs(ss-s))/max(ss,s)<=tol
        r,s=nr,ss
        if conv: break
    return beta,s,it+1,conv


def reference(x,y,b,h,mi,ms,tol,incl,cols,extra):
    n,p=x.shape; xs=np.max(np.abs(x),axis=0); ys=np.max(np.abs(y))
    a=x/xs; yy=y/ys; c=tuning(1,b)
    z=a[:,cols]; z=np.column_stack([yy,z]) if incl else z
    if z.shape[1]==0:
        starts=[np.array([q/a[0,0]]) for q in np.quantile(yy,[.25,.5,.75])]
    else:
        z=(z-np.median(z,axis=0))/mad(z)
        inds=start_indices(z,h)
        starts=[]
        for idx in inds:
            if idx is None: starts.append(None); continue
            beta,_,rank,_=np.linalg.lstsq(a[idx],yy[idx],rcond=None)
            starts.append(beta if rank==p else None)
    starts+=list((extra*xs[:,None]/ys).T)
    candidates=[]
    for beta in starts:
        if beta is None: candidates.append(None); continue
        try: candidates.append(steps(a,yy,beta,c,b,ms,tol))
        except (np.linalg.LinAlgError,ValueError): candidates.append(None)
    scales=np.array([f[1] if f is not None else np.inf for f in candidates])
    best=np.flatnonzero(scales<=scales.min()/(1-1e-12))[0]
    beta,s,it,conv=steps(a,yy,candidates[best][0],c,b,mi,tol)
    r=yy-a@beta; v=np.minimum((r/(c*s))**2,1.); w=(1-v)**2
    deriv=(1-v)*(1-5*v); psi=np.sign(r)*c*np.sqrt(v)*w
    m=deriv.mean(); k=1+p/n*np.var(deriv)/m**2
    cov=k*k*np.sum(psi*psi)/(n-p)*s*s/m**2*np.linalg.inv(a.T@a)
    se=np.sqrt(np.diag(cov)); zval=beta/se
    return c, beta,s,r,w,cov,zval,2*norm.sf(abs(zval)),best+1,conv,scales


def main():
    rng=np.random.default_rng(36274); cases=[]
    for i in range(60):
        n=63+i%20; p=[1,2,3,4,6][i%5]; b=[.5,.35,.2][(i//5)%3]
        x=rng.normal(size=(n,p)); intercept=i%4!=1 or p==1
        if intercept: x[:,0]=1.
        cols=np.flatnonzero(np.ptp(x,axis=0)>0)
        incl=i%3==0 and p>1
        if i%7==0 and len(cols)>1: cols=cols[1:]
        beta=rng.normal(size=p); y=x@beta+rng.normal(scale=.5,size=n)
        if i%3!=1:
            y[:n//6]+=rng.normal(9,3,size=n//6)
            if len(cols): x[:n//6,cols]+=rng.normal(4,2,size=(n//6,len(cols)))
        scale=np.geomspace(.1,10,p) if i%4==0 else np.ones(p)
        if i%11==0: scale*=1e40; y*=1e-60
        if i%13==0: scale*=1e-40; y*=1e60
        x*=scale
        h=max(n//2+1,p+1) if i%4 else int(.7*n)
        mi=100 if i%9 else 2; ms=5; tol=1e-7
        extra=np.empty((p,0))
        if i%4==0:
            a=x/np.max(abs(x),axis=0); yy=y/np.max(abs(y))
            bb=np.linalg.lstsq(a,yy,rcond=None)[0]*np.max(abs(y))/np.max(abs(x),axis=0)
            extra=np.column_stack([bb,bb*.8])
        r=reference(x,y,b,h,mi,ms,tol,incl,cols,extra)
        cases.append((x,y,b,h,mi,ms,tol,incl,cols,extra,r))
    path=Path(__file__).resolve().parents[1]/'test/data/rlm_det_s_reference.txt'
    def line(f,a): f.write(' '.join(f'{v:.17e}' for v in np.ravel(a,order='F'))+'\n')
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for x,y,b,h,mi,ms,tol,incl,cols,extra,r in cases:
            n,p=x.shape
            f.write(f'{n} {p} {h} {mi} {ms} {int(incl)} {len(cols)} {extra.shape[1]} {b:.17e} {tol:.17e}\n')
            line(f,x); line(f,y)
            if len(cols): f.write(' '.join(str(j+1) for j in cols)+'\n')
            if extra.size: line(f,extra)
            for v in r[:-1]: line(f,v)
            line(f,np.where(np.isfinite(r[-1]),r[-1],-1.))
    print('Generated',len(cases),'independent datasets')
if __name__=='__main__': main()
