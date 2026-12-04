#!/usr/bin/env python3
"""Independent NumPy/SciPy reference for corrected deterministic MCD starts.
Uses the 0.15.1/0.16 source formulas (not an import of CovDetMCD). Stable ties,
subset-stationarity convergence, and scaled C steps mirror the Fortran interface.
"""
from pathlib import Path
import numpy as np
from scipy.stats import chi2, rankdata, norm
from statsmodels.robust.scale import mad


def factor(f,p):
    return f/chi2.cdf(chi2.ppf(f,p),p+2)


def moments(x):
    return x.mean(0),np.atleast_2d(np.cov(x,rowvar=False,ddof=1))


def distances(x,m,c):
    a=np.linalg.cholesky(c)
    return np.sum(np.linalg.solve(a,(x-m).T)**2,axis=0)


def shrink(x):
    n,p=x.shape
    c=x.T@x/n
    mu=np.trace(c)/p
    delta=np.sum((c-mu*np.eye(p))**2)
    beta=max(0,(np.sum((x*x).T@(x*x))/n-np.sum(c*c))/n)
    w=min(1,beta/delta) if delta>0 else 0
    return (1-w)*c+w*mu*np.eye(p)


def itertrim(x,c):
    c0=c.copy()
    prev=None
    for _ in range(100):
        d=distances(x,0,c)
        mask=d<np.median(d)
        if mask.sum()<=x.shape[1]:
            raise np.linalg.LinAlgError()
        if prev is not None and np.array_equal(prev,mask): break
        c=moments(x[mask])[1]
        if np.allclose(c,c0,rtol=1e-6,atol=1e-14): break
        prev=mask
    return c


def ogk(x):
    n,p=x.shape
    z=x.copy(); tr=np.eye(p)
    for _ in range(2):
        s=mad(z); zs=z/s
        c=np.eye(p)
        for j in range(p):
            for i in range(j):
                c[j,i]=c[i,j]=(mad(zs[:,i]+zs[:,j])**2-mad(zs[:,i]-zs[:,j])**2)/4
        _,v=np.linalg.eigh(c)
        z=zs@v; tr=tr@(s[:,None]*v)
    s=mad(z); m=np.median(z,axis=0)
    raw=(tr*s**2)@tr.T
    d=np.sum(((z-m)/s)**2,axis=1)
    cut=np.median(d)*chi2.ppf(.9,p)/chi2.ppf(.5,p)
    return moments(x[d<=cut])[1],raw


def start_indices(x,h):
    n,p=x.shape
    if p==1:
        return [np.argsort(abs(x[:,0]),kind='stable')[:h],np.argsort(x[:,0],kind='stable')[(n-h)//2:(n-h)//2+h]]
    z=x-np.median(x,axis=0)
    d=np.sum(z*z,axis=1)
    cs=[]
    for k,f in enumerate([min(1,2*(p+2)/n),.25,.5,.85]):
        cut=np.quantile(d,f)
        a=z[d<=cut] if k==0 and 2*(p+2)>n else z[d<cut]
        c=moments(a)[1]; c2=shrink(a)
        for c0 in [c,c2]:
            cs.append(c0)
            try: cs.append(itertrim(z,c0*factor(f,p)))
            except np.linalg.LinAlgError: cs.append(None)
    cs.extend(ogk(z))
    cs.append(np.corrcoef(np.tanh(z),rowvar=False))
    spatial=z/np.where(d>0,np.sqrt(d),1)[:,None]
    cs.append(moments(spatial)[1])
    r=rankdata(z,axis=0)
    cs.extend([np.corrcoef(r,rowvar=False),np.corrcoef(norm.ppf(r/(n+1)),rowvar=False)])
    out=[]
    for c in cs:
        if c is None:
            out.append(None); continue
        _,v=np.linalg.eigh(c)
        b=x@v; s=mad(b)
        if np.any(s<=0): out.append(None); continue
        w=(b/s)@v.T
        d=np.sum((w-np.median(w,axis=0))**2,axis=1)
        out.append(np.argsort(d,kind='stable')[:h])
    return out


def csteps(x,m,c,h,limit):
    prev=None
    for i in range(limit):
        d=distances(x,m,c)
        idx=np.argsort(d,kind='stable')[:h]
        if prev is not None and np.array_equal(np.sort(prev),np.sort(idx)): break
        m,c=moments(x[idx]); prev=idx
    return m,c,idx,np.linalg.slogdet(c)[1]


def reference(x,h,hs,rw,beta,mi,ms):
    n,p=x.shape
    loc=np.median(x,axis=0); s=mad(x)
    z=(x-loc)/s
    starts=start_indices(z,hs)
    fits=[]
    for ini in starts:
        try: fits.append(csteps(z,*moments(z[ini]),h,ms) if ini is not None else None)
        except np.linalg.LinAlgError: fits.append(None)
    lds=np.array([f[-1] if f is not None else np.inf for f in fits])
    # First tied minimum, as in the Fortran tie rule.
    k=np.flatnonzero(lds<=lds.min()+1e-12)[0]
    m,c,idx,ld=fits[k]
    if ms<mi: m,c,idx,ld=csteps(z,m,c,h,mi)
    c0=c*factor(h/n,p); d0=distances(z,m,c0)
    rawm=m.copy(); mask=np.zeros(n,dtype=bool); mask[idx]=True
    if rw:
        mask=d0<=np.median(d0)*chi2.ppf(beta,p)/chi2.ppf(.5,p)
        m,c=moments(z[mask]); c=c*factor(beta,p)
    else: c=c0
    return (m*s+loc,c*np.outer(s,s),rawm*s+loc,c0*np.outer(s,s),d0,distances(z,m,c),
            mask,ld+2*np.log(s).sum(),lds+2*np.log(s).sum(),idx)


def main():
    rng=np.random.default_rng(74399)
    cases=[]
    for k in range(84):
        p=1+k%6; n=54+(k*7)%52
        x=rng.standard_normal((n,p))@ (np.eye(p)+.25*rng.standard_normal((p,p)))
        x+=rng.normal(size=p)
        if k%3!=0:
            x[:n//6]+=7*rng.normal(size=(n//6,p))+5
        if k%7==0: x*=np.geomspace(.005,80,p)
        if k%11==0: x*=1e80
        if k%13==0: x*=1e-80
        h=(n+p+1)//2 if k%4==0 else min(n,int(n*(.6+.1*(k%4))))
        if k%17==0: h=n
        hs=max(n//2+1,p+1) if k%5 else min(n,h+2)
        rw=k%3!=0; beta=[.9,.95,.975,.99][k%4]; mi=100; ms=2 if k%5==1 else 100
        cases.append((x,h,hs,rw,beta,mi,ms))
    for k in range(12):
        p=[8,12,16][k%3]; n=120+11*k
        x=rng.standard_normal((n,p))@(np.eye(p)+.12*rng.standard_normal((p,p)))
        x[:n//8]+=5*rng.normal(size=(n//8,p))+4
        if k%2: x*=np.geomspace(.001,1000,p)
        cases.append((x,int(n*.7),max(n//2+1,p+1),k%2==0,.975,100,3 if k%3==0 else 100))
    # No random generation within the estimator: input and configuration fully recorded.
    path=Path(__file__).resolve().parents[1]/'test/data/detmcd_reference.txt'
    def line(f,a): f.write(' '.join(f'{v:.17e}' for v in np.ravel(a,order='F'))+'\n')
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for x,h,hs,rw,beta,mi,ms in cases:
            r=reference(x,h,hs,rw,beta,mi,ms)
            n,p=x.shape
            f.write(f'{n} {p} {h} {hs} {int(rw)} {beta:.17e} {mi} {ms}\n')
            line(f,x)
            for a in r[:6]: line(f,a)
            f.write(' '.join(map(str,r[6].astype(int)))+'\n')
            line(f,r[7])
            line(f,np.where(np.isfinite(r[8]),r[8],1e300))
            mask=np.zeros(n,dtype=int); mask[r[9]]=1
            f.write(' '.join(map(str,mask))+'\n')
    print('Generated',len(cases),'reference cases',path)

if __name__=='__main__': main()
