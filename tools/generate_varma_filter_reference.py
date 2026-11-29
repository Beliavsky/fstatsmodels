#!/usr/bin/env python3
"""Reference conditional VARMA via independent block triangular linear systems."""
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from statsmodels.sandbox.tsa.varma import VAR, VARMA
from statsmodels.tsa.vector_ar.var_model import ma_rep, forecast_cov

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(308)
cases = []
legacy = varcases = 0


def system(n, a, m):
    k, _, p = a.shape
    q = m.shape[2]
    aa, mm = np.eye(n*k), np.eye(n*k)
    for t in range(n):
        for l in range(1, min(t, p)+1):
            aa[t*k:(t+1)*k, (t-l)*k:(t-l+1)*k] = -a[:, :, l-1]
        for l in range(1, min(t, q)+1):
            mm[t*k:(t+1)*k, (t-l)*k:(t-l+1)*k] = m[:, :, l-1]
    return aa, mm


def offset(n, a, m, c, hy, he):
    k, _, p = a.shape
    q = m.shape[2]
    v = np.tile(c, (n, 1))
    for t in range(n):
        for l in range(t+1, p+1):
            v[t] += a[:, :, l-1] @ hy[p+t-l]
        for l in range(t+1, q+1):
            v[t] += m[:, :, l-1] @ he[q+t-l]
    return v.ravel()


def case(k, p, q, n, h, kind):
    global legacy, varcases
    a = rng.normal(size=(k,k,p)) * (.35/max(1,k*p)**.5)
    m = rng.normal(size=(k,k,q)) * (.4/max(1,k*q)**.5)
    if kind==1:
        a *= .0
    if kind==2:
        m *= .0
    c = rng.normal(size=k)*.3
    hy,he = rng.normal(size=(p,k)),rng.normal(size=(q,k))
    if kind==3:
        hy *= 0.; he *= 0.
    y = rng.normal(size=(n,k))
    sigma = rng.normal(size=(k,k))
    sigma = sigma@sigma.T
    if kind==1:
        sigma = np.outer(sigma[:,0],sigma[:,0]) # rank one
    if kind==2:
        sigma *= 0
    aa,mm = system(n,a,m)
    v = offset(n,a,m,c,hy,he)
    e = solve_triangular(mm, aa@y.ravel()-v, lower=True, unit_diagonal=True).reshape(n,k)
    fitted = y-e
    sim = solve_triangular(aa,mm@e.ravel()+v,lower=True,unit_diagonal=True).reshape(n,k)
    np.testing.assert_allclose(sim,y,rtol=2e-13,atol=2e-13)
    ly = np.concatenate([hy,y])[-p:] if p else np.empty((0,k))
    le = np.concatenate([he,e])[-q:] if q else np.empty((0,k))
    fa,fm = system(h,a,m)
    fv = offset(h,a,m,c,ly,le)
    fc = solve_triangular(fa,fv,lower=True,unit_diagonal=True).reshape(h,k)
    # Toeplitz transfer matrix: first block column gives impulse responses.
    ta,tm = system(h+1,a,m)
    transfer = solve_triangular(ta,tm,lower=True,unit_diagonal=True)
    irf = transfer[:,:k].reshape(h+1,k,k).transpose(1,2,0)
    jointcov = transfer @ np.kron(np.eye(h+1),sigma) @ transfer.T
    cv = np.stack([jointcov[i*k:(i+1)*k,i*k:(i+1)*k] for i in range(h)],axis=2)
    b = a[:,:,::-1].transpose(2,1,0)
    cc = m[:,:,::-1].transpose(2,1,0)
    lf,lr = VARMA(y,b,cc,const=c)
    # Independent solve with the first max(p,q) residuals constrained to zero.
    drop = min(n,max(p,q)); rhs=(aa@y.ravel()-np.tile(c,n)); rhs[:drop*k]=0
    ref = solve_triangular(mm,rhs,lower=True,unit_diagonal=True).reshape(n,k)
    np.testing.assert_allclose(lr,ref,rtol=2e-13,atol=2e-13)
    np.testing.assert_allclose(lf[drop:],(y-ref)[drop:],rtol=2e-13,atol=2e-13)
    legacy += 1
    if q==0 and p>0:
        np.testing.assert_allclose(VAR(y,b,const=c),lf,rtol=2e-13,atol=2e-13)
        np.testing.assert_allclose(ma_rep(a.transpose(2,0,1),maxn=h),irf.transpose(2,0,1),rtol=2e-13,atol=2e-13)
        np.testing.assert_allclose(forecast_cov(irf.transpose(2,0,1),sigma,h),cv.transpose(2,0,1),rtol=2e-13,atol=2e-13)
        varcases+=1
    cases.append((k,p,q,n,h,a,m,c,hy,he,y,sigma,fitted,e,ly,le,fc,irf,cv,lf,lr))

for k in (1,2,3,5):
    for p,q in ((0,0),(1,0),(0,2),(2,1),(1,3),(3,3),(4,0),(0,4)):
        for kind in range(4):
            case(k,p,q,(1,4,17,29)[kind],(1,3,6,10)[kind],kind)
# Arbitrary dense polynomials with rectangular output; independent block-system division.
poly=[]
for k in (1,2,4):
    for d in (1,3,5):
        for pa,pb,terms in ((1,1,1),(2,3,8),(4,2,7),(3,5,2)):
            a=rng.normal(size=(k,k,pa))*.2; a[:,:,0]=np.eye(k)
            b=rng.normal(size=(k,d,pb))
            prod=np.zeros((k,d,pa+pb-1))
            for i in range(pa):
                for j in range(pb):
                    prod[:,:,i+j]+=a[:,:,i]@b[:,:,j]
            aa,_=system(terms,-a[:,:,1:],np.empty((k,k,0)))
            rhs=np.zeros((terms,k,d)); rhs[:min(terms,pb)] = b[:,:,:min(terms,pb)].transpose(2,0,1)
            div=solve_triangular(aa,rhs.reshape(terms*k,d),lower=True,unit_diagonal=True).reshape(terms,k,d).transpose(1,2,0)
            poly.append((k,d,pa,pb,terms,a,b,prod,div))

with (ROOT/'test/fixtures/varma_filter_reference.dat').open('w') as f:
    def write(*args):
        for arr in args:
            f.write(' '.join(f'{x:.17e}' for x in np.ravel(arr,order='F'))+'\n')
    f.write(f'{len(cases)} {len(poly)}\n')
    for k,p,q,n,h,*arr in cases:
        f.write(f'{k} {p} {q} {n} {h}\n'); write(*arr)
    for k,d,pa,pb,terms,*arr in poly:
        f.write(f'{k} {d} {pa} {pb} {terms}\n'); write(*arr)
print(f'{len(cases)} VARMA and {len(poly)} polynomial cases; {legacy} upstream VARMA and {varcases} VAR/MA/forecast covariance comparisons')
