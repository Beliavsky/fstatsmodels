#!/usr/bin/env python3
"""Reference for upstream PR #11229 via Toeplitz Cholesky, not Fortran recursion.

Requires NumPy, SciPy, statsmodels (0.14.6 suffices). Also checks the common
long-MA coefficients against Python's innovations_algo before AR recovery.
"""
from pathlib import Path
import numpy as np
from scipy.linalg import toeplitz, cholesky, solve_triangular
from scipy.signal import lfilter
from statsmodels.tsa.stattools import innovations_algo
from statsmodels.tsa.arima_process import arma_acovf, ArmaProcess

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(360)


def ref(y, p, q, m):
    level = min(max(17, p+q), len(y)-1) if m == -1 else m
    scale = np.max(np.abs(y))
    z = y/scale
    z -= np.mean(z)
    n = len(z)
    acov = np.array([z[:n-i] @ z[i:] / n for i in range(level+1)])
    L = cholesky(toeplitz(acov), lower=True)
    psi = np.r_[1., L[-1, -2::-1] / L.diagonal()[-2::-1]] if level else np.ones(1)
    theta, v = innovations_algo(acov, nobs=level+1, rtol=0.)
    np.testing.assert_allclose(psi[1:len(theta[-1])+1], theta[-1], rtol=5e-10, atol=1e-12)
    np.testing.assert_allclose(L[-1,-1]**2, v[-1], rtol=5e-10, atol=1e-12)
    ars = np.zeros((q+1,p)); mas = np.zeros((q+1,q))
    for j in range(q+1):
        if p:
            A = np.array([[psi[j+r-i] if j+r-i >= 0 else 0. for i in range(p)] for r in range(p)])
            if np.linalg.cond(A) > 1e9:
                raise np.linalg.LinAlgError('poorly conditioned')
            ars[j] = np.linalg.solve(A,psi[j+1:j+p+1])
        mas[j,:j] = np.convolve(np.r_[1.,-ars[j]],psi)[1:j+1]
    return level, acov*scale*scale, (L[-1,-1]**2*scale)*scale, ars, mas


def write_vec(f, x):
    f.write(' '.join(f'{a:.17e}' for a in np.asarray(x).ravel())+'\n')


def main():
    cases=[]
    for j in range(168):
        p = j % 5; q = (j//5) % 5
        n = [11,24,71,250,1024][(j//7)%5]
        n = max(n,p+q+2)
        m = [-1,p+q,min(n-1,p+q+7),min(n-1,35)][j%4]
        if p == 0 and m == -1: m = min(n-1,max(q,17))
        dm = j%2
        y = lfilter([1.,0.35,-0.12],[1.,-0.55,0.14],rng.normal(size=n+80))[80:]
        y += 1.8
        y *= [1.,1e-140,1e140,1e-40,1e40][(j//3)%5]
        try: result=ref(y,p,q,m)
        except np.linalg.LinAlgError: continue
        cases.append((y,p,q,m,dm,result))
    # Explicit level zero (white noise), short default, high recursion level.
    for n,p,q,m in [(3,0,0,0),(3,1,1,-1),(4,2,1,-1),(120,2,4,100),(80,8,5,24)]:
        y=rng.normal(size=n); cases.append((y,p,q,m,1,ref(y,p,q,m)))
    with (ROOT/'test/fixtures/innovations_arma_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for y,p,q,m,dm,(level,acov,v,ar,ma) in cases:
            f.write(f'{len(y)} {p} {q} {m} {dm} {level}\n')
            write_vec(f,y); write_vec(f,acov); write_vec(f,[v])
            for j in range(q+1):
                if p: write_vec(f,ar[j])
                if q: write_vec(f,ma[j])
    # FGLS against independent Toeplitz-covariance whitening and direct OLS.
    gls=[]
    for j in range(160):
        p,q=[(1,0),(1,1),(2,0),(2,1),(1,2),(0,2),(0,0)][j%7]
        n=60+20*(j%3); m=[-1,max(p+q,10),20][(j//7)%3]
        # p=0 default uses legacy path; use explicit recursion in this fixture.
        if p==0 and m==-1: m=17
        x=np.column_stack([np.ones(n), rng.normal(size=n), rng.normal(size=n)])
        y=x@np.array([0.8,0.5,-0.3])+lfilter([1.,0.4],[1.,-0.55],rng.normal(size=n+100))[100:]
        beta=np.linalg.lstsq(x,y,rcond=None)[0]; hist=[(beta.copy(),None,None,None)]
        try:
            for i in range(3):
                _,_,v,ars,mas=ref(y-x@beta,p,q,m)
                ar,ma=ars[-1],mas[-1]
                if not ArmaProcess(np.r_[1.,-ar],np.r_[1.,ma]).isstationary: break
                ac=arma_acovf(np.r_[1.,-ar],np.r_[1.,ma],nobs=n)
                L=cholesky(toeplitz(ac),lower=True)
                xw=solve_triangular(L,x,lower=True); yw=solve_triangular(L,y,lower=True)
                beta=np.linalg.lstsq(xw,yw,rcond=None)[0]
                hist.append((beta.copy(),ar,ma,v))
        except (np.linalg.LinAlgError, ValueError): continue
        if len(hist)!=4: continue
        gls.append((y,x,p,q,m,hist))
        if len(gls)==42: break
    with (ROOT/'test/fixtures/innovations_arma_gls_reference.dat').open('w') as f:
        f.write(f'{len(gls)}\n')
        for y,x,p,q,m,hist in gls:
            f.write(f'{len(y)} {p} {q} {m}\n'); write_vec(f,y)
            for row in x: write_vec(f,row)
            write_vec(f,hist[0][0])
            for beta,ar,ma,v in hist[1:]:
                write_vec(f,beta)
                if p: write_vec(f,ar)
                if q: write_vec(f,ma)
                write_vec(f,[v])
    print(f'{len(cases)} estimator cases, {len(gls)} GLS cases')

if __name__=='__main__': main()
