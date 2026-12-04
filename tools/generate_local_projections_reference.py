#!/usr/bin/env python3
"""Numerical oracle for statsmodels 0.15.0 LocalProjections.

Uses installed statsmodels OLS (also works with 0.14.6) and the equivalent
uncorrected Bartlett HAC formula. Inputs with extreme units are rescaled before
regression, then transformed back. If 0.15+ LocalProjections is available, also
cross-check its public results on well-scaled inputs.
"""
from pathlib import Path
import numpy as np
from scipy.stats import norm
import statsmodels.api as sm
try:
    from statsmodels.tsa.vector_ar.local_proj import LocalProjections
except ImportError:
    LocalProjections = None

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'local_projections_reference.dat'
rng = np.random.default_rng(347)

def oracle(y, shock, lags, H, exog, trend, nw, alpha):
    T, p = y.shape
    stop = T-H
    n = stop-lags
    parts = [y[lags:stop, shock]]
    parts += [y[lags-k:stop-k] for k in range(1,lags+1)]
    if exog.shape[1]:
        parts.append(exog[lags:stop])
    if trend != 'n':
        parts.append(np.ones((n,1)))
    if trend == 'ct':
        parts.append((np.arange(n)-(n-1)/2)[:,None])
    X = np.column_stack(parts)
    scale = np.max(np.abs(X),axis=0)
    Xs = X/scale
    irf = np.empty((H+1,p,len(shock)))
    se = np.empty_like(irf)
    bandwidth = []
    for h in range(H+1):
        b = nw if nw >= 0 else max(h,int(np.ceil(4*(max(h,1)/100)**(2/9))))
        bandwidth.append(b)
        for i in range(p):
            target = y[lags+h:stop+h,i]
            ys = np.max(np.abs(target))
            if ys == 0:
                irf[h,i,:] = se[h,i,:] = 0
                continue
            model = sm.OLS(target/ys, Xs)
            res = model.fit()
            if b < n:
                robust = res.get_robustcov_results(cov_type='HAC', maxlags=b, use_correction=False)
                diag = np.diag(robust.cov_params())[:len(shock)]
            else:
                # Dense direct Bartlett form, also for very large bandwidths.
                score = model.pinv_wexog[:len(shock)] * res.resid
                W = 1 - np.abs(np.subtract.outer(np.arange(n),np.arange(n)))/(b+1.)
                diag = np.einsum('ij,jk,ik->i',score,W,score)
            irf[h,i,:] = res.params[:len(shock)]*ys/scale[:len(shock)]
            se[h,i,:] = np.sqrt(np.maximum(diag,0))*ys/scale[:len(shock)]
    if LocalProjections is not None and nw < 100 and np.max(np.abs(y)) < 1e5 and np.max(np.abs(y)) > 1e-5 and np.min(scale) > 1e-5:
        actual = LocalProjections(y, shock_idx=shock, lags=lags,horizons=H,
                                  exog=exog if exog.shape[1] else None,trend=trend,
                                  nw_lags=nw if nw>=0 else None).fit()
        np.testing.assert_allclose(actual.irfs,irf,atol=2e-9,rtol=2e-9)
        np.testing.assert_allclose(actual.stderr,se,atol=2e-8,rtol=2e-8)
    cumulative = np.cumsum(irf,axis=0)
    z = norm.isf(alpha/2)
    return bandwidth,irf,se,cumulative,irf-z*se,irf+z*se

cases=[]
for j in range(108):
    p=1+j%5
    lags=j%4
    H=[0,1,4,8,12,15][(j//3)%6]
    trend=['n','c','ct'][(j//5)%3]
    ne=(j//7)%3
    ns=1+(j//4)%p
    shock=rng.choice(p,ns,replace=False).tolist()
    T=max(55+j%27,lags+H+ns+lags*p+ne+3+12)
    y=rng.normal(size=(T,p))
    A=rng.normal(size=(p,p))*.12/max(1,np.sqrt(p))
    for t in range(1,T):
        y[t]+=A@y[t-1]+.35*y[t-1]
    exog=rng.normal(size=(T,ne))
    nw=[-1,0,1,6,100,2147483647][j%6]
    alpha=[.05,.10,.01,.25,.002][j%5]
    if j%9==0:
        scales=10.**rng.uniform(-120,120,p)
        y*=scales
        if ne: exog*=10.**rng.uniform(-120,120,ne)
    elif j%9==1:
        y*=1e-140
    elif j%9==2:
        y*=1e140
    cases.append((y,shock,lags,H,exog,trend,nw,alpha))
# Full-rank saturated design, and all-zero nonshock response without lag controls.
y=np.array([[1.,3.],[2.,1.],[4.,5.],[6.,8.]])
cases.append((y,[0,1],0,1,np.empty((4,0)),'c',0,.05))
y=rng.normal(size=(40,2)); y[:,1]=0
cases.append((y,[0],0,5,np.empty((40,0)),'c',-1,.05))
with OUT.open('w') as f:
    print(len(cases),file=f)
    for y,shock,lags,H,exog,trend,nw,alpha in cases:
        b,*a=oracle(y,shock,lags,H,exog,trend,nw,alpha)
        print(*y.shape,len(shock),lags,H,exog.shape[1],trend,nw,format(alpha,'.17g'),file=f)
        print(*(s+1 for s in shock),file=f)
        for row in y: print(*(format(v,'.17e') for v in row),file=f)
        for row in exog:
            if row.size: print(*(format(v,'.17e') for v in row),file=f)
        print(*b,file=f)
        for idx in np.ndindex(a[0].shape):
            print(*(format(z[idx],'.17e') for z in a),file=f)
print(f'{len(cases)} cases; statsmodels {sm.__version__}; {OUT}')
