#!/usr/bin/env python3
"""Independent dense-whitening, explicit-dummy and upstream PanelAR1 references."""
from pathlib import Path
import numpy as np
from scipy import linalg, optimize, stats
import statsmodels.api as sm
from statsmodels.sandbox.regression.ar_panel import PanelAR1
from statsmodels.stats.sandwich_covariance import cov_cluster

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(287)
results = []
direct = upstream = dense = 0


def data(seed, irregular, negative, singleton=False):
    R = np.random.default_rng(seed)
    groups, times, x, y = [], [], [], []
    rho = -.61 if negative else .67
    for g in range(6):
        n = 1 if singleton and g == 5 else 6 + (g % 4)
        t = np.r_[0, np.cumsum(R.integers(1, 5, n - 1) if irregular else np.ones(n - 1, int))]
        t += 8 - 3*g
        u = np.empty(n)
        u[0] = R.normal()/np.sqrt(1-rho*rho)
        for i in range(1,n):
            q = rho**int(t[i]-t[i-1])
            u[i] = q*u[i-1]+R.normal()*np.sqrt((1-q*q)/(1-rho*rho))
        X = R.normal(size=(n,2))
        groups.extend([3*g-19]*n)
        times.extend(t)
        x.extend(np.column_stack([np.ones(n), X]))
        y.extend(1.2 + X @ np.array([.8,-.7]) + .2*g + u)
    ix = R.permutation(len(y))
    return tuple(np.asarray(a)[ix] for a in (y,x,groups,times))


def reference(y, X, g, t, method, objective, fe, rho_in, cov, correction, bounds=(-.99,.99)):
    global direct, upstream, dense
    n,k = X.shape
    ix = np.lexsort((t,g))
    starts = np.r_[True, g[ix][1:] != g[ix][:-1]]
    take = np.ones(n,dtype=bool) if method==1 else ~starts
    rows = ix[take]
    labels, gi = np.unique(g,return_inverse=True)
    D = np.eye(len(labels))[gi]
    group_active = np.unique(gi[rows])
    D = D[:,group_active]
    # Only known, explicitly constant columns are removed in the fixtures.
    active = np.flatnonzero(np.ptp(X,axis=0)>1e-12) if fe else np.arange(k)
    if fe:
        active = np.array([j for j in active if any(np.ptp(X[g==gg,j])>1e-12 for gg in labels)],dtype=int)
    full = np.column_stack([X[:,active],D]) if fe else X[:,active]
    p = len(active)
    m = len(rows)
    df = m-full.shape[1]
    prior = np.r_[-1,ix[:-1]][take]
    is_first = starts[take]
    delta = np.ones(m,dtype=int)
    delta[~is_first] = t[rows[~is_first]]-t[prior[~is_first]]
    def solve(r, all_results=False):
        # Build an explicit rectangular precision factor; do not use the
        # production weighted-demeaning implementation.
        W = np.zeros((m,n))
        q = r**delta
        w = np.sqrt((1-r*r)/(1-q*q))
        w[is_first] = np.sqrt(1-r*r)
        W[np.arange(m),rows] = w
        W[np.flatnonzero(~is_first),prior[~is_first]] = -w[~is_first]*q[~is_first]
        A = W@full
        b = W@y
        beta = np.linalg.lstsq(A,b,rcond=None)[0]
        e = b-A@beta
        ss = e@e
        ll = np.log(w).sum()-.5*m*(np.log(2*np.pi*ss/m)+1)
        f = -ll if objective==1 else ss
        if all_results:return f,W,A,b,beta,e,ss,ll
        return f
    if rho_in is None:
        # Independently locate minima on a denser grid, including boundaries.
        grid=np.linspace(*bounds,101)
        vals=np.array([solve(r) for r in grid])
        candidates=[(vals[0],grid[0]),(vals[-1],grid[-1])]
        for i in range(1,len(grid)-1):
            if vals[i]<=min(vals[i-1],vals[i+1]):
                opt=optimize.minimize_scalar(solve,bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-13})
                candidates.append((opt.fun,opt.x))
        rho=min(candidates)[1]
    else:
        rho=rho_in
    f,W,A,b,beta,e,ss,ll=solve(rho,True)
    bread=np.linalg.inv(A.T@A)
    fit=sm.OLS(b,A).fit()
    np.testing.assert_allclose(beta,fit.params,rtol=1e-10,atol=1e-10)
    np.testing.assert_allclose(bread,fit.normalized_cov_params,rtol=1e-10,atol=1e-10)
    if method==1:
        # Stationary covariance in the original observation order.
        S=np.where(g[:,None]==g[None,:],rho**np.abs(t[:,None]-t[None,:])/(1-rho*rho),0.)
        fit_gls=sm.GLS(y,full,sigma=S).fit()
        np.testing.assert_allclose(beta,fit_gls.params,rtol=1e-9,atol=1e-9)
        np.testing.assert_allclose(bread,fit_gls.normalized_cov_params,rtol=1e-9,atol=1e-9)
        dense+=1
    if cov==1:
        v=ss/df*bread
        np.testing.assert_allclose(v,fit.cov_params(),rtol=1e-9,atol=1e-10)
    elif cov in (2,3):
        v=fit.get_robustcov_results(cov_type='HC0' if cov==2 else 'HC1').cov_params()
    else:
        v=cov_cluster(fit,gi[rows],use_correction=correction)
    direct+=1
    if method==2 and objective==2 and rho_in is None and np.all(delta==1):
        mod=PanelAR1(y[ix],full[ix],g[ix])
        # Compare the actual upstream objective at several trial values;
        # its unconstrained Nelder-Mead optimization may hit a unit root.
        for r in [-.7,0.,.4,rho]:
            np.testing.assert_allclose(mod.fit_conditional(r),solve(r),rtol=1e-9,atol=1e-9)
            upstream+=1
    pred=full@beta
    effect=np.empty(0)
    if fe:
        effect=np.full(len(labels),np.nan)
        effect[group_active]=beta[p:]
        pred[~np.isin(gi,group_active)]=np.nan
    df_inf=len(group_active)-1 if cov==4 else df
    v=v[:p,:p]
    se=np.sqrt(np.diag(v))
    tv=beta[:p]/se
    dist=stats.t(df_inf) if cov in (1,4) else stats.norm
    pv=2*dist.sf(np.abs(tv))
    ci=np.column_stack([beta[:p]-dist.ppf(.975)*se,beta[:p]+dist.ppf(.975)*se])
    results.append((y,X,g,t,method,objective,fe,rho_in,cov,correction,bounds,rho,m,df,df_inf,p,active,rows,
                    beta[:p],v,bread[:p,:p],se,tv,pv,ci,pred,y-pred,e,effect,ss,ll,f,len(group_active)))

for i in range(8):
    y,X,g,t=data(2870+i, i%2==1, i%4>=2, singleton=i>=4)
    for method in (1,2):
        for fe in (False,True):
            for cov in (1,2,3,4):
                reference(y,X,g,t,method,1 if (i+method)%2 else 2,fe,None if i%3!=0 else (-.55 if i%4>=2 else .48),cov,i%2==0)
# Explicit upstream-compatible cases, and bounded maxima.
y,X,g,t=data(2900,False,False)
for fe in (False,True):
    for cov in (1,4):
        reference(y,X,g,t,2,2,fe,None,cov,True)
        reference(y,X,g,t,1,1,fe,None,cov,False,bounds=(.8,.9))
# Entity-only models with no retained regressor, including singletons.
y,X,g,t=data(2910,True,True,True)
for method in (1,2):
    reference(y,X[:,:1],g,t,method,1,True,-.53,1,True)

out=ROOT/'test'/'fixtures'/'panel_ar1_reference.dat'
def line(f,x):
    a=np.asarray(x).ravel(order='F')
    # NaN is an explicit missing prediction for a conditional singleton.
    f.write(' '.join(f'{v:.17g}' for v in a)+'\n')
with out.open('w') as f:
    f.write(str(len(results))+'\n')
    for (y,X,g,t,method,objective,fe,rho_in,cov,correction,bounds,rho,m,df,df_inf,p,active,rows,beta,v,bread,se,tv,pv,ci,pred,err,e,effect,ss,ll,obj,ng) in results:
        f.write(f'{len(y)} {X.shape[1]} {method} {objective} {int(fe)} {int(rho_in is not None)} {cov} {int(correction)} {m} {df} {df_inf} {p} {len(effect)} {ng}\n')
        line(f,[0. if rho_in is None else rho_in,*bounds,rho,ss,ll,obj])
        for item in (y,X,g,t,active+1,rows+1,beta,v,bread,se,tv,pv,ci,pred,err,e,effect):
            if np.size(item):line(f,item)
print(f'{len(results)} reference fits; {direct} statsmodels OLS covariance comparisons; {dense} dense GLS comparisons; {upstream} upstream PanelAR1 objective comparisons')
