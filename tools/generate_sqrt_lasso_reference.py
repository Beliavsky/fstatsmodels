#!/usr/bin/env python3
"""Independent square-root LASSO references: split-variable SLSQP and LP,
with analytic active-set polishing and primal-dual certificates.
No CVXOPT needed; optional direct upstream checks if available.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, linprog
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(260)
rows = []
n_direct = 0
try:
    import cvxopt  # noqa: F401
    cvxopt_available = True
except ImportError:
    cvxopt_available = False

def reference(y, x, a, interpolate=False):
    n, p = x.shape
    lam = a / n
    if interpolate:
        lp = linprog(np.r_[lam, lam], A_eq=np.c_[x, -x], b_eq=y,
                     bounds=(0, None), method='highs')
        assert lp.success, lp.message
        b = lp.x[:p] - lp.x[p:]
        d = lp.eqlin.marginals
    elif not np.any(a):
        b = np.linalg.lstsq(x, y, rcond=None)[0]
        r = y-x@b
        d = r/(np.linalg.norm(r)*np.sqrt(n))
    else:
        # Smooth objective in split variables away from an exact fit.
        xx = np.c_[x, -x]
        cost = np.r_[lam, lam]
        def fun(w):
            r = y-xx@w
            nr = np.linalg.norm(r)
            return nr/np.sqrt(n)+cost@w, -xx.T@r/(np.sqrt(n)*max(nr, 1e-15))+cost
        opt = minimize(fun, np.zeros(2*p), method='SLSQP', jac=True,
                       bounds=[(0,None)]*(2*p), options={'ftol': 1e-13, 'maxiter': 4000})
        b = opt.x[:p]-opt.x[p:]
        active = (np.abs(b)>1e-6) | (a==0)
        # On a fixed support and sign pattern, solve the KKT equations exactly.
        if np.any(active):
            xs = x[:,active]
            base = np.linalg.lstsq(xs,y,rcond=None)[0]
            v = np.linalg.solve(xs.T@xs, a[active]*np.sign(b[active]))
            den = n-np.linalg.norm(xs@v)**2
            assert den>0
            rmse = np.linalg.norm(y-xs@base)/np.sqrt(den)
            b[:] = 0
            b[active] = base-rmse*v
        else:
            b[:] = 0
        r = y-x@b
        d = r/(np.linalg.norm(r)*np.sqrt(n))
    r = y-x@b
    rmse = np.linalg.norm(r)/np.sqrt(n)
    obj = rmse + lam@abs(b)
    # Independent dual certificate proves the reference is globally optimal.
    assert np.linalg.norm(d)<=1/np.sqrt(n)+1e-10
    assert np.max(np.abs(x.T@d)-lam)<1e-8
    assert abs(obj-y@d)<2e-8*(1+obj), (obj,y@d)
    return b, obj, rmse


def add(y, xraw, a, ins=False, refit=False, interp=False):
    global n_direct
    n=len(y)
    x = np.c_[np.ones(n),xraw] if ins else xraw
    b,obj,rmse=reference(y,x,a,interp)
    active=np.flatnonzero((abs(b)>1e-8)|(a==0))
    cov=np.zeros((x.shape[1],x.shape[1])); bf=b.copy()
    if refit:
        bf[:]=0
        if len(active):
            fit=sm.OLS(y,x[:,active]).fit()
            assert fit.df_resid>0
            bf[active]=fit.params
            cov[np.ix_(active,active)]=fit.cov_params()
    if cvxopt_available and np.all(a==a[0]) and not interp:
        f=sm.OLS(y,x).fit_regularized(method='sqrt_lasso',alpha=float(a[0]))
        assert np.linalg.norm(y-x@f.params)/np.sqrt(n)+a@abs(f.params)/n-obj<1e-6*(1+obj)
        n_direct+=1
    rows.append((n,xraw.shape[1],int(ins),int(refit),len(active),y,xraw,a,b,bf,x@bf,cov,
                 np.array([obj,rmse,a@abs(b)/n]),active+1))

# Broad range of penalties, sparse coefficients, unpenalized intercept,
# correlated designs, and selected-model refits.
for i in range(32):
    n=50+i%5*19
    p=3+i%5
    x=rng.normal(size=(n,p))
    if i%4==0: x[:,1]+=0.85*x[:,0]
    if i%7==0: x[:,0]*=3.5
    ins=(i%3!=0)
    b=np.zeros(p);b[:2]=[0.85,-0.55]
    y=x@b+rng.normal(size=n)*(.5+.1*(i%4))+(0.4 if ins else 0.)
    k=p+int(ins)
    a=np.full(k,[.35,1.5,4.,8.,16.,35.][i%6]*np.sqrt(n)/4)
    if i%4==1:a*=rng.uniform(.4,1.6,k)
    if ins and i%2==0:a[0]=0
    if i in (6,19):a[:]=0
    add(y,x,a,ins,refit=i%3==1)
# Wide designs with noninterpolating solutions (positive penalty).
for i in range(6):
    n=12+i;p=n+9
    x=rng.normal(size=(n,p));y=x[:,0]-.4*x[:,1]+rng.normal(size=n)
    a=np.full(p,np.sqrt(n)*(1.25+i*.12))
    add(y,x,a)
# Exact interpolating cases: LP minimum weighted L1 solution has feasible SOCP dual.
for i in range(6):
    n=8+i
    x=np.c_[np.eye(n),rng.normal(scale=.25,size=(n,5))]
    y=rng.normal(size=n)
    a=np.full(n+5,.2);a[n:]=2
    add(y,x,a,interp=True)
# All-zero selected model.
for i in range(4):
    x=rng.normal(size=(40,4));y=rng.normal(size=40)
    add(y,x,np.full(4,1e3),refit=i%2==0)

path=ROOT/'test'/'fixtures'/'sqrt_lasso_reference.dat'
with path.open('w') as f:
    def out(a):
        a=np.asarray(a)
        np.savetxt(f,np.atleast_2d(a),fmt='%.17g')
    f.write(str(len(rows))+'\n')
    for n,p,ins,refit,m,y,x,a,b,bf,pred,cov,stats,active in rows:
        f.write(f'{n} {p} {ins} {refit} {m}\n')
        for item in (y,x,a,b,bf,pred,cov,stats):out(item)
        if m:out(active)
print(f'{len(rows)} independent primal-dual reference cases; {n_direct} direct CVXOPT/statsmodels comparisons')
