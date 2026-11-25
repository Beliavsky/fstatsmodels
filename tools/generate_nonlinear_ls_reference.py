#!/usr/bin/env python3
"""Deterministic SciPy and statsmodels reference values for NonlinearLS.

The sandbox statsmodels 0.14.6 NonlinearLS has an import regression-results
compatibility issue.  Its optimizer is still checked after an import shim;
covariance and statistics come from independent SciPy Jacobian formulas.
"""
from __future__ import annotations
import pathlib
import numpy as np
from scipy.optimize import least_squares
from statsmodels.miscmodels.nonlinls import NonlinearLS
from statsmodels.regression.linear_model import RegressionResults
import statsmodels.regression as legacy_regression

legacy_regression.RegressionResults = RegressionResults  # legacy import shim
ROOT=pathlib.Path(__file__).resolve().parents[1]
DEST=ROOT/'test'/'fixtures'/'nonlinear_ls_reference.dat'

def model(m,x,p):
    z=x[:,0]
    if m==1:
        return p[0]*np.exp(-p[1]*z)+p[2]
    if m==2:
        return p[0]/(1+np.exp(-p[1]*(z-p[2])))
    if m==3:
        return p[0]*z/(p[1]+z)+p[2]
    if m==4:
        return p[0]*np.exp(-p[1]*z)+p[2]*x[:,1]
    raise ValueError(m)

def deriv(m,x,p):
    z=x[:,0]
    if m==1:
        a,b,c=p
        e=np.exp(-b*z)
        return np.stack([e,-a*z*e,np.ones_like(z)],axis=1)
    if m==2:
        a,b,c=p
        s=1/(1+np.exp(-b*(z-c)))
        return np.stack([s,a*(z-c)*s*(1-s),-a*b*s*(1-s)],axis=1)
    if m==3:
        a,b,c=p
        return np.stack([z/(b+z),-a*z/(b+z)**2,np.ones_like(z)],axis=1)
    if m==4:
        a,b,c=p
        e=np.exp(-b*z)
        return np.stack([e,-a*z*e,x[:,1]],axis=1)
    raise ValueError(m)

def values_line(f,values):
    f.write(' '.join(f'{z:.17e}' for z in np.asarray(values).flatten())+'\n')

with DEST.open('w') as f:
    f.write('48\n')
    count=0
    for m in (1,2,3,4):
        for case in range(12):
            rng=np.random.default_rng(45000+151*case+19*m)
            n=46+5*(case%6)
            z=np.linspace(.15,4.1,n) if m!=2 else np.linspace(-2,2,n)
            x=np.stack([z,np.sin(1.2*z)],axis=1) if m==4 else z[:,None]
            ptrue=np.array([2.0+.05*(case%4),.65+.045*(case%5),.35+.04*(case%4)])
            if m==2: ptrue[1]=1.15+.05*(case%4);ptrue[2]=.1+.05*(case%3)
            weighted=(case%3!=0)
            analytic=(case%2==0)
            sig=(.045+.015*(1+.5*np.sin(z)) if weighted else np.full(n,.06))
            w=1/sig**2 if weighted else np.ones(n)
            y=model(m,x,ptrue)+sig*rng.normal(size=n)
            start=ptrue*np.array([.83,1.3,1.1])
            start[2]+=.11
            sqrt_w=np.sqrt(w)
            res=least_squares(lambda p:sqrt_w*(y-model(m,x,p)),start,
                   jac=lambda p: -sqrt_w[:,None]*deriv(m,x,p),
                   xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=2000)
            if not res.success and np.linalg.norm(res.optimality)>1e-7:
                raise RuntimeError('No convergence',m,case,res.message)
            params=res.x
            j=deriv(m,x,params)
            information=j.T@(w[:,None]*j)
            ssr=float(np.sum(w*(y-model(m,x,params))**2))
            cov=np.linalg.inv(information)*(ssr/(n-len(params)))
            llf=-.5*n*(np.log(2*np.pi)+1+np.log(ssr/n))+.5*np.log(w).sum()
            # The statsmodels nonlinear optimizer uses MINPACK too, but the
            # RegressionResults interface in 0.14.6 is not operational.
            if not weighted:
                class ExampleNonlinearLS(NonlinearLS):
                    def _predict(self,p):
                        return model(m,self.exog,np.asarray(p))
                sm=ExampleNonlinearLS(y,x).fit(start_value=start)
                np.testing.assert_allclose(sm.params,params,rtol=1e-5,atol=2e-6)
            count+=1
            f.write(f'{count} {m} {n} {x.shape[1]} {len(params)} {int(weighted)} {int(analytic)}\n')
            for row in x:
                values_line(f,row)
            values_line(f,y)
            values_line(f,w)
            values_line(f,start)
            values_line(f,params)
            for row in cov:
                values_line(f,row)
            values_line(f,model(m,x,params))
            values_line(f,[ssr,ssr/(n-len(params)),llf,
                           -2*llf+2*(len(params)+1), -2*llf+(len(params)+1)*np.log(n)])
print(f'Wrote {count} nonlinear least squares reference cases to {DEST}')
