#!/usr/bin/env python3
"""Deterministic reference cases from statsmodels.tsa.arima.estimators.gls (0.14.6).

Run from any directory. Uses nonseasonal stationary ARMA errors; writes arrays
in unambiguous list-directed Fortran input format.
"""
from pathlib import Path
import numpy as np
from statsmodels.tsa.arima.estimators.gls import gls
from statsmodels.tsa.arima_process import arma_generate_sample, arma_acovf
from scipy.linalg import toeplitz
import warnings

ROOT=Path(__file__).resolve().parent.parent
DEST=ROOT/'test/fixtures/armax_gls_reference.dat'
SPECS=[('yule_walker',1,0,9),('yule_walker',2,0,5),
       ('burg',1,0,9),('burg',2,0,4),('innovations',0,1,8),
       ('hannan_rissanen',1,1,8),('innovations_mle',1,0,4),
       ('innovations_mle',0,1,4),('innovations_mle',1,1,3),
       ('innovations_mle',0,0,4)]
method_codes={'yule_walker':1,'burg':2,'innovations':3,'hannan_rissanen':4,'innovations_mle':5}

def vec(f,x):
    f.write(' '.join(f'{a:.17g}' for a in np.ravel(x))+'\n')

def main():
    cases=[]
    for method,p,q,ncases in SPECS:
        good=0
        for s in range(20*ncases):
            if good>=ncases:break
            rng=np.random.default_rng(61000 + 4001*method_codes[method]+s)
            n=42+(s%3)*9
            k=s%3   # 0, 1, or 2 nonconstant regressors
            X=rng.normal(size=(n,k))
            add_intercept=s%5!=4
            if not add_intercept and k==0: continue
            beta=rng.normal(size=k)*0.4
            if p and q:ar=[1,-0.38];ma=[1,0.26]
            elif p==2:ar=[1,-0.36,-0.12];ma=[1]
            elif p:ar=[1,-0.46];ma=[1]
            elif q:ar=[1];ma=[1,0.33]
            else:ar=[1];ma=[1]
            u=arma_generate_sample(ar,ma,nsample=n,scale=0.7,burnin=200,distrvs=rng.standard_normal)
            y=X@beta+u
            if add_intercept:y=y+0.5
            steps=1+s%3
            kw=dict(order=(p,0,q),include_constant=add_intercept,n_iter=steps,
                    arma_estimator=method)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',RuntimeWarning)
                    pp,res=gls(y, X if k else None, **kw)
                fitted=res.params
                # check finite entries and stability
                if not all(np.isfinite(np.r_[f.exog_params,f.ar_params,f.ma_params,f.sigma2]).all() for f in fitted):
                    continue
                cases.append((y,X,p,q,steps,method,add_intercept,res))
                good+=1
            except Exception as exc:
                print('Skipping',method,s,str(exc)[:120])
        if good!=ncases:raise RuntimeError(f'{method} only {good} cases generated')
    with DEST.open('w') as f:
        f.write(f'{len(cases)}\n')
        for y,x,p,q,steps,method,inter,res in cases:
            n,k=x.shape
            f.write(f'{n} {k} {p} {q} {steps} {method_codes[method]} {int(inter)}\n')
            vec(f,y)
            if k:
                for row in x:vec(f,row)
            for pp in res.params:
                vec(f,pp.exog_params)
                if pp is res.params[0]:continue
                vec(f,pp.ar_params)
                vec(f,pp.ma_params)
                vec(f,[pp.sigma2])
            final=res.params[-1]
            design=x if not inter else np.column_stack((np.ones(n),x))
            predicted=design@final.exog_params
            resid=y-predicted
            acov=arma_acovf(np.r_[1,-final.ar_params],np.r_[1,final.ma_params],nobs=n)
            cov=toeplitz(acov)
            information=design.T@np.linalg.solve(cov,design)
            scale=resid@np.linalg.solve(cov,resid)/(n-design.shape[1])
            vcov=np.linalg.inv(information)*scale
            vec(f,predicted)
            vec(f,resid)
            vec(f,vcov.flatten(order='F'))
    print(f'Wrote {len(cases)} reference systems to {DEST} ({DEST.stat().st_size:,} bytes)')

if __name__=='__main__':main()
