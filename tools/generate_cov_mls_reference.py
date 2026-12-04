"""Independent refs for variance flooring and multivariate least squares.
Uses legacy statsmodels 0.14.6 covariance projection on explicitly floored input,
and NumPy/SciPy regression calculations checked against separate Python OLS fits.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy import stats
from statsmodels.stats.correlation_tools import cov_nearest
from statsmodels.regression.linear_model import OLS
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(361)

def emit(f,a):
    np.savetxt(f,np.asarray(a).reshape(1,-1),fmt='%.17e')

def main():
    cases=[]
    for i in range(120):
        p=1+i%9
        a=rng.normal(size=(p,p)); c=(a+a.T)/2
        d=rng.uniform(-0.5,1.5,p)
        floor=[0.1,0.5,1.,2.][i%4]
        if i%5==0: d=np.abs(d)+3
        if i%7==0: d[0]=0
        c*=0.15
        np.fill_diagonal(c,d)
        scale=[1.,1e-140,1e140][(i//4)%3]
        c*=scale; floor*=scale
        adjusted=c.copy(); np.fill_diagonal(adjusted,np.maximum(np.diag(c),floor))
        threshold=[0.,1e-8,1e-3][i%3]
        for method in ['clipped','nearest']:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                expected, corr, sd=cov_nearest(adjusted,method=method,threshold=threshold,return_all=True)
            cases.append((p,method,threshold,floor,scale,np.count_nonzero(np.diag(c)<floor),c,expected,corr,sd))
    with (ROOT/'test/fixtures/cov_nearest_min_diag_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for p,method,t,floor,scale,raised,c,expected,corr,sd in cases:
            f.write(f'{p} {1 if method=="clipped" else 2} {t:.17e} {floor:.17e} {scale:.17e} {raised}\n')
            for a in [c,expected,corr]:
                for row in a: emit(f,row)
            emit(f,sd)
    with (ROOT/'test/fixtures/multivariate_ls_reference.dat').open('w') as f:
        f.write('72\n')
        for i in range(72):
            p=1+i%5;k=1+(i//5)%5;n=p+k+5+i%37;use_t=i%2==0
            x=rng.normal(size=(n,p))
            if i%3!=0:x[:,0]=1
            y=x@rng.normal(size=(p,k))+rng.normal(size=(n,k))@rng.normal(size=(k,k)) + 0.3*rng.normal(size=(n,k))
            # Moderately heterogeneous predictor/response scales and one common extreme scale.
            x*=10.**rng.uniform(-1,1,p);y*=10.**rng.uniform(-1,1,k)
            if i%9==0: x*=1e-60;y*=1e-60
            if i%9==1: x*=1e60;y*=1e60
            u,s,vt=np.linalg.svd(x,full_matrices=False);pinv=(vt.T/s)@u.T
            b=pinv@y;err=y-x@b;df=n-p
            inv=pinv@pinv.T;sscp=err.T@err;cov=sscp/df;bcov=np.kron(cov,inv)
            se=np.sqrt(np.diag(bcov)).reshape((p,k),order='F');tv=b/se
            dist=stats.t(df) if use_t else stats.norm()
            pv=2*dist.sf(abs(tv));crit=dist.isf(.025)
            for j in range(k):
                py=OLS(y[:,j],x).fit(use_t=use_t)
                np.testing.assert_allclose(b[:,j],py.params,rtol=1e-8,atol=1e-10)
            md=np.sum(err*np.linalg.solve(cov,err.T).T,axis=1)
            r=rng.normal(size=(min(2,p*k),p*k));q=rng.normal(size=r.shape[0])
            d=r@b.ravel(order='F')-q;cv=r@bcov@r.T
            t=d[0]/np.sqrt(cv[0,0]);w=d@np.linalg.solve(cv,d);ff=w/r.shape[0]
            f.write(f'{n} {p} {k} {int(use_t)} {r.shape[0]}\n')
            for a in [x,y,b,err,x@b,cov,inv,bcov,se,tv,pv,b-crit*se,b+crit*se,r]:
                for row in a: emit(f,row)
            emit(f,md);emit(f,np.sum(u*u,axis=1));emit(f,q)
            emit(f,[t,2*dist.sf(abs(t)),ff,stats.f.sf(ff,r.shape[0],df),w,stats.chi2.sf(w,r.shape[0])])
if __name__=='__main__':main()
