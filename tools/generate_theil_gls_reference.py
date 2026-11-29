#!/usr/bin/env python3
"""Independent dense normal-equation reference and statsmodels legacy checks."""
from pathlib import Path
import numpy as np
from scipy import stats, optimize, linalg
from statsmodels.sandbox.regression.penalized import TheilGLS
ROOT=Path(__file__).resolve().parents[1]
METHODS=('aic','aicc','bic','cv','gcv')

def reference(y,x,r,q,p,sigma,lam,legacy,ct,use_t):
    n,k=x.shape
    L=np.linalg.cholesky(sigma)
    X=linalg.solve_triangular(L,x,lower=True); Y=linalg.solve_triangular(L,y,lower=True)
    xx=X.T@X; inv0=np.linalg.inv(xx); b0=inv0@X.T@Y
    s0=np.sum((Y-X@b0)**2)/(n-k)
    A=xx+lam*s0*r.T@np.linalg.solve(p,r); ai=np.linalg.inv(A)
    b=np.linalg.solve(A,X.T@Y+lam*s0*r.T@np.linalg.solve(p,q))
    ns=ai@xx@ai; resid=y-x@b; wr=Y-X@b; ssr=wr@wr
    smooth=np.sum((X@ai)*X,axis=1); hat=np.sum((X@ns)*X,axis=1) if legacy else smooth
    df=hat.sum(); const=int(any(np.all(x[:,j]==x[0,j]) and x[0,j]!=0 for j in range(k)))
    dfm=df-(1 if legacy else const); dfr=n-df; scale=ssr/dfr
    cs=scale*ns; cp=scale*ai; cov=cs if ct==1 else cp
    se=np.sqrt(np.diag(cov)); t=b/se
    pv=2*(stats.t.sf(np.abs(t),dfr) if use_t else stats.norm.sf(np.abs(t)))
    llf=-.5*(n*(np.log(2*np.pi)+1+np.log(ssr/n))+np.linalg.slogdet(sigma)[1])
    icdf=dfm+const if legacy else df
    aic=-2*llf+2*icdf; bic=-2*llf+np.log(n)*icdf
    base=scale if legacy else ssr/n
    aicc=np.log(base)+1+2*(1+df)/(n-df-2); gcv=base/(1-df/n)**2
    cv=np.mean(((resid if legacy else wr)/(1-hat))**2)
    delta=q-r@b0; compat=delta@np.linalg.solve(p+s0*r@inv0@r.T,delta)
    summary=np.array([s0,scale,ssr,dfm,dfr,df,smooth.sum(),df/k,llf,aic,bic,aicc,cv,gcv,compat,stats.chi2.sf(compat,len(q))])
    return b,se,t,pv,cov,cs,cp,x@b,resid,wr,hat,smooth,summary

def main():
    rng=np.random.default_rng(2772026); data=[]; upstream=0
    for i in range(12):
        n=23+3*i; k=4 if i%3==0 else 3
        x=rng.normal(size=(n,k)); covmode=i%4
        if covmode!=3: x[:,0]=1
        x[:,1]+=.35*x[:,-1]
        if covmode==0: sig=np.eye(n)
        elif covmode==1: sig=np.diag(rng.uniform(.4,2.,n))
        elif covmode==2: sig=.75*np.eye(n)
        else: sig=.55**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
        truth=rng.normal(size=k); y=x@truth+np.linalg.cholesky(sig)@rng.normal(size=n)
        rmode=i%3
        if rmode==0:
            r=np.eye(k)[1:] if covmode!=3 else np.eye(k); q=np.zeros(len(r))
        elif rmode==1:
            r=rng.normal(size=(2,k)); q=r@truth+rng.normal(scale=.4,size=2)
        else:
            r=rng.normal(size=(k+2,k)); r[-1]=r[0]+r[1]; q=r@truth+rng.normal(scale=.3,size=len(r))
        m=len(q); pmode=i%4
        if pmode==0: p=np.eye(m)
        elif pmode==1: p=np.diag(rng.uniform(.1,.8,m))
        elif pmode==2: p=.15*np.eye(m)
        else:
            a=rng.normal(size=(m,m)); p=.1*np.eye(m)+a@a.T/m
        if i in (4,7): q=q+5
        fits=[]
        for lam in (0.,.05,1.,20.,1e5):
            for legacy in (False,True):
                for ct in (1,2):
                    use_t=ct==1; ref=reference(y,x,r,q,p,sig,lam,legacy,ct,use_t)
                    if legacy:
                        up=TheilGLS(y,x,r_matrix=r,q_matrix=q,sigma_prior=p,sigma=sig).fit(lam,cov_type='sandwich' if ct==1 else 'data-prior',use_t=use_t)
                        for actual,expected in [(up.params,ref[0]),(up.bse,ref[1]),(up.tvalues,ref[2]),(up.pvalues,ref[3]),(up.cov_params(),ref[4]),(up.hatmatrix_diag,ref[10]),([up.scale,up.df_model,up.df_resid,up.llf,up.aic,up.bic,up.aicc,up.cv,up.gcv],ref[-1][[1,3,4,8,9,10,11,12,13]])]:
                            np.testing.assert_allclose(actual,expected,rtol=2e-8,atol=2e-8)
                        if covmode==0:
                            st,pv,_=up.test_compatibility()
                            np.testing.assert_allclose([np.ravel(st)[0],np.ravel(pv)[0]],ref[-1][-2:],rtol=1e-9)
                        upstream+=1
                    fits.append(((lam,int(legacy),ct,int(use_t)),ref))
        selection=[]
        if i in (0,1,3,4,6,7,9,10):
            for legacy in (False,True):
                for im,method in enumerate(METHODS):
                    idx={'aic':9,'aicc':11,'bic':10,'cv':12,'gcv':13}[method]
                    def score(lam): return reference(y,x,r,q,p,sig,lam,legacy,1,True)[-1][idx]
                    grid=np.linspace(np.log(1e-8),np.log(1e8),201); vals=np.array([score(np.exp(v)) for v in grid])
                    candidates=[(score(0.),0.),(vals[0],np.exp(grid[0])),(vals[-1],np.exp(grid[-1]))]
                    for j in range(1,len(grid)-1):
                        if vals[j]<=vals[j-1] and vals[j]<=vals[j+1] and (vals[j]<vals[j-1] or vals[j]<vals[j+1]):
                            opt=optimize.minimize_scalar(lambda v:score(np.exp(v)),bounds=(grid[j-1],grid[j+1]),method='bounded')
                            candidates.append((opt.fun,np.exp(opt.x)))
                    value,lam=min(candidates); selection.append((int(legacy),im+1,lam,value))
        data.append(((n,k,m,covmode,pmode,rmode,len(fits),len(selection)),(y,x,r,q,p,sig),fits,selection))
    def write(f,a): f.write(' '.join(f'{v:.17e}' for v in np.ravel(a,order='F'))+'\n')
    with (ROOT/'test/fixtures/theil_gls_reference.dat').open('w') as f:
        f.write(f'{len(data)}\n')
        for meta,values,fits,selection in data:
            f.write(' '.join(map(str,meta))+'\n')
            for a in values: write(f,a)
            for opts,values in fits:
                write(f,opts)
                for a in values: write(f,a)
            for a in selection: write(f,a)
    print(f'{sum(len(d[2]) for d in data)} direct reference fits; {upstream} upstream fits; {sum(len(d[3]) for d in data)} penalty-selection references')

if __name__=='__main__': main()
