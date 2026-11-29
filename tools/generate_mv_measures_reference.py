#!/usr/bin/env python3
"""Reference full-covariance KDE, paired MI, two-sample KL and binned MI."""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import gaussian_kde, rankdata
from scipy.special import logsumexp
from scipy.linalg import solve_triangular
from statsmodels.sandbox.distributions import mv_measures as upstream

ROOT = Path(__file__).resolve().parents[1]
GRID = np.array([.35,.5,.7,.85,1.,1.2,1.5,2.,2.8])
CUSTOM = np.array([.4,.75,1.1,1.8,3.2])
rng = np.random.default_rng(917203)
upstream_checks = 0

def line(f, *args):
    out = []
    for a in args:
        for v in np.asarray(a).ravel(order='F'):
            out.append(str(int(v)) if isinstance(v,(np.integer,int)) else f'{float(v):.17e}')
    f.write(' '.join(out)+'\n')

def norm(v):
    return np.sqrt(-np.expm1(-2*max(v,0)))

def kde_ref(x, method, mult, grid):
    n,d = x.shape
    kde = gaussian_kde(x.T, bw_method='silverman' if method==2 else 'scott')
    factors = kde.factor*mult*(grid if method==3 else np.array([1.]))
    # Compute deleted-component log densities independently, holding covariance fixed.
    def loo(factor):
        kde.set_bandwidth(factor)
        delta = x[:,None,:]-x[None,:,:]
        w = solve_triangular(kde.cho_cov,delta.reshape(-1,d).T,lower=True)
        logs = -0.5*np.sum(w*w,axis=0).reshape(n,n)
        np.fill_diagonal(logs,-np.inf)
        return logsumexp(logs,axis=1)-np.log(n-1)-np.sum(np.log(np.diag(kde.cho_cov)))-d/2*np.log(2*np.pi)
    scores = np.array([loo(h).mean() for h in factors]) if method==3 else np.array([])
    best = int(np.argmax(scores)) if method==3 else 0
    l = loo(factors[best]); full=kde.logpdf(x.T)
    return kde, full, l, factors, scores, int(method==3 and best in (0,len(factors)-1))

def paired_ref(x,y,method,mult,grid,loo):
    rs = [kde_ref(a,method,mult,grid) for a in (x[:,None],y[:,None],np.column_stack((x,y)))]
    i=2 if loo else 1
    vals=rs[2][i]-rs[0][i]-rs[1][i]
    return vals, [r[0].factor for r in rs], [r[-1] for r in rs]

def check_upstream(v, expected):
    global upstream_checks
    np.testing.assert_allclose(v,expected,rtol=1e-7,atol=2e-8)
    upstream_checks+=1

with open(ROOT/'test/fixtures/mv_measures_reference.dat','w') as f:
    cases=[]
    for rep in range(12):
        d=rep%4+1; n=12+rep*5
        a=rng.normal(size=(n,d))@ (np.eye(d)+.3*rng.normal(size=(d,d)))
        q=rng.normal(size=(7,d))*2+.5
        if rep in (4,7):
            a=a*np.geomspace(.03,20,d)+np.arange(d)*10
            q=q*np.geomspace(.03,20,d)+np.arange(d)*10
        for method in (1,2,3):
            for mult in (.65,1.,1.7):
                grid=CUSTOM if rep%2 else GRID
                cases.append((a,q,method,mult,grid))
    line(f,len(cases))
    for x,q,method,mult,grid in cases:
        kde,full,loo,factors,scores,boundary=kde_ref(x,method,mult,grid)
        line(f,len(x),x.shape[1],len(q),method,mult,len(grid),boundary)
        line(f,grid); line(f,x); line(f,q); line(f,kde.factor); line(f,full); line(f,loo)
        line(f,kde.logpdf(q.T))
        if method==3: line(f,factors); line(f,scores)
    print('KDE cases:',len(cases))
    cases=[]
    for rep in range(16):
        n=13+rep*4; x=rng.normal(size=n)
        mode=rep%4
        y=[.7*x, x*x, np.sin(2*x), np.zeros(n)][mode]+(.25+.2*(rep%3))*rng.normal(size=n)
        if rep in (4,11):
            x=np.round(x,1); y=np.round(y,1)
        for method in (1,2,3):
            for loo in (0,1):
                for mult in (1.,1.35):
                    cases.append((x,y,method,mult,CUSTOM if rep%2 else GRID,loo))
    line(f,len(cases))
    for x,y,method,mult,grid,loo in cases:
        vals,fac,bound=paired_ref(x,y,method,mult,grid,loo); est=vals.mean()
        line(f,len(x),method,mult,len(grid),loo); line(f,grid); line(f,x); line(f,y)
        line(f,est,norm(est)); line(f,fac); line(f,bound); line(f,vals)
        if method==1 and mult==1. and not loo:
            check_upstream(upstream.mutualinfo_kde(y,x,normed=False),est)
            if est>=0: check_upstream(upstream.mutualinfo_kde(y,x,normed=True),norm(est))
    print('Paired MI cases:',len(cases))
    cases=[]
    for rep in range(12):
        d=rep%4+1; n=15+rep*3; m=20+rep*2
        x=rng.normal(size=(n,d)); y=rng.normal(size=(m,d))@ (np.eye(d)+.2*rng.normal(size=(d,d)))+.5*(rep%3)
        if rep==10: x=x+40
        if rep==11: y=y*2
        for method in (1,2,3):
            for loo in (0,1):
                for mult in (1.,1.4): cases.append((x,y,method,mult,GRID,loo))
    line(f,len(cases))
    for x,y,method,mult,grid,loo in cases:
        rx=kde_ref(x,method,mult,grid); ry=kde_ref(y,method,mult,grid)
        vals=rx[2 if loo else 1]-ry[0].logpdf(x.T); est=vals.mean()
        line(f,len(x),len(y),x.shape[1],method,mult,len(grid),loo); line(f,grid); line(f,x); line(f,y)
        line(f,est,norm(est)); line(f,rx[0].factor,ry[0].factor); line(f,rx[-1],ry[-1]); line(f,vals)
        if method==1 and mult==1. and not loo and np.max(np.abs(vals))<500:
            check_upstream(upstream.mutualinfo_kde_2sample(y,x,normed=False),est)
            if est>=0: check_upstream(upstream.mutualinfo_kde_2sample(y,x,normed=True),norm(est))
    print('Two-sample KL cases:',len(cases))
    def width(x,k):
        if x.min()==x.max(): return np.ones(len(x),int)
        return np.minimum(k,1+np.floor(k*(x-x.min())/(x.max()-x.min())).astype(int))
    def freq(x,k): return np.ceil(k*rankdata(x,method='average')/len(x)).astype(int)
    def fd(x):
        if x.min()==x.max(): return 1
        z=x/np.max(np.abs(x)); h=2*np.diff(np.quantile(z,[.25,.75]))[0]*len(z)**(-1/3)
        return max(1,int(np.ceil(min(len(z),np.ptp(z)/h)))) if h>0 else max(1,int(np.sqrt(len(z))))
    cases=[]
    for rep in range(24):
        n=5+rep*7; x=rng.normal(size=n); y=x*x+.7*rng.normal(size=n)
        if rep%4==1: x=np.round(x);y=np.round(y)
        if rep%4==2: x=np.ones(n)
        if rep%4==3: y=np.zeros(n)
        for code in (1,2,3,4,5):
            nx,ny=2+rep%5,3+rep%4
            ex=np.linspace(x.min()-1,x.max()+1,nx+1);ey=np.linspace(y.min()-1,y.max()+1,ny+1)
            cases.append((x,y,code,nx,ny,ex,ey))
    line(f,len(cases))
    for x,y,code,nx,ny,ex,ey in cases:
        n=len(x)
        if code==1: nx=ny=max(1,int(np.sqrt(n/5))); bx=freq(x,nx);by=freq(y,ny)
        elif code==2: bx=width(x,nx);by=width(y,ny)
        elif code==3: bx=freq(x,nx);by=freq(y,ny)
        elif code==4: nx,ny=fd(x),fd(y);bx=width(x,nx);by=width(y,ny)
        else: bx=np.searchsorted(ex,x,side='right');by=np.searchsorted(ey,y,side='right')
        counts=np.zeros((ny,nx),int); np.add.at(counts,(by-1,bx-1),1)
        p=counts/n; px=p.sum(axis=0); py=p.sum(axis=1); q=py[:,None]*px[None,:]
        local=np.zeros_like(p); m=p>0;local[m]=p[m]*np.log(p[m]/q[m]);est=local.sum()
        if np.array_equal(counts*n, counts.sum(axis=1)[:,None]*counts.sum(axis=0)[None,:]):
            local[:]=0.;est=0.
        line(f,n,code,nx,ny);line(f,x);line(f,y)
        if code==5: line(f,ex);line(f,ey)
        line(f,bx);line(f,by);line(f,counts);line(f,est,norm(est));line(f,local)
        if code==2 and np.all(px>0) and np.all(py>0):
            # Upstream adds 1e-10 inside the log; allow that known bias.
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                check_upstream(upstream.mutualinfo_binned(y,x,[ny,nx],normed=False),est)
    print('Binned MI cases:',len(cases))
print('Direct upstream comparisons:',upstream_checks)
