#!/usr/bin/env python3
"""Independent dense dummy/GLS references, including direct statsmodels comparisons."""
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.sandwich_covariance import cov_cluster, cov_cluster_2groups

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(286)
cases = []
direct = 0

def dummy(g):
    u, ix, counts = np.unique(g, return_inverse=True, return_counts=True)
    return np.eye(len(u))[ix], ix, counts, u

def cluster_cov(scores, bread, g, df, correct):
    d, _, counts, _ = dummy(g)
    s = d.T @ scores
    v = bread @ (s.T @ s) @ bread
    G = len(counts)
    if correct:
        v *= G/(G-1)*(len(g)-1)/df
    return v

def ref(y, X, g, t, mode, effect, cov, correction, weighted=False, variances=None):
    global direct
    n, k = X.shape
    Dg, gi, gc, gu = dummy(g)
    Dt, ti, tc, tu = dummy(t)
    D, index, counts, labels = (Dt, ti, tc, tu) if effect == 2 else (Dg, gi, gc, gu)
    N, rankfe, components = n, 0, 0
    active = np.arange(k)
    sy, sx = y.copy(), X.copy()
    fit_y, fit_x = y.copy(), X.copy()
    ve, vu, trunc = -1., -1., False
    theta = np.empty(0)
    if mode == 2:
        fit_y = (D.T @ y)/counts
        fit_x = (D.T @ X)/counts[:,None]
        w = np.sqrt(counts) if weighted else np.ones(len(counts))
        sx, sy = fit_x*w[:,None], fit_y*w
        N = len(counts)
    elif mode == 3:
        if effect == 3:
            D = np.column_stack([Dg, Dt])
        Q, R, piv = la.qr(D, pivoting=True, mode='economic')
        rankfe = np.linalg.matrix_rank(D)
        D = D[:,piv[:rankfe]]
        Q = Q[:,:rankfe]
        if effect == 3:
            components = Dg.shape[1] + Dt.shape[1] - rankfe
        sx = X-Q@(Q.T@X)
        sy = y-Q@(Q.T@y)
        active = np.flatnonzero(np.max(np.abs(sx),axis=0) > 1e-9*np.maximum(np.max(np.abs(X),axis=0),1e-300))
        sx = sx[:,active]
    elif mode == 4:
        if variances is None:
            WX = X-D@((D.T@X)/counts[:,None])
            WY = y-D@((D.T@y)/counts)
            ix = np.flatnonzero(np.max(np.abs(WX),axis=0)>1e-9*np.maximum(np.max(np.abs(X),axis=0),1e-300))
            beta = np.linalg.lstsq(WX[:,ix],WY,rcond=None)[0]
            vu = np.sum((WY-WX[:,ix]@beta)**2)/(n-len(counts)-np.linalg.matrix_rank(WX[:,ix]) if len(ix) else n-len(counts))
            BX = (D.T@X)/counts[:,None]
            BY = (D.T@y)/counts
            M = np.eye(len(counts))-BX@np.linalg.pinv(BX)
            ve = (np.sum((M@BY)**2)-vu*np.trace(M@np.diag(1/counts)))/(len(counts)-k)
            trunc = ve<0
            ve=max(0,ve)
        else:
            ve,vu=variances
        theta=1-np.sqrt(vu/(vu+counts*ve))
        omega=vu*np.eye(n)+ve*(D@D.T)
        # Symmetric whitening; different from the Fortran's group-mean formula.
        eig,U=la.eigh(omega)
        W=(U*np.sqrt(vu/eig))@U.T
        sx,sy=W@X,W@y
    p=len(active)
    df=N-rankfe-p
    assert df>0 and np.linalg.matrix_rank(sx)==p
    beta=np.linalg.lstsq(sx,sy,rcond=None)[0]
    bread=np.linalg.inv(sx.T@sx)
    r=sy-sx@beta
    ssr=r@r
    scale=vu if mode==4 else ssr/df
    if mode==3:
        resid=r
        fitted=y-r
        effect_fit=fitted-X[:,active]@beta
    else:
        fitted=fit_x@beta
        resid=fit_y-fitted
        effect_fit=np.empty(0)
    if mode==4:
        scores=(vu*la.solve(omega,X,assume_a='pos'))*resid[:,None]
    else:
        scores=sx*r[:,None]
    dfi=df
    if cov==0:
        V=scale*bread
    elif cov in (1,2):
        V=bread@(scores.T@scores)@bread
        if cov==2: V*=N/df
    else:
        pair=np.unique(np.column_stack([g,t]),axis=0,return_inverse=True)[1]
        if cov==3:
            V=cluster_cov(scores,bread,g,df,correction); dfi=len(gc)-1
        elif cov==4:
            V=cluster_cov(scores,bread,t,df,correction); dfi=len(tc)-1
        else:
            V=cluster_cov(scores,bread,g,df,correction)+cluster_cov(scores,bread,t,df,correction)-cluster_cov(scores,bread,pair,df,correction)
            dfi=min(len(gc),len(tc))-1
    # Direct statsmodels comparisons on full dummy model, not demeaned slopes.
    if mode==3:
        full=sm.OLS(y,np.column_stack([D,X[:,active]])).fit()
        np.testing.assert_allclose(full.params[-p:],beta,rtol=1e-8,atol=1e-8)
        np.testing.assert_allclose(full.resid,resid,rtol=1e-8,atol=1e-8)
        if cov==0:
            vsm=full.cov_params()
        elif cov in (1,2):
            vsm=full.cov_HC0 if cov==1 else full.cov_HC1
        elif cov==3:
            vsm=cov_cluster(full,g,use_correction=correction)
        elif cov==4:
            vsm=cov_cluster(full,t,use_correction=correction)
        else:
            vsm=cov_cluster_2groups(full,g,t,use_correction=correction)[0]
        np.testing.assert_allclose(vsm[-p:,-p:],V,rtol=1e-7,atol=1e-8)
        direct+=1
    elif mode==4:
        full=sm.GLS(y,X,sigma=omega).fit()
        np.testing.assert_allclose(full.params,beta,rtol=1e-8,atol=1e-8)
        if cov==0: np.testing.assert_allclose(full.normalized_cov_params,V,rtol=1e-8,atol=1e-8)
        direct+=1
    else:
        full=sm.OLS(sy,sx).fit()
        np.testing.assert_allclose(full.params,beta,rtol=1e-8,atol=1e-8)
        if cov==0: vsm=full.cov_params()
        elif cov==1: vsm=full.cov_HC0
        elif cov==2: vsm=full.cov_HC1
        elif cov==3: vsm=cov_cluster(full,g,use_correction=correction)
        elif cov==4: vsm=cov_cluster(full,t,use_correction=correction)
        else: vsm=cov_cluster_2groups(full,g,t,use_correction=correction)[0]
        np.testing.assert_allclose(vsm,V,rtol=1e-7,atol=1e-8)
        direct+=1
    bse=np.sqrt(np.maximum(np.diag(V),0))
    use_t=cov==0 or cov>=3
    pval=np.full(p,-1.)
    ci=np.full((p,2),-999.)
    mask=np.diag(V)>0
    q=stats.t.ppf(.975,dfi) if use_t else stats.norm.ppf(.975)
    pval[mask]=2*(stats.t.sf(np.abs(beta[mask]/bse[mask]),dfi) if use_t else stats.norm.sf(np.abs(beta[mask]/bse[mask])))
    ci[mask]=np.column_stack([beta[mask]-q*bse[mask],beta[mask]+q*bse[mask]])
    cases.append((y,X,g,t,(mode,effect,cov,int(correction),int(weighted),int(variances is not None)),
                  variances or (0.,1.),(N,p,rankfe,components,df,dfi,int(trunc)),active+1,
                  (ssr,scale,ve,vu),beta,V,bread,resid,fitted,r,effect_fit,theta,pval,ci))

def grid(y,X,g,t,random_ok=True):
    for mode,effect in [(1,1),(2,1),(2,2),(3,1),(3,2),(3,3)]:
        for cov in range(3 if mode==2 else 6):
            for correct in ([False,True] if cov>=3 else [True]):
                ref(y,X,g,t,mode,effect,cov,correct)
        if mode==2:
            for cov in range(3):ref(y,X,g,t,mode,effect,cov,True,weighted=True)
    if random_ok:
        for effect in (1,2):
            for cov in range(6):
                for var in (None,(0.8,0.45),(0.,1.7)):
                    ref(y,X,g,t,4,effect,cov,True,variances=var)

# Balanced, unbalanced, repeated entity/time cells, disconnected components.
for design in range(4):
    g,t=np.meshgrid(np.arange(12),np.arange(8),indexing='ij')
    g,t=g.ravel(),t.ravel()
    if design==1:
        keep=RNG.random(len(g))>.28; g,t=g[keep],t[keep]
    if design==2:
        keep=(g<6)==(t<4);g,t=g[keep],t[keep]
        g=np.r_[g,g[:7]];t=np.r_[t,t[:7]]
    if design==3:
        keep=RNG.random(len(g))>.18;g,t=g[keep],t[keep]
    n=len(g)
    X=np.column_stack([np.ones(n),RNG.normal(size=n)+.3*g, RNG.normal(size=n)+.4*t])
    y=X@np.array([.4,1.2,-.8])+RNG.normal(size=12)[g]*.8+RNG.normal(size=8)[t]*.45+RNG.normal(size=n)*.55
    if design==3: # deliberately small between variation -> zero random variance estimate sometimes
        y=X@np.array([.4,1.2,-.8])+RNG.normal(size=n)
    order=RNG.permutation(n)
    grid(y[order],X[order],(g*131-1000)[order],(t*27+73)[order])

# Absorbed regressors specific to each effect dimension, no assumption of sorted observations.
g,t=np.meshgrid(np.arange(10),np.arange(7),indexing='ij');g,t=g.ravel(),t.ravel();n=len(g)
X=np.column_stack([np.ones(n),g,t,RNG.normal(size=n)])
y=.4+g*.2-t*.1+X[:,-1]*.7+RNG.normal(size=n)
for effect in (1,2,3):
    for cov in range(6):ref(y,X,g,t,3,effect,cov,True)
# Known variance and time-invariant design, including all within columns absorbed.
X=np.column_stack([np.ones(n),g]);y=.4+g*.2+RNG.normal(size=n)
for cov in range(6):ref(y,X,g,t,4,1,cov,True)

# A linear combination is absorbed by within estimation but RE remains identified.
# The between design is full rank thanks to entity offsets.
X=np.column_stack([np.ones(n),RNG.normal(size=n)])
X=np.column_stack([X,X[:,1]+g])
y=X@np.array([.3,.8,-.4])+RNG.normal(size=n)
for cov in range(6):ref(y,X,g,t,4,1,cov,True)

# Real dataset from statsmodels. Avoid too-large repeated dense GLS work.
data=sm.datasets.grunfeld.load_pandas().data
X=np.column_stack([np.ones(len(data)),data.value,data.capital]);y=data.invest.to_numpy();g=np.unique(data.firm,return_inverse=True)[1];t=data.year.to_numpy(int)
for mode,effect in [(1,1),(2,1),(3,1),(3,2),(3,3),(4,1)]:
    for cov in ([0,1,2] if mode==2 else [0,3,5]):ref(y,X,g,t,mode,effect,cov,True)

path=ROOT/'test'/'fixtures'/'panel_regression_reference.dat'
with path.open('w') as f:
    def line(a,integer=False):
        a=np.asarray(a).ravel();f.write(' '.join(str(int(v)) if integer else f'{v:.17e}' for v in a)+'\n')
    line([len(cases)],True)
    for y,X,g,t,opts,var,info,active,scalars,beta,V,bread,resid,fitted,r,ef,theta,pval,ci in cases:
        line([len(y),X.shape[1],*opts],True);line(var)
        for i in range(len(y)):
            line([g[i],t[i]],True);line([y[i],*X[i]])
        line(info,True);line(active,True);line(scalars);line(beta)
        for a in [V,bread]:
            for row in a:line(row)
        for a in [resid,fitted,r,pval]:line(a)
        for row in ci:line(row)
        if len(ef):line(ef)
        if len(theta):line(theta)
print(f'{len(cases)} reference fits; {direct} direct statsmodels comparisons; {path.stat().st_size} bytes')
