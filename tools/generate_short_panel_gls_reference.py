#!/usr/bin/env python3
"""Independent dense GLS and Gaussian missing-residual EM references."""
from pathlib import Path
import numpy as np
from scipy import linalg, stats
import statsmodels.api as sm
from statsmodels.sandbox.panel.panel_short import ShortPanelGLS, ShortPanelGLS2

ROOT = Path(__file__).resolve().parents[1]
CASES = []
DIRECT = UPSTREAM = TWO_STEP = 0


def make_data(seed, nt, ng, pattern):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(nt, nt))
    sigma = A @ A.T / nt + np.diag(np.linspace(.3, 1.5, nt))
    y, x, g, t = [], [], [], []
    for j in range(ng):
        if pattern == 'balanced':
            take = np.arange(nt)
        elif pattern == 'prefix':
            take = np.arange(nt if j == 0 else rng.integers(1, nt+1))
        elif pattern == 'missing':
            take = np.arange(nt) if j == 0 else np.sort(rng.choice(nt, rng.integers(1, nt+1), replace=False))
        else:
            # No co-observation between time sets; covariance entries unidentified.
            take = np.arange(nt//2) if j % 2 else np.arange(nt//2, nt)
        X = np.column_stack((np.ones(nt), rng.normal(size=(nt, 2))))
        Y = X @ [0.7, -1.1, 0.4] + rng.multivariate_normal(np.zeros(nt), sigma)
        y.extend(Y[take]); x.extend(X[take]); g.extend([j*11-101]*len(take)); t.extend(7*take-30)
    y, x, g, t = map(np.asarray, (y,x,g,t))
    if pattern != 'prefix':
        ix = rng.permutation(len(y)); y,x,g,t = y[ix],x[ix],g[ix],t[ix]
    return y,x,g,t,sigma


def reference(data, known, explicit, mi, tol, shrink, ridge, cov, correction):
    global DIRECT, UPSTREAM, TWO_STEP
    y,x,g,t,sigma0 = data
    n,p = x.shape
    ng = len(np.unique(g))
    # When times are omitted, use input order separately inside each entity.
    time = t.copy()
    if not explicit:
        for label in np.unique(g):
            ii = np.flatnonzero(g == label)
            time[ii] = np.arange(1,len(ii)+1)
    times, ti = np.unique(time, return_inverse=True)
    nt = len(times)
    order = np.lexsort((time,g))
    slices = [np.flatnonzero(g[order] == label) for label in np.unique(g)]
    idx = [ti[order][rows] for rows in slices]
    pairs = np.zeros((nt,nt),dtype=int)
    for q in idx: pairs[np.ix_(q,q)] += 1
    balanced = np.all(pairs == ng)
    complete = np.all(pairs > 0)
    sigma = sigma0.copy() if known else np.eye(nt)
    initial = sigma.copy()
    xs,ys=x[order],y[order]
    history=[]; ll=[]; converged=mi==1
    dp=ds=0.
    for it in range(mi):
        # Independent reference: build the whole dense covariance, use its Cholesky.
        V = linalg.block_diag(*[sigma[np.ix_(q,q)] for q in idx])
        L = linalg.cholesky(V,lower=True)
        W = linalg.solve_triangular(L,np.column_stack((ys,xs)),lower=True)
        wy,wx = W[:,0],W[:,1:]
        beta = linalg.lstsq(wx,wy)[0]
        bread = linalg.inv(wx.T@wx)
        r = ys-xs@beta
        wr = wy-wx@beta
        ss = wr@wr
        ll.append(-np.log(np.diag(L)).sum()-n/2*(np.log(2*np.pi*ss/n)+1))
        history.append(beta.copy())
        if it:
            dp = np.max(np.abs(beta-prev_beta))/max(1.,np.max(np.abs(beta)),np.max(np.abs(prev_beta)))
            ds = np.max(np.abs(sigma-prev_sigma))/max(np.max(np.abs(sigma)),np.max(np.abs(prev_sigma)))
            if tol>0 and max(dp,ds)<=tol:
                converged=True
                break
        if it==mi-1: break
        # Use conditional expectation from the partitioned multivariate normal,
        # not the Cholesky/cross-product algorithm used by Fortran.
        update = np.zeros((nt,nt))
        em_scale = ss/n if it==0 and not known and not balanced else 1.
        for rows,q in zip(slices,idx):
            missing = np.setdiff1d(np.arange(nt),q)
            mean = np.zeros(nt);mean[q]=r[rows]
            if len(missing):
                Smo=sigma[np.ix_(missing,q)]; Soo=sigma[np.ix_(q,q)]
                B=linalg.solve(Soo,Smo.T,assume_a='pos').T
                mean[missing]=B@r[rows]
                update[np.ix_(missing,missing)]+=em_scale*(sigma[np.ix_(missing,missing)]-B@Smo.T)
            update+=np.outer(mean,mean)
        update/=ng
        prev_beta=beta.copy();prev_sigma=sigma*em_scale
        sigma=(1-shrink)*update+(shrink+ridge)*np.trace(update)/nt*np.eye(nt)
    # Compare final GLS estimates, normalized covariance and robust sandwich to statsmodels.
    smfit=sm.GLS(ys,xs,sigma=V).fit()
    np.testing.assert_allclose(beta,smfit.params,rtol=2e-10,atol=2e-10)
    np.testing.assert_allclose(bread,smfit.normalized_cov_params,rtol=2e-10,atol=2e-10)
    df=n-p; dfi=ng-1 if cov==3 else df
    if cov==0:
        covariance=bread*ss/df
        covref=smfit.cov_params()
    else:
        scores=wx*wr[:,None]
        if cov==3: scores=np.stack([scores[rows].sum(axis=0) for rows in slices])
        fac=(n/df if cov==2 else ng/(ng-1)*(n-1)/df if cov==3 and correction else 1.)
        covariance=fac*bread@(scores.T@scores)@bread
        if cov==3:
            covref=smfit.get_robustcov_results(cov_type='cluster',groups=np.unique(g[order],return_inverse=True)[1],use_correction=bool(correction)).cov_params()
        else:
            covref=smfit.get_robustcov_results(cov_type=['','HC0','HC1'][cov]).cov_params()
    np.testing.assert_allclose(covariance,covref,rtol=2e-9,atol=2e-10)
    DIRECT+=1
    if balanced and shrink==0 and ridge==0 and tol==0 and cov==0:
        upstream=ShortPanelGLS(ys,xs,g[order],sigma_i=initial).fit_iterative(maxiter=mi)
        np.testing.assert_allclose(upstream.params,beta,rtol=2e-9,atol=2e-10)
        np.testing.assert_allclose(upstream.cov_params(),covariance,rtol=2e-9,atol=2e-10)
        UPSTREAM+=1
        if mi==2 and not known:
            upstream2=ShortPanelGLS2(ys,xs,g[order]).fit()
            np.testing.assert_allclose(upstream2.params,beta,rtol=2e-9,atol=2e-10)
            TWO_STEP+=1
    se=np.sqrt(np.diag(covariance)); tv=beta/se
    dist=stats.t(dfi) if cov in (0,3) else stats.norm
    pv=2*dist.sf(abs(tv)); ci=np.column_stack((beta-dist.isf(.025)*se,beta+dist.isf(.025)*se))
    wr0=np.empty(n);wr0[order]=wr
    pred=x@beta
    CASES.append(([n,p,ng,nt,int(known),int(explicit),mi,cov,int(correction),int(converged),it+1,int(balanced),int(complete)],
        [tol,shrink,ridge,ss,ss/df,ll[-1],dp,ds],y,x,g,t,initial,times,pairs,order+1,beta,sigma,bread,covariance,se,tv,pv,ci,
        pred,y-pred,wr0,np.asarray(history).T,np.asarray(ll)))


def main():
    for seed in range(4):
        for pattern in ('balanced','prefix','missing'):
            d=make_data(288+13*seed,3+seed%3,15+seed,pattern)
            for known,mi in ((False,1),(False,2),(False,5),(True,1),(True,4)):
                for cov in range(4):
                    reference(d,known,pattern!='prefix',mi,0.,0.,0.,cov,(seed%2)==0)
    # Regularized small-sample and unidentified covariance pairs.
    for seed in range(3):
        for pattern,nt,ng in (('balanced',7,4),('missing',5,12),('disjoint',4,16)):
            d=make_data(500+seed,nt,ng,pattern)
            for known in (False,True):
                for cov in (0,3):
                    reference(d,known,True,100,1e-7,.2,.03,cov,True)
    # Explicit ordinal and unit-scale comparisons are also made in Fortran edge tests.
    out=ROOT/'test/fixtures/short_panel_gls_reference.dat'
    with out.open('w') as f:
        f.write(f'{len(CASES)}\n')
        for case in CASES:
            for a in case:
                a=np.asarray(a).ravel(order='F')
                f.write(' '.join(str(int(v)) if a.dtype.kind in 'iu' else f'{v:.17g}' for v in a)+'\n')
    print(f'{len(CASES)} reference fits; {DIRECT} direct dense statsmodels GLS checks; '
          f'{UPSTREAM} ShortPanelGLS and {TWO_STEP} ShortPanelGLS2 comparisons')
    print('Converged tolerance-driven fits:',sum(c[0][9] for c in CASES if c[1][0]>0))

if __name__=='__main__': main()
