#!/usr/bin/env python3
"""Reference cases for categorical contrasts and full-cell two-way OLS.

Requires NumPy, SciPy and statsmodels. The obsolete upstream contrast_product
and groupmean_d Python indexing expressions are not executed; their component
matrices are reproduced by Kronecker products and normalized group sums.
"""
from pathlib import Path
import numpy as np
import statsmodels.api as sm
from statsmodels.sandbox.stats import contrast_tools as ct

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/contrast_tools_reference.dat'
rng = np.random.default_rng(781316)
covs = ['nonrobust', 'HC0', 'HC1', 'HC2', 'HC3']
cases = []
nested = []
upstream_checks = 0

for n1,n2 in [(2,2),(2,4),(3,2),(3,3),(4,2),(4,3),(5,2),(5,4)]:
    k = n1*n2
    # Deliberately noncontiguous and negative level identifiers.
    levels1 = np.sort(rng.choice(np.arange(-600,601),n1,replace=False))
    levels2 = np.sort(rng.choice(np.arange(-800,801),n2,replace=False))
    a = ct.contrast_all_one(n1)
    b = ct.contrast_all_one(n2)
    ap = ct.contrast_allpairs(n1)
    bp = ct.contrast_allpairs(n2)
    c1, c2 = np.kron(-a,np.eye(n2)), np.kron(np.eye(n1),-b)
    p1, p2 = np.kron(-ap,np.eye(n2)), np.kron(np.eye(n1),-bp)
    m1 = np.kron(-a,np.ones((1,n2))/n2)
    m2 = np.kron(np.ones((1,n1))/n1,-b)
    ci = np.kron(a,b)
    assert np.linalg.matrix_rank(ci) == (n1-1)*(n2-1)
    for unbalanced in [False,True]:
        counts = rng.integers(3,11,size=k) if unbalanced else np.full(k,5)
        cell = np.repeat(np.arange(k),counts)
        cell = rng.permutation(cell)
        n = len(cell)
        f1,f2 = levels1[cell//n2],levels2[cell%n2]
        d1 = (f1[:,None]==levels1).astype(float)
        d2 = (f2[:,None]==levels2).astype(float)
        ud1,_=ct.dummy_1d(f1,varname='a')
        ud2,_=ct.dummy_1d(f2,varname='b')
        np.testing.assert_array_equal(d1,ud1)
        np.testing.assert_array_equal(d2,ud2)
        full=np.eye(k)[cell]
        df=np.column_stack((np.ones(n),d1[:,1:],d2[:,1:],
                            (d1[:,1:,None]*d2[:,None,1:]).reshape(n,-1)))
        dl=np.column_stack((np.ones(n),d1[:,:-1],d2[:,:-1],
                            (d1[:,:-1,None]*d2[:,None,:-1]).reshape(n,-1)))
        for mode,d in [('full',full),('drop-first',df),('drop-last',dl)]:
            np.testing.assert_array_equal(ct.dummy_product(d1,d2,mode),d)
        ut=ct.DummyTransform(full,df)
        np.testing.assert_allclose(ut.dot_right(full),df,atol=1e-12)
        np.testing.assert_allclose(ut.inv_dot_right(df),full,atol=1e-12)
        upstream_checks+=7
        cd=np.zeros((k,k)); cd[cell]=df  # repeated rows are identical
        cinv=np.linalg.inv(cd)
        for icov,cov in enumerate(covs):
            # Distinct effects and unequal variances, with and without interaction.
            mu = rng.normal(size=n1)[:,None]+rng.normal(size=n2)[None,:]
            if (icov+int(unbalanced))%2: mu+=rng.normal(size=(n1,n2))*.7
            sigma = .3+1.7*rng.random(k)
            y=mu.ravel()[cell]+rng.normal(size=n)*sigma[cell]
            use_t=cov=='nonrobust'
            fit=sm.OLS(y,full).fit(cov_type=cov,use_t=use_t)
            fitdf=sm.OLS(y,df).fit(cov_type=cov,use_t=use_t)
            expected_means=np.bincount(cell,weights=y)/counts
            np.testing.assert_allclose(fit.params,expected_means,atol=1e-12)
            np.testing.assert_allclose(cd@fitdf.params,fit.params,atol=1e-12)
            np.testing.assert_allclose(cd@fitdf.cov_params()@cd.T,fit.cov_params(),atol=1e-12)
            np.testing.assert_allclose(fitdf.fittedvalues,fit.fittedvalues,atol=1e-12)
            # Compare independent t-statistics and F tests from cell-means OLS.
            def row_tests(c):
                t=fit.t_test(c)
                return np.column_stack([np.ravel(t.effect),np.ravel(t.sd),
                                        np.ravel(t.tvalue),np.ravel(t.pvalue)])
            def joint(c):
                t=fit.f_test(c)
                return np.array([float(t.fvalue),float(t.pvalue),float(t.df_num),float(t.df_denom)])
            cases.append((n,n1,n2,icov,[f1,f2,levels1,levels2,counts,y,d1,d2,full,df,dl,
                ap,a,ct.contrast_diff_mean(n1),c1,c2,p1,p2,m1,m2,ci,cd,cinv,
                fit.params,fit.cov_params(),fitdf.params,fitdf.cov_params(),
                np.array([fit.ssr,fit.scale,fit.df_resid,fitdf.rsquared]),
                row_tests(c1),row_tests(c2),row_tests(p1),row_tests(p2),row_tests(ci),
                joint(ci),joint(m1),joint(m2)]))
            upstream_checks+=2

# Nested designs with one child per parent permitted, including unsorted rows
# and interleaved child columns. Check full rank and equivalence independently.
for it in range(48):
    n1=1+it%5
    children=rng.integers(1,5,n1)
    n2=int(children.sum())
    parents=np.repeat(np.arange(n1),children)
    parents=parents[rng.permutation(n2)]
    counts=rng.integers(1,6,n2)
    child=rng.permutation(np.repeat(np.arange(n2),counts))
    n=len(child)
    d1=np.eye(n1)[parents[child]]
    d2=np.eye(n2)[child]
    df_cols=[j for j in range(n2) if j!=np.flatnonzero(parents==parents[j])[0]]
    dl_cols=[j for j in range(n2) if j!=np.flatnonzero(parents==parents[j])[-1]]
    df=np.column_stack((np.ones(n),d1[:,1:],d2[:,df_cols]))
    dl=np.column_stack((np.ones(n),d1[:,:-1],d2[:,dl_cols]))
    assert np.linalg.matrix_rank(df)==n2 and np.linalg.matrix_rank(dl)==n2
    x=rng.normal(size=(n,3))
    w=np.exp(rng.normal(size=(n,n1)))
    gm=x.T@w/w.sum(axis=0)
    nested.append((n,n1,n2,[d1,d2,df,dl,x,w,gm]))

def write_array(f,v):
    v=np.asarray(v).ravel(order='F')
    f.write(' '.join(str(int(x)) for x in v)+'\n' if np.issubdtype(v.dtype,np.integer)
            else ' '.join(f'{x:.17e}' for x in v)+'\n')
with OUT.open('w') as f:
    f.write(f'{len(cases)} {len(nested)}\n')
    for n,n1,n2,icov,arrays in cases:
        f.write(f'{n} {n1} {n2} {icov}\n')
        for x in arrays:write_array(f,x)
    for n,n1,n2,arrays in nested:
        f.write(f'{n} {n1} {n2}\n')
        for x in arrays:write_array(f,x)
print(f'{len(cases)} factorial fits, {len(nested)} nested encodings, {upstream_checks} upstream checks')
