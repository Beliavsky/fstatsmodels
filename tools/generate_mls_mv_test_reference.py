"""Reference affine multivariate hypotheses; NumPy/SciPy and statsmodels MANOVA."""
from pathlib import Path
import warnings
import numpy as np
from scipy import linalg, stats
from statsmodels.multivariate.manova import MANOVA

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(3682026)


def reference(x, y, l, m, c):
    # Equilibrate design and responses independently for the reference fit.
    xs = np.max(np.abs(x), axis=0)
    ys = np.max(np.abs(y), axis=0)
    a, b = x / xs, y / ys
    coef = np.linalg.lstsq(a, b, rcond=None)[0]
    residual = b - a @ coef
    _, singular, vt = np.linalg.svd(a, full_matrices=False)
    inv = (vt.T / singular**2) @ vt
    ln = l / xs
    mn = m * ys[:, None]
    # Normalize row/column contrast units before matrix products.
    ls = np.max(np.abs(ln), axis=1)
    ms = np.max(np.abs(mn), axis=0)
    ln = ln / ls[:, None]
    mn = mn / ms
    d = ln @ coef @ mn - c / ls[:, None] / ms
    t = ln @ inv @ ln.T
    z = linalg.solve_triangular(linalg.cholesky(t, lower=True), d, lower=True)
    e = (residual @ mn).T @ (residual @ mn)
    h = z.T @ z
    z = linalg.solve_triangular(linalg.cholesky(e, lower=True), z.T, lower=True).T
    roots = np.linalg.svd(z, compute_uv=False)**2
    eigen = np.sort(np.pad(roots/(1+roots), (0, m.shape[1]-len(roots))))
    p, q, v = m.shape[1], l.shape[0], x.shape[0]-x.shape[1]
    s = min(p, q)
    n = (v-p-1)/2
    ll = -np.log1p(roots).sum()
    pillai = np.sum(roots/(1+roots))
    trace, roy = roots.sum(), roots.max()
    t = np.sqrt((p*p*q*q-4)/(p*p+q*q-5)) if p*p+q*q>5 else 1
    d1 = p*q
    d2 = (v-(p-q+1)/2)*t-(p*q-2)/2
    table = [[np.exp(ll), d1, d2, np.expm1(-ll/t)*d2/d1]]
    d2 = s*(v-p+s)
    table.append([pillai, d1, d2, (d2/d1)*pillai/np.sum(1/(1+roots))])
    if n > 0:
        # Rewrite the removable n=1 pole in the original approximation.
        d2 = 4+(p*q+2)*2*(2*n+1)*(n-1)/(p*q+2*n*(p+q+1)+2)
        f = d2/d1*trace/((d2-2)/(2*n))
    else:
        d2 = s*(s*n+1)
        f = d2/d1/s*trace
    table.append([trace, d1, d2, f])
    d1 = max(p,q)
    d2 = v-d1+q
    table.append([roy, d1, d2, d2/d1*roy])
    table = np.asarray(table)
    table[table[:,2]<=0,3] = np.nan
    table = np.column_stack([table, stats.f.sf(table[:,3],table[:,1],table[:,2])])
    return h*ms[:,None]*ms, e*ms[:,None]*ms, eigen, table


def make_cases():
    for i in range(72):
        p = int(RNG.integers(1,7)); k = int(RNG.integers(1,6))
        q = int(RNG.integers(1,p+1)); r = int(RNG.integers(1,k+1))
        # Exercise small residual degrees of freedom and the n=1 limit.
        n = p+r+(i % 4) if i>=60 else int(RNG.integers(max(p+k+10,25),130))
        if i>=60: k=r
        x = RNG.normal(size=(n,p))
        const = i % 3 != 0 or p==1
        if const: x[:,i % p]=1
        coef = RNG.normal(scale=.4,size=(p,k))
        y = x @ coef + RNG.normal(size=(n,k)) @ (np.eye(k)+.15*RNG.normal(size=(k,k)))
        l = RNG.normal(size=(q,p)); m = RNG.normal(size=(k,r)); c = RNG.normal(scale=.4,size=(q,r))
        if i%5==0: l=np.eye(p)[:q]
        if i%4==0: m=np.eye(k)[:,:r]
        if i%6==0: c*=0
        if i in (42,43,44):
            # Strong alternatives with roots large enough that 1-lambda loses precision.
            c += 1e9*RNG.normal(size=c.shape)
        if 45<=i<60:
            sx=10.**RNG.uniform(-45,45,size=p); sy=10.**RNG.uniform(-45,45,size=k)
            sl=10.**RNG.uniform(-30,30,size=q); sm=10.**RNG.uniform(-30,30,size=r)
            x*=sx; y*=sy
            l*=sx; l*=sl[:,None]; m/=sy[:,None]; m*=sm; c*=sl[:,None]*sm
        yield x,y,l,m,c, const, i%p if const else -1


def main():
    cases=list(make_cases())
    direct=0
    dest=ROOT/'test/fixtures/mls_mv_test_reference.dat'
    with dest.open('w') as f:
        def mat(a):
            a=np.asarray(a)
            np.savetxt(f,np.atleast_2d(a),fmt='%.17e')
        f.write(f'{len(cases)}\n')
        for i,(x,y,l,m,c,const,ci) in enumerate(cases):
            n,p=x.shape; k=y.shape[1]; q=l.shape[0]; r=m.shape[1]
            h,e,eigen,table=reference(x,y,l,m,c)
            if i<42 and k>1:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    out=MANOVA(y,x).mv_test([('hyp',l,m,c)]).results['hyp']
                np.testing.assert_allclose(out['H'],h,rtol=1e-8,atol=1e-9)
                np.testing.assert_allclose(out['E'],e,rtol=1e-8,atol=1e-9)
                np.testing.assert_allclose(out['stat'].to_numpy(dtype=float),table,rtol=1e-7,atol=1e-9)
                direct+=1
            f.write(f'{n} {p} {k} {q} {r} {ci+1}\n')
            for a in (x,y,l,m,c,h,e,eigen,table): mat(a)
            # Default per-column hypotheses.
            for j in range(p):
                mat(reference(x,y,np.eye(p)[j:j+1],np.eye(k),np.zeros((1,k)))[3])
    print(f'{len(cases)} datasets, {direct} direct Python MANOVA comparisons')


if __name__=='__main__':
    main()
