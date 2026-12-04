"""Independent deleted-cluster OLS/WLS reference for the statsmodels 0.15 API.
Requires numpy, scipy and statsmodels (tested with 0.14.6, whose OLS/WLS
fits supply explicit refits; the new covariance API need not be installed).
"""
from pathlib import Path
import numpy as np
import statsmodels.api as sm
from scipy import stats

rng = np.random.default_rng(173812)
cases = []
for i in range(120):
    n = int(rng.integers(28, 105))
    k = int(rng.integers(1, 6))
    g = int(rng.integers(k+3, min(n-3, 22)))
    if i % 10 == 0:
        g = n
    labels = np.resize(np.arange(g), n)
    rng.shuffle(labels)
    labels = labels * 19327 - 109981
    x = rng.normal(size=(n, k))
    intercept = i % 4 != 0
    if intercept:
        x[:, 0] = 1
    y = x @ rng.normal(size=k) + rng.normal(size=n) * (0.5 + abs(x[:, -1]))
    y += rng.normal(size=g)[np.unique(labels, return_inverse=True)[1]]
    weighted = i % 2 == 0
    w = np.exp(rng.uniform(-4, 4, size=n)) if weighted else np.ones(n)
    # Uniform scaling of weights does not alter coefficients or jackknife covariance.
    if weighted and i % 12 == 0:
        w *= 1e60 if i % 24 == 0 else 1e-60
    cases.append((x, y, w, labels, weighted, intercept))
# Concentrated leverage in a single cluster, without losing identification.
for i in range(8):
    n, k, g = 48, 3, 8
    labels = np.repeat(np.arange(g), n//g)
    x = np.column_stack([np.ones(n), rng.normal(size=n), rng.normal(size=n)])
    x[labels != 0, 2] *= 10.**(-3-i%3)
    y = x @ np.array([0.2, -0.5, 0.3]) + rng.normal(size=n)
    w = np.exp(rng.uniform(-1, 1, n)) if i%2 else np.ones(n)
    cases.append((x, y, w, labels, bool(i%2), True))
# Intercept-only and two clusters; extremely sparse labels.
for i in range(4):
    x=np.ones((16,1)); y=rng.normal(size=16); w=np.exp(rng.normal(size=16))
    labels=np.repeat([-2147483647,2147483647],8)
    cases.append((x,y,w,labels,True,True))

path = Path(__file__).resolve().parents[1] / 'test/fixtures/cluster_jackknife_reference.dat'
with path.open('w') as f:
    def row(a):
        f.write(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel())+'\n')
    f.write(f'{len(cases)}\n')
    for x,y,w,labels,weighted,intercept in cases:
        n,k=x.shape; groups=np.unique(labels); g=len(groups)
        def fit(mask):
            if weighted:
                return sm.WLS(y[mask],x[mask],weights=w[mask]).fit()
            return sm.OLS(y[mask],x[mask]).fit()
        full=fit(np.ones(n,dtype=bool)); beta=full.params
        deleted=np.array([fit(labels!=group).params for group in groups])
        f.write(f'{n} {k} {g} {int(weighted)} {int(intercept)}\n')
        for i in range(n):
            f.write(f'{labels[i]} '); row(np.r_[y[i], w[i], x[i]])
        row(beta)
        for typ in range(2):
            centered=deleted-(beta if typ==0 else deleted.mean(axis=0))
            for correction in range(2):
                for dfcorr in range(2):
                    use_t = (typ+dfcorr+correction)%2 == 0
                    df=g-1 if dfcorr else n-k
                    c=centered.T@centered*((g-1)/g if correction else 1.)
                    se=np.sqrt(np.diag(c)); t=beta/se
                    dist=stats.t(df) if use_t else stats.norm
                    pv=2*dist.sf(abs(t)); ci=np.column_stack([beta-dist.ppf(.975)*se,beta+dist.ppf(.975)*se])
                    f.write(f'{int(use_t)}\n')
                    for r in c: row(r)
                    row(se); row(t); row(pv)
                    for r in ci: row(r)
                    # A joint F test of all nonconstant coefficients, when nonsingular.
                    j=int(intercept); cv=c[j:,j:]; b=beta[j:]
                    if len(b)>0 and np.linalg.cond(cv)<1e10:
                        fv=float(b@np.linalg.solve(cv,b)/len(b)); fp=stats.f.sf(fv,len(b),df)
                    else:
                        fv=-1.; fp=-1.
                    row([fv,fp])
print(f'{len(cases)} reference datasets -> {path.name}')
