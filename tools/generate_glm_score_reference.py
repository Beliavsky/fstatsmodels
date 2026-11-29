#!/usr/bin/env python3
"""Independent SVD/score and covariance references, with statsmodels cross-checks."""
from pathlib import Path
import numpy as np
from scipy.linalg import null_space, orth
from scipy.optimize import root
from scipy.special import expit
from scipy.stats import chi2
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(257)
rows = []
direct = 0

def line(f, a):
    a = np.asarray(a).ravel(order='F')
    if a.size:
        f.write(' '.join(f'{v:.17g}' for v in a) + '\n')

for family_code in (1, 2):
    inverse = expit if family_code == 1 else np.exp
    fam = sm.families.Binomial() if family_code == 1 else sm.families.Poisson()
    for i in range(40):
        n = 70 + 7*(i % 6)
        k = 4
        x = np.column_stack([np.ones(n), rng.normal(size=(n,k-1))])
        extra = rng.normal(size=(n, 1+i%3))
        offset = rng.uniform(-0.5,0.5,n) if i % 2 == 0 else np.zeros(n)
        insert = i%2
        mode = int(i >= 20)
        r = np.empty((0,k)); q = np.empty(0)
        if mode:
            m = 1 + i%3
            r = rng.normal(size=(m,k))
            q = r@rng.normal(scale=.18,size=k)
            if i in (32,33):
                r = np.vstack([r,2*r[0],np.zeros(k)])
                q = np.r_[q,2*q[0],0.]
            if i in (34,35):
                r = np.eye(k); q = rng.normal(scale=.18,size=k)
            if i in (36,37,38,39):
                # Test equality restrictions and additional columns jointly.
                pass
            else:
                extra = np.empty((n,0))
        elif i in (16,17):
            # Redundant test columns and one nuisance column.
            extra = np.column_stack([extra,extra[:,0],x[:,1]])
        elif i in (18,19):
            # Fully specified null (no nuisance columns).
            x=np.empty((n,0)); k=0; insert=0; r=np.empty((0,0))
        if mode:
            z = null_space(r)
            b0 = np.linalg.lstsq(r,q,rcond=1e-12)[0]
        else:
            z = np.eye(k); b0 = np.zeros(k)
        nuisance = x@z
        full = np.column_stack([x,extra])
        if not mode:
            alternative=extra
        else:
            alternative=full
        fixed=offset+x@b0
        true_mu = inverse(offset+full@rng.normal(scale=.3,size=full.shape[1]))
        y = rng.binomial(1,true_mu) if family_code==1 else rng.poisson(true_mu)
        def gradient(theta):
            return nuisance.T@(y-inverse(fixed+nuisance@theta))
        if z.shape[1]:
            sol=root(gradient,np.zeros(z.shape[1]),tol=1e-11)
            assert np.linalg.norm(gradient(sol.x))<1e-7
            beta=b0+z@sol.x
        else:
            beta=b0
        mu=inverse(offset+x@beta)
        v=mu*(1-mu) if family_code==1 else mu
        w=np.sqrt(v)
        u=orth(w[:,None]*nuisance,rcond=1e-12)
        h=w[:,None]*alternative
        h=h-u@(u.T@h)
        # SVD of the residual design gives an independent orthogonal basis.
        a=orth(h,rcond=1e-12)
        obs=a*((y-mu)/w)[:,None]
        s=obs.sum(0)
        c=obs.T@obs
        centered=obs-obs.mean(0)
        c2=centered.T@centered*n/(n-1)
        vals=np.array([s@s,s@np.linalg.solve(c,s),s@np.linalg.solve(c2,s)])
        df=len(s)
        assert df>0
        if (not mode and i<16) or (mode and 20<=i<32):
            mod=sm.GLM(y,x,family=fam,offset=offset)
            f=mod.fit_constrained((r,q),tol=1e-12) if mode else mod.fit(tol=1e-12)
            np.testing.assert_allclose(f.params,beta,rtol=1e-7,atol=1e-8)
            kwargs={} if mode else {'exog_extra':extra}
            for label,target in [('nonrobust',vals[0]),('HC0',vals[2])]:
                stat,pvalue,d=f.score_test(cov_type=label,**kwargs)
                np.testing.assert_allclose(np.asarray(stat).item(),target,rtol=1e-7,atol=1e-8)
                np.testing.assert_allclose(np.asarray(pvalue).item(),chi2.sf(target,df),rtol=1e-7,atol=1e-8)
                assert d==df
                direct+=1
        rows.append((n,k,extra.shape[1],r.shape[0],family_code,insert,mode,nuisance.shape[1],df,
                     y,x,extra,r,q,offset,beta,mu,nuisance,vals,chi2.sf(vals,df)))
path=ROOT/'test'/'fixtures'/'glm_score_reference.dat'
with path.open('w') as f:
    f.write(f'{len(rows)}\n')
    for row in rows:
        f.write(' '.join(map(str,row[:9]))+'\n')
        for a in row[9:]:line(f,a)
print(f'{len(rows)} reference datasets, {direct} direct statsmodels statistic/p-value comparisons')
