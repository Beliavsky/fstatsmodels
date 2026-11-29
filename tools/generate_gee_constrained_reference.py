#!/usr/bin/env python3
"""Constrained GEE reference cases using independently fitted reduced models.

Create full designs [X + W A, W], constraints [A, I] beta = c, and
subtract W c from the original offset.  The null model is exactly the
original independently validated model. Use dense efficient cluster scores
and statsmodels' explicit constraint implementation with fixed working matrices.
"""
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import chi2
from statsmodels.genmod.generalized_estimating_equations import GEE
from threadpoolctl import threadpool_limits
import generate_gee_bias_reduced_reference as base

ROOT = Path(__file__).resolve().parents[1]

def main():
    rng = np.random.default_rng(269)
    mats = None
    original = base.reference
    def capture(fam,y,x,off,group,b,matrices):
        nonlocal mats
        mats = matrices
        return original(fam,y,x,off,group,b,matrices)
    base.reference = capture
    def cases():
        yield from base.ordinary()
        for name in ('ar1','nested','unstructured','stationary'):
            yield from base.existing(name)
    records = []
    direct = 0
    for args,labels,y,off,x,ref in cases():
        kind,fam,n,p,*_ = args
        group = labels[:,0]
        k = 1 + len(records)%2
        w = rng.normal(size=(n,k))
        a = rng.normal(scale=.3,size=(k,p))
        if len(records)%5==0:
            a[0,:] = 0 # exactly fixed coefficient
        c = rng.normal(scale=.25,size=k)
        full = np.column_stack((x+w@a,w))
        r = np.column_stack((a,np.eye(k)))
        off_full = off-w@c
        transform = np.vstack((np.eye(p),-a))
        b,cr,cn,bc,*_ = ref
        beta = np.r_[b,c-a@b]
        cr,cn,bc = [transform@v@transform.T for v in (cr,cn,bc)]
        eta = x@b+off
        mu = [lambda t:t,expit,np.exp][fam](eta)
        var = [lambda t:np.ones_like(t),lambda t:t*(1-t),lambda t:t][fam](mu)
        design=np.column_stack((x,w))*var[:,None]
        bread=np.zeros((p+k,p+k)); scores=[]
        for ix,cor in zip(base.groups_index(group),mats):
            v = cor*np.sqrt(np.outer(var[ix],var[ix]))
            sd = np.linalg.solve(v,design[ix])
            bread += design[ix].T@sd
            scores.append(sd.T@(y[ix]-mu[ix]))
        scores=np.asarray(scores)
        adj=np.linalg.solve(bread[:p,:p],bread[:p,p:])
        efficient=scores[:,p:]-scores[:,:p]@adj
        s=efficient.sum(axis=0)
        statistic=s@np.linalg.solve(efficient.T@efficient,s)
        pv=chi2.sf(statistic,k)
        # Explicit upstream restriction, at the independent working covariance.
        # Copy the inputs because upstream adds the constraint offset in place.
        # Test all three transformed covariance selections on rotating cases.
        model=GEE(y.copy(),full.copy(),group.copy(),offset=off_full.copy(),family=base.FAMILY[fam](),
                  cov_struct=base.FixedCorrelation(mats),constraint=(r,c),update_dep=False)
        typ=('robust','naive','bias_reduced')[len(records)%3]
        fit=model.fit(maxiter=500,ctol=1e-10,cov_type=typ)
        assert fit.converged
        np.testing.assert_allclose(fit.params,beta,rtol=2e-6,atol=2e-8)
        np.testing.assert_allclose(fit.cov_params(),{'robust':cr,'naive':cn,'bias_reduced':bc}[typ],rtol=2e-6,atol=2e-8)
        np.testing.assert_allclose(model.score_test_results['statistic'],statistic,rtol=2e-6,atol=2e-8)
        direct+=1
        records.append((args,k,labels,y,off_full,full,r,c,beta,cr,cn,bc,mu,statistic,pv))
    with (ROOT/'test/fixtures/gee_constrained_reference.dat').open('w') as f:
        f.write(f'{len(records)}\n')
        for args,k,labels,y,off,full,r,c,b,cr,cn,bc,mu,stat,pv in records:
            base.writevec(f,(*args,k))
            for i in range(len(y)): base.writevec(f,[*labels[i],y[i],off[i],*full[i]])
            for row in r: base.writevec(f,row)
            for v in (c,b,cr,cn,bc,mu,[stat,pv]): base.writevec(f,v)
    print(f'PASS: {len(records)} independent transformed references, {direct} explicit statsmodels constraint comparisons')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
