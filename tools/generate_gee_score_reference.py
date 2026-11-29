#!/usr/bin/env python3
"""Dense score-test references; only the null model is fitted."""
from pathlib import Path
import numpy as np
from scipy.special import expit
from scipy.stats import chi2
from statsmodels.genmod.generalized_estimating_equations import GEE
from threadpoolctl import threadpool_limits
import generate_gee_bias_reduced_reference as base
ROOT = Path(__file__).resolve().parents[1]

def main():
    rng = np.random.default_rng(267)
    matrices = None
    original = base.reference
    def capture(fam,y,x,off,group,b,mats):
        nonlocal matrices
        matrices = mats
        return original(fam,y,x,off,group,b,mats)
    base.reference = capture
    def cases():
        yield from base.ordinary()
        for name in ('ar1','nested','unstructured','stationary'):
            yield from base.existing(name)
    records = []
    for args,labels,y,off,x,ref in cases():
        kind,fam,n,p,*_ = args
        group = labels[:,0]
        ix = base.groups_index(group)
        q = min(1+len(records)%3,len(ix)-1)
        z = rng.normal(size=(n,q))
        beta = ref[0]
        eta = x@beta+off
        mu = [lambda t:t,expit,np.exp][fam](eta)
        var = [lambda t:np.ones_like(t),lambda t:t*(1-t),lambda t:t][fam](mu)
        d = np.column_stack((x,z))*var[:,None]
        bread = np.zeros((p+q,p+q))
        scores = []
        for i,r in zip(ix,matrices):
            V = r*np.sqrt(np.outer(var[i],var[i]))
            solved = np.linalg.solve(V,d[i])
            bread += d[i].T@solved
            scores.append(solved.T@(y[i]-mu[i]))
        scores = np.asarray(scores)
        a = np.linalg.solve(bread[:p,:p],bread[:p,p:])
        eff = scores[:,p:]-scores[:,:p]@a
        s = eff.sum(axis=0)
        stat = float(s@np.linalg.solve(eff.T@eff,s))
        null = GEE(y,x,group,offset=off,family=base.FAMILY[fam](),
                   cov_struct=base.FixedCorrelation(matrices),update_dep=False)
        fit = null.fit(start_params=beta,maxiter=100,ctol=1e-10)
        assert fit.converged
        full = GEE(y,np.column_stack((x,z)),group,offset=off,family=base.FAMILY[fam](),
                   cov_struct=base.FixedCorrelation(matrices),update_dep=False)
        actual = full.compare_score_test(fit)
        np.testing.assert_allclose(actual['statistic'],stat,rtol=3e-7,atol=3e-8)
        np.testing.assert_allclose(actual['p-value'],chi2.sf(stat,q),rtol=3e-7,atol=3e-8)
        assert actual['df']==q
        records.append((n,q,z,stat,chi2.sf(stat,q)))
    with (ROOT/'test/fixtures/gee_score_reference.dat').open('w') as f:
        f.write(f'{len(records)}\n')
        for n,q,z,stat,pvalue in records:
            f.write(f'{n} {q}\n')
            for row in z: base.writevec(f,row)
            base.writevec(f,[stat,pvalue])
    print(f'PASS: {len(records)} independent dense references and direct statsmodels comparisons')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
