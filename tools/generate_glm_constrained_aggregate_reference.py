#!/usr/bin/env python3
"""Check constrained prediction aggregation using existing independent fit fixtures.

The full-coordinate reference uses the fitted covariance, independent of the
Fortran null-space implementation. Direct statsmodels checks use supplied
reference coefficients and covariance, including fully fixed models.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import norm
from statsmodels.genmod.generalized_linear_model import GLM, GLMResults
from statsmodels.genmod.families import links as L
from generate_glm_constrained_prediction_reference import cases, FAMILIES, links

ROOT = Path(__file__).resolve().parents[1]


def generate():
    direct = configurations = 0
    with warnings.catch_warnings(), (ROOT/'test/fixtures/glm_constrained_aggregate_reference.dat').open('w') as out:
        warnings.simplefilter('ignore')
        for full in (False, True):
            items = list(cases(full)); out.write(f'{len(items)}\n')
            for fam, name, mode, vp, lp, nb, y, x, off, b, cov, scale in items:
                lk = L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=nb) if name=='negative_binomial' else links[name]()
                kw = {'alpha':nb} if fam=='negative_binomial' else {'var_power':vp} if fam=='tweedie' else {}
                family = FAMILIES[fam](link=lk, **kw)
                res = GLMResults(GLM(y,x,family=family),b,cov/scale,scale,use_t=False)
                new = x[:5].copy(); new[:,1:] *= .8
                newoff = off[:5]+.005
                eta = new@b+newoff; mu = lk.inverse(eta); d = lk.inverse_deriv(eta)
                w = np.array([.2,.8,1.2,2.,.5]); crit = norm.isf(.05)
                out.write(f'{fam} {name}\n')
                for which,value,jac in [('mean',mu,d[:,None]*new),('linear',eta,new),
                        ('var_unscaled',family.variance(mu),(family.variance.deriv(mu)*d)[:,None]*new)]:
                    for form in range(3):
                        if form:
                            weights = np.ones(5) if form==1 else w
                            pred = np.array([np.mean(weights*value)])
                            J = np.mean(weights[:,None]*jac,axis=0,keepdims=True)
                        else:
                            pred=value; J=jac
                        se = np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',J,cov,J)))
                        if not (which=='linear' and form):
                            p=res.get_prediction(new,offset=newoff,which=which,average=bool(form),agg_weights=w if form==2 else None)
                            np.testing.assert_allclose(np.atleast_1d(p.predicted),pred,rtol=2e-10,atol=1e-11)
                            np.testing.assert_allclose(np.atleast_1d(p.se),se,rtol=2e-5,atol=2e-9)
                            direct+=1
                        np.savetxt(out,np.column_stack([pred,se,pred-crit*se,pred+crit*se,J]),fmt='%.17e')
                        configurations+=1
    print(f'{configurations} prediction configurations; {direct} direct upstream comparisons')


if __name__=='__main__': generate()
