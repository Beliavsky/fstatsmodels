#!/usr/bin/env python3
"""Prediction/inference references using existing independent constrained-fit fixtures.

Statsmodels 0.14.6 GLMResults with the reference coefficients and covariance
checks prediction; explicit link calculus checks offset marginal effects.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import norm
from statsmodels.genmod.generalized_linear_model import GLM, GLMResults
from statsmodels.genmod.families import links as L
from generate_glm_general_influence_reference import specs, links

ROOT = Path(__file__).resolve().parents[1]
FAMILIES = {fam: cls for fam, cls, _ in specs}


def cases(full):
    path = ROOT/'test/fixtures'/('glm_fully_constrained_reference.dat' if full else 'glm_general_constrained_reference.dat')
    with path.open() as f:
        def arr(): return np.fromstring(f.readline(), sep=' ')
        def mat(n): return np.array([arr() for _ in range(n)])
        for _ in range(int(f.readline())):
            a = f.readline().split()
            fam, name, mode, n, k = a[:2]+list(map(int,a[2:5]))
            m = k if full else int(a[5])
            vp, lp, nb = map(float,a[5:8] if full else a[6:9])
            y, off, fw, vw, nt, start = [arr() for _ in range(6)]
            x, r, q = mat(n), mat(m), arr()
            b = start if full else arr()
            cov = np.zeros((k,k)) if full else mat(k)
            mu, diag = arr(), arr()
            if not full and mode == 1:
                for _ in range(5): mat(k)
            yield fam,name,mode,vp,lp,nb,y,x,off,b,cov,diag[0]


def generate():
    outpath = ROOT/'test/fixtures/glm_constrained_prediction_reference.dat'
    direct = 0
    marg_direct = 0
    with warnings.catch_warnings(), outpath.open('w') as f:
        warnings.simplefilter('ignore')
        for full in (False,True):
            items = list(cases(full))
            f.write(f'{len(items)}\n')
            for fam,name,mode,vp,lp,nb,y,x,off,b,cov,scale in items:
                lk = L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=nb) if name=='negative_binomial' else links[name]()
                kw = {'alpha':nb} if fam=='negative_binomial' else {'var_power':vp} if fam=='tweedie' else {}
                family = FAMILIES[fam](link=lk,**kw)
                # No offset in the upstream model: supply the new fixed term explicitly.
                model = GLM(y,x,family=family)
                res = GLMResults(model,b,cov/scale,scale,use_t=False)
                critical = norm.isf(.10/2)
                new = x[:5].copy(); new[:,1:] *= .8
                newoff = off[:5] + .005
                eta = new@b+newoff; mu = lk.inverse(eta)
                v = np.einsum('ij,jk,ik->i',new,cov,new)
                linse = np.sqrt(np.maximum(0,v)); mse = abs(lk.inverse_deriv(eta))*linse
                linlo, linhi = eta-critical*linse, eta+critical*linse
                end = np.sort(np.column_stack([lk.inverse(linlo),lk.inverse(linhi)]),axis=1)
                # Check the numerical quantities against the actual upstream result method.
                p = res.get_prediction(new,offset=newoff)
                l = res.get_prediction(new,offset=newoff,which='linear')
                np.testing.assert_allclose(p.predicted_mean,mu,rtol=1e-12,atol=1e-13)
                np.testing.assert_allclose(p.se_mean,mse,rtol=1e-10,atol=1e-12)
                np.testing.assert_allclose(l.se,linse,rtol=1e-10,atol=1e-12)
                np.testing.assert_allclose(np.sort(p.conf_int(alpha=.10),axis=1),end,rtol=1e-10,atol=1e-12)
                np.testing.assert_allclose(p.conf_int(method='delta',alpha=.10),
                    np.column_stack([mu-critical*mse,mu+critical*mse]),rtol=1e-10,atol=1e-12)
                direct += 1
                np.savetxt(f,np.column_stack([eta,mu,linse,mse,linlo,linhi,mu-critical*mse,mu+critical*mse,end]),fmt='%.17g')
                # Reference marginal effects and Jacobians in original coordinates.
                # Two continuous transformations, with or without offset, and two elasticities for positive means.
                eta = x@b+off; positive = np.all(lk.inverse(eta)>0.)
                methods = ['dydx','dyex'] + (['eydx','eyex'] if positive else [])
                f.write(f'{len(methods)}\n')
                for meth in methods:
                    u = lk.inverse(eta); d = lk.inverse_deriv(eta); d2 = lk.inverse_deriv2(eta)
                    if meth.startswith('ey'):
                        d2 = d2/u-(d/u)**2; d = d/u
                    mult = x[:,1:] if meth.endswith('ex') else np.ones_like(x[:,1:])
                    effect = mult*d[:,None]*b[1:]
                    J = np.einsum('ni,n,nj,i->ij',mult,d2,x,b[1:])/len(x)
                    J[:,1:] += np.diag(np.mean(mult*d[:,None],axis=0))
                    v = J@cov@J.T
                    se = np.sqrt(np.maximum(0.,np.diag(v)))
                    # Direct upstream margins at zero offset (upstream ignores offsets).
                    if np.all(off==0.):
                        p = res.get_margeff(method=meth)
                        np.testing.assert_allclose(p.margeff,effect.mean(axis=0),rtol=2e-7,atol=1e-10)
                        np.testing.assert_allclose(p.margeff_cov,v,rtol=2e-5,atol=2e-10)
                        marg_direct += 1
                    f.write(meth+'\n'); np.savetxt(f,effect.mean(axis=0)[None,:],fmt='%.17g')
                    np.savetxt(f,J,fmt='%.17g'); np.savetxt(f,v,fmt='%.17g'); np.savetxt(f,se[None,:],fmt='%.17g')
    print(f'{direct} direct upstream prediction references; {marg_direct} direct zero-offset marginal-effect references')


if __name__ == '__main__': generate()
