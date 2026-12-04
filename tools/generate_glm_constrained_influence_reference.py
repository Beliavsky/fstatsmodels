#!/usr/bin/env python3
"""Independent SVD-coordinate GLM influence references; statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
from scipy.linalg import null_space
from scipy.stats import f as fdist
from statsmodels.genmod.generalized_linear_model import GLM, GLMResults
from generate_glm_general_influence_reference import specs, links, L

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
            yield fam,name,mode,vp,lp,nb,y,x,off,fw,vw,nt,r,q,b,cov,diag[0]


def generate():
    direct = passed = rejected = 0
    with warnings.catch_warnings(), (ROOT/'test/fixtures/glm_constrained_influence_reference.dat').open('w') as f:
        warnings.simplefilter('ignore')
        for full in (False,True):
            items = list(cases(full))
            f.write(f'{len(items)}\n')
            for fam,name,mode,vp,lp,nb,y,x,off,fw,vw,nt,r,q,b,cov,scale in items:
                lk = L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=nb) if name=='negative_binomial' else links[name]()
                kw = {'alpha':nb} if fam=='negative_binomial' else {'var_power':vp} if fam=='tweedie' else {}
                family = FAMILIES[fam](link=lk,**kw)
                z = null_space(r); p = z.shape[1]; df = fw.sum()-p
                red = x@z; beta0 = np.linalg.lstsq(r,q,rcond=None)[0]
                theta = z.T@(b-beta0); eta = x@b+off
                mu = lk.inverse(eta); deriv = lk.inverse_deriv(eta); d2 = lk.inverse_deriv2(eta)
                var = family.variance(mu); dv = family.variance.deriv(mu)
                pearson = (y-mu)*np.sqrt(vw*nt/(scale*var))
                expected = fw*vw*nt*deriv**2/(scale*var)
                obsweights = expected-fw*vw*nt*(y-mu)/scale*(d2/var-dv*(deriv/var)**2)
                bse = np.sqrt(np.maximum(0,np.diag(cov)))
                fixed = np.linalg.norm(z,axis=1)<1e-13
                bse[fixed] = 0
                for observed in (False,True):
                    w = obsweights if observed else expected
                    if p and np.any(w<0):
                        f.write('2\n'); rejected += 1; continue
                    f.write('0\n'); passed += 1
                    if p:
                        h = np.einsum('ij,jk,ik->i',red,np.linalg.inv(red.T@(w[:,None]*red)),red)*w
                        resid = pearson/np.sqrt(1-h)
                        cook = pearson**2*h/(p*(1-h)**2); pv = fdist.sf(cook,p,df)
                        dtheta = (red@np.linalg.inv(red.T@(w[:,None]*red)))*(np.sqrt(w)*pearson/(1-h))[:,None]
                        db = dtheta@z.T; db[:,fixed]=0
                        lin = np.sum(red*dtheta,axis=1)
                        linse = np.sqrt(np.einsum('ij,jk,ik->i',x,cov,x))
                        lins = lin/linse; dm = deriv*lin; dms = dm/(np.abs(deriv)*linse)
                        dfb = np.divide(db,bse,out=np.full_like(db,np.nan),where=bse>0)
                        # Direct influence check on an equivalent reduced GLM.
                        # Observed Hessian is undefined at zero frequencies upstream.
                        if not observed or np.all(fw>0):
                            endog = np.column_stack([np.rint(y*nt),nt-np.rint(y*nt)]) if fam=='binomial' and mode else y
                            model = GLM(endog,red,family=family,offset=off+x@beta0,freq_weights=fw,var_weights=vw)
                            model.scaletype = float(scale)
                            res = GLMResults(model,theta,(z.T@cov@z)/scale,scale,use_t=False)
                            inf = res.get_influence(observed=observed)
                            for actual, ref in [(inf.hat_matrix_diag,h),(inf.resid_studentized,resid),
                                                (inf.cooks_distance[0],cook),(inf.cooks_distance[1],pv),
                                                (inf.d_params@z.T,db),(inf.d_linpred,lin),(inf.d_fittedvalues,dm)]:
                                np.testing.assert_allclose(actual,ref,rtol=2e-9,atol=2e-10,err_msg=str((fam,name,mode,observed)))
                            direct += 1
                    else:
                        h = np.zeros_like(y); resid=pearson; cook=pv=np.full_like(y,np.nan)
                        db=np.zeros_like(x); dfb=np.full_like(x,np.nan)
                        lin=dm=np.zeros_like(y); lins=dms=np.full_like(y,np.nan)
                    np.savetxt(f,np.column_stack([mu,w,h,resid,cook,pv,lin,lins,dm,dms,db,dfb,b-db]),fmt='%.17g')
    print(f'{passed} numerical reference configurations, {rejected} negative-curvature cases, {direct} direct upstream checks')


if __name__=='__main__': generate()
