#!/usr/bin/env python3
"""Separate scores and fitted-result references against statsmodels 0.14.6.
Reuse the deterministic general-score fixture; independently form score and
information factors for zero-frequency rows and constrained null spaces.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import norm, chi2
import statsmodels.api as sm
from statsmodels.base._parameter_inference import score_test
from generate_glm_general_influence_reference import specs, links

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
FAMILIES = {fam: cls for fam, cls, _ in specs}


def factors(model, beta, scale, observed):
    mu = model.predict(beta)
    d = 1 / model.family.link.deriv(mu)
    dd = -model.family.link.deriv2(mu) * d**3
    v = model.family.variance(mu)
    dv = model.family.variance.deriv(mu)
    a = model.freq_weights * model.var_weights * model.n_trials / scale
    s = a * (model.endog - mu) * d / v
    h = a * d**2 / v
    if observed:
        h -= a * (model.endog - mu) * (dd / v - dv * (d / v)**2)
    return s, h


def separate(s, h, x):
    z = (x.T @ s) / np.sqrt((x*x).T @ h)
    return np.array([z, 2*norm.sf(abs(z))])


def joint(s, h, x, k0, robust):
    hh = x.T @ (h[:, None] * x)
    score = x*s[:, None]
    p = np.linalg.solve(hh[:k0, :k0], hh[:k0,k0:]).T if k0 else np.empty((x.shape[1],0))
    projected = score[:,k0:] - score[:,:k0]@p.T
    v = (len(x)*np.atleast_2d(np.cov(projected.T)) if robust else hh[k0:,k0:]-p@hh[:k0,k0:])
    u = projected.sum(0)
    stat = u@np.linalg.solve(v,u)
    return [stat, chi2.sf(stat,len(u))]


def write(f, a):
    a = np.asarray(a)
    np.savetxt(f,a.reshape(1,-1) if a.ndim==1 else a,fmt='%.17e')


def generate():
    n_direct = n_constrained = 0
    with (ROOT/'test/fixtures/glm_general_score_reference.dat').open() as inp, \
         (ROOT/'test/fixtures/glm_score_methods_reference.dat').open('w') as out:
        nc = int(inp.readline()); out.write(f'{nc}\n')
        for _ in range(nc):
            header = inp.readline(); fam, name, mode, n, k, m, phi, vp, lp, alpha = header.split()
            mode,n,k,m = map(int,(mode,n,k,m)); phi,vp,lp,alpha = map(float,(phi,vp,lp,alpha))
            read = lambda: np.fromstring(inp.readline(),sep=' ')
            y,beta,off,fw,vw,nt = (read() for _ in range(6))
            x = np.array([read() for _ in range(n)])
            extra = np.array([read() for _ in range(n)])
            for _ in range(6):
                read()
            link = L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=alpha) if name=='negative_binomial' else links[name]()
            kw = {'alpha':alpha} if fam=='negative_binomial' else {'var_power':vp} if fam=='tweedie' else {}
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                family=FAMILIES[fam](link=link,**kw)
                endog = np.column_stack([np.rint(y*nt),nt-np.rint(y*nt)]) if fam=='binomial' and mode else y
                model=sm.GLM(endog,x,family=family,offset=off,freq_weights=fw,var_weights=vw)
                fit=model.fit(start_params=beta,tol=1e-12,maxiter=500)
                full=np.column_stack([x,extra])
                # A nonzero restriction on a slope, or a fully fixed model.
                if mode==2:
                    R=np.eye(k); q=beta+np.array([0.002,0.003,-0.002]); cb=q.copy(); Z=np.empty((k,0)); D=x
                else:
                    R=np.array([[0.,1.,-1.]])
                    q=R@beta+0.015
                    particular=np.array([0.,q[0]/2,-q[0]/2]); Z=np.array([[1.,0.],[0.,1.],[0.,1.]])
                    reduced=sm.GLM(endog,x@Z,family=family,offset=off+x@particular,freq_weights=fw,var_weights=vw)
                    cf=reduced.fit(start_params=np.linalg.lstsq(Z,beta-particular,rcond=None)[0],scale=phi,tol=1e-12,maxiter=500)
                    assert cf.converged
                    cb=particular+Z@cf.params; D=np.column_stack([x@Z,x@R.T])
                    if mode==0:
                        cfit=model.fit_constrained((R,q),start_params=cb,scale=phi,tol=1e-12,maxiter=500)
                        np.testing.assert_allclose(cfit.params,cb,rtol=1e-7,atol=1e-7)
                out.write(header); out.write(f'{len(q)}\n'); write(out,R); write(out,q); write(out,cb)
                for obs in (False,True):
                    s,h=factors(model,beta,phi,obs)
                    ref=separate(s,h,full)
                    if mode!=2 or not obs:
                        # score_test(exog_extra=...) re-estimates scale in upstream.
                        direct=fit.score_test(exog_extra=extra,observed=obs,hypothesis='separate',cov_type='nonrobust')
                        np.testing.assert_allclose(direct,ref,rtol=1e-6,atol=2e-7)
                        n_direct+=1
                    write(out,ref)
                    cs,ch=factors(model,cb,phi,obs)
                    cref=separate(cs,ch,x)
                    if mode==0:
                        direct=score_test(cfit,observed=obs,hypothesis='separate',cov_type='nonrobust',scale=phi)
                        np.testing.assert_allclose(direct,cref,rtol=1e-6,atol=2e-7)
                        n_constrained+=1
                    write(out,cref)
                    write(out,separate(cs,ch,full))
                    for robust in (False,True):
                        write(out,joint(cs,ch,D,Z.shape[1],robust))
                        write(out,joint(cs,ch,np.column_stack([D,extra]),Z.shape[1],robust))
        print(f'{nc} datasets; {n_direct} direct ordinary separate comparisons; {n_constrained} direct constrained separate comparisons')


if __name__=='__main__':
    generate()
