#!/usr/bin/env python3
"""Prediction references for all GLM family/link combinations (statsmodels 0.14.6).
Analytic covariance and Jacobians checked against upstream prediction results;
weighted linear averaging is checked independently because upstream ignores it.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import norm
import statsmodels.api as sm
from generate_glm_general_influence_reference import specs, links

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
FAMILIES = {fam: cls for fam, cls, _ in specs}


def generate():
    direct = endpoint = 0
    with (ROOT/'test/fixtures/glm_general_score_reference.dat').open() as inp, \
         (ROOT/'test/fixtures/glm_prediction_reference.dat').open('w') as out, warnings.catch_warnings():
        warnings.simplefilter('ignore')
        nc = int(inp.readline()); out.write(f'{nc}\n')
        read = lambda: np.fromstring(inp.readline(), sep=' ')
        for _ in range(nc):
            header = inp.readline(); fam, name, mode, n, k, m, phi, vp, lp, a = header.split()
            mode,n,k,m = map(int,(mode,n,k,m)); phi,vp,lp,a = map(float,(phi,vp,lp,a))
            y,beta,off,fw,vw,nt = (read() for _ in range(6))
            x = np.array([read() for _ in range(n)])
            for _ in range(n+6): read()
            lk = L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=a) if name=='negative_binomial' else links[name]()
            kw = {'alpha':a} if fam=='negative_binomial' else {'var_power':vp} if fam=='tweedie' else {}
            family = FAMILIES[fam](link=lk,**kw)
            endog = np.column_stack([np.rint(y*nt),nt-np.rint(y*nt)]) if fam=='binomial' and mode else y
            model=sm.GLM(endog,x,family=family,offset=off,freq_weights=fw,var_weights=vw)
            fit=model.fit(start_params=beta,scale=phi,tol=1e-12,maxiter=500,cov_type='HC0' if mode==1 else 'nonrobust')
            assert fit.converged
            cov=fit.cov_params()
            new=x[:5].copy(); new[:,1:] *= .8
            newoff=off[:5] + .002
            eta=new@fit.params+newoff; mu=lk.inverse(eta); d=lk.inverse_deriv(eta)
            w=np.array([.2,.8,1.2,2.,.5]); crit=norm.isf(.05)
            out.write(header)
            for which,value,jac in [('mean',mu,d[:,None]*new),('linear',eta,new),
                    ('var_unscaled',family.variance(mu),(family.variance.deriv(mu)*d)[:,None]*new)]:
                for form in range(3):
                    if form:
                        weights = np.ones(5) if form==1 else w
                        pred=np.array([np.mean(weights*value)]); J=np.mean(weights[:,None]*jac,axis=0,keepdims=True)
                    else:
                        pred=value; J=jac
                    se=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',J,cov,J)))
                    delta=np.column_stack([pred-crit*se,pred+crit*se]); ci=delta.copy(); valid=np.zeros(len(pred))
                    if not (which=='linear' and form):
                        p=fit.get_prediction(new,offset=newoff,which=which,average=bool(form),agg_weights=w if form==2 else None)
                        np.testing.assert_allclose(np.atleast_1d(p.predicted),pred,rtol=2e-10,atol=1e-11)
                        np.testing.assert_allclose(np.atleast_1d(p.se),se,rtol=2e-5,atol=2e-9)
                        direct+=1
                    if which=='mean' and not form:
                        linse=np.sqrt(np.einsum('ij,jk,ik->i',new,cov,new)); lo=eta-crit*linse; hi=eta+crit*linse
                        a1=lk.inverse(lo); b1=lk.inverse(hi)
                        valid=np.isfinite(a1)&np.isfinite(b1)
                        if fam!='gaussian': valid &= (a1>0)&(b1>0)
                        if fam=='binomial' or name=='cloglog': valid &= (a1<1)&(b1<1)
                        if name in ('identity','inverse','inverse_squared','sqrt','power') and fam!='gaussian': valid &= lo>0
                        if name=='inverse': valid &= (lo*hi>0)
                        if name in ('logc','negative_binomial') or (fam=='binomial' and name=='log'): valid &= hi<0
                        ci=np.sort(np.column_stack([a1,b1]),axis=1)
                        np.testing.assert_allclose(np.sort(p.conf_int(alpha=.10),axis=1)[valid],ci[valid],rtol=2e-10,atol=1e-11)
                        endpoint+=int(valid.sum()); ci[~valid]=0.
                    np.savetxt(out,np.column_stack([pred,se,delta,ci,valid,J]),fmt='%.17e')
    print(f'{nc} datasets; {direct} direct upstream prediction comparisons; {endpoint} valid endpoint intervals')

if __name__=='__main__': generate()
