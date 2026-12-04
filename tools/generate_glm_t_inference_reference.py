#!/usr/bin/env python3
"""Generate coefficient and prediction inference references from statsmodels 0.14.6.
The explicit consistent-prediction option is checked using SciPy t quantiles.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import t, norm
import statsmodels.api as sm
from generate_glm_general_influence_reference import specs, links
ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links
FAMILIES = {fam: cls for fam, cls, _ in specs}

# cov_type, use_t, df_correction, covariance correction, two-way
CONFIGS = [('nonrobust', True, True, False, False),
           ('HC0', True, True, False, False),
           ('HAC', True, True, True, False),
           ('cluster', True, True, True, False),
           ('cluster', True, False, False, True),
           ('cluster', True, True, False, True),
           ('cluster', False, True, False, False)]

def generate():
    count = 0
    with (ROOT/'test/fixtures/glm_general_score_reference.dat').open() as inp, \
         (ROOT/'test/fixtures/glm_t_inference_reference.dat').open('w') as out, warnings.catch_warnings():
        warnings.simplefilter('ignore')
        nc = int(inp.readline()); out.write(f'{nc} {len(CONFIGS)}\n')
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
            g = np.arange(n)%7; g2=np.arange(n)%14 # nested, unequal group counts
            out.write(header)
            for ct,uset,dfcorr,corr,twoway in CONFIGS:
                # Upstream's robust Hessian can divide by zero with zero frequencies.
                # Keep zero frequencies in the nonrobust case, use positive fractional
                # weights in the robust cases for direct comparison.
                f = fw.copy()
                if ct!='nonrobust': f[f==0]=.4
                model=sm.GLM(endog,x,family=family,offset=off,freq_weights=f,var_weights=vw)
                opts={}
                if ct=='cluster': opts={'groups':np.column_stack([g,g2]) if twoway else g,
                                         'use_correction':corr,'df_correction':dfcorr}
                if ct=='HAC': opts={'maxlags':2,'use_correction':corr}
                fit=model.fit(start_params=beta,scale=phi,tol=1e-12,maxiter=500,cov_type=ct,use_t=uset,cov_kwds=opts)
                assert fit.converged, (fam,name,mode,ct)
                df=fit.df_resid; dfref=getattr(fit,'df_resid_inference',df)
                assert dfref == (6 if ct=='cluster' and dfcorr else df)
                dist=t(dfref) if uset else norm
                np.testing.assert_allclose(fit.pvalues,2*dist.sf(abs(fit.tvalues)),rtol=1e-12,atol=1e-14)
                out.write(f'{df:.17e} {dfref:.17e}\n')
                np.savetxt(out,np.column_stack([fit.params,fit.bse,fit.tvalues,fit.pvalues,fit.conf_int(alpha=.10)]),fmt='%.17e')
                pred=fit.get_prediction(x[:5],offset=off[:5],which='linear')
                ci=pred.conf_int(alpha=.10)
                crit=t.isf(.05,df) if uset else norm.isf(.05)
                np.testing.assert_allclose(ci[:,1],pred.predicted+crit*pred.se,rtol=1e-12,atol=1e-12)
                np.savetxt(out,np.column_stack([pred.predicted,pred.se,ci]),fmt='%.17e')
                pred=fit.get_prediction(x[:5],offset=off[:5],which='mean')
                delta=pred.conf_int(method='delta',alpha=.10)
                ci=np.sort(pred.conf_int(alpha=.10),axis=1)
                eta=model.predict(fit.params,exog=x[:5],offset=off[:5],which='linear')
                linse=np.sqrt(np.einsum('ij,jk,ik->i',x[:5],fit.cov_params(),x[:5]))
                lo=eta-crit*linse; hi=eta+crit*linse
                valid=np.all(np.isfinite(ci),axis=1)
                if fam!='gaussian': valid &= (ci[:,0]>0)
                if fam=='binomial' or name=='cloglog': valid &= (ci[:,1]<1)
                if name in ('identity','inverse','inverse_squared','sqrt','power') and fam!='gaussian': valid &= lo>0
                if name=='inverse': valid &= (lo*hi>0)
                if name in ('logc','negative_binomial') or (fam=='binomial' and name=='log'): valid &= hi<0
                ci[~valid]=0.
                np.savetxt(out,np.column_stack([pred.predicted,pred.se,delta,ci,valid]),fmt='%.17e')
                pred=fit.get_prediction(x[:5],offset=off[:5],which='var_unscaled')
                ci=pred.conf_int(alpha=.10)
                np.testing.assert_allclose(ci[:,1],pred.predicted+norm.isf(.05)*pred.se,rtol=1e-12,atol=1e-12)
                np.savetxt(out,np.column_stack([pred.predicted,pred.se,ci]),fmt='%.17e')
                pred=fit.get_prediction(x[:5],offset=off[:5],which='mean',average=True)
                pv=np.asarray(pred.predicted).item(); se=np.asarray(pred.se).item()
                ci=np.asarray(pred.conf_int(alpha=.10)).reshape(-1)
                np.testing.assert_allclose(ci,[pv-norm.isf(.05)*se,pv+norm.isf(.05)*se],rtol=1e-12,atol=1e-12)
                crit=dist.isf(.05)
                np.savetxt(out,[[pv,se,*ci,pv-crit*se,pv+crit*se]],fmt='%.17e')
                count+=1
    print(f'{nc} datasets; {count} direct coefficient, linear/mean/variance prediction and aggregated prediction comparisons')

if __name__=='__main__': generate()
