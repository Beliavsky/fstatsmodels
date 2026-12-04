#!/usr/bin/env python3
"""Generate linear contrast and joint Wald references from statsmodels 0.14.6.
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
         (ROOT/'test/fixtures/glm_wald_reference.dat').open('w') as out, warnings.catch_warnings():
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
                r = np.zeros((2,k)); r[0,1]=1.; r[0,2]=.2; r[1,0]=1.; r[1,1]=-.3
                q = r@beta + np.array([.025,-.03])
                write_tests(out,fit,r,q,uset)
                count+=1
            if mode==0:
                # Fix the last coefficient, fit the remaining design directly,
                # and shift the restriction targets by the fixed contribution.
                model=sm.GLM(endog,x[:,:-1],family=family,offset=off+x[:,-1]*beta[-1],
                             freq_weights=f,var_weights=vw)
                fit=model.fit(start_params=beta[:-1],scale=phi,tol=1e-12,maxiter=500,
                              cov_type='cluster',use_t=True,cov_kwds={'groups':g,'use_correction':False})
                assert fit.converged
                # r touches the fixed coefficient as well as free coefficients.
                r[0,-1]=.7; r[1,-1]=-.4
                q=r@beta+np.array([.025,-.03])
                shift=r[:,-1]*beta[-1]
                write_tests(out,fit,r[:,:-1],q-shift,True,shift)
    print(f'{nc} datasets; {count} ordinary direct comparisons, plus reduced-model constrained comparisons')


def write_tests(out,fit,r,q,uset,shift=None):
    if shift is None: shift=np.zeros(len(q))
    df=getattr(fit,'df_resid_inference',fit.df_resid)
    out.write(f'{df:.17e}\n')
    for use_t in [uset,not uset]:
        ttest=fit.t_test((r,q),use_t=use_t)
        ci=ttest.conf_int(alpha=.10)+shift[:,None]
        np.savetxt(out,np.column_stack([ttest.effect+shift,ttest.sd,ttest.tvalue,ttest.pvalue,ci]),fmt='%.17e')
    for use_f in [False,True]:
        w=fit.wald_test((r,q),use_f=use_f,scalar=True)
        # Also check upstream redundancy handling on a consistent third row.
        rr=np.vstack([r,2*r[0]-r[1]])
        qq=np.r_[q,2*q[0]-q[1]]
        red=fit.wald_test((rr,qq),use_f=use_f,scalar=True)
        np.testing.assert_allclose([w.statistic,w.pvalue],[red.statistic,red.pvalue],rtol=1e-9,atol=1e-10)
        np.savetxt(out,[[w.statistic,w.pvalue]],fmt='%.17e')

if __name__=='__main__': generate()
