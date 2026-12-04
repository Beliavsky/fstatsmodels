#!/usr/bin/env python3
"""Generate grouped Wald-term references from statsmodels 0.14.6.
"""
from pathlib import Path
import warnings
import patsy
import numpy as np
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
         (ROOT/'test/fixtures/glm_wald_terms_reference.dat').open('w') as out, warnings.catch_warnings():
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
                write_terms(out,fit)
                count+=1
            if mode==0:
                # Fix the last coefficient and test the remaining free design.
                model=sm.GLM(endog,x[:,:-1],family=family,offset=off+x[:,-1]*beta[-1],
                             freq_weights=f,var_weights=vw)
                fit=model.fit(start_params=beta[:-1],scale=phi,tol=1e-12,maxiter=500,
                              cov_type='cluster',use_t=True,cov_kwds={'groups':g,'use_correction':False})
                assert fit.converged
                write_terms(out,fit)
    print(f'{nc} datasets; {count} ordinary direct comparisons, plus reduced-model constrained comparisons')


def write_terms(out, fit):
    x = fit.model.exog
    k = x.shape[1]
    # Genuine Patsy term metadata for a matrix-valued term; no change to the fit.
    design = patsy.dmatrix('0 + intercept + block', {'intercept':x[:,0], 'block':x[:,1:]})
    np.testing.assert_array_equal(np.asarray(design), x)
    fit.model.data.design_info = design.design_info
    extra = np.zeros((1,k)); extra[0,1:] = 1
    for skip in (False, True):
        table = fit.wald_test_terms(skip_single=skip, combine_terms=['block','c'],
                                    extra_constraints=[('sum',extra)],scalar=True).table
        expected = (['block'] if k > 2 else []) if skip else ['intercept','block']
        expected += ['block','c','sum']
        assert list(table.index) == expected, (table.index,expected)
        out.write(f'{len(table)}\n')
        for _,row in table.iterrows():
            out.write(f'{row.statistic:.17e} {row.pvalue:.17e} {int(row.df_constraint)} '
                      f'{row.get("df_denom",-1):.17e}\n')
    del fit.model.data.design_info
    # No formula metadata: each named regressor is its own term.
    table = fit.wald_test_terms(scalar=True).table
    out.write(f'{len(table)}\n')
    for _,row in table.iterrows():
        out.write(f'{row.statistic:.17e} {row.pvalue:.17e} {int(row.df_constraint)} '
                  f'{row.get("df_denom",-1):.17e}\n')

if __name__=='__main__': generate()
