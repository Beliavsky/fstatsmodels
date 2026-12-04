#!/usr/bin/env python3
"""Direct statsmodels 0.14.6 panel HAC references and zero-frequency limits."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from scipy.stats import t, norm
from statsmodels.stats import sandwich_covariance as sw
from generate_glm_general_influence_reference import specs, links
ROOT = Path(__file__).resolve().parents[1]
FAMILIES = {fam: cls for fam, cls, _ in specs}
L = sm.families.links
# covariance type, maxlags, kernel, correction (None=API default), df correction, use_t, zero limit
CONFIGS = [('hac-panel',2,'bartlett',None,True,True,False),
           ('hac-panel',2,'uniform','cluster',True,True,False),
           ('hac-panel',0,'bartlett',False,False,True,False),
           ('hac-panel',1,'bartlett','none',True,False,False),
           ('hac-groupsum',2,'bartlett',None,True,True,False),
           ('hac-groupsum',2,'uniform','hac',False,True,False),
           ('hac-groupsum',0,'bartlett',False,True,False,False),
           ('hac-groupsum',8,'bartlett','none',True,True,False),
           ('hac-panel',2,'bartlett','cluster',True,True,True),
           ('hac-groupsum',2,'bartlett','hac',True,True,True)]

def generate():
    direct=zero=constrained=0
    with (ROOT/'test/fixtures/glm_general_score_reference.dat').open() as inp, \
         (ROOT/'test/fixtures/glm_panel_hac_reference.dat').open('w') as out, warnings.catch_warnings():
        warnings.simplefilter('ignore')
        nc=int(inp.readline()); out.write(f'{nc} {len(CONFIGS)}\n')
        read=lambda: np.fromstring(inp.readline(),sep=' ')
        for _ in range(nc):
            header=inp.readline(); fam,name,mode,n,k,m,phi,vp,lp,a=header.split()
            mode,n,k,m=map(int,(mode,n,k,m)); phi,vp,lp,a=map(float,(phi,vp,lp,a))
            y,beta,off,fw,vw,nt=(read() for _ in range(6)); x=np.array([read() for _ in range(n)])
            for _ in range(n+6): read()
            lk=L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=a) if name=='negative_binomial' else links[name]()
            kw={'alpha':a} if fam=='negative_binomial' else {'var_power':vp} if fam=='tweedie' else {}
            family=FAMILIES[fam](link=lk,**kw)
            endog=np.column_stack([np.rint(y*nt),nt-np.rint(y*nt)]) if fam=='binomial' and mode else y
            # Group-stacked, with a final shorter panel. Labels are nonzero.
            groups=np.arange(n)//6+10; time=np.arange(n)%6
            bounds=[(i,min(n,i+6)) for i in range(0,n,6)]
            ng=len(bounds)
            out.write(header)
            def reference(xx,offset,initial,cfg,reduced=False):
                nonlocal direct,zero,constrained
                ct,lags,kernel,correction,dfcorr,uset,zero_limit=cfg
                f=fw.copy()
                if not zero_limit: f[f==0]=.4
                else: f[::11]=0.
                active=f>0
                kwargs=dict(maxlags=lags,kernel=kernel,df_correction=dfcorr)
                if ct=='hac-panel': kwargs['groups']=groups
                else: kwargs['time']=time
                if correction is not None: kwargs['use_correction']=False if correction=='none' else correction
                model=sm.GLM(endog[active],xx[active],family=family,offset=offset[active],freq_weights=f[active],var_weights=vw[active])
                fit=model.fit(start_params=initial,scale=phi,tol=1e-12,maxiter=500,
                              cov_type=ct if not zero_limit else 'nonrobust',use_t=uset,
                              cov_kwds=kwargs if not zero_limit else None)
                assert fit.converged,(fam,name,mode,ct)
                # Independent sandwich via upstream score rows and inverse observed information.
                score=np.zeros_like(xx); score[active]=model.score_obs(fit.params)/np.sqrt(f[active,None])
                bread=np.linalg.inv(model.hessian(fit.params))
                c=correction if correction is not None else ('hac' if ct=='hac-panel' else 'cluster')
                c=False if c=='none' else c
                wf=sw.weights_bartlett if kernel=='bartlett' else sw.weights_uniform
                if ct=='hac-panel': cv=sw.cov_nw_panel((score,bread),lags,bounds,weights_func=wf,use_correction=c)
                else: cv=sw.cov_nw_groupsum((score,bread),lags,time,weights_func=wf,use_correction=c)
                df=float(f.sum()-xx.shape[1]); dfref=float(ng-1) if dfcorr else df
                se=np.sqrt(np.diag(cv)); stat=fit.params/se; pv=2*(t.sf(abs(stat),dfref) if uset else norm.sf(abs(stat)))
                if not zero_limit:
                    np.testing.assert_allclose(cv,fit.cov_params(),rtol=5e-11,atol=1e-12)
                    np.testing.assert_allclose(pv,fit.pvalues,rtol=5e-11,atol=1e-12)
                    assert getattr(fit,'df_resid_inference',fit.df_resid)==dfref or np.isclose(getattr(fit,'df_resid_inference',fit.df_resid),dfref)
                    direct+=1
                else: zero+=1
                if reduced: constrained+=1
                out.write(f'{df:.17e} {dfref:.17e}\n')
                np.savetxt(out,np.column_stack((fit.params,se,pv)),fmt='%.17e')
                np.savetxt(out,cv,fmt='%.17e')
            for cfg in CONFIGS: reference(x,off,beta,cfg)
            for cfg in (CONFIGS[0],CONFIGS[4]):
                reference(x[:,:-1],off+x[:,-1]*beta[-1],beta[:-1],cfg,True)
    print(f'{direct} direct upstream comparisons ({constrained} reduced models), {zero} zero-frequency limits')
if __name__=='__main__': generate()
