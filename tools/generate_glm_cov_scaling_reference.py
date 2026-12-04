#!/usr/bin/env python3
"""Direct robust scaling and panel selected-refit references, statsmodels 0.14.6."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from scipy.stats import t, norm
from statsmodels.stats import sandwich_covariance as sw
from generate_glm_general_influence_reference import specs, links
ROOT=Path(__file__).resolve().parents[1]
FAMILIES={fam:cls for fam,cls,_ in specs}
L=sm.families.links
# Each ordinary dataset uses nine robust covariances; factors vary above/below one.
CTS=['HC0','HC1','HC2','HC3','HAC','cluster','cluster','hac-panel','hac-groupsum']
FACTORS=[.25,1.,2.,3.5,.65,1.7,2.25,.4,4.]

def family_link(fam,name,vp,lp,a):
    lk=L.Power(lp) if name=='power' else L.NegativeBinomial(alpha=a) if name=='negative_binomial' else links[name]()
    kw={'alpha':a} if fam=='negative_binomial' else {'var_power':vp} if fam=='tweedie' else {}
    return FAMILIES[fam](link=lk,**kw)

def write_fit(out,fit):
    out.write(f'{fit.df_resid:.17e} {getattr(fit,"df_resid_inference",fit.df_resid):.17e}\n')
    np.savetxt(out,np.column_stack([fit.params,fit.bse,fit.pvalues]),fmt='%.17e')
    np.savetxt(out,fit.cov_params(),fmt='%.17e')

def generate_ordinary():
    direct=0
    with (ROOT/'test/fixtures/glm_general_score_reference.dat').open() as inp, \
         (ROOT/'test/fixtures/glm_cov_scaling_reference.dat').open('w') as out:
        nc=int(inp.readline()); out.write(f'{nc} {len(CTS)}\n')
        read=lambda: np.fromstring(inp.readline(),sep=' ')
        for _ in range(nc):
            header=inp.readline(); fam,name,mode,n,k,m,phi,vp,lp,a=header.split()
            mode,n,k,m=map(int,(mode,n,k,m)); phi,vp,lp,a=map(float,(phi,vp,lp,a))
            y,beta,off,fw,vw,nt=(read() for _ in range(6)); x=np.array([read() for _ in range(n)])
            for _ in range(n+6): read()
            fw[fw==0]=.4
            endog=np.column_stack([np.rint(y*nt),nt-np.rint(y*nt)]) if fam=='binomial' and mode else y
            g=np.arange(n)//6+10; tm=np.arange(n)%6; g2=np.arange(n)%5
            out.write(header)
            def ref(xx,offset,initial,j):
                nonlocal direct
                ct=CTS[j]; sf=FACTORS[j]; uset=j%2==0 or j>=5
                kw={}
                if j==4: kw=dict(maxlags=2,kernel='uniform',use_correction=True)
                if j==5: kw=dict(groups=g,df_correction=False)
                if j==6: kw=dict(groups=np.column_stack([g,g2]),use_correction=False)
                if j==7: kw=dict(groups=g,maxlags=2,use_correction='hac')
                if j==8: kw=dict(time=tm,maxlags=2,use_correction='cluster')
                model=sm.GLM(endog,xx,family=family_link(fam,name,vp,lp,a),offset=offset,freq_weights=fw,var_weights=vw)
                opts=dict(start_params=initial,scale=phi,tol=1e-12,maxiter=500,cov_type=ct,use_t=uset)
                orig=model.fit(**opts,cov_kwds=kw)
                fit=model.fit(**opts,cov_kwds={**kw,'scaling_factor':sf})
                assert fit.converged and orig.converged
                np.testing.assert_allclose(fit.params,orig.params,rtol=0,atol=0)
                np.testing.assert_allclose(fit.cov_params(),sf*orig.cov_params(),rtol=5e-12,atol=1e-13)
                assert fit.scale==orig.scale and fit.llf==orig.llf or (np.isnan(fit.llf) and np.isnan(orig.llf))
                write_fit(out,fit); direct+=1
            for j in range(len(CTS)): ref(x,off,beta,j)
            for j in (7,8): ref(x[:,:-1],off+x[:,-1]*beta[-1],beta[:-1],j)
    print(f'{direct} direct upstream scaled covariance configurations ({nc} datasets)')

def generate_refits():
    direct=zero=0
    with (ROOT/'test/fixtures/glm_refit_inference_reference.dat').open() as inp, \
         (ROOT/'test/fixtures/glm_refit_panel_reference.dat').open('w') as out:
        nc=int(inp.readline());out.write(f'{nc} 4\n')
        read=lambda: np.fromstring(inp.readline(),sep=' ')
        for _ in range(nc):
            fam,name,mode,n,vp,lp=inp.readline().split(); mode,n=int(mode),int(n); vp,lp=float(vp),float(lp)
            y,x,off,fw,vw,nt,start,beta,mu,diag=[read() for _ in range(10)]
            x=x.reshape((n,3),order='F')[:,:2]; beta=beta[:2]
            for j in range(6): read()
            endog=np.column_stack([np.rint(y*nt),nt-np.rint(y*nt)]) if fam=='binomial' and mode else y
            active=fw>0; g=np.arange(n)//6; tm=np.arange(n)%6; ng=len(np.unique(g)); bounds=[(i,i+6) for i in range(0,n,6)]
            def model(mask):
                return sm.GLM(endog[mask],x[mask],family=family_link(fam,name,vp,lp,.7),offset=off[mask],freq_weights=fw[mask],var_weights=vw[mask])
            am=model(active); score=np.zeros_like(x); score[active]=am.score_obs(beta,scale=1)/np.sqrt(fw[active,None]); bread=np.linalg.inv(am.hessian(beta,scale=1))
            for j,(ct,kernel,correction,sf,dfcorr) in enumerate([
                ('hac-panel','bartlett','hac',.7,True),('hac-panel','uniform','cluster',1.9,False),
                ('hac-groupsum','bartlett','cluster',2.5,True),('hac-groupsum','uniform',False,1.,False)]):
                wf=sw.weights_bartlett if kernel=='bartlett' else sw.weights_uniform
                if ct=='hac-panel':
                    cv=sw.cov_nw_panel((score,bread),2,bounds,weights_func=wf,use_correction=correction)
                    kw=dict(groups=g)
                else:
                    cv=sw.cov_nw_groupsum((score,bread),2,tm,weights_func=wf,use_correction=correction)
                    kw=dict(time=tm)
                cv*=sf
                dfref=ng-1 if dfcorr else diag[1]
                with np.errstate(invalid='ignore',divide='ignore'):
                    se=np.sqrt(np.diag(cv)); pv=2*t.sf(abs(beta/se),dfref)
                if active.all():
                    fit=model(active).fit(start_params=beta,scale=diag[0],tol=1e-12,atol=1e-12,rtol=1e-12,tol_criterion='params',maxiter=500,use_t=True,cov_type=ct,
                         cov_kwds=dict(**kw,maxlags=2,kernel=kernel,use_correction=correction,scaling_factor=sf,df_correction=dfcorr))
                    assert fit.converged,(fam,name,mode,j)
                    np.testing.assert_allclose(fit.cov_params(),cv,rtol=2e-8,atol=1e-11)
                    np.testing.assert_allclose(fit.pvalues,pv,rtol=2e-8,atol=1e-11)
                    direct+=1
                else: zero+=1
                out.write(f'{dfref:.17e}\n'); np.savetxt(out,np.column_stack([se,pv]),fmt='%.17e');np.savetxt(out,cv,fmt='%.17e')
    print(f'{direct} direct reduced-model panel comparisons; {zero} zero-frequency limits')

if __name__=='__main__':
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        generate_ordinary(); generate_refits()
