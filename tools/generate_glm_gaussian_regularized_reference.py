#!/usr/bin/env python3
"""Weighted Gaussian elastic net: independent constrained optimization.

Fixed penalty scale is explicit; selected refits estimate Pearson dispersion.
Upstream ridge is compared with its scale type fixed, since its default
scale-estimating optimizer does not minimize this fixed-scale objective.
"""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, LinearConstraint
import statsmodels.api as sm

OUT = Path(__file__).resolve().parents[1]/'test/fixtures/glm_gaussian_regularized_reference.dat'
rng = np.random.default_rng(3892026)
cases=[]
direct=attempts=ridge_direct=ridge_attempts=refits=0
ridge_max=0.
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    for lid in range(5): # identity, log, negative, mixed-sign and positive inverse
        for j in range(12):
            n,k=78+j,5
            ins=j%2==0
            rf=j not in (2,5,9)
            fixed=rf and j in (3,8)
            l1=[1.,.6,0.,1.,.7,0.,1.,.4,0.,.75,1.,.55][j]
            phi=[1.,.6,1.4,1.][j%4]
            x=np.c_[np.ones(n),rng.uniform(-.65,.65,(n,k-1))]
            off=rng.uniform(-.1,.1,n)
            expo=rng.uniform(.85,1.2,n) if lid==1 else np.ones(n)
            if lid==3: off += np.where(np.arange(n)%2==0,1.2,-1.2)
            base=off+np.log(expo)
            beta=np.array([[-.35,.65,-.4,0.,0.],[.15,.35,-.25,0.,0.],
                           [-.85,.18,-.12,0.,0.],[.03,.15,-.12,0.,0.],[.85,.18,-.12,0.,0.]][lid])
            start=np.array([[0.,0.,0.,0.,0.],[.1,0.,0.,0.,0.],[-.9,0.,0.,0.,0.],
                            [0.,0.,0.,0.,0.],[.9,0.,0.,0.,0.]][lid])
            link_cls=[sm.families.links.Identity,sm.families.links.Log,
                      sm.families.links.InversePower,sm.families.links.InversePower,sm.families.links.InversePower][lid]
            family=sm.families.Gaussian(link=link_cls())
            signs=np.sign(x@start+base) if lid>=2 else None
            vw=rng.uniform(.6,1.7,n)
            fw=rng.integers(1,4,n).astype(float)
            if j%4==1: fw=rng.uniform(.2,2.8,n)
            elif j%4==2: fw[::6]=0.
            elif j%4==3: fw[:]=1.; vw[:]=1.
            iw=fw*vw
            y=family.link.inverse(x@beta+base)+rng.normal(0.,.38/np.sqrt(vw),n)
            a=np.full(k,.045+.015*(j%3)); a[0]=0. if ins else .02
            a[1:]*=np.linspace(.7,1.6,k-1)
            if j==7 and lid in (0,1,3): a[:]=50. # empty model, including valid offset-only inverse
            l,ridge=a*l1,a*(1-l1)
            active=fw>0
            def model_for(d):
                return sm.GLM(y[active],d[active],family=sm.families.Gaussian(link=link_cls()),
                              offset=base[active],freq_weights=fw[active],var_weights=vw[active])
            model=model_for(x)
            cut=1e-3
            def smooth(b, r=ridge):
                eta=x@b+base
                if lid>=2:
                    q=signs*eta
                    z=signs*np.maximum(q,cut)
                    mean=1/z; der=-mean**2
                    val=.5*(y-mean)**2
                    g=(mean-y)*der
                    # linear extension for infeasible evaluations
                    val+=g*(eta-z)
                elif lid==1:
                    z=np.clip(eta,-30,30); mean=np.exp(z); der=mean
                    g=(mean-y)*der; val=.5*(y-mean)**2+g*(eta-z)
                else:
                    mean=eta; g=mean-y; val=.5*(y-mean)**2
                return iw@val/(n*phi)+.5*r@(b*b), x.T@(iw*g)/(n*phi)+r*b
            def split(z):
                b=z[:k]-z[k:]; f,g=smooth(b)
                return f+l@(z[:k]+z[k:]),np.r_[g+l,-g+l]
            cons=[] if lid<2 else [LinearConstraint(signs[:,None]*np.c_[x,-x],cut-signs*base,np.inf)]
            opt=minimize(split,np.r_[np.maximum(start,0),np.maximum(-start,0)],jac=True,method='SLSQP',
                         bounds=[(0,None)]*(2*k),constraints=cons,options={'ftol':1e-13,'maxiter':1000})
            assert opt.success,(lid,j,opt.message)
            b=opt.x[:k]-opt.x[k:]; b[abs(b)<1e-7]=0.
            selected=np.flatnonzero((b!=0)|(l==0))
            def polish(b,r,pen):
                c=np.zeros(k)
                if len(selected):
                    def eq(v):
                        cc=np.zeros(k); cc[selected]=v
                        return smooth(cc,r)[1][selected]+pen
                    rr=root(eq,b[selected],tol=1e-11)
                    assert max(abs(eq(rr.x)))<1e-8,(lid,j,rr.message)
                    c[selected]=rr.x
                if lid>=2: assert np.all(signs*(x@c+base)>cut)
                return c
            b=polish(b,ridge,l[selected]*np.sign(b[selected]))
            obj,g=smooth(b); obj+=l@abs(b)
            penalty=a@(l1*abs(b)+.5*(1-l1)*b*b)
            assert max(np.where(b!=0,abs(g+l*np.sign(b)),np.maximum(abs(g)-l,0)))<1e-8
            # Confirm score/likelihood on active rows; direct upstream coordinate optimizer
            # is checked separately from the independent constrained optimum.
            assert np.max(abs(g-ridge*b+model.score(b,scale=phi)/n))<1e-9
            a_direct=a*n/active.sum()
            if l1==0:
                ridge_attempts+=1
                model.scaletype=float(phi)
                direct_fit=model.fit_regularized(alpha=a_direct,L1_wt=0.,start_params=start.copy())
                rb=np.asarray(direct_fit.params)
                diff=abs(smooth(rb)[0]-obj)
                ridge_max=max(ridge_max,diff)
                if diff<2e-8: ridge_direct+=1
            else:
                attempts+=1
                direct_fit=model.fit_regularized(alpha=a_direct*phi,L1_wt=l1,start_params=start.copy(),
                                                 maxiter=500,cnvrg_tol=1e-11)
                if np.max(abs(direct_fit.params-b))<4e-6: direct+=1
                else: print('upstream elastic-net coefficient difference',lid,j,np.max(abs(direct_fit.params-b)))
            bf=b.copy(); cov=np.zeros((k,k)); dfs=-1.; pear=-1.; disp=phi
            if rf:
                bf=polish(b,np.zeros(k),np.zeros(len(selected)))
                fm=family.link.inverse(x@bf+base)
                dev=iw@((y-fm)**2); dfs=fw.sum()-len(selected); pear=dev/dfs
                disp=.42 if fixed else pear
                if len(selected):
                    fit=model_for(x[:,selected]).fit(start_params=b[selected],tol=1e-12,maxiter=500,scale=disp)
                    assert np.max(abs(fit.params-bf[selected]))<2e-6,(lid,j,fit.params,bf)
                    cov[np.ix_(selected,selected)]=fit.cov_params()
                    refits+=1
            fm=family.link.inverse(x@bf+base); dev=iw@((y-fm)**2)
            phi_ll=dev/fw.sum() if rf and lid==0 else disp
            ll=family.loglike(y,fm,var_weights=vw,freq_weights=fw,scale=phi_ll)
            cases.append((lid,n,k,int(ins),int(rf),int(fixed),phi,l1,len(selected),int(lid!=3),
                          y,off,expo,fw,vw,a,start,x[:,int(ins):],b,bf,fm,[dev,ll,obj,penalty,disp,dfs,pear],cov,selected))

def fmt(a): return ' '.join(f'{v:.17g}' for v in np.ravel(a))+'\n'
with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for case in cases:
        f.write(fmt(case[:10]))
        y,off,expo,fw,vw,a,start,x,b,bf,fm,stats,cov,sel=case[10:]
        for row in (y,off,expo,fw,vw,a,start,*x,b,bf,fm,stats,*cov): f.write(fmt(row))
        if len(sel): f.write(fmt(sel+1))
print(f'{len(cases)} datasets, {direct}/{attempts} direct elastic-net fits, {ridge_direct}/{ridge_attempts} fixed-scale ridge objectives, max difference {ridge_max:.6g}, {refits} nonempty upstream refits')
