#!/usr/bin/env python3
"""Independent constrained split-variable optimization, polished by score roots."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, LinearConstraint
import statsmodels.api as sm
warnings.filterwarnings('ignore')
OUT=Path(__file__).resolve().parents[1]/'test/fixtures/glm_power_links_regularized_reference.dat'
rng=np.random.default_rng(3702026)
cases=[];direct=0;attempts=0
for fam,power in [(1,1),(1,-1),(2,1),(2,-1),(2,-2)]:
    p=float(fam+1)
    family=(sm.families.Gamma if fam==1 else sm.families.InverseGaussian)(link={
        1:sm.families.links.Identity,-1:sm.families.links.InversePower,-2:sm.families.links.InverseSquared}[power]())
    for j in range(16):
        n=60+3*j;k=5;ins=j%3==0;refit=j%4!=3
        l1=[1.,.65,0.,.25][j%4];phi=[1.,.5,1.8,1.][j%4]
        x=np.c_[np.ones(n),rng.uniform(-.6,.6,(n,k-1))]
        off=rng.uniform(-.07,.07,n) if j%2 else np.zeros(n)
        beta=np.array([1.1,.18,-.15,0.,0.]);start=np.zeros(k);start[0]=1.
        a=np.full(k,.045+.03*(j%3));a[0]=0. if j%2 else .03
        if j%3==1:a[2:]*=np.linspace(.5,1.5,k-2)
        if j in (12,14,15):
            x=x[:,1:];k-=1;beta=beta[1:];start=start[1:];a=a[1:];ins=False;off+=1.1
        if j==13:x[:,-1]=x[:,-2];l1=.25;refit=False
        if j==14:beta[:]=0.;a[:]=10.;l1=1.
        if j==15:x+=1.;beta=np.array([.6,.25,.15,.1]);start=beta.copy();l1=0.;refit=False
        mu=(x@beta+off)**(1/power)
        y=rng.gamma(6.,mu/6.) if fam==1 else rng.wald(mu,np.full(n,8.))
        l=a*l1;r=a*(1-l1)
        def smooth(b,ridge=r):
            eta=x@b+off
            if np.any(eta<=0):return 1e30,np.zeros(k)
            m=eta**(1/power);der=m/(power*eta)
            d=y/m-1+np.log(m/y) if fam==1 else (y/m-1)**2/(2*y)
            return np.mean(d)/phi+.5*np.dot(ridge,b*b),x.T@((m-y)*der/m**p)/(n*phi)+ridge*b
        def split(z):
            b=z[:k]-z[k:];f,g=smooth(b)
            return f+l@(z[:k]+z[k:]),np.r_[g+l,-g+l]
        con=LinearConstraint(np.c_[x,-x],1e-9-off,np.inf)
        opt=minimize(split,np.r_[np.maximum(start,0),np.maximum(-start,0)],jac=True,method='SLSQP',
                     bounds=[(0,None)]*(2*k),constraints=[con],options={'ftol':1e-13,'maxiter':1000})
        b=opt.x[:k]-opt.x[k:];b[np.abs(b)<1e-7]=0
        selected=np.flatnonzero((b!=0)|(l==0))
        def polish(b,ridge,pen):
            def eq(v):
                c=np.zeros(k);c[selected]=v;return smooth(c,ridge)[1][selected]+pen
            c=np.zeros(k)
            if len(selected):
                rr=root(eq,b[selected],tol=1e-11);assert max(abs(eq(rr.x)))<2e-8
                c[selected]=rr.x
            assert min(x@c+off)>0
            return c
        b=polish(b,r,l[selected]*np.sign(b[selected]));obj,g=smooth(b);obj+=l@abs(b)
        kkt=np.max(np.where(b!=0,abs(g+l*np.sign(b)),np.maximum(abs(g)-l,0)))
        assert kkt<2e-8,(fam,power,j,kkt,opt.message)
        model=sm.GLM(y,x,family=family,offset=off.copy())
        np.testing.assert_allclose(g,-model.score(b,scale=phi)/n+r*b,atol=2e-11)
        if phi==1 and l1>0 and j<12:
            attempts+=1
            try:
                sr=sm.GLM(y,x,family=family,offset=off.copy()).fit_regularized(
                    alpha=a,L1_wt=l1,start_params=start.copy(),maxiter=300,cnvrg_tol=1e-11)
                if np.all(x@sr.params+off>0) and max(abs(sr.params-b))<3e-6:direct+=1
            except (ValueError,ArithmeticError):pass
        bf=b.copy();cov=np.zeros((k,k))
        if refit:
            bf=polish(b,np.zeros(k),np.zeros(len(selected)))
            fm=(x@bf+off)**(1/power);der=fm/(power*(x@bf+off));xx=x[:,selected]
            if len(selected):cov[np.ix_(selected,selected)]=np.linalg.inv(xx.T@((der**2/fm**p/phi)[:,None]*xx))
            assert max(abs(model.score(bf,scale=phi)[selected]),default=0)<2e-7
        fm=(x@bf+off)**(1/power);dev=family.deviance(y,fm,scale=1.);pear=sum((y-fm)**2/fm**p)
        ll=model.loglike(bf,scale=phi);penalty=a@(l1*abs(b)+.5*(1-l1)*b*b)
        np.testing.assert_allclose(obj,family.deviance(y,(x@b+off)**(1/power))/(2*n*phi)+penalty,atol=1e-12)
        cases.append((fam,power,n,k,ins,phi,l1,refit,y,x[:,1:] if ins else x,off,a,start,b,bf,cov,fm,dev,pear,ll,obj,penalty,selected))
def fmt(a):return ' '.join(format(float(v),'.17g') for v in np.asarray(a).ravel())+'\n'
with OUT.open('w') as f:
    f.write(f'{len(cases)}\n')
    for fam,power,n,k,ins,phi,l1,refit,y,x,off,a,start,b,bf,cov,fm,dev,pear,ll,obj,penalty,selected in cases:
        f.write(f'{fam} {power} {n} {k} {int(ins)} {phi:.17g} {l1:.17g} {int(refit)} {len(selected)}\n')
        for row in (y,off,a,start):f.write(fmt(row))
        for row in x:f.write(fmt(row))
        for row in (b,bf,fm,[dev,pear,ll,obj,penalty]):f.write(fmt(row))
        for row in cov:f.write(fmt(row))
        if len(selected):f.write(' '.join(str(v+1) for v in selected)+'\n')
print(f'{len(cases)} independent reference fits; {direct}/{attempts} direct statsmodels regularized comparisons agree')
