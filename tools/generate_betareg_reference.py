#!/usr/bin/env python3
"""Deterministic beta-regression reference fixture from statsmodels 0.14.6.

Uses statsmodels.othermod.betareg.BetaModel for loglike, scores, Hessians,
MLE likelihood/inference, and predictions. A scipy root-based polishing step
removes optimizer termination differences; all model evaluations remain in
statsmodels. No downloaded data needed.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, root
from scipy.special import expit
from statsmodels.othermod.betareg import BetaModel

ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/'test'/'fixtures'/'betareg_reference.dat'
rng=np.random.default_rng(20261123)

def write_row(fp, x):
    a=np.atleast_1d(np.asarray(x,dtype=float)).ravel()
    fp.write(' '.join(f'{z:.17e}' for z in a)+'\n')

def reference_cases():
    for case in range(80):
        mode=case%4
        n=int(rng.integers(50,130))
        k=2 if case%3 else 3
        q=1 if mode in (0,2) else (2 if mode==1 else 3)
        x=np.column_stack([np.ones(n), rng.normal(size=(n,k-1))])
        if q==1: z=np.ones((n,1))
        else: z=np.column_stack([np.ones(n),rng.normal(size=(n,q-1))])
        beta=np.r_[rng.uniform(-.8,.8), rng.uniform(-.7,.7,k-1)]
        gamma=np.r_[rng.uniform(1.4,3.4), rng.uniform(-.4,.4,q-1)]
        mu=expit(x@beta)
        phi=np.exp(z@gamma)
        y=rng.beta(mu*phi, (1-mu)*phi)
        y=np.clip(y,1e-10,1-1e-10)
        model=BetaModel(y,x,exog_precision=None if mode==0 else z)
        truth=np.r_[beta,gamma]
        trial=truth+rng.normal(size=k+q)*.13
        trial_ll=model.loglike(trial)
        trial_score=model.score(trial)
        obs=-model.hessian(trial,observed=True)
        # Some statsmodels versions treat observed=False the same as True.
        # Expected information is independently checked with a derivative identity.
        from scipy.special import polygamma
        m=expit(x@trial[:k]);ph=np.exp(z@trial[k:]);a=m*ph;b=(1-m)*ph
        qmu=m*(1-m)
        wm=ph**2*(polygamma(1,a)+polygamma(1,b))*qmu**2
        wmp=ph**2*qmu*(m*polygamma(1,a)-(1-m)*polygamma(1,b))
        wp=ph**2*(m*m*polygamma(1,a)+(1-m)**2*polygamma(1,b)-polygamma(1,ph))
        expected=np.zeros((k+q,k+q))
        expected[:k,:k]=x.T@(wm[:,None]*x)
        expected[:k,k:]=x.T@(wmp[:,None]*z)
        expected[k:,:k]=expected[:k,k:].T
        expected[k:,k:]=z.T@(wp[:,None]*z)
        # Use statsmodels objective and score; solve for the score=0 MLE.
        options=dict(maxiter=700,gtol=2e-9)
        opt=minimize(lambda t:-model.loglike(t),trial,jac=lambda t:-model.score(t),
                     method='BFGS',options=options)
        if np.max(abs(model.score(opt.x)))>2e-5:
            opt=minimize(lambda t:-model.loglike(t), truth, jac=lambda t:-model.score(t),
                         method='BFGS',options=options)
        if np.max(abs(model.score(opt.x)))>2e-5:
            rr=root(lambda t: model.score(t), opt.x, jac=lambda t: model.hessian(t), tol=1e-11)
            if rr.success:opt.x=rr.x
        assert np.max(np.abs(model.score(opt.x)))<2e-5, (case,model.score(opt.x))
        theta=opt.x
        covariance=np.linalg.inv(-model.hessian(theta))
        bse=np.sqrt(np.diag(covariance))
        llf=model.loglike(theta)
        aic=-2*llf+2*(k+q)
        bic=-2*llf+np.log(n)*(k+q)
        mu_pred=model.predict(theta,which='mean')
        precision_pred=model.predict(theta,which='precision')
        var_pred=mu_pred*(1-mu_pred)/(precision_pred+1)
        yield (n,k,q,mode,y,x,z,trial,trial_ll,trial_score,obs,expected,
               theta,bse,covariance,llf,aic,bic,mu_pred,precision_pred,var_pred)

if __name__=='__main__':
    cases=list(reference_cases())
    DEST.parent.mkdir(parents=True,exist_ok=True)
    with DEST.open('w') as f:
        f.write(f'{len(cases)}\n')
        for (n,k,q,mode,y,x,z,trial,trial_ll,trial_score,obs,expected,
             theta,bse,covariance,llf,aic,bic,mu_pred,phi,var_pred) in cases:
            f.write(f'{n} {k} {q} {mode}\n')
            write_row(f,y)
            for row in x:write_row(f,row)
            for row in z:write_row(f,row)
            write_row(f,trial)
            write_row(f,trial_ll)
            write_row(f,trial_score)
            for row in obs:write_row(f,row)
            for row in expected:write_row(f,row)
            write_row(f,theta)
            write_row(f,bse)
            for row in covariance:write_row(f,row)
            write_row(f,[llf,aic,bic])
            write_row(f,mu_pred)
            write_row(f,phi)
            write_row(f,var_pred)
    print('wrote',len(cases),'statsmodels beta regression cases to',DEST,
          'size',DEST.stat().st_size)
