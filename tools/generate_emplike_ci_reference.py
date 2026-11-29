#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independent SLSQP reference: optimize endpoints in probability coordinates."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import minimize, root, brentq
from scipy.stats import chi2
from statsmodels.emplike.descriptive import DescStat
ROOT = Path(__file__).resolve().parents[1]


def moment(x, y, q, mode):
    # q=n*w; normalize for trial evaluations off the simplex.
    s=q.sum(); p=q/s
    m=p@x; d=x-m; v=p@(d*d)
    if mode==1: val, grad=m,d
    elif mode==2: val,grad=v,d*d-v
    elif mode==3:
        z=d/np.sqrt(v); val=p@(z**3)
        grad=z**3-3*z-val-1.5*val*(z*z-1)
    elif mode==4:
        z=d/np.sqrt(v); t=p@(z**3); k=p@(z**4)
        val=k-3; grad=z**4-k-4*t*z-2*k*(z*z-1)
    else:
        e=y-p@y; u=p@(e*e); z=d/np.sqrt(v); h=e/np.sqrt(u)
        val=p@(z*h); grad=z*h-.5*val*(z*z+h*h)
    return val,grad/s


def endpoints(x,y,mode,alpha,rng):
    n=len(x); c=chi2.isf(alpha,1)
    cons=[{'type':'eq','fun':lambda q:q.sum()-n, 'jac':lambda q:np.ones(n)},
          {'type':'ineq','fun':lambda q:c+2*np.log(q).sum(), 'jac':lambda q:2/q}]
    def single_lr(q): return -2*(np.log(q)+(n-1)*np.log((n-q)/(n-1)))
    qlo=brentq(lambda q:single_lr(q)-c, np.exp(-c/2-2),1.)*.999
    qhi=min(n,brentq(lambda q:single_lr(q)-c,1.,n-1e-10)*1.001)
    bounds=[(qlo,qhi)]*n
    best=[]
    for sign in [-1,1]:
        candidates=[]
        for j,q in enumerate([np.ones(n),rng.uniform(.7,1.3,n),rng.uniform(.5,1.5,n),np.ones(n)]):
            if j==3 and candidates: break
            q=q/q.mean()
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                sol=minimize(lambda q:-sign*moment(x,y,q,mode)[0],q,
                             jac=lambda q:-sign*moment(x,y,q,mode)[1],
                             method='SLSQP' if j<3 else 'trust-constr',bounds=bounds,constraints=cons,
                             options={'ftol':1e-9,'maxiter':200} if j<3 else {'gtol':1e-10,'maxiter':1000})
            q=sol.x.copy()
            # Refine the SLSQP candidate by solving independent primal KKT
            # equations in log weights and two Lagrange multipliers.
            val,g=moment(x,y,q,mode)
            lr=-2*np.log(q/q.mean()).sum()
            if lr>=c-1e-5:
                mat=np.column_stack([np.ones(n),1/q]); coef=np.linalg.lstsq(mat,sign*g*n,rcond=None)[0]
                def equations(t):
                    w=np.exp(np.clip(t[:n],-50,50))
                    _,grad=moment(x,y,w,mode)
                    return np.r_[sign*grad*n-t[n]-t[n+1]/w, w.mean()-1.,(-2*np.log(w).sum()-c)/n]
                rr=root(equations,np.r_[np.log(q),coef],tol=1e-11)
                if np.max(np.abs(equations(rr.x)))<1e-8:
                    q=np.exp(rr.x[:n])
            p=q/q.sum(); val,g=moment(x,y,q,mode)
            lr=-2*np.log(n*p).sum()
            if lr<c-1e-6:
                graderr=np.max(np.abs(g-g.mean()))
            else:
                a=np.column_stack([np.ones(n),1/q]); coef=np.linalg.lstsq(a,sign*g,rcond=None)[0]
                graderr=max(np.max(np.abs(a@coef-sign*g)),max(0.,coef[1]))
            if abs(q.mean()-1)<2e-8 and lr<=c+2e-7 and graderr<3e-6:
                candidates.append((sign*val,p,lr))
        if not candidates:
            raise RuntimeError(f'No reference endpoint: {mode} {alpha} {sign}')
        val,p,lr=max(candidates,key=lambda t:t[0]); best.append((sign*val,p,lr))
    return best


def main():
    rng=np.random.default_rng(470236); cases=[]; upstream=0; upstream_err=0.; skipped=0
    for i in range(16):
        n=[12,23,40,60][i%4]; alpha=[.05,.10,.01,.20][(i//4)%4]
        x=[lambda:rng.normal(size=n),lambda:rng.gamma(2,size=n),
           lambda:rng.standard_t(4,size=n),lambda:rng.uniform(-2,3,size=n),
           lambda:rng.lognormal(0,.8,size=n)][i%5]()
        if i%7==0: x=np.round(x,1)
        if i==12: x=np.linspace(-2,2,n)
        if i==13: x=np.r_[np.linspace(-1,1,n-1),6.]
        if i==14: x=np.r_[np.linspace(-1,1,n-2),-4.,4.]
        if i==15: x=rng.normal(size=n)
        x=(x-x.mean())/x.std()
        y=[-.75,-.35,.1,.45,.8][i%5]*x+rng.normal(size=n)*.7
        y=(y-y.mean())/y.std()
        for mode in range(1,6):
            ep=endpoints(x,y,mode,alpha,rng)
            (lo,wl,ll),(hi,wu,lu)=ep
            est=moment(x,y,np.ones(n),mode)[0]; crit=chi2.isf(alpha,1)
            cases.append((mode,n,alpha,est,lo,hi,crit,ll,lu,x.copy(),y.copy(),wl,wu))
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    blo=lo-.03*(est-lo); bhi=hi+.03*(hi-est)
                    d=DescStat(x*4)
                    if mode==1:
                        got=np.array(d.ci_mean(sig=alpha,method='nested-brent'))/4
                    elif mode==2:
                        got=np.array(d.ci_var(lower_bound=max(.000001,blo*16),upper_bound=bhi*16,sig=alpha))/16
                    elif mode==3:
                        got=d.ci_skew(sig=alpha,lower_bound=blo,upper_bound=bhi)
                    elif mode==4:
                        got=d.ci_kurt(sig=alpha,lower_bound=max(-1.999999,blo),upper_bound=bhi)
                    else:
                        got=DescStat(np.column_stack([x,y])).ci_corr(sig=alpha,lower_bound=max(-.999999,blo),upper_bound=min(.999999,bhi))
                err=np.max(np.abs(np.asarray(got)-[lo,hi])/np.maximum(1,np.abs([lo,hi])))
                if np.isfinite(err) and err<2e-5:
                    upstream+=1; upstream_err=max(upstream_err,err)
                else: skipped+=1; print('Upstream mismatch',i,mode,got,[lo,hi],flush=True)
            except (ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError) as exc:
                skipped+=1; print('Upstream failed',i,mode,str(exc)[:100],flush=True)
        print('Generated dataset',i+1, 'Python matches',upstream,flush=True)
    # Two-point support: variance upper bound can occur strictly INSIDE LR region.
    x=np.r_[np.zeros(5),np.ones(7)]; y=np.zeros(len(x)); n=len(x); a=.05
    ep=endpoints(x,y,2,a,rng); (lo,wl,ll),(hi,wu,lu)=ep
    cases.append((2,n,a,x.var(),lo,hi,chi2.isf(a,1),ll,lu,x,y,wl,wu))
    print(f'{len(cases)} independent references; {upstream} direct statsmodels matches; {skipped} other; max discrepancy {upstream_err:.6g}')
    path=ROOT/'test'/'fixtures'/'emplike_ci_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for mode,n,alpha,est,lo,hi,c,ll,lu,x,y,wl,wu in cases:
            f.write(f'{mode} {n} '+' '.join(f'{a:.17g}' for a in [alpha,est,lo,hi,c,ll,lu])+'\n')
            for row in zip(x,y,wl,wu): f.write(' '.join(f'{a:.17g}' for a in row)+'\n')

if __name__=='__main__': main()
