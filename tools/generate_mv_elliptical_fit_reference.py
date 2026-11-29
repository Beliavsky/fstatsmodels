#!/usr/bin/env python3
"""Independent weighted Gaussian/t likelihood optimization in Cholesky coordinates."""
from pathlib import Path
import numpy as np
from scipy import optimize, special, stats

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(637295)


def reference(x, w, nu, estimate, r, bounds):
    """Optimize the joint observed (penalized) likelihood, not EM updates."""
    n, p = x.shape
    keep = w > 0
    raw = w[keep]
    w = raw / raw.sum()
    x = x[keep]
    center = w @ x
    unit = np.sqrt(w @ ((x-center)**2))
    z = (x-center)/unit
    a, b = np.tril_indices(p)
    diag = a == b
    p2 = len(a)
    init_s = (1-r)*((z*w[:, None]).T @ z) + r*np.eye(p)
    if nu == np.inf:
        mu, s = np.zeros(p), init_s
    else:
        def unpack(v):
            l = np.zeros((p, p))
            l[a,b] = v[p:p+p2]
            l[a[diag],b[diag]] = np.exp(v[p:p+p2][diag])
            return v[:p], l, np.exp(v[-1]) if estimate else nu

        def criterion(v):
            mu,l,df = unpack(v)
            inv = np.linalg.solve(l.T, np.linalg.solve(l,np.eye(p)))
            diff = z-mu
            d = np.einsum('ni,ij,nj->n',diff,inv,diff)
            ld = 2*np.log(np.diag(l)).sum()
            norm = special.gammaln((df+p)/2)-special.gammaln(df/2)-p/2*np.log(df*np.pi)
            ll = norm - ld/2 - (df+p)/2*(w@np.log1p(d/df))
            post = (df+p)/(df+d)
            q = w*post
            scatter = (diff*q[:,None]).T@diff
            grad_mu = (1-r)*((q@diff)@inv)
            grad_s = .5*(inv@((1-r)*scatter+r*np.eye(p))@inv-inv)
            grad_l = (2*grad_s@l)[a,b]
            grad_l[diag] *= l[a[diag],b[diag]]
            grad = np.r_[grad_mu,grad_l]
            if estimate:
                grad_df = .5*df*(special.digamma((df+p)/2)-special.digamma(df/2)-p/df
                                  -w@np.log1p(d/df)+(1+p/df)*(w@(d/(df+d))))
                grad = np.r_[grad,(1-r)*grad_df]
            obj = (1-r)*ll-.5*r*(ld+np.trace(inv))
            return -obj,-grad

        l = np.linalg.cholesky(init_s)
        q = l[a,b].copy()
        q[diag] = np.log(q[diag])
        start = np.r_[np.zeros(p),q]
        box = [(None,None)]*len(start)
        if estimate:
            box += [(np.log(bounds[0]),np.log(bounds[1]))]
        solutions=[]
        for start_df in ([nu,1.5,25.] if estimate else [nu]):
            v = np.r_[start,np.log(np.clip(start_df,*bounds))] if estimate else start
            sol=optimize.minimize(criterion,v,jac=True,method='L-BFGS-B',bounds=box,
                                  options={'maxiter':3000,'ftol':2e-15,'gtol':1e-10,'maxls':60})
            solutions.append(sol)
        sol=min(solutions,key=lambda q:q.fun)
        # Refine interior solutions by solving the independent score equations.
        if not estimate or (sol.x[-1]>box[-1][0]+1e-5 and sol.x[-1]<box[-1][1]-1e-5):
            rt=optimize.root(lambda v: criterion(v)[1],sol.x,tol=1e-10)
            if np.max(np.abs(criterion(rt.x)[1])) < 1e-7 and criterion(rt.x)[0] <= sol.fun+1e-10:
                sol.x=rt.x
        mu,l,nu=unpack(sol.x)
        s=l@l.T
        grad=criterion(sol.x)[1]
        if estimate and abs(sol.x[-1]-box[-1][0])<1e-7: grad[-1]=min(0,grad[-1])
        if estimate and abs(sol.x[-1]-box[-1][1])<1e-7: grad[-1]=max(0,grad[-1])
        assert np.max(np.abs(grad)) < 2e-6, (sol.message,grad)
    delta=np.einsum('ni,ij,nj->n',z-mu,np.linalg.inv(s),z-mu)
    mu=center+unit*mu
    shape=s*np.outer(unit,unit)
    if nu==np.inf:
        logpdf=stats.multivariate_normal.logpdf(x,mean=mu,cov=shape)
        tau=np.ones_like(delta)
    else:
        logpdf=stats.multivariate_t.logpdf(x,loc=mu,shape=shape,df=nu)
        tau=(nu+p)/(nu+delta)
    post=np.zeros(n);post[keep]=tau
    ll=raw@logpdf
    llz=ll/raw.sum()+np.log(unit).sum()
    objective=(1-r)*llz-.5*r*(np.linalg.slogdet(s)[1]+np.trace(np.linalg.inv(s)))
    return mu,shape,nu,ll,post,objective


def main():
    cases=[]
    for p in [1,2,3,5]:
        for variant in range(3):
            n=85+7*p+variant*5
            l=RNG.normal(size=(p,p))*.3+np.eye(p)
            base=RNG.normal(size=(n,p))@l.T
            if variant!=0:
                base/=np.sqrt(RNG.chisquare(3.0+variant,n)/(3.0+variant))[:,None]
                base[0,:]+=7
            x=base*np.geomspace(.6,2.1,p)+np.linspace(-1.5,2.0,p)
            w=np.ones(n) if variant==0 else RNG.integers(0,5,n).astype(float)/ (1.0 if variant==1 else 2.0)
            for nu,estimate,r in [(np.inf,False,0.),(np.inf,False,.2),(1.5,False,0.),
                                  (7.5,False,.15),(5.,True,0.),(8.,True,.2)]:
                bounds=np.array([.5,60.])
                cases.append((x,w,nu,estimate,r,bounds))
    # Explicit upper and lower df constraints, using the same heavy-tailed data.
    x=RNG.standard_t(2,size=(140,2)); w=np.ones(len(x))
    for bounds in [np.array([10.,15.]),np.array([.1,.5])]:
        cases.append((x,w,4.,True,0.1,bounds))
    fn=ROOT/'test/fixtures/mv_elliptical_fit_reference.dat'
    with fn.open('w') as f:
        print(len(cases),file=f)
        def row(v): print(' '.join(f'{a:.17e}' for a in np.ravel(v)),file=f)
        for idx,(x,w,nu,estimate,r,bounds) in enumerate(cases,1):
            n,p=x.shape
            mu,s,df,ll,post,obj=reference(x,w,nu,estimate,r,bounds)
            print(n,p,int(nu==np.inf),int(estimate),file=f)
            row([0 if nu==np.inf else nu,r,*bounds])
            for i in range(n):row(np.r_[w[i],x[i]])
            row([0 if df==np.inf else df,ll,obj])
            row(mu)
            for i in range(p):row(s[i])
            row(post)
            print(f'{idx}/{len(cases)} p={p} df={df:.8g} reg={r:g}',flush=True)
    print(f'Wrote {len(cases)} independent reference fits to {fn}')

if __name__=='__main__':main()
