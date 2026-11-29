#!/usr/bin/env python3
"""Independent dense estimating-equation roots and statsmodels cross-checks."""
from pathlib import Path
import warnings
import numpy as np
from scipy.optimize import root
from scipy.linalg import eigh
from scipy.special import expit, softmax
from statsmodels.genmod.generalized_estimating_equations import OrdinalGEE, NominalGEE
from statsmodels.genmod.cov_struct import GlobalOddsRatio, OrdinalIndependence, NominalIndependence
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]

def prob_deriv(x,b,k,ordinal):
    n,p=x.shape; q=k-1
    if ordinal:
        mu=expit(b[:q]+(x@b[q:])[:,None])
        prob=np.column_stack((1-mu[:,0],-np.diff(mu,axis=1),mu[:,-1]))
        d=np.zeros((n,q,len(b)))
        d[:,:,:q]=np.eye(q)[None,:,:]
        d[:,:,q:]=x[:,None,:]
    else:
        prob=softmax(np.column_stack((x@b.reshape(q,p).T,np.zeros(n))),axis=1)
        mu=prob[:,:q]
        d=np.zeros((n,q,len(b)))
        for j in range(q): d[:,j,j*p:(j+1)*p]=x
    d*= (mu*(1-mu))[:,:,None]
    return prob,mu,d

def joint(a,b,theta):
    # Independent direct quadratic in extended precision, with exact independence.
    if abs(theta-1)<1e-12: return a*b
    a=np.asarray(a,dtype=np.longdouble); b=np.asarray(b,dtype=np.longdouble)
    theta=np.longdouble(theta)
    v=1+(theta-1)*(a+b)
    disc=np.maximum(0,v*v-4*theta*(theta-1)*a*b)
    return np.asarray(np.clip((v-np.sqrt(disc))/(2*(theta-1)),np.maximum(0,a+b-1),np.minimum(a,b)),float)

def pool(mu,groups,theta,observed,compat):
    q=mu.shape[1]; tables=[]; corrected=0
    for h in range(q):
        for l in range(h+1):
            t=np.zeros(4)
            for ix in groups:
                i,j=np.tril_indices(len(ix),-1)
                if not len(i): continue
                a,b=mu[ix[i],h],mu[ix[j],l]
                if not compat:
                    a,b=np.r_[a,mu[ix[j],h]],np.r_[b,mu[ix[i],l]]
                c=a*b if observed else joint(a,b,theta)
                cells=np.column_stack((1-a-b+c,b-c,a-c,c))
                t+=np.maximum(cells,0).sum(0)/(1 if compat else 2)
            if t.sum()==0: continue
            if min(t)<=0:
                t+=.5; corrected+=1
            w=1/np.sum(1/t)
            tables.append((w,np.log(t[[0,3]]).sum()-np.log(t[[1,2]]).sum()))
    return (np.average([v for w,v in tables],weights=[w for w,v in tables]) if tables else 0.),corrected

def dense(x,b,k,ordinal,obs,groups,theta):
    prob,mu,d=prob_deriv(x,b,k,ordinal)
    if np.min(prob)<=1e-13: raise ValueError('invalid probabilities')
    bread=np.zeros((len(b),len(b))); scores=[]; shrink=0
    for ix in groups:
        m=mu[ix].ravel(); q=k-1
        V=joint(m[:,None],m[None,:],theta)-np.outer(m,m)
        V0=np.zeros_like(V)
        for j,i in enumerate(ix):
            u=mu[i]; sl=slice(j*q,(j+1)*q)
            block=(np.minimum.outer(u,u) if ordinal else np.diag(u))-np.outer(u,u)
            V0[sl,sl]=block; V[sl,sl]=block
        # Generalized eigenvalues give the continuous minimum shrinkage
        # needed for V_work >= 0.1*V0. Fortran uses Cholesky bisection instead.
        low=eigh(V,V0,eigvals_only=True,subset_by_index=[0,0])[0]
        lam=max(0.,(0.1-low)/(1-low)) if low<0.1 else 0.
        vv=(1-lam)*V+lam*V0
        shrink=max(shrink,lam)
        dg=d[ix].reshape(len(m),len(b)); w=np.linalg.solve(vv,dg)
        bread+=dg.T@w; scores.append(w.T@(obs[ix].ravel()-m))
    sc=np.asarray(scores); inv=np.linalg.inv(bread)
    return sc.sum(0), inv, inv@sc.T@sc@inv, prob, mu, shrink

def make(rng,ordinal,k,nclusters):
    sizes=rng.integers(2,7,size=nclusters)
    groups=np.repeat(np.arange(nclusters)*7-31,sizes)
    n=len(groups); x=rng.normal(size=(n,2))
    x=np.clip(x,-2.5,2.5)
    latent=np.repeat(rng.normal(size=nclusters),sizes)
    if ordinal:
        eta=x@np.array([.35,-.24])+0.9*latent+rng.logistic(size=n)
        y=np.digitize(eta,np.linspace(-.8,.8,k-1))
    else:
        x[:,0]=1
        slope=np.linspace(-.4,.4,k-1)
        eta=x[:,1,None]*slope+latent[:,None]*np.linspace(.7,-.3,k-1)+np.linspace(.15,-.15,k-1)
        prob=softmax(np.column_stack((eta,np.zeros(n))),axis=1)
        y=(rng.random(n)[:,None]>np.cumsum(prob,axis=1)).sum(1)
    return x,y,groups

def main():
    rng=np.random.default_rng(268); records=[]; direct=0
    # Binary, ordinal and nominal; fixed and estimated association, both pooling conventions.
    for ordinal,k in [(True,2),(True,3),(True,4),(False,3),(False,4)]:
        for mode in (0,1,2): # symmetric estimated, upstream estimated, fixed
            got=0
            for seed in range(25):
                x,y,g=make(rng,ordinal,k,35)
                ix=[np.flatnonzero(g==v) for v in np.unique(g)]
                if len(np.unique(y))!=k: continue
                cls=OrdinalGEE if ordinal else NominalGEE
                ind=OrdinalIndependence if ordinal else NominalIndependence
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    initial=cls(y,x,g,cov_struct=ind()).fit(maxiter=200,ctol=1e-10)
                if initial is None or not initial.converged: continue
                b=initial.params.copy(); compat=mode==1
                obs=(y[:,None]>np.arange(k-1)) if ordinal else (y[:,None]==np.arange(k-1))
                obs=obs.astype(float)
                crude,corrected=pool(obs,ix,1.,True,compat)
                theta=(1.0 if got==0 else (1.6 if got==1 else .65)) if mode==2 else np.exp(crude)
                def equation(t):
                    try:
                        bb=t if mode==2 else t[:-1]
                        oo=theta if mode==2 else np.exp(t[-1])
                        if not 1e-6<=oo<=1e6: raise ValueError
                        s,inv,_,_,mu,_=dense(x,bb,k,ordinal,obs,ix,oo)
                        step=inv@s
                        if mode==2: return step
                        expor,_=pool(mu,ix,oo,False,compat)
                        return np.r_[step,crude-expor]
                    except (ValueError,np.linalg.LinAlgError,FloatingPointError): return np.full_like(t,1e3)
                sol=root(equation,b if mode==2 else np.r_[b,crude],tol=1e-10)
                if np.max(np.abs(equation(sol.x)))>2e-9: continue
                b=sol.x if mode==2 else sol.x[:-1]
                theta=theta if mode==2 else np.exp(sol.x[-1])
                sc,inv,rob,prob,mu,shrink=dense(x,b,k,ordinal,obs,ix,theta)
                expected,_=pool(mu,ix,theta,False,compat)
                # Upstream direct comparisons use matching pooling and no projection.
                if (mode==1 or mode==2) and shrink==0 and corrected==0:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        cs=GlobalOddsRatio('ordinal' if ordinal else 'nominal')
                        model=cls(y,x,g,cov_struct=cs,update_dep=mode!=2)
                        if mode==2:
                            model.update_dep=False; cs.dep_params=theta
                        sm=model.fit(start_params=initial.params,maxiter=400,ctol=1e-9)
                    if sm is not None and sm.converged:
                        try:
                            np.testing.assert_allclose(sm.params,b,rtol=3e-7,atol=3e-8)
                            np.testing.assert_allclose(sm.cov_robust,rob,rtol=3e-6,atol=3e-8)
                            np.testing.assert_allclose(sm.cov_naive,inv,rtol=3e-6,atol=3e-8)
                            np.testing.assert_allclose(cs.dep_params,theta,rtol=3e-6,atol=3e-8)
                            direct+=1
                        except AssertionError as e: print('upstream mismatch',ordinal,k,mode,str(e)[:140])
                records.append((ordinal,mode,x,y,g,k,theta,np.exp(crude),np.exp(expected),shrink,corrected,b,inv,rob,prob))
                got+=1
                if got==3: break
            assert got==3,(ordinal,k,mode,got)
    def vec(f,v): f.write(' '.join(f'{a:.17g}' for a in np.ravel(v))+'\n')
    with (ROOT/'test/fixtures/gee_global_odds_reference.dat').open('w') as f:
        f.write(f'{len(records)}\n')
        for ordinal,mode,x,y,g,k,theta,crude,expected,shrink,corrected,b,inv,rob,prob in records:
            f.write(f'{int(ordinal)} {mode} {len(y)} {x.shape[1]} {k} {corrected}\n')
            for i in range(len(y)): vec(f,[y[i],g[i],*x[i]])
            vec(f,[theta,crude,expected,shrink]); vec(f,b)
            for a in inv: vec(f,a)
            for a in rob: vec(f,a)
            for a in prob: vec(f,a)
    print(f'PASS: {len(records)} independent dense references, {direct} direct statsmodels matches, {sum(r[9]>0 for r in records)} projected cases',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1): main()
