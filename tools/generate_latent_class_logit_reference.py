#!/usr/bin/env python3
"""Independent NumPy/SciPy benchmarks for panel latent-class logit."""
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import root, minimize
from statsmodels.discrete.conditional_models import ConditionalLogit

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(316)

def evaluate(x,y,groups,av,b,w):
    u=np.einsum('njp,pk->njk',x,b)
    u=np.where(av[:,:,None],u,-np.inf)
    lp=u-logsumexp(u,axis=1,keepdims=True)
    # First appearance order, independently from the Fortran hash table.
    labels=list(dict.fromkeys(groups.tolist()))
    idx=np.array([labels.index(v) for v in groups])
    joint=np.broadcast_to(np.log(w/w.sum()),(len(labels),len(w))).copy()
    np.add.at(joint,idx,lp[np.arange(len(y)),y,:])
    gl=logsumexp(joint,axis=1)
    post=np.exp(joint-gl[:,None])
    mlp=logsumexp(lp+np.log(w/w.sum())[None,None,:],axis=2)
    return gl.sum(),post,gl,lp,mlp,np.array(labels),idx

def weighted_fit(x,y,av,r,b,ridge):
    def f(b):
        u=np.where(av,x@b,-np.inf)
        lp=u-logsumexp(u,axis=1,keepdims=True)
        p=np.exp(lp)
        mu=np.einsum('nj,njp->np',p,x)
        z=x-mu[:,None,:]
        ll=r@lp[np.arange(len(y)),y]-.5*ridge*(b@b)
        grad=np.einsum('n,np->p',r,x[np.arange(len(y)),y]-mu)-ridge*b
        H=np.einsum('n,nj,njp,njq->pq',r,p,z,z)+ridge*np.eye(len(b))
        return -ll,-grad,H
    # Use independent SciPy trust-region optimization then solve the
    # first-order equations with its analytic information matrix.
    opt=minimize(lambda z:f(z)[:2],b,jac=True,hess=lambda z:f(z)[2],method='trust-exact',
                 options={'gtol':1e-10,'maxiter':200})
    sol=root(lambda z:f(z)[1],opt.x,jac=lambda z:f(z)[2],tol=1e-11)
    new=sol.x if np.max(np.abs(f(sol.x)[1]))<np.max(np.abs(f(opt.x)[1])) else opt.x
    assert np.max(np.abs(f(new)[1]))<3e-8, (opt.message,f(new)[1])
    return new

def em(x,y,groups,av,b,w,nsteps,ridge):
    # Express ridge in the same scaled coordinate system, but compute
    # differences and scores independently using vectorized arrays.
    refs=np.argmax(av,axis=1)
    z=np.where(av[:,:,None],x-x[np.arange(len(y)),refs,None,:],0.)
    scales=np.max(np.abs(z),axis=(0,1)); scales[scales==0]=1.
    z=z/scales
    b=b*scales[:,None]
    w=w/w.sum()
    ll,post,_,_,_,_,idx=evaluate(z,y,groups,av,b,w)
    lh=[ll]; oh=[ll-.5*ridge*np.sum(b*b)]
    for it in range(nsteps):
        w=post.mean(axis=0)
        b=np.column_stack([weighted_fit(z,y,av,post[idx,c],b[:,c],ridge) for c in range(len(w))])
        ll,post,_,_,_,_,idx=evaluate(z,y,groups,av,b,w)
        lh.append(ll);oh.append(ll-.5*ridge*np.sum(b*b))
    return b/scales[:,None],w,np.array(lh),np.array(oh)

def make_case(c):
    j=2+c%3;p=1+c%3;k=1+c%3
    g=32+c%5*4
    repeats=1 if c%2==0 else 3+c%3
    groups=np.repeat(np.arange(g)*17-100,repeats)
    n=len(groups)
    x=rng.normal(size=(n,j,p))
    av=rng.uniform(size=(n,j))>.16
    av[:,0]=True;av[:,1]=True
    true=rng.normal(size=(p,k))*.7
    w=rng.dirichlet(np.ones(k)*2)
    cl=np.repeat(rng.choice(k,g,p=w),repeats)
    logits=np.where(av,np.einsum('njp,pk->njk',x,true)[np.arange(n),:,cl],-np.inf)
    y=np.argmax(logits+rng.gumbel(size=(n,j)),axis=1)
    perm=rng.permutation(n)
    b=rng.normal(size=(p,k))*.35
    w0=rng.dirichlet(np.ones(k)*2)
    return x[perm],y[perm],groups[perm],av[perm],b,w0

path=ROOT/'test/fixtures/latent_class_logit_reference.dat'
with path.open('w') as f:
    def emit(v):
        a=np.asarray(v).ravel(order='F')
        if a.dtype.kind in 'biu': f.write(' '.join(str(int(i)) for i in a)+'\n')
        else: f.write(' '.join(f'{i:.17g}' for i in a)+'\n')
    neval=36
    emit(neval)
    for c in range(neval):
        x,y,groups,av,b,w=make_case(c)
        # Some cases have severe underflow in ordinary class probabilities.
        if c>=30:b=b*2500
        ll,post,gl,lp,mlp,ids,idx=evaluate(x,y,groups,av,b,w)
        emit([*x.shape,len(w),len(ids)])
        for v in [x,y+1,groups,av,b,w,ids,idx+1,ll,post,gl,np.exp(lp),np.exp(mlp),
                  np.where(av[:,:,None],lp,0),np.where(av,mlp,0)]:emit(v)
    nfit=24
    emit(nfit)
    direct=0
    for c in range(nfit):
        x,y,groups,av,b,w=make_case(c+40)
        ridge=0.0 if c%2==0 else .25
        nsteps=1 if c%3==0 else (4 if c%3==1 else 9)
        if len(w)==1:nsteps=1
        b1,w1,lh,oh=em(x,y,groups,av,b,w,nsteps,ridge)
        ll,post,gl,lp,mlp,ids,idx=evaluate(x,y,groups,av,b1,w1)
        if len(w)==1 and ridge==0:
            yy=np.arange(x.shape[1])[None,:]==y[:,None]
            gg=np.broadcast_to(np.arange(len(y))[:,None],av.shape)
            model=ConditionalLogit(yy[av].astype(int),x[av],groups=gg[av])
            np.testing.assert_allclose(model.loglike(b1[:,0]),ll,atol=1e-9)
            np.testing.assert_allclose(model.score(b1[:,0]),0,atol=2e-7)
            direct+=1
        emit([*x.shape,len(w),len(ids),nsteps])
        for v in [x,y+1,groups,av,b,w,ridge,b1,w1,lh,oh,post,gl,np.exp(mlp)]:emit(v)
    # Identifiable converged two-class mixture: 12 choices per individual.
    # Intercept-only binary case with opposing preferences.
    ng=180;nt=12;n=ng*nt
    x=np.zeros((n,2,1));x[:,1,0]=1.
    groups=np.repeat(np.arange(ng)*3-2,nt)
    labels=rng.choice(2,ng,p=[.42,.58])
    true=np.array([.12,.83])[np.repeat(labels,nt)]
    y=(rng.random(n)<true).astype(int)
    av=np.ones((n,2),bool)
    b=np.array([[-1.,1.]])
    w=np.array([.5,.5])
    b1,w1,lh,oh=em(x,y,groups,av,b,w,80,0.)
    emit([*x.shape,len(w),ng])
    for v in [x,y+1,groups,av,b,w,b1,w1,lh[-1]]:emit(v)
print(f'Wrote {path.name}: {neval} evaluations, {nfit} fixed-iteration EM fits, 1 converged fit; {direct} statsmodels checks')
