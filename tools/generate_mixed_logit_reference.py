#!/usr/bin/env python3
"""Independent vectorized NumPy/SciPy references for simulated mixed logit."""
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, ndtri
from scipy.optimize import minimize
from scipy.stats import qmc
from statsmodels.discrete.conditional_models import ConditionalLogit
ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(31729)


def coeff(theta, idx, kind, z, diagonal, k):
    nr, r = z.shape
    fac = np.zeros((nr, nr))
    h = k
    for i in range(nr):
        for j in range(i+1):
            if diagonal and j != i:
                continue
            fac[i,j] = np.exp(theta[h]) if j == i else theta[h]
            h += 1
    b = np.broadcast_to(theta[:k,None], (k,r)).copy()
    b[idx] += fac @ z
    for i, t in enumerate(kind):
        if t:
            b[idx[i]] = t*np.exp(b[idx[i]])
    return b, fac


def evaluate(x,y,groups,av,idx,kind,z,theta,diagonal):
    n,j,k = x.shape
    r = z.shape[1]
    ids = list(dict.fromkeys(groups))
    gi = np.array([ids.index(g) for g in groups])
    ng=len(ids)
    b,fac=coeff(theta,idx,kind,z,diagonal,k)
    # Independent vectorized probability and group likelihood calculation.
    u = np.einsum('njk,kr->njr',x,b)
    u = np.where(av[:,:,None],u,-np.inf)
    lp = u-logsumexp(u,axis=1,keepdims=True)
    prob=np.exp(lp)
    selected=lp[np.arange(n),y,:]
    gll=np.zeros((ng,r))
    np.add.at(gll,gi,selected)
    gl=logsumexp(gll,axis=1)-np.log(r)
    post=np.exp(gll-logsumexp(gll,axis=1,keepdims=True))
    # Derivative of conditional logit wrt each coefficient, then chain rule.
    db=x[np.arange(n),y,:,None]-np.einsum('njk,njr->nkr',x,prob)
    for i,t in enumerate(kind):
        if t:
            db[:,idx[i],:] *= b[idx[i],:]
    ds=np.zeros((n,len(theta),r))
    ds[:,:k,:]=db
    h=k
    for i in range(len(idx)):
        for j0 in range(i+1):
            if diagonal and j0 != i: continue
            ds[:,h,:]=db[:,idx[i],:]*z[j0,:]*(fac[i,j0] if j0==i else 1.)
            h+=1
    gs=np.zeros((ng,len(theta),r))
    np.add.at(gs,gi,ds)
    gscore=np.einsum('gpr,gr->pg',gs,post)
    score=gscore.sum(axis=1)
    pred=prob.mean(axis=2)
    logpred=logsumexp(lp,axis=2)-np.log(r)
    # Marginal effect: own alternative attribute change, holding other rows fixed.
    own=np.einsum('njr,kr->njk',prob*(1-prob),b)/r
    pp=np.einsum('njr,nr->nj',prob,post[gi])
    return gl.sum(),score,gl,gscore,post,pred,logpred,own,pp


def write(f,a):
    a=np.asarray(a)
    if a.size:
        f.write(' '.join(str(int(v)) if a.dtype.kind in 'biu' else f'{v:.17e}' for v in a.ravel(order='F'))+'\n')


def data(case, fit=False):
    k=2 if fit else 1+case%4
    nr=min(k,1+case%3) if fit or case%7 else 0
    j=3+case%2
    ng=70 if fit else 4+case%7
    nt=5 if fit else 1+case%3
    n=ng*nt
    x=rng.normal(size=(n,j,k))
    av=rng.random((n,j))>.15
    av[:,0]=True
    groups=np.repeat(np.arange(ng)*7-91,nt)
    order=rng.permutation(n)
    groups=groups[order]
    idx=rng.choice(k,nr,replace=False)
    kind=np.zeros(nr,int)
    if case%3 and nr:
        kind[0]=1 if case%3==1 else -1
    if fit and case==0:
        nr=0; idx=np.array([],int); kind=np.array([],int)
    diagonal=bool(case%2)
    r=48 if fit else 10+2*(case%4)
    if nr:
        z=ndtri(qmc.Halton(nr,scramble=True,seed=317+case).random(r)).T
    else:
        z=np.zeros((0,r))
    theta=list(rng.normal(0,.5,k))
    for i in range(nr):
        for j0 in range(i+1):
            if diagonal and i!=j0:continue
            theta.append(np.log(.6+.15*i) if i==j0 else .27)
    theta=np.asarray(theta)
    b,_=coeff(theta,idx,kind,z,diagonal,k)
    # Generate repeated choices from one fixed latent draw per group.
    mapdraw={g:rng.integers(r) for g in np.unique(groups)}
    bb=b[:,[mapdraw[g] for g in groups]]
    u=np.einsum('njk,kn->nj',x,bb)
    u[~av]=-np.inf
    y=np.argmax(u+rng.gumbel(size=u.shape),axis=1)
    if not fit and case==23:
        # Near-certain and underflowed choices, finite log likelihoods.
        x*=200.
    return x,y,groups,av,idx,kind,z,theta,diagonal


def header(f,d):
    x,y,groups,av,idx,kind,z,theta,diag=d
    n,j,k=x.shape; r=z.shape[1]; nr=len(idx)
    write(f,[n,j,k,nr,r,len(theta),len(np.unique(groups)),int(diag)])
    for a in [x,y+1,groups,av.astype(int),idx+1,kind,z,theta]:write(f,a)


def check_ordinary(d, theta, ll, score):
    x,y,groups,av,idx,kind,z,_,diag=d
    # ConditionalLogit on a binary chosen indicator and one stratum per choice set.
    # Drop singleton sets (they contribute zero likelihood and score).
    mask=av & (av.sum(axis=1,keepdims=True)>1)
    chosen=(np.arange(x.shape[1])[None,:]==y[:,None]).astype(int)
    model=ConditionalLogit(chosen[mask], x[mask], groups=np.broadcast_to(np.arange(len(y))[:,None],av.shape)[mask])
    np.testing.assert_allclose(model.loglike(theta),ll,rtol=1e-12,atol=1e-12)
    np.testing.assert_allclose(model.score(theta),score,rtol=1e-12,atol=1e-12)

path=ROOT/'test/fixtures/mixed_logit_reference.dat'
ordinary=0
with path.open('w') as f:
    write(f,[24])
    for c in range(24):
        d=data(c);header(f,d)
        result=evaluate(*d)
        if len(d[4])==0:
            check_ordinary(d,d[-2],*result[:2]); ordinary+=1
        # Central finite differences of the log likelihood confirm the score.
        theta=d[-2]
        for i in range(len(theta)):
            h=1e-5/max(1.,np.max(abs(d[0]))); a=theta.copy();b=theta.copy();a[i]+=h;b[i]-=h
            fd=(evaluate(*d[:-2],a,d[-1])[0]-evaluate(*d[:-2],b,d[-1])[0])/(2*h)
            assert abs(fd-result[1][i])<3e-4*max(1.,abs(fd)),(c,i,fd,result[1][i])
        for a in result:
            # Unavailable alternatives have -inf log probability; omit those in comparison by sentinel.
            write(f,np.where(np.isneginf(a),-1e300,a))
    write(f,[5])
    for c in range(5):
        d=data(c,True);x,y,groups,av,idx,kind,z,theta,diag=d
        start=theta.copy();start[:x.shape[2]]+=.3
        # Fixed dispersion for two cases, all free for the other two.
        free=np.ones(len(theta),bool)
        if c in (1,2):free[x.shape[2]:]=False
        def obj(v):
            t=start.copy();t[free]=v
            ll,score,*_=evaluate(*d[:-2],t,diag)
            return -ll/70,-score[free]/70
        fit=minimize(obj,start[free],jac=True,method='BFGS',options={'gtol':1e-10,'maxiter':500})
        assert np.max(abs(fit.jac))<1e-7,(c,fit.message,fit.jac)
        target=start.copy();target[free]=fit.x
        header(f,(*d[:-2],start,diag))
        write(f,free);write(f,target);write(f,-fit.fun*70)
        print('fit',c,'free',free.sum(),'params',target,'score',np.max(abs(fit.jac)))
print('Generated 24 evaluation cases and 5 fit benchmarks; ordinary-logit upstream cases:',ordinary,path)
