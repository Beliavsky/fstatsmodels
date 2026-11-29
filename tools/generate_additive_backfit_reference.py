#!/usr/bin/env python3
"""Independent dense natural-cubic cardinal-basis penalized GLM references."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import expit, xlogy
from scipy.linalg import block_diag

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(3202026)


def basis(x, q, w, lam):
    k = np.unique(x[w > 0])
    if np.isinf(lam):
        ctr = np.average(x, weights=w)
        return (x-ctr)[:,None], (q-ctr)[:,None], np.ones((len(q),1)), np.zeros((1,1))
    cs = CubicSpline(k, np.eye(len(k)), bc_type='natural')
    def ev(t, d):
        u = np.clip(t,k[0],k[-1]); val = cs(u,d)
        if d == 0:
            val += (t-u)[:,None]*cs(u,1)
        return val
    b = ev(x,0); center = np.average(b,axis=0,weights=w)
    dd = cs(k,2)
    h = np.diff(k)/3
    r = (dd[:-1]+0.5*dd[1:])*np.sqrt(h[:,None])
    s = dd[1:]*np.sqrt(.75*h[:,None])
    K = lam*(r.T@r+s.T@s)
    return (b-center)[:,:-1], (ev(q,0)-center)[:,:-1], ev(q,1)[:,:-1], K[:-1,:-1]


def evaluate(fam,y,w,eta):
    if fam == 0:
        return eta,np.ones_like(eta),.5*np.dot(w,(y-eta)**2)
    if fam == 1:
        mu = expit(eta); v=mu*expit(-eta)
        dev = np.logaddexp(0,eta)-y*eta+xlogy(y,y)+xlogy(1-y,1-y)
    else:
        mu = np.exp(eta); v=mu
        dev = mu-y+xlogy(y,y)-y*eta
    return mu,v,np.dot(w,dev)


def ref(fam,x,y,w,lam,q):
    items=[basis(x[:,j],q[:,j],w,lam[j]) for j in range(x.shape[1])]
    B=np.column_stack([np.ones(len(y)),*[i[0] for i in items]])
    K=block_diag(np.zeros((1,1)),*[i[3] for i in items])
    b=np.zeros(B.shape[1]); m=np.average(y,weights=w)
    b[0] = m if fam==0 else np.log(m/(1-m)) if fam==1 else np.log(m)
    def obj(b):
        mu,v,d=evaluate(fam,y,w,B@b)
        return d+.5*b@K@b,B.T@(w*(mu-y))+K@b
    def hess(b):
        _,v,_=evaluate(fam,y,w,B@b)
        return B.T@((w*v)[:,None]*B)+K
    if fam==0:
        b=np.linalg.solve(hess(b),B.T@(w*y))
    else:
        # Independent dense Newton steps with monotone objective line search.
        for it in range(100):
            old,g=obj(b); step=np.linalg.solve(hess(b),g)
            if np.max(np.abs(step))<2e-12:break
            t=1.
            while t>1e-10:
                c=b-t*step
                if obj(c)[0]<=old+2e-13:break
                t*=.5
            b=c
        assert np.max(np.abs(obj(b)[1]))<1e-7, (fam, x.shape, np.max(np.abs(obj(b)[1])), np.linalg.cond(hess(b)))
    eta=B@b; mu,v,d=evaluate(fam,y,w,eta)
    f=[]; fq=[]; dq=[]; edf=[]; pos=1
    for bj,bq,dqj,kj in items:
        c=b[pos:pos+bj.shape[1]];pos+=len(c)
        f.append(bj@c);fq.append(bq@c);dq.append(dqj@c)
        # The individual smoother's trace minus its intercept, conditional
        # on final working weights. Center again under those weights.
        ww=w*np.maximum(v,1e-12) if fam!=0 else w
        bc=bj-np.average(bj,axis=0,weights=ww)
        M=bc.T@(ww[:,None]*bc)
        edf.append(np.trace(np.linalg.solve(M+kj,M)))
    f=np.column_stack(f);fq=np.column_stack(fq);dq=np.column_stack(dq)
    eq=b[0]+fq.sum(axis=1);mq,vq,_=evaluate(fam,np.zeros(len(eq)),np.ones(len(eq)),eq)
    part=f+(y-mu)[:,None]/np.maximum(v,1e-12)[:,None]
    return [b[0],2*d,b@K@b,obj(b)[0],1+sum(edf)],edf,eta,mu,f,eq,mq,fq,dq,dq*vq[:,None],part


def cases():
    for fam in range(3):
        for j in range(16):
            n=28+j%5; p=1+j%3
            x=np.column_stack([RNG.permutation(np.linspace(-1,1,n)) for _ in range(p)])
            x+=RNG.uniform(-.15,.15,(n,p))/n
            if j%4==0:x=np.round(x*3)/3
            if j%5==1 and p>1:
                order=np.argsort(.45*x[:,0]+.55*x[:,1]); x[order,1]=np.linspace(-1,1,n)
            w=RNG.uniform(.4,2,n) if j%2 else np.ones(n)
            if j%4==2:w[::7]=0
            eta=.15+.75*np.sin(2*x[:,0])
            for k in range(1,p):eta+=.4*np.cos(2*x[:,k])-.3*x[:,k]
            if fam==0:y=eta+RNG.normal(0,.2,n)
            elif fam==1:
                trials=8 if j%3==0 else 1
                y=RNG.binomial(trials,expit(eta))/trials
                w=w*trials
            else:y=RNG.poisson(np.exp(eta)).astype(float)
            lam=np.geomspace(.035,.25,p)*(1+.2*(j%4))
            if j%6==3:lam[-1]=np.inf
            if p==1 and j%7==0 and fam==0:lam[0]=0.
            q=RNG.uniform(-1.3,1.3,(7,p))
            yield fam,x,y,w,lam,q


def main():
    path=ROOT/'test/fixtures/additive_backfit_reference.dat'
    data=list(cases())
    with path.open('w') as out:
        print(len(data),file=out)
        def line(a):print(' '.join('Infinity' if np.isposinf(t) else f'{t:.17g}' for t in np.asarray(a).ravel(order='F')),file=out)
        for fam,x,y,w,lam,q in data:
            print(fam,*x.shape,len(q),file=out)
            for a in (x,y,w,lam,q,*ref(fam,x,y,w,lam,q)):line(a)
    print(f'Generated {len(data)} independent dense cardinal-basis reference fits')

if __name__=='__main__':main()
