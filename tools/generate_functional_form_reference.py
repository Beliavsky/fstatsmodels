#!/usr/bin/env python3
"""Reference product-kernel tests, bandwidth search, and refitted Mammen bootstrap."""
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, ndtr
from statsmodels.sandbox.nonparametric.kernel_extras import TestFForm

rng = np.random.default_rng(20261127)
path = Path(__file__).resolve().parents[1] / 'test/fixtures/functional_form_reference.dat'
factors = np.array([.25,.5,.75,1.,1.5,2.,4.])


def logs(x, h, codes):
    d = np.abs(x[:,None,:] - x[None,:,:])
    w = np.zeros(d.shape[:2])
    with np.errstate(divide='ignore'):
        for j,c in enumerate(codes):
            v = d[:,:,j]
            a = h[j]
            if c == 'c':
                w += -.5*(v/a)**2 - np.log(a) - .5*np.log(2*np.pi)
            elif c == 'u':
                w += np.where(v==0,np.log1p(-a),np.log(a)-np.log(len(np.unique(x[:,j]))-1))
            else:
                if a == 0:
                    w += np.where(v==0,0.,-np.inf)
                else:
                    w += np.where(v==0,np.log1p(-a),np.log1p(-a)-np.log(2.)+v*np.log(a))
    np.fill_diagonal(w, -np.inf)
    return w


def stat(u,w,center=True):
    n=len(u)
    u=u/np.max(np.abs(u))
    if center: u=u-u.mean()
    i,j=np.tril_indices(n,-1)
    with np.errstate(divide='ignore'):
        z=w[i,j]+np.log(np.abs(u[i]))+np.log(np.abs(u[j]))
    v=np.sign(u[i])*np.sign(u[j])*np.exp(z-z.max())
    return np.sqrt(n/(n-1))*v.sum()/np.sqrt(v@v)


def ref_bw(x,codes,mode):
    n,k=x.shape
    c=1.06*n**(-1/(4+k))
    base=c*x.std(axis=0)
    caps=np.full(k,np.finfo(float).max)
    for j,t in enumerate(codes):
        if t=='u':
            m=len(np.unique(x[:,j])); caps[j]=(m-1)/m; base[j]=c*caps[j]
        elif t=='o': caps[j]=.999
    base=np.minimum(base,caps)
    if mode==1: return base,np.zeros(len(factors))
    hh=np.minimum(base[None,:]*factors[:,None],caps)
    loss=np.array([-np.mean(logsumexp(logs(x,h,codes),axis=1)-np.log(n-1)) for h in hh])
    return hh[np.argmin(loss)],loss


def write(f,a):
    a=np.asarray(a)
    if a.ndim<=1: f.write(' '.join(f'{t:.17e}' for t in a.ravel())+'\n')
    else:
        for row in a: write(f,row)


def data(n,codes,singleton=False):
    x=rng.normal(size=(n,len(codes)))
    h=[]
    for j,c in enumerate(codes):
        if c=='c': h.append(rng.uniform(.2,1.5))
        else:
            x[:,j]=np.resize(np.arange(3,dtype=float),n)
            rng.shuffle(x[:,j])
            if c=='u':
                if singleton: x[0,j]=27
                h.append(rng.uniform(.05,.6))
            else: h.append(rng.uniform(.1,.8))
    return x,np.array(h)


def design(x,mode):
    if mode==0: return np.column_stack((np.ones(len(x)),x))
    if mode==1: return x
    return np.column_stack((np.ones(len(x)),x,x[:,0]**2))


ns,nb=144,48
upstream=0; reps=0
with path.open('w') as f:
    f.write(f'{ns} {nb}\n')
    for i in range(ns):
        n=19+i%19
        codes=['c','cc','cu','co','ou','ccuo','uuu','ooo'][i%8]
        mode=i//8%3; center=i//24%2
        x,h=data(n,codes,singleton=i>=96)
        if i>=120 and mode==0:
            # Tiny bandwidths: Gaussian weights underflow even before residual products.
            for j,c in enumerate(codes):
                if c=='c': h[j]=.0005
        u=rng.normal(size=n)+.7
        if mode: h,loss=ref_bw(x,codes,mode)
        else: loss=np.zeros(len(factors))
        w=logs(x,h,codes)
        v=stat(u,w,bool(center))
        if i<96:
            model=TestFForm.__new__(TestFForm)
            model.exog=x; model.bw=h; model.var_type=codes
            uu=u-u.mean() if center else u
            np.testing.assert_allclose(model._compute_test_stat(uu),v,rtol=2e-12,atol=2e-12)
            upstream+=1
        f.write(f'{n} {len(codes)} {mode} {center}\n{codes}\n')
        write(f,x); write(f,u); write(f,h); write(f,loss); write(f,[v,ndtr(-v)])
    for i in range(nb):
        n=23+i%17; b=23+i%7
        codes=['c','cc','cu','co','ou','ccuo'][i%6]
        mode=i//6%3; center=i//18%2
        x,h=data(n,codes,singleton=i>=36)
        X=design(x,mode)
        y=X@rng.normal(size=X.shape[1])+np.sin(x[:,0]*2)+rng.normal(size=n)*(.2+.4*np.abs(x[:,0]))
        beta=np.linalg.lstsq(X,y,rcond=None)[0]; fitted=X@beta; u=y-fitted
        w=logs(x,h,codes); obs=stat(u,w)
        draws=rng.uniform(size=(b,n))
        root5=np.sqrt(5); low=(1-root5)/2; high=(1+root5)/2
        boot=[]
        for v in draws:
            yb=fitted+(u-u.mean())*np.where(v<high/root5,low,high)
            rb=yb-X@np.linalg.lstsq(X,yb,rcond=None)[0]
            boot.append(stat(rb,w,bool(center)))
        boot=np.array(boot); reps+=b
        p=(1+np.count_nonzero(boot>=obs))/(b+1)
        f.write(f'{n} {len(codes)} {b} {mode} {center} {len(beta)}\n{codes}\n')
        write(f,x); write(f,y); write(f,h); write(f,draws); write(f,beta); write(f,fitted)
        write(f,boot); write(f,[obs,p,np.sqrt(p*(1-p)/(b+1))])
print(f'{ns} statistic/bandwidth cases, {nb} bootstrap cases, {reps} refits, {upstream} upstream statistic checks')
