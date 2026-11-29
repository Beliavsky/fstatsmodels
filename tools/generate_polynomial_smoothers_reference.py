#!/usr/bin/env python3
"""Independent weighted SVD references and upstream smoother cross-checks."""
from pathlib import Path
import numpy as np
from scipy import stats
from numpy.polynomial.chebyshev import chebvander, chebder, chebval
from statsmodels.sandbox.nonparametric.smoothers import PolySmoother, KernelSmoother
from statsmodels.sandbox.nonparametric import kernels
rng = np.random.default_rng(20261127)
path = Path(__file__).resolve().parents[1] / 'test/fixtures/polynomial_smoothers_reference.dat'

def save(f, a):
    print(' '.join(f'{float(v):.17e}' for v in np.asarray(a).ravel(order='F')), file=f)

def basis(z, degree):
    return chebvander(z, degree)

def derivative(z, c, scale):
    return chebval(z, chebder(c))/scale

def fit(z,y,w,degree):
    A=basis(z,degree)
    Aw=np.sqrt(w)[:,None]*A
    inv=np.linalg.pinv(Aw,rcond=np.finfo(float).eps*max(Aw.shape))
    c=inv@(np.sqrt(w)*y)
    return A, inv, c

names=['gaussian','uniform','triangular','epanechnikov','biweight','triweight','tricube','custom']
def kw(u, name):
    if name=='gaussian':
        l=-.5*u*u
        return np.exp(l-l.max())
    if name=='custom': return 1/(1+u*u)**2
    a=np.minimum(abs(u),1.)
    return np.where(abs(u)<=1., {'uniform':np.ones_like(a),'triangular':1-a,
       'epanechnikov':1-a*a,'biweight':(1-a*a)**2,'triweight':(1-a*a)**3,
       'tricube':(1-a**3)**3}[name],0)

def local(x,y,w,q,h,degree,name,robust,skip=None):
    dx=x-q
    ww=w*kw(dx/h,name)
    if skip is not None: ww[skip]=0
    if not np.any(ww>0): return None
    ww=ww/ww.max()
    scale=max(abs(dx[ww>0])) or 1
    z=np.where(ww>0,dx/scale,0.)
    A,inv,c=fit(z,y,ww,degree)
    if np.linalg.matrix_rank(np.sqrt(ww)[:,None]*A)<degree+1: return None
    b=basis(0.,degree).ravel()
    lin=(b@inv)*np.sqrt(ww)
    mean=lin@y
    # Direct dense smoothing matrix, independent residual variance formula.
    H=A@inv*np.sqrt(ww)[None,:]
    r=y-H@y
    den=np.sum(ww*np.sum((np.eye(len(x))-H)**2,axis=1))
    noise=np.dot(ww,r*r)/den if den>1e-14 else np.nan
    var=np.dot(lin*lin,r*r) if robust else noise*np.dot(lin,lin)
    return mean,derivative(0.,c,scale),var,noise

def data(n, scaled=False):
    z=np.sort(rng.uniform(-1,1,n))
    # Include enough well-spaced points in every local window.
    z=np.linspace(-1,1,n)+.015*z
    y=np.sin(3*z)+.3*z*z+.12*rng.normal(size=n)
    w=rng.uniform(.2,2,n)
    if scaled: return 1e9+z*.01,y,w
    return z,y,w

ng=48; nl=112; nc=16; upstream_poly=upstream_kernel=0
with path.open('w') as f:
    print(ng,nl,nc,file=f)
    for i in range(ng):
        n=28+i%9; d=i%9; x,y,w=data(n, i%3==0)
        if i%2==0:w[:]=1
        if i%5==0:w[::7]=0
        lo,hi=x[w>0].min(),x[w>0].max(); center=lo/2+hi/2; scale=max(abs(lo-center),abs(hi-center)) or 1
        z=(x-center)/scale; ww=w/w.max(); A,inv,c=fit(z,y,ww,d)
        r=y-A@c; df=np.count_nonzero(w)-d-1; s2=np.dot(ww,r*r)/df
        cov=s2*inv@inv.T; q=np.linspace(lo,hi,11); B=basis((q-center)/scale,d)
        mu=B@c; der=derivative((q-center)/scale,c,scale); var=np.einsum('ij,jk,ik->i',B,cov,B)
        if i%3!=0 and d<=5 and np.all(w>0):
            sm=PolySmoother(d); sm.fit(y,x=x,weights=w)
            np.testing.assert_allclose(sm.predict(q),mu,atol=2e-11,rtol=2e-11); upstream_poly+=1
        print(n,d,len(q),df,file=f)
        for v in [x,y,w,q,[center,scale,s2*w.max()],c,cov,A@c,mu,der,var,mu-stats.t.ppf(.975,df)*np.sqrt(var),mu+stats.t.ppf(.975,df)*np.sqrt(var)]:save(f,v)
    for i in range(nl):
        n=40+i%7; d=(i//8)%5; name=names[i%8]; rb=(i//8)%2; x,y,w=data(n, i%7==0)
        if i%3==0:w[:]=1
        if i%11==0:w[::9]=0
        h=(x.max()-x.min())*(.42+.04*(i%4)); q=np.linspace(x.min(),x.max(),13)
        ref=np.array([local(x,y,w,v,h,d,name,rb) for v in q])
        assert np.isfinite(ref).all()
        if d==0 and name=='gaussian' and np.all(w==1):
            sm=KernelSmoother(x,y,kernels.Gaussian(h=h)); np.testing.assert_allclose(sm.predict(q),ref[:,0],atol=1e-12);upstream_kernel+=len(q)
        # Additional direct upstream local-constant checks regardless of fitted degree.
        if name=='gaussian':
            sm=KernelSmoother(x,y,kernels.Gaussian(h=h)); ref0=np.array([local(x,y,np.ones(n),v,h,0,name,False)[0] for v in q]);np.testing.assert_allclose(sm.predict(q),ref0,atol=1e-12);upstream_kernel+=len(q)
        print(n,d,len(q),i%8+1,rb,file=f)
        for v in [x,y,w,q,[h],*ref.T,ref[:,0]-stats.norm.ppf(.975)*np.sqrt(ref[:,2]),ref[:,0]+stats.norm.ppf(.975)*np.sqrt(ref[:,2])]:save(f,v)
    for i in range(nc):
        n=22+i%5;d=i%4;name=names[i%8];x,y,w=data(n);h=np.array([.35,.55,.8,1.2,1.8]);scores=[]
        for bw in h:
            vals=[local(x,y,w,q,bw,d,name,False,skip=j) for j,q in enumerate(x)]
            if any(v is None for v in vals): scores.append(np.finfo(float).max)
            else:scores.append(np.dot(w,(y-np.array(vals)[:,0])**2)/w.sum())
        print(n,d,len(h),i%8+1,file=f)
        for v in [x,y,w,h,scores]:save(f,v)
print(f'{ng} global, {nl} local, {nc} CV cases; {upstream_poly} upstream polynomial and {upstream_kernel} upstream kernel predictions')
