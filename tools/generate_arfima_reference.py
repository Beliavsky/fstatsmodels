#!/usr/bin/env python3
"""Independent SciPy/NumPy and high-precision references for fractional models."""
from pathlib import Path
import numpy as np
from functools import lru_cache
from scipy.signal import lfilter, freqz
from scipy.optimize import brentq
from scipy.special import logsumexp
import mpmath as mp
from statsmodels.tsa.arima_process import lpol_fima

ROOT = Path(__file__).resolve().parents[1]
mp.mp.dps = 65
rng = np.random.default_rng(20261128)

@lru_cache(maxsize=256)
def frac(d,n):
    # Independent generalized binomial coefficients, including integer cases.
    return np.array([float((-1)**k * mp.binomial(mp.mpf(float(d)), k)) for k in range(n)])

def filt(x,d,ar,ma):
    return np.convolve(lfilter(ma,ar,x), frac(-d,len(x)))[:len(x)]

polys = [([1.],[1.]), ([1.,-.65],[1.,.35]), ([1.,-.45,.25],[1.,-.2,.15]),
         ([2.,-.8],[.7,.14])]
D = [-.49,-.25,-.01,0.,1e-10,.1,.35,.49]
filters=[]; moments=[]; estimates=[]; upstream=0
for n in [17,64,127,513]:
    for d in [-1.,-.37,0.,.17,.49,1.,2.]:
        for ar,ma in polys:
            ar=np.asarray(ar); ma=np.asarray(ma)
            x=rng.normal(size=n); h=9; v=.7
            # A stable causal convolution reference (not inverse FFT).
            f=frac(d,n); y=np.convolve(x,f)[:n]
            trunc=np.convolve(x,f[:min(6,n)])[:n]
            sim=filt(x,d,ar,ma)
            impulse=filt(np.r_[1.,np.zeros(h-1)],d,ar,ma)
            future=filt(np.r_[x,np.zeros(h)],d,ar,ma)[n:]
            B=np.zeros((h,h))
            for j in range(h): B[j:,j]=impulse[:h-j]
            cov=v*(B@B.T)
            filters.append((n,d,len(ar),len(ma),h,v,ar,ma,x,y,trunc,sim,impulse,future,cov))
for d in D:
    for ar,ma in polys:
        ar=np.array(ar); ma=np.array(ma); nlag=100; v=1.4
        dm=mp.mpf(float(d))
        # Covariance formula via gamma ratios, not recurrence.
        ac=np.array([float(v*mp.gamma(1-2*dm)*mp.rf(dm,k)/(mp.gamma(1-dm)**2*mp.rf(1-dm,k)))
                     for k in range(nlag+1)])
        w=np.r_[1e-150,1e-10,np.linspace(.02,np.pi,61)]
        _,H=freqz(ma,ar,worN=w)
        spec=v/(2*np.pi)*np.abs(H)**2*np.exp(-2*d*np.log(2*np.sin(w/2)))
        moments.append((d,nlag,len(ar),len(ma),len(w),v,ar,ma,w,ac,spec))
        if d>0:
            np.testing.assert_allclose(lpol_fima(d,n=60),frac(-d,60),rtol=3e-13,atol=1e-15)
            upstream+=60
for n in [31,64,97,128,251,256,509,1024]:
    for d in [-.45,0.,.3,.49]:
        for ar,ma in polys[:3]:
            ar=np.array(ar); ma=np.array(ma)
            x=filt(rng.normal(size=n+120),d,ar,ma)[120:]
            # Also check invariance to very small and very large measurement units.
            if n==97: x*=1e-130
            if n==251: x*=1e130
            m=max(3,int(np.sqrt(n))); k=(n-1)//2
            j=np.arange(1,k+1); w=2*np.pi*j/n
            # np.fft uses a separate arbitrary-length FFT implementation.
            scale=np.max(abs(x)); I=abs(np.fft.fft(x/scale-x.mean()/scale)[j])**2/n
            lp=np.log(I)+2*np.log(scale)
            z=-2*np.log(2*np.sin(w[:m]/2)); X=np.c_[np.ones(m),z]
            b=np.linalg.lstsq(X,lp[:m],rcond=None)[0]; ss=np.sum((lp[:m]-X@b)**2)
            se=np.sqrt(ss/(m-2)/np.sum((z-z.mean())**2)); ase=np.pi/np.sqrt(6*np.sum((z-z.mean())**2))
            gph=np.r_[b[1],b[0],ss,se,ase]
            bounds=np.array([-.49,.49]) if n%2 else np.array([-.3,.4])
            def profile(z,off,lp):
                def ev(v):
                    g=lp-off-v*z; logv=logsumexp(g)-np.log(len(z)); ww=np.exp(g-logsumexp(g))
                    mu=ww@z; return logv+np.mean(off)+v*z.mean(),z.mean()-mu,ww@((z-mu)**2),logv
                lo,hi=bounds; sl=ev(lo)[1]; sh=ev(hi)[1]
                if sl>=0: v=lo; bd=1
                elif sh<=0: v=hi; bd=1
                else: v=brentq(lambda v:ev(v)[1],lo,hi,xtol=1e-14); bd=0
                obj,score,curv,lv=ev(v)
                return np.array([v,obj,score,curv,lv, -1 if bd else 1/np.sqrt(len(z)*curv),bd])
            local=profile(-2*np.log(w[:m]),np.zeros(m),lp[:m])
            _,H=freqz(ma,ar,worN=w)
            param=profile(-2*np.log(2*np.sin(w/2)),2*np.log(abs(H)),lp)
            estimates.append((n,m,len(ar),len(ma),k,ar,ma,bounds,x,w,lp,gph,local,param))

def write(f,x):
    f.write(' '.join(format(float(v),'.17e') for v in np.ravel(x))+'\n')
path=ROOT/'test'/'fixtures'/'arfima_reference.dat'
with path.open('w') as f:
    f.write(f'{len(filters)} {len(moments)} {len(estimates)}\n')
    for n,d,p,q,h,v,*arrays in filters:
        f.write(f"{n} {d:.17e} {p} {q} {h} {v:.17e}\n")
        for a in arrays: write(f,a)
    for d,n,p,q,k,v,*arrays in moments:
        f.write(f"{d:.17e} {n} {p} {q} {k} {v:.17e}\n")
        for a in arrays: write(f,a)
    for n,m,p,q,k,*arrays in estimates:
        f.write(f"{n} {m} {p} {q} {k}\n")
        for a in arrays: write(f,a)
print('Reference cases:',len(filters),len(moments),len(estimates),'upstream coefficient checks',upstream)
