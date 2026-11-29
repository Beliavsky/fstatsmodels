#!/usr/bin/env python3
"""Independent order-statistic references using mpmath and SciPy."""
from pathlib import Path
import contextlib, io, math
from functools import lru_cache
import numpy as np
from scipy import special, stats
import mpmath as mp
mp.mp.dps = 70
ROOT = Path(__file__).resolve().parents[1]

def base(code, x):
    x = mp.mpf(float(x))
    if code == 1:
        return mp.erfc(-x/mp.sqrt(2))/2, mp.erfc(x/mp.sqrt(2))/2, -x*x/2-mp.log(2*mp.pi)/2
    if code == 2:
        f,s = 1/(1+mp.exp(-x)), 1/(1+mp.exp(x))
        return f,s,mp.log(f)+mp.log(s)
    if code == 3: return -mp.expm1(-x),mp.exp(-x),-x
    return x,1-x,mp.mpf(0)

def logtails(a,b,f,s):
    if a == 1:
        ls=b*(mp.log1p(-f) if f<s else mp.log(s))
        return mp.log(-mp.expm1(ls)),ls
    if b == 1:
        lc=a*(mp.log1p(-s) if s<f else mp.log(f))
        return lc,mp.log(-mp.expm1(lc))
    if f < mp.mpf('1e-50')/b:
        lc=a*mp.log(f)-mp.log(a)-mp.log(mp.beta(a,b))
        return lc,mp.log1p(-mp.exp(lc))
    if s < mp.mpf('1e-50')/a:
        ls=b*mp.log(s)-mp.log(b)-mp.log(mp.beta(a,b))
        return mp.log1p(-mp.exp(ls)),ls
    if max(a,b)<1000:
        if f<mp.mpf(a)/(a+b):
            c=mp.betainc(a,b,0,f,regularized=True)
            return mp.log(c),mp.log1p(-c)
        r=mp.betainc(b,a,0,s,regularized=True)
        return mp.log1p(-r),mp.log(r)
    if f<=s:
        c=special.betainc(a,b,float(f));r=special.betaincc(a,b,float(f))
    else:
        r=special.betainc(b,a,float(s));c=special.betaincc(b,a,float(s))
    assert c>0 and r>0
    return mp.log(c),mp.log(r)

def logdensity(a,b,f,s,lp):
    lf=mp.log(f) if f<s else mp.log1p(-s)
    ls=mp.log(s) if s<f else mp.log1p(-f)
    return lp-mp.log(mp.beta(a,b))+(a-1)*lf+(b-1)*ls

def logcomp(v):
    return mp.log1p(-mp.exp(v)) if v < -mp.log(2) else mp.log(-mp.expm1(v))

@lru_cache(maxsize=None)
def beta_logquantile(n,k,p,upper):
    a,b=k,n-k+1;t=mp.mpf(float(p))
    lc,ls=(mp.log1p(-t),mp.log(t)) if upper else (mp.log(t),mp.log1p(-t))
    if b==1:
        lf=lc/a;lg=logcomp(lf)
    elif a==1:
        lg=ls/b;lf=logcomp(lg)
    else:
        # Leading small-tail inverse is exact to the chosen precision if
        # the coordinate is tiny relative to the other shape parameter.
        lower_root=(lc+mp.log(a)+mp.log(mp.beta(a,b)))/a
        upper_root=(ls+mp.log(b)+mp.log(mp.beta(a,b)))/b
        if lower_root < mp.log(mp.mpf('1e-15')/b):
            lf=lower_root;lg=mp.log1p(-mp.exp(lf))
        elif upper_root < mp.log(mp.mpf('1e-15')/a):
            lg=upper_root;lf=mp.log1p(-mp.exp(lg))
        else:
            if upper:
                s=special.betaincinv(b,a,p);f=special.betainccinv(a,b,p)
            else:
                f=special.betaincinv(a,b,p);s=special.betainccinv(b,a,p)
            if (p < 1e-60 and n < 1000) or not (0<min(f,s)<=0.5) or not np.isfinite(f+s):
                # High-precision log-coordinate bisection, for moderate shapes.
                aa,bb,target=(b,a,ls) if upper else (a,b,lc)
                lo=mp.mpf(-1000);hi=mp.mpf(0)
                for _ in range(260):
                    mid=(lo+hi)/2
                    val=mp.log(mp.betainc(aa,bb,0,mp.exp(mid),regularized=True))
                    if val<target:lo=mid
                    else:hi=mid
                root=(lo+hi)/2
                if upper:lg=root;lf=mp.log1p(-mp.exp(lg))
                else:lf=root;lg=mp.log1p(-mp.exp(lf))
            elif f<=s:lf=mp.log(f);lg=mp.log1p(-mp.mpf(f))
            else:lg=mp.log(s);lf=mp.log1p(-mp.mpf(s))
    return lf,lg

def quantile(code,n,k,p,upper):
    lf,lg=beta_logquantile(n,k,p,upper)
    if code==1:return float(special.ndtri_exp(float(lf))) if lf<=lg else -float(special.ndtri_exp(float(lg)))
    if code==2:return float(lf-lg)
    if code==3:return float(-lg)
    return float(mp.exp(lf))

def main():
    rows=[];qs=[];upstream=0
    with contextlib.redirect_stdout(io.StringIO()):
        from statsmodels.sandbox.distributions.try_max import MaxDist
    shapes=[(1,1),(2,1),(2,2),(5,1),(5,3),(5,5),(20,1),(20,2),(20,10),(20,19),(20,20),
            (100,1),(100,7),(100,50),(100,94),(100,100),(250,125)]
    grids={1:[-40,-12,-5,-2,-0.1,0,0.1,2,5,12,40],2:[-1000,-100,-20,-3,-0.2,0,0.2,3,20,100,1000],
           3:[1e-300,1e-30,1e-5,0.1,0.5,1,2,5,20,100,1000],
           4:[1e-300,1e-30,1e-5,0.1,0.3,0.5,0.7,0.9,0.99999,np.nextafter(1.,0.)]}
    def add(code,n,k,x):
        f,s,lp=base(code,x);lc,ls=logtails(k,n-k+1,f,s)
        rows.append((code,n,k,x,float(logdensity(k,n-k+1,f,s,lp)),float(lc),float(ls)))
    for code in grids:
        for n,k in shapes:
            for x in grids[code]:add(code,n,k,x)
        for n in (1000,1_000_000,1_000_000_000):
            for k in (2,n//2,n-1):
                m=k/(n+1);sd=math.sqrt(m*(1-m)/(n+2))
                for z in (-2.,0.,2.):
                    f=m+z*sd
                    if not 0<f<1:continue
                    x={1:lambda:special.ndtri(f),2:lambda:special.logit(f),3:lambda:-np.log1p(-f),4:lambda:f}[code]()
                    add(code,n,k,x)
        for n,k in shapes+[(1000000,500000),(1_000_000_000,1),(1_000_000_000,1_000_000_000)]:
            for p in (1e-300,1e-100,1e-20,1e-8,0.01,0.25,0.5,0.9,0.999999):
                for upper in (False,True):qs.append((code,n,k,p,int(upper),quantile(code,n,k,p,upper)))
    for dist in (stats.norm,stats.logistic,stats.expon,stats.uniform):
        for n in (1,2,5,20):
            d=MaxDist(dist,n)
            for x in (.1,.3,.5,.7,.9):
                f=dist.cdf(x)
                assert np.isclose(d.cdf(x),f**n,rtol=1e-12,atol=0.)
                assert np.isclose(d.pdf(x),n*dist.pdf(x)*f**(n-1),rtol=1e-12,atol=0.)
                upstream+=2
            for p in (.01,.5,.99):
                assert np.isclose(d.ppf(p),dist.ppf(p**(1/n)),rtol=1e-12,atol=1e-14)
                upstream+=1
    with (ROOT/'test/fixtures/order_statistics_reference.dat').open('w') as out:
        for group in (rows,qs):
            print(len(group),file=out)
            for row in group:print(' '.join(str(v) if isinstance(v,int) else f'{v:.17e}' for v in row),file=out)
    print(f'{len(rows)} probability cases; {len(qs)} quantiles; {upstream} upstream comparisons')
if __name__=='__main__':main()
