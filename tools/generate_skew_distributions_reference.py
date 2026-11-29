#!/usr/bin/env python3
"""Independent SciPy density/quadrature references for Azzalini distributions."""
from pathlib import Path
import numpy as np
from scipy import integrate, special, stats
from statsmodels.sandbox.distributions.extras import skewnorm, ACSkewT_gen
ROOT=Path(__file__).resolve().parents[1]
PI=np.pi

def logpdf(x,df,a):
    if np.isinf(df):
        return np.log(2)+stats.norm.logpdf(x)+special.log_ndtr(a*x)
    return np.log(2)+stats.t.logpdf(x,df)+stats.t.logcdf(a*x*np.sqrt(df+1)/np.hypot(x,np.sqrt(df)),df+1)

def restricted(r,df,a):
    if r==0: return np.log(np.arctan2(1.,a)/PI)
    if a==0: return stats.norm.logcdf(-r) if np.isinf(df) else stats.t.logcdf(-r,df)
    # Integrate in original x coordinates, not the sinh coordinates used in Fortran.
    lp=logpdf(-r,df,a)
    if np.isinf(df):
        h=1/(np.hypot(1,a)*(1+np.hypot(1,a)*r))
    else:
        h=(1+r)/max(1,min(df,50))
        if r<1: h=min(h,max(r,1/max(a,1)))
    area,err=integrate.quad(lambda u: np.exp(logpdf(-r-h*u,df,a)-lp),0,np.inf,epsabs=2e-11,epsrel=2e-11,limit=400)
    assert area>0 and err<2e-7*area, (r,df,a,area,err)
    return lp+np.log(h)+np.log(area)

def logtails(x,df,a):
    if x==0:
        return np.log(np.arctan2(1.,a)/PI),np.log(np.arctan2(1.,-a)/PI)
    r=abs(x); shape=a if x<0 else -a
    lc=restricted(r,df,abs(shape))
    if shape<0:
        base=np.log(2)+(stats.norm.logcdf(-r) if np.isinf(df) else stats.t.logcdf(-r,df))
        lc=base+np.log1p(-np.exp(lc-base))
    ls=np.log(-np.expm1(lc))
    return (lc,ls) if x<0 else (ls,lc)

def moments(df,a,loc,scale):
    if np.isinf(df):
        m,v,s,k=stats.skewnorm.stats(a,moments='mvsk')
    else:
        d=a/np.hypot(1,a); m1=d*np.sqrt(2/PI)
        if df<=1:return [np.nan]*4
        f=np.exp(.5*np.log(df/2)+special.gammaln((df-1)/2)-special.gammaln(df/2))
        m=m1*f
        if df<=2:return [loc+scale*m,np.inf,np.nan,np.nan]
        m2=df/(df-2); v=m2-m*m
        s=k=np.nan
        if df>3:
            m3=m1*(3-d*d)*f*df/(df-3);s=(m3-3*m*m2+2*m**3)/v**1.5
        if df>4:
            m4=3*df*df/((df-2)*(df-4));k=(m4-4*m*m3+6*m*m*m2-3*m**4)/v**2-3
        else:k=np.inf
    return [loc+scale*m,scale**2*v,s,k]

def main():
    rows=[]; moment_rows=[]; checks=0; normalchecks=0; quantiles=0
    upstream=ACSkewT_gen()
    for j,df in enumerate([np.inf,.25,.8,1.,1.5,2.5,3.5,4.5,8.,30.,80.]):
        for i,a in enumerate([-30.,-5.,-.5,0.,.5,5.,30.]):
            loc=[0.,-.7,1.2][(i+j)%3]; scale=[1.,.4,2.3][(i+2*j)%3]
            key=0 if np.isinf(df) else df
            for z in [-9.,-3.,-.2,0.,.2,3.,9.]:
                lp=logpdf(z,df,a)-np.log(scale)
                lc,ls=logtails(z,df,a)
                upstream_pdf=skewnorm.pdf(z,a) if key==0 else upstream.pdf(z,df,a)
                np.testing.assert_allclose(upstream_pdf/scale,np.exp(lp),rtol=2e-11,atol=1e-300)
                checks+=1
                if key==0 and min(lc,ls)>-25:
                    np.testing.assert_allclose(stats.skewnorm.cdf(z,a),np.exp(lc),rtol=5e-8,atol=1e-13)
                    normalchecks+=1
                inv=int(z!=0 and min(lc,ls)>-680 and (z in [-3.,.2,9.] or (a==0 and z==-9)))
                quantiles+=inv
                rows.append([key,a,loc,scale,loc+scale*z,lp,lc,ls,inv])
            moment_rows.append([key,a,loc,scale,*moments(df,a,loc,scale)])
    for df,a,z in [(np.inf,7.,-12.),(np.inf,-7.,12.),(np.inf,1.,-30.),(np.inf,40.,-.02),
                   (3.,10.,-1e40),(3.,-10.,1e40),(8.,0.,-1e30)]:
        lc,ls=logtails(z,df,a)
        inv=int(min(lc,ls)>-680)
        rows.append([0 if np.isinf(df) else df,a,0.,1.,z,logpdf(z,df,a),lc,ls,inv]);quantiles+=inv
    with (ROOT/'test/fixtures/skew_distributions_reference.dat').open('w') as f:
        print(len(rows),len(moment_rows),file=f)
        for row in rows+moment_rows: print(' '.join(f'{v:.17e}' for v in row),file=f)
    print(f'{len(rows)} reference evaluations, {len(moment_rows)} moment cases, {quantiles} inversions, '
          f'{checks} direct upstream PDF comparisons, {normalchecks} SciPy skew-normal CDF comparisons')
if __name__=='__main__':main()
