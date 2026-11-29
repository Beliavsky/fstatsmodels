#!/usr/bin/env python3
"""Independent SciPy/NumPy diffusion transition and conditional likelihood references."""
from pathlib import Path
import numpy as np
from scipy import stats, optimize
from statsmodels.sandbox.tsa.diffusion import OUprocess

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(73192)

def gaussian(f, mu, sigma, k, x, dt):
    y = np.log(x) if f in (2,4) else x
    if f <= 2:
        return y+(mu-(sigma*sigma/2 if f==2 else 0))*dt, sigma*np.sqrt(dt)
    h = -np.expm1(-k*dt)
    g = h/k if k else dt
    v = -np.expm1(-2*k*dt)/(2*k) if k else dt
    return (1-h)*y + h*mu-(sigma*sigma/2*g if f==4 else 0), sigma*np.sqrt(v)

def row(fp, *args):
    fp.write(' '.join(str(int(a)) if isinstance(a,(int,np.integer)) else f'{a:.17e}' for a in args)+'\n')

transitions=[]
upstream=0
for f in range(1,5):
    for mu in [-1.3,0.0,1.7]:
        for sigma in [0.17,0.65]:
            for k in ([0.] if f<=2 else [0.,1e-10,0.2,1.3,30.]):
                for dt in [1e-4,.15,1.,3.7]:
                    x = 1.8 if f in (2,4) else -0.8
                    m,s=gaussian(f,mu,sigma,k,x,dt)
                    dist=stats.lognorm(s,scale=np.exp(m)) if f in (2,4) else stats.norm(m,s)
                    if f==3 and k>=.2:
                        orig=OUprocess(x,mu,k,sigma).exactdist(x,dt)
                        np.testing.assert_allclose([orig.mean(),orig.std()],[m,s],rtol=2e-11,atol=1e-12)
                        upstream+=1
                    for p in [1e-8,.025,.5,.975,1-1e-8]:
                        y=dist.ppf(p)
                        transitions.append((f,mu,sigma,k,x,dt,p,y,m,s,dist.mean(),dist.var(),dist.logpdf(y),dist.cdf(y)))

fits=[]
for f in range(1,5):
    for irregular in [False,True]:
        for rep in range(12):
            n=80+rep*5
            dt=rng.uniform(.05,.5,n) if irregular else np.full(n,.2)
            t=np.r_[0,np.cumsum(dt)]
            mu=.4 if f!=4 else 1.2; sigma=.35; k=.6
            x=np.empty(n+1); x[0]=1.3
            for i in range(n):
                m,s=gaussian(f,mu,sigma,k,x[i],dt[i]); y=m+s*rng.normal()
                x[i+1]=np.exp(y) if f in (2,4) else y
            y=np.log(x) if f in (2,4) else x
            dt=np.diff(t)
            # Independently solve weighted regression of next level on its
            # fixed decayed previous level and drift-integral regressor.
            def profile(k0, ret=False):
                g=-np.expm1(-k0*dt)/k0 if k0 else dt
                v=-np.expm1(-2*k0*dt)/(2*k0) if k0 else dt
                a=np.linalg.lstsq((g/np.sqrt(v))[:,None],(y[1:]-np.exp(-k0*dt)*y[:-1])/np.sqrt(v),rcond=None)[0][0]
                s=np.sqrt(np.mean((y[1:]-np.exp(-k0*dt)*y[:-1]-a*g)**2/v))
                ll=np.sum(stats.norm.logpdf(y[1:],np.exp(-k0*dt)*y[:-1]+a*g,s*np.sqrt(v)))
                if f in (2,4): ll-=y[1:].sum()
                return (a,s,ll) if ret else -ll
            lo,hi=.02,3.
            if f>=3:
                opt=optimize.minimize_scalar(profile,bounds=(lo,hi),method='bounded',options={'xatol':1e-12})
                kh=min([lo,hi,opt.x],key=profile)
            else: kh=0.
            a,s,ll=profile(kh,True)
            mh=[a,a+s*s/2,a/kh if kh else 0,(a+s*s/2)/kh if kh else 0][f-1]
            fits.append((f,n+1,lo,hi,mh,s,kh,a,ll,t,x))

with (ROOT/'test/fixtures/diffusion_reference.dat').open('w') as fp:
    row(fp,len(transitions),len(fits))
    for vals in transitions: row(fp,*vals)
    for f,n,lo,hi,m,s,k,a,ll,t,x in fits:
        row(fp,f,n,lo,hi,m,s,k,a,ll); row(fp,*t); row(fp,*x)
print(f'{len(transitions)} transition cases, {len(fits)} fits, {upstream} upstream OU comparisons')
