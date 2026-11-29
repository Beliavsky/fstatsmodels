#!/usr/bin/env python3
"""Independent SciPy Poisson-mixture and bounded MLE reference calculations."""
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, log_ndtr
from scipy.stats import poisson, norm
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'jump_diffusion_reference.dat'
rng = np.random.default_rng(813694)

def evaluate(p, dt, r):
    a, s, rate, m, j = p
    lam = rate * dt
    if lam == 0 or (m == 0 and j == 0):
        z = (r - a * dt) / (s * np.sqrt(dt))
        return np.array([norm.logpdf(z) - np.log(s * np.sqrt(dt)), log_ndtr(z), log_ndtr(-z)])
    # Deliberately much longer independent summation, not the Fortran stopping rule.
    n = np.arange(max(1200, int(lam + 45*np.sqrt(lam) + 1200)))
    lw = poisson.logpmf(n, lam)
    sd = np.sqrt(s*s*dt + n*j*j)
    z = (r - a*dt - n*m)/sd
    v = np.array([logsumexp(lw + norm.logpdf(z) - np.log(sd)),
                  logsumexp(lw + log_ndtr(z)), logsumexp(lw + log_ndtr(-z))])
    if v[1] > -np.log(2):
        v[1] = np.log1p(-np.exp(v[2]))
    if v[2] > -np.log(2):
        v[2] = np.log1p(-np.exp(v[1]))
    return v

models = [(.08,.15,0.,-.2,.5), (.02,.2,1e-8,.5,.15),(-.05,.2,.7,-.4,.2),
          (.3,.1,4.,.25,.04), (-.1,.4,3.,.0,.3), (.05,.11,2.,-.5,0.),
          (.1,.2,10.,0.,0.), (.03,.06,30.,.02,.03),(.1,.05,200.,-.02,.015),
          (-.01,.04,1000.,.005,.01),(.02,.05,10000.,-.0001,.001)]
rows=[]
for p in models:
    a,s,rate,m,j=p
    for dt in [.01,.25,1.,2.]:
        if rate*dt > 10000: continue
        lam=rate*dt
        c=np.array([a*dt+lam*m,s*s*dt+lam*(m*m+j*j),lam*(m**3+3*m*j*j),
                    lam*(m**4+6*m*m*j*j+3*j**4)])
        logmean=a*dt+.5*s*s*dt+lam*np.expm1(m+.5*j*j)
        logvar=s*s*dt+lam*(np.expm1(m+.5*j*j)**2+np.exp(2*m+j*j)*np.expm1(j*j))
        pm=np.exp(logmean)
        pv=pm*pm*np.expm1(logvar)
        for z in [-60,-30,-12,-5,-2,0,2,5,12,30,60]:
            r=c[0]+z*np.sqrt(c[1]); u=.73+z/4
            cf=np.exp(dt*(1j*u*a-.5*(u*s)**2+rate*(np.exp(1j*u*m-.5*(u*j)**2)-1)))
            ref=evaluate(p,dt,r)
            rows.append([*p,dt,r,u,*ref,*c,pm,pv,cf.real,cf.imag])

# MLE reference: fixed, partly free and fully free parameter models.
fits=[]
for k in range(8):
    p=np.array([.10,.13,1.8,-.65,.13]) if k%2==0 else np.array([-.08,.17,2.4,.58,.19])
    n=360 if k<6 else 1500
    dt=rng.uniform(.08,.55,n) if k%2 else np.full(n,.25)
    count=rng.poisson(p[2]*dt)
    dx=p[0]*dt+count*p[3]+rng.normal(size=n)*np.sqrt(p[1]**2*dt+count*p[4]**2)
    t=np.r_[0.,np.cumsum(dt)]; x=np.r_[0.,np.cumsum(dx)]
    dt=np.diff(t); dx=np.diff(x)
    start=p*np.array([.9,1.12,.85,1.08,1.1]); start[0]+=.03
    active=np.array([True]*5)
    if k<2: active[:]=False
    elif k<4: active[2:]=False
    elif k<6: active[:2]=False
    lo=np.array([-2.,.025,.15,-2.,.025]); hi=np.array([2.,.6,8.,2.,.8])
    counts=np.arange(100.)[None,:]
    def obj(z):
        pp=start.copy(); pp[active]=z
        a,s,rate,m,j=pp
        lw=poisson.logpmf(counts,rate*dt[:,None])
        sd=np.sqrt(s*s*dt[:,None]+counts*j*j)
        v=norm.logpdf(dx[:,None],a*dt[:,None]+counts*m,sd)
        return -np.mean(logsumexp(lw+v,axis=1))
    if active.any():
        # Independent physical-parameter L-BFGS-B, then Nelder-Mead polish.
        bounds=list(zip(lo[active],hi[active]))
        sol=minimize(obj,start[active],method='L-BFGS-B',bounds=bounds,
                     options={'ftol':1e-14,'gtol':1e-9,'maxiter':2000})
        sol=minimize(obj,sol.x,method='Nelder-Mead',bounds=bounds,
                     options={'xatol':1e-10,'fatol':1e-13,'maxiter':4000})
        assert sol.success, sol
        best=start.copy(); best[active]=sol.x
    else: best=start.copy()
    ll=-n*obj(best[active])
    fits.append((n,start,active,lo,hi,best,ll,t,x))

with OUT.open('w') as f:
    print(len(rows),len(fits),file=f)
    for row in rows: print(' '.join(f'{v:.17e}' for v in row),file=f)
    for n,start,active,lo,hi,best,ll,t,x in fits:
        print(n,file=f)
        for a in [start,active.astype(int),lo,hi,best,[ll],t,x]:
            print(' '.join(f'{v:.17e}' if not np.issubdtype(np.asarray(a).dtype,np.integer) else str(v) for v in a),file=f)
print(f'Generated {len(rows)} transition cases and {len(fits)} conditional likelihood fits: {OUT}')
