#!/usr/bin/env python3
"""Independent quantile and high precision weighted moment reference fixture."""
from pathlib import Path
import numpy as np
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(366)
mp.mp.dps = 90

def reference(t, p, x, bounds, group):
    pp = np.clip(p, *bounds)
    weights = [[mp.mpf(float(v)) for v in pp[t == g]] for g in (0, 1)]
    w0, w1 = weights
    if group == -1:
        w0 = [1 / (1 - v) for v in w0]; w1 = [1 / v for v in w1]
    elif group == 0:
        w0 = [mp.mpf(1)] * len(w0); w1 = [(1 - v) / v for v in w1]
    else:
        w0 = [v / (1 - v) for v in w0]; w1 = [mp.mpf(1)] * len(w1)
    rows = []
    for col in x.T:
        a, b = [[mp.mpf(float(v)) for v in col[t == g]] for g in (0, 1)]
        m0, m1 = mp.fsum(a) / len(a), mp.fsum(b) / len(b)
        mw0 = mp.fsum(v*w for v,w in zip(a,w0))/mp.fsum(w0)
        mw1 = mp.fsum(v*w for v,w in zip(b,w1))/mp.fsum(w1)
        var0 = mp.fsum((v-m0)**2 for v in a)/(len(a)-1)
        var1 = mp.fsum((v-m1)**2 for v in b)/(len(b)-1)
        sd = mp.sqrt((var0+var1)/2)
        rows.append([m0,m1,mw0,mw1,(m1-m0)/sd if sd else mp.nan,(mw1-mw0)/sd if sd else mp.nan])
    return rows

def emit(f, values):
    print(' '.join('NaN' if mp.isnan(v) else f'{float(v):.17e}' for v in values), file=f)

with (ROOT/'test/fixtures/teffects_diagnostics_reference.dat').open('w') as f:
    print(96,file=f)
    for ic in range(96):
        n = int(RNG.integers(8,130))
        n1 = int(RNG.integers(2,n-1))
        if ic % 11 == 0: n1 = 2
        if ic % 13 == 0: n=4; n1=2
        t = np.r_[np.zeros(n-n1,dtype=int),np.ones(n1,dtype=int)]
        RNG.shuffle(t)
        p = RNG.uniform(.00001,.99999,n)
        bounds = np.array([.001,.999])
        mode = ic % 6
        if mode==0:
            p[:4]=[0,1,*bounds]
        elif mode==1:
            bounds=np.array([.13,.81]); p[:4]=[0,1,*bounds]
        elif mode==2:
            bounds=np.array([0.,1.]); p[:4]=[1e-310,1e-200,1-1e-14,.5]
        elif mode==3:
            p[:]=.3
        elif mode==4:
            p=RNG.choice([.01,.2,.4,.99],n)
        else:
            bounds=np.array([0.,1.])
        x=RNG.normal(size=(n,8)); x[:,0]=1; x[:,1]=t; x[:,2]=RNG.integers(0,2,n)
        x[:,3]*=1e250; x[:,4]*=1e-250
        x[:,5]=1e14+np.round(2*x[:,5])*.125
        x[:,6]=np.where(t==0,4,x[:,6]); x[:,7]=x[:,7]+2*t
        print(n,x.shape[1],file=f);emit(f,bounds)
        for i in range(n): emit(f,[t[i],p[i],*x[i]])
        for g in (0,1):
            v=p[t==g]; emit(f,[len(v),np.sum(v<bounds[0]),np.sum(v>bounds[1]),*np.quantile(v,[0,.25,.5,.75,1])])
        for group in (-1,0,1):
            for row in reference(t,p,x,bounds,group): emit(f,row)
print('96 reference datasets generated')
