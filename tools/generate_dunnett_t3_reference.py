#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independent SciPy adaptive integration of the common-chi SMM distribution."""
from pathlib import Path
import numpy as np
from scipy import integrate, optimize, special, stats

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(357)


def log_cond(qlog, k, upper):
    if qlog < -20:
        lc = k * (qlog + np.log(2/np.pi)/2)
    elif qlog > 350:
        return -np.inf if upper else 0.
    else:
        t = np.exp(qlog)
        lt = np.log(2) + special.log_ndtr(-t)
        if upper and lt + np.log(k) < -35:
            return lt + np.log(k)
        lc = k * (np.log(special.erf(t/np.sqrt(2))) if t < 1 else np.log1p(-np.exp(lt)))
    return np.log(-np.expm1(lc)) if upper else lc


def prob(q, k, df, upper=False):
    if q == 0:
        return float(upper)
    if np.isinf(df):
        return np.exp(log_cond(np.log(q), k, upper))
    if k == 1:
        return 2*stats.t.sf(q, df) if upper else special.betainc(.5, df/2, q*q/(df+q*q))
    # Adaptive QUADPACK integration, normalized by a separate integral.
    r = np.sqrt(df)
    lq = np.log(q)

    def ld(x):
        u = 2*x/r
        if u > 700:
            return -np.inf
        u = np.longdouble(u)
        return float(-np.longdouble(df)/2 * (np.expm1(u)-u))

    def integral(fn, lo, hi):
        opt = optimize.minimize_scalar(lambda x: -fn(x), bounds=(lo, hi), method='bounded',
                                      options={'xatol': 1e-8})
        mode = opt.x
        peak = fn(mode)
        if peak < -800:
            return 0.
        def find(direction):
            step = 1.
            while fn(mode+direction*step) > peak-48:
                step *= 2
            return optimize.brentq(lambda d: fn(mode+direction*d)-peak+48, 0., step,
                                   xtol=1e-11)
        left, right = find(-1), find(1)
        val = integrate.quad(lambda d: np.exp(fn(mode+d)-peak), -left, right,
                             epsabs=1e-12, epsrel=1e-12, points=[0.], limit=200)[0]
        return np.exp(peak)*val

    norm = integral(ld, -max(20., 50/r), 20.)
    return min(1., integral(lambda x: ld(x)+log_cond(lq+x/r, k, upper),
                           -max(20., (abs(lq)+8)*r, 50/r),
                           max(20., (np.log(k)+5)*r))/norm)


def critical(p, k, df):
    if k == 1:
        return stats.t.isf(p/2, df)
    hi = 4.
    while prob(hi, k, df, True) > p:
        hi *= 2
    return optimize.brentq(lambda t: prob(t,k,df,True)-p, 0., hi, xtol=1e-12, rtol=1e-13)


def fmt(values):
    return ' '.join(f'{v:.17g}' for v in values) + '\n'


def main():
    cases = [(q,k,df) for df in [1.,1.01,2.,3.5,10.,50.,1000.,1e6,np.inf]
             for k in [1,3,15,1000] for q in [.1,1.,3.,8.,30.,100.]]
    cases += [(q,k,df) for q in [1e-7,1e-3,1e3,1e6] for k in [1,6] for df in [1.,2.,5.,20.]]
    qs = [(a,k,df) for a in [.05,.2,1e-8] for k in [1,3,45] for df in [1.,2.25,15.,1000.,np.inf]]
    qs += [(1e-20,3,1.), (1e-20,6,10.), (0.95,6,2.5), (0.9999,6,2.5)]
    with (ROOT/'test/fixtures/dunnett_t3_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for q,k,df in cases:
            f.write(fmt([q,k,df,prob(q,k,df),prob(q,k,df,True)]))
        f.write(f'{len(qs)}\n')
        for a,k,df in qs:
            f.write(fmt([a,k,df,critical(a,k,df)]))
        ncases=36
        f.write(f'{ncases}\n')
        for c in range(ncases):
            g=2+c%6
            counts=rng.integers(2,30,g)
            data=[rng.normal(loc=j*.6,scale=np.exp(rng.uniform(-1.4,1.4)),size=n)
                  for j,n in enumerate(counts)]
            if c%6==1: data[0]=data[0][:1]
            if c%6==2: data[0][:]=3.;data[1][:]=2.
            if c==35: data=[np.array([float(j)]) for j in range(g)]
            if c==30: data=[x*1e-140 for x in data]
            if c==31: data=[x*1e140 for x in data]
            counts=np.array([len(x) for x in data]); means=np.array([x.mean() for x in data]);
            var=np.array([x.var(ddof=1) if len(x)>1 else np.nan for x in data]);
            labels=np.arange(g)*7-20; n=counts.sum(); a=[.05,.01,.2][c%3]; m=g*(g-1)//2
            f.write(fmt([n,g,a]))
            obs=np.concatenate(data); lab=np.repeat(labels,counts)
            for idx in rng.permutation(n): f.write(fmt([lab[idx],obs[idx]]))
            for i in range(g): f.write(fmt([labels[i],counts[i],means[i],var[i]]))
            for i in range(g-1):
                for j in range(i+1,g):
                    diff=means[j]-means[i]
                    if min(counts[i],counts[j])<2 or var[i]+var[j]==0:
                        f.write(fmt([i+1,j+1,diff,*([np.nan]*7),0]));continue
                    w=np.array([var[i]/counts[i],var[j]/counts[j]])
                    se=np.sqrt(w.sum()); w=w/w.sum()
                    df=1/np.sum(w*w/(counts[[i,j]]-1)); df=max(1.,df)
                    t=abs(diff)/se; crit=critical(a,m,df); p=prob(t,m,df,True)
                    f.write(fmt([i+1,j+1,diff,se,df,t,crit,p,diff-crit*se,diff+crit*se,int(t>crit)]))
    print('Generated',len(cases),'distribution cases,',len(qs),'quantiles,',ncases,'datasets')

if __name__=='__main__': main()
