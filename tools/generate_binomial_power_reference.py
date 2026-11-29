#!/usr/bin/env python3
"""Reference endpoints and powers using independent SciPy binomial tail inversion.

Also compare with statsmodels 0.14.6 when its conventions agree. The exact
small-sample ties and degenerate distributions use inclusive tests.
"""
from pathlib import Path
import math
import warnings
import numpy as np
from scipy.stats import binom, norm
from statsmodels.stats import proportion as sm

ROOT = Path(__file__).resolve().parents[1]
rows = []
counts = dict(R=0, E=0, Z=0)
direct = dict(R=0, E=0, Z=0)


def bounds(n, p, a, strict=False):
    """Find largest k with CDF(k)<=a, smallest k with SF(k-1)<=a."""
    lo, hi = -1, n
    while hi-lo > 1:
        mid = (lo+hi)//2
        prob = binom.cdf(mid, n, p)
        reject = prob < a*(1-8e-15) if strict else prob <= a*(1+8e-15)
        if reject:
            lo = mid
        else:
            hi = mid
    lower = lo
    lo, hi = 0, n+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if binom.sf(mid-1, n, p) <= a*(1+8e-15):
            hi = mid
        else:
            lo = mid
    return lower, hi


def prob(n, p, l, u):
    l, u = max(l, 0), min(u, n)
    if l > u:
        return 0.
    if l == u:
        return float(binom.pmf(l, n, p))
    fl, fu = binom.cdf([l-1,u], n, p)
    sl, su = binom.sf([l-1,u], n, p)
    return float(max(0, fu-fl if fu <= sl else sl-su))


def add(kind, n, low, upp, p, a, alternative='two-sided', dist='norm',
        variance=-1., discrete=True, cl=0., cu=0., cc=0., compat=False):
    counts[kind] += 1
    zl = zu = kl = ku = power = 0.
    if kind == 'R':
        l,u = bounds(n, low, a/2 if alternative=='two-sided' else a, compat)
        if alternative == 'larger': l = -1
        if alternative == 'smaller': u = n+1
        empty = l<0 and u>n
        try:
            a_l,a_u = sm.binom_test_reject_interval(low,n,a,alternative)
            if alternative=='larger': a_l=-1
            if alternative=='smaller': a_u=n+1
            direct[kind] += (a_l,a_u)==(l,u)
        except (OverflowError,ValueError): pass
    elif kind == 'E':
        l = bounds(n,low,a)[1]; u = bounds(n,upp,a,compat)[0]
        power = prob(n,p,l,u)
        empty = l>u
        kl,ku = float(l),float(u)
        if 0<p<1:
            sd=math.sqrt(n*p*(1-p)); zl=(l-n*p)/sd; zu=(u-n*p)/sd
        else:
            zl=zu=0. # not compared at deterministic alternatives
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            try:
                a_l,a_u=sm.binom_tost_reject_interval(low,upp,n,a)
                ap=sm.power_binom_tost(low,upp,n,p,a)
                direct[kind] += ((a_l,a_u)==(l,u) and abs(ap-power)<=2e-8*max(power,abs(ap),1e-14))
            except (OverflowError,ValueError): pass
    else:
        discrete=discrete or dist=='binom'
        vl=low if variance<0 else variance
        vu=upp if variance<0 else variance
        crit=norm.isf(a)
        kl=low+crit*math.sqrt(vl*(1-vl)/n)
        ku=upp-crit*math.sqrt(vu*(1-vu)/n)
        if discrete:
            il=math.ceil(kl*n+cc/2)
            iu=(math.trunc if compat else math.floor)(ku*n-cc/2)
            l=max(-1,min(n+1,il)); u=max(-1,min(n+1,iu))
            empty=max(0,il)>min(n,iu)
            kl,ku=il/n,iu/n
        else:
            l=u=-1; empty=kl>ku
        if 0<p<1:
            sd=math.sqrt(p*(1-p)/n)
            zl=(kl-p-(cl/2/n if dist=='norm' else 0))/sd
            zu=(ku-p+(cu/2/n if dist=='norm' else 0))/sd
        if not empty:
            if dist=='binom': power=prob(n,p,l,u)
            elif zu>zl:
                power=float(norm.sf(zl)-norm.sf(zu) if zl>=0 else norm.cdf(zu)-norm.cdf(zl))
        if dist=='binom': kl,ku=float(il),float(iu)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            try:
                ap,((akl,aku,azl,azu),)=sm.power_ztost_prop(low,upp,n,p,alpha=a,dist=dist,
                    variance_prop=None if variance<0 else variance,discrete=discrete,
                    continuity=(cl,cu),critval_continuity=cc)
                direct[kind] += (abs(akl-kl)<=1e-10 and abs(aku-ku)<=1e-10 and
                                 abs(ap-power)<=2e-8*max(abs(ap),power,1e-14))
            except (OverflowError,ValueError,ZeroDivisionError): pass
    fields=[kind,n,low,upp,p,a,alternative,dist,variance,int(discrete),cl,cu,cc,int(compat),l,u,int(empty),power,kl,ku,zl,zu]
    rows.append(' '.join(str(x) if isinstance(x,(str,int)) else f'{x:.17e}' for x in fields))


for n in [1,2,5,10,25,70,250,1000,10000,1000000,100000000]:
    for p in [0.,1e-14,1e-6,.01,.1,.27,.5,.83,.99,1-1e-10,1.]:
        for a in [.05,.1,1e-8,1e-30]:
            for alt in ['two-sided','smaller','larger']:
                add('R',n,p,0.,p,a,alternative=alt)
for n in [1,2,3,4,10,25,50,100,300,1000,10000,1000000,100000000]:
    for low,upp,p in [(0.,1.,.4),(.3,.7,.5),(.35,.65,.2),(.01,.05,.03),(.95,.99,.97),
                       (.4,.6,.5),(.001,.005,.008),(1e-12,1e-5,2e-6),(.49,.51,.5),(.1,.8,0.),(.1,.8,1.)]:
        for a in [.05,.1,1e-8]:
            add('E',n,low,upp,p,a)
for n in [1,3,10,25,50,100,500,10000,1000000,100000000]:
    for low,upp,p in [(0.,1.,.5),(.25,.75,.5),(.35,.65,.35),(.35,.65,.15),(.001,.02,.01),
                      (.95,.99,.97),(.49,.51,.5),(.1,.8,.9)]:
        for dist,disc,var,cl,cu,cc in [('norm',True,-1.,0.,0.,0.),('norm',False,-1.,0.,0.,0.),
            ('norm',True,.4,1.,.5,1.),('norm',True,-1.,1.,1.,0.),('binom',True,-1.,0.,0.,0.),
            ('binom',False,.3,1.,1.,.5)]:
            for a in [.05,1e-5]:
                add('Z',n,low,upp,p,a,dist=dist,variance=var,discrete=disc,cl=cl,cu=cu,cc=cc)
# Exactly attainable p-values, and both strict and inclusive lower tails.
for n in [1,2,4,8,16]:
    for a in [2.**(-n),min(.5,2.**(1-n))]:
        for compat in [False,True]:
            for alt in ['two-sided','smaller','larger']:
                add('R',n,.5,0.,.5,a,alternative=alt,compat=compat)
            add('E',n,.0,.5,.2,a,compat=compat)
# Negative critical value illustrates floor versus truncation.
for compat in [False,True]:
    add('Z',1,0.,.1,.1,.05,dist='binom',compat=compat)
# Small alpha and near-zero success probability (including 1-p rounding to one).
for n,p,a in [(10,1e-20,1e-25),(1000000,1e-20,1e-40),(100,.5,1e-300),(100000000,.5,1e-100)]:
    for alt in ['two-sided','smaller','larger']:
        add('R',n,p,0.,p,a,alternative=alt)
path=ROOT/'test'/'fixtures'/'binomial_power_reference.txt'
path.write_text('\n'.join(rows)+'\n')
print('Reference cases:',counts,'direct statsmodels matches:',direct,'total:',len(rows))
