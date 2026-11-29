#!/usr/bin/env python3
"""Exact rational references for runs distributions (no floating alternating sum)."""
from fractions import Fraction
from math import comb, log, log1p
from itertools import product, groupby
from pathlib import Path
import numpy as np
from statsmodels.sandbox.stats.runs import TotalRunsProb, RunsProb

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'test'/'fixtures'/'runs_exact_reference.dat'

def C(n,k):
    return comb(n,k) if 0<=k<=n else 0

def logfrac(x):
    if not x: return -1e300  # finite sentinel for negative infinity
    if x>Fraction(1,2): return log1p(-float(1-x))
    return log(x.numerator)-log(x.denominator)

def fmt(x): return f'{float(x):.17e}'

def total(a,b):
    if min(a,b)==0: return {int(a+b>0):1}
    d={}
    for r in range(2,2*min(a,b)+(a!=b)+1):
        k=r//2
        if r%2==0: d[r]=2*C(a-1,k-1)*C(b-1,k-1)
        else: d[r]=C(a-1,k)*C(b-1,k-1)+C(a-1,k-1)*C(b-1,k)
    assert sum(d.values())==C(a+b,b)
    return d

def bernoulli(n,k,p):
    """Muselli binomial-moment inversion in exact rational arithmetic."""
    p=Fraction.from_float(p); q=1-p
    m=(n+1)//(k+1)
    b=[Fraction(1)]+[p**(j*k)*q**(j-1)*(C(n-j*k,j-1)+q*C(n-j*k,j)) for j in range(1,m+1)]
    d={r:sum(((-1)**(j-r)*C(j,r)*b[j] for j in range(r,m+1)),Fraction(0)) for r in range(m+1)}
    assert sum(d.values())==1 and min(d.values())>=0
    if n<=9:
        brute={r:Fraction(0) for r in d}
        for seq in product((0,1),repeat=n):
            cnt=sum(1 for v,g in groupby(seq) if v and sum(1 for _ in g)>=k)
            brute[cnt]+=p**sum(seq)*q**(n-sum(seq))
        assert brute==d
    return d

def row(r,d,denom):
    w=d.get(r,0); lo=sum(v for i,v in d.items() if i<=r); hi=sum(v for i,v in d.items() if i>r)
    vals=[Fraction(v,denom) for v in (w,lo,hi)]
    return ' '.join([str(r),*[fmt(x) for x in vals],*[fmt(logfrac(x)) for x in vals]])

rng=np.random.default_rng(20261127)
tcases=[(a,b) for a in range(13) for b in range(13)]
tcases += [(int(a),int(b)) for a,b in rng.integers(1,180,size=(35,2))]
tcases += [(1,2147483647),(2,1000000000),(19,1000000000),(1000,1000),(1300,3200),(2500,5000)]
bcases=[(n,k,p) for n in range(10) for k in range(1,n+3) for p in (0.,.125,.5,.85,1.)]
bcases += [(int(n),int(k),float(p)) for n,k,p in zip(rng.integers(10,100,70),rng.integers(1,18,70),rng.uniform(.01,.99,70))]
bcases += [(50,1,1e-310),(80,5,1e-50),(80,1,1-2**-53),(100,30,1-2**-53),
           (200,1,.5),(120,60,.01),(300,200,.999999),(100,100,1e-5),(100,1,1e-8),(200,7,.2)]
up_total=0; up_bern=0; test_count=0
with OUT.open('w') as f:
    f.write(f'{len(tcases)} {len(bcases)}\n')
    for a,b in tcases:
        d=total(a,b); den=C(a+b,b); upper=max(d)
        if upper<=400: rs=list(range(-1,upper+2))
        else: rs=sorted(set([0,1,2,3,upper,upper-1,upper+1,*(int(x) for x in rng.integers(2,upper,size=75)),int(1+2*a*b/(a+b))]))
        f.write(f'{a} {b} {len(rs)}\n')
        for r in rs:
            f.write(row(r,d,den)+'\n')
            if a and b and r in d:
                w=d[r]; left=Fraction(sum(v for i,v in d.items() if i<=r),den)
                right=Fraction(sum(v for i,v in d.items() if i>=r),den)
                prob=Fraction(sum(v for v in d.values() if v<=w),den)
                double=min(Fraction(1),2*min(left,right))
                f.write(' '.join(fmt(x) for x in [left,right,prob,double,logfrac(prob),logfrac(double)])+'\n')
                test_count+=1
        if 1<=a<=12 and 1<=b<=12:
            ref=TotalRunsProb(a,b); rr=np.array(list(d))
            assert np.allclose(ref.pdf(rr),[v/den for v in d.values()],rtol=1e-12,atol=1e-14)
            assert all(abs(ref.cdf(r)-sum(v for i,v in d.items() if i<=r)/den)<1e-13 for r in d)
            up_total+=2*len(d)
    for n,k,p in bcases:
        d=bernoulli(n,k,p); rs=list(range(-1,max(d)+2)); f.write(f'{n} {k} {fmt(p)} {len(rs)}\n')
        for r in rs: f.write(row(r,d,1)+'\n')
        safe=d[0]; hit=1-safe
        f.write(' '.join(fmt(x) for x in [safe,hit,logfrac(safe),logfrac(hit)])+'\n')
        if 1<=k<=n<=12 and 0<p<1:
            for r,v in d.items():
                value=float(np.asarray(RunsProb().pdf(r,k,n,p)).ravel()[0])
                assert abs(value-float(v))<1e-12, (n,k,p,r,value,float(v))
                up_bern+=1
print(f'{len(tcases)} total-run cases; {len(bcases)} Bernoulli cases; {test_count} exact test reference rows; '
      f'{up_total} TotalRunsProb and {up_bern} RunsProb cross-checks')
