#!/usr/bin/env python3
"""Generate deterministic reference cases for statsmodels.robust.scale (0.14.6)."""
from pathlib import Path
import numpy as np
import warnings
from statsmodels.robust import scale

root=Path(__file__).resolve().parents[1]
out=root/'test/fixtures/robust_scale_reference.dat'
rng=np.random.default_rng(20261124)
cases=[]
for trial in range(140):
    n=[23,29,41,53,68,79][trial%6]
    a=rng.normal(0.3*(trial%3),0.45+0.3*(trial%4),n)
    if trial%2==0: a[::13]+=rng.normal(0,3.0,len(a[::13]))
    if trial%9==0: a[:3]=a[3]
    c=[1.25,1.5,1.8][trial%3]
    d=[1.75,2.25,2.5][trial%3]
    df=n-[1,2,3,4][trial%4]
    fixed=trial%4==0
    center=float(np.median(a)+0.05*np.std(a))
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            loc,sc=scale.Huber(c=c,maxiter=200,tol=1e-11)(a,mu=np.array(center) if fixed else None)
            hs=scale.HuberScale(d=d,maxiter=100,tol=1e-12)(df,n,a)
    except (ValueError,ZeroDivisionError,FloatingPointError):
        continue
    vals=[scale.mad(a),scale.mad(a,center=center),scale.iqr(a),scale.qn_scale(a),
          scale.qn_scale(a,c=1.0),float(loc),float(sc),float(hs)]
    if not np.all(np.isfinite(vals)) or float(sc)<1e-8 or float(hs)<1e-8: continue
    cases.append((n,c,d,df,int(fixed),center,a,vals))
    if len(cases)>=80:break
assert len(cases)==80, len(cases)
with out.open('w') as f:
    f.write(f'{len(cases)}\n')
    for n,c,d,df,fixed,center,a,vals in cases:
        f.write(f'{n} {c:.17g} {d:.17g} {df} {fixed} {center:.17g}\n')
        f.write(' '.join(f'{v:.17g}' for v in a)+'\n')
        f.write(' '.join(f'{v:.17g}' for v in vals)+'\n')
print(f'Wrote {len(cases)} reference cases to {out} from statsmodels {__import__("statsmodels").__version__}')
