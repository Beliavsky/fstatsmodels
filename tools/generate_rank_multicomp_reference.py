#!/usr/bin/env python3
"""Independent rank ANOVA, normal/t tests and adaptive range-tail references."""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations
import numpy as np
from scipy import stats, special, integrate
from statsmodels.stats.multitest import multipletests
from statsmodels.sandbox.stats.multicomp import MultiComparison
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(321)
methods=('none','holm','bonferroni','fdr_bh','fdr_by','holm-sidak')
cases=[]
upstream=range_checks=0

def range_tail(q,k):
    # Adaptive integration over maximum, rather than minimum; shift by q/2.
    if k==2:return 2*stats.norm.sf(q/np.sqrt(2))
    if q==0:return 1.
    if q>60:return 0.
    def f(u):
        y=u+q/2
        a=special.log_ndtr(y)
        b=min(0.,special.log_ndtr(y-q)-a)
        if b < -40: logf=np.log(k-1.)+b
        elif b==0: logf=0.
        else:
            logcomp=np.log1p(-np.exp(b)) if b < -np.log(2.) else np.log(-np.expm1(b))
            logf=np.log(-np.expm1((k-1)*logcomp))
        return np.exp(-.5*y*y-.5*np.log(2*np.pi)+(k-1)*a+logf+q*q/4)
    val=sum(integrate.quad(f,a,b,epsabs=3e-14,epsrel=3e-13)[0] for a,b in [(-12-q/2,0),(0,12)])
    return min(1.,np.exp(np.log(k*val)-q*q/4))

def add(x,groups,alpha=.05):
    global upstream,range_checks
    x=np.asarray(x,dtype=float);groups=np.asarray(groups,dtype=int)
    ix=rng.permutation(len(x));x=x[ix];groups=groups[ix]
    ids,inv,counts=np.unique(groups,return_inverse=True,return_counts=True)
    n=len(x);k=len(ids);rank=stats.rankdata(x)
    means=np.array([rank[inv==i].mean() for i in range(k)])
    omnibus=stats.kruskal(*[x[inv==i] for i in range(k)])
    variance=np.var(rank,ddof=1);tie=stats.tiecorrect(rank)
    within=np.sum((rank-means[inv])**2)
    if n>k and within>0:
        anova_var=within/(n-k)
        np.testing.assert_allclose(anova_var,variance*(n-1-omnibus.statistic)/(n-k),rtol=3e-10,atol=3e-10)
    pairs=np.array(list(combinations(range(k),2)));i,j=pairs.T
    diff=means[j]-means[i];scale=1/counts[i]+1/counts[j]
    sd=np.sqrt(variance*scale);zd=diff/sd;pd=2*stats.norm.sf(abs(zd))
    q=np.sqrt(2)*abs(zd);pn=np.array([range_tail(v,k) for v in q])
    for h in sorted(set([int(np.argmin(q)),int(np.argmax(q))])):
        if pn[h]>1e-9:
            np.testing.assert_allclose(pn[h],stats.studentized_range.sf(q[h],k,np.inf),rtol=2e-7,atol=3e-13)
            range_checks+=1
    # Upstream applies tiecorrect to repeated GROUP MEANS, not pooled ranks,
    # and divides by that correction. Verify its output after reproducing
    # the legacy denominator, without using it as the corrected reference.
    legacy_tie=stats.tiecorrect(means[inv])
    if legacy_tie>0:
        with redirect_stdout(StringIO()):first=MultiComparison(x,groups).kruskal()
        expected=2*stats.norm.sf(abs(diff[0])/np.sqrt(n*(n+1)/12/legacy_tie*scale[0]))
        np.testing.assert_allclose(expected,first,rtol=1e-10,atol=1e-14);upstream+=1
    refs=[]
    for kind in (1,2,3):
        if kind==2:
            if n<=k or within==0:continue
            se=np.sqrt(anova_var*scale);z=diff/se;p=2*stats.t.sf(abs(z),n-k)
        else:se,z,p=sd,zd,pd
        for a in (methods if kind<3 else ('none',)):
            if kind==3:pa=pn;r=pa<=alpha
            elif a=='none':pa=p;r=p<=alpha
            else:r,pa,*_=multipletests(p,alpha=alpha,method=a)
            refs.append((kind,a,se,z,p,pa,r.astype(int)))
    cases.append((x,groups,ids,counts,rank,means,omnibus,tie,variance,within,pairs+1,diff,alpha,refs))

for c in range(48):
    k=2+c%7;counts=rng.integers(3,22,k)
    if c%5==0:counts[0]=1
    ids=rng.choice(np.arange(-200,201),size=k,replace=False);shift=rng.normal(0,1.1,k)
    x=np.concatenate([rng.normal(shift[i],rng.uniform(.4,2.),counts[i]) for i in range(k)])
    if c%3==0:x=np.round(x*2)/2
    elif c%3==1:x=np.clip(np.round(x),-2,2)
    add(x,np.repeat(ids,counts),[.01,.05,.1][c%3])
add([1.,1.,2.,2.,3.,3.],[-5,-5,1,1,8,8])
add([1.,2.,3.,4.],[10,-1,200,15])
add([1.,4.,2.,3.,0.,5.],[1,1,2,2,3,3])
add(np.r_[np.zeros(239),1.],np.repeat([-2147483648,2147483647,0],[80,80,80]))
add(np.r_[np.arange(16),np.arange(16)+.5,np.arange(16)+1]*1.e300,np.repeat([-1,0,1],16))
for n in (70,180,300,490):add(np.arange(3*n,dtype=float),np.repeat([1,-3,7],n))
with (ROOT/'test/fixtures/rank_multicomp_reference.dat').open('w') as f:
    def emit(a):
        f.write(' '.join(str(int(v)) if isinstance(v,(int,np.integer)) else format(float(v),'.17g') for v in np.atleast_1d(a).ravel())+'\n')
    emit([len(cases)])
    for x,g,ids,counts,rank,means,omnibus,tie,var,within,pairs,diff,alpha,refs in cases:
        emit([len(x),len(ids),len(refs)]);emit(x);emit(g);emit(ids);emit(counts);emit(rank);emit(means)
        emit([omnibus.statistic,omnibus.pvalue,tie,var,within,alpha]);emit(pairs.T);emit(diff)
        for kind,a,se,z,p,pa,r in refs:
            f.write(f"{kind} '{a}'\n");emit(se);emit(z);emit(p);emit(pa);emit(r)
print(f'{len(cases)} omnibus cases; {sum(len(c[-1]) for c in cases)} pairwise-method cases; '
      f'{upstream} upstream kruskal first-pair and {range_checks} SciPy range comparisons')
