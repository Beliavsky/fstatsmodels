#!/usr/bin/env python3
"""Exact rational Pearson statistics and SciPy tails; statsmodels 0.14.6 cross-checks."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
import warnings
import numpy as np
from scipy.stats import chi2, norm
from statsmodels.stats.proportion import (proportions_chisquare,
    proportions_chisquare_allpairs, proportions_chisquare_pairscontrol)
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(244)
methods = ['bonferroni', 'sidak', 'holm-sidak', 'holm', 'simes-hochberg', 'hommel',
           'fdr_bh', 'fdr_by', 'fdr_tsbh', 'fdr_tsbky', 'fdr_gbs']
counts = [0, 0]; direct = [0, 0]
max_direct = 0.0

def fmt(x):
    return f'{x:.17e}' if isinstance(x, (float, np.floating)) else str(x)

def put(*values):
    out.write(' '.join(fmt(x) for x in values) + '\n')

def pearson(c,n,p=None):
    c,n = list(map(int,c)),list(map(int,n))
    pooled = p is None
    if pooled:
        p = [F(sum(c),sum(n))]*len(c)
    else:
        p = [F(float(pi)) for pi in p]
    df = (len(c)-1 if 0<p[0]<1 else 0) if pooled else sum(0<pi<1 for pi in p)
    stat = F(0); impossible = False
    e = []
    for ci,ni,pi in zip(c,n,p):
        ei = ni*pi; fi = ni*(1-pi)
        e.append([float(ei),float(fi)])
        if pi in (0,1):
            impossible |= ci != ei
        else:
            stat += (ci-ei)**2/(ni*pi*(1-pi))
    stat = float('inf') if impossible else float(stat)
    pv = 0. if impossible else (float(chi2.sf(stat,df)) if df else 1.)
    return stat,pv,df,np.array(e)

def omnibus(c,n,p=None,mode=0):
    global max_direct
    c,n = np.asarray(c,dtype=np.int64),np.asarray(n,dtype=np.int64)
    k = len(c); v = None if mode==0 else np.broadcast_to(p,(k,)).astype(float)
    stat,pv,df,e = pearson(c,n,v)
    assert np.isfinite(stat) # structural contradictions tested separately in Fortran
    put('O',k,mode,stat,pv,df,int(np.any(e<5)))
    put(*c); put(*n)
    if mode: put(*v)
    put(*e[:,0]); put(*e[:,1]); counts[0] += 1
    if df and np.all(e>0):
        st,pp,(_,ee) = proportions_chisquare(c,n,value=v)
        if np.allclose([stat,pv],[st,pp],rtol=2e-8,atol=1e-10) and np.allclose(e,ee,rtol=2e-12,atol=1e-10):
            direct[0]+=1
            max_direct=max(max_direct,abs(stat-st)/(1+abs(stat)))

def pairs(c,n,control,alt,method,alpha,maxiter=1):
    global max_direct
    c,n = np.asarray(c,dtype=np.int64),np.asarray(n,dtype=np.int64)
    k=len(c)
    ij=list(combinations(range(k),2)) if control==0 else [(control-1,j) for j in range(k) if j!=control-1]
    rows=[]
    for i,j in ij:
        st,pv,df,e=pearson(c[[i,j]],n[[i,j]])
        diff=float(F(int(c[j]),int(n[j]))-F(int(c[i]),int(n[i])))
        if df and alt!='two-sided':
            z=np.copysign(np.sqrt(st),diff)
            pv=float(norm.sf(z) if alt=='larger' else norm.cdf(z))
        rows.append([i+1,j+1,diff,st,pv,df,int(np.any(e<5))])
    pvals=np.array([r[4] for r in rows])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        reject,corrected,*_=multipletests(pvals,alpha=alpha,method=method,maxiter=maxiter)
    put('P',k,control,alt,method,alpha,maxiter,len(ij)); put(*c); put(*n)
    for r,pv,rej in zip(rows,corrected,reject): put(*r,float(pv),int(rej))
    counts[1]+=1
    if alt=='two-sided' and control in (0,1) and all(r[5] for r in rows):
        result=(proportions_chisquare_allpairs(c,n,multitest_method=method) if control==0 else
                proportions_chisquare_pairscontrol(c,n,multitest_method=method))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            rr,cc,*_=multipletests(result.pvals_raw,alpha=alpha,method=method,maxiter=maxiter)
        if list(result.all_pairs)==ij and np.allclose(pvals,result.pvals_raw,rtol=2e-8,atol=1e-10) and \
            np.allclose(corrected,cc,rtol=2e-8,atol=1e-10) and np.array_equal(reject,rr):
            direct[1]+=1
            max_direct=max(max_direct,float(np.max(np.abs(pvals-result.pvals_raw))))

with (ROOT/'test/fixtures/proportion_chisquare_reference.txt').open('w') as out:
    # Ordinary pooled, fixed common, and group-specific nulls.
    for i in range(160):
        mode=i%3
        k=int(rng.choice([2,3,4,7,20,50])) if mode==0 else int(rng.choice([1,2,3,4,7,20,50]))
        n=rng.integers(20,400,k)
        probs=rng.uniform(.05,.95,k) if i%4==0 else np.clip(rng.uniform(.15,.85)+rng.normal(0,.05,k),.001,.999)
        c=rng.binomial(n,probs)
        p=float(rng.uniform(.03,.97)) if mode==1 else rng.uniform(.03,.97,k)
        omnibus(c,n,p,mode)
    # Exact equality, extreme counts, sparse tails, structural zeros, and totals > int32.
    for n,c in [([10,20,30],[0,0,0]),([10,20,30],[10,20,30]),([10,20,30],[3,6,9]),
                ([2147483647,2147483646],[2147483646,2147483645]),
                ([2147483647,2147483646],[1,1]),
                ([2147483647]*9,[2147483646]*8+[2147483645]),
                ([2147483647]*9,[0]*8+[1]),([10,40,200],[0,2,1]),([1,1,1],[1,0,1]),
                ([2000,2000],[300,1000]),([100,110,120],[2,10,5])]:
        omnibus(c,n)
    for c,n,p in [(0,100,0.),(100,100,1.),(0,100,1e-200),(1,1,1e-200),(99,100,1-1e-14),
                  (0,100,0.5),(100,100,0.5),(51,100,0.5)]:
        omnibus([c],[n],p,1)
    omnibus([0,20,15],[10,20,30],[0.,1.,.5],2)
    # Each correction method on all-pairs, first-control, and generalized control comparisons.
    for method in methods:
        for i in range(24):
            k=int(rng.choice([2,3,4,6,9])); n=rng.integers(25,200,k)
            c=rng.binomial(n,np.clip(rng.uniform(.15,.85)+rng.normal(0,.09,k),.01,.99))
            control=0 if i%4==0 else (1 if i%4==1 else int(rng.integers(1,k+1)))
            alt='two-sided' if i%4<2 else ('larger' if i%4==2 else 'smaller')
            alpha=float(rng.choice([.01,.05,.1,.2]))
            maxiter=-1 if i%3==1 else 1
            pairs(c,n,control,alt,method,alpha,maxiter)
    for method in methods:
        pairs([0,0,10,20],[10,20,10,20],0,'two-sided',method,.05)
    pairs([1,1],[2147483647,2147483646],0,'two-sided','hs',.05)
    pairs([2147483646,2147483645],[2147483647,2147483646],1,'larger','holm',.05)
    pairs([0,0,0],[10,20,30],2,'smaller','fdr_bh',.05)
    pairs([10,20,30],[10,20,30],3,'larger','bonferroni',.05)
    pairs([300,1000],[2000,2000],0,'two-sided','hs',.05)
print(f'Omnibus: {counts[0]}, direct statsmodels matches: {direct[0]}')
print(f'Pairwise families: {counts[1]}, direct statsmodels matches: {direct[1]}')
print(f'Maximum scaled discrepancy in matching direct comparisons: {max_direct:.6g}')
