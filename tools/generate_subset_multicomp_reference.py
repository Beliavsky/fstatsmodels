#!/usr/bin/env python3
"""Independent recursive reference, with working upstream methods and SciPy range quantiles."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from contextlib import redirect_stdout
from io import StringIO
import numpy as np
from scipy.stats import studentized_range
from statsmodels.sandbox.stats.multicomp import homogeneous_subsets, StepDown, set_remove_subs

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(314)
cases=[]
upstream=0

def mask(items):
    return sum(1<<int(i) for i in items)

def reference(dist,crit,order,interval,paircrit=None):
    n=len(order)
    rejected=np.zeros((n,n),dtype=int)
    tested=np.zeros_like(rejected)
    accepted=set()
    seen=set()
    def visit(sub):
        if sub in seen:return
        seen.add(sub)
        m=len(sub)
        if interval:
            a,b=sub[0],sub[-1]
            reject=m>1 and dist[a,b]>(crit[m-1] if paircrit is None else paircrit[a,b])
            if m>1:
                tested[a,b]=tested[b,a]=1
                rejected[a,b]=rejected[b,a]=reject
        else:
            reject=any(dist[a,b]>crit[m-1] for a,b in combinations(sub,2))
            if m==2:
                a,b=sub
                tested[a,b]=tested[b,a]=1
                rejected[a,b]=rejected[b,a]=reject
        if reject:
            if interval:
                visit(sub[:-1]);visit(sub[1:])
            elif m>2:
                for child in combinations(sub,m-1):visit(child)
        else:accepted.add(sub)
    visit(tuple(order))
    rank={v:i for i,v in enumerate(order)}
    if interval:
        accepted=sorted(accepted,key=lambda s:(-len(s),rank[s[0]]))
    else:
        accepted=sorted(accepted,key=mask,reverse=True)
    conflict=sum(any(rejected[a,b] for a,b in combinations(s,2)) for s in accepted)
    # greedy largest-disjoint partition, independently using Python sets
    part=[];covered=set();group=np.zeros(n,dtype=int)
    maximal=[]
    for j,s in sorted(enumerate(accepted),key=lambda z:-len(z[1])):
        ss=set(s)
        if not any(ss<=t for t in maximal):maximal.append(ss)
        if not covered.intersection(ss):
            part.append(j+1);covered.update(ss);group[list(ss)]=len(part)
    return rejected,tested,accepted,len(seen),conflict,part,group,[mask(s) for s in maximal]


def add(kind,vals,matrix,crit,counts=None,mse=1.,alpha=.05,df=40.):
    global upstream
    n=len(vals)
    counts=np.full(n,10,dtype=int) if counts is None else counts
    interval=kind in (1,2,6) or (kind==5 and np.all(counts==counts[0]))
    order=np.argsort(vals,kind='stable') if interval else np.arange(n)
    if kind in (1,2):
        dist=np.abs(vals[:,None]-vals)
        paircrit=matrix
    elif kind>=5:
        dist=np.abs(vals[:,None]-vals)/np.sqrt(mse*(1/counts[:,None]+1/counts)/2)
        paircrit=None
    else:
        dist=matrix;paircrit=None
    ans=reference(dist,crit,order,interval,paircrit)
    rejected,tested,accepted,visits,conflict,part,group,maximal=ans
    if kind in (1,2):
        # Upstream requires sorted values; convert its zero-based indices back.
        rr,nn,ss,_=homogeneous_subsets(vals[order],matrix[np.ix_(order,order)])
        assert {frozenset(order[list(s)]) for s in ss}=={frozenset(s) for s in accepted}
        assert {frozenset(order[list(s)]) for s in rr}=={frozenset((i,j)) for i,j in combinations(range(n),2) if rejected[i,j]}
        upstream+=1
    elif kind in (3,4) and n<=7:
        # StepDown.run in 0.14.6 returns an undefined global 'sd'. Its
        # working recursive method can be checked after initializing state.
        sd=StepDown(vals,counts,mse,df)
        sd.cache_result={};sd.crit=crit;sd.accepted=[];sd.rejected=[];sd.distance_matrix=dist
        with redirect_stdout(StringIO()):sd.stepdown(list(range(n)))
        assert set(map(tuple,sd.accepted))==set(accepted)
        assert set(map(tuple,sd.rejected))=={(i,j) for i,j in combinations(range(n),2) if rejected[i,j]}
        upstream+=1
    # set_remove_subs returns the original tuple order with arbitrary tie order.
    if accepted:
        assert {frozenset(s) for s in set_remove_subs(accepted)}=={frozenset(i for i in range(n) if m>>i&1) for m in maximal}
        upstream+=1
    cases.append((kind,n,vals,matrix,crit,counts,mse,alpha,df,order,ans))

for kind in (1,2,3,4):
    for case in range(60):
        n=1+case%9
        vals=rng.integers(-10,11,n).astype(float)/2
        if kind in (1,4):
            c=float(rng.choice([0,.5,1.,2.,4.,20.]))
            crit=np.full(n,c)
        else:
            crit=rng.integers(0,14,n).astype(float)/2
        if kind==1:matrix=np.full((n,n),crit[0])
        else:
            a=rng.integers(0,20,(n,n)).astype(float)/2
            matrix=np.triu(a,1)+np.triu(a,1).T
        add(kind,vals,matrix,crit)

@lru_cache(None)
def q(n,alpha,df):return studentized_range.ppf(1-alpha,n,df)
for kind in (5,6):
    for case in range(12):
        n=2+case%5
        vals=rng.normal(size=n)*1.1
        counts=np.full(n,10+case,dtype=int)
        if kind==5 and case%2:counts+=rng.integers(0,9,n)
        mse=float(rng.choice([.5,1.,3.]))
        alpha=.05 if case%2 else .10
        df=40.
        crit=np.zeros(n)
        crit[1:]=[q(k if kind==6 else n,alpha,df) for k in range(2,n+1)]
        add(kind,vals,np.zeros((n,n)),crit,counts,mse,alpha,df)

# A separate set of arbitrary pairwise decision graphs, including nontransitivity,
# isolated groups and highly overlapping cliques. Validate labels by invariants.
graphs=[]
for i in range(100):
    n=1+i%30
    a=rng.random((n,n))<((i%11)/10)
    graphs.append(np.triu(a,1)|np.triu(a,1).T)

path=ROOT/'test/fixtures/subset_multicomp_reference.dat'
def write(f,x):
    a=np.asarray(x).ravel(order='F')
    print(' '.join(format(float(v),'.17g') if a.dtype.kind=='f' else str(int(v)) for v in a),file=f)
with path.open('w') as f:
    print(len(cases),len(graphs),file=f)
    for kind,n,vals,matrix,crit,counts,mse,alpha,df,order,ans in cases:
        rejected,tested,accepted,visits,conflict,part,group,maximal=ans
        print(kind,n,visits,conflict,len(accepted),len(part),len(maximal),file=f)
        for x in (vals,matrix,crit,counts,[mse,alpha,df],order+1,rejected,tested):write(f,x)
        if accepted:write(f,[mask(s) for s in accepted])
        if part:write(f,part)
        write(f,group)
        if maximal:write(f,maximal)
    for graph in graphs:
        print(len(graph),file=f);write(f,graph)
print(f'{len(cases)} subset cases, {len(graphs)} decision graphs, {upstream} upstream checks; {path}')
