#!/usr/bin/env python3
"""Independent NumPy and statsmodels references for fixed-design kernel significance tests."""
from pathlib import Path
import numpy as np
from statsmodels.nonparametric.kernel_regression import KernelReg, TestRegCoefC, TestRegCoefD
from statsmodels.nonparametric._kernel_base import EstimatorSettings

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(928103)
F=np.array([.5,.75,1,1.5,2])

def weights(x,q,bw,types,method,numcat=False,skip=None):
    n,k=x.shape
    d=x-q
    w=np.ones(n)
    for j,t in enumerate(types):
        h=bw[j]
        if t=='c': w*=np.exp(-.5*(d[:,j]/h)**2)
        elif t=='u': w*=np.where(d[:,j]==0,1-h,h/(len(np.unique(x[:,j]))-1))
        else: w*=np.where(d[:,j]==0,1,.5*h**abs(d[:,j]))
    if skip is not None:w[skip]=0
    w/=w.sum()
    g=np.zeros((n,k))
    if method=='lc':
        for j,t in enumerate(types):
            if t=='c':g[:,j]=w*(d[:,j]-w@d[:,j])/bw[j]**2
        return w,g
    cols=[j for j,t in enumerate(types) if t=='c' or numcat]
    a=np.column_stack([np.ones(n),d[:,cols]])
    # Direct SVD of the weighted design, not the Fortran Jacobi Gram solver.
    p=np.linalg.pinv(a*np.sqrt(w[:,None]),rcond=1e-12)*np.sqrt(w)
    for j,col in enumerate(cols):
        if types[col]=='c':g[:,col]=p[j+1]
    return p[0],g

def make_ops(x,bw,types,method,selected,numcat):
    n=len(x); ops=[]
    for j in selected:
        if types[j]=='c':
            ops.append(np.column_stack([weights(x,q,bw,types,method,numcat)[1][:,j] for q in x]))
        else:
            lev=np.unique(x[:,j]);x0=x.copy();x0[:,j]=lev[0]
            ref=np.column_stack([weights(x,q,bw,types,method,numcat)[0] for q in x0])
            for l in lev[1:]:
                x1=x.copy();x1[:,j]=l
                ops.append(np.column_stack([weights(x,q,bw,types,method,numcat)[0] for q in x1])-ref)
    keep=[j for j in range(x.shape[1]) if j not in selected]
    if not keep:r=np.ones((n,n))/n
    else:
        xx=x[:,keep];tt=''.join(types[j] for j in keep)
        r=np.column_stack([weights(xx,q,bw[keep],tt,method,numcat)[0] for q in xx])
    return np.column_stack(ops),r

def calc(y,op,r,pivot):
    yc=y-y.mean(); n=len(y)
    ef=(yc@op).reshape(-1,n).T
    raw=np.sum(ef**2)/n
    se=0.
    if pivot:
        A=op@op.T/n; e=yc-yc@r;e-=e.mean()
        se=np.sqrt(2*np.sum(A**2*np.outer(e**2,e**2)))
    return raw,se,raw/se if pivot else raw,ef

def auto_bw(x,y,types,method,numcat):
    n,k=x.shape; factor=n**(-1/(4+k)); caps=np.array([np.inf if t=='c' else (len(np.unique(x[:,j]))-1)/len(np.unique(x[:,j])) if t=='u' else .999999 for j,t in enumerate(types)])
    base=np.minimum(caps,1.06*x.std(axis=0)*factor)
    for j,t in enumerate(types):
        if t=='u':base[j]=caps[j]*factor
    candidates=[np.minimum(caps,base*f) for f in F]
    scores=[]
    for h in candidates:
        pred=np.array([y@weights(x,q,h,types,method,numcat,skip=i)[0] for i,q in enumerate(x)])
        scores.append(np.mean((y-pred)**2))
    i=np.argmin(scores);return candidates[i],scores[i]

cases=[];up=0
for trial in range(3):
    n=18+2*trial
    for types in ['cc','cu','co','cuo']:
        k=len(types);x=rng.normal(size=(n,k))
        for j,t in enumerate(types):
            if t!='c':x[:,j]=rng.permutation(np.arange(n)%3)
        # Nonzero and nonconsecutive reference category in independent-only cases.
        if trial==1:
            for j,t in enumerate(types):
                if t=='u':x[:,j]=10+7*x[:,j]
                if t=='o':x[:,j]=2*x[:,j]+3
        y=np.sin(x[:,0])+0.2*x[:,1]+rng.normal(scale=.35,size=n)
        for method in ['lc','ll']:
            for selected in [[0],[1],list(range(k))]:
                for pivot in [False,True]:
                    numcat=(trial==2)
                    automatic=(trial==1 and selected==[0] and not pivot)
                    h=np.array([.65+.15*j if t=='c' else .25 for j,t in enumerate(types)])
                    cvscore=0.
                    if automatic:h,cvscore=auto_bw(x,y,types,method,numcat)
                    op,r=make_ops(x,h,types,method,selected,numcat)
                    raw,se,stat,ef=calc(y,op,r,pivot)
                    m=y@r; e=y-m;e-=e.mean()
                    draws=rng.random((n,9)); wild=not pivot
                    vals=[]
                    for u in draws.T:
                        if wild:
                            s=np.sqrt(5); v=np.where(u<(1+s)/(2*s),(1-s)/2,(1+s)/2)*e
                        else:v=e[(u*n).astype(int)]
                        vals.append(calc(m+v,op,r,pivot)[2])
                    vals=np.array(vals);p=(1+np.count_nonzero(vals>=stat))/10
                    if numcat and method=='ll':
                        model=KernelReg(y,x,types,reg_type='ll',bw=h,defaults=EstimatorSettings(efficient=False))
                        if all(types[j]=='c' for j in selected):
                            expected=np.sum(model.fit()[1][:,selected]**2)/n
                            np.testing.assert_allclose(raw,expected,rtol=1e-10,atol=1e-12);up+=1
                        elif len(selected)==1 and types[selected[0]]!='c':
                            obj=TestRegCoefD.__new__(TestRegCoefD)
                            obj.exog=x;obj.test_vars=selected;obj.var_type=types;obj.model=model;obj.bw=h
                            expected=float(np.asarray(obj._compute_test_stat(y,x)).item())
                            np.testing.assert_allclose(raw,expected,rtol=1e-10,atol=1e-12);up+=1
                    cases.append((x,y,types,method,selected,pivot,numcat,automatic,wild,h,cvscore,draws,raw,se,stat,p,ef,m,vals))

path=ROOT/'test/fixtures/kernel_regression_significance_reference.dat'
with path.open('w') as f:
    def line(v):f.write(' '.join(f'{z:.17g}' if isinstance(z,(float,np.floating)) else str(z) for z in np.ravel(v))+'\n')
    line([len(cases),up])
    for x,y,types,method,selected,pivot,numcat,automatic,wild,h,cvscore,draws,raw,se,stat,p,ef,m,vals in cases:
        n,k=x.shape;nc=ef.shape[1]
        line([n,k,len(selected),nc,draws.shape[1],int(pivot),int(numcat),int(automatic),int(wild)])
        f.write(types+' '+method+'\n');line(np.array(selected)+1);line(h);line([raw,se,stat,p,cvscore]);line(x.T);line(y);line(draws.T);line(ef.T);line(m);line(vals)
print(f'{len(cases)} reference cases, {up} direct upstream comparisons, {sum(c[11].shape[1] for c in cases)} bootstrap samples')
