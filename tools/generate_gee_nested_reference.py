#!/usr/bin/env python3
"""Independent dense pair-enumeration references for nested GEE."""
from pathlib import Path
import warnings
import numpy as np
from scipy.special import expit
from scipy.linalg import cho_factor, cho_solve
from statsmodels.genmod.generalized_estimating_equations import GEE
from statsmodels.genmod import families
from statsmodels.genmod.cov_struct import Nested
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[1]

def moments(y,x,offset,b,family):
    eta=x@b+offset
    if family==0:
        mu=eta; v=np.ones_like(mu)
    elif family==1:
        mu=expit(eta); v=mu*(1-mu)
    else:
        mu=np.exp(eta); v=mu
    return mu,v,(y-mu)/np.sqrt(v),x*np.sqrt(v)[:,None]

def reference(y,x,off,labels,family,floor):
    n,p=x.shape; k=labels.shape[1]
    clusters=[np.flatnonzero(labels[:,0]==g) for g in np.unique(labels[:,0])]
    depths=[]; paircounts=np.zeros(k,dtype=np.int64)
    for ix in clusters:
        eq=labels[ix,None,:]==labels[None,ix,:]
        depth=np.cumprod(eq,axis=2).sum(axis=2).astype(int)
        depths.append(depth)
        d=depth[np.tril_indices(len(ix),-1)]
        paircounts+=np.bincount(d,minlength=k+1)[1:]
    def assoc(z):
        # Explicit least-squares fit for full rank; use identifiable cumulative
        # means with zero increments at levels having no pairs otherwise.
        design=[]; values=[]
        for ix,d in zip(clusters,depths):
            a,b=np.tril_indices(len(ix),-1)
            design.append(np.arange(k)[None,:]<d[a,b,None])
            values.append(z[ix[a]]*z[ix[b]])
        design=np.concatenate(design); values=np.concatenate(values)
        if np.all(paircounts):
            raw=np.linalg.lstsq(design,values,rcond=None)[0]
        else:
            raw=np.zeros(k); prev=0.
            for l in range(k):
                if paircounts[l]:
                    cur=np.mean(values[design.sum(axis=1)==l+1]); raw[l]=cur-prev; prev=cur
        scale=z@z/(n-p); vc=np.maximum(raw,0)
        projected=vc.sum()>(1-floor)*scale
        if projected and vc.sum()>0: vc*=((1-floor)*scale)/vc.sum()
        rho=vc/scale if scale>0 else np.zeros(k)
        return raw,vc,scale,rho,projected
    def system(b,rho):
        mu,v,z,d=moments(y,x,off,b,family)
        bread=np.zeros((p,p)); score=np.zeros(p); meat=np.zeros((p,p))
        for ix,depth in zip(clusters,depths):
            R=np.r_[0,np.cumsum(rho)][depth]; np.fill_diagonal(R,1.)
            tmp=cho_solve(cho_factor(R),np.column_stack((d[ix],z[ix])))
            bread+=d[ix].T@tmp[:,:p]; sg=d[ix].T@tmp[:,p]; score+=sg; meat+=np.outer(sg,sg)
        return mu,z,bread,score,meat
    b=np.zeros(p); rho=np.zeros(k)
    for phase in range(2):
        for _ in range(1000):
            mu,z,B,s,M=system(b,rho); delta=np.linalg.solve(B,s); b+=delta
            if phase:
                newrho=assoc(moments(y,x,off,b,family)[2])[3]
            else: newrho=rho.copy()
            if np.max(np.abs(delta))<2e-12 and np.max(np.abs(rho-newrho))<2e-12:
                rho=newrho;break
            rho=newrho
        else: raise RuntimeError('Independent dense fit failed to converge')
        rho=assoc(moments(y,x,off,b,family)[2])[3]
    mu,z,B,s,M=system(b,rho); raw,vc,scale,rho,projected=assoc(z); inv=np.linalg.inv(B)
    return b,mu,raw,vc,scale,rho,projected,paircounts,inv*(scale if family==0 else 1),inv@M@inv

def writevec(f, arr):
    f.write(' '.join(f'{v:.17g}' for v in np.asarray(arr).ravel(order='F'))+'\n')

def main():
    rng=np.random.default_rng(2622026); cases=[]; comparisons=0
    for family in range(3):
        for j in range(16):
            k=1+j%4; p=3+j%2
            # Each top cluster contains an irregular number of nested blocks.
            lab=[]
            for g in range(20+j%5):
                def visit(prefix,depth):
                    if depth==k:
                        for _ in range(rng.integers(2,5)): lab.append(prefix)
                    else:
                        for z in range(rng.integers(2,4) if depth<2 else 2):
                            # Unique identifiers within top-level group for direct comparisons.
                            visit(prefix+[100*sum((a+1)*7**i for i,a in enumerate(prefix[1:]))+z],depth+1)
                visit([g],1)
            labels=np.array(lab,dtype=int); n=len(labels)
            # Some cases use local labels or redundant levels instead.
            if j in (7,15) and k>=3: labels[:,2:]=labels[:,2:]%100
            if j in (6,14) and k>=2: labels[:,-1]=np.arange(n)
            x=np.column_stack((np.ones(n),rng.normal(size=(n,p-1))))
            off=rng.normal(0,.12,n) if j%2 else np.zeros(n)
            eta=x@np.r_[.25,np.linspace(.25,-.18,p-1)]+off
            re=np.zeros(n)
            for l in range(k):
                _,ix=np.unique(labels[:,:l+1],axis=0,return_inverse=True)
                re+=rng.normal(0,.45/(1+.25*l),ix.max()+1)[ix]
            if family==0: y=eta+re+rng.normal(0,.9,n)
            elif family==1: y=rng.binomial(1,expit(eta+re)).astype(float)
            else: y=rng.poisson(np.exp(eta+re)).astype(float)
            order=rng.permutation(n); labels,x,off,y=labels[order],x[order],off[order],y[order]
            floor=1e-6
            ref=reference(y,x,off,labels,family,floor)
            beta,mu,raw,vc,scale,rho,proj,pairs,naive,robust=ref
            if k>1 and j not in (6,7,14,15) and not proj and np.all(pairs):
                fam=[families.Gaussian(),families.Binomial(),families.Poisson()][family]
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    m=GEE(y,x,labels[:,0],family=fam,cov_struct=Nested(),dep_data=labels[:,1:],offset=off)
                    fit=m.fit(maxiter=300,ctol=1e-11)
                np.testing.assert_allclose(fit.params,beta,atol=2e-8,rtol=2e-7)
                np.testing.assert_allclose(fit.cov_naive,naive,atol=2e-8,rtol=2e-7)
                np.testing.assert_allclose(fit.cov_robust,robust,atol=2e-8,rtol=2e-7)
                np.testing.assert_allclose(m.cov_struct.dep_params,vc,atol=2e-8,rtol=2e-7)
                comparisons+=1
            cases.append((family,x,y,off,labels,floor,ref))
    # A moment estimate exceeding the total Pearson variance; projection is essential.
    labels=np.array([[0,0]]*10+[[1,0]]*10+[[i,0] for i in range(2,42)])
    y=np.r_[np.ones(10),-np.ones(10),np.zeros(40)]; x=np.ones((len(y),1)); off=np.zeros(len(y)); floor=.02
    ref=reference(y,x,off,labels,0,floor); assert ref[6]
    cases.append((0,x,y,off,labels,floor,ref))
    dest=ROOT/'test/fixtures/gee_nested_reference.dat'
    with dest.open('w') as f:
        f.write(f'{len(cases)}\n')
        for family,x,y,off,labels,floor,ref in cases:
            b,mu,raw,vc,scale,rho,proj,pairs,naive,robust=ref
            n,p=x.shape;k=labels.shape[1]
            f.write(f'{family} {n} {p} {k} {floor:.17g} {int(proj)}\n')
            for i in range(n):
                f.write(' '.join(map(str,labels[i]))+' ')
                writevec(f,np.r_[y[i],off[i],x[i]])
            for a in [b,mu,raw,vc,scale,rho,pairs,naive,robust]:writevec(f,a)
    print(f'{len(cases)} reference cases; {comparisons} direct statsmodels matches; {dest.stat().st_size} bytes')

if __name__=='__main__':
    with threadpool_limits(limits=1):main()
