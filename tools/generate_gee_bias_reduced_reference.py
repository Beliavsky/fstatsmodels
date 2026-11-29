#!/usr/bin/env python3
"""Mancl-DeRouen dense observation-space references and statsmodels cross-checks.

The four specialized GEE fixture sets from earlier checkpoints supply independent
fits and their final working correlations, including adjusted correlation matrices.
The ordinary GEE cases are fitted directly by statsmodels. All covariance
references solve the observation-space leverage correction independently.
"""
from pathlib import Path
import numpy as np
from scipy.special import expit, erfc
from statsmodels.genmod.generalized_estimating_equations import GEE
from statsmodels.genmod import families
from statsmodels.genmod.cov_struct import CovStruct, Independence, Exchangeable
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT/'test/fixtures'
FAMILY = [families.Gaussian, families.Binomial, families.Poisson]

class FixedCorrelation(CovStruct):
    def __init__(self, matrices):
        super().__init__()
        self.matrices = matrices
    def covariance_matrix(self, expval, index):
        return self.matrices[index].copy(), True
    def update(self, params):
        pass

def groups_index(group):
    return [np.flatnonzero(group==g) for g in np.unique(group)]

def reference(fam,y,x,off,group,b,matrices):
    # Compute on the observation scale, not with the coefficient-space shortcut.
    eta=x@b+off
    mu=[lambda z:z, expit, np.exp][fam](eta)
    var=[lambda z:np.ones_like(z),lambda z:z*(1-z),lambda z:z][fam](mu)
    D=x*var[:,None]
    resid=y-mu
    ix=groups_index(group)
    V=[r*np.sqrt(np.outer(var[i],var[i])) for i,r in zip(ix,matrices)]
    ViD=[np.linalg.solve(v,D[i]) for i,v in zip(ix,V)]
    B=sum(D[i].T@a for i,a in zip(ix,ViD))
    Bi=np.linalg.inv(B)
    scores=[]; corrected=[]
    for i,v,a in zip(ix,V,ViD):
        H=D[i]@Bi@a.T
        adj=np.linalg.solve(np.eye(len(i))-H,resid[i])
        scores.append(a.T@resid[i]); corrected.append(a.T@adj)
        # Verify the algebraic identity separately as an additional check.
        np.testing.assert_allclose(Bi@corrected[-1],np.linalg.solve(B-D[i].T@a,scores[-1]),rtol=2e-8,atol=2e-10)
    M=np.array(scores); C=np.array(corrected)
    robust=Bi@M.T@M@Bi
    bc=Bi@C.T@C@Bi
    scale=np.sum(resid**2/var)/(len(y)-x.shape[1]) if fam==0 else 1.
    naive=scale*Bi
    # Evaluate statsmodels' own bias-reduced covariance method at the same
    # independently fitted means and fixed working matrices. No re-estimation
    # of association parameters, so projections and sparse-pair policies agree.
    m=GEE(y,x,group,offset=off,family=FAMILY[fam](),cov_struct=FixedCorrelation(matrices),update_dep=False)
    m.update_cached_means(b); m.ddof_scale=x.shape[1]; m.scaling_factor=1.
    cr,cn,_=m._covmat()
    np.testing.assert_allclose(cr,robust,rtol=2e-8,atol=2e-10)
    np.testing.assert_allclose(cn,naive,rtol=2e-8,atol=2e-10)
    np.testing.assert_allclose(m._bc_covmat(cn),bc,rtol=2e-8,atol=2e-10)
    se=np.sqrt(bc.diagonal()); z=b/se
    return b,robust,naive,bc,se,z,erfc(np.abs(z)/np.sqrt(2.))

def rows(f,n):
    return np.array([list(map(float,next(f).split())) for _ in range(n)])

def line(f):
    return np.array(list(map(float,next(f).split())))

def existing(name):
    with (FIX/f'gee_{name}_reference.dat').open() as f:
        count=int(next(f))
        for _ in range(count):
            h=line(f); fam,n,p=map(int,h[:3]); data=rows(f,n)
            group=data[:,0].astype(int)
            if name=='ar1':
                fam-=1; y,off=data[:,1:3].T; x=data[:,3:]
                vals=line(f); b,rho=vals[:p],vals[p]
                cr=rows(f,p); cn=rows(f,p); rows(f,n)
                matrices=[rho**np.abs(np.arange(len(i))[:,None]-np.arange(len(i))) for i in groups_index(group)]
                args=(2,fam,n,p,1,0,0.,0,1.); labels=group[:,None]
            elif name=='nested':
                k=int(h[3]); floor=h[4]
                labels=data[:,:k].astype(int); y,off=data[:,k:k+2].T; x=data[:,k+2:]
                b=line(f); line(f); line(f); line(f); line(f); r=line(f); line(f)
                cn=line(f).reshape(p,p,order='F'); cr=line(f).reshape(p,p,order='F')
                matrices=[]
                for i in groups_index(group):
                    R=(1-r.sum())*np.eye(len(i)); same=np.ones_like(R,dtype=bool)
                    for j,rj in enumerate(r):
                        same &= labels[i,j,None]==labels[i,j]
                        R+=rj*same
                    matrices.append(R)
                args=(3,fam,n,p,k,0,floor,0,1.)
            elif name=='unstructured':
                q=int(h[3]); floor,ddof,relax=h[4:]; labels=data[:,:2].astype(int)
                y,off=data[:,2:4].T; x=data[:,4:]
                b=line(f); line(f); line(f); r=line(f).reshape(q,q,order='F'); line(f); line(f); line(f)
                cn=line(f).reshape(p,p,order='F'); cr=line(f).reshape(p,p,order='F')
                t=np.searchsorted(np.unique(labels[:,1]),labels[:,1]); matrices=[r[np.ix_(t[i],t[i])] for i in groups_index(group)]
                args=(4,fam,n,p,2,0,floor,int(ddof),relax)
            else:
                q,grid=int(h[3]),int(h[4]); floor,relax=h[5:]; labels=data[:,:2].astype(int)
                y,off=data[:,2:4].T; x=data[:,4:]
                b=line(f); line(f); line(f); r=line(f); line(f); line(f); line(f); line(f)
                cn=line(f).reshape(p,p,order='F'); cr=line(f).reshape(p,p,order='F')
                matrices=[]
                for i in groups_index(group):
                    t=np.arange(len(i)) if grid else labels[i,1]
                    dist=np.abs(t[:,None]-t)
                    matrices.append(np.where(dist<=q,r[np.minimum(dist,q)],0.))
                args=(5,fam,n,p,2,q,floor,grid,relax)
            ref=reference(fam,y,x,off,group,b,matrices)
            np.testing.assert_allclose(ref[1],cr,rtol=1e-7,atol=5e-9)
            np.testing.assert_allclose(ref[2],cn,rtol=1e-7,atol=5e-9)
            yield args,labels,y,off,x,ref

def ordinary():
    rng=np.random.default_rng(20261126)
    for fam in range(3):
        for rep in range(4):
            sizes=rng.integers(4,10,size=12+rep*4); n=sizes.sum(); p=3
            group=np.repeat(np.arange(len(sizes))*13-47,sizes)
            x=np.column_stack([np.ones(n),rng.normal(size=(n,p-1))]); off=rng.normal(scale=.12,size=n)
            a=np.repeat(rng.normal(scale=.4,size=len(sizes)),sizes)
            eta=x@np.array([.3,.4,-.25])+off+a
            y=eta+rng.normal(scale=.5,size=n) if fam==0 else (rng.binomial(1,expit(eta)) if fam==1 else rng.poisson(np.exp(eta)))
            perm=rng.permutation(n); y,x,off,group=y[perm],x[perm],off[perm],group[perm]
            for kind in (0,1):
                m=GEE(y,x,group,offset=off,family=FAMILY[fam](),cov_struct=Independence() if kind==0 else Exchangeable())
                fit=m.fit(maxiter=500,ctol=1e-12,cov_type='bias_reduced')
                assert fit.converged
                rho=0 if kind==0 else float(m.cov_struct.dep_params)
                matrices=[np.eye(len(i))*(1-rho)+rho for i in groups_index(group)]
                ref=reference(fam,y,x,off,group,fit.params,matrices)
                np.testing.assert_allclose(ref[3],fit.cov_robust_bc,rtol=2e-8,atol=2e-10)
                yield (kind,fam,n,p,1,0,0.,0,1.),group[:,None],y,off,x,ref

def writevec(f,a):
    f.write(' '.join(f'{v:.17g}' for v in np.asarray(a).ravel(order='F'))+'\n')

def main():
    cases=list(ordinary())
    for name in ('ar1','nested','unstructured','stationary'):
        cases.extend(existing(name))
    with (FIX/'gee_bias_reduced_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for args,labels,y,off,x,ref in cases:
            writevec(f,args)
            for i in range(len(y)): writevec(f,[*labels[i],y[i],off[i],*x[i]])
            for a in ref: writevec(f,a)
    print(f'PASS: {len(cases)} dense leverage references and statsmodels covariance cross-checks (24 complete ordinary GEE fits)')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
