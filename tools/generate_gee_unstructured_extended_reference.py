#!/usr/bin/env python3
"""Independent dense unstructured GEE equations, including precision-weight moments."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.stats import gamma, invgauss, nbinom, norm, chi2
import statsmodels.api as sm
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]

def reference(y,x,g,t,off,w,family,fam,ddof,floor):
    n,p=x.shape
    cs=[np.flatnonzero(g==j) for j in np.unique(g)]
    labels, ti=np.unique(t,return_inverse=True); q=len(labels)
    ds=[np.ix_(ti[c],ti[c]) for c in cs]
    counts=np.zeros((q,q),int)
    wn=w/w.mean(); h=np.sqrt(wn)
    mass=np.zeros((q,q))
    for c,d in zip(cs,ds):
        counts[d]+=1; mass[d]+=np.outer(h[c],h[c])
    denom=np.where(counts>ddof,counts-ddof,counts)
    def moments(b):
        mu=np.exp(x@b+off); v=family.variance(mu); z=(y-mu)/np.sqrt(v)
        D=x*(mu/np.sqrt(v)*h)[:,None]
        return mu,v,z,D
    def assoc(z):
        cross=np.zeros((q,q))
        for c,d in zip(cs,ds): cross[d]+=np.outer(z[c]*h[c],z[c]*h[c])
        cross=np.divide(cross*counts,mass*denom,out=np.zeros_like(cross),where=mass*denom>0)
        sd=np.sqrt(np.diag(cross)); norm=np.outer(sd,sd)
        raw=np.divide(cross,norm,out=np.zeros_like(cross),where=norm>0)
        np.fill_diagonal(raw,1.)
        lam=np.linalg.eigvalsh(raw)[0]
        factor=1. if lam>=floor else (1-floor)/(1-lam)
        r=factor*raw+(1-factor)*np.eye(q)
        return raw,r,1-factor
    def calc(b,independent=False):
        mu,v,z,D=moments(b); raw,r,shrink=assoc(z)
        if independent: r=np.eye(q)
        B=[]; S=[]
        for c,d in zip(cs,ds):
            R=r[d]; sol=np.linalg.solve(R,np.column_stack([D[c],h[c]*z[c]]))
            B.append(D[c].T@sol[:,:p]); S.append(D[c].T@sol[:,p])
        return np.array(B),np.array(S)
    b0=np.linalg.lstsq(x,np.log(np.maximum(y,.1*y.mean()))-off,rcond=None)[0]
    b0=root(lambda b:calc(b,True)[1].sum(axis=0),b0,tol=1e-11).x
    b=root(lambda b:calc(b)[1].sum(axis=0),b0,tol=1e-11).x
    B,S=calc(b); assert np.linalg.norm(S.sum(axis=0))<1e-8
    mu,v,z,D=moments(b); raw,r,shrink=assoc(z)
    ps=np.dot(wn,z*z)/(n-p); scale=1. if fam==2 else ps
    bread=B.sum(axis=0); inv=np.linalg.inv(bread)
    corrected=np.array([np.linalg.solve(bread-bg,sg) for bg,sg in zip(B,S)])
    return b,mu,raw,r,counts,labels,shrink,scale,ps,inv@S.T@S@inv.T,scale*inv/w.mean(),corrected.T@corrected,cs,ds

def write(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a,order='F'))+'\n')

def main():
    rng=np.random.default_rng(418); cases=[]; direct=0; scorechecks=0; projections=0
    for fam in range(4):
        for rep in range(6):
            floor=.8 if rep>=4 else .02
            g=[]; t=[]; e=[]
            for j in range(36):
                tt=np.arange(5) if rep<2 else np.sort(rng.choice(6,size=3+j%4,replace=False))
                if rep>=4 and j%9==0: tt=np.array([0])
                if rep==5 and j==0: tt=np.array([0,99])
                common=rng.normal(); err=.45*common+np.sqrt(1-.45**2)*rng.normal(size=len(tt))
                g.extend([j]*len(tt)); t.extend(tt); e.extend(err)
            g=np.array(g); t=np.array(t); e=np.array(e); n=len(g); p=2+rep%2
            x=np.column_stack([np.ones(n),rng.uniform(-1,1,(n,p-1))]); off=rng.normal(0,.07,n)
            mu=np.exp(x@np.array([.3,.25,-.18][:p])+off); prob=norm.cdf(e)
            param=1.
            if fam==0: y=gamma.ppf(prob,4.,scale=mu*.25); family=sm.families.Gamma(link=sm.families.links.Log())
            elif fam==1: y=invgauss.ppf(prob,.2*mu,scale=5.); family=sm.families.InverseGaussian(link=sm.families.links.Log())
            elif fam==2:
                param=[.08,.2,.35,.6,1.1,1.7][rep]; y=nbinom.ppf(prob,1/param,1/(1+param*mu)); family=sm.families.NegativeBinomial(alpha=param)
            else:
                param=[1.1,1.25,1.4,1.55,1.7,1.9][rep]; phi=.6; m=mu*np.exp(.4*e-.08)
                count=rng.poisson(m**(2-param)/(phi*(2-param))); y=np.zeros(n); nz=count>0
                y[nz]=rng.gamma(count[nz]*(2-param)/(param-1),phi*(param-1)*m[nz]**(param-1)); family=sm.families.Tweedie(var_power=param)
            t=3*t-20  # nonconsecutive, negative labels
            ix=rng.permutation(n); y,x,g,t,off=[a[ix] for a in (y,x,g,t,off)]
            ddof=p if rep!=5 else p+1
            mapped=np.unique(t,return_inverse=True)[1]
            for weighted in (False,True):
                w=np.exp(rng.uniform(-.7,.7,n)) if weighted else np.ones(n)
                ref=reference(y,x,g,t,off,w,family,fam,ddof,floor)
                b,mu,raw,r,counts,labels,shrink,scale,ps,rob,naive,bc,cs,ds=ref
                projections+=int(shrink>1e-12)
                extra=None; score=None; qics=[]
                if not weighted:
                    comparable=shrink<1e-12 and np.min(counts)>ddof
                    if comparable:
                        model=sm.GEE(y,x,g,time=mapped[:,None],offset=off.copy(),family=family,cov_struct=sm.cov_struct.Unstructured())
                    for typ,cov in zip(('robust','naive','bias_reduced'),(rob,naive,bc)):
                        if comparable:
                            fit=model.fit(start_params=b.copy(),maxiter=500,ctol=1e-11,cov_type=typ,ddof_scale=ddof)
                            assert fit.converged
                            for aa,bb in [(fit.params,b),(fit.scale,scale),(fit.cov_params(),cov),(model.cov_struct.dep_params,r)]:
                                np.testing.assert_allclose(aa,bb,atol=3e-9,rtol=3e-8)
                            direct+=1
                        D=x*mu[:,None]; phi=scale*1.15; ql=-.5*family.deviance(y,mu,scale=phi)
                        tr=np.trace((D.T@D/phi)@cov); trind=np.trace((D.T@(D/family.variance(mu)[:,None])/phi)@cov)
                        qics.extend([[ql,-2*ql+2*tr,-2*ql+2*p,tr],[ql,-2*ql+2*trind,-2*ql+2*p,trind]])
                    extra=rng.normal(size=(n,1)); D=np.column_stack((x,extra))*(mu/np.sqrt(family.variance(mu)))[:,None]
                    z=(y-mu)/np.sqrt(family.variance(mu)); B=np.zeros((p+1,p+1)); S=[]
                    for c,d in zip(cs,ds):
                        R=r[d]; B+=D[c].T@np.linalg.solve(R,D[c]); S.append(D[c].T@np.linalg.solve(R,z[c]))
                    S=np.array(S); U=S[:,-1]-S[:,:p]@np.linalg.solve(B[:p,:p],B[:p,-1]); stat=U.sum()**2/np.dot(U,U); score=[stat,chi2.sf(stat,1)]
                    if comparable:
                        full=sm.GEE(y,np.column_stack((x,extra)),g,time=mapped[:,None],offset=off.copy(),family=family,cov_struct=sm.cov_struct.Unstructured())
                        st=full.compare_score_test(fit); np.testing.assert_allclose([st['statistic'],st['p-value']],score,rtol=3e-7,atol=2e-9); scorechecks+=1
                cases.append((fam,weighted,param,y,x,g,t,off,w,ddof,floor,ref,qics,extra,score))
    with (ROOT/'test/fixtures/gee_unstructured_extended_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,weighted,param,y,x,g,t,off,w,ddof,floor,ref,qics,extra,score in cases:
            n,p=x.shape; write(f,[fam,int(weighted),n,p,len(ref[5]),ddof,param,floor])
            for i in range(n): write(f,[g[i],t[i],y[i],off[i],w[i],*x[i]])
            b,mu,raw,r,counts,labels,shrink,scale,ps,rob,naive,bc,_,_=ref
            write(f,[scale,ps,shrink]);
            for a in (b,mu,raw,r,counts,labels,rob,naive,bc):write(f,a)
            if not weighted:
                for a in qics:write(f,a)
                write(f,extra);write(f,score)
    print(f'{len(cases)} datasets; {direct} direct upstream fits; {scorechecks} upstream score tests; {projections} projected correlations')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
