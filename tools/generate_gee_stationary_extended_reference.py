#!/usr/bin/env python3
"""Independent dense stationary GEE equations, including precision-weight moments."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.stats import gamma, invgauss, nbinom, norm, chi2
import statsmodels.api as sm
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]

def reference(y,x,g,t,off,w,family,fam,L,grid,floor):
    n,p=x.shape
    cs=[np.flatnonzero(g==j) for j in np.unique(g)]
    ds=[np.abs(t[c,None]-t[None,c]) if not grid else np.abs(np.arange(len(c))[:,None]-np.arange(len(c))) for c in cs]
    masks=[[np.tril(d==k,-1) for k in range(1,L+1)] for d in ds]
    local=np.array([[len(c),*[m.sum() for m in mm]] for c,mm in zip(cs,masks)])
    counts=local.sum(axis=0); gc=(local>0).sum(axis=0)
    wn=w/w.mean(); h=np.sqrt(wn)
    def moments(b):
        mu=np.exp(x@b+off); v=family.variance(mu); z=(y-mu)/np.sqrt(v)
        D=x*(mu/np.sqrt(v)*h)[:,None]
        return mu,v,z,D
    def assoc(z):
        raw=np.zeros(L+1); raw[0]=1.
        den=np.mean([np.average(z[c]**2,weights=wn[c]) for c in cs]) if grid else np.average(z*z,weights=wn)
        for c,mm in zip(cs,masks):
            zz=np.outer(z[c],z[c]); pw=np.outer(h[c],h[c])
            for k,m in enumerate(mm,1):
                if m.any(): raw[k]+=np.average(zz[m],weights=pw[m])
        raw[1:]=np.divide(raw[1:],gc[1:]*den,out=np.zeros(L),where=gc[1:]>0)
        lam=min(np.linalg.eigvalsh(np.where(d<=L,raw[np.minimum(d,L)],0.))[0] for d in ds)
        factor=1. if lam>=floor else (1-floor)/(1-lam)
        r=raw.copy(); r[1:]*=factor
        return raw,r,1-factor
    def calc(b,independent=False):
        mu,v,z,D=moments(b); raw,r,shrink=assoc(z)
        if independent: r[1:]=0
        B=[]; S=[]
        for c,d in zip(cs,ds):
            R=np.where(d<=L,r[np.minimum(d,L)],0.)
            sol=np.linalg.solve(R,np.column_stack([D[c],h[c]*z[c]]))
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
    return b,mu,raw,r,counts,gc,shrink,scale,ps,inv@S.T@S@inv.T,scale*inv/w.mean(),corrected.T@corrected,cs,ds

def write(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a,order='F'))+'\n')

def main():
    rng=np.random.default_rng(417); cases=[]; direct=0; scorechecks=0; projections=0
    for fam in range(4):
        for rep in range(6):
            grid=rep%2==0; L=[1,2,2,3,3,4][rep]; floor=.8 if rep>=4 else .02
            g=[]; t=[]; e=[]
            for j in range(36):
                tt=np.arange(5+j%3) if rep<2 else np.sort(rng.choice(10,size=3+j%4,replace=False))
                if rep>=4 and j%9==0: tt=np.array([0])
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
            if not grid:
                ix=rng.permutation(n); y,x,g,t,off=[a[ix] for a in (y,x,g,t,off)]
            for weighted in (False,True):
                w=np.exp(rng.uniform(-.7,.7,n)) if weighted else np.ones(n)
                ref=reference(y,x,g,t,off,w,family,fam,L,grid,floor)
                b,mu,raw,r,counts,gc,shrink,scale,ps,rob,naive,bc,cs,ds=ref
                projections+=int(shrink>1e-12)
                extra=None; score=None; qics=[]
                if not weighted:
                    comparable=shrink<1e-12 and (not grid or min(map(len,cs))>L)
                    if comparable:
                        model=sm.GEE(y,x,g,time=t[:,None],offset=off.copy(),family=family,cov_struct=sm.cov_struct.Stationary(max_lag=L,grid=grid))
                    for typ,cov in zip(('robust','naive','bias_reduced'),(rob,naive,bc)):
                        if comparable:
                            fit=model.fit(start_params=b.copy(),maxiter=500,ctol=1e-11,cov_type=typ)
                            assert fit.converged
                            for aa,bb in [(fit.params,b),(fit.scale,scale),(fit.cov_params(),cov),(model.cov_struct.dep_params[1:],r[1:])]:
                                np.testing.assert_allclose(aa,bb,atol=3e-9,rtol=3e-8)
                            direct+=1
                        D=x*mu[:,None]; phi=scale*1.15; ql=-.5*family.deviance(y,mu,scale=phi)
                        tr=np.trace((D.T@D/phi)@cov); trind=np.trace((D.T@(D/family.variance(mu)[:,None])/phi)@cov)
                        qics.extend([[ql,-2*ql+2*tr,-2*ql+2*p,tr],[ql,-2*ql+2*trind,-2*ql+2*p,trind]])
                    extra=rng.normal(size=(n,1)); D=np.column_stack((x,extra))*(mu/np.sqrt(family.variance(mu)))[:,None]
                    z=(y-mu)/np.sqrt(family.variance(mu)); B=np.zeros((p+1,p+1)); S=[]
                    for c,d in zip(cs,ds):
                        R=np.where(d<=L,r[np.minimum(d,L)],0.); B+=D[c].T@np.linalg.solve(R,D[c]); S.append(D[c].T@np.linalg.solve(R,z[c]))
                    S=np.array(S); U=S[:,-1]-S[:,:p]@np.linalg.solve(B[:p,:p],B[:p,-1]); stat=U.sum()**2/np.dot(U,U); score=[stat,chi2.sf(stat,1)]
                    if comparable:
                        full=sm.GEE(y,np.column_stack((x,extra)),g,time=t[:,None],offset=off.copy(),family=family,cov_struct=sm.cov_struct.Stationary(max_lag=L,grid=grid))
                        st=full.compare_score_test(fit); np.testing.assert_allclose([st['statistic'],st['p-value']],score,rtol=3e-7,atol=2e-9); scorechecks+=1
                cases.append((fam,weighted,param,y,x,g,t,off,w,L,grid,floor,ref,qics,extra,score))
    with (ROOT/'test/fixtures/gee_stationary_extended_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,weighted,param,y,x,g,t,off,w,L,grid,floor,ref,qics,extra,score in cases:
            n,p=x.shape; write(f,[fam,int(weighted),n,p,L,int(grid),param,floor])
            for i in range(n): write(f,[g[i],t[i],y[i],off[i],w[i],*x[i]])
            b,mu,raw,r,counts,gc,shrink,scale,ps,rob,naive,bc,_,_=ref
            write(f,[scale,ps,shrink]);
            for a in (b,mu,raw,r,counts,gc,rob,naive,bc):write(f,a)
            if not weighted:
                for a in qics:write(f,a)
                write(f,extra);write(f,score)
    print(f'{len(cases)} datasets; {direct} direct upstream fits; {scorechecks} upstream score tests; {projections} projected correlations')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
