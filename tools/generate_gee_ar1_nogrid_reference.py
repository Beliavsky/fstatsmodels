#!/usr/bin/env python3
"""Independent dense references for irregular AR(1) GEE; upstream compatibility checks.

The association equation is from statsmodels Autoregressive(grid=False).
The documented distance correlation and the 0.14.6 implementation's index
correlation are checked separately. Run with statsmodels 0.14.6 and SciPy.
"""
from pathlib import Path
import numpy as np
import statsmodels.api as sm
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import norm, gamma, invgauss, nbinom, poisson, chi2
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]


def reference(y, x, g, time, off, w, family, unit_scale, compat, extra):
    n,p=x.shape
    clusters=[np.flatnonzero(g==k) for k in np.unique(g)]
    dt=[np.abs(time[c,None]-time[c][None,:]) for c in clusters]
    distance=[]; ii=[]; jj=[]
    for c, d in zip(clusters,dt):
        i,j=np.tril_indices(len(c),-1)
        distance.extend(d[i,j]); ii.extend(c[i]); jj.extend(c[j])
    distance=np.array(distance); ii=np.array(ii); jj=np.array(jj)
    rd=[np.abs(np.arange(len(c))[:,None]-np.arange(len(c))[None,:]) if compat else d
        for c,d in zip(clusters,dt)]
    def moments(beta):
        eta=x@beta+off
        mu=family.link.inverse(eta)
        v=family.variance(mu)
        deriv=family.link.inverse_deriv(eta)
        z=(y-mu)/np.sqrt(v)
        D=x*(deriv/np.sqrt(v)*np.sqrt(w))[:,None]
        return mu,z,D,deriv,v
    def update(z,old):
        weights=np.ones(len(distance)) if old==0 else 1/(-np.expm1(2*distance*np.log(old)))
        weights/=weights.sum()
        prev=z[jj]; cur=z[ii]
        def fun(r):
            q=r**distance
            return np.dot(weights, q*(prev*prev*q-2*prev*cur))
        def grad(r):
            q=r**distance
            return np.dot(weights, distance*q*prev*(q*prev-cur))
        # Independent bounded optimizer, followed by a derivative root.
        fit=minimize_scalar(fun,method='bounded',bounds=(1e-12,1-1e-7),options={'xatol':1e-14})
        r=fit.x
        if fun(r)>=0 or r<1e-8: return 0.
        assert r<.99999, r
        lo=max(1e-14,r-1e-4); hi=min(1-1e-8,r+1e-4)
        assert grad(lo)<=0<=grad(hi), (r,grad(lo),grad(hi))
        return brentq(grad,lo,hi,xtol=5e-15)
    def matrix(beta,rho,design=None):
        mu,z,D,deriv,v=moments(beta)
        if design is not None: D=design*(deriv/np.sqrt(v)*np.sqrt(w))[:,None]
        B=[]; S=[]
        for c,d in zip(clusters,rd):
            R=rho**d
            B.append(D[c].T@np.linalg.solve(R,D[c]))
            S.append(D[c].T@np.linalg.solve(R,z[c]*np.sqrt(w[c])))
        return mu,z,np.array(B),np.array(S),deriv,v
    b=sm.GLM(y,x,offset=off,family=family,var_weights=w).fit().params
    rho=0.
    for _ in range(500):
        mu,z,B,S,_,_=matrix(b,rho)
        delta=np.linalg.solve(B.sum(axis=0),S.sum(axis=0))
        b=b+delta
        rnew=update(moments(b)[1],rho)
        if max(np.max(abs(delta)),abs(rnew-rho))<2e-12:
            rho=rnew; break
        rho=rnew
    else: raise RuntimeError('reference iteration did not converge')
    mu,z,B,S,deriv,v=matrix(b,rho)
    bread=B.sum(axis=0); inv=np.linalg.inv(bread)
    assert np.max(abs(S.sum(axis=0)))<1e-7
    scale=1. if unit_scale else np.average(z*z,weights=w)*n/(n-p)
    rob=inv@S.T@S@inv.T
    naive=scale*inv
    corrected=np.array([np.linalg.solve(bread-bg,sg) for bg,sg in zip(B,S)])
    bc=corrected.T@corrected
    full=np.column_stack((x,extra))
    _,_,Bf,Sf,_,_=matrix(b,rho,full)
    h=Bf.sum(axis=0)
    direction=np.r_[-np.linalg.solve(h[:p,:p],h[:p,p]),1.]
    scores=Sf@direction
    statistic=scores.sum()**2/np.dot(scores,scores)
    phi=scale*1.15
    ql=-.5*family.deviance(y,mu,scale=phi)
    D=x*deriv[:,None]
    qic=[]
    for cov in (rob,naive,bc):
        tr=np.trace((D.T@D/phi)@cov)
        qic.append([ql,-2*ql+2*tr,-2*ql+2*p,tr])
    return b,mu,rho,scale,rob,naive,bc,statistic,chi2.sf(statistic,1),qic


def write(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a,order='F'))+'\n')


def main():
    rng=np.random.default_rng(419)
    families=['gaussian','binomial','poisson','gamma','inverse_gaussian','negative_binomial','tweedie']
    cases=[]; direct=0; zero=0; positive=0; direct_score=0; upstream_bracket_failures=0
    for fam in range(7):
        for rep in range(4):
            p=2+rep%2
            sizes=rng.integers(3,8,size=32); sizes[::11]=1
            n=int(sizes.sum()); g=np.repeat(np.arange(len(sizes))*13-51,sizes)
            time=np.concatenate([np.r_[0.,np.cumsum(rng.uniform(.35,2.2,k-1))] for k in sizes])
            within=np.concatenate([np.arange(k) for k in sizes])
            x=np.column_stack((np.ones(n),rng.uniform(-1,1,(n,p-1))))
            off=rng.normal(0,.08,n); eta=x@np.array([.3,.35,-.2][:p])+off
            e=rng.normal(size=n); cursor=0
            for k in sizes:
                for i in range(cursor+1,cursor+k):
                    r=-.65 if rep==1 else .72**(time[i]-time[i-1])
                    e[i]=r*e[i-1]+np.sqrt(1-r*r)*e[i]
                cursor+=k
            prob=norm.cdf(e); mu=np.exp(eta); a=.45; power=1.5
            if fam==0: family=sm.families.Gaussian(); y=eta+.65*e
            elif fam==1:
                family=sm.families.Binomial(); y=(prob<family.link.inverse(eta)).astype(float)
            elif fam==2: family=sm.families.Poisson(); y=poisson.ppf(prob,mu)
            elif fam==3:
                family=sm.families.Gamma(link=sm.families.links.Log()); y=gamma.ppf(prob,4,scale=mu/4)
            elif fam==4:
                family=sm.families.InverseGaussian(link=sm.families.links.Log()); y=invgauss.ppf(prob,.2*mu,scale=5.)
            elif fam==5:
                family=sm.families.NegativeBinomial(alpha=a); y=nbinom.ppf(prob,1/a,1/(1+a*mu))
            else:
                power=[1.15,1.4,1.6,1.85][rep]; family=sm.families.Tweedie(var_power=power)
                m=mu*np.exp(.6*e-.18); phi=.2
                count=rng.poisson(m**(2-power)/(phi*(2-power)))
                y=np.zeros(n); nz=count>0
                y[nz]=rng.gamma(count[nz]*(2-power)/(power-1),phi*(power-1)*m[nz]**(power-1))
            if rep%2:
                perm=np.lexsort((g,within)); y,x,g,off,time=y[perm],x[perm],g[perm],off[perm],time[perm]
            # For the final replicate verify the existing supplementary precision weighting.
            weighted=rep==3
            w=np.exp(rng.uniform(-.6,.6,n)) if weighted else np.ones(n)
            extra=rng.normal(size=n)
            for compat in (False,True):
                ref=reference(y,x,g,time,off,w,family,fam in (1,2,5),compat,extra)
                b,mean,rho,scale,rob,naive,bc,stat,pvalue,qic=ref
                zero+=rho==0; positive+=rho>0
                if compat and not weighted:
                    cov=sm.cov_struct.Autoregressive(grid=False)
                    model=sm.GEE(y,x,g,time=time,offset=off.copy(),family=family,cov_struct=cov)
                    for kind,expected in zip(('robust','naive','bias_reduced'),(rob,naive,bc)):
                        try:
                            fit=model.fit(start_params=b.copy(),maxiter=300,ctol=1e-9,cov_type=kind)
                        except ValueError as exc:
                            if 'unable to find right bracket' not in str(exc): raise
                            upstream_bracket_failures+=1
                            continue
                        assert fit.converged,(fam,rep,kind)
                        for actual,want in [(fit.params,b),(fit.fittedvalues,mean),(cov.dep_params,rho),
                                            (fit.scale,scale),(fit.cov_params(),expected)]:
                            np.testing.assert_allclose(actual,want,rtol=3e-6,atol=3e-7)
                        direct+=1
                    # The score comparison only needs the fixed association and
                    # independently verified restricted mean; no association update.
                    fixed=sm.cov_struct.Autoregressive(grid=False); fixed.dep_params=rho
                    fit=sm.GEE(y,x,g,time=time,offset=off.copy(),family=family,cov_struct=fixed,
                               update_dep=False).fit(start_params=b.copy(),ctol=1e-11,maxiter=100)
                    fullcov=sm.cov_struct.Autoregressive(grid=False); fullcov.dep_params=rho
                    full=sm.GEE(y,np.column_stack((x,extra)),g,time=time,offset=off.copy(),family=family,
                                cov_struct=fullcov,update_dep=False)
                    st=full.compare_score_test(fit)
                    np.testing.assert_allclose(st['statistic'],stat,atol=3e-6,rtol=3e-6); direct_score+=1
                cases.append((fam,weighted,compat,n,p,a,power,y,x,g,time,off,w,extra,ref))
    path=ROOT/'test/fixtures/gee_ar1_nogrid_reference.dat'
    with path.open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,weighted,compat,n,p,a,power,y,x,g,time,off,w,extra,ref in cases:
            write(f,[fam,int(weighted),int(compat),n,p,a,power])
            for i in range(n): write(f,[g[i],time[i],y[i],off[i],w[i],extra[i],*x[i]])
            b,mean,rho,scale,rob,naive,bc,stat,pvalue,qic=ref
            write(f,[rho,scale]);write(f,b);write(f,mean)
            for mat in (rob,naive,bc): write(f,mat)
            write(f,[stat,pvalue])
            for values in qic: write(f,values)
    print(f'PASS: {len(cases)} dense cases; {direct} direct upstream fits; {direct_score} upstream score tests; '
          f'{positive} positive and {zero} zero associations; {upstream_bracket_failures} upstream bracket failures')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
