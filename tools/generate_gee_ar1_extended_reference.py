#!/usr/bin/env python3
"""Grid AR(1) GEE for four log-link families: dense roots and upstream checks."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.stats import gamma, invgauss, nbinom, norm
import statsmodels.api as sm
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
FAMILIES = (sm.families.Gamma, sm.families.InverseGaussian,
            sm.families.NegativeBinomial, sm.families.Tweedie)


def dense(y, x, groups, off, w, family, fam):
    """Independent estimating equations using dense AR(1) inverse matrices."""
    n, p = x.shape
    clusters = [np.flatnonzero(groups == k) for k in np.unique(groups)]
    distances = [np.abs(np.arange(len(c))[:, None]-np.arange(len(c))) for c in clusters]
    def calc(beta, rho):
        mu = np.exp(x@beta+off)
        v = family.variance(mu)
        z = (y-mu)/np.sqrt(v)
        d = x*(mu/np.sqrt(v)*np.sqrt(w))[:, None]
        wz = np.sqrt(w)*z
        B, S, lag0, lag1 = [], [], 0., 0.
        for c, dist in zip(clusters, distances):
            R = rho**dist
            B.append(d[c].T@np.linalg.solve(R, d[c]))
            S.append(d[c].T@np.linalg.solve(R, wz[c]))
            if len(c)>1:
                pairw = np.sqrt(w[c[:-1]]*w[c[1:]])
                lag1 += np.average(z[c[:-1]]*z[c[1:]], weights=pairw)
                lag0 += np.average(z[c]**2, weights=w[c])
        scale = 1. if fam==2 else np.average(z*z, weights=w)*n/(n-p)
        return mu, np.array(B), np.array(S), scale, lag1/lag0
    b0 = np.linalg.lstsq(x, np.log(np.maximum(y,.1*y.mean()))-off,rcond=None)[0]
    b0 = root(lambda b: calc(b,0.)[2].sum(axis=0), b0, tol=1e-11).x
    sol = root(lambda u: np.r_[calc(u[:-1],u[-1])[2].sum(axis=0),
                            u[-1]-calc(u[:-1],u[-1])[-1]], np.r_[b0,0.],tol=1e-11)
    b,rho=sol.x[:-1],sol.x[-1]
    mu,B,S,scale,rnew=calc(b,rho)
    assert np.linalg.norm(S.sum(axis=0))<2e-8 and abs(rho-rnew)<1e-10 and abs(rho)<.95
    bread=B.sum(axis=0); inv=np.linalg.inv(bread)
    corrected=np.array([np.linalg.solve(bread-bg,sg) for bg,sg in zip(B,S)])
    return b,mu,rho,scale,inv@S.T@S@inv.T,scale*inv,corrected.T@corrected


def write(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a,order='F'))+'\n')


def main():
    rng=np.random.default_rng(415)
    cases=[]; direct=0; score_checks=0; qic_checks=0
    for fam in range(4):
        for rep in range(6):
            p=2+rep%2
            sizes=rng.integers(2,8,size=24)
            sizes[::8]=1
            n=int(sizes.sum())
            g=np.repeat(np.arange(len(sizes))*17-73,sizes)
            within=np.concatenate([np.arange(k) for k in sizes])
            x=np.column_stack([np.ones(n),rng.uniform(-1,1,(n,p-1))])
            off=rng.normal(0,.09,n)
            eta=x@np.array([.2,.3,-.2][:p])+off
            mean=np.exp(eta)
            rtarget=(-.5,-.2,0.,.3,.55,.75)[rep]
            errors=rng.normal(size=n)
            cursor=0
            for size in sizes:
                for i in range(cursor+1,cursor+size):
                    errors[i]=rtarget*errors[i-1]+np.sqrt(1-rtarget**2)*errors[i]
                cursor+=size
            prob=norm.cdf(errors)
            param=1.
            if fam==0:
                phi=.25
                y=gamma.ppf(prob,1/phi,scale=mean*phi)
            elif fam==1:
                phi=.20
                y=invgauss.ppf(prob,phi*mean,scale=1/phi)
            elif fam==2:
                param=[.08,.2,.35,.6,1.1,1.7][rep]
                y=nbinom.ppf(prob,1/param,1/(1+param*mean))
                if rep==5: y*=.75
            else:
                param=[1.1,1.25,1.4,1.55,1.7,1.9][rep]
                phi=.6
                # Correlated compound-Poisson means, including exact zero responses.
                m=mean*np.exp(.5*errors-.125)
                count=rng.poisson(m**(2-param)/(phi*(2-param)))
                y=np.zeros(n); nz=count>0
                y[nz]=rng.gamma(count[nz]*(2-param)/(param-1),phi*(param-1)*m[nz]**(param-1))
            family=FAMILIES[fam](link=sm.families.links.Log(),**({'alpha':param} if fam==2 else
                    {'var_power':param} if fam==3 else {}))
            # Interleave clusters without changing their internal temporal order.
            if rep%2:
                perm=np.lexsort((g,within)); y,x,g,off=y[perm],x[perm],g[perm],off[perm]
            for weighted in (False,True):
                w=np.exp(rng.uniform(-.7,.7,n)) if weighted else np.ones(n)
                ref=dense(y,x,g,off,w,family,fam)
                b,mu,rho,scale,rob,naive,bc=ref
                qic=[]; extra=None; score=None
                if not weighted:
                    cov=sm.cov_struct.Autoregressive(grid=True)
                    model=sm.GEE(y,x,g,offset=off.copy(),family=family,cov_struct=cov)
                    # Test upstream's iterative update and all three covariance choices.
                    for covtype,expected in zip(('robust','naive','bias_reduced'),(rob,naive,bc)):
                        fit=model.fit(start_params=b.copy(),maxiter=300,ctol=1e-11,cov_type=covtype)
                        assert fit.converged
                        for actual,want in [(fit.params,b),(fit.fittedvalues,mu),(cov.dep_params,rho),
                                            (fit.scale,scale),(fit.cov_params(),expected)]:
                            np.testing.assert_allclose(actual,want,atol=2e-9,rtol=2e-8)
                        direct+=1
                        phi=scale*1.15
                        D=x*mu[:,None]
                        ql=-.5*family.deviance(y,mu,scale=phi)
                        tr=np.trace((D.T@D/phi)@expected)
                        trind=np.trace((D.T@(D/family.variance(mu)[:,None])/phi)@expected)
                        qic.extend([[ql,-2*ql+2*tr,-2*ql+2*p,tr],
                                    [ql,-2*ql+2*trind,-2*ql+2*p,trind],
                                    [*model.qic(b,phi,expected,n_step=257),tr]])
                        qic_checks+=1
                    extra=rng.normal(size=(n,1))
                    fullcov=sm.cov_struct.Autoregressive(grid=True); fullcov.dep_params=rho
                    full=sm.GEE(y,np.column_stack((x,extra)),g,offset=off.copy(),family=family,
                                cov_struct=fullcov,update_dep=False)
                    st=full.compare_score_test(fit)
                    score=[st['statistic'],st['p-value']]
                    R=np.zeros((1,p+1)); R[0,-1]=1.
                    constrained=sm.GEE(y,np.column_stack((x,extra)),g,offset=off-.17*extra[:,0],
                                family=family,cov_struct=fullcov,update_dep=False,constraint=(R,np.array([.17])))
                    cr=constrained.fit(ctol=1e-11,maxiter=300)
                    assert cr.converged
                    np.testing.assert_allclose(cr.params,np.r_[b,.17],atol=2e-9,rtol=2e-8)
                    np.testing.assert_allclose(cr.cov_robust[:p,:p],rob,atol=2e-9,rtol=2e-8)
                    np.testing.assert_allclose(constrained.score_test_results['statistic'],score[0],rtol=2e-7,atol=1e-9)
                    score_checks+=1
                cases.append((fam,weighted,param,y,x,g,off,w,ref,qic,extra,score))
    with (ROOT/'test/fixtures/gee_ar1_extended_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,weighted,param,y,x,g,off,w,ref,qic,extra,score in cases:
            n,p=x.shape
            write(f,[fam,int(weighted),n,p,param])
            for i in range(n): write(f,[g[i],y[i],off[i],w[i],*x[i]])
            b,mu,rho,scale,rob,naive,bc=ref
            write(f,[rho,scale]);write(f,b);write(f,mu)
            for a in (rob,naive,bc): write(f,a)
            if not weighted:
                for a in qic: write(f,a)
                write(f,extra);write(f,score)
    print(f'PASS: {len(cases)} dense references; {direct} upstream fits; {qic_checks} upstream QIC checks; '
          f'{score_checks} score and constrained comparisons')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
