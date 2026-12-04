#!/usr/bin/env python3
"""Noncanonical Gaussian/binomial GEE, independent dense equations and statsmodels checks."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.stats import norm
import warnings
from statsmodels.tools.sm_exceptions import DomainWarning
import statsmodels.api as sm
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
LINKS = (sm.families.links.Log, sm.families.links.InversePower,
         sm.families.links.Probit, sm.families.links.CLogLog)

def make_family(f):
    return (sm.families.Gaussian if f<2 else sm.families.Binomial)(link=LINKS[f]())


def dense(y, x, g, off, w, f, spec, init):
    family = make_family(f)
    n, p = x.shape
    clusters = [np.flatnonzero(g == k) for k in np.unique(g)]
    pairs = [(i, j) for c in clusters for k, i in enumerate(c) for j in c[:k]]
    pw = np.array([np.sqrt(w[i]*w[j]) for i, j in pairs])
    lower = -1/(max(map(len, clusters))-1)+1e-6
    fixed = spec in (0, 2, 3, 5)
    rho0 = 0.0 if spec in (0, 2) else 0.23
    right = spec in (5, 6)

    def calc(b, rho):
        eta = x@b + off
        mu = family.link.inverse(eta)
        v = family.variance(mu)
        z = (y-mu)/np.sqrt(v)
        d = x*(family.link.inverse_deriv(eta)/np.sqrt(v))[:, None]
        B, S = [], []
        for c in clusters:
            R = np.eye(len(c))*(1-rho)+rho
            H = np.diag(np.sqrt(w[c]))
            M = np.linalg.solve(R, np.diag(w[c])) if right else H@np.linalg.solve(R,H)
            B.append(d[c].T@M@d[c]); S.append(d[c].T@M@z[c])
        scale = np.sum(w*z*z)/sum(w)*n/(n-p)
        rnew = rho0 if fixed else np.clip(np.dot(pw,[z[i]*z[j] for i,j in pairs]) /
                         sum(pw)/scale/(1-p/len(pairs)),lower,1-1e-6)
        return mu,np.asarray(B),np.asarray(S),scale,rnew

    b0 = init.copy()
    b = root(lambda b: calc(b,0)[2].sum(axis=0), b0, tol=1e-11).x
    if fixed:
        rho = rho0
        b = root(lambda b: calc(b,rho)[2].sum(axis=0),b,tol=1e-11).x
    else:
        r0 = calc(b,0)[-1]
        sol = root(lambda u: np.r_[calc(u[:-1],u[-1])[2].sum(axis=0),
                                  u[-1]-calc(u[:-1],u[-1])[-1]],np.r_[b,r0],tol=1e-11)
        b,rho=sol.x[:-1],sol.x[-1]
    mu,B,S,scale,rnew=calc(b,rho)
    assert np.linalg.norm(S.sum(axis=0))<1e-7 and abs(rho-rnew)<1e-10
    bread=B.sum(axis=0); inv=np.linalg.inv(bread)
    robust=inv@S.T@S@inv.T
    if f>=2: scale=1.0
    naive=scale*inv
    bc=np.array([np.linalg.solve(bread-bg,sg) for bg,sg in zip(B,S)])
    return b,mu,rho,scale,robust,naive,bc.T@bc


def write(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a,order='F'))+'\n')


def main():
    rng=np.random.default_rng(420)
    cases=[]; direct=0; qic_checks=0; score_checks=0
    for fam in range(4):
        for spec in range(7):
            for rep in range(3):
                sizes=rng.integers(4,8,size=32); n=int(sum(sizes)); p=3
                g=np.repeat(np.arange(len(sizes))*13-70,sizes)
                x=np.column_stack([np.ones(n),rng.uniform(-1,1,(n,2))])
                off=rng.normal(0,.025,n)
                if fam==0:
                    init=np.array([.15,.35,-.22])
                    mu=np.exp(x@init+off)
                    y=mu+np.repeat(rng.normal(0,.24,len(sizes)),sizes)+rng.normal(0,.42,n)
                elif fam==1:
                    init=np.array([.85,.16,-.09])
                    if rep==1: init=-init
                    if rep==2:
                        x[:,1]=np.repeat(rng.choice([-1.,1.],len(sizes)),sizes)*rng.uniform(.8,1.2,n)
                        init=np.array([.04,.8,.06])
                    mu=1/(x@init+off)
                    y=mu+np.repeat(rng.normal(0,.07,len(sizes)),sizes)+rng.normal(0,.14,n)
                else:
                    init=np.array([-.3,.5,-.32])
                    eta=x@init+off+np.repeat(rng.normal(0,.45,len(sizes)),sizes)
                    mu=make_family(fam).link.inverse(eta)
                    y=(rng.random(n)<mu).astype(float)
                w=np.ones(n) if spec<2 else np.exp(rng.uniform(-.6,.6,n))
                # One fixed precision case uses cluster-constant weights,
                # for which the upstream right-weight equation is identical.
                if spec==3:
                    w=np.repeat(np.exp(rng.uniform(-.6,.6,len(sizes))),sizes)
                perm=rng.permutation(n); y,x,g,off,w=y[perm],x[perm],g[perm],off[perm],w[perm]
                ref=dense(y,x,g,off,w,fam,spec,init)
                b,mu,rho,scale,rob,naive,bc=ref
                family=make_family(fam)
                qic=[]; extra=None; score=None
                if spec<2 or spec in (2,3,5,6):
                    cov=sm.cov_struct.Independence() if spec in (0,2) else sm.cov_struct.Exchangeable()
                    if spec>=2: cov.dep_params=rho
                    model=sm.GEE(y,x,g,offset=off.copy(),weights=w if spec>=2 else None,
                                 family=family,cov_struct=cov,update_dep=spec<2)
                    fit=model.fit(start_params=b.copy(),ctol=1e-11,maxiter=300)
                    assert fit.converged
                    np.testing.assert_allclose(fit.params,b,rtol=2e-8,atol=1e-9)
                    np.testing.assert_allclose(fit.scale,scale,rtol=2e-8,atol=1e-9)
                    if spec<4:
                        np.testing.assert_allclose(fit.cov_robust,rob,rtol=2e-8,atol=1e-10)
                        np.testing.assert_allclose(fit.cov_naive,naive,rtol=2e-8,atol=1e-10)
                    if spec<2:
                        np.testing.assert_allclose(cov.dep_params if spec==1 else 0,rho,rtol=2e-8,atol=1e-10)
                        fitbc=model.fit(start_params=b.copy(),ctol=1e-11,maxiter=300,cov_type='bias_reduced')
                        np.testing.assert_allclose(fitbc.cov_robust_bc,bc,rtol=2e-8,atol=1e-10)
                        # Both analytical and upstream trapezoidal QIC at same means.
                        D=x*family.link.inverse_deriv(x@b+off)[:,None]; v=family.variance(mu); phi=scale*1.15
                        ql=-.5*family.deviance(y,mu,scale=phi)
                        for cv in (rob,naive,bc):
                            tr=np.trace((D.T@D/phi)@cv)
                            trind=np.trace((D.T@(D/v[:,None])/phi)@cv)
                            approx=model.qic(b,phi,cv,n_step=257)
                            qic.extend([[ql,-2*ql+2*tr,-2*ql+2*p,tr],
                                        [ql,-2*ql+2*trind,-2*ql+2*p,trind],
                                        [*approx,tr]])
                            qic_checks+=1
                        extra=np.random.default_rng(420000+100*fam+10*spec+rep).normal(size=(n,1))
                        fullcov=sm.cov_struct.Independence() if spec==0 else sm.cov_struct.Exchangeable()
                        fullcov.dep_params=rho
                        full=sm.GEE(y,np.column_stack((x,extra)),g,offset=off.copy(),family=family,
                                    cov_struct=fullcov,update_dep=False)
                        st=full.compare_score_test(fitbc)
                        score=[st['statistic'],st['p-value']]
                        # Same null model written as a nonzero restriction on an added slope.
                        R=np.array([[0.,0.,0.,1.]])
                        constrained=sm.GEE(y,np.column_stack((x,extra)),g,offset=off-.17*extra[:,0],
                            family=family,cov_struct=fullcov,update_dep=False,constraint=(R,np.array([.17])))
                        cr=constrained.fit(start_params=constrained.constraint.lhs0.T@np.r_[b,.17],ctol=1e-11,maxiter=300,cov_type='robust')
                        assert cr.converged
                        np.testing.assert_allclose(cr.params,np.r_[b,.17],rtol=2e-8,atol=1e-9)
                        np.testing.assert_allclose(cr.cov_robust[:p,:p],rob,rtol=2e-8,atol=1e-10)
                        np.testing.assert_allclose(constrained.score_test_results['statistic'],score[0],rtol=2e-7)
                        score_checks+=1
                    direct+=1
                cases.append((fam,spec,rep,y,x,g,off,w,init,ref,qic,extra,score))
    with (ROOT/'test/fixtures/gee_links_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,spec,rep,y,x,g,off,w,init,ref,qic,extra,score in cases:
            n,p=x.shape
            write(f,[fam,spec,rep,n,p])
            write(f,init)
            for i in range(n): write(f,[g[i],y[i],off[i],w[i],*x[i]])
            b,mu,rho,scale,rob,naive,bc=ref
            write(f,[rho,scale]);write(f,b);write(f,mu)
            for a in (rob,naive,bc): write(f,a)
            if spec<2:
                for a in qic: write(f,a)
                write(f,extra);write(f,score)
    print(f'PASS: {len(cases)} dense references; {direct} upstream fits; {qic_checks} upstream QIC checks; {score_checks} score and constrained comparisons')

if __name__=='__main__':
    warnings.filterwarnings("ignore", category=DomainWarning)
    with threadpool_limits(limits=1): main()
