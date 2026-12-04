#!/usr/bin/env python3
"""Independent dense nested GEE equations and upstream comparisons for log-link families."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from scipy.stats import gamma, invgauss, nbinom, norm, chi2
import statsmodels.api as sm
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
FAMILIES = (sm.families.Gamma, sm.families.InverseGaussian,
            sm.families.NegativeBinomial, sm.families.Tweedie)


def dense(y, x, labels, off, w, family, fam, floor):
    """Enumerate pairs explicitly and solve dense cluster precision equations."""
    n, p = x.shape
    k = labels.shape[1]
    clusters = [np.flatnonzero(labels[:, 0] == g) for g in np.unique(labels[:, 0])]
    depths, pairs = [], []
    for c in clusters:
        depth = np.cumprod(labels[c, None, :] == labels[None, c, :], axis=2).sum(axis=2)
        i, j = np.tril_indices(len(c), -1)
        depths.append(depth)
        pairs.extend(zip(c[i], c[j], depth[i, j]))
    ii, jj, lev = np.asarray(pairs).T
    counts = np.bincount(lev, minlength=k+1)[1:]
    wn = w / w.mean()
    pairw = np.sqrt(wn[ii]*wn[jj])
    def moments(beta):
        mu = np.exp(x@beta+off)
        v = family.variance(mu)
        z = (y-mu)/np.sqrt(v)
        d = x*(mu/np.sqrt(v)*np.sqrt(wn))[:, None]
        pearson = np.dot(wn,z*z)/(n-p)
        raw = np.zeros(k)
        prev = 0.
        for l in range(k):
            m = lev==l+1
            if m.any():
                cur = np.average(z[ii[m]]*z[jj[m]], weights=pairw[m])
                raw[l] = cur-prev
                prev = cur
        vc = np.maximum(raw,0.)
        projected = vc.sum()>(1-floor)*pearson
        if projected:
            vc *= (1-floor)*pearson/vc.sum()
        return mu,v,z,d,pearson,raw,vc,vc/pearson,projected
    def calc(beta, independent=False):
        mu,v,z,d,pearson,raw,vc,rho,proj = moments(beta)
        if independent: rho=np.zeros(k)
        wz=np.sqrt(wn)*z
        B,S=[],[]
        for c,depth in zip(clusters,depths):
            R=np.r_[0.,np.cumsum(rho)][depth]
            np.fill_diagonal(R,1.)
            rd=np.linalg.solve(R,np.column_stack((d[c],wz[c])))
            B.append(d[c].T@rd[:,:p]); S.append(d[c].T@rd[:,p])
        return np.array(B),np.array(S)
    b0=np.linalg.lstsq(x,np.log(np.maximum(y,.1*y.mean()))-off,rcond=None)[0]
    b0=root(lambda b:calc(b,True)[1].sum(axis=0),b0,tol=1e-11).x
    sol=root(lambda b:calc(b)[1].sum(axis=0),b0,tol=1e-11)
    b=sol.x
    B,S=calc(b)
    assert np.linalg.norm(S.sum(axis=0))<2e-8,(fam,sol.message)
    mu,v,z,d,ps,raw,vc,rho,proj=moments(b)
    scale=1. if fam==2 else ps
    bread=B.sum(axis=0); inv=np.linalg.inv(bread)
    corrected=np.array([np.linalg.solve(bread-bg,sg) for bg,sg in zip(B,S)])
    return b,mu,rho,scale,inv@S.T@S@inv.T,scale*inv/w.mean(),corrected.T@corrected,raw,vc,ps,counts,proj


def write(f,a):
    f.write(' '.join(format(float(v),'.17g') for v in np.ravel(a,order='F'))+'\n')


def main():
    rng=np.random.default_rng(416)
    cases=[]; direct=score_checks=qic_checks=0; projected=0; redundant=0
    for fam in range(4):
        for rep in range(6):
            p=2+rep%2
            k=2+rep%2
            labels=[]
            for g in range(28):
                if g%13==0:
                    labels.append([g]+[1000*g]*(k-1)); continue
                for j in range(2+g%2):
                    if k==2:
                        labels.extend([[g,j]]*int(rng.integers(2,5)))
                    else:
                        for l in range(2):
                            labels.extend([[g,j,10*j+l]]*int(rng.integers(2,4)))
            labels=np.asarray(labels,dtype=int); n=len(labels)
            if rep==4: labels[:,-1]=np.arange(n)  # no pairs at deepest level
            if rep==5: labels[:,-1]%=2  # locally reused labels in different parents
            floor=.35 if rep==3 else 1e-6
            x=np.column_stack([np.ones(n),rng.uniform(-1,1,(n,p-1))])
            off=rng.normal(0,.08,n)
            mean=np.exp(x@np.array([.3,.25,-.18][:p])+off)
            err=np.sqrt(.55)*rng.normal(size=n)
            for l in range(k):
                _,ix=np.unique(labels[:,:l+1],axis=0,return_inverse=True)
                err+=np.sqrt(.45/k)*rng.normal(size=ix.max()+1)[ix]
            prob=norm.cdf(err)
            param=1.
            if fam==0: y=gamma.ppf(prob,4.,scale=mean*.25)
            elif fam==1: y=invgauss.ppf(prob,.2*mean,scale=5.)
            elif fam==2:
                param=[.08,.2,.35,.6,1.1,1.7][rep]
                y=nbinom.ppf(prob,1/param,1/(1+param*mean))
                if rep==5: y*=.75
            else:
                param=[1.1,1.25,1.4,1.55,1.7,1.9][rep]
                phi=.6; m=mean*np.exp(.6*err-.18)
                count=rng.poisson(m**(2-param)/(phi*(2-param)))
                y=np.zeros(n); nz=count>0
                y[nz]=rng.gamma(count[nz]*(2-param)/(param-1),phi*(param-1)*m[nz]**(param-1))
            family=FAMILIES[fam](link=sm.families.links.Log(),**({'alpha':param} if fam==2 else
                    {'var_power':param} if fam==3 else {}))
            perm=rng.permutation(n); y,x,labels,off=y[perm],x[perm],labels[perm],off[perm]
            g=labels[:,0]
            for weighted in (False,True):
                w=np.exp(rng.uniform(-.7,.7,n)) if weighted else np.ones(n)
                ref=dense(y,x,labels,off,w,family,fam,floor)
                b,mu,rho,scale,rob,naive,bc,raw,vc,ps,counts,proj=ref
                projected+=int(proj); redundant+=int(np.any(counts==0))
                qic=[]; extra=None; score=None
                comparable=not weighted and rep<4 and not proj and np.all(counts)
                if not weighted:
                    if comparable:
                        cov=sm.cov_struct.Nested()
                        model=sm.GEE(y,x,g,offset=off.copy(),family=family,cov_struct=cov,dep_data=labels[:,1:])
                    for covtype,expected in zip(('robust','naive','bias_reduced'),(rob,naive,bc)):
                        phi=scale*1.15; D=x*mu[:,None]
                        ql=-.5*family.deviance(y,mu,scale=phi)
                        tr=np.trace((D.T@D/phi)@expected)
                        trind=np.trace((D.T@(D/family.variance(mu)[:,None])/phi)@expected)
                        qic.extend([[ql,-2*ql+2*tr,-2*ql+2*p,tr],[ql,-2*ql+2*trind,-2*ql+2*p,trind]])
                        if comparable:
                            fit=model.fit(start_params=b.copy(),maxiter=300,ctol=1e-11,cov_type=covtype)
                            assert fit.converged
                            for actual,want in [(fit.params,b),(fit.fittedvalues,mu),(cov.dep_params,vc),
                                                (fit.scale,scale),(fit.cov_params(),expected)]:
                                np.testing.assert_allclose(actual,want,atol=2e-9,rtol=2e-8)
                            direct+=1
                        qmodel=sm.GEE(y,x,g,offset=off.copy(),family=family)
                        qmodel.update_cached_means(b)
                        qic.append([*qmodel.qic(b,phi,expected,n_step=257),tr])
                        qic_checks+=1
                    # Direct dense nuisance-adjusted robust score using the full design.
                    extra=rng.normal(size=(n,1)); fullx=np.column_stack((x,extra))
                    D=fullx*(mu/np.sqrt(family.variance(mu)))[:,None]
                    z=(y-mu)/np.sqrt(family.variance(mu)); B=np.zeros((p+1,p+1)); S=[]
                    for group in np.unique(g):
                        c=np.flatnonzero(g==group)
                        depth=np.cumprod(labels[c,None,:]==labels[None,c,:],axis=2).sum(axis=2)
                        R=np.r_[0.,np.cumsum(rho)][depth]; np.fill_diagonal(R,1.)
                        B+=D[c].T@np.linalg.solve(R,D[c]); S.append(D[c].T@np.linalg.solve(R,z[c]))
                    S=np.array(S); U=S[:,-1]-S[:,:p]@np.linalg.solve(B[:p,:p],B[:p,-1])
                    stat=U.sum()**2/np.dot(U,U); score=[stat,chi2.sf(stat,1)]
                    if comparable:
                        full=sm.GEE(y,fullx,g,offset=off.copy(),family=family,cov_struct=sm.cov_struct.Nested(),
                                    dep_data=labels[:,1:])
                        st=full.compare_score_test(fit)
                        np.testing.assert_allclose([st['statistic'],st['p-value']],score,rtol=2e-7,atol=2e-9)
                        R=np.zeros((1,p+1)); R[0,-1]=1.
                        cm=sm.GEE(y,fullx,g,offset=off-.17*extra[:,0],family=family,
                                  cov_struct=sm.cov_struct.Nested(),dep_data=labels[:,1:],constraint=(R,np.array([.17])))
                        cr=cm.fit(ctol=1e-11,maxiter=300)
                        assert cr.converged
                        np.testing.assert_allclose(cr.params,np.r_[b,.17],atol=2e-9,rtol=2e-8)
                        np.testing.assert_allclose(cr.cov_robust[:p,:p],rob,atol=2e-9,rtol=2e-8)
                        np.testing.assert_allclose(cm.score_test_results['statistic'],score[0],rtol=2e-7,atol=1e-9)
                        score_checks+=1
                cases.append((fam,weighted,param,y,x,labels,off,w,ref,qic,extra,score,floor))
    # Force the pre-existing positive-independent-variance projection for
    # each of the four new families using otherwise identical weighted data.
    for fam in range(4):
        candidate=max((c for c in cases if c[0]==fam and c[1]),key=lambda c:c[8][2].sum())
        _,weighted,param,y,x,labels,off,w,_,_,_,_,_=candidate
        family=FAMILIES[fam](link=sm.families.links.Log(),**({'alpha':param} if fam==2 else
                    {'var_power':param} if fam==3 else {}))
        floor=.95
        ref=dense(y,x,labels,off,w,family,fam,floor)
        assert ref[-1], 'Residual floor stress case must project the components'
        projected+=1; redundant+=int(np.any(ref[-2]==0))
        cases.append((fam,weighted,param,y,x,labels,off,w,ref,[],None,None,floor))
    with (ROOT/'test/fixtures/gee_nested_extended_reference.dat').open('w') as f:
        f.write(f'{len(cases)}\n')
        for fam,weighted,param,y,x,labels,off,w,ref,qic,extra,score,floor in cases:
            n,p=x.shape; k=labels.shape[1]
            write(f,[fam,int(weighted),n,p,k,param,floor])
            for i in range(n): write(f,[*labels[i],y[i],off[i],w[i],*x[i]])
            b,mu,rho,scale,rob,naive,bc,raw,vc,ps,counts,proj=ref
            write(f,[scale,ps,int(proj)]);write(f,b);write(f,mu)
            for a in (rho,raw,vc,counts,rob,naive,bc):write(f,a)
            if not weighted:
                for a in qic: write(f,a)
                write(f,extra);write(f,score)
    print(f'PASS: {len(cases)} dense references; {direct} upstream fits; {qic_checks} upstream QIC checks; '
          f'{score_checks} upstream score and constrained comparisons; {projected} projected and {redundant} redundant cases')

if __name__=='__main__':
    with threadpool_limits(limits=1): main()
