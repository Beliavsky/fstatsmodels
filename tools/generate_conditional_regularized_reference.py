#!/usr/bin/env python3
"""Independent enumeration references for regularized conditional regressions.

Enumerate subsets/permutations rather than using the Fortran dynamic programs.
Solve the nonsmooth objective using nonnegative positive/negative coefficient
splits in SciPy L-BFGS-B, then polish the selected score equations and verify
all subgradient conditions. Cross-check with statsmodels 0.14.6 when available.
"""
from itertools import combinations, permutations
from pathlib import Path
import warnings
import numpy as np
from scipy.special import logsumexp, gammaln
from scipy.optimize import minimize, root
from statsmodels.discrete.conditional_models import (
    ConditionalLogit, ConditionalPoisson, ConditionalMNLogit,
)

RNG = np.random.default_rng(2492026)
OUT = Path(__file__).resolve().parents[1] / 'test/fixtures/conditional_regularized_reference.dat'


class ExactLikelihood:
    def __init__(self, y, x, groups, offset, model, k):
        self.model, self.k, self.n = model, k, len(y)
        self.d = x.shape[1] * (k-1 if model == 3 else 1)
        self.groups, self.constant, self.used = [], 0., 0
        for label in np.unique(groups):
            ids = np.flatnonzero(groups == label)
            yg, xg, off = y[ids], x[ids], offset[ids]
            m = len(ids)
            if np.all(yg == yg[0]):
                if model == 3:
                    self.constant -= gammaln(m+1)
                continue
            self.used += m
            if model == 2:
                # The conditional Poisson normalizer is a multinomial total.
                stat, bias, total = xg, off, yg.sum()
                observed, obias = yg @ xg, yg @ off
                indicators = np.eye(m)*total
            elif model == 1:
                indicators = np.zeros((len(list(combinations(range(m), yg.sum()))), m))
                for r, ind in enumerate(combinations(range(m), yg.sum())):
                    indicators[r, list(ind)] = 1.
                stat, bias, total = indicators @ xg, indicators @ off, 1
                observed, obias = yg @ xg, yg @ off
            else:
                assignments = np.array(sorted(set(permutations(yg))))
                indicators = (assignments[:, :, None] == np.arange(k)[None, None, :]).astype(float)
                stat = np.concatenate([indicators[:, :, j] @ xg for j in range(1, k)], axis=1)
                observed = np.concatenate([(yg == j) @ xg for j in range(1, k)])
                bias, total, obias = np.zeros(len(stat)), 1, 0.
                self.constant -= gammaln(np.bincount(yg, minlength=k)+1).sum()
            self.groups.append((ids, stat, bias, total, observed, obias, indicators))

    def evaluate(self, beta, predict=False):
        ll = self.constant
        score, info = np.zeros(self.d), np.zeros((self.d, self.d))
        fitted = np.full((self.n, self.k if self.model == 3 else 1), np.nan)
        for ids, stat, bias, total, observed, obias, indicators in self.groups:
            v = stat @ beta + bias
            z = logsumexp(v)
            weights = np.exp(v-z)
            mean = weights @ stat
            xc = stat-mean
            ll += observed @ beta + obias - total*z
            score += observed-total*mean
            info += total*(xc.T*weights) @ xc
            if predict:
                fitted[ids] = np.tensordot(weights, indicators, axes=1).reshape(len(ids), -1)
        return ll, score, info, fitted


def optimum(ev, a, rho, start):
    d, n = ev.d, ev.used
    l1, l2 = a*rho, a*(1-rho)
    def smooth(b):
        ll, score, info, _ = ev.evaluate(b)
        return -ll/n + np.dot(l2,b*b)/2, -score/n+l2*b, info/n+np.diag(l2)
    def split(v):
        f, g, _ = smooth(v[:d]-v[d:])
        return f+np.dot(l1,v[:d]+v[d:]), np.r_[g+l1,-g+l1]
    if rho == 0:
        opt = minimize(lambda b: smooth(b)[:2], start, jac=True, method='BFGS',
                       options={'gtol':1e-10, 'maxiter':1000})
        b = opt.x
        active = np.arange(d)
    else:
        opt = minimize(split, np.r_[np.maximum(start,0),np.maximum(-start,0)],
                       jac=True, method='L-BFGS-B', bounds=[(0,None)]*(2*d),
                       options={'ftol':1e-15,'gtol':1e-10,'maxiter':2000,'maxls':50})
        b = opt.x[:d]-opt.x[d:]
        b[np.abs(b)<1e-7] = 0.
        active = np.flatnonzero(b)
    signs = np.sign(b[active])
    def eq(v):
        trial = b.copy(); trial[active] = v
        _,g,h = smooth(trial)
        return g[active]+l1[active]*signs, h[np.ix_(active,active)]
    if len(active):
        polished = root(eq, b[active], jac=True, tol=1e-11)
        b[active] = polished.x
    _,g,_ = smooth(b)
    err = np.max(np.where(b!=0, np.abs(g+l1*np.sign(b)), np.maximum(np.abs(g)-l1,0)))
    if err>3e-9:
        raise RuntimeError(f'Independent optimality error {err}')
    return b


def refit(ev,b):
    selected=np.flatnonzero(b)
    final=np.zeros_like(b)
    cov=np.zeros((ev.d,ev.d))
    if not len(selected):
        return final,cov
    def evaluate(v):
        final[selected]=v
        ll,g,h,_=ev.evaluate(final)
        return -ll,-g[selected],h[np.ix_(selected,selected)]
    opt=minimize(lambda v:evaluate(v)[:2],b[selected],method='BFGS',jac=True,options={'gtol':1e-9})
    sol=root(lambda v:evaluate(v)[1:],opt.x,jac=True,tol=1e-11)
    _,g,h=evaluate(sol.x)
    if np.max(np.abs(g))>1e-7 or np.min(np.linalg.eigvalsh(h))<1e-8:
        raise RuntimeError('Nonfinite or unidentified independent refit')
    final[selected]=sol.x
    cov[np.ix_(selected,selected)]=np.linalg.inv(h)
    return final,cov


def make_case(model, i):
    k=3+(i%4==3) if model==3 else 2
    p=3+(i%3)
    ng=18+(i%3)*5
    if i>=14:
        ng,p=3,18
    sizes=RNG.integers(3,6,ng)
    if model==3:
        sizes=np.maximum(sizes,k)
    groups=np.repeat(np.arange(ng)*17-83,sizes)
    n=len(groups)
    x=RNG.normal(size=(n,p))
    if i==12:
        x[:,-1]=x[:,0]
    if i==13:
        x[:,-1]=RNG.normal(size=ng).repeat(sizes)
    offset=RNG.normal(scale=.28,size=n) if model!=3 and i%2 else np.zeros(n)
    true=np.zeros(p);true[0]=.75;true[1]=-.35
    eta=x@true+offset+RNG.normal(scale=.35,size=ng).repeat(sizes)
    if model==1:
        y=(RNG.random(n)<1/(1+np.exp(-eta))).astype(int)
    elif model==2:
        y=RNG.poisson(np.exp(eta+.5))
    else:
        eta=np.column_stack([np.zeros(n),x@true,-.8*x@true]+([.3*x@true] if k==4 else []))
        prob=np.exp(eta-logsumexp(eta,axis=1)[:,None])
        y=(RNG.random(n)[:,None]>prob.cumsum(axis=1)).sum(axis=1)
    pos=0
    for j,s in enumerate(sizes):
        if j==0 and i<14:
            y[pos:pos+s]=1 if model==2 else 0
        elif model==3:
            y[pos:pos+k]=RNG.permutation(k)
        elif np.unique(y[pos:pos+s]).size==1:
            y[pos]=1-y[pos] if model==1 else y[pos]+1
        pos+=s
    perm=RNG.permutation(n); y,x,groups,offset=y[perm],x[perm],groups[perm],offset[perm]
    d=p*(k-1 if model==3 else 1)
    rho=[0.,.55,1.,.8][i%4]
    a=np.full(d,[.12,.08,.11,.17][i%4])
    if i%3==1:
        a*=np.linspace(.55,1.65,d)
    if i==5:
        a[0]=0.
    if model==3:
        a*=.35
    if i==9:
        a[:]=10.
    if i in (12,13,14,15):
        rho=.25 if i==15 else 0.
        a[:]=.35
    start=RNG.normal(scale=.25,size=d) if i%2 else np.zeros(d)
    do_refit=i in (2,3,6,7,9,10,11)
    return y,x,groups,offset,k,a,rho,start,do_refit


def write_line(f,v):
    arr=np.ravel(v)
    f.write(' '.join(f'{float(x):.17g}' for x in arr)+'\n')


def main():
    ncases=48
    direct=0; like=0; mn_fail=0; ntests=0
    with OUT.open('w') as f, warnings.catch_warnings():
        warnings.simplefilter('ignore')
        f.write(f'{ncases}\n')
        for model in (1,2,3):
            for i in range(16):
                y,x,groups,offset,k,a,rho,start,do_refit=make_case(model,i)
                ev=ExactLikelihood(y,x,groups,offset,model,k)
                n,p=x.shape; d=ev.d
                b=optimum(ev,a,rho,start)
                ll,score,info,_=ev.evaluate(b)
                objective=-ll/ev.used+np.sum(a*(rho*np.abs(b)+(1-rho)*b*b/2))
                if do_refit:
                    final,cov=refit(ev,b)
                else:
                    final,cov=b,np.zeros((d,d))
                final_ll,_,_,pred=ev.evaluate(final,True)
                # Match the upstream likelihood convention and score on all datasets.
                cls={1:ConditionalLogit,2:ConditionalPoisson,3:ConditionalMNLogit}[model]
                mod=cls(y,x,groups=groups,**({'offset':offset} if model!=3 else {}))
                to_py=lambda v:v.reshape(p,k-1,order='F').ravel() if model==3 else v
                from_py=lambda v:v.reshape(p,k-1).ravel(order='F') if model==3 else v
                np.testing.assert_allclose(mod.loglike(to_py(b)),ll,atol=2e-9,rtol=1e-10)
                np.testing.assert_allclose(from_py(mod.score(to_py(b))),score,atol=2e-8,rtol=1e-9)
                assert mod.nobs==ev.used
                like+=1
                if model!=3 and i<12:
                    try:
                        r=mod.fit_regularized(alpha=a,L1_wt=rho,start_params=start,maxiter=200,cnvrg_tol=1e-11)
                        if np.max(np.abs(r.params-b))<3e-6:
                            direct+=1
                    except (ValueError, AttributeError, np.linalg.LinAlgError, TypeError):
                        pass
                if model==3 and i==0:
                    try: mod.fit_regularized(alpha=.1,L1_wt=.5)
                    except (ValueError, AttributeError, np.linalg.LinAlgError, TypeError): mn_fail+=1
                f.write(f'{model} {n} {p} {k} {int(do_refit)} {ev.used} {int(np.all(a==a[0]))}\n')
                write_line(f,[rho,ll,objective,final_ll]);write_line(f,a);write_line(f,start)
                for j in range(n):
                    f.write(f'{y[j]} {groups[j]} ')
                    write_line(f,np.r_[offset[j],x[j]])
                write_line(f,b);write_line(f,final);write_line(f,cov.ravel(order='F'))
                # NaN for filtered groups encoded as a negative sentinel.
                write_line(f,np.nan_to_num(pred,nan=-1.).ravel(order='F'))
                ntests+=1
                print(f'Generated {ntests}/{ncases}, model={model}, selected={np.count_nonzero(b)}, refit={do_refit}',flush=True)
    print(f'{like} statsmodels likelihood/score matches; {direct} direct regularized coefficient matches; '
          f'{mn_fail} confirmed multinomial fit_regularized failure; {ntests} independent fits.')

if __name__=='__main__':
    main()
