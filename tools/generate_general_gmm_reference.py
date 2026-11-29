#!/usr/bin/env python3
"""Independent NumPy/SciPy reference for generic GMM, plus statsmodels sandbox checks."""
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares, root
from scipy.stats import chi2, norm
from statsmodels.sandbox.regression.gmm import GMM
from statsmodels.stats.sandwich_covariance import S_crosssection, S_hac_simple

ROOT = Path(__file__).resolve().parents[1]

def moments(b, y, l):
    u = y-b[0]
    v = np.exp(b[1])
    return np.column_stack([u, u*u-v, u**3, (u**4-3*v*v)/4])[:, :l]

def jac(b, y, l):
    u = y-b[0]
    v = np.exp(b[1])
    j = np.zeros((len(y), 4, 2), dtype=np.result_type(b, float))
    j[:, :, 0] = np.column_stack([-np.ones(len(y)), -2*u, -3*u*u, -u**3])
    j[:, :, 1] = [0, -v, 0, -1.5*v*v]
    return j[:, :l, :]

def covariance(m, method, lag, center, groups, correction):
    n, l = m.shape
    if center:
        m = m - m.mean(axis=0)
    if method == 'cluster':
        _, ids = np.unique(groups, return_inverse=True)
        a = np.zeros((ids.max()+1, l), dtype=m.dtype)
        np.add.at(a, ids, m)
        s = a.T @ a/n
        if correction:
            s *= len(a)/(len(a)-1)*(n-1)/(n-2)
        if not np.iscomplexobj(m):
            expected = S_crosssection(m, ids)/n
            if correction:
                expected *= len(a)/(len(a)-1)*(n-1)/(n-2)
            np.testing.assert_allclose(s, expected, rtol=2e-13, atol=1e-14)
        return s
    s = m.T@m/n
    if method == 'HAC':
        for i in range(1, lag+1):
            c = m[i:].T@m[:-i]/n
            s += (1-i/(lag+1))*(c+c.T)
        if not np.iscomplexobj(m):
            np.testing.assert_allclose(s, S_hac_simple(m,nlags=lag)/n, rtol=2e-13, atol=1e-14)
    if method == 'HC1':
        s *= n/(n-2)
    return s

def fit(y,l,start,method,lag,center,groups,correction,steps,cue,w0):
    def cov(b):
        return covariance(moments(b,y,l),method,lag,center,groups,correction)
    def eval_cue(b):
        m = moments(b,y,l)
        g = m.mean(axis=0)
        d = jac(b,y,l).mean(axis=0)
        s = cov(b)
        v = np.linalg.solve(s,g)
        # Independent full covariance derivative, using complex-step differentiation.
        ds = np.stack([cov(np.asarray(b,dtype=complex)+1j*1e-25*np.eye(2)[j]).imag/1e-25
                       for j in range(2)])
        return g@v, 2*d.T@v - np.einsum('i,kij,j->k',v,ds,v)
    b = start.copy()
    w = w0.copy()
    if cue:
        # Solve analytic first-order condition near the starting estimate; check local minimum.
        opt = root(lambda t: eval_cue(t)[1],b,tol=1e-11)
        b = opt.x
        assert np.linalg.norm(eval_cue(b)[1]) < 1e-9
        h = 1e-4
        hess = np.column_stack([(eval_cue(b+h*e)[1]-eval_cue(b-h*e)[1])/(2*h) for e in np.eye(2)])
        assert min(np.linalg.eigvalsh(hess)) > 0
        w = np.linalg.inv(cov(b))
    else:
        for i in range(steps):
            if i:
                w = np.linalg.inv(cov(b))
            chol = np.linalg.cholesky(w).T
            opt = least_squares(lambda t: chol@moments(t,y,l).mean(axis=0),b,
                jac=lambda t: chol@jac(t,y,l).mean(axis=0),gtol=1e-14,xtol=1e-14,ftol=1e-14)
            b = opt.x
    s = cov(b)
    g = moments(b,y,l).mean(axis=0)
    d = jac(b,y,l).mean(axis=0)
    a = np.linalg.solve(d.T@w@d,d.T@w)
    cv = a@s@a.T/len(y)
    q = len(y)*g@w@g
    p = chi2.sf(q,l-2) if l>2 and (cue or steps>1) else 1.
    grad = eval_cue(b)[1] if cue else 2*d.T@w@g
    return b,g,d,w,s,cv,q,p,grad,eval_cue(start)

class NormalGMM(GMM):
    def momcond(self, params):
        return moments(params,self.endog,self.nmoms)
    def score(self, params, weights, **kwargs):
        return 2*jac(params,self.endog,self.nmoms).mean(axis=0).T@weights@self.momcond(params).mean(axis=0)

def main():
    rng = np.random.default_rng(20261126)
    methods = ['HC0','HC1','HAC','cluster']
    cases = []
    for dataset in range(3):
        n = [144,181,240][dataset]
        groups = ((np.arange(n)*17) % (n//4))*11-80
        _, ids = np.unique(groups, return_inverse=True)
        eps = rng.normal(size=n)
        for i in range(1,n): eps[i] += .25*eps[i-1]
        y = .7 + .75*eps + .25*rng.normal(size=ids.max()+1)[ids]
        start = np.array([y.mean()+.06,np.log(y.var())-.08])
        for method in methods:
            for center in [False, True]:
                for correction in ([False, True] if method=='cluster' else [False]):
                    for steps,cue in [(1,False),(2,False),(4,False),(0,True)]:
                        l = 4
                        w0 = np.diag([1.,.8,.45,.6]); w0[0,1]=w0[1,0]=.15
                        # Also test identity default in one third of the data sets.
                        if dataset==0: w0=np.eye(l)
                        out=fit(y,l,start,method,3,center,groups,correction,steps,cue,w0)
                        # Upstream uses grand-mean centering (not column centering), so compare uncentered.
                        if not center and method!='cluster' and steps in (1,2) and not cue:
                            model=NormalGMM(y,np.ones((n,2)),None,k_moms=l,k_params=2)
                            wargs={'centered':False,'maxlag':3}
                            if method=='HC1': wargs['ddof']='k_params'
                            smfit=model.fit(start_params=start,maxiter=steps,inv_weights=np.linalg.inv(w0),
                                weights_method='hac' if method=='HAC' else 'cov',wargs=wargs,
                                has_optimal_weights=False,optim_args={'disp':False,'gtol':1e-10})
                            np.testing.assert_allclose(smfit.params,out[0],rtol=2e-6,atol=2e-7)
                            np.testing.assert_allclose(smfit.weights,out[3],rtol=2e-6,atol=2e-7)
                            np.testing.assert_allclose(smfit.cov_params(),out[5],rtol=2e-5,atol=2e-7)
                        cases.append((y,groups,l,start,method,center,correction,steps,cue,w0,out))
        for steps,cue in [(1,False),(2,False),(0,True)]:
            l=2; w0=np.eye(l)
            cases.append((y,groups,l,start,'HC0',True,False,steps,cue,w0,
                fit(y,l,start,'HC0',3,True,groups,False,steps,cue,w0)))
    path=ROOT/'test'/'fixtures'/'general_gmm_reference.dat'
    with path.open('w') as f:
        def line(x):
            f.write(' '.join(f'{v:.17g}' for v in np.asarray(x).ravel(order='F'))+'\n')
        line([len(cases)])
        for y,groups,l,start,method,center,correction,steps,cue,w0,out in cases:
            line([len(y),l,methods.index(method)+1,int(center),int(correction),steps,int(cue)])
            line(y); line(groups); line(start); line(w0)
            for v in out[:-1]: line(v)
            q0,grad0=out[-1];line(q0);line(grad0)
    print(f'{len(cases)} independent references written to {path}')

if __name__=='__main__': main()
