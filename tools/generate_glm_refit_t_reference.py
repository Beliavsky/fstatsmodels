#!/usr/bin/env python3
"""Independent SciPy inference on the reduced-model statsmodels 0.14.6 fixture.
The covariance matrices and parameters come from generate_glm_refit_inference_reference.py.
No penalized optimizer is used to construct these reference distributions.
"""
from pathlib import Path
import numpy as np
from scipy.stats import t, norm, f
import statsmodels.api as sm
from generate_glm_general_influence_reference import links

ROOT = Path(__file__).resolve().parents[1]
L = sm.families.links

def generate():
    source = iter((ROOT/'test/fixtures/glm_refit_inference_reference.dat').read_text().splitlines())
    nc = int(next(source))
    def array():
        return np.fromstring(next(source), sep=' ')
    def write(out, a):
        out.write(' '.join(format(float(v), '.17g') for v in np.asarray(a).ravel(order='F'))+'\n')
    with (ROOT/'test/fixtures/glm_refit_t_reference.dat').open('w') as out:
        out.write(f'{nc}\n')
        for _ in range(nc):
            fam, name, mode, n, p, lp = next(source).split()
            n = int(n)
            y, x, off, fw, vw, nt, start, beta, mu, diag = [array() for _ in range(10)]
            x = x.reshape(n,3,order='F')
            covs = [array().reshape(3,3,order='F') for _ in range(6)]
            lk = L.Power(float(lp)) if name=='power' else L.NegativeBinomial(alpha=.7) if name=='negative_binomial' else links[name]()
            eta = x@beta+off
            jac = lk.inverse_deriv(eta)[:,None]*x
            for c in range(8):
                cov = covs[c if c<6 else c-2]
                df = 11. if c==4 else 6. if c==5 else diag[1]
                crit = t.isf(.025,df)
                with np.errstate(invalid='ignore',divide='ignore'):
                    sd = np.sqrt(np.diag(cov))
                    pv = 2*t.sf(np.abs(beta/sd),df)
                ci = np.column_stack((beta-crit*sd,beta+crit*sd))
                # Choose a contrast with positive variance. A two-way sandwich
                # covariance need not be positive semidefinite.
                j = int(np.argmax(np.diag(cov)[:2]))
                jvalid = cov[j,j]>0
                z = (beta[j]-.05)/sd[j] if jvalid else np.nan
                cvals = [z,2*t.sf(abs(z),df),z*z,f.sf(z*z,1,df)]
                v = np.einsum('ij,jk,ik->i',x,cov,x)
                ids = np.argsort(v)[-2:]
                if v[ids[1]]<=0:
                    ids = [-1,-1]
                    preds = np.full(20,np.nan)
                else:
                    # Two distinct valid rows when possible, else use one twice.
                    i = ids[1]
                    jj = jac[ids].mean(0)
                    if v[ids[0]]<=0 or jj@cov@jj<0:
                        ids[0] = i
                    jj = jac[ids].mean(0)
                    mse = np.sqrt(max(0.,jj@cov@jj))
                    ss = np.sqrt(v[i]); ms = abs(lk.inverse_deriv(eta[i]))*ss
                    vals = [(mu[i],ms,t.isf(.025,diag[1])),(mu[i],ms,crit),
                            (mu[ids].mean(),mse,norm.isf(.025)),(mu[ids].mean(),mse,crit),
                            (eta[i],ss,crit)]
                    preds = np.array([[a,b,a-k*b,a+k*b] for a,b,k in vals]).ravel()
                write(out,[df,j+1 if jvalid else 0,ids[0]+1,ids[1]+1])
                write(out,pv); write(out,ci); write(out,cvals); write(out,preds)
    print(f'Generated {nc*8} inference configurations from {nc} reduced-model reference datasets')

if __name__=='__main__':
    generate()
