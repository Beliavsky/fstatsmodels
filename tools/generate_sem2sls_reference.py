#!/usr/bin/env python3
"""Generate deterministic simultaneous-equation 2SLS fixtures from statsmodels.

The original Sem2SLS returns equation coefficients, not inference. We
separately compute second-stage covariance and conventional homoskedastic IV
covariance, which are different because second-stage residuals differ from
structural IV residuals. No code is copied into the Fortran implementation.
"""
from pathlib import Path
import numpy as np
from statsmodels.sandbox.sysreg import Sem2SLS
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'test' / 'fixtures' / 'sem2sls_reference.dat'
rg = np.random.default_rng(20261124)


def dump(f, a):
    arr = np.asarray(a, dtype=float).ravel(order='F')
    # Small groups keep input files manageable with list-directed Fortran reads.
    f.write(' '.join(f'{v:.17e}' for v in arr)+'\n')


def make_case(case_id):
    n = [42, 60, 85, 110][case_id % 4]
    m = 2 + (case_id % 3)
    kmax = 3 + (case_id % 3)
    l = kmax + 2
    z = np.column_stack((np.ones(n), rg.normal(size=(n, l - 1))))
    y = np.empty((n, m))
    x = np.zeros((n, kmax, m))
    mask = np.zeros((kmax,m),dtype=bool)
    nr = np.array([kmax - (e % 2) for e in range(m)],dtype=int)
    error = rg.normal(size=(n, m)) @ (np.eye(m) + 0.2 * np.ones((m, m)))
    for e in range(m):
        k = nr[e]
        x[:,0,e] = 1.0
        for j in range(1,k):
            if j == 1 or (j == 3 and case_id % 2 == 0):
                x[:,j,e] = (z @ rg.normal(size=l)/np.sqrt(l) +
                            (0.45 + .1*e)*error[:,e])
                mask[j,e] = True
            else:
                x[:,j,e] = z[:,(j+e) % (l-1) + 1]
        # A few cases check the original Sem2SLS behavior when an unselected
        # regressor is not included in the instrument span. In this setting
        # conventional IV inference is intentionally NOT returned.
        if case_id % 8 == 6 and k >= 3:
            x[:,2,e] += 0.25*rg.normal(size=n)
        beta = rg.normal(size=k)
        beta[0] += 1.0
        y[:,e] = x[:,:k,e]@beta + error[:,e]

    sys = []
    endog = {}
    for e in range(m):
        sys.extend((y[:,e],x[:,:nr[e],e]))
        endog[e] = list(np.flatnonzero(mask[:,e]))
    py = Sem2SLS(sys,indep_endog=endog,instruments=z)
    coef = py.fit()
    params = np.concatenate(coef)
    xhat = x.copy()
    stage2cov = np.zeros((len(params),len(params)))
    ivcov = np.zeros_like(stage2cov)
    st2bse = np.empty(len(params))
    ivbse = np.zeros(len(params))
    projected_fit = np.empty_like(y)
    struct_fit = np.empty_like(y)
    residuals = np.empty_like(y)
    scales2 = np.empty(m)
    scalesiv = np.empty(m)
    first_r2 = np.zeros((kmax,m))
    ivok = True
    offset=0
    for e in range(m):
        k=nr[e]
        xhat[:,:k,e] = py.wexog[e]
        for j in range(k):
            first = sm.OLS(x[:,j,e],z).fit()
            if mask[j,e]:
                first_r2[j,e]=first.rsquared
            else:
                if max(abs(first.fittedvalues-x[:,j,e])) > 1.e-8*max(1,max(abs(x[:,j,e]))):
                    ivok = False
        # statsmodels Sem2SLS exactly returns these stage-two coefficients
        second = sm.OLS(y[:,e], xhat[:,:k,e]).fit()
        np.testing.assert_allclose(second.params,coef[e],rtol=1e-9,atol=1e-9)
        sub=slice(offset,offset+k)
        stage2cov[sub,sub]=second.cov_params()
        st2bse[sub]=second.bse
        projected_fit[:,e]=second.fittedvalues
        struct_fit[:,e]=x[:,:k,e]@coef[e]
        residuals[:,e]=y[:,e]-struct_fit[:,e]
        scales2[e]=second.scale
        scalesiv[e]=np.dot(residuals[:,e],residuals[:,e])/(n-k)
        if ivok:
            ivcov[sub,sub]=second.normalized_cov_params*scalesiv[e]
            ivbse[sub]=np.sqrt(np.diag(ivcov[sub,sub]))
        offset+=k
    if not ivok:
        ivcov.fill(0)
        ivbse.fill(0)
    return (n,m,kmax,l,nr,mask,z,y,x,xhat,params,stage2cov,st2bse,
            ivcov,ivbse,projected_fit,struct_fit,residuals,scales2,scalesiv,first_r2,ivok)


def main():
    with DEST.open('w') as f:
        f.write('48\n')
        for case_id in range(48):
            (n,m,kmax,l,nr,mask,z,y,x,xhat,beta,cov2,se2,coviv,seiv,
                pred2,pred,r,sc2,sciv,r2,ivok)=make_case(case_id)
            f.write(f'{n} {m} {kmax} {l} {int(ivok)}\n')
            f.write(' '.join(str(v) for v in nr)+'\n')
            f.write(' '.join(str(int(v)) for v in mask.ravel(order='F'))+'\n')
            for i in range(n):
                dump(f,np.r_[z[i,:],y[i,:],x[i,:,:].ravel(order='F')])
            for value in (beta,se2,seiv,sc2,sciv,r2,xhat,pred2,pred,r,cov2,coviv):
                # Fortran reading sequential matrices is easier with a single
                # array constructor; the fixture stores each object in F order.
                dump(f,value)
    print(f'Wrote 48 independent statsmodels Sem2SLS references to {DEST}')

if __name__=='__main__': main()
