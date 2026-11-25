#!/usr/bin/env python3
"""Generate deterministic Burg AR(p) fixtures from statsmodels 0.14.6.

Use the statsmodels ARIMA Burg estimator for coefficients and sigma2; verify
agreement with statsmodels.regression.linear_model.burg for p >= 1.
The forecasting and residual references follow the documented AR recurrence.
"""
from pathlib import Path
import numpy as np
from statsmodels.regression.linear_model import burg as burg_regression
from statsmodels.tsa.arima.estimators.burg import burg as burg_arima
from statsmodels.tsa.stattools import pacf_burg

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "test/fixtures/burg_ar_reference.dat"
RNG = np.random.default_rng(20261123)
CASES = []
for k in range(96):
    n = 32 + (k * 13) % 121
    p = (k * 7 + k//9) % 10
    p = min(p, n-2)
    dm = bool(k % 2)
    family = k % 6
    x = np.zeros(n, dtype=np.float64)
    innovations = RNG.normal(size=n)
    if family == 0:
        x[0] = 1.7 + innovations[0]
        for t in range(1,n): x[t] = 0.7 + 0.64*x[t-1] + innovations[t]
    elif family == 1:
        x[0] = innovations[0]
        x[1] = innovations[1]
        for t in range(2,n): x[t] = 0.35 + .7*x[t-1] - .24*x[t-2] + innovations[t]
    elif family == 2:
        x = 2.1 + np.sin(np.arange(n)*0.35) + .22*innovations
    elif family == 3:
        x = -1.2 + .4*innovations + .15*np.cos(np.arange(n)*.9)
        x[n//2] += 4.0
    elif family == 4:
        x = 0.5 + np.cumsum(innovations)/np.sqrt(n)
    else:
        x = 3.5 + 1.1 * innovations
    pars, _ = burg_arima(x,ar_order=p,demean=dm)
    ar = np.asarray(pars.ar_params)
    sigma2 = float(pars.sigma2)
    if p:
        regression_ar, regression_sigma2 = burg_regression(x,order=p,demean=dm)
        np.testing.assert_allclose(ar,regression_ar,rtol=1e-11,atol=1e-11)
        np.testing.assert_allclose(sigma2,regression_sigma2,rtol=1e-11,atol=1e-11)
        pacf, variance_path = pacf_burg(x,nlags=p,demean=dm)
    else:
        pacf = np.array([1.])
        variance_path = np.array([sigma2])
    mu = float(x.mean()) if dm else 0.0
    intercept = mu * (1.0 - float(ar.sum()))
    fitted = np.full(n, np.nan)
    for t in range(p, n):
        fitted[t] = intercept + sum(ar[j] * x[t-j-1] for j in range(p))
    residuals = x[p:] - fitted[p:]
    steps = 5 + k % 3
    vals = list(x)
    forecast=[]
    for _ in range(steps):
        v = intercept + sum(ar[j]*vals[-j-1] for j in range(p))
        forecast.append(v)
        vals.append(v)
    CASES.append((n,p,int(dm),steps,x,ar,sigma2,mu,intercept,pacf,variance_path,forecast,residuals))

with OUT.open('w') as f:
    f.write(f'{len(CASES)}\n')
    def line(a):
        f.write(' '.join(f'{v:.17e}' for v in a)+'\n')
    for n,p,dm,steps,x,ar,sigma2,mu,intercept,pacf,variance_path,forecast,residuals in CASES:
        f.write(f'{n} {p} {dm} {steps}\n')
        line(x)
        if p: line(ar)
        line([sigma2,mu,intercept])
        line(pacf)
        line(variance_path)
        line(forecast)
        line(residuals)
print(f'Wrote {len(CASES)} statsmodels Burg reference cases to {OUT}')
