#!/usr/bin/env python3
"""Generate deterministic ARMA FFT references using SciPy and statsmodels."""
from pathlib import Path
import numpy as np
from scipy.signal import freqz, lfilter
from statsmodels.tsa.arima_process import arma_acovf
from statsmodels.sandbox.tsa.fftarma import ArmaFft

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(309)
models = [([1], [1]), ([2], [3]), ([1,-.5],[1,.4]), ([1,.96],[1,-.3]),
          ([1,-.995],[1,.2]), ([1,-1.45,.75],[1,-.4,.3]),
          ([1,0,0,-.85],[1,0,.4]), ([1],[0]), ([1],[1,-2,1]),
          ([1,-.4],[0,1]), ([1,-.9995],[1]), ([1,-.9999995],[1])]
for _ in range(36):
    p = int(rng.integers(0,5)); q = int(rng.integers(0,7))
    ar = np.polynomial.polynomial.polyfromroots(1/rng.uniform(.15,.8,p)) if p else np.ones(1)
    ar = ar/ar[0]
    ma = np.r_[1,rng.uniform(-.6,.6,q)]
    models.append((ar,ma))

# Fixed-grid spectrum, raw inverse power, circular filter and causal filter.
cases = []
upstream = 0
for i,(ar,ma) in enumerate(models):
    ar,ma = np.array(ar,dtype=float),np.array(ma,dtype=float)
    for n in [16,64,256]:
        variance = [0.,.03,1.,5.,1e-100,1e100][(i+n)%6]
        w = 2*np.pi*np.fft.fftfreq(n)
        h = np.fft.fft(ma,n)/np.fft.fft(ar,n)
        py=ArmaFft(ar,ma,n)
        np.testing.assert_allclose(py.fftarma(n),h,rtol=1e-14,atol=1e-14)
        np.testing.assert_allclose(py.spddirect(n)[0],abs(h)**2/(2*np.pi),rtol=2e-14,atol=1e-14)
        raw=np.fft.ifft(abs(h)**2).real
        np.testing.assert_allclose(py.invpowerspd(n),raw,rtol=2e-13,atol=2e-13*max(1,np.max(abs(raw))))
        upstream += 3
        x = rng.normal(size=n)
        f = np.fft.ifft(np.fft.fft(x)*h).real
        wcustom = rng.uniform(-20,20,9)
        _,hc = freqz(ma,ar,worN=wcustom)
        cases.append((ar,ma,n,variance,w,h,raw*variance,x,f,lfilter(ma,ar,x),wcustom,hc))

# Automatic grids: exact covariance for normalized constant models and
# independent statsmodels time-domain solution for other stationary models.
autocases=[]
for i,(ar,ma) in enumerate(models):
    ar,ma=np.array(ar,dtype=float),np.array(ma,dtype=float)
    if i==11: continue  # deliberately over budget; analytic test in Fortran
    if len(ar)==1 and len(ma)==1 and ma[0]==0: continue
    for nlags in (1,31,103):
        variance = [.25,2.,1e-90,1e90][i%4]
        cov = arma_acovf(ar/ar[0],ma/ar[0],nobs=nlags,sigma2=variance)
        # statsmodels white noise short circuit ignores nonunit leading MA
        if len(ar)==len(ma)==1: cov[0]=variance*(ma[0]/ar[0])**2
        autocases.append((ar,ma,nlags,variance,cov))

def line(f,x):
    f.write(' '.join(f'{a:.17e}' for a in np.ravel(x))+'\n')
path=ROOT/'test/fixtures/arma_fft_reference.dat'
with path.open('w') as f:
    f.write(f'{len(cases)} {len(autocases)}\n')
    for ar,ma,n,v,w,h,cov,x,circ,causal,wcustom,hc in cases:
        f.write(f'{len(ar)} {len(ma)} {n} {len(wcustom)} {v:.17e}\n')
        for a in [ar,ma,w,h.real,h.imag,abs(h)**2*v/(2*np.pi),cov[:n//2],x,circ,causal,
                  wcustom,hc.real,hc.imag,abs(hc)**2*v/(2*np.pi)]: line(f,a)
    for ar,ma,n,v,cov in autocases:
        f.write(f'{len(ar)} {len(ma)} {n} {v:.17e}\n')
        for a in [ar,ma,cov]: line(f,a)
print(f'{len(cases)} fixed grid cases, {len(autocases)} automatic cases, {upstream} upstream comparisons')
