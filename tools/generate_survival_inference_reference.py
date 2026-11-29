#!/usr/bin/env python3
"""Frozen Kaplan-Meier inference references, statsmodels 0.14.6 + independent risk sets."""
from pathlib import Path
import warnings
import numpy as np
from scipy.stats import norm
from statsmodels.duration.survfunc import SurvfuncRight

ROOT = Path(__file__).resolve().parents[1]
METHODS = ('cloglog', 'linear', 'log', 'logit', 'asinsqrt')
PS = (0.07, 0.21, 0.43, 0.50, 0.68, 0.89, 0.97)
ALPHAS = (0.01, 0.05, 0.20)

def independent(time, event, entry):
    times = np.unique(time[event == 1])
    risk = np.array([np.sum((time >= t) & (entry < t)) for t in times])
    deaths = np.array([np.sum((time == t) & (event == 1)) for t in times])
    s = np.cumprod(1.0 - deaths/risk)
    green = np.cumsum([d/(int(r)*(int(r)-int(d))) if r > d else 0.0 for r, d in zip(risk, deaths)])
    se = s*np.sqrt(green)
    return times, risk, deaths, s, se

def quantile(t, s, p):
    ix = np.flatnonzero(s < 1-p)
    return t[ix[0]] if len(ix) else np.nan

def ci(t, s, se, p, a, method):
    mask = (s > 0) & (s < 1) & (se > 0) & np.isfinite(se)
    x = s[mask]
    g, derivative = {
        'cloglog': (lambda x: np.log(-np.log(x)), lambda x: 1/(x*np.log(x))),
        'linear': (lambda x: x, lambda x: np.ones_like(x)),
        'log': (np.log, lambda x: 1/x),
        'logit': (lambda x: np.log(x/(1-x)), lambda x: 1/(x*(1-x))),
        'asinsqrt': (lambda x: np.arcsin(np.sqrt(x)), lambda x: 1/(2*np.sqrt(x*(1-x))))
    }[method]
    z = (g(x)-g(1-p))/(derivative(x)*se[mask])
    ix = np.flatnonzero(mask)[np.abs(z) <= norm.isf(a/2)]
    if not len(ix):
        return np.nan, np.nan, 0
    return t[ix[0]], (t[ix[-1]+1] if ix[-1]+1 < len(t) else np.inf), len(ix)

def bands(s, se, nr, transform):
    mask = (s>0)&(s<1)&(se>0)&np.isfinite(se)
    x = s[mask]
    r = nr[mask]
    b = 1.3581*(1+r*(se[mask]/x)**2)/np.sqrt(r)
    lo = np.full(s.shape, np.nan)
    hi = lo.copy()
    if transform == 'log':
        with np.errstate(over='ignore', under='ignore'):
            lo[mask] = x**np.exp(-b/np.log(x))
            hi[mask] = x**np.exp(b/np.log(x))
    else:
        k = b/2*np.sqrt(x/(1-x))
        f = np.arcsin(np.sqrt(x))
        lo[mask] = np.sin(np.maximum(0,f-k))**2
        hi[mask] = np.sin(np.minimum(np.pi/2,f+k))**2
    return lo, hi

def make_cases():
    rng = np.random.default_rng(20261125)
    for i in range(48):
        n = (12, 32, 97, 230)[i%4]
        # varied censoring fraction, exact ties and delayed entry
        fail = rng.exponential(2.0, n)
        censor = rng.exponential((0.7, 2.0, 6.0)[(i//4)%3], n)
        event = (fail <= censor).astype(int)
        time = np.minimum(fail, censor)+0.25
        if i%3 != 0:
            time = np.round(time*4)/4
        if i%2:
            entry = time*rng.uniform(0, 0.7, n)
        else:
            entry = np.full(n, -1.)
        # Keep at least one subject under observation until last event in
        # delayed-entry examples, preventing a zero-survival/revival case.
        entry[np.argmax(time)] = -1.
        yield time, event, entry, True
    yield np.arange(1.,5.), np.ones(4,int), np.zeros(4), False  # strict 50% tie
    yield np.arange(1.,9.), np.zeros(8,int), np.zeros(8), True
    yield np.ones(5), np.ones(5,int), np.zeros(5), True
    yield np.array([1.,2.,3.,4.,5.]), np.array([1,0,0,0,0]), np.zeros(5), True
    yield np.array([1.,2.,3.,4.,5.]), np.array([1,1,0,0,0]), np.zeros(5), True
    # Left-truncated disjoint risk sets: survival must remain zero after extinction.
    yield np.array([1.,3.,4.,5.]), np.array([1,1,0,1]), np.array([0.,2.,2.,2.]), False
    yield np.array([1.]), np.array([1]), np.array([0.]), True
    yield np.array([1.]), np.array([0]), np.array([0.]), True

def main():
    cases = list(make_cases())
    path = ROOT/'test/fixtures/survival_inference_reference.dat'
    direct = 0
    comparisons = 0
    no_ci = unbounded = 0
    def same(x,y):
        np.testing.assert_allclose(x,y,atol=3e-12,rtol=3e-12,equal_nan=True)
    def fmt(values):
        return ' '.join('NaN' if np.isnan(v) else 'Infinity' if np.isposinf(v) else f'{v:.17g}' for v in values)
    with path.open('w') as f, warnings.catch_warnings(), np.errstate(all='ignore'):
        warnings.simplefilter('ignore')
        f.write(f'{len(cases)}\n')
        for case_id, (time,event,entry,can_compare) in enumerate(cases,1):
            t,nr,d,s,se = independent(time,event,entry)
            sf = SurvfuncRight(time,event,entry=entry)
            if can_compare:
                same(t,sf.surv_times); same(s,sf.surv_prob); same(nr,sf.n_risk)
                same(se[s>0],sf.surv_prob_se[s>0])
            f.write(f'{len(time)} {len(t)} {len(PS)} {len(ALPHAS)}\n')
            for row in zip(time,event,entry):
                f.write(fmt(row)+'\n')
            loglo,loghi = bands(s,se,nr,'log')
            arclo,archi = bands(s,se,nr,'arcsin')
            if can_compare:
                same((loglo,loghi),sf.simultaneous_cb(transform='log'))
                same((arclo,archi),sf.simultaneous_cb(transform='arcsin'))
            for row in zip(t,nr,d,s,se,loglo,loghi,arclo,archi):
                f.write(fmt(row)+'\n')
            for p in PS:
                est = quantile(t,s,p)
                # Python accumulates log products; exact quantile thresholds
                # can differ by a few ulps. Use direct product as the reference.
                if can_compare and not np.any(np.isclose(s,1-p,rtol=0,atol=2e-15)):
                    same(est,sf.quantile(p))
                f.write(fmt((p,est))+'\n')
                for a in ALPHAS:
                    for method in METHODS:
                        lo,hi,k = ci(t,s,se,p,a,method)
                        if can_compare:
                            same((lo,hi),sf.quantile_ci(p,alpha=a,method=method))
                        f.write(fmt((a,lo,hi,k))+'\n')
                        no_ci += k == 0
                        unbounded += np.isposinf(hi)
            direct += can_compare
            comparisons += 9*len(t)+len(PS)*(1+3*len(ALPHAS)*len(METHODS))
    print(f'{len(cases)} datasets; {direct} upstream-checked; {comparisons} scalar references; '
          f'{no_ci} empty CIs; {unbounded} unbounded upper limits')

if __name__ == '__main__':
    main()
