#!/usr/bin/env python3
"""Generate Cox diagnostic references using explicit risk sets and statsmodels 0.14.6."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from statsmodels.duration.hazard_regression import PHReg

OUT = Path(__file__).resolve().parents[1] / 'test/fixtures/phreg_diagnostics_reference.dat'


def reference(t, event, x, beta, entry, strata, offset, groups, efron, compat=False):
    """Explicit Efron substeps (no aggregated denominators as in Fortran)."""
    n, k = x.shape
    eta = x @ beta + offset
    mart = event.astype(float)
    sch = np.full_like(x, np.nan)
    scores = np.zeros_like(x)
    grad = np.zeros(k)
    info = np.zeros((k, k))
    informative = np.zeros(n, dtype=bool)
    keep = np.zeros(n, dtype=bool)
    means = []
    times = []
    for g in np.unique(strata):
        st = strata == g
        ft = np.unique(t[st & (event == 1)])
        if not len(ft):
            continue
        keep |= st & (t >= ft[0]) & (entry <= ft[-1])
        for j, tj in enumerate(ft):
            at = st & (entry < tj) & (t >= tj)
            failed = st & (event == 1) & (t == tj)
            informative |= at
            shift = np.max(eta[at])
            w = np.zeros(n)
            w[at] = np.exp(eta[at] - shift)
            d = failed.sum()
            means.append(w @ x / w.sum())
            times.append((g, tj))
            if compat:
                if j + 1 < len(ft):
                    sel = st & (t >= ft[j+1]) & keep
                    mart[sel] -= d * np.exp(eta[sel] - shift) / w.sum()
            else:
                mart -= d * w / w.sum()
            s = np.zeros(k)
            for l in range(d):
                wl = w.copy()
                if efron:
                    wl[failed] *= 1 - l/d
                prob = wl / wl.sum()
                mu = prob @ x
                centered = x - mu
                grad += failed @ x / d - mu
                info += centered.T @ (prob[:, None] * centered)
                if not compat:
                    scores += (failed / d - prob)[:, None] * centered
                    s += mu / d
            if compat:
                prob = w / w.sum()
                mu = prob @ x
                scores += (failed - d * prob)[:, None] * (x - mu)
                s = mu
            sch[failed] = x[failed] - s
    labels = np.unique(groups[informative])
    cs = np.stack([scores[(groups == g) & informative].sum(axis=0) for g in labels])
    naive = np.linalg.inv(info)
    robust = naive @ cs.T @ cs @ naive
    if compat:
        mart[~keep] = np.nan
        scores[~informative] = np.nan
    return dict(mart=mart, sch=sch, scores=scores, grad=grad, info=info, informative=informative,
                means=np.asarray(means), times=np.asarray(times), labels=labels, cs=cs, naive=naive, robust=robust)


def dataset(i):
    rng = np.random.default_rng(20261125 + 53*i)
    n, k = 60 + (i % 5)*9, 1 + i % 4
    efron = bool(i % 2)
    tied = bool((i // 2) % 2)
    stratified = bool((i // 4) % 2)
    delayed = bool((i // 8) % 2)
    edge = i >= 32
    x = rng.normal(size=(n,k))
    strata = rng.choice([-11, 23, 81], n) if stratified else np.full(n, -11)
    offset = rng.normal(0, .25, n) if i % 3 else np.zeros(n)
    t = rng.uniform(2., 13., n)
    if tied:
        t = np.floor(t)
    event = rng.binomial(1, .65, n)
    entry = rng.uniform(0, 1.8, n) if delayed else np.zeros(n)
    # Ensure first/last observations in every stratum fail. All ordinary rows
    # are informative, allowing direct finite upstream robust covariance tests.
    for g in np.unique(strata):
        ix = np.flatnonzero(strata == g)
        event[ix[np.argmin(t[ix])]] = 1
        event[ix[np.argmax(t[ix])]] = 1
    if delayed:
        # Some subjects enter after earlier failures; avoid exact entry ties
        # in ordinary cases, and keep every subject informative.
        sel = t > 5
        entry[sel] = rng.uniform(2.01, t[sel] - 1.1)
        for g in np.unique(strata):
            ft = np.unique(t[(strata == g) & (event == 1)])
            for j in np.flatnonzero(strata == g):
                if not np.any((entry[j] < ft) & (ft <= t[j])):
                    entry[j] = 0.
    groups = rng.choice([-800, -5, 10, 40, 65, 101, 250, 712, 1000], n)
    if i % 7 == 0:
        groups = 7*np.arange(n)-100
    if edge:
        # Add an event-free stratum, early and late censoring, and a censor
        # whose observation interval spans no failure time.
        g = strata[0]
        ft = np.unique(t[(strata == g) & (event == 1)])
        extra_t = [ft[0]-.2, ft[-1]+2, 3., (ft[0]+ft[1])/2]
        extra_entry = [0., ft[-1]+.2, 0., ft[0]+.1*(ft[1]-ft[0])]
        if i >= 40:
            extra_t.append(ft[1]+.3)
            extra_entry.append(ft[1])  # equality, strict Fortran convention
        ne = len(extra_t)
        t = np.r_[t, extra_t]; entry = np.r_[entry, extra_entry]
        event = np.r_[event, np.zeros(ne, dtype=int)]
        strata = np.r_[strata, [g,g,999,g] + ([g] if ne==5 else [])]
        offset = np.r_[offset, rng.normal(0,.25,ne)]
        x = np.vstack((x, rng.normal(size=(ne,k))))
        groups = np.r_[groups, 3000+np.arange(ne)]
    ix = rng.permutation(len(t))
    return tuple(a[ix] for a in (t,event,x,entry,strata,offset,groups)), rng.normal(0,.35,k), efron


def write_row(f, a):
    f.write(' '.join(f'{float(v):.17g}' for v in np.ravel(a)) + '\n')


def write_matrix(f, a):
    for row in a:
        write_row(f,row)


def check(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-8,atol=2e-10,equal_nan=True)


def main():
    direct = 0
    direct_cov = 0
    fit_direct = 0
    with OUT.open('w') as f:
        f.write('48\n')
        for i in range(48):
            data, beta, efron = dataset(i)
            t,event,x,entry,strata,offset,groups = data
            ties = 'efron' if efron else 'breslow'
            args = (t,event,x,beta,entry,strata,offset,groups,efron)
            d = reference(*args)
            c = reference(*args,compat=True)
            check(d['scores'].sum(axis=0), d['grad'])
            check(np.nansum(d['sch'],axis=0), d['grad'])
            check(d['mart'].sum(), 0.)
            # Upstream martingale_residuals indexes the baseline dictionary by
            # position instead of label; recode event-containing strata to 0..m-1.
            _, pystr = np.unique(strata,return_inverse=True)
            model = PHReg(t,x,status=event,entry=entry,strata=pystr,offset=offset,ties=ties)
            # On ordinary cases without entry ties or no-risk gaps, the risk-set conventions agree.
            if i<32:
                result = model.fit(disp=False)
                # At arbitrary coefficients, use PHRegResults directly.
                from statsmodels.duration.hazard_regression import PHRegResults
                rr = PHRegResults(model,beta,d['naive'])
                check(model.score(beta),d['grad'])
                check(-model.hessian(beta),d['info'])
                check(np.vstack(model.weighted_covariate_averages(beta)),c['means'])
                check(model.score_residuals(beta),c['scores'])
                check(rr.schoenfeld_residuals,c['sch'])
                check(rr.martingale_residuals,c['mart'])
                direct += 1
                if d['informative'].all():
                    model.groups=groups
                    check(model.robust_covariance(beta),c['robust'])
                    direct_cov += 1
                fitted = result.params
                fit_direct += 1
            else:
                def both(b):
                    a = reference(t,event,x,b,entry,strata,offset,groups,efron)
                    return a['grad'], -a['info']
                sol = root(both,np.zeros(x.shape[1]),jac=True,tol=1e-11)
                assert np.linalg.norm(sol.fun,np.inf)<1e-9
                fitted=sol.x
            fd=reference(t,event,x,fitted,entry,strata,offset,groups,efron)
            if i<32 and (not efron or not (i//2)%2):
                robustfit=model.fit(groups=groups,disp=False)
                check(robustfit.cov_params(),fd['robust'])
            n,k=x.shape
            f.write(f'{n} {k} {len(d["times"])} {len(d["labels"])} {int(efron)}\n')
            for j in range(n):
                write_row(f,[t[j],event[j],entry[j],strata[j],offset[j],groups[j],*x[j]])
            write_row(f,beta)
            write_row(f,d['informative'])
            for g,tj in d['times']:
                write_row(f,[g,tj])
            write_matrix(f,d['means'])
            write_row(f,d['grad']); write_matrix(f,d['info'])
            write_row(f,d['labels']); write_matrix(f,d['naive'])
            for r in (d,c):
                write_row(f,r['mart']); write_matrix(f,r['sch']); write_matrix(f,r['scores'])
                write_matrix(f,r['cs']); write_matrix(f,r['robust'])
            write_row(f,fitted); write_matrix(f,fd['robust']); write_matrix(f,fd['naive'])
    print(f'Generated 48 cases; {direct} direct upstream diagnostic comparisons, {direct_cov} direct robust covariance checks, {fit_direct} upstream fitted coefficient checks')


if __name__ == '__main__':
    main()
