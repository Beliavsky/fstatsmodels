#!/usr/bin/env python3
"""Independent exact-rational references for moving statistics; upstream checks."""
from __future__ import annotations
import contextlib
import io
import warnings
from fractions import Fraction
from pathlib import Path
import numpy as np
from statsmodels.sandbox.tsa import movstat

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'movstat_reference.dat'
MODES = ('lagged', 'centered', 'leading')
rng = np.random.default_rng(307)
cases = []
upstream_mean = upstream_var = upstream_moment = upstream_order = 0


def exact_references(x, w, mode, k, ddof, rank):
    """Use exact rational arithmetic on the binary64 input and powered values."""
    n = len(x)
    left = (w - 1, w // 2, 0)[mode]
    fx = [Fraction(float(v)) for v in x]
    # Powers are individually rounded to binary64, as in movmoment.
    px = [Fraction(float(v**k)) for v in fx]
    result = []
    for i in range(n):
        start = i - left
        end = start + w - 1
        lo, hi = max(0, start), min(n - 1, end)
        count = [int(lo <= j <= hi) for j in range(n)]
        count[0] += max(0, -start)
        count[-1] += max(0, end - n + 1)
        assert sum(count) == w
        mean = sum(c*v for c, v in zip(count, fx)) / w
        moment = sum(c*v for c, v in zip(count, px)) / w
        var = sum(c*(v-mean)**2 for c, v in zip(count, fx)) / (w-ddof)
        r = rank
        for v, c in sorted(zip(fx, count)):
            if r < c:
                order = v
                break
            r -= c
        result.append([float(mean), float(moment), float(var), float(order)])
    return np.array(result)


def add(x, w, mode, k, ddof, rank, compare=False):
    global upstream_mean, upstream_var, upstream_moment, upstream_order
    x = np.asarray(x, dtype=float)
    ref = exact_references(x, w, mode, k, ddof, rank)
    cases.append((x, w, mode, k, ddof, rank, ref))
    if not compare:
        return
    lag = MODES[mode]
    # Upstream agrees for all lagged moments, odd centered windows, and the
    # leading window of length 3. Its other leading/even slices are broken.
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter('ignore')
        if mode == 0 or (mode == 1 and w % 2 == 1) or (mode == 2 and w == 3):
            np.testing.assert_allclose(movstat.movmean(x, w, lag), ref[:, 0], rtol=2e-13, atol=2e-14)
            upstream_mean += 1
            np.testing.assert_allclose(movstat.movmoment(x, k, w, lag), ref[:, 1], rtol=2e-13, atol=2e-14)
            upstream_moment += 1
            np.testing.assert_allclose(movstat.movvar(x, w, lag), ref[:, 2]*(w-ddof)/w,
                                       rtol=2e-12, atol=2e-13)
            upstream_var += 1
        if w % 2 == 1:
            # The upstream leading offset is correct for odd windows, except
            # for Python's negative-floor convention which cancels here.
            np.testing.assert_array_equal(movstat.movorder(x, rank, w, lag), ref[:, 3])
            upstream_order += 1


for n in (1, 2, 3, 7, 13, 32, 65):
    for kind in range(3):
        x = (rng.normal(size=n) if kind == 0 else
             rng.integers(-3, 4, size=n).astype(float) if kind == 1 else
             np.linspace(-1.0, 2.0, n))
        for w in sorted({1, 2, 3, 4, 5, 6, n, n+2}):
            for mode in range(3):
                k = int(rng.integers(0, 6))
                ddof = int(rng.integers(0, min(3, w)))
                rank = int(rng.integers(0, w))
                add(x, w, mode, k, ddof, rank, compare=True)

# Test tiny variances atop very large offsets, removal of a huge outlier,
# signed cancellation in means, and powers/variances over extreme scales.
for x, k in [(1e12+np.arange(23)*0.001, 2),
             (1e150+np.arange(19)*np.spacing(1e150), 2),
             (1e-150*rng.normal(size=20), 2),
             (1e150*rng.normal(size=20), 2),
             ([1e16, 1., -1e16, 3., 3., 3., 1e16, -1e16], 1),
             ([1e153, -1e153, 2., 2., 2., 3., 4., 5.], 1),
             ([0., 1e-160, -1e-160, 2e-160, -2e-160], 2),
             ([0., 0., 0., 0.], 0)]:
    for w in (1, 2, 3, 5, len(x)+2, 2_000_000_000):
        for mode in range(3):
            add(x, w, mode, k, min(1, w-1), w//2)

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open('w') as f:
    print(len(cases), file=f)
    for x, w, mode, k, ddof, rank, ref in cases:
        print(len(x), w, mode+1, k, ddof, rank, file=f)
        for v, row in zip(x, ref):
            print(' '.join(format(y, '.17e') for y in [v, *row]), file=f)
print(f'{len(cases)} reference windows; {sum(len(c[0]) for c in cases)} result positions')
print(f'Upstream comparisons: {upstream_mean} means, {upstream_moment} moments, '
      f'{upstream_var} variances, {upstream_order} order statistics')
