#!/usr/bin/env python3
"""Independent dense, extended-precision reference for volatility MDDM."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(3352020)
CASES = []


def append(x, y, center=False, ex=0, ey=0, nc=None):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if x.ndim == 1:
        x = x[:, None]
    if y.ndim == 1:
        y = y[:, None]
    n, m = y.shape
    if nc is None:
        nc = int(RNG.integers(0, m + 1))
    # Dense distance matrix and independent column-by-column contraction.
    # Longdouble is used to reduce cancellation in the reference, not in Fortran.
    xx = x.astype(np.longdouble)
    yy = y.astype(np.longdouble)
    if center:
        yy = yy - yy[0]
        yy = yy - yy.mean(axis=0)
    d = np.sqrt(np.sum((xx[:, None, :] - xx[None, :, :]) ** 2, axis=2))
    cov = yy.T @ yy / n
    b = yy[:, :, None] * yy[:, None, :] - cov
    # Make exact constant-outer-product cases exact in the reference.
    outer = yy[:, :, None] * yy[:, None, :]
    if np.all(outer == outer[0]):
        b.fill(0)
    a = np.zeros((m, m), dtype=np.longdouble)
    for k in range(m):
        v = b[:, :, k]
        a -= v.T @ (d @ v) / n**2
    a = np.asarray((a + a.T) / 2, dtype=np.float64)
    bound = float(d.max() * np.max(np.abs(b))**2 * m)
    if np.max(np.abs(a)) <= 128 * np.finfo(np.longdouble).eps * bound:
        a.fill(0)
    eig = np.maximum(np.linalg.eigvalsh(a)[::-1], 0)
    rank = np.count_nonzero(eig > 64 * np.finfo(float).eps * m * eig.max())
    # Do not enforce an exact numerical rank near the eigensolver's resolution.
    if eig.max() and np.any((eig / eig.max() > 1e-15) & (eig / eig.max() < 1e-10)):
        rank = -1
    CASES.append((x, y, int(center), ex, ey, nc, rank, a, np.asarray(cov, float), eig, bound))


for i in range(144):
    n = int(RNG.integers(2, 86))
    p = [1, 1, 2, 4, 7][i % 5]
    m = [1, 2, 3, 5, 6][(i // 5) % 5]
    x = RNG.normal(size=(n, p))
    y = RNG.normal(size=(n, m))
    mode = i % 12
    center = bool((i // 3) % 2)
    if mode == 0:
        x = np.round(x)
    elif mode == 1:
        y *= (1 + np.abs(x[:, :1]))
    elif mode == 2:
        x[:] = 3.5
    elif mode == 3:
        y[:] = 1.375
    elif mode == 4:
        y = y[:, :1] * np.arange(1, m + 1)
    elif mode == 5:
        y = RNG.choice([-1., 1.], size=(n, 1)) * np.arange(1, m + 1)
    elif mode == 6:
        x = np.ldexp(np.round(x * 4), -10) + 2.**40
        y = np.ldexp(np.round(y * 4), -10) + 2.**39
        center = True
    elif mode == 7:
        y = np.round(y * 2) * 2.**-26 + 1.
        center = False
    elif mode == 8:
        y = np.round(y * 2) / 4.
    ex, ey = [(0, 0), (200, 100), (-200, -100), (400, -70), (-400, 70), (0, 300), (0, -300)][i % 7]
    append(x, y, center, ex, ey)

# Closed-form conditional covariance example: both marginal variances are
# constant but the off-diagonal covariance changes sign across X groups.
for p in (1, 2, 5):
    x = np.repeat([0., 1.], 4)
    x = np.tile(x[:, None], (1, p))
    y = np.array([[1, 1], [-1, -1], [1, 1], [-1, -1],
                  [1, -1], [-1, 1], [1, -1], [-1, 1]], float)
    append(x, y, False, nc=2)
    append(x, y, True, nc=1)
    # Exact empirical conditional second moment independence (balanced groups).
    y = np.tile(np.array([[1., 1.], [-1., -1.], [1., -1.], [-1., 1.]]), (2, 1))
    append(x, y, False)

# Near-constant second moments and affine/rotation invariance.
for i in range(12):
    n = 12 + i
    x = RNG.normal(size=(n, 1 if i % 2 else 3))
    y = RNG.integers(-3, 4, size=(n, 3)) * 2.**-24 + 1.
    append(x, y, False, (i-6)*30, (i-6)*20)


def line(f, array):
    f.write(' '.join(format(float(v), '.17e') for v in np.ravel(array, order='F')) + '\n')


path = ROOT / 'test/fixtures/vmddm_reference.dat'
with path.open('w', newline='\n') as f:
    f.write(f'{len(CASES)}\n')
    for x, y, center, ex, ey, nc, rank, a, cov, eig, bound in CASES:
        n, p = x.shape
        m = y.shape[1]
        f.write(f'{n} {p} {m} {center} {ex} {ey} {nc} {rank}\n')
        line(f, x); line(f, y); line(f, a); line(f, cov); line(f, eig); line(f, [bound])
print(f'Wrote {len(CASES)} dense reference datasets to {path}')
