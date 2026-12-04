"""Independent NumPy references for the statsmodels multicollinearity APIs.

Full-rank VIF uses an inverse, ridge uses a direct solve when well conditioned,
and sequential column selection uses least squares rather than Gram-Schmidt.
For numerical null spaces use the spectral definition with rank truncation.
"""
from pathlib import Path
import numpy as np
from statsmodels.datasets.longley import load

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(359)
EPS = np.finfo(float).eps
PEN = np.array([0., 1e-6, .001, .01, .1, 1., 10., 1e150])


def reference(x, moment):
    x = np.asarray(x, dtype=np.longdouble)
    keep = np.diag(x) > 0 if moment else np.ptp(x, axis=0) > 0
    out = np.full((len(PEN), x.shape[1]), np.nan)
    if not keep.any():
        return out
    if moment:
        s = np.sqrt(np.diag(x)[keep])
        r = np.asarray(x[np.ix_(keep, keep)] / s[:, None] / s[None, :], float)
    else:
        z = x[:, keep] - x[:, keep].mean(axis=0)
        z /= np.sqrt(np.sum(z*z, axis=0))
        r = np.asarray(z.T @ z, float)
    np.fill_diagonal(r, 1.)
    lam, v = np.linalg.eigh(r)
    good = lam > lam[-1]*len(lam)*EPS
    if good.all():
        out[0, keep] = np.maximum(1., np.diag(np.linalg.inv(r)))
    else:
        vr = np.sum(v[:, good]**2/lam[good], axis=1)
        gap = lam[good].min()
        spill = np.max(np.abs(lam[~good]))
        threshold = (10*EPS*lam[-1]/gap)**2+spill/gap
        vr[np.sum(v[:, ~good]**2, axis=1)>threshold] = np.inf
        out[0, keep] = np.maximum(vr, 1.)
    for i, p in enumerate(PEN[1:], 1):
        if good.all() and lam[0]>1e-6 and p<1e100:
            inv = np.linalg.solve(r+p*np.eye(len(r)), np.eye(len(r)))
            out[i, keep] = np.diag(inv @ r @ inv)
        else:
            out[i, keep] = (v[:,good]**2) @ (lam[good]/(lam[good]+p)**2)
    return out


def collinear_ref(x, tol):
    keep, remove = [], []
    scale = np.max(np.abs(x), axis=0)
    z = x / np.where(scale == 0, 1, scale)
    for j in range(x.shape[1]):
        if not scale[j] or len(keep) == x.shape[0]:
            remove.append(j+1)
            continue
        b = z[:, j]
        if keep:
            a = z[:, np.array(keep)-1]
            b = b - a @ np.linalg.lstsq(a,b,rcond=None)[0]
        (remove if np.linalg.norm(b) <= tol*np.linalg.norm(z[:,j]) else keep).append(j+1)
    return remove, keep


def cases():
    for i in range(75):
        n = 15 + i % 31
        p = 1 + i % 10
        z = RNG.normal(size=(n,p))
        if p>=4 and i%5 == 0:
            z[:,2] = 2*z[:,0] - z[:,1]
        if p>=2 and i%5 == 1:
            z[:,0] = 4.
        if p>=2 and i%5 == 2:
            z[:,1] = z[:,0] + .0001*RNG.normal(size=n)
        if i%5 == 3:
            z *= 10.**RNG.uniform(-250,250,size=p)
        if i%5 == 4:
            z += RNG.uniform(-100,100,size=p)
        # Near-singular inverse comparison is deliberately less strict.
        yield z, False, 2e-6 if i%5 == 2 else 3e-10
    for i in range(36):
        p = 1 + i%12
        a = RNG.normal(size=(2*p+2,p))
        if p>=3 and i%4 == 0:
            a[:,1] = -a[:,0]
        if p>=3 and i%4 == 1:
            a[:,0] = 0
        cov = a.T@a
        if i%4 == 2:
            scale = 10.**RNG.uniform(-140,140,size=p)
            cov = scale[:,None]*cov*scale[None,:]
        yield cov, True, 3e-10
    for p in [32,64,128]:
        a = RNG.normal(size=(p*3,p))
        yield a.T@a, True, 3e-10
    for p in [3,5,10,20]:
        yield RNG.normal(size=(2,p)), False, 3e-10
    yield np.ones((6,4)), False, 3e-10
    yield np.zeros((4,4)), True, 3e-10
    yield np.asarray(load().exog), False, 3e-10
    yield np.array([[1.,1.-1e-10],[1.-1e-10,1.]]), True, 2e-6
    yield np.array([[1e308,-1e308],[-1e308,1e308],[0,0],[1e308,1e308]]), False, 3e-10
    yield np.array([[1e-300,2e-300],[2e-300,1e-300],[3e-300,3e-300]]), False, 3e-10


def write_array(f, x):
    f.write(' '.join(f'{v:.17g}' for v in np.asarray(x).ravel())+'\n')


def main():
    data = list(cases())
    cols = []
    for i in range(64):
        n, p = 8+i%23, 1+i%14
        x = RNG.normal(size=(n,p))
        if p>=3:
            x[:,2] = x[:,0]-2*x[:,1]
        if p>=6:
            x[:,5] = 0
        if p>=8:
            x[:,7] = 2*x[:,4] + x[:,3]
        if i%2:
            x *= 10.**RNG.uniform(-240,240,size=p)
        cols.append((x,1e-10))
    cols += [(np.column_stack((np.ones(12), np.tile(np.eye(3),(4,1)))),1e-12),
             (np.zeros((5,4)), 0.), (np.eye(3),0.),
             (np.column_stack((np.eye(4)[:,0],np.eye(4)[:,0]+1e-7*np.eye(4)[:,1])),1e-6),
             (np.column_stack((np.eye(4)[:,0],np.eye(4)[:,0]+1e-7*np.eye(4)[:,1])),1e-8)]
    dest = ROOT/'test/fixtures/multicollinearity_reference.txt'
    with dest.open('w') as f:
        f.write(f'{len(data)} {len(cols)} {len(PEN)}\n')
        write_array(f,PEN)
        for x, moment, tol in data:
            f.write(f'{x.shape[0]} {x.shape[1]} {int(moment)} {tol:.17g}\n')
            for row in x:
                write_array(f,row)
            for row in reference(x,moment):
                write_array(f,row)
        for x,tol in cols:
            remove, keep = collinear_ref(x,tol)
            f.write(f'{x.shape[0]} {x.shape[1]} {tol:.17g} {len(remove)} {len(keep)}\n')
            for row in x:
                write_array(f,row)
            if remove:
                write_array(f,remove)
            if keep:
                write_array(f,keep)
    print(f'Wrote {len(data)} VIF datasets and {len(cols)} column-selection datasets')


if __name__ == '__main__':
    main()
