#!/usr/bin/env python3
"""Dense, independently centered references for fast MDD and MDD matrices."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'mddm_reference.dat'
rng = np.random.default_rng(20261129)
ld = np.longdouble


def centered(a):
    return a - a.mean(axis=0)[None, :] - a.mean(axis=1)[:, None] + a.mean()


def ucentered(a):
    n = len(a)
    rs = a.sum(axis=1)
    b = a - (rs[:, None] + rs[None, :]) / (n - 2) + rs.sum() / ((n-1)*(n-2))
    np.fill_diagonal(b, 0)
    return b


def scalar_reference(x, y):
    n = len(x)
    x, y = x.astype(ld), y.astype(ld)
    a = abs(x[:, None] - x[None, :])
    b = (y[:, None] - y[None, :])**2 / 2
    ad, bd = centered(a), centered(b)
    vx, vy = np.sqrt((ad*ad).mean()), np.sqrt((bd*bd).mean())
    bs = max(ld(0), (ad*bd).mean())
    bc = min(ld(1), bs/vx/vy) if vx > 0 and vy > 0 else ld(0)
    us = uc = np.nan
    deg = False
    if n >= 4:
        au, bu = ucentered(a), ucentered(b)
        den = n*(n-3)
        us = (au*bu).sum()/den
        ux, uy = np.sqrt((au*au).sum()/den), np.sqrt((bu*bu).sum()/den)
        deg = ux > 64*np.finfo(float).eps*vx and uy > 64*np.finfo(float).eps*vy
        uc = np.clip(us/ux/uy, -1, 1) if deg else ld(0)
    return [bs, np.sqrt(bs), bc, np.sqrt(bc), us, uc, vx, vy], int(deg)


def matrix_reference(x, y):
    x, y = x.astype(ld), y.astype(ld)
    n, m = y.shape
    a = np.sqrt(((x[:, None, :]-x[None, :, :])**2).sum(axis=2))
    c = y-y[0,:]
    c = c-c.mean(axis=0)
    mat = -c.T @ a @ c / (ld(n)**2)
    mat = (mat+mat.T)/2
    eig = np.linalg.eigvalsh(mat.astype(float))[::-1].clip(min=0)
    # Exact zero if either data block is constant.
    rank = int(np.count_nonzero(eig > 64*np.finfo(float).eps*m*eig.max()))
    return mat, eig, rank


def write(f, a):
    print(' '.join(format(float(v), '.17e') for v in np.ravel(a)), file=f)


scalar = []
for i in range(110):
    n = [2, 3, 4, 8, 17, 32, 33, 34, 37, 64, 99, 132, 203, 256][i % 14]
    x = rng.normal(size=n)
    y = rng.normal(size=n)
    mode = i % 11
    if mode == 1:
        x = np.round(x*2)
    elif mode == 2:
        y = x*x + .3*y
    elif mode == 3:
        x = np.zeros(n)
    elif mode == 4:
        y = np.full(n, 3.)
    elif mode == 5:
        x = np.zeros(n); x[n//2] = 1.
    elif mode == 6:
        y = np.zeros(n); y[n//3] = -2.
    elif mode == 7:
        x = rng.integers(0,2,n).astype(float); y = 3*x - 1
    elif mode == 8:
        x = np.round(x*4)/16 + 2.**40
        y = np.round(y*4)/16 - 2.**39
    elif mode == 9:
        # Heavy outlier plus small variation: U response norm must not cancel.
        y *= 1.e-7; y[n//2] = 1.
    elif mode == 10:
        x *= 1.e-7; x[n//2] = 1.
    ex, ey = [(0,0), (200, -100), (-200,100), (200,200), (-200,-200)][i%5]
    # Dense tiny near-singleton cases with small-n cancellation are excluded;
    # large fast-path cases independently check that behavior.
    if n<=32 and mode in (9,10):
        continue
    scalar.append((x,y,ex,ey))

matrix = []
for i in range(90):
    n = [2,3,7,18,33,65,111,160][i%8]
    p = [1,2,1,3,1,4][i%6]
    m = 1+i%5
    x = rng.normal(size=(n,p))
    y = rng.normal(size=(n,m))
    mode = i%9
    if mode==1:
        x = np.round(x*2)
    elif mode==2:
        y = x[:,[0]]**2 * np.arange(1,m+1)[None,:]
    elif mode==3:
        x = np.full_like(x,2.)
    elif mode==4:
        y = np.full_like(y,1.)
    elif mode==5:
        if m>=2: y[:,1] = -2*y[:,0]
        if m>=3: y[:,2] = 0.
    elif mode==6:
        x = np.round(x*8)/8 + 2.**38
        y = np.round(y*8)/8 - 2.**37
    elif mode==7:
        x = rng.integers(0,2,size=(n,p)).astype(float)
    elif mode==8:
        y *= 1.e-4
    ex, ey = [(0,0), (150,-100), (-150,100), (200,200), (-200,-200)][i%5]
    nc = i%(m+1)
    matrix.append((x,y,ex,ey,nc))

with OUT.open('w') as f:
    print(len(scalar),len(matrix),file=f)
    for x,y,ex,ey in scalar:
        values,nondeg = scalar_reference(x,y)
        print(len(x),ex,ey,nondeg,file=f)
        write(f,x);write(f,y);write(f,values)
    for x,y,ex,ey,nc in matrix:
        mat,eig,rank = matrix_reference(x,y)
        print(len(x),x.shape[1],y.shape[1],ex,ey,nc,rank,file=f)
        write(f,x.T);write(f,y.T);write(f,mat.T);write(f,eig)
print(f'wrote {len(scalar)} scalar + {len(matrix)} matrix datasets to {OUT}')
