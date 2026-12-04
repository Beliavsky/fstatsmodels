#!/usr/bin/env python3
"""Dense independent vecVMDDM and orthogonal CUC references (NumPy)."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3372020)


def vec(x, y):
    x = np.asarray(x, dtype=np.longdouble)
    y = np.asarray(y, dtype=np.longdouble)
    n, p = y.shape
    d = np.sqrt(np.sum((x[:, None, :] - x[None, :, :])**2, axis=2))
    b = (y[:, :, None]*y[:, None, :]).reshape(n, p*p, order='F')
    b -= b[0].copy()
    b -= b.mean(axis=0)
    g = -(b.T @ (d @ b))/n**2
    bound = d.max()*np.max(np.abs(b))**2
    if np.max(np.abs(g)) <= 128*np.finfo(np.longdouble).eps*bound:
        g.fill(0)
    return np.asarray((g+g.T)/2, dtype=float), float(bound)


def lagged(y, k, joint):
    if joint:
        x = np.concatenate([y[k-j:len(y)-j] for j in range(1,k+1)], axis=1)
        a, b = vec(x,y[k:])
        return np.stack([a],axis=2), b
    pairs = [vec(y[:-j],y[j:]) for j in range(1,k+1)]
    return np.stack([a for a,b in pairs],axis=2), sum(b for a,b in pairs)


def write(f, a):
    f.write(' '.join(format(float(t),'.17g') for t in np.ravel(a,order='F'))+'\n')


cases=[]
for i in range(96):
    n = int(rng.integers(5,45))
    p = 1+i%4
    q = 1+(i//4)%3
    center = i%3==0
    lag = 0 if i<48 else min(1+i%5,n-2)
    joint = bool(lag and i%2)
    e = [0,200,-200,300,-300,0][i%6]
    x = rng.normal(size=(n,q)); y = rng.normal(size=(n,p))
    if i%11==0: x=np.round(x)
    if i%13==0: y=np.round(y)
    if i%17==0: y[:]=1
    if i%19==0: x[:]=1
    if i%23==0: y+=1e8
    r=y.astype(np.longdouble)
    if center:
        r-=r[0].copy();r-=r.mean(axis=0)
    if lag:
        terms,bound=lagged(r,lag,joint)
    else:
        a,bound=vec(x,r);terms=a[:,:,None]
    cases.append((x,y,center,lag,joint,e,terms,bound))

# Exact common eigenbasis, plus noncommuting 2x2 cases with a global solution.
diag=[]
for i in range(44):
    p=2+i%5;m=2+i%4
    if i>=30: p=2
    q,_=np.linalg.qr(rng.normal(size=(p,p)))
    if i<30:
        a=np.stack([q@np.diag(rng.normal(size=p))@q.T for j in range(m)],axis=2)
        expected=0.
    else:
        a=rng.normal(size=(p,p,m));a=(a+a.transpose(1,0,2))/2
        b=a[0,1,:];d=(a[1,1,:]-a[0,0,:])/2
        expected=np.linalg.eigvalsh(np.array([[b@b,b@d],[b@d,d@d]]))[0]
    diag.append((a,expected,[0,500,-500,0,300,-300][i%6]))

# Verify CUC against independently whitened data and dense lagged vecVMDDM.
cuc=[]
for i in range(45):
    p=1+i%4;n=int(rng.integers(25,85));k=1+i%4
    center=bool(i%2);joint=bool(i%3==0)
    y=rng.normal(size=(n,p))*np.linspace(.8,2.,p)
    y=y@rng.normal(size=(p,p)) + .2*rng.normal(size=(n,p))
    if center: y+=rng.normal(size=p)*2
    r=y-y.mean(axis=0) if center else y
    eig,q=np.linalg.eigh(r.T@r/n)
    eig=eig[::-1];q=q[:,::-1]
    for j in range(p):
        if q[np.argmax(abs(q[:,j])),j]<0:q[:,j]*=-1
    w=q/np.sqrt(eig);z=r@w
    terms,_=lagged(z,k,joint);g=terms.sum(axis=2)
    expected=-1.
    if p==1: expected=0.
    if p==2:
        # v(theta) = cos(2theta)*v0 + sin(2theta)*v1, on the symmetric subspace.
        v0=np.array([0,.5,.5,0]);v1=np.array([-1.,0,0,1.])/2
        a=np.array([[v0@g@v0,v0@g@v1],[v1@g@v0,v1@g@v1]])
        expected=max(0.,np.linalg.eigvalsh(a)[0])
    cuc.append((y,k,joint,center,[0,200,-200,500,-500][i%5],z,g,eig,expected))

path=ROOT/'test/fixtures/cuc_reference.dat'
with path.open('w') as f:
    f.write(f'{len(cases)} {len(diag)} {len(cuc)}\n')
    for x,y,center,lag,joint,e,terms,bound in cases:
        f.write(f'{len(y)} {y.shape[1]} {x.shape[1]} {int(center)} {lag} {int(joint)} {e}\n')
        write(f,x);write(f,y);write(f,terms);write(f,[bound])
    for a,expected,e in diag:
        f.write(f'{a.shape[0]} {a.shape[2]} {e}\n');write(f,a);write(f,[expected])
    for y,k,joint,center,e,z,g,eig,expected in cuc:
        f.write(f'{len(y)} {y.shape[1]} {k} {int(joint)} {int(center)} {e}\n')
        write(f,y);write(f,z);write(f,g);write(f,eig);write(f,[expected])
print(f'Wrote {path}: {len(cases)} vecVMDDM, {len(diag)} diagonalization, {len(cuc)} CUC cases')
