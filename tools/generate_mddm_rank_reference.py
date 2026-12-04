#!/usr/bin/env python3
"""Independent NumPy reference for adjacent-eigenvalue rank selection and block bootstrap."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(3332026)


def select(lam, limit, ridge, tol):
    lam = np.maximum(np.asarray(lam), 0.)
    rel = lam / lam[0] if lam[0] else np.zeros_like(lam)
    rank = int(np.sum(rel > tol))
    eligible = (np.arange(len(lam)-1) < limit) & (rel[:-1] > tol)
    ratios = np.zeros(len(lam)-1)
    ratios[eligible] = (rel[1:][eligible]+ridge)/(rel[:-1][eligible]+ridge)
    chosen = 0 if not rank else (1 if len(lam)==1 else np.where(eligible)[0][np.argmin(ratios[eligible])]+1)
    return int(chosen), rank, rel, ratios, eligible


def spectrum(y, k, joint):
    # Direct dense matrices, independently of the Fortran accumulation code.
    def term(x, r):
        r = r-r.mean(axis=0)
        a = np.linalg.norm(x[:,None,:]-x[None,:,:], axis=2)
        m = -(r.T@a@r)/len(r)**2
        return (m+m.T)/2
    if joint:
        x = np.concatenate([y[k-j:len(y)-j] for j in range(1,k+1)], axis=1)
        mat = term(x, y[k:])
    else:
        mat = sum(term(y[:-j], y[j:]) for j in range(1,k+1))
    return np.maximum(np.linalg.eigvalsh(mat)[::-1], 0.)


def circular_samples(y, nb, block, seed):
    state = seed
    n = len(y)
    for _ in range(nb):
        indices = []
        while len(indices)<n:
            state = 16807*state % 2147483647
            start = int((state/2147483647)*n)
            indices.extend((start+np.arange(min(block,n-len(indices))))%n)
        yield y[indices]


def write(f, a):
    a = np.asarray(a).ravel(order='F')
    # A blank line for empty arrays is harmless to list-directed reads, but
    # the corresponding Fortran reads are skipped.
    if a.size:
        f.write(' '.join(str(int(v)) if a.dtype.kind in 'biu' else f'{v:.17e}' for v in a)+'\n')


spectra = []
for a in [[0.], [1.], [0.,0.], [1.,0.], [1.,1.], [10.,1.,.1], [1.,.2,.2,0.,0.],
          [1.,.01,.0001,0.], [1.,.5,1e-16,1e-17], [1.,.5,.25,.125], [1.,1.,1.,1.]]:
    for ridge in [0., .001, .2]:
        p=len(a)
        spectra.append((np.array(a), max(1,p-1), ridge, 64*np.finfo(float).eps*p))
for i in range(90):
    p=int(rng.integers(2,25)); k=int(rng.integers(1,p));
    a=np.sort(10.**rng.uniform(-18,0,p))[::-1]; a/=a[0]
    if i%3==0: a[int(rng.integers(1,p)):]=0.
    a=np.ldexp(a,[-900,0,900][i%3]); ridge=[0., .0001, .05][i%3]
    tol=[0.,1e-12, .005][(i//3)%3]
    spectra.append((a,k,ridge,tol))
series=[]
for i in range(86):
    p=[1,2,3,4,5][i%5]; n=int(rng.integers(20,56)); k=int(rng.integers(1,4));
    joint=bool((i//5)%2); limit=int(rng.integers(1,max(2,p)))
    nb=[0,13,23,31][i%4]; block=min(n-1,max(k+1,int(rng.integers(4,13)))) if nb else 0
    seed=int(rng.integers(1,2147483647)); choose=bool(nb and i%3==0)
    y=rng.normal(size=(n,p))
    if i%7==0: y[:]=0.
    elif i%7==1: y=np.outer(y[:,0], np.arange(1,p+1))
    elif i%7==2: y=np.round(y)
    elif i%7==3:
        for t in range(1,n): y[t,:max(1,p//2)] += .9*y[t-1,:max(1,p//2)]
        y[:,0]*=3.
    elif i%7==4: y[:,0]*=20.
    elif i%7==5: y[:,-1]=2.
    ex=[0,-400,400,0,100,-100][i%6]
    regular=i%2==1
    default_ridge=bool(regular and i%3==1)
    ridge=(1/np.sqrt(n-k) if default_ridge else .01) if regular else 0.
    tol=64*np.finfo(float).eps*p
    eig=spectrum(y,k,joint)
    rank,_,rel,ratios,eligible=select(eig,limit,ridge,tol)
    # A constant resampled series has the exact zero matrix.
    draws=[select(spectrum(b,k,joint),limit,ridge,tol)[0] for b in circular_samples(y,nb,block,seed)]
    counts=np.bincount(draws,minlength=p+1) if nb else np.zeros(p+1,dtype=int)
    mode=int(np.argmax(counts)) if nb else -1
    series.append((y,k,joint,limit,ridge,default_ridge,nb,block,seed,choose,ex,rank,mode,rel,ratios,eligible,draws,counts))

path=ROOT/'test/fixtures/mddm_rank_reference.dat'
with path.open('w') as f:
    f.write(f'{len(spectra)} {len(series)}\n')
    for a,lim,ridge,tol in spectra:
        rank,num,rel,q,valid=select(a,lim,ridge,tol)
        f.write(f'{len(a)} {lim} {ridge:.17e} {tol:.17e} {rank} {num}\n')
        write(f,a); write(f,rel);write(f,q);write(f,valid.astype(int))
    for y,k,joint,limit,ridge,default,nb,block,seed,choose,ex,rank,mode,rel,q,eligible,draws,counts in series:
        n,p=y.shape
        f.write(f'{n} {p} {k} {int(joint)} {limit} {ridge:.17e} {int(default)} {nb} {block} {seed} {int(choose)} {ex} {rank} {mode}\n')
        write(f,y);write(f,rel);write(f,q);write(f,eligible.astype(int));write(f,draws);write(f,counts)
print(f'{len(spectra)} spectrum cases, {len(series)} series, {sum(s[6] for s in series)} bootstrap draws -> {path}')
