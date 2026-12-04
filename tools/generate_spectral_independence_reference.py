#!/usr/bin/env python3
"""Independent NumPy references for Gaussian-integrated ECF serial independence."""
from pathlib import Path
import numpy as np
from generate_multivariate_spectral_reference import standardize
from generate_serial_dependence_reference import weights

ROOT = Path(__file__).resolve().parents[1]

def permutations(n, b, seed):
    modulus = 2147483647
    state = seed
    out = [np.arange(n)]
    for _ in range(b):
        a = np.arange(n)
        for i in range(n, 1, -1):
            limit = (modulus - 1) // i * i
            while True:
                state = state * 48271 % modulus
                if state - 1 < limit:
                    break
            k = (state - 1) % i
            a[i-1], a[k] = a[k], a[i-1]
        out.append(a)
    return np.asarray(out)

def reference(x, d, bw, b, seed, omega):
    u = standardize(x)
    n = len(u)
    if omega is None:
        with np.errstate(over='ignore', under='ignore'):
            g = np.expm1(-0.5*np.sum(((u[:,None,:]-u[None,:,:])/bw)**2, axis=2))
    else:
        # Use independently generated pairs of frequencies, with real/imaginary features.
        phases = np.einsum('np,prf->nrf',u,omega)/bw
        phi = np.stack((-2*np.sin(phases/2)**2, np.sin(phases)), axis=-1)
    lags = np.zeros((b+1,d))
    for q, perm in enumerate(permutations(n,b,seed)):
        for j in range(1,d+1):
            m=n-j
            if m==1: continue
            if omega is None:
                a=g[np.ix_(perm[:m],perm[:m])]; z=g[np.ix_(perm[j:],perm[j:])]
                h=np.eye(m)-np.ones((m,m))/m
                stat=np.sum((h@a@h)*(h@z@h))
            else:
                a=phi[perm[:m],0,:,:]; z=phi[perm[j:],1,:,:]
                a=a-a.mean(axis=0); z=z-z.mean(axis=0)
                cross=np.einsum('nfi,nfj->fij',a,z)
                stat=np.sum(cross**2)/omega.shape[2]
            lags[q,j-1]=max(0.,stat)/(m*(np.pi*j)**2)
    stats=lags.sum(axis=1)
    def pv(v):
        tol=256*np.finfo(float).eps*np.maximum(np.maximum(abs(v[1:]),abs(v[0])),np.finfo(float).tiny)
        return (1+np.count_nonzero(v[1:]>=v[0]-tol,axis=0))/(b+1)
    pvalue=pv(stats); lagp=pv(lags)
    return [stats[0],pvalue,np.sqrt(pvalue*(1-pvalue)/(b+1))],lags[0],lagp,stats[1:]

def main():
    rng=np.random.default_rng(34400)
    path=ROOT/'test/fixtures/spectral_independence_reference.dat'
    with path.open('w') as out:
        def line(a): print(' '.join(f'{v:.17e}' for v in np.asarray(a).ravel()),file=out)
        print(100,file=out)
        for c in range(100):
            n=[3,8,13,24,37,51,19][c%7]; p=[1,2,5,9,17][(c//2)%5]
            d=min(n-1,[1,2,4,9,n-1][c%5]); b=[0,7,13,23][(c//3)%4]
            mode=c%2; f=[3,5,13,25][c%4] if mode else 0
            seed=12345+c*7919; ps=54321+c*3571; supplied=mode and c%4==1
            bw=[.25,.7,1.,2.,8.,1e5][(c//4)%6]
            x=rng.normal(size=(n,p)); kind=(c//3)%8
            if kind==1:
                for i in range(1,n): x[i]*=np.sqrt(.2+.7*x[i-1]**2)
            if kind==2: x=np.round(x*2)/2
            if kind==3: x=1e12+np.round(x*8)/8
            if kind==4: x*=1e-250
            if kind==5: x*=1e250
            if kind==6: x=np.clip(x,-1,1)*1.7e308
            if kind==7 and p>1: x[:,1:]=x[:,0,None]; x[:,-1]=12.
            if np.all(x==x[0]): x[0,0]=0.123
            if mode:
                if supplied: omega=rng.normal(size=(p,2,f))
                else: omega=weights(p,2*f,ps,3)[1:].reshape(f,2,p).transpose(2,1,0)
            else: omega=None
            result, lag, lagp, draws=reference(x,d,bw,b,seed,omega)
            print(n,p,d,b,mode,f,seed,ps,int(supplied),file=out)
            line([bw]); line(x.T)
            if mode: line(omega.transpose(2,1,0))
            line(result); line(lag); line(lagp)
            if b: line(draws)
    print(path)

if __name__=='__main__': main()
