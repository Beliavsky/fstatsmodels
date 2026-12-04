#!/usr/bin/env python3
"""Independent dense Gaussian and Fourier-feature references for v0.343.0."""
from pathlib import Path
import numpy as np
from generate_serial_dependence_reference import scaled, weights

ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(34300)

def standardize(x):
    u=np.zeros_like(x)
    for j in range(x.shape[1]):
        v=x[:,j]
        if np.all(v==v[0]): continue
        z=scaled(v)
        u[:,j]=z/np.sqrt(np.mean(z*z))
    return u

def reference(x,d,bw,b,seed,wild,omega):
    u=standardize(x); n,p=u.shape
    w=weights(n,b,seed,wild)
    lags=np.zeros((b+1,d))
    for j in range(1,d+1):
        m=n-j
        if m==1: continue
        r=u[j:]-u[j:].mean(axis=0)
        v=w[:,j:,None]*r[None,:,:]
        if omega is None:
            z=u[:m,None,:]-u[None,:m,:]
            with np.errstate(over='ignore',under='ignore'):
                K=np.expm1(-0.5*np.sum((z/bw)**2,axis=2))
            H=np.eye(m)-np.ones((m,m))/m
            K=H@K@H
            a=np.einsum('bip,ij,bjp->b',v,K,v)
        else:
            phase=u[:m]@omega/bw
            # Numerically stable real and imaginary parts of exp(i*phase)-1.
            phi=np.concatenate((-2*np.sin(phase/2)**2,np.sin(phase)),axis=1)
            phi-=phi.mean(axis=0)
            a=np.sum(np.einsum('bip,if->bpf',v,phi)**2,axis=(1,2))/omega.shape[1]
        lags[:,j-1]=np.maximum(a,0)/(m*(np.pi*j)**2)
    stats=lags.sum(axis=1)
    tol=256*np.finfo(float).eps*np.maximum(np.maximum(abs(stats[1:]),abs(stats[0])),np.finfo(float).tiny)
    pv=(1+np.count_nonzero(stats[1:]>=stats[0]-tol))/(b+1) if b else 0.
    return stats[0],pv,np.sqrt(pv*(1-pv)/(b+1)),lags[0],stats[1:]

def main():
    path=ROOT/'test'/'fixtures'/'multivariate_spectral_reference.dat'
    with path.open('w') as out:
        def line(x):
            out.write(' '.join(f'{float(v):.17e}' for v in np.asarray(x).ravel())+'\n')
        print(120,file=out)
        for c in range(120):
            n=[3,8,13,26,53,11,37][c%7]
            p=[1,2,4,8,17,3][(c//2)%6]
            d=min(n-1,[1,2,5,10,n-1][c%5]); b=[0,7,19,29][(c//3)%4]
            method=c%2; wild=1+c%3; seed=12345+7919*c; ps=54321+3571*c
            bw=[0.2,0.7,1.,2.5,10.,1e5][(c//4)%6]
            x=rng.normal(size=(n,p)); kind=(c//5)%8
            if kind==1: x[1:]+=0.7*(x[:-1]**2-1)
            if kind==2: x=np.round(x*2)/2
            if kind==3: x=1e12+np.round(x*8)/8
            if kind==4: x*=1e-250
            if kind==5: x*=1e250
            if kind==6: x=np.clip(x,-1,1)*1.7e308
            if kind==7 and p>1: x[:,1:]=x[:,0,None]; x[:,-1]=12.
            if np.all(x==x[0]): x[0,0]=0.123
            f=[1,3,11,25][c%4] if method else 0
            supplied=method and c%4==1
            if method:
                if supplied: omega=rng.normal(size=(p,f))
                else: omega=weights(p,f,ps,3)[1:].T
            else: omega=None
            ref=reference(x,d,bw,b,seed,wild,omega)
            print(n,p,d,b,seed,wild,method,f,ps,int(supplied),file=out)
            line([bw]); line(x.T)
            if method: line(omega.T)
            line(ref[:3]); line(ref[3])
            if b: line(ref[4])
    print(path)
if __name__=='__main__': main()
