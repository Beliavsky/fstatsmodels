#!/usr/bin/env python3
"""Independent DetSMM reference, using dense NumPy WLS and SciPy scale roots.
Initial S estimates are taken from the independently generated RLMDetS fixture.
The fixed and adaptive M paths use different scale-update rules.
"""
from pathlib import Path
import numpy as np
from scipy.stats import norm
from generate_dets_reference import solve_scale, rho
from generate_detmm_reference import tuning


def steps(a, y, beta, s, c, cs, b, adaptive, limit, tol):
    r = y - a @ beta
    if adaptive:
        s = solve_scale(r*r, cs, b)
    conv = False
    for it in range(1, limit+1):
        w = 1-np.minimum((r/(c*s))**2, 1.)
        beta, _, rank, _ = np.linalg.lstsq(a*w[:, None], y*w, rcond=None)
        if rank != a.shape[1]:
            raise np.linalg.LinAlgError('singular WLS')
        nr = y - a @ beta
        ss = solve_scale(nr*nr, cs, b) if adaptive else s
        conv = max(np.max(abs(nr-r)), abs(ss-s))/max(ss,s) <= tol
        r, s = nr, ss
        if conv:
            break
    return beta, s, it, int(conv)


def reference(a, y, beta, s, c, cs, b, binding, limit, tol):
    initial_loss = rho(((y-a@beta)/(c*s))**2).mean()
    fixed, fs, fi, fc = steps(a,y,beta,s,c,cs,b,False,limit,tol)
    ab, asc, ai, ac = np.zeros_like(beta), 0., 0, 0
    used = False
    if not binding:
        ab, asc, ai, ac = steps(a,y,beta,s,c,cs,b,True,limit,tol)
        used = asc < fs
    par, scale = (ab, asc) if used else (fixed,fs)
    r = y-a@par; v = np.minimum((r/(c*scale))**2,1.); w=(1-v)**2
    deriv=(1-v)*(1-5*v); psi=np.sign(r)*c*np.sqrt(v)*w
    n,p=a.shape; m=deriv.mean(); k=1+p/n*np.var(deriv)/m**2
    cov=k*k*np.sum(psi**2)/(n-p)*scale**2/m**2*np.linalg.inv(a.T@a)
    z=par/np.sqrt(np.diag(cov))
    return (fixed,ab,asc,fi,fc,ai,ac,int(used),par,scale,r,w,cov,z,2*norm.sf(abs(z)),
            initial_loss,rho(v).mean())


def main():
    root=Path(__file__).resolve().parents[1]/'test/data'
    def line(f,a):
        f.write(' '.join(f'{v:.17e}' for v in np.ravel(a,order='F'))+'\n')
    selected=0; tried=0
    with (root/'rlm_det_s_reference.txt').open() as src, (root/'rlm_det_smm_reference.txt').open('w') as f:
        nc=int(src.readline()); f.write(f'{nc}\n')
        for i in range(nc):
            n,p,h,mi,ms,incl,ncol,ne,b,tol=map(float,src.readline().split())
            n,p,h,mi,ms,incl,ncol,ne=map(int,(n,p,h,mi,ms,incl,ncol,ne))
            def rd(): return np.fromstring(src.readline(),sep=' ')
            x=rd().reshape(n,p,order='F'); y=rd()
            cols=rd().astype(int) if ncol else np.empty(0,dtype=int)
            extra=rd().reshape(p,ne,order='F') if ne else np.empty((p,0))
            cs=rd()[0]; sbeta=rd(); ss=rd()[0]
            for _ in range(7): rd()  # residuals, weights, covariance, z, p, selected start, convergence
            rd()  # candidate scales
            ys=max(abs(y)); xs=np.max(abs(x),axis=0); a=x/xs; yy=y/ys
            eff=[.75,.8,.85,.9,.95,.975,.99,.9999][i%8]
            c=tuning(1,eff); limit=2 if i%11==0 else 100
            explicit=(i%3==0)
            ini=sbeta.copy(); s=ss
            if explicit:
                s*= [0.85,1.4,2.0][(i//3)%3]
                ini += (i%4-1.5)*0.002
            f.write(f'{n} {p} {h} {mi} {ms} {incl} {ncol} {ne} {int(explicit)} {limit} {b:.17e} {tol:.17e} {eff:.17e}\n')
            line(f,x); line(f,y)
            if ncol: f.write(' '.join(map(str,cols))+'\n')
            if ne: line(f,extra)
            for arr in (c,cs,ini,s): line(f,arr)
            for binding in (True,False):
                res=reference(a,yy,ini,s,c,cs,b,binding,limit,tol)
                selected+=res[7]; tried+=not binding
                for arr in res: line(f,arr)
    print(f'Generated {nc} datasets, {2*nc} fits; adaptive selected {selected}/{tried}')

if __name__=='__main__': main()
