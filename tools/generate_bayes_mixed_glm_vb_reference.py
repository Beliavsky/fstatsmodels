#!/usr/bin/env python3
"""Deterministic variational-Bayes references from Python statsmodels 0.14.6."""
from __future__ import annotations
from pathlib import Path
import warnings
import numpy as np
from scipy.special import expit
from scipy.optimize import minimize
from statsmodels.genmod.bayes_mixed_glm import BinomialBayesMixedGLM, PoissonBayesMixedGLM

OUT=Path(__file__).resolve().parents[1]/'test'/'fixtures'/'bayes_mixed_glm_vb_reference.dat'
OUT.parent.mkdir(exist_ok=True,parents=True)


def line(out,a):
    out.write(' '.join(f'{float(t):.17e}' for t in np.asarray(a).ravel())+'\n')

with OUT.open('w') as out:
    out.write('12\n')
    for case in range(12):
        rng=np.random.default_rng(6102+case)
        fam=case%2
        n=48+4*(case%4)
        p=2+((case//2)%2)
        q=4+((case//2)%3)*2
        nc=1+(case//4)%2
        fp=1.8+0.2*(case%3)
        vp=0.65+0.1*((case//2)%3)
        x=np.column_stack([np.ones(n),rng.normal(size=(n,p-1))])
        z=np.zeros((n,q))
        g=rng.integers(0,q,size=n)
        z[np.arange(n),g]=1.
        if nc==2:
            # random slopes in second class to test varying random-effects design
            z[:,q//2:]*=x[:,1:2]
            ident=np.r_[np.zeros(q//2,dtype=int),np.ones(q-q//2,dtype=int)]
        else:
            ident=np.zeros(q,dtype=int)
        beta=np.r_[0.10, np.full(p-1,0.40)]
        us=rng.normal(scale=0.35,size=q)
        eta=x@beta+z@us
        if fam==0:
            y=rng.binomial(1,expit(eta)).astype(float)
            model=BinomialBayesMixedGLM(y,x,z,ident,fe_p=fp,vcp_p=vp)
        else:
            y=rng.poisson(np.exp(eta)).astype(float)
            model=PoissonBayesMixedGLM(y,x,z,ident,fe_p=fp,vcp_p=vp)
        k=p+nc+q
        start_mean=np.zeros(k)
        start_mean[p:p+nc]=-0.25
        start_sd=np.full(k,np.exp(-0.5))
        if fam == 0:
            reference_elbo=model.vb_elbo(start_mean,start_sd)
            gm, gs=model.vb_elbo_grad(start_mean,start_sd)
            glogsd=gs*start_sd
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                result=model.fit_vb(mean=start_mean,sd=start_sd,
                                    minim_opts={'gtol':1e-7,'maxiter':2000})
            m=result.params
            sd=np.sqrt(result.cov_params())
            final_elbo=model.vb_elbo(m,sd)
            if caught:
                print('reference warnings case',case, [str(w.message) for w in caught])
        else:
            # statsmodels 0.14.6 approximates E[exp(eta)] with 10-point truncated
            # quadrature, even though it has a closed form.  Use the exact
            # Gaussian log-normal expectation as the Poisson VB reference.
            def exact_poisson(v):
                mu=v[:k];std=np.exp(v[k:])
                b=mu[:p];c=mu[p:p+nc];u=mu[p+nc:]
                bs=std[:p];cs=std[p:p+nc];us=std[p+nc:]
                tm=x@b+z@u
                tv=(x*x)@(bs*bs)+(z*z)@(us*us)
                rate=np.exp(tm+0.5*tv)
                elbo=np.dot(y,tm)-rate.sum()
                elbo+=model._elbo_common(b,bs,c,cs,u,us)
                elbo+=np.log(std).sum()
                gb,gbs,gc,gcs,gu,gus=model._elbo_grad_common(b,bs,c,cs,u,us)
                residual=y-rate
                gb+=x.T@residual
                gu+=z.T@residual
                gbs+=-bs*((x*x).T@rate)+1/bs
                gus+=-us*((z*z).T@rate)+1/us
                gcs+=1/cs
                return -elbo,-np.r_[gb,gc,gu,gbs*bs,gcs*cs,gus*us]
            start=np.r_[start_mean,np.log(start_sd)]
            reference_elbo, minusgrad=exact_poisson(start)
            reference_elbo=-reference_elbo
            gm=-minusgrad[:k]
            glogsd=-minusgrad[k:]
            result=minimize(exact_poisson,start,method='BFGS',jac=True,
                            options={'gtol':1e-7,'maxiter':1800})
            if not result.success:print('reference analytic optimizer note',case,result.message,np.max(np.abs(result.jac)))
            m=result.x[:k]
            sd=np.exp(result.x[k:])
            final_elbo=-exact_poisson(result.x)[0]
        print(f'{case:2d} family={"binomial" if fam==0 else "poisson"} n={n:3d} q={q:2d} prior={fp:.2f},{vp:.2f} elbo={final_elbo:.9f}')
        out.write(f'{n} {p} {q} {fam} {fp:.17e} {vp:.17e}\n')
        out.write(' '.join(map(str,ident))+'\n')
        for i in range(n):
            line(out,np.r_[y[i],x[i],z[i]])
        line(out,[reference_elbo]);line(out,gm);line(out,glogsd)
        line(out,m);line(out,sd);line(out,[final_elbo])
print('Wrote',OUT,OUT.stat().st_size)
