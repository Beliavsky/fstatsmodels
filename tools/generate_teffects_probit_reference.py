#!/usr/bin/env python3
"""Full stacked sandwich via complex-step Jacobians, with Probit MLE.
Generate using statsmodels 0.14.6 and SciPy; direct GMM checks use its
supported ATE/ATT/ATU combinations on moderate, unclipped designs.
"""
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from statsmodels.api import OLS, Probit
from statsmodels.treatment.treatment_effects import TreatmentEffect
from generate_teffects_targets_reference import reference, line, METHODS

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'test/fixtures/teffects_probit_reference.dat'

def main():
    rng = np.random.default_rng(3672026)
    ncases = 30
    direct = 0
    max_direct = 0.
    with DEST.open('w') as f:
        f.write(f'{ncases}\n')
        for i in range(ncases):
            n=120+31*(i%6); k=1+i%4; q=1+i%5
            x=np.column_stack([np.ones(n),rng.normal(size=(n,k-1))])
            z=np.column_stack([np.ones(n),rng.normal(size=(n,q-1))])
            for j in range(1,min(k,q)): z[:,j]=x[:,j]
            gamma=rng.normal(scale=.22 if i<5 else .4,size=q)
            gamma[0]=-.25+.1*(i%5)
            if i>=5 and q>1: gamma[1]=.4+.17*(i%5)
            known=ndtr(z@gamma)
            t=rng.binomial(1,known)
            y=x@rng.normal(size=k)+t*(1+x@rng.normal(scale=.4,size=k))
            y+=rng.normal(size=n)*(.5+known+t*.3)
            if i>=25: y*=10.**(i-27)
            probit=Probit(t,z).fit(disp=False, tol=1e-12)
            assert probit.mle_retvals['converged']
            prob=probit.predict()
            bounds=(.09+.03*(i%4),.73+.04*(i%5))
            # Rescale some selection columns, not outcome columns; probabilities
            # and influence functions are invariant to a change of units.
            scale=np.ones(q)
            if i>=20: scale=10.**np.linspace(-60.,60.,q)
            f.write(f'{n} {k} {q}\n'); line(f,bounds); line(f,probit.params/scale)
            for j in range(n): line(f,[y[j],t[j],*x[j],*(z[j]*scale),prob[j]])
            for clip in (False,True):
                b=bounds if clip else (0.,1.)
                for m in METHODS:
                    for grp in (-1,0,1):
                        ref=reference(y,x,z,t,prob,probit.params,m,grp,b,selection_link='probit')
                        for a in ref: line(f,a)
                        if not clip and i<5 and k>1 and q>1 and m=="ipw" and prob.min()>.01 and prob.max()<.99 and (m not in ('aipw','aipw_wls') or grp==-1):
                            te=TreatmentEffect(OLS(y,x),t,results_select=probit)
                            kw={} if m in ('aipw','aipw_wls') else {'effect_group':'all' if grp==-1 else grp}
                            rr=getattr(te,m)(**kw)
                            a=np.array([[1,0],[0,1],[1,1]])
                            cv=a@rr.results_gmm.cov_params()[:2,:2]@a.T
                            err=max(np.max(abs(rr.effect-ref[0])/np.maximum(1,abs(ref[0]))),np.max(abs(cv-ref[1])/np.maximum(1,abs(ref[1]))))
                            assert err<1e-5,(i,m,grp,err)
                            direct+=1; max_direct=max(max_direct,err)
    print(f'{ncases} datasets, {ncases*30} configurations, {direct} direct statsmodels GMM comparisons, max direct error {max_direct:.3g}')

if __name__=='__main__': main()
