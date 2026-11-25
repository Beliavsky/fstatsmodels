#!/usr/bin/env python3
"""Deterministic treatment-effect reference cases from statsmodels 0.14.6.

Matches TreatmentEffect.<method>(return_results=False) for the five estimators.
The normal outcome regression and logit selection are both fit by statsmodels.
"""
from pathlib import Path
import numpy as np
from scipy.special import expit
from statsmodels.api import OLS, Logit
from statsmodels.treatment.treatment_effects import TreatmentEffect

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'test' / 'fixtures' / 'treatment_effects_reference.dat'
rng = np.random.default_rng(20261123)
METHOD_GROUPS = [('ipw', g) for g in (-1, 0, 1)] + \
                [('ra', g) for g in (-1, 0, 1)] + \
                [('aipw', -1), ('aipw_wls', -1)] + \
                [('ipw_ra', g) for g in (-1, 0, 1)]


def line(f, values):
    vals = np.atleast_1d(values)
    f.write(' '.join(f'{float(v):.17e}' for v in vals) + '\n')


def main():
    with DEST.open('w') as f:
        ncases=36
        f.write(f'{ncases}\n')
        for case in range(ncases):
            n = 75 + (case % 8) * 17
            k = 2 + (case % 3)
            zextra = (case // 3) % 2
            x = np.column_stack([np.ones(n), rng.normal(size=(n,k-1))])
            z = np.column_stack([x, rng.normal(size=(n,zextra))])
            q=z.shape[1]
            selection = np.linspace(-0.45,0.5,q)
            selection[0] = -0.18 + .05 * (case % 5)
            ps = expit(z @ selection)
            t = rng.binomial(1, ps).astype(int)
            # Verify both groups can fit their regressions with a full-rank design.
            assert min(np.sum(t==0), np.sum(t==1)) > k + 10
            b = np.linspace(0.3,-0.55,k)
            b[0] = 1.0 + 0.2 * (case % 6)
            y = x @ b + t * (1.6 + 0.3*x[:,1]) + rng.normal(scale=1.1,size=n)
            result_select = Logit(t,z).fit(disp=False,maxiter=200)
            scores = result_select.predict()
            te=TreatmentEffect(OLS(y,x),t,results_select=result_select)
            expect=[]
            for method,g in METHOD_GROUPS:
                kw={'effect_group': 'all' if g==-1 else g} if method in {'ipw','ra','ipw_ra'} else {}
                expect.append(np.asarray(getattr(te,method)(return_results=False,**kw),dtype=float))
            f.write(f'{n} {k} {q}\n')
            for i in range(n):
                f.write(f"{y[i]:.17e} {t[i]} " + " ".join(f"{v:.17e}" for v in [*x[i], *z[i], scores[i]]) + "\n")
            line(f,result_select.params)
            line(f,te.results0.params)
            line(f,te.results1.params)
            for result in expect:
                line(f,result)
    print(f'Wrote {ncases} reference datasets to {DEST}')

if __name__=='__main__':main()
