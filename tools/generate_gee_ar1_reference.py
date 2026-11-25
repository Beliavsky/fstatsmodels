#!/usr/bin/env python3
"""Deterministic Python statsmodels GEE AR(1) (grid=True) reference fixtures."""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from statsmodels.genmod.cov_struct import Autoregressive
from scipy.special import expit

root = Path(__file__).resolve().parents[1]
output = root / 'test' / 'fixtures' / 'gee_ar1_reference.dat'
output.parent.mkdir(exist_ok=True)
rng = np.random.default_rng(224011)
case_list=[]
for fam_id, family in enumerate((sm.families.Gaussian(), sm.families.Binomial(), sm.families.Poisson()), 1):
    for target_rho in (-.25, .05, .35, .65):
        for variant in range(5):
            p=2+(variant%2)
            ng=19+variant*3
            sizes = rng.integers(3,8,size=ng)
            if variant==3: sizes[::7]=1
            n=int(sizes.sum())
            group=np.repeat(np.arange(ng),sizes)
            x=np.column_stack([np.ones(n),rng.normal(size=(n,p-1))])
            if p==2:
                beta=np.array([.3,.48])
            else:
                beta=np.array([.3,.48,-.18])
            if fam_id==2: beta[0]=-.26
            if fam_id==3: beta[0]=-.05; beta[1]=.24
            offset=rng.uniform(-.2,.2,n) if variant%2==0 else np.zeros(n)
            cor_err=np.empty(n)
            cursor=0
            for size in sizes:
                noises=rng.standard_normal(size)
                for j in range(1,size):
                    noises[j]=target_rho*noises[j-1]+np.sqrt(1-target_rho**2)*noises[j]
                cor_err[cursor:cursor+size]=noises
                cursor+=size
            eta=x@beta+offset
            if fam_id==1: y=eta+.9*cor_err
            elif fam_id==2: y=rng.binomial(1,expit(eta+.75*cor_err)).astype(float)
            else: y=rng.poisson(np.exp(eta+.35*cor_err)).astype(float)
            if variant in (2,4):
                # Interleave clusters but preserve the order within each cluster.
                within=np.concatenate([np.arange(k) for k in sizes])
                perm=np.lexsort((group,within))
                group=group[perm];x=x[perm];y=y[perm];offset=offset[perm]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                fit=sm.GEE(y,x,group,family=family,
                           cov_struct=Autoregressive(grid=True),offset=offset)
                ans=fit.fit(maxiter=250,ctol=1e-12)
            if not ans.converged:
                raise RuntimeError(f'Python failed convergence {fam_id},{target_rho},{variant}')
            rho=float(ans.cov_struct.dep_params)
            if abs(rho)>.96:
                raise RuntimeError(f'Python extreme rho {rho}')
            case_list.append((fam_id,n,p,y,x,group,offset,ans,rho))

with output.open('w', encoding='utf-8') as f:
    f.write(f'{len(case_list)}\n')
    for fam_id,n,p,y,x,group,offset,ans,rho in case_list:
        f.write(f'{fam_id} {n} {p}\n')
        for i in range(n):
            row=[y[i],offset[i],*x[i]]
            f.write(f'{int(group[i])+1000} '+' '.join(f'{v:.17e}' for v in row)+'\n')
        f.write(' '.join(f'{z:.17e}' for z in (*ans.params,rho,float(ans.scale)))+'\n')
        for mat in (ans.cov_params(),ans.cov_naive):
            for row in mat:
                f.write(' '.join(f'{z:.17e}' for z in row)+'\n')
        for m in ans.fittedvalues:
            f.write(f'{m:.17e}\n')
print(f'Wrote {len(case_list)} reference cases to {output}, {sum(z[1] for z in case_list)} total observations.')
