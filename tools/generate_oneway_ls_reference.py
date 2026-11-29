#!/usr/bin/env python3
"""Generate grouped-regression benchmarks with statsmodels 0.14.6 and SciPy."""
from itertools import combinations
from pathlib import Path
import numpy as np
import scipy.stats as st
import statsmodels.api as sm
from statsmodels.sandbox.regression.onewaygls import OneWayLS

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test/fixtures/oneway_ls_reference.dat'
COV = ['nonrobust', 'HC0', 'HC1', 'HC2', 'HC3']
RNG = np.random.default_rng(278)


def write(f, *vals):
    a = np.concatenate([np.asarray(x).ravel(order='F') for x in vals])
    f.write(' '.join(f'{v:.17e}' for v in a) + '\n')


def testvec(model, r):
    test = model.f_test(r)
    stat = float(test.fvalue)
    df = r.shape[0]
    return [stat, float(test.pvalue), stat*df, st.chi2.sf(stat*df, df)]


def independent_fit(x, y, w):
    xw = x*np.sqrt(w[:, None])
    b = np.linalg.lstsq(xw, y*np.sqrt(w), rcond=None)[0]
    ss = np.sum(w*(y-x@b)**2)
    return b, ss


def main():
    ncases, direct, count = 16, 0, 0
    with OUT.open('w') as f:
        f.write(f'{ncases}\n')
        for case in range(ncases):
            ng = 2 + case % 4
            labels = np.array([-1000000007, -9, 0, 53, 2147483647])[:ng]
            # Explicit, added, absent, or intercept-only design.
            option = case % 5
            kraw = 1 + (case//3) % 3
            counts = 16 + RNG.integers(0, 23, size=ng)
            group = np.repeat(labels, counts)
            n = group.size
            gid = np.repeat(np.arange(ng), counts)
            xraw = RNG.normal(size=(n, kraw)) + 0.25*gid[:, None]
            add = option in (1, 4)
            if option == 0:
                xraw[:, 0] = 1
            if option == 3:
                xraw = np.ones((n, 1))
            if option == 4:
                xraw = np.empty((n, 0))
            x = np.c_[np.ones(n), xraw] if add else xraw
            k = x.shape[1]
            common = RNG.normal(size=k)
            betas = np.tile(common, (ng, 1))
            if case % 3:
                betas += RNG.normal(size=betas.shape)*0.4
            noise = np.ones(n) if case % 2 == 0 else (0.35 + gid*0.85)
            if case % 4 == 3 and k > 1:
                noise = noise*(0.5+np.abs(x[:, -1]))
            y = np.sum(x*betas[gid], axis=1) + noise*RNG.normal(size=n)
            p = RNG.permutation(n)
            group, gid, xraw, x, y = group[p], gid[p], xraw[p], x[p], y[p]
            joint_x = np.column_stack([x] + [x*(gid[:, None]==g) for g in range(1, ng)])
            bygroup = [sm.OLS(y[gid==g], x[gid==g]).fit() for g in range(ng)]
            scales = np.array([r.mse_resid for r in bygroup])
            group_beta = np.array([r.params for r in bygroup]).T
            q = k*(ng-1)
            df = n-k*ng
            r_all = np.eye(k*ng)[k:]
            pairs = list(combinations(range(ng), 2))
            df_g = counts-k
            bartlett = (df*np.log(np.sum(df_g*scales)/df) - np.dot(df_g, np.log(scales))) / (
                1+(np.sum(1/df_g)-1/df)/(3*(ng-1)))
            # Compare actual upstream OneWayLS for ordinary and legacy WLS.
            for het in [False, True]:
                upstream = OneWayLS(y, x, group, het=het)
                upstream.fitjoint(); upstream.fitpooled()
                weights = np.sqrt(scales[gid]) if het else np.ones(n)
                for actual, design in [(upstream.lsjoint,joint_x),(upstream.lspooled,x)]:
                    b, ss = independent_fit(design,y,weights)
                    np.testing.assert_allclose(actual.params,b,rtol=1e-10,atol=1e-10)
                    np.testing.assert_allclose(actual.ssr,ss,rtol=1e-10)
                joint_ref = sm.WLS(y,joint_x,weights=weights).fit()
                _, tests = upstream.ftest_summary()
                np.testing.assert_allclose(tests[0][1][:2],testvec(joint_ref,r_all)[:2],rtol=1e-10,atol=1e-12)
                for (a,b), (_, result) in zip(pairs, tests[1:]):
                    r=np.zeros((k,k*ng))
                    if a:
                        r[:,a*k:(a+1)*k]=np.eye(k)
                    r[:,b*k:(b+1)*k]=-np.eye(k)
                    np.testing.assert_allclose(result[:2],testvec(joint_ref,r)[:2],rtol=1e-10,atol=1e-12)
                lr = 2*(upstream.lsjoint.llf-upstream.lspooled.llf)
                np.testing.assert_allclose(upstream.lr_test(),[lr,st.chi2.sf(lr,q),q],rtol=1e-10,atol=1e-12)
                direct += 1
            if k == 1 and np.all(x == 1):
                np.testing.assert_allclose(sm.OLS(y,joint_x).fit().f_test(r_all).fvalue,
                    st.f_oneway(*[y[gid==g] for g in range(ng)]).statistic,rtol=1e-10,atol=1e-10)
            f.write(f'{n} {xraw.shape[1]} {k} {ng} {int(add)}\n')
            f.write(' '.join(map(str,group))+'\n')
            write(f,y)
            if xraw.size:
                write(f,xraw)
            f.write(' '.join(map(str,labels))+'\n')
            f.write(' '.join(map(str,counts))+'\n')
            write(f,scales,group_beta)
            write(f,bartlett,st.chi2.sf(bartlett,ng-1))
            for mode in range(3):
                w = [np.ones(n),1/scales[gid],np.sqrt(scales[gid])][mode]
                for ci, ct in enumerate(COV,1):
                    pooled = sm.WLS(y,x,weights=w).fit(cov_type=ct)
                    joint = sm.WLS(y,joint_x,weights=w).fit(cov_type=ct)
                    for fitted, design in [(pooled,x),(joint,joint_x)]:
                        b,ss=independent_fit(design,y,w)
                        np.testing.assert_allclose(fitted.params,b,rtol=1e-10,atol=1e-10)
                        np.testing.assert_allclose(fitted.ssr,ss,rtol=1e-10)
                    f.write(f'{mode} {ci}\n')
                    write(f,w)
                    write(f,pooled.params,pooled.cov_params(),pooled.bse,pooled.pvalues)
                    write(f,joint.params,joint.cov_params(),joint.bse,joint.pvalues)
                    write(f,pooled.fittedvalues,joint.fittedvalues)
                    write(f,pooled.ssr,joint.ssr,pooled.scale,joint.scale,pooled.llf,joint.llf)
                    write(f,testvec(joint,r_all))
                    chow = (pooled.ssr-joint.ssr)*df/(joint.ssr*q)
                    lr = 2*(joint.llf-pooled.llf)
                    write(f,chow,st.f.sf(chow,q,df),lr,st.chi2.sf(lr,q))
                    for a,b in pairs:
                        r=np.zeros((k,k*ng))
                        if a:
                            r[:,a*k:(a+1)*k]=np.eye(k)
                        r[:,b*k:(b+1)*k]=-np.eye(k)
                        write(f,testvec(joint,r))
                    for g in range(ng):
                        m=sm.OLS(y[gid==g],x[gid==g]).fit(cov_type=ct)
                        write(f,m.cov_params(),m.pvalues)
                    count += 1
    print(f'{count} benchmark fits, {direct} direct upstream comparisons; {OUT}')


if __name__ == '__main__':
    main()
