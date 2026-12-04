"""Independent references for paired-proportion CIs and causal HP filtering.

Dependencies: NumPy, SciPy, mpmath, statsmodels (0.14.6 is sufficient).
For ordinary tables cross-check Wilson intervals against statsmodels.
For causal HP, use arbitrary-precision local-level/lagged-level Kalman filtering
and cross-check ordinary smoothing penalties against repeated batch HP fits.
"""
from pathlib import Path
from itertools import product
import numpy as np
import mpmath as mp
from scipy.stats import norm
from statsmodels.stats.proportion import proportion_confint
from statsmodels.tsa.filters.hp_filter import hpfilter

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / 'test' / 'fixtures'
RNG = np.random.default_rng(358)


def paired(table, alpha, z, method):
    # Straightforward high-precision count-based formulas, not the Fortran
    # rationalized normalized-probability expressions.
    a, b, c, d = map(mp.mpf, map(float, table))
    n = a+b+c+d
    p1, p2 = (a+b)/n, (a+c)/n
    diff = p1-p2
    if method == 'wald':
        width = z*mp.sqrt(max(mp.mpf(0), b+c-(b-c)**2/n))/n
        return diff-width, diff+width
    else:
        def wilson(p):
            den = 1+z*z/n
            mid = (p+z*z/(2*n))/den
            half = z*mp.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
            return mid-half, mid+half
        l1, u1 = wilson(p1)
        l2, u2 = wilson(p2)
        den = mp.sqrt((a+b)*(c+d)*(a+c)*(b+d))
        cov = a*d-b*c
        if cov > 0:
            cov = max(cov-n/2, 0)
        phi = cov/den if den else mp.mpf(0)
        lo = diff-mp.sqrt(max(mp.mpf(0), (p1-l1)**2+(u2-p2)**2-2*phi*(p1-l1)*(u2-p2)))
        hi = diff+mp.sqrt(max(mp.mpf(0), (u1-p1)**2+(p2-l2)**2-2*phi*(u1-p1)*(p2-l2)))
        return max(-1, lo), min(1, hi)


def ordinary_paired(table, alpha, method):
    a,b,c,d = map(float,table)
    n=a+b+c+d
    p1,p2=(a+b)/n,(a+c)/n
    diff=p1-p2
    if method == 'wald':
        width=norm.isf(alpha/2)*np.sqrt(max(0,b+c-(b-c)**2/n))/n
        return diff-width,diff+width
    l1,u1=proportion_confint(a+b,n,method='wilson',alpha=alpha)
    l2,u2=proportion_confint(a+c,n,method='wilson',alpha=alpha)
    den=np.sqrt((a+b)*(c+d)*(a+c)*(b+d))
    cov=a*d-b*c
    if cov>0:
        cov=max(0,cov-n/2)
    phi=cov/den if den else 0
    dl,du=p1-l1,u2-p2
    lo=diff-np.sqrt(max(0,dl*dl-2*phi*dl*du+du*du))
    dl,du=u1-p1,p2-l2
    hi=diff+np.sqrt(max(0,dl*dl-2*phi*dl*du+du*du))
    return lo,hi


def generate_paired():
    tables=[v for v in product(range(4),repeat=4) if sum(v)>0]
    tables += [tuple(RNG.integers(0, 10000, 4)) for _ in range(75)]
    tables += [tuple(RNG.uniform(0,50,4)) for _ in range(30)]
    tables += [(10,5,2,20),(0.1,0.2,0.3,0.4),(1,1,1,1),
               (1e-280,0,0,2e-280),(0,1e-280,1e-280,0),
               (1e18,0,0,2e18),(1e18,1,2,2e18),(0,1e18,1e18,0),
               (1e100,0,0,1e100),(1e300,0,0,2e300),(1e300,0,0,1e300),
               (1e300,1e300,1e300,1e300),(1e300,1,2,2e300),
               (1e300,0,0,0),(0,0,0,1e300),(0,1e300,0,0)]
    # More than 650 digits retain the tiny discordance and confidence widths.
    mp.mp.dps=700
    alphas=[0.05, 0.2, 0.9, 1e-20]
    z={a:mp.mpf(float(norm.isf(a/2))) for a in alphas}
    ncases=0; ordinary_checks=0
    with (FIX/'paired_proportion_reference.txt').open('w') as f:
        for i,t in enumerate(tables):
            for alpha in alphas if i%8==0 or i>=len(tables)-16 else [0.05]:
                for method in ['newcomb','wald']:
                    expected=tuple(map(float,paired(t,alpha,z[alpha],method)))
                    if 1 <= sum(t) <= 1e6:
                        ordinary=ordinary_paired(t,alpha,method)
                        np.testing.assert_allclose(ordinary,expected,rtol=1e-11,atol=2e-14)
                        ordinary_checks+=1
                    vals=' '.join(f'{float(v):.17e}' for v in [*t,alpha,*expected])
                    f.write(f'{method} {vals}\n')
                    ncases+=1
    print(f'Paired: {len(tables)} tables, {ncases} reference intervals; {ordinary_checks} ordinary cross-checks')


def hp_mp(x, lamb):
    # Independent level / previous level representation with diffuse start.
    # For small process penalties use enough digits for covariance subtraction.
    with mp.workdps(350 if lamb<1e-100 else 90):
        yy=list(map(mp.mpf,map(float,x)))
        trend=yy[:2]; cycle=[mp.mpf(0)]*min(2,len(yy))
        if len(yy)>2:
            prev,lev=yy[:2]
            p00=mp.mpf(1); p01=mp.mpf(0); p11=mp.mpf(1)
            q=1/mp.mpf(float(lamb))
            for y in yy[2:]:
                pred=2*lev-prev
                a=4*p00-4*p01+p11+q
                b=2*p00-p01
                c=p00
                s=a+1
                innovation=y-pred
                prev=lev+b/s*innovation
                lev=y-innovation/s
                p00=a/s; p01=b/s; p11=c-b*b/s
                trend.append(lev); cycle.append(innovation/s)
        return np.array(cycle,float),np.array(trend,float)


def generate_hp():
    cases=[]
    for n in [1,2,3,4,8,15,32,64,128]:
        x=RNG.normal(size=n).cumsum()+np.arange(n)*.1
        for lam in [1e-8,0.001,1.,6.25,1600.,129600.,1e8,1e16]:
            cases.append((x,lam,1.))
    for lam in [1e-300,1e-200,1e200,1e300]:
        cases.append((RNG.normal(size=32),lam,1.))
    for scale in [1e-280,1e280,1.]:
        for x in [np.arange(40,dtype=float),np.zeros(40),np.ones(40),
                  np.r_[np.zeros(10),RNG.normal(size=30)],
                  np.r_[RNG.normal(size=39),1e8],RNG.normal(size=40)]:
            cases.append((x,1600.,scale))
    prefix=0
    with (FIX/'hp_one_sided_reference.txt').open('w') as f:
        f.write(f'{len(cases)}\n')
        for x,lam,scale in cases:
            # References take exactly the binary64 inputs that will be read.
            xx=np.array(x*scale)
            xxnorm=xx/scale
            c,t=hp_mp(xxnorm,lam)
            if 1e-8 <= lam <= 129600. and scale==1.:
                for i in range(2,len(x)):
                    cp,tp=hpfilter(xx[:i+1],lamb=lam)
                    np.testing.assert_allclose([cp[-1],tp[-1]],[c[i],t[i]],rtol=3e-9,atol=3e-9)
                    prefix+=1
            f.write(f'{len(x)} {lam:.17e} {scale:.17e}\n')
            for vals in [xx,c,t]:
                f.write(' '.join(f'{v:.17e}' for v in vals)+'\n')
    print(f'HP: {len(cases)} series, {prefix} cross-checked prefix endpoints')


if __name__ == '__main__':
    generate_paired()
    generate_hp()
