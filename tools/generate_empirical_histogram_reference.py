#!/usr/bin/env python3
"""Deterministic references for empirical ranks and histogram distributions."""
from pathlib import Path
import numpy as np
from scipy import stats
from statsmodels.sandbox.stats import stats_dhuard as dhuard, stats_mstats_short as short

rng = np.random.default_rng(310)
path = Path(__file__).resolve().parents[1] / 'test/fixtures/empirical_histogram_reference.dat'
methods = [('Hazen', .5, .5), ('Weibull',0.,0.), ('California',1.,0.),
           ('Chegodayev',.3,.3), ('Cunnane',.4,.4), ('Gringorten',.44,.44), ('Blom',.375,.375)]
rank_cases = []
hist_cases = []
upstream = 0
for n in [1,2,3,5,16,35,77,140]:
    for tied in [False,True]:
        for im,(method,a,b) in enumerate(methods,1):
            x=rng.normal(size=n)
            if tied: x=np.round(x,0)
            weights=rng.integers(1,12,size=n).astype(float)
            probs=np.array([0.,.0001,.05,.1,.25,.4,.5,.75,.9,.99,1.])
            query=np.linspace(x.min()-1.,x.max()+1.,19)
            rank=stats.rankdata(x,method='average')
            p=(rank-a)/(n+1-a-b)
            z=stats.norm.ppf((rank-.375)/(n+.25))
            q=np.asarray(stats.mstats.mquantiles(x,prob=probs,alphap=a,betap=b))
            vals,idx=np.unique(x,return_index=True)
            order=np.argsort(x,kind='stable')
            pct=np.interp(query,vals,100*p[idx],left=0.,right=100.)
            wpos=np.empty(n); wnorm=np.empty(n)
            wpos[order]=(np.cumsum(weights[order])-a)/(weights.sum()+1-a-b)
            wnorm[order]=(np.cumsum(weights[order])/weights.sum()*n-a)/(n+1-a-b)
            if not tied:
                if method!='Blom':
                    np.testing.assert_allclose(dhuard.empiricalcdf(x,method),p,rtol=0,atol=2e-15);upstream+=1
                np.testing.assert_allclose(short.plotting_positions(x,alpha=a,beta=b),p,atol=2e-15);upstream+=1
                # Upstream weighted constructor uses NumPy copy=False and may reject nonarrays.
                np.testing.assert_allclose(short.plotting_positions_w1d(x,weights,alpha=a,beta=b),wpos,atol=2e-15);upstream+=1
                np.testing.assert_allclose(short.plotting_positions_w1d(x,weights,alpha=a,beta=b,method='normed'),wnorm,atol=2e-15);upstream+=1
                if n>=2:
                    low=(1-a)/(n+1-a-b); high=(n-a)/(n+1-a-b)
                    if method=='Hazen':
                        inner=np.linspace(low,high,10)[1:-1]
                        np.testing.assert_allclose(dhuard.scoreatpercentile(x,100*inner),stats.mstats.mquantiles(x,inner,alphap=a,betap=b),atol=2e-14);upstream+=1
            fd=2*np.diff(stats.mstats.mquantiles(x,[.25,.75],alphap=.5,betap=.5))[0]
            sc=3.49*x.std(); fac=n**(-1/3)
            def nb(w): return max(1,int(np.ceil(np.ptp(x)/(w*fac)))) if w>0 else 1
            rank_cases.append((n,im,a,b,len(probs),len(query),nb(fd if fd>0 else sc),nb(sc),x,weights,probs,query,p,z,q,pct,wpos,wnorm))
for n in [1,2,3,5,12,30]:
    for j in range(12):
        edges=np.cumsum(np.r_[rng.uniform(-3,0),rng.uniform(.1,2,size=n)])
        counts=rng.integers(0,20,size=n).astype(float)
        if counts.sum()==0: counts[0]=1.
        x=np.r_[edges, (edges[1:]+edges[:-1])/2,edges[0]-1,edges[-1]+1]
        p=np.r_[0.,.0001,.05,.2,.5,.8,.99,.9999,1.]
        dist=stats.rv_histogram((counts,edges),density=False)
        # scipy's ppf chooses a different side on flat CDF intervals; the random
        # query grid excludes exact interior cumulative boundaries.
        for i in range(1,len(p)-1):
            if np.any(np.isclose(p[i],np.cumsum(counts)[:-1]/counts.sum(),rtol=0,atol=1e-15)):
                p[i]+=1e-8
        hist_cases.append((n,len(x),len(p),edges,counts,x,p,dist.pdf(x),dist.cdf(x),dist.sf(x),dist.ppf(p),dist.isf(p)))
with path.open('w') as f:
    def wr(x):
        f.write(' '.join(format(float(v),'.17g') for v in np.ravel(x))+'\n')
    f.write(f'{len(rank_cases)} {len(hist_cases)}\n')
    for n,im,a,b,np_,nq,fd,sc,*rows in rank_cases:
        f.write(f'{n} {im} {a:.17g} {b:.17g} {np_} {nq} {fd} {sc}\n')
        for row in rows: wr(row)
    for n,nq,np_,*rows in hist_cases:
        f.write(f'{n} {nq} {np_}\n')
        for row in rows: wr(row)
print(f'{len(rank_cases)} rank/quantile cases, {len(hist_cases)} histogram cases; {upstream} upstream comparisons')
