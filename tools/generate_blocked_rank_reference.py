#!/usr/bin/env python3
"""Independent rank, permutation covariance, ANOVA and paired-test references."""
from pathlib import Path
from itertools import permutations, combinations
from functools import lru_cache
import numpy as np
from scipy import stats
from scipy.sparse.csgraph import connected_components
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.descriptivestats import sign_test

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(322_2026)

@lru_cache(None)
def permcov(r):
    # Exact population covariance over every permutation, independent of the
    # closed-form diagonal/off-diagonal implementation in Fortran.
    r = np.asarray(r)
    p = np.array(list(permutations(r)))
    return p.T @ p / len(p)


def complete(data):
    n,k = data.shape
    ranks = stats.rankdata(data,axis=1)
    centered = ranks-(k+1)/2
    c = np.sum(centered**2)
    tie = c/(n*k*(k*k-1)/12)
    sums = centered.sum(axis=0)
    mean = sums/n
    b = n*np.sum(mean**2)
    w = b/c
    q = n*(k-1)*w
    # Independent ANOVA decomposition of centered rank scores.
    residual = np.sum((centered-mean)**2)
    f = (n-1)*b/residual if residual>0 else np.inf
    if k>=3:
        upstream = stats.friedmanchisquare(*data.T)
        np.testing.assert_allclose([q,stats.chi2.sf(q,k-1)],upstream,rtol=2e-12,atol=2e-12)
    # Quade: ANOVA on within-block rank scores weighted by ranked ranges.
    rr = stats.rankdata(np.ptp(data,axis=1))
    scores = centered*rr[:,None]
    means = scores.mean(axis=0)
    qa = np.sum(scores**2)
    qb = n*np.sum(means**2)
    qr = np.sum((scores-means)**2)
    qf = (n-1)*qb/qr if qr>0 else np.inf
    fields = [q, stats.chi2.sf(q,k-1), f, stats.f.sf(f,k-1,(n-1)*(k-1)), w,tie,c,residual,
              qf,stats.f.sf(qf,k-1,(n-1)*(k-1)),qa,qr]
    return fields,ranks.mean(axis=0),sums,scores.sum(axis=0),np.sqrt(2*c/(k-1))/n,np.sqrt(2*qr/((n-1)*(k-1)*n))


def skillings(data,adjust):
    n,k = data.shape
    cov = np.zeros((k,k))
    sums = np.zeros(k)
    used = 0
    for row in data:
        ix = np.flatnonzero(np.isfinite(row))
        m = len(ix)
        if m<2: continue
        r = stats.rankdata(row[ix])-(m+1)/2
        r *= np.sqrt(12/(m+1))
        ref = r if adjust else (np.arange(1,m+1)-(m+1)/2)*np.sqrt(12/(m+1))
        if not np.any(ref): continue
        used += 1
        sums[ix] += r
        if m<=6:
            mat = permcov(tuple(sorted(ref)))
        else:
            # A uniformly random permutation has exchangeable entries and zero sum.
            mat = np.var(ref)*m/(m-1)*(np.eye(m)-np.ones((m,m))/m)
        cov[np.ix_(ix,ix)] += mat
    graph = cov < 0
    nc,comp = connected_components(graph,directed=False)
    df=k-nc
    q = sums@np.linalg.pinv(cov,hermitian=True,rcond=1e-12)@sums
    p = stats.chi2.sf(q,df) if df else 1.
    return [used,df,nc], [q,p], sums,cov,comp+1,np.sum(np.isfinite(data),axis=0)


def pairs(data,method,adj,alpha,comp):
    n,k = data.shape
    out=[]
    for i,j in combinations(range(k),2):
        ok=np.isfinite(data[:,i]) & np.isfinite(data[:,j])
        a,b=data[ok,i],data[ok,j]
        pos=int(np.sum(b>a)); neg=int(np.sum(b<a)); ties=int(np.sum(b==a)); nn=pos+neg
        testable=True
        if method=='sign':
            z=(pos-neg)/2
            testable=nn>0
            p=stats.binomtest(pos,nn).pvalue if nn else 1.
            if nn:
                np.testing.assert_allclose(sign_test(b-a),[z,p],rtol=2e-13,atol=2e-14)
        else:
            _,_,fs,qs,fse,qse=comp
            sums,se=(fs,fse) if method=='friedman' else (qs,qse)
            delta=(sums[j]-sums[i])/n
            if se>0:
                z=delta/se
                p=2*(stats.norm.sf(abs(z)) if method=='friedman' else stats.t.sf(abs(z),(n-1)*(k-1)))
            elif delta!=0:
                z=np.copysign(np.inf,delta);p=0.
            else:
                z=0.;p=1.;testable=False
        out.append([i+1,j+1,len(a),pos,neg,ties,int(testable),z,p])
    raw=np.array([v[-1] for v in out]); corrected=raw if adj=='none' else multipletests(raw,alpha=alpha,method=adj)[1]
    return [v+[p,int(bool(v[6]) and p<=alpha)] for v,p in zip(out,corrected)]


def write_row(f,x):
    def val(v):
        if isinstance(v,(int,np.integer)): return str(v)
        if np.isnan(v): return 'NaN'
        if np.isposinf(v): return 'Infinity'
        if np.isneginf(v): return '-Infinity'
        return f'{v:.17g}'
    f.write(' '.join(val(v) for v in x)+'\n')


def main():
    cases=[]
    for n in [2,5,12,30,100]:
        for k in [2,3,4,6,10]:
            for kind in range(4):
                d=RNG.normal(size=(n,k))+np.linspace(-0.8,0.8,k)*(kind%3)
                d*=np.exp(RNG.normal(size=(n,1)))
                if kind==1: d=np.round(d)
                if kind==2: d=np.sign(d)
                if kind==3: d+=RNG.normal(size=(n,1))*100
                if np.all(np.ptp(d,axis=1)==0):d[0,0]+=1
                cases.append(d)
    cases.extend([np.tile(np.arange(4.),(8,1)),np.tile([0.,0.,1.,2.],(6,1)),
                  np.array([[0.,1.,2.],[2.,1.,0.],[1.,1.,1.]])])
    for n in [3,8,18,50]:
        for k in [3,5,8]:
            for kind in range(6):
                d=RNG.normal(size=(n,k))+np.linspace(-1,1,k)
                if kind%2:d=np.round(d)
                d[RNG.random((n,k))<(.25 if kind<3 else .65)]=np.nan
                if kind==4: d[:,0]=np.nan
                if kind==5: d[:n//2,k//2:]=np.nan;d[n//2:,:k//2]=np.nan
                if np.isfinite(d).all(): d[0,0]=np.nan
                cases.append(d)
    cases.extend([np.array([[0.,1.,np.nan,np.nan,np.nan],[1.,0.,np.nan,np.nan,np.nan],
                           [np.nan,np.nan,0.,1.,np.nan],[np.nan,np.nan,1.,1.,np.nan]]),
                  np.array([[1.,1.,np.nan],[np.nan,2.,2.],[1.,np.nan,np.nan]]),
                  np.full((4,3),np.nan)])
    path=ROOT/'test/fixtures/blocked_rank_reference.dat'
    ncomplete=0; nsm=0; npost=0; npairs=0
    with path.open('w') as f:
        write_row(f,[len(cases)])
        for c,d in enumerate(cases):
            n,k=d.shape; iscomplete=int(np.isfinite(d).all())
            write_row(f,[n,k,iscomplete])
            for row in d:write_row(f,row)
            comp=None
            if iscomplete:
                ncomplete+=1;comp=complete(d)
                for v in comp[:4]:write_row(f,v)
            for adjust in [True,False]:
                ints,vals,sums,cov,compid,counts=skillings(d,adjust);nsm+=1
                write_row(f,ints);write_row(f,vals);write_row(f,sums)
                for row in cov:write_row(f,row)
                write_row(f,compid);write_row(f,counts)
            methods=['sign','friedman','quade'] if iscomplete else ['sign']
            for method in methods:
                adj=['holm','none','fdr_bh','bonferroni'][c%4]
                alpha=[.05,.1,.01][c%3]
                pp=pairs(d,method,adj,alpha,comp);npost+=1;npairs+=len(pp)
                f.write(f'{method} {adj} {alpha:.17g}\n')
                for row in pp:write_row(f,row)
    print(f'{len(cases)} datasets; {ncomplete} complete designs; {nsm} Skillings-Mack cases; {npost} posthoc cases; {npairs} pairs')
    print(f'{permcov.cache_info().currsize} distinct enumerated permutation covariance matrices; {path}')

if __name__=='__main__':main()
