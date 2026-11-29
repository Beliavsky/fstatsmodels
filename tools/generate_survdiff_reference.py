#!/usr/bin/env python3
"""Frozen survival comparison references: statsmodels 0.14.6 and direct risk masks."""
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from statsmodels.duration.survfunc import survdiff, _survdiff
ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(23225)

def reference(t,e,g,st,en,code,p,q):
    groups=np.unique(g); k=len(groups)
    u=np.zeros(k); v=np.zeros((k,k))
    for s in np.unique(st):
        mask=st==s; survival=1.
        for tt in np.unique(t[mask & (e==1)]):
            at_risk=mask & (t>=tt)
            if en is not None: at_risk &= en<tt
            failed=mask & (t==tt) & (e==1)
            r=np.array([sum(at_risk & (g==gg)) for gg in groups],float)
            d=np.array([sum(failed & (g==gg)) for gg in groups],float)
            n,nd=r.sum(),d.sum()
            assert n>=nd>0 and np.all(d<=r)
            w=[1.,n,np.sqrt(n),survival**p*(1-survival)**q][code]
            u+=w*(d-nd*r/n)
            if n>1: v+=w*w*nd*(n-nd)/(n-1)*(np.diag(r/n)-np.outer(r/n,r/n))
            survival*=1-nd/n
    np.testing.assert_allclose(u.sum(),0,atol=1e-10)
    np.testing.assert_allclose(v.sum(axis=0),0,atol=1e-8)
    u,v=u[:-1],v[:-1,:-1]; stat=u@np.linalg.solve(v,u)
    return u,v,stat,chi2.sf(stat,k-1)

cases=[]
for mode in range(4):
    for rep,(k,n) in enumerate([(2,63),(3,91),(4,130),(6,188)]):
        g0=np.arange(n)%k; rng.shuffle(g0); g=7*g0-19
        st=rng.choice([-9,3,40],n) if mode in (1,3) else np.zeros(n,int)
        start=rng.integers(0,9,n)/2 if mode in (2,3) else np.zeros(n)
        et=rng.exponential(4*np.exp(-0.22*g0),n); ct=rng.exponential(8,n)
        e=(et<ct).astype(int); dur=np.minimum(et,ct)
        if rep!=1: dur=np.ceil(2*dur)/2
        t=start+dur
        if mode in (1,3) and rep>=2:
            st[:8]=-77; g[:8]=-19; e[:8]=0
        if mode in (2,3) and rep==3:
            start[n//2:]+=100; t[n//2:]+=100
        en=start if mode in (2,3) else None
        for code,p,q in [(0,0.,0.),(1,0.,0.),(2,0.,0.),(3,.5,0.),(3,0.,1.),(3,1.,1.)]:
            u,v,stat,pv=reference(t,e,g,st,en,code,p,q)
            # Upstream passes unsliced entry to each stratum and divides 0/0
            # at empty FH risk sets. Its FH implementation only has exponent p.
            up=int(q==0 and mode!=3 and not(code==3 and en is not None))
            if up:
                method=[None,'gb','tw','fh'][code]; kw={'fh_p':p} if code==3 else {}
                got=survdiff(t,e,g,weight_type=method,strata=st if mode==1 else None,entry=en,**kw)
                np.testing.assert_allclose(got,[stat,pv],rtol=2e-11,atol=2e-12)
                # Transform upstream last k-1 components to our first k-1.
                a=np.zeros((k-1,k-1)); a[0,:]=-1
                for i in range(1,k-1): a[i,i-1]=1
                uu=np.zeros(k-1); vv=np.zeros((k-1,k-1))
                for ss in np.unique(st):
                    ix=st==ss
                    x,y=_survdiff(t[ix],e[ix],g[ix],method,np.unique(g),entry=None if en is None else en[ix],**kw)
                    uu+=x; vv+=y
                np.testing.assert_allclose(a@uu,u,rtol=1e-10,atol=1e-10)
                np.testing.assert_allclose(a@vv@a.T,v,rtol=1e-10,atol=1e-8)
            cases.append((t,e,g,st,start,mode,code,p,q,up,u,v,stat,pv))
path=ROOT/'test/fixtures/survdiff_reference.dat'
with path.open('w') as f:
    f.write(f'{len(cases)}\n')
    for t,e,g,st,en,mode,code,p,q,up,u,v,stat,pv in cases:
        f.write(f'{len(t)} {len(u)+1} {mode} {code} {p:.17g} {q:.17g} {up}\n')
        for ti,ei,gi,si,ai in zip(t,e,g,st,en): f.write(f'{ti:.17g} {ei} {gi} {si} {ai:.17g}\n')
        f.write(' '.join(f'{x:.17g}' for x in u)+'\n')
        for row in v: f.write(' '.join(f'{x:.17g}' for x in row)+'\n')
        f.write(f'{stat:.17g} {pv:.17g}\n')
print(f'Wrote {len(cases)} cases, {sum(c[9] for c in cases)} direct statsmodels comparisons')
