#!/usr/bin/env python3
"""High-precision independent references for discrete information measures."""
from pathlib import Path
import warnings
import numpy as np
import mpmath as mp
from scipy import stats
from statsmodels.sandbox import infotheo as sm

ROOT = Path(__file__).resolve().parents[1]
mp.mp.dps = 400
rng = np.random.default_rng(291)
BASES = [2., np.e, 10.]
ORDERS = [0., 1e-12, .1, .5, .99, 1.-1e-12, 1., 1.+1e-12, 1.01, 2., 10., 1000., np.inf]

def norm(p):
    p = list(map(mp.mpf, p)); s = sum(p)
    return [v/s for v in p]

def H(p):
    return -sum(x*mp.log(x) for x in p if x > 0)

def ents(p, a):
    if a == 1: return H(p), H(p)
    if a == np.inf: return -mp.log(max(p)), mp.mpf(0)
    a = mp.mpf(a)
    s = sum(x**a for x in p if x > 0)
    return mp.log(s)/(1-a), (s-1)/(1-a)

def KL(p,q):
    if any(x>0 and y==0 for x,y in zip(p,q)): return mp.inf
    return sum(x*mp.log(x/y) for x,y in zip(p,q) if x>0)

def cross(p,q):
    if any(x>0 and y==0 for x,y in zip(p,q)): return mp.inf
    return -sum(x*mp.log(y) for x,y in zip(p,q) if x>0)

def divs(p,q,a):
    if a == 1: return KL(p,q), KL(p,q)
    if a == 0: return sum(y for x,y in zip(p,q) if x==0), KL(q,p)
    a = mp.mpf(a)
    if a>1 and any(x>0 and y==0 for x,y in zip(p,q)): return mp.inf,mp.inf
    s = sum(x**a*y**(1-a) for x,y in zip(p,q) if x>0 and y>0)
    v = (s-1)/(a-1)
    return v,v/a

def row(f, values):
    f.write(' '.join(format(float(v),'.17g') for v in values)+'\n')

vectors = [np.array(v) for v in [[1.],[0.,1.,0.],[.2]*5,[.322,.072,.511,.091,.004],
    [.1,0.,.6,0.,.3],[1.,1e-300],[1.,1e-18],[1e-300,.25,.75], [.500000000001,.499999999999]]]
for n in [2,3,8,20,50]:
    for concentration in [.1,1.,5.]:
        vectors.append(rng.dirichlet(np.full(n,concentration)))

pairs = [(np.array(p),np.array(q)) for p,q in [([1.,0.],[0.,1.]),([1.,0.],[.5,.5]),([.5,.5],[1.,0.]),
         ([.5,.5],[.5,.5]),([.5,.5],[.500000000001,.499999999999]),([.2,.8],[.3,.7]),
         ([1.,1e-300],[1.,1e-310]),([.1,0.,.9],[0.,.3,.7]),([.3,0.,.7],[.4,0.,.6])]]
for n in [2,3,8,20]:
    for _ in range(4): pairs.append((rng.dirichlet(np.ones(n)),rng.dirichlet(np.ones(n))))

joints = [np.array(w) for w in [[[1.,0.],[0.,0.]], [[.5,0.],[0.,.5]], [[.2,.3],[.2,.3]],
          [[.5,.0,.1],[0.,.1,.3]], [[0.,0.,0.],[.4,.1,.5]], [[1.,0.],[0.,1e-200]],
          [[.25+1e-9,.25-1e-9],[.25-1e-9,.25+1e-9]], [[1.]]]]
for ny,nx in [(2,3),(3,2),(3,4),(5,7),(8,3)]:
    for _ in range(3):
        w=rng.random((ny,nx)); w[rng.random(w.shape)<.3]=0.; w/=w.sum(); joints.append(w)
    px=rng.dirichlet(np.ones(nx)); py=rng.dirichlet(np.ones(ny)); joints.append(np.outer(py,px))

# The upstream routines are used only where their formulas are correct.
upstream=0
with warnings.catch_warnings():
    warnings.simplefilter('ignore',RuntimeWarning)
    for p in vectors:
        np.testing.assert_allclose(sm.shannonentropy(p),float(H(list(map(mp.mpf,p)))/mp.log(2)),rtol=1e-12,atol=1e-15)
        upstream+=1
    for w in joints:
        if np.any(w==0): continue
        px=w.sum(0);py=w.sum(1)
        np.testing.assert_allclose(sm.mutualinfo(px,py,w.T),float(KL(norm(w.flat),norm(np.outer(py,px).flat))/mp.log(2)),rtol=1e-10,atol=2e-15)
        upstream+=1

# Test both discretizers, including ties, constants and irregular category labels.
disc=[]
for n in [1,2,5,12,50,129]:
    for x in [np.arange(n,dtype=float),rng.normal(size=n),rng.integers(-2,3,n).astype(float),np.ones(n)]:
        for k in [1,2,5,11]:
            for m in [0,1]:
                if m==0:
                    expected=np.ceil(k*stats.rankdata(x,method='average')/n).astype(int)
                    np.testing.assert_array_equal(sm.discretize(x,'ef',k),expected)
                    upstream+=1
                elif np.ptp(x)==0: expected=np.ones(n,dtype=int)
                else:
                    expected=np.minimum(k,1+np.floor(k*((x-x.min())/np.ptp(x))).astype(int))
                disc.append((x,k,m,expected))

emp=[]
for n in [1,7,30,100,300]:
    for _ in range(4):
        x=rng.choice([-100,0,3,190,99999],n);y=rng.choice([-21,1,4,1234],n)
        weight=rng.choice([0.,.1,1.,10.],n);weight[0]=1.
        for weighted in [0,1]:
            xl,ix=np.unique(x,return_inverse=True);yl,iy=np.unique(y,return_inverse=True)
            w=np.zeros((len(yl),len(xl)))
            np.add.at(w,(iy,ix),weight if weighted else 1.)
            w/=w.sum();emp.append((x,y,weight,weighted,xl,yl,w))

path=ROOT/'test/fixtures/infotheo_reference.dat'
with path.open('w') as f:
    print(len(vectors)*len(BASES)*len(ORDERS),len(pairs)*len(BASES)*(len(ORDERS)-1),
          len(joints)*len(BASES)*(len(ORDERS)-1),len(disc),len(emp),file=f)
    for p in vectors:
        raw=list(map(mp.mpf,p));pn=norm(p)
        for b in BASES:
            lb=mp.log(b)
            for a in ORDERS:
                r,t=ents(pn,a)
                print(len(p),file=f);row(f,[b,a,H(raw)/lb,r/lb,t/lb]);row(f,p)
    for p,q in pairs:
        pn,qn=norm(p),norm(q)
        for b in BASES:
            lb=mp.log(b)
            for a in ORDERS[:-1]:
                t,c=divs(pn,qn,a)
                print(len(p),file=f);row(f,[b,a,cross(pn,qn)/lb,KL(pn,qn)/lb,t/lb,c/lb]);row(f,p);row(f,q)
    for w in joints:
        ny,nx=w.shape
        wn=norm(w.flatten(order='F'))
        px=[sum(wn[j*ny:(j+1)*ny]) for j in range(nx)]
        py=[sum(wn[i::ny]) for i in range(ny)]
        q=[px[j]*py[i] for j in range(nx) for i in range(ny)]
        cond=H(wn)-H(py);other=H(wn)-H(px);mi=KL(wn,q);h=H(py)
        # Exact zero entropy/MI can be contaminated by high-precision residual rounding.
        if abs(cond)<mp.mpf('1e-390'):cond=mp.mpf(0)
        if abs(other)<mp.mpf('1e-390'):other=mp.mpf(0)
        if abs(mi)<mp.mpf('1e-390'):mi=mp.mpf(0)
        for b in BASES:
            lb=mp.log(b)
            for a in ORDERS[:-1]:
                t,c=divs(wn,q,a)
                print(ny,nx,file=f);row(f,[b,a,cond/lb,other/lb,mi/lb,mi/h if h else mp.nan,(cond+other)/lb,t/lb,c/lb]);row(f,w.flatten(order='F'))
    for x,k,m,expected in disc:
        print(len(x),k,m,file=f);row(f,x);print(*expected,file=f)
    for x,y,weight,weighted,xl,yl,w in emp:
        print(len(x),weighted,len(xl),len(yl),file=f);print(*x,file=f);print(*y,file=f);row(f,weight)
        print(*xl,file=f);print(*yl,file=f);row(f,w.flatten(order='F'))
print('Reference cases:',len(vectors)*len(BASES)*len(ORDERS),len(pairs)*len(BASES)*(len(ORDERS)-1),len(joints)*len(BASES)*(len(ORDERS)-1),len(disc),len(emp))
print('Direct upstream comparisons:',upstream)
