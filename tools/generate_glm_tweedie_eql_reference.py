"""References for Tweedie EQL, endpoint likelihoods and additional powers.

Requires NumPy, SciPy and statsmodels 0.14.6. All fixtures are deterministic.
The penalized objective is independently solved using SLSQP and a root solve
on its selected set; no exact likelihood is needed outside [1,2].
"""
from pathlib import Path
import warnings
import numpy as np
import statsmodels.api as sm
from scipy.optimize import minimize, root
from statsmodels.genmod.families import Tweedie, links

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'test' / 'fixtures' / 'glm_tweedie_eql_reference.dat'
warnings.filterwarnings('ignore', category=RuntimeWarning)
warnings.filterwarnings('ignore', category=UserWarning)
rng = np.random.default_rng(392)

def line(f, x):
    f.write(' '.join(f'{v:.17g}' for v in np.ravel(x)) + '\n')

powers = [0., .5, 1., 1.25, 1.5, 1.75, 2., 2.5, 3., 4.]
link_powers = [0., 1., -1., -.5]
obs = []
for p in [1., 1.25, 1.5, 1.75, 2.]:
    for eql in [False, True]:
        if 1 < p < 2 and not eql:
            continue  # exact compound-Poisson series covered by v0.391 tests
        for i in range(20):
            y = 0. if p == 1 and i % 4 == 0 else np.exp(rng.uniform(-3, 3))
            mu = np.exp(rng.uniform(-3, 3))
            phi, vw = np.exp(rng.uniform(-2, 2, 2))
            ll = Tweedie(var_power=p, eql=eql).loglike_obs(np.array([y]), np.array([mu]), vw, phi)[0]
            assert np.isfinite(ll)
            obs.append((p, int(eql), y, mu, phi, vw, ll))

upstream_pen = 0
max_kkt = 0.
with OUT.open('w') as f:
    line(f, [len(obs)])
    for row in obs:
        line(f, row)
    line(f, [len(powers) * len(link_powers)])
    for ip, p in enumerate(powers):
        for il, a in enumerate(link_powers):
            n, k = 24, 3
            x = rng.uniform(-.7, .7, size=(n, 2))
            X = sm.add_constant(x)
            off = .03 * rng.normal(size=n)
            lk = links.Log() if a == 0 else links.Power(a)
            eql = 1 < p < 2
            fam = Tweedie(var_power=p, link=lk, eql=eql)
            y = 2.2 + .8*x[:,0] + .25*rng.normal(size=n)
            if p < 2 and not eql and il % 2 == 0:
                y[[3, 15]] = 0.
            fw = rng.choice([.5, 1., 1.5, 2.], size=n)
            vw = rng.uniform(.6, 1.7, size=n)
            start = np.array([lk(np.average(y, weights=fw*vw)), 0., 0.])
            fixed = (ip + il) % 2 == 0
            scale = .65 if fixed else None
            model = sm.GLM(y, X, family=fam, offset=off, freq_weights=fw, var_weights=vw)
            fit = model.fit(start_params=start, maxiter=500, tol=1e-12, tol_criterion='params', scale=scale)
            hc = model.fit(start_params=start, maxiter=500, tol=1e-12, tol_criterion='params', scale=scale, cov_type='HC0')
            assert fit.converged and hc.converged and np.all(fit.mu>0)
            phi = .65
            l1 = [1., .65, 0., .8][il]
            pen = np.array([0., .007, .30])
            # Separate auxiliary variables give a smooth constrained representation of L1.
            def obj(b):
                eta = X @ b + off
                if a != 0 and np.min(eta) <= 0:
                    return 1e30, np.zeros(k)
                mu = lk.inverse(eta)
                val = fam.deviance(y, mu, var_weights=vw, freq_weights=fw, scale=phi)/(2*n)
                g = X.T @ (fw*vw*(mu-y)*lk.inverse_deriv(eta)/mu**p)/(n*phi)
                return val+.5*np.sum(pen*(1-l1)*b*b), g+pen*(1-l1)*b
            def loss(z):
                v,g = obj(z[:k]); return v+l1*pen@z[k:], np.r_[g,l1*pen]
            constraints = [{'type':'ineq','fun':lambda z: z[k:]-z[:k]},
                           {'type':'ineq','fun':lambda z: z[k:]+z[:k]}]
            if a != 0:
                constraints.append({'type':'ineq','fun':lambda z: X@z[:k]+off-1e-8})
            opt=minimize(loss,np.r_[fit.params,np.abs(fit.params)],jac=True,method='SLSQP',constraints=constraints,
                         options={'ftol':1e-13,'maxiter':500})
            b=opt.x[:k].copy(); selected = np.flatnonzero(np.abs(b)>1e-7)
            b[np.abs(b)<=1e-7]=0.
            sg=np.sign(b[selected])
            def eq(t):
                v=np.zeros(k); v[selected]=t
                return obj(v)[1][selected]+l1*pen[selected]*sg
            sol=root(eq,b[selected],tol=1e-11)
            b[selected]=sol.x
            g=obj(b)[1]; kkt=np.where(b==0,np.maximum(np.abs(g)-l1*pen,0),np.abs(g+l1*pen*np.sign(b)))
            max_kkt=max(max_kkt,np.max(kkt)); assert np.max(kkt)<1e-9,(p,a,b,kkt,opt.message)
            # When likelihood exists, also compare upstream penalized fit; scale fixed.
            if 1<=p<=2 and l1>0:
                up=model.fit_regularized(alpha=pen*phi,L1_wt=l1,start_params=fit.params,maxiter=2000,cnvrg_tol=1e-12,zero_tol=1e-10)
                if np.max(np.abs(up.params-b))<2e-5:
                    upstream_pen+=1
                else:
                    print('upstream coefficient discrepancy',p,a,np.max(np.abs(up.params-b)))
            refit = l1 > 0
            bfinal=b.copy(); cov=np.zeros((k,k)); df=-1.; ps=np.nan
            if refit:
                smfit=sm.GLM(y,X[:,selected],family=fam,offset=off,freq_weights=fw,var_weights=vw).fit(
                    start_params=b[selected], maxiter=500,tol=1e-12,tol_criterion='params',scale=phi)
                assert smfit.converged
                bfinal[selected]=smfit.params; cov[np.ix_(selected,selected)]=smfit.cov_params()
                df=smfit.df_resid; ps=smfit.pearson_chi2/df
            mu=lk.inverse(X@bfinal+off)
            ll=fam.loglike(y,mu,var_weights=vw,freq_weights=fw,scale=phi)
            dev=fam.deviance(y,mu,var_weights=vw,freq_weights=fw)
            pearson=np.sum(fw*vw*(y-mu)**2/mu**p)
            line(f,[p,a,int(eql),int(fixed),int(refit),l1,phi,n,k])
            for row in (y,off,fw,vw,start,pen): line(f,row)
            for row in x: line(f,row)
            line(f,fit.params); line(f,fit.mu)
            line(f,[fit.scale,fit.deviance,fit.pearson_chi2,fit.df_resid,fit.llf])
            for row in fit.cov_params(): line(f,row)
            for row in hc.cov_params(): line(f,row)
            line(f,b); line(f,bfinal); line(f,mu); line(f,[dev,pearson,ll,df,ps])
            for row in cov: line(f,row)
print(f'{len(obs)} observation cases; {len(powers)*len(link_powers)} ordinary and regularized cases; '
      f'{upstream_pen} upstream penalized comparisons within 2e-5; max independent KKT {max_kkt:.3g}')
