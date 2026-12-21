"""Numerical optimization of abstract singular/eigenvalue relaxations for G_p(C7).
For a d-representation M (7 block rows, blocks d x d): trace=7d, nuclear>=7d,
Fan: product of top 3d singular values >=1 (independent set of size 3),
rank(M)>=ceil(7d/2) (fractional Haemers H_f(C7)=7/2).
PSD case adds lambda_i in [0,3] (block Gershgorin: 3 blocks per row, each norm<=1).
We minimize sum x_i^p under these constraints to obtain lower bounds."""
import numpy as np, json, os, math
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))

def optimize_psd(d,p,starts=30,seed=0):
    N=7*d; k=3*d; r=int(math.ceil(3.5*d))
    best=1e9; bestx=None
    rng=np.random.default_rng(seed)
    # parametrization: x = softmax-ish? use SLSQP with constraints sum=7d, prod top k>=1, 0<=x<=3
    # simpler: optimize over sorted x of form: k top values + rest; use direct variables with constraints
    cons=[{'type':'eq','fun':lambda x: x.sum()-7*d},
          {'type':'ineq','fun':lambda x: np.sum(np.log(np.sort(x)[-k:]+1e-300))}, # product top k >=1
          {'type':'ineq','fun':lambda x: np.sum(x>1e-10)-r}]
    bounds=[(0,3)]*N
    for s in range(starts):
        # start near witness/feasible: top k = a, one residual b, rest zero
        x0=np.zeros(N)
        a=min(3.0,max(1.0,7*d/(k+1)))
        x0[:k]=a
        rem=7*d-a*k
        if rem>0:
            x0[k]=min(3.0,rem)
            rem2=rem-x0[k]
            j=k+1
            while rem2>1e-12 and j<N:
                x0[j]=min(3.0,rem2); rem2-=x0[j]; j+=1
        x0=np.clip(x0+rng.normal(0,0.05,N),0,3)
        # project sum roughly
        x0=x0*(7*d)/max(x0.sum(),1e-9)
        x0=np.clip(x0,0,3)
        try:
            res=minimize(lambda x: np.sum(np.maximum(x,0)**p), x0, method='SLSQP', bounds=bounds, constraints=cons,
                         options={'maxiter':500,'ftol':1e-12})
            if res.success:
                x=np.maximum(res.x,0)
                top=np.sort(x)[-k:]
                if abs(x.sum()-7*d)<1e-6 and np.sum(np.log(top+1e-300))>=-1e-6:
                    val=float(np.sum(x**p)/d)
                    if val<best: best=val; bestx=x.copy()
        except Exception: pass
    return best,bestx

def optimize_general(d,p,starts=60,seed=0):
    N=7*d; k=3*d; r=int(math.ceil(3.5*d))
    # cap sigma_max: nuclear>=7d; no upper bound, but trace constraint not on singular values. We only have nuclear>=7d and product top k>=1 and rank>=r.
    # normalization alpha gives sum x^p >=3d; include that? our constraints imply maybe.
    best=1e9; bestx=None; rng=np.random.default_rng(seed)
    def feas(x):
        top=np.sort(x)[-k:]
        return abs(x.sum()-7*d)<1e-5 and np.sum(np.log(top+1e-300))>=-1e-5
    for s in range(starts):
        # construct initial: top k all a, one big M, rest zeros (r-k tiny)
        a=1.0+rng.random()*0.2
        x0=np.zeros(N)
        x0[:k]=a
        rem=7*d-a*k
        if rem>0:
            x0[k]=rem
        # spread tiny on remaining rank
        x0=np.clip(x0+rng.normal(0,0.02,N),0,None)
        x0=x0*(7*d)/max(x0.sum(),1e-9)
        res=minimize(lambda x: np.sum(np.maximum(x,0)**p), x0, method='SLSQP',
                     bounds=[(0,None)]*N,
                     constraints=[{'type':'eq','fun':lambda x: x.sum()-7*d},
                                  {'type':'ineq','fun':lambda x: np.sum(np.log(np.sort(x)[-k:]+1e-300))}],
                     options={'maxiter':600,'ftol':1e-12})
        if res.success:
            x=np.maximum(res.x,0)
            top=np.sort(x)[-k:]
            if abs(x.sum()-7*d)<1e-5 and np.sum(np.log(top+1e-300))>=-1e-5:
                val=float(np.sum(x**p)/d)
                if val<best: best=val; bestx=x.copy()
    return best,bestx

if __name__=='__main__':
    out={'theta7':TH7,'psd':{},'general':{}}
    for d in [1,2,3,4,5,6,7,8]:
        out['psd'][str(d)]={}; out['general'][str(d)]={}
        for p in [0.02,0.05,0.1,0.2,0.3,0.5,0.7,0.9]:
            b,x=optimize_psd(d,p,starts=12,seed=d*100+int(p*100))
            out['psd'][str(d)][str(p)]=b
            g,y=optimize_general(d,p,starts=12,seed=d*100+int(p*100)+7)
            out['general'][str(d)][str(p)]=g
            print('d',d,'p',p,'psd_lb',round(b,5),'general_lb',round(g,5),flush=True)
    with open(os.path.join(OUT,'gp_spectral_relax.json'),'w') as f: json.dump(out,f,indent=2)
