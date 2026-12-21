import time, numpy as np, sys
sys.path.insert(0,'.')
from scipy.optimize import minimize
import torus_pack as tp
R0 = 2/7
g = np.array(np.meshgrid(*[[0,1/3,2/3]]*5, indexing='ij')).reshape(5,-1).T
rng = np.random.default_rng(0)
y = np.vstack([g, rng.random((5,5))])
M = len(y)
def run(y, beta, tau, maxiter=150):
    def fg(x):
        Y = x.reshape(M,5); F, G = tp.maximin_energy_grad(Y, beta, tau=tau)
        return F, G.ravel()
    res = minimize(fg, y.ravel(), jac=True, method='L-BFGS-B', options={'maxiter':maxiter,'maxcor':30,'ftol':0.0,'gtol':1e-12,'maxls':30})
    Y = res.x.reshape(M,5)
    return Y, res.fun, res.nit, tp.min_sep_scaled(Y), res.message
t0=time.time()
for beta, tau in [(5,0.01),(20,0.005),(60,0.002)]:
    y, F, nit, ms, msg = run(y, beta, tau)
    print(f"beta={beta} tau={tau} F={F:.5f} minsep={ms:.6f} orig={3.5*ms:.6f} nit={nit} {msg} t={time.time()-t0:.1f}s", flush=True)
# also seed
P = np.loadtxt('../lq-p2-w09/witnesses/torus_d5_M367_seed.json') if False else None
