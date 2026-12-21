import time, numpy as np, sys
sys.path.insert(0,'.')
import torus_pack as tp, fast_relax as fr
R0 = 2/7
g = np.array(np.meshgrid(*[[0,1/3,2/3]]*5, indexing='ij')).reshape(5,-1).T
print("grid M", len(g), "minsep", tp.min_sep_scaled(g))
rng = np.random.default_rng(0)
for k, tau in [(5, 0.005), (5, None), (30, 0.005)]:
    extra = rng.random((k,5))
    y = np.vstack([g, extra])
    t0=time.time()
    yy, E = fr.relax_soft(y, R0, tau=tau, maxiter=200, restarts=2, verbose=True)
    print(f"k={k} tau={tau} M={len(y)} E={E:.3e} minsep={tp.min_sep_scaled(yy):.6f} orig={3.5*tp.min_sep_scaled(yy):.6f} t={time.time()-t0:.1f}s", flush=True)
