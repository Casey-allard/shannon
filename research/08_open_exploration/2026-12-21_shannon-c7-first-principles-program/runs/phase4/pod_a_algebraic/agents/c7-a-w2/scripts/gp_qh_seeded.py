#!/usr/bin/env python3
"""Seeded d=2 (and d=1) block-circulant optimisation for G_p(Q_H) from the clique-orbit PSD seed."""
import json, sys, os, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_common_min import S0, verts2
import gp_qh_blockcirculant as m

V = verts2()
S = S0((1,2,3)); Sstar = sorted(S - {(0,0)}); assert Sstar == m.Sstar
# clique orbit seed: b_s = |C cap (C+s)|/8 (clique C from phase3 file; hardcode first clique vertices)
Cverts = [(0,0),(0,1),(1,0),(1,1),(2,3),(2,4),(3,3),(3,4)]
bs = []
for s in Sstar:
    cnt = sum(1 for c in Cverts if ((c[0]+s[0])%7,(c[1]+s[1])%7) in Cverts)
    bs.append(cnt / 8.0)
bs = np.array(bs, dtype=complex)

def seed_vec(d):
    B = bs[:,None,None] * np.eye(d, dtype=complex)[None,:,:]
    return np.concatenate([B.real.ravel(), B.imag.ravel()])

def optimize_seeded(d, p, extra_starts=4, seed=0, maxiter=2500):
    rng = np.random.default_rng(seed)
    x0 = seed_vec(d)
    starts = [x0]
    # perturb seed
    for _ in range(extra_starts):
        starts.append(x0 + rng.normal(size=x0.size) * rng.choice([0.05,0.2,0.5,1.0]))
    best = (float('inf'), None)
    for x in starts:
        res = minimize(lambda z: m.fg(z, d, p), x, jac=True, method='L-BFGS-B',
                       options=dict(maxiter=maxiter, ftol=1e-16, gtol=1e-11))
        B = (res.x[:m.NS*d*d] + 1j*res.x[m.NS*d*d:]).reshape(m.NS,d,d)
        v = m.value(B, d, p)
        if v < best[0]: best = (float(v), B.copy())
    return best

if __name__ == '__main__':
    d = int(sys.argv[1]) if len(sys.argv)>1 else 2
    out={'theta_Q':m.THETA_Q,'d':d,'seed_value':{}}
    for p in [0.02,0.05,0.1,0.2,0.3,0.5,0.7,0.9]:
        out['seed_value'][str(p)] = m.value((bs[:,None,None]*np.eye(d)[None,:,:]), d, p)
        v,B = optimize_seeded(d,p,extra_starts=4,seed=int(1000*p)+d)
        out[str(p)]={'best':v,'theta':m.THETA_Q,'ratio':v/m.THETA_Q,'below_theta':bool(v<m.THETA_Q),
                     'B_real':B.real.tolist(),'B_imag':B.imag.tolist()}
        print(f"d={d} p={p}: seed={out['seed_value'][str(p)]:.6f} best={v:.6f} ratio={v/m.THETA_Q:.5f} below={v<m.THETA_Q}", flush=True)
    json.dump(out, open(sys.argv[2],'w'), indent=1)
