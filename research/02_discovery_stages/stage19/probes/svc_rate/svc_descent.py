#!/usr/bin/env python3
"""NON-invariant strict vector colouring of H_d = C_7^{boxtimes d} in R^k by projected Adam:
unit vectors v_x (x in Z_7^d), loss = sum_{edges} relu(<v_x,v_y> + delta)^2.  Success = max edge inner product < 0
(reported, plus margin).  usage: svc_descent.py d k iters seed [delta]"""
import sys, itertools, time
import numpy as np

d, k, iters, seed = map(int, sys.argv[1:5])
delta = float(sys.argv[5]) if len(sys.argv) > 5 else 0.2/2**d
rng = np.random.default_rng(seed)
offs, seen = [], set()
for z in itertools.product((0, 1, -1), repeat=d):
    if not any(z) or tuple(-a for a in z) in seen: continue
    seen.add(z); offs.append(z)
V = rng.standard_normal((7,)*d + (k,)); V /= np.linalg.norm(V, axis=-1, keepdims=True)
m = np.zeros_like(V); v2 = np.zeros_like(V); lr = 0.02; b1, b2 = 0.9, 0.999
ax = tuple(range(d)); t0 = time.time()
def edge_max(V):
    return max(float(np.max(np.sum(V*np.roll(V, z, axis=ax), -1))) for z in offs)
for it in range(1, iters+1):
    G = np.zeros_like(V); L = 0.0
    for z in offs:
        W = np.roll(V, z, axis=ax)
        ip = np.sum(V*W, -1)
        r = np.maximum(ip + delta, 0.0)
        L += float(np.sum(r*r))
        g = (2*r)[..., None]
        G += g*W
        G += np.roll(g*V, tuple(-a for a in z), axis=ax)
    # project gradient to tangent space
    G -= np.sum(G*V, -1, keepdims=True)*V
    m = b1*m + (1-b1)*G; v2 = b2*v2 + (1-b2)*G*G
    V = V - lr*(m/(1-b1**it))/(np.sqrt(v2/(1-b2**it)) + 1e-12)
    V /= np.linalg.norm(V, axis=-1, keepdims=True)
    if it % 200 == 0 or L == 0.0:
        em = edge_max(V)
        print(f"it={it} loss={L:.3e} max_edge_ip={em:.3e} t={time.time()-t0:.1f}s"); sys.stdout.flush()
        if em < 0: print(f"SUCCESS d={d} k={k}: strict vector colouring found, max edge ip={em:.3e}"); break
        if time.time()-t0 > 55: break
