#!/usr/bin/env python3
"""NON-invariant strict vector colouring of H_d in R^k via L-BFGS on normalised inner products:
loss = sum_{edges} relu(cos(v_x,v_y) + delta)^3 ; delta annealed down; success = max edge cosine < 0.
Optional init from an invariant support (projected to k dims by random linear map) -- not used by default.
usage: svc_lbfgs.py d k seed [delta0] [timelimit]"""
import sys, itertools, time
import numpy as np
from scipy.optimize import minimize

d, k, seed = map(int, sys.argv[1:4])
delta0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5/2**d
TL = float(sys.argv[5]) if len(sys.argv) > 5 else 50
MAXIT = int(sys.argv[6]) if len(sys.argv) > 6 else 3000
rng = np.random.default_rng(seed)
offs, seen = [], set()
for z in itertools.product((0, 1, -1), repeat=d):
    if not any(z) or tuple(-a for a in z) in seen: continue
    seen.add(z); offs.append(z)
ax = tuple(range(d)); shp = (7**d, k)
P = np.array(list(itertools.product(range(7), repeat=d)))
w7 = 7**np.arange(d-1, -1, -1)
IDX = [(((P + np.array(z)) % 7) @ w7, ((P - np.array(z)) % 7) @ w7) for z in offs]

def fg(x, delta):
    V = x.reshape(shp); nr = np.linalg.norm(V, axis=-1, keepdims=True); U = V/nr
    G = np.zeros_like(U); L = 0.0
    for ip_, im_ in IDX:
        W = U[ip_]; ip = np.einsum('ij,ij->i', U, W)
        r = np.maximum(ip + delta, 0.0); L += float(np.sum(r**3))
        g = (3*r*r)[:, None]
        G += g*W; G += (g*U)[im_]
    G = (G - np.sum(G*U, -1, keepdims=True)*U)/nr
    return L, G.ravel()

def edge_max(x):
    V = x.reshape(shp); U = V/np.linalg.norm(V, axis=-1, keepdims=True)
    return max(float(np.max(np.einsum('ij,ij->i', U, U[ip_]))) for ip_, _ in IDX)

t0 = time.time(); best = np.inf
while time.time() - t0 < TL:
    x = rng.standard_normal(np.prod(shp)); delta = delta0
    for stage in range(8):
        r = minimize(fg, x, args=(delta,), jac=True, method="L-BFGS-B", options={"maxiter": MAXIT, "gtol": 1e-12, "ftol": 1e-15})
        x = r.x; em = edge_max(x)
        print(f"  stage={stage} delta={delta:.2e} loss={r.fun:.3e} max_edge_cos={em:.3e} t={time.time()-t0:.1f}s"); sys.stdout.flush()
        if em < 0: break
        delta *= 0.5
        if time.time() - t0 > TL: break
    best = min(best, em)
    print(f"restart: max_edge_cos={em:.3e} delta={delta:.2e} t={time.time()-t0:.1f}s"); sys.stdout.flush()
    if em < 0:
        print(f"SUCCESS d={d} k={k} (non-invariant) max edge cos={em:.3e}"); break
