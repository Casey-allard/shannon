"""Test T-AR (r12 §4): tensor-stable routing-energy bound (1-beta)/2 for every optimal 33-code atlas of C7^3
(1,016 orbit reps x 3 prefix axes x 7 roots), kernel = product around the loop of the per-layer uniform averages
over legal padded bijections (the `check_full_atlas` kernel of ROUTING_ENERGY.md). beta = max(-lmin sym V,
-lmin sym(V(x)V), ||V||^3) with V = K - J/10; bound valid when ||V|| < 1. Floating point; reuses check.py read-only.
Usage: v_r12_tar_scan.py [max_orbits]"""
import sys, time, json
import numpy as np
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_gluing_census')
from check import bijections, vertices, confusable, mask
from check_routing import raw_bags
path = '/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
orbits = {int(f[0]): [int(w, 16) for w in f[3:]] for line in open(path).read().splitlines()
          if line and not line.startswith('#') for f in [line.split()]}
lim = int(sys.argv[1]) if len(sys.argv) > 1 else len(orbits)
COMPLETE = len(sys.argv) > 2 and sys.argv[2] == 'complete'
def complete(b):
    vs = list(vertices(b))
    for v in range(49):
        if v not in vs and all(not confusable(v, w) for w in vs): vs.append(v)
    return sum(1 << v for v in set(vs))
J = np.full((10, 10), 0.1)
def layer(b, c):
    m = np.zeros((10, 10))
    bs = bijections(b, c)
    for p in bs:
        m[np.arange(10), p] += 1
    return m / len(bs)
def bound(K):
    V = K - J
    nrm = np.linalg.norm(V, 2)
    if nrm >= 1 - 1e-12: return 0.0, nrm, None
    b1 = -np.linalg.eigvalsh((V + V.T) / 2).min()
    W = np.kron(V, V); b2 = -np.linalg.eigvalsh((W + W.T) / 2).min()
    beta = max(b1, b2, nrm**3, 0.0)
    return (1 - beta) / 2, nrm, beta
t0 = time.time(); results = []; best = (-1, None)
for oid in sorted(orbits)[:lim]:
    for axis in range(3):
        bags = raw_bags(orbits[oid], axis)
        if COMPLETE: bags = [complete(b) for b in bags]
        Ls = [layer(bags[i], bags[(i + 1) % 7]) for i in range(7)]
        for s in range(7):
            K = np.eye(10)
            for i in range(7): K = K @ Ls[(s + i) % 7]
            g, nrm, beta = bound(K)
            results.append(g)
            if g > best[0]: best = (g, (oid, axis, s, nrm, beta))
print(f"complete={COMPLETE} orbits {lim}  atlases {len(results)}  time {time.time()-t0:.1f}s")
r = np.array(results)
print(f"max bound {r.max():.4f} at orbit/axis/root {best[1][:3]} (||V||={best[1][3]:.4f}, beta={best[1][4]})")
print(f"atlases with bound > 0.3647: {(r > 0.3647).sum()};  > 0.25: {(r > 0.25).sum()};  median {np.median(r):.4f};  zero (||V||>=1): {(r == 0).sum()}")
json.dump({'n_orbits': lim, 'max': float(r.max()), 'argmax': best[1][:3], 'n_above_threshold': int((r > 0.3647).sum()),
           'n_zero': int((r == 0).sum()), 'median': float(np.median(r))},
          open('/tmp/claude-1000/-home-callard-shannon/1e9deaf1-7986-4c2d-a602-b51cfd9ca972/scratchpad/tar_summary.json', 'w'))
