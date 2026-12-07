#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 2 / Probe 3 -- reproducible text witness for kappa_2 = r(2,1):
search mu_{2,1} = m(w_u1 (x) w_u1 (x) w_1) and dump the best point as JSON (support + weights) to
probes/wb_c2_witness_mu21.json; if the JSON exists, just re-verify it (exact objective re-evaluation).
< 60 s CPU.
"""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
from scipy.optimize import minimize
T0 = time.time(); TB = float(sys.argv[1]) if len(sys.argv) > 1 else 55.0
u1 = 1 / (2 * np.cos(np.pi / 7)); TH = 7 / (1 + 2 * u1); W26 = 3.258840066218353
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wb_c2_witness_mu21.json")
A = np.zeros((7, 7))
for i in range(7): A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
M = np.kron(np.kron(np.eye(7) + u1 * A, np.eye(7) + u1 * A), np.eye(7) + A)   # axes (x1, x2, y)


def verify(pts, wts):
    p = np.zeros(343)
    for (x1, x2, y), w in zip(pts, wts): p[x1 * 49 + x2 * 7 + y] = w
    assert np.all(p >= 0); p /= p.sum()
    v = float(p @ M @ p)
    return 1 / v, (1 / v / TH ** 2)


if os.path.exists(OUT) and "--search" not in sys.argv:
    W = json.load(open(OUT))
    inv, k2 = verify(W["points"], W["weights"])
    print(f"verified witness: 1/mu_(2,1) >= {inv:.10f}, kappa_2 >= {k2:.10f}  (claimed {W['inv_mu']:.10f})")
    sys.exit(0)

rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 21)
vhole = np.array([(1 - np.cos(6 * np.pi * (x - 5) / 7)) / 7 for x in range(7)])
Q = np.zeros((7, 7))
for x in (0, 6): Q[x, 0] = TH * vhole[x]
for x in (1, 2, 3, 4): Q[x, 1] = TH * vhole[x]
for x, y in [(0, 5), (1, 3), (2, 6), (3, 4), (4, 6), (5, 4), (6, 2)]: Q[x, y] = 1.0
Q /= Q.sum()
P0 = np.zeros((7, 7)); P0[:, [0, 2, 4]] = 1; P0 /= P0.sum()


def obj(x):
    s = max(x.sum(), 1e-300); q = x / s; Lq = M @ q; g = 2 * Lq
    return float(q @ Lq), (g - float(g @ q)) / s


def pol(x0):
    x0 = np.maximum(x0, 0) + 1e-13
    r = minimize(obj, x0 / x0.sum(), jac=True, method="L-BFGS-B", bounds=[(0, None)] * 343,
                 options={"maxiter": 4000, "ftol": 1e-16, "gtol": 1e-13})
    q = np.maximum(r.x, 0); q /= q.sum(); return float(q @ M @ q), q


bv, bq = np.inf, None
k = 0
while time.time() - T0 < TB:
    k += 1
    if k % 3 == 0:
        f = np.roll(vhole, rng.integers(7)) if rng.random() < 0.7 else np.ones(7) / 7
        base = Q if rng.random() < 0.5 else P0          # Iso-VII point or product point (uniform x {0,2,4})
        x0 = np.einsum("i,jk->ijk", f, base).ravel() * (1 + 0.3 * rng.random(343) * (rng.random() < 0.5))
    elif k % 3 == 1 and bq is not None:
        x0 = bq.copy(); s = np.where(x0 > 1e-9)[0]
        x0[rng.choice(s, max(1, len(s) // 8), replace=False)] = 0
        x0[rng.integers(0, 343, max(1, len(s) // 8))] += bq.max() * rng.random()
    else:
        x0 = rng.exponential(1, 343) * (rng.random(343) < rng.uniform(0.1, 0.5))
    v, q = pol(x0)
    if v < bv - 1e-14: bv, bq = v, q
supp = np.where(bq > 1e-12)[0]
pts = [[int(i // 49), int((i // 7) % 7), int(i % 7)] for i in supp]
inv, k2 = verify(pts, [float(bq[i]) for i in supp])
json.dump({"kernel": "w_u1 (x) w_u1 (x) (I+A_C7), axes (x1,x2,y)", "points": pts,
           "weights": [float(bq[i]) for i in supp], "inv_mu": inv, "kappa2": k2}, open(OUT, "w"), indent=0)
print(f"{k} restarts: best 1/mu_(2,1) = {inv:.10f}  kappa_2 = {k2:.10f}  |supp|={len(supp)}  -> {OUT}  t={time.time()-T0:.1f}s")
