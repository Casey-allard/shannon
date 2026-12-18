#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 2 / Probe 2 -- PSD-critical catalysis ladder
    mu_{a,b} = min_{p in Delta(Z_7^{a+b})} p^T ( w_{u1}^{(x)a} (x) w_1^{(x)b} ) p ,
    r(a,b)  := ( theta^{-a} / mu_{a,b} )^{1/b}     (MS-rate per Motzkin-Straus coordinate; r(a,1)=kappa_a)
Seeds: tensor lifts of the best lower-level optima (new PSD coord: uniform / 7 shifts of v_hole; new MS coord:
uniform on {0,2,4}), hole-punched Lovasz blocks, random; then L-BFGS-B polish + kick/re-polish basin hopping.
Usage: python3 wb_c2_p2_catalysis_ladder.py <a> <b> [tcap=50]   (one (a,b) per call, < 60 s CPU, <= 4 threads)
No cache files are written. Extra seeds: exact 7+theta point (Iso VII) lifted; record MS independent sets I_10/I_33/I_108/I_367 (x) uniform PSD.
"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
from scipy.optimize import minimize
T0 = time.time(); A_ = int(sys.argv[1]); B_ = int(sys.argv[2]); TB = float(sys.argv[3]) if len(sys.argv) > 3 else 50.0
rng = np.random.default_rng(190202)
u1 = 1 / (2 * np.cos(np.pi / 7)); TH = 7 / (1 + 2 * u1); W26 = 3.258840066218353
vhole = np.array([(1 - np.cos(6 * np.pi * (x - 5) / 7)) / 7 for x in range(7)])   # min-face of w_u1, zero at 5
is3 = np.zeros(7); is3[[0, 2, 4]] = 1 / 3


def make(a, b):
    al = [u1] * a + [1.0] * b; n = a + b
    def ap(p):
        arr = p.reshape((7,) * n)
        for ax, s in enumerate(al):
            arr = arr + s * (np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax))
        return arr.ravel()
    return ap


def polish(ap, x0, iters=3000):
    def obj(x):
        s = x.sum(); q = x / s; Lq = ap(q); g = 2 * Lq
        return float(q @ Lq), (g - float(g @ q)) / s
    x0 = np.maximum(x0, 0) + 1e-13; x0 /= x0.sum()
    r = minimize(obj, x0, jac=True, method="L-BFGS-B", bounds=[(0, None)] * x0.size,
                 options={"maxiter": iters, "ftol": 1e-16, "gtol": 1e-13})
    q = np.maximum(r.x, 0); q /= q.sum()
    return float(q @ ap(q)), q


def lift_psd(q, a, b, f):
    """insert new PSD coordinate (law f) at axis a."""
    arr = q.reshape((7,) * (a + b))
    arr = np.expand_dims(arr, a) * f.reshape((1,) * a + (7,) + (1,) * b)
    return arr.ravel()


def lift_ms(q, a, b, f):
    arr = q.reshape((7,) * (a + b))
    return (arr[..., None] * f).ravel()


best = {(0, 1): (1 / 3, is3.copy()), (1, 0): (1 / TH, np.ones(7) / 7)}
# exact Iso-VII point for (1,1): 1/mu = 7 + theta  (axis 0 = PSD x, axis 1 = MS y)
Q = np.zeros((7, 7))
for x in (0, 6): Q[x, 0] = TH * vhole[x]
for x in (1, 2, 3, 4): Q[x, 1] = TH * vhole[x]
for x, y in [(0, 5), (1, 3), (2, 6), (3, 4), (4, 6), (5, 4), (6, 2)]: Q[x, y] = 1.0
Q /= Q.sum(); best[(1, 1)] = (float(Q.ravel() @ make(1, 1)(Q.ravel())), Q.ravel())
SEEDS = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
def record_is(b):
    import json
    if b == 1: return is3.copy()
    if b == 2:
        pts = np.array([(k * 7 // 10, (3 * k % 10) * 7 // 10) for k in range(10)])
    elif b == 3:
        pts = np.array(json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"))["words"])
    else:
        pts = np.loadtxt(f"{SEEDS}/seed_d{b}_{ {4:108, 5:367}[b] }.txt", dtype=int).reshape(-1, b)
    ind = np.zeros((7,) * b); ind[tuple(pts.T)] = 1.0
    return ind.ravel() / ind.sum()
import glob
prev = None
if False:
    Z = np.load(prev)
    for k in Z.files:
        a0, b0 = int(k[1:k.index("b")]), int(k[k.index("b") + 1:])
        q = Z[k]; v = float(q @ make(a0, b0)(q))
        if (a0, b0) not in best or v < best[(a0, b0)][0]: best[(a0, b0)] = (v, q)
def rate(a, b, v): return (TH ** (-a) / v) ** (1 / b)

# self-contained ladder (no cache files): climb a' = 1..a at fixed b, splitting the time budget
w = np.array([1.0, 2.0, 3.0, 5.0][:A_] if A_ <= 4 else [1.0] * A_)
plan = [(k + 1, B_, TB * w[k] / w.sum()) for k in range(A_)]
for a, b, tcap in plan:
    t = time.time(); ap = make(a, b); N = 7 ** (a + b)
    seeds = []
    if (a - 1, b) in best:
        q0 = best[(a - 1, b)][1]
        seeds.append(lift_psd(q0, a - 1, b, np.ones(7) / 7))
        for sh in range(7):
            seeds.append(lift_psd(q0, a - 1, b, np.roll(vhole, sh)))
    if (a, b - 1) in best:
        seeds.append(lift_ms(best[(a, b - 1)][1], a, b - 1, is3))
    rec = record_is(b)
    for _ in range(a): rec = np.kron(np.ones(7) / 7, rec)
    seeds.insert(0, rec)
    if (a, b) in best: seeds.insert(0, best[(a, b)][1])
    for _ in range(6):
        x = rng.exponential(1.0, N); x *= rng.random(N) < 0.3; seeds.append(x + 1e-12)
    bv, bq = np.inf, None
    print(f"  seeds: {len(seeds)}; record-IS seed 1/value = {1/float(rec @ ap(rec)):.6f}", flush=True)
    for s in seeds:
        if time.time() - t > tcap * 0.6: break
        v, q = polish(ap, s)
        if v < bv: bv, bq = v, q
    # basin hopping: kick support (drop / add random sites), re-polish
    while time.time() - t < tcap:
        x = bq.copy()
        supp = np.where(x > 1e-9)[0]
        drop = rng.choice(supp, size=max(1, len(supp) // 10), replace=False); x[drop] = 0
        add = rng.integers(0, N, size=max(1, len(supp) // 10)); x[add] += bq.max() * rng.random(len(add))
        v, q = polish(ap, x)
        if v < bv - 1e-15: bv, bq = v, q
    best[(a, b)] = (bv, bq)
    r = rate(a, b, bv)
    print(f"  (a,b)=({a},{b}): 1/mu = {1/bv:.8f}  MS-rate r = {r:.8f}  [alpha(C7)=3, W26={W26:.6f}, theta={TH:.6f}]"
          f"  {'> W26 !!' if r > W26 else ''}  |supp|={(bq>1e-9).sum()}  t={time.time()-T0:.1f}s", flush=True)
print(f"total {time.time()-T0:.1f}s")
