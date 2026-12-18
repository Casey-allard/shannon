#!/usr/bin/env python3
"""Wedge B / Stage 19 / Cycle 1 / Probe 3 -- two-sided empirical climb test of
    Phi_d(alpha)^{1/d} = (min_{p in Delta(Z_7^d)} p^T L_alpha^{(d)} p)^{-1/d},  L_alpha^{(d)} = (I + alpha A_{C7})^{(x) d}
at alpha = 0.75 for d = 6, 7, 8 from brick (record-IS) seeds, product seeds, and NON-brick random-greedy seeds.
Kill-switch (Stage 18 Survivor 1): any value > 3.30 => headroom < 0.5%.
Usage: python3 wb_c1_p3_highd_climb.py <d> [alpha]       (each call < 60 s CPU, <= 4 threads)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
import sys, time
import numpy as np

T0 = time.time()
d = int(sys.argv[1]); a = float(sys.argv[2]) if len(sys.argv) > 2 else 0.75
TBUDGET = 50.0
u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0)); TH = 7.0 / (1.0 + 2.0 * u1)
SEEDS = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
rng = np.random.default_rng(19_0175 + d)
DT = np.float64 if d <= 7 else np.float32


def apply_L(p, dd):
    out = p.reshape((7,) * dd)
    for ax in range(dd):
        out = out + a * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()


def val(p, dd):
    return float(np.dot(p.astype(np.float64), apply_L(p, dd).astype(np.float64)))


def mm(p0, dd, iters, tcap):
    p = np.maximum(p0, 0).astype(DT); p /= p.sum()
    best = (val(p, dd), p.copy()); t = time.time()
    for it in range(iters):
        Lp = apply_L(p, dd)
        p = p / np.maximum(Lp, 1e-30); p /= p.sum()
        if it % 5 == 4 or it == iters - 1:
            v = val(p, dd)
            if v < best[0]: best = (v, p.copy())
        if time.time() - t > tcap: break
    return best


def polish(p0, dd, tcap):
    """projected-gradient (L-BFGS-B on the scale-invariant ratio p^T L p / (1^T p)^2) local descent"""
    from scipy.optimize import minimize
    sc = TH ** dd; t = time.time()
    def obj(x):
        s = float(x.sum()); q = x / s; Lq = apply_L(q, dd).astype(np.float64)
        v = sc * float(q @ Lq); g = sc * 2.0 * Lq
        return v, (g - float(g @ q)) / s
    res = minimize(obj, p0.astype(np.float64), jac=True, method="L-BFGS-B", bounds=[(0.0, None)] * p0.size,
                   options={"maxiter": 400, "ftol": 1e-14, "gtol": 1e-12,
                            "maxfun": 600}, callback=lambda xk: None)
    q = np.maximum(res.x, 0); q /= q.sum()
    return val(q, dd), q


def load_is(dd):
    if dd == 2:
        pts = np.array([(k * 7 // 10, (3 * k % 10) * 7 // 10) for k in range(10)])
        ind = np.zeros((7, 7)); ind[tuple(pts.T)] = 1.0
        return ind.ravel(), 10
    if dd == 3:
        import json
        W = json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"))
        pts = np.array(W["words"], dtype=int).reshape(-1, 3)
        ind = np.zeros((7,) * 3); ind[tuple(pts.T)] = 1.0
        return ind.ravel(), len(pts)
    f = f"{SEEDS}/seed_d{dd}_{ {4:108, 5:367, 6:1109, 7:3686}[dd] }.txt"
    pts = np.loadtxt(f, dtype=int).reshape(-1, dd)
    ind = np.zeros((7,) * dd); ind[tuple(pts.T)] = 1.0
    return ind.ravel(), len(pts)


def greedy_random_is(dd):
    """random-order greedy maximal independent set in C_7^{boxtimes d} (non-brick seed)"""
    N = 7 ** dd
    blocked = np.zeros((7,) * dd, dtype=bool); ind = np.zeros((7,) * dd)
    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * dd, indexing="ij")).reshape(dd, -1).T
    for idx in rng.permutation(N):
        x = np.unravel_index(idx, (7,) * dd)
        if blocked[x]: continue
        ind[x] = 1.0
        nb = (np.array(x)[None, :] + offs) % 7
        blocked[tuple(nb.T)] = True
    return ind.ravel(), int(ind.sum())


def rate(v, dd): return (1.0 / v) ** (1.0 / dd)


results = []
def record(tag, v, dd=d):
    r = rate(v, dd); results.append((r, tag))
    print(f"  d={dd} a={a}: {tag:58s} Phi^(1/d)={r:.6f}  (theta={TH:.6f}, gap={TH-r:+.5f})  t={time.time()-T0:.1f}s", flush=True)

# --- low-d building blocks (cheap, exact-ish) ---
blocks = {}
# d=1 optimum 2K1+P2: {0,2,4,5}
p1 = np.zeros(7); p1[[0, 2]] = 1.0; p1[[4, 5]] = 1.0 / (1 + a); p1 /= p1.sum(); blocks[1] = p1
# d=2 optimum 9K1+K4 (from probe 1 MILP); reconstruct by MM from I10 blur + polishing
for dd in (2, 3, 4, 5):
    ind, n = load_is(dd)
    best = None
    for eps in (0.0, 0.01, 0.05, 0.2):
        v, p = mm(ind + eps * rng.random(ind.size), dd, 300, 4.0)
        v, p = polish(p + 1e-6 / p.size, dd, 4.0)
        if best is None or v < best[0]: best = (v, p)
    blocks[dd] = best[1]
    record(f"[block] blurred I_{n} (d={dd})", best[0], dd)

tl = lambda: TBUDGET - (time.time() - T0)
# --- brick seeds at dimension d ---
if d in (6, 7):
    ind, n = load_is(d)
    for eps in (0.0, 0.02, 0.1):
        v, p = mm(ind + eps * rng.random(ind.size), d, 400, min(10.0, tl() / 4))
        record(f"blurred record I_{n} eps={eps}", v)
        if d == 6 and tl() > 15:
            v, p = polish(p + 1e-7, d, 10.0); record(f"blurred record I_{n} eps={eps} + LBFGS polish", v)
# --- product seeds ---
prods = {6: [(5, 1), (3, 3), (2, 2, 2), (4, 2)], 7: [(5, 2), (4, 3), (5, 1, 1)], 8: [(5, 3), (4, 4), (2, 2, 2, 2)]}[d]
for combo in prods:
    p = blocks[combo[0]]
    for c in combo[1:]: p = np.kron(p, blocks[c])
    v0 = val(p.astype(DT), d); record(f"product {combo} (exact product value)", v0)
    if tl() > 5:
        v, _ = mm(p + 1e-3 * rng.random(p.size) / p.size, d, 200, min(10.0, tl() / 3))
        record(f"product {combo} + MM relax", v)
# --- non-brick random greedy seeds ---
if d <= 7:
    for k in range(2):
        if tl() < 5: break
        ind, n = greedy_random_is(d)
        v, _ = mm(ind + 0.05 * rng.random(ind.size), d, 400, min(8.0, tl() / 2))
        record(f"random-greedy non-brick IS |I|={n} (+blur, MM)", v)
best = max([r for r in results if not r[1].startswith("[block]")], key=lambda t: t[0])
print(f"BEST d={d} a={a}: {best[0]:.6f}  [{best[1]}]   kill-switch(>3.30) {'TRIGGERED' if best[0] > 3.30 else 'not triggered'}  total {time.time()-T0:.1f}s")
