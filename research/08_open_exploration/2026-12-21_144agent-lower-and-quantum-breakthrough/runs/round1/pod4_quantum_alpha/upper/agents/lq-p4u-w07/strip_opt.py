#!/usr/bin/env python3
"""Nonconvex search for a strip-local counterexample with rank-1 effects.

Model: H=I_d (we normalize Tr H to 1 at the end; effects S_i^b = (c_i^b/d) v v^T
with unit vectors v).  Constraints:
  * v_i^b orthogonal v_j^{b'} for i!=j and |b-b'|_cyc<=1 (closed-neighbourhood)
  * T_i = sum_b c_i^b v_i^b (v_i^b)^T <= I_d   (so B_i = T_i/d <= H=I_d/d)
Objective: total strip trace = (1/d) sum_{i,b} c_i^b.
"""
from __future__ import annotations
import math, sys, json
import numpy as np
from scipy.optimize import minimize


def unpack(x, m, n, d):
    V = x[:m * n * d].reshape(m, n, d)
    c = x[m * n * d:].reshape(m, n).reshape(m, n)
    norms = np.linalg.norm(V, axis=2, keepdims=True)
    norms = np.maximum(norms, 1e-12)
    Vn = V / norms
    return Vn, c


def evaluate(x, m, n, d, lam_o, lam_f, target_orth_w=1.0):
    V, c = unpack(x, m, n, d)
    total = float(np.sum(c))
    orth = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for b in range(n):
                for b2 in range(n):
                    dist = min((b - b2) % n, (b2 - b) % n)
                    if dist <= 1:
                        z = float(V[i, b] @ V[j, b2])
                        orth += z * z
    frame = 0.0
    for i in range(m):
        T = np.zeros((d, d))
        for b in range(n):
            T += c[i, b] * np.outer(V[i, b], V[i, b])
        ev = np.linalg.eigvalsh((T + T.T) / 2)
        frame += float(np.sum(np.maximum(ev - 1.0, 0.0) ** 2))
    loss = -total + lam_o * orth + lam_f * frame
    return loss, total, orth, frame


def run(m, n, d, seed=0, restarts=3, maxiter=600, lam_o=200.0, lam_f=200.0):
    rng = np.random.default_rng(seed)
    best = None
    for rest in range(restarts):
        x0 = rng.standard_normal(m * n * d)
        c0 = rng.uniform(0.0, 1.0, m * n)
        x0 = np.concatenate([x0, c0])
        bounds = [(None, None)] * (m * n * d) + [(0.0, None)] * (m * n)
        res = minimize(lambda x: evaluate(x, m, n, d, lam_o, lam_f)[0], x0,
                       method="L-BFGS-B", bounds=bounds,
                       options={"maxiter": maxiter, "maxfun": 200000, "ftol": 1e-12, "gtol": 1e-8})
        loss, total, orth, frame = evaluate(res.x, m, n, d, lam_o, lam_f)
        rec = dict(restart=rest, loss=loss, total_c=total, total_trace=total / d,
                   orth=orth, frame=frame, nit=res.nit, success=bool(res.success))
        print(rec, flush=True)
        # accept as feasible if penalties tiny
        feasible = orth < 1e-8 and frame < 1e-8
        if best is None or (feasible and (not best[0] or total > best[1])) or (not best[0] and total > best[1]):
            best = (feasible, total, res.x.copy(), rec)
    return best


if __name__ == "__main__":
    task = sys.argv[1] if len(sys.argv) > 1 else "c5"
    if task == "c5":
        m, n, d = 3, 5, 3
        target = 2.0
    else:
        m, n, d = 4, 7, 3
        target = 3.0
    best = run(m, n, d, seed=1234, restarts=5, maxiter=1200)
    print("BEST", best[0], best[1] / d, "target", target)
    # pretty diagnostics
    V, c = unpack(best[2], m, n, d)
    for i in range(m):
        T = sum(c[i, b] * np.outer(V[i, b], V[i, b]) for b in range(n))
        print("message", i, "weight sum", float(np.sum(c[i])), "trace/d", float(np.trace(T)) / d,
              "eigs", np.linalg.eigvalsh((T + T.T) / 2))
    # save arrays if promising
    np.savez("outputs/strip_opt_%s.npz" % task, V=V, c=c)
