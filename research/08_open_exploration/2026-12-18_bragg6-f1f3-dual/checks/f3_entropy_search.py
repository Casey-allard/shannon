#!/usr/bin/env python3
"""Multi-start entropy search on the F3 endpoint face.

Objective H(p)=-sum p log p; Delta_3(u1)=H/3-log(theta).
Prior best: H=4.329392038989 (Delta=.2438687921) at the norm maximizer.
Random-vertex sampling, power-sum ascent, LP linearization descent, SLSQP polish.
Numerical only (no global certificate).
"""
from __future__ import annotations

import json, math, time, sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
OUT = HERE / "f3_entropy_search_results.json"
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
PRIOR = ROOT / "research/08_open_exploration/2026-12-18_u1-renyi2-stability/checks/renyi_floor_results.json"


def setup3():
    import itertools
    xs = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    H = [-2, -1, 0, 1, 2]
    reps, seen = [], set()
    for f in itertools.product(H, repeat=3):
        if not any(f) or f in seen:
            continue
        reps.append(f); seen.add(f); seen.add(tuple(-x for x in f))
    tr = np.exp(2j * np.pi * (xs @ np.array(reps).T) / 7)
    A = np.vstack([tr.real.T, tr.imag.T, np.ones((1, len(xs)))])
    b = np.zeros(A.shape[0]); b[-1] = 1.0
    return A, b, xs, reps


def entropy(p):
    q = p[p > 0]
    return float(-np.sum(q * np.log(q)))


def vertex(A, b, c):
    r = linprog(-c, A_eq=A, b_eq=b, bounds=[(0, None)] * len(c), method="highs")
    return r.x if r.success else None


def polish_slsqp(p, A, b, maxiter=200):
    def f(x):
        q = x[x > 1e-300]
        return float(-np.sum(q * np.log(q)))
    def g(x):
        return -np.log(np.maximum(x, 1e-15)) - 1.0
    cons = {"type": "eq", "fun": lambda x: A @ x - b, "jac": lambda x: A}
    try:
        r = minimize(f, p, jac=g, method="SLSQP", bounds=[(0.0, 1.0)] * len(p),
                     constraints=[cons], options={"maxiter": maxiter, "ftol": 1e-12, "disp": False})
        q = np.maximum(r.x, 0.0); q /= q.sum()
        return q, r
    except Exception as e:
        return p, None


def main():
    A, b, xs, reps = setup3()
    rng = np.random.default_rng(20261220)
    prior = json.loads(PRIOR.read_text())
    w = prior["results"]["3"]["witness"]
    p0 = np.zeros(343)
    for s, v in zip(w["support_lex"], w["values"]):
        p0[s[0] * 49 + s[1] * 7 + s[2]] = v
    print("constraints", A.shape, "prior H", entropy(p0) / 3 - math.log(THETA), flush=True)

    rec = {"prior_H": entropy(p0), "prior_delta": entropy(p0) / 3 - math.log(THETA),
           "theta": THETA, "p2_tensor_floor_delta": 0.224005244,
           "vertices": [], "slsqp": []}
    bestH = entropy(p0); bestp = p0.copy(); bestsrc = "prior"

    # random vertex sample and power-sum ascent
    cand = [p0]
    t0 = time.time()
    nvert = 2500
    for t in range(nvert):
        c = rng.normal(size=343)
        p = vertex(A, b, c)
        if p is None:
            continue
        h = entropy(p); cand.append(p)
        if h < bestH:
            bestH, bestp, bestsrc = h, p.copy(), f"random_vertex_t{t}"
    print("random vertices time", time.time() - t0, "bestH", bestH, "delta", bestH / 3 - math.log(THETA), flush=True)
    # power-sum ascent from a selection of random vertices
    cand.sort(key=entropy)
    seeds = cand[:30] + [p0]
    for k in (3, 4, 6):
        for si, s in enumerate(seeds[:30]):
            p = s.copy()
            for it in range(25):
                grad = (np.maximum(p, 1e-12) ** (k - 1))
                qv = vertex(A, b, grad)
                if qv is None:
                    break
                if np.max(np.abs(qv - p)) < 1e-12:
                    break
                p = qv
            h = entropy(p)
            if h < bestH:
                bestH, bestp, bestsrc = h, p.copy(), f"power{k}_seed{si}"
        print("power", k, "bestH", bestH, "delta", bestH / 3 - math.log(THETA), flush=True)
    # SLSQP polish from low entropy seeds and prior
    seeds = sorted(cand, key=entropy)[:15] + [p0]
    for j, s in enumerate(seeds):
        q, rr = polish_slsqp(s, A, b)
        h = entropy(q)
        rec["slsqp"].append({"j": j, "H": h, "delta": h / 3 - math.log(THETA),
                             "status": None if rr is None else str(rr.message)[:120],
                             "nit": None if rr is None else int(rr.nit)})
        if h < bestH:
            bestH, bestp, bestsrc = h, q.copy(), f"slsqp_seed{j}"
        print("slsqp", j, "H", h, "delta", h / 3 - math.log(THETA),
              "success", None if rr is None else rr.success, flush=True)

    rec["best_H"] = bestH; rec["best_delta"] = bestH / 3 - math.log(THETA)
    rec["best_source"] = bestsrc
    rec["best_support"] = int(np.sum(bestp > 1e-12))
    rec["best_p"] = [[int(i // 49), int((i // 7) % 7), int(i % 7)] for i in np.where(bestp > 1e-12)[0]]
    rec["best_values"] = [float(v) for v in bestp[bestp > 1e-12]]
    rec["feasible_residual"] = float(np.max(np.abs(A @ bestp - b)))
    rec["best_norm2"] = float(bestp @ bestp)
    OUT.write_text(json.dumps(rec, indent=1) + "\n")
    print("BEST", bestH, rec["best_delta"], bestsrc, "support", rec["best_support"], flush=True)


if __name__ == "__main__":
    main()
