#!/usr/bin/env python3
"""Find G,H with alpha(GxH) > upsilon(G) upsilon(H) at t=4/7 -> rigorous submult failure."""
from __future__ import annotations
import sys, os, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

SHARED = os.path.join(os.path.dirname(__file__), "..", "..", "shared")
sys.path.insert(0, os.path.abspath(SHARED))
import graphlib as gl
import explore4 as e4


def alpha_ilp(A):
    n = A.shape[0]
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                r = np.zeros(n); r[i] = r[j] = 1.0; rows.append(r)
    if not rows:
        return n
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(np.array(rows), -np.inf, np.ones(len(rows))),
               options={"time_limit": 20.0})
    if not res.success:
        return None
    return int(round(-res.fun))


def upsilon(A, t=4.0/7.0, starts=36, iters=3000):
    n = A.shape[0]
    M = np.eye(n) + t * A.astype(float)
    q, _ = e4.q_min(M, n_starts=starts, iters=iters, seed=11)
    return 1.0 / q


def main():
    rng = np.random.default_rng(777)
    graphs = []
    for n in (4, 5, 6, 7, 8):
        for p in (0.2, 0.35, 0.5, 0.65, 0.8):
            for rep in range(3):
                A = np.zeros((n, n), dtype=bool)
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < p:
                            A[i, j] = A[j, i] = True
                graphs.append(A)
    recs = []
    print("computing upsilon/alpha for", len(graphs), "graphs", flush=True)
    for idx, A in enumerate(graphs):
        up = upsilon(A)
        al = alpha_ilp(A)
        if al is None:
            continue
        recs.append(dict(idx=idx, n=A.shape[0], edges=int(A.sum()//2), alpha=al, ups=up,
                         ratio=up / max(al, 1)))
    recs.sort(key=lambda r: r["ratio"])
    for r in recs[:15]:
        print(r)
    # test pairs of low-ratio graphs (and some random) for alpha(GxH) > upsG*upsH
    cand = recs[:25]
    found = 0
    t0 = time.time()
    for ii in range(len(cand)):
        for jj in range(ii, len(cand)):
            ri, rj = cand[ii], cand[jj]
            if ri["n"] * rj["n"] > 49:
                continue
            A, B = graphs[ri["idx"]], graphs[rj["idx"]]
            P = gl.strong_product(A, B)
            ap = alpha_ilp(P)
            if ap is None:
                continue
            bound = ri["ups"] * rj["ups"]
            if ap > bound + 1e-9:
                print(f"FOUND alpha violation: idx {ri['idx']} x {rj['idx']} "
                      f"alpha(GxH)={ap} > upsG*upsH={bound:.6f}", flush=True)
                found += 1
            if time.time() - t0 > 300:
                print("time cap reached")
                break
        if time.time() - t0 > 300:
            break
    print("found", found, "elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
