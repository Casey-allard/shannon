#!/usr/bin/env python3
"""Phase 1 / w4: independent recomputation of the variable-split closure VSC
on C5, C7, C5^2, C7^2 (adapted from the read-only 2026-12-18 split-closure SDP).

By vertex transitivity an optimum over the intersection of all one-variable splits
can be taken uniform; for x=c*1 it suffices to impose the split at one vertex.
conv(TH cap {x_v=0}, TH cap {x_v=1}) is represented by two perspective PSD blocks
U=lam*R(a), W=(1-lam)*R(b), R(a)=[[1,a^T],[a,F]].
"""
from __future__ import annotations

import json
import pathlib
import time

import cvxpy as cp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs" / "03_vsc_recompute.json"


def cycle_power(q, n):
    V = []

    def rec(pref, k):
        if not k:
            V.append(tuple(pref))
            return
        for a in range(q):
            rec(pref + [a], k - 1)

    rec([], n)
    N = len(V)
    E = []
    for i in range(N):
        for j in range(i + 1, N):
            if all(((a - b) % q) in (0, 1, q - 1) for a, b in zip(V[i], V[j])):
                E.append((i, j))
    return V, E


def theta_body(q, n):
    V, E = cycle_power(q, n)
    N = len(V)
    x = cp.Variable(N)
    F = cp.Variable((N, N), symmetric=True)
    cons = [F >> 0, cp.diag(F) == x,
            cp.bmat([[np.ones((1, 1)), cp.reshape(x, (1, N), order="C")],
                     [cp.reshape(x, (N, 1), order="C"), F]]) >> 0]
    cons += [F[i, j] == 0 for i, j in E]
    p = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    t = time.time()
    val = p.solve(solver="CLARABEL")
    return {"value": float(val), "status": p.status, "seconds": time.time() - t}


def var_split(q, n, solver="CLARABEL"):
    V, E = cycle_power(q, n)
    N = len(V)
    U = cp.Variable((N + 1, N + 1), symmetric=True)
    W = cp.Variable((N + 1, N + 1), symmetric=True)
    lam = cp.Variable()
    c = cp.Variable()
    cons = [U >> 0, W >> 0, lam >= 0, lam <= 1, U[0, 0] == lam, W[0, 0] == 1 - lam,
            cp.diag(U[1:, 1:]) == U[0, 1:], cp.diag(W[1:, 1:]) == W[0, 1:],
            U[0, 1] == 0, W[0, 1] == 1 - lam, U[0, 1:] + W[0, 1:] == c]
    cons += [U[i + 1, j + 1] == 0 for i, j in E]
    cons += [W[i + 1, j + 1] == 0 for i, j in E]
    p = cp.Problem(cp.Maximize(N * c), cons)
    t = time.time()
    val = p.solve(solver=solver)
    out = {"value": float(val), "c": float(c.value), "lam": float(lam.value),
           "status": p.status, "seconds": time.time() - t}
    if c.value is not None:
        out["value_per_vertex"] = float(c.value)
    return out


def main():
    out = {"cases": {}, "note": "Independent recomputation in phase1/w4 scope; prior campaign values are listed for cross-check."}
    prior = {
        "C5^1": 2.0, "C7^1": 3.0, "C5^2": 5.0, "C7^2": 10.936722072597528,
    }
    for q, n in [(5, 1), (7, 1), (5, 2), (7, 2)]:
        tb = theta_body(q, n)
        vs_c = var_split(q, n, "CLARABEL")
        vs_s = var_split(q, n, "SCS")
        key = f"C{q}^{n}"
        N = q ** n
        c = vs_c["c"]
        out["cases"][key] = {
            "N": N,
            "theta_body": tb,
            "variable_split_CLARABEL": vs_c,
            "variable_split_SCS": vs_s,
            "prior_recorded_value": prior[key],
            "abs_diff_CLARABEL_vs_prior": abs(vs_c["value"] - prior[key]),
            "uniform_density_c": c,
            "c_le_one_third": bool(c <= 1 / 3 + 1e-9),
            "odd_cycle_uniform_slack_n1_or_all_L_ge3": (float(min(((L - 1) / (2 * L) - c for L in (5,))) if q == 5 and n == 1 else
                                                         (min(((L - 1) / (2 * L) - c for L in (7,))) if q == 7 and n == 1 else
                                                          (1 / 3 - c) if n >= 2 else None))),
        }
        print(key, "theta", round(tb["value"], 9), "VSC CLARABEL", round(vs_c["value"], 9),
              "SCS", round(vs_s["value"], 9), "c", round(c, 9))
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
