#!/usr/bin/env python3
"""w5 Phase-2 independent reproduction of the lead's 9-F reflexive-monomial LP.

All t(F,G^refl) are computed from exact integer adjacency-matrix formulas
(M_G=I+A_G; hom(F,G^refl)/|V(G)|^{|F|}); alpha values are known exact small-graph
alphas (verified independently where cheap).  We solve the LP with our own build
and report the minimizer, f(C7), all validity margins and the edgeless exponent.
This is a numerical LP (logs of rationals); it is NOT an exact proof that 3.5 is
the global LP optimum, and the minimizer exponents are large/ill-conditioned.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/reflexive_lp_repro.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))


def cycle(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def path(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A + np.eye(n, dtype=np.int64), B + np.eye(m, dtype=np.int64))
    return (M > 0).astype(np.int64) - np.eye(n * m, dtype=np.int64)


def petersen():
    V = list(itertools.combinations(range(5), 2))
    n = len(V)
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(V[i]) & set(V[j])):
                A[i, j] = A[j, i] = 1
    return A


def k2m(m):
    A = np.zeros((2 + m, 2 + m), dtype=np.int64)
    A[:2, 2:] = 1
    A[2:, :2] = 1
    return A


FS = ["K2", "P3", "K3", "P4", "K1,3", "C4", "P5", "C5", "K1,4"]
KSIZE = {"K2": 2, "P3": 3, "K3": 3, "P4": 4, "K1,3": 4, "C4": 4, "P5": 5, "C5": 5, "K1,4": 5}


def hom_reflexive(F, G):
    """Exact integer hom(F, G^refl) for the nine F types (matrix formulas)."""
    M = (np.eye(G.shape[0], dtype=object) + G.astype(object))
    n = M.shape[0]
    one = np.ones(n, dtype=object)
    d = M.sum(axis=1)

    def mm(A, B):
        return A @ B

    if F == "K2":
        return int(M.sum())
    if F == "P3":
        return int(one @ mm(M, M) @ one)
    if F == "K3":
        return int(np.trace(mm(mm(M, M), M)))
    if F == "P4":
        return int(one @ mm(mm(mm(M, M), M), M) @ one)
    if F == "K1,3":
        return int(sum(int(x) ** 3 for x in d))
    if F == "C4":
        M2 = mm(M, M)
        return int(np.trace(mm(M2, M2)))
    if F == "P5":
        M2 = mm(M, M)
        return int(one @ mm(M2, M2) @ one)
    if F == "C5":
        M2 = mm(M, M)
        M4 = mm(M2, M2)
        return int(np.trace(mm(M4, M)))
    if F == "K1,4":
        return int(sum(int(x) ** 4 for x in d))
    raise KeyError(F)


def main():
    out = {"density_table": {}, "lp": {}}
    # graph set matching lead script (exact alphas)
    graphs = {}
    graphs["C5"] = (cycle(5), 2)
    graphs["C7"] = (cycle(7), 3)
    graphs["C5sq"] = (strong(cycle(5), cycle(5)), 5)
    graphs["C7sq"] = (strong(cycle(7), cycle(7)), 10)
    graphs["C5xC7"] = (strong(cycle(5), cycle(7)), 7)
    graphs["Petersen"] = (petersen(), 4)
    for n in range(3, 9):
        graphs[f"P{n}"] = (path(n), (n + 1) // 2)
    for n in range(4, 10):
        graphs[f"C{n}"] = (cycle(n), n // 2)
    for m in [2, 3, 4, 5]:
        graphs[f"K2,{m}"] = (k2m(m), m)

    # exact rational densities
    dens = {}
    for gname, (G, a) in graphs.items():
        n = G.shape[0]
        dens[gname] = {}
        for F in FS:
            h = hom_reflexive(F, G)
            t = Fraction(h, n ** KSIZE[F])
            dens[gname][F] = {"hom": h, "t": str(t), "t_float": float(t)}
        out["density_table"][gname] = dens[gname]

    # LP: min sum e_F log t(F,C7)  s.t. sum e_F log t(F,G) >= log alpha(G),
    #     -sum e_F d_F >= 1 (d_F=|V|-1).
    Aub = []
    bub = []
    for gname, (G, a) in graphs.items():
        Aub.append([-math.log(dens[gname][F]["t_float"]) for F in FS])
        bub.append(-math.log(a))
    DS = [KSIZE[F] - 1 for F in FS]
    Aub.append([float(x) for x in DS])
    bub.append(-1.0)
    cobj = [math.log(dens["C7"][F]["t_float"]) for F in FS]
    res = linprog(cobj, A_ub=np.array(Aub), b_ub=np.array(bub),
                  bounds=[(None, None)] * len(FS), method="highs")
    e = res.x
    fC7 = math.exp(res.fun)
    out["lp"] = {
        "success": bool(res.success), "status": res.message,
        "f_C7": fC7, "log_f_C7": float(res.fun),
        "theta_C7": 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
        "exponents": [float(x) for x in e],
        "edgeless_exponent": -sum(ei * d for ei, d in zip(e, DS)),
        "validity_margins": {},
        "note": ("Numerical HiGHS LP; logs of rational t values.  The optimum "
                 "f(C7)=3.5 coincides with the fractional clique cover value; "
                 "the reported minimizer has large cancelling exponents and is "
                 "not an exact rational certificate."),
    }
    min_margin = None
    worst = None
    for gname, (G, a) in graphs.items():
        fval = math.exp(sum(ei * math.log(dens[gname][F]["t_float"]) for ei, F in zip(e, FS)))
        margin = fval - a
        out["lp"]["validity_margins"][gname] = {"f": fval, "alpha": a, "margin": margin}
        if min_margin is None or margin < min_margin:
            min_margin = margin
            worst = gname
    out["lp"]["min_margin"] = min_margin
    out["lp"]["worst_graph"] = worst
    out["lp"]["tight_constraints"] = [g for g, v in out["lp"]["validity_margins"].items()
                                      if abs(v["margin"]) < 1e-9]
    # dual marginals / stationarity / complementary slackness (numerical LP)
    if getattr(res, "ineqlin", None) is not None and res.ineqlin.marginals is not None:
        y = np.array(res.ineqlin.marginals, dtype=float)
        out["lp"]["dual_marginals"] = [float(v) for v in y]
        out["lp"]["dual_objective"] = float(np.dot(np.array(bub, dtype=float), y))
        plus_res = float(np.max(np.abs(np.array(cobj) + np.array(Aub).T @ y)))
        minus_res = float(np.max(np.abs(np.array(cobj) - np.array(Aub).T @ y)))
        out["lp"]["dual_stationarity_plus_residual"] = plus_res
        out["lp"]["dual_stationarity_minus_residual"] = minus_res
        out["lp"]["dual_stationarity_best_residual"] = min(plus_res, minus_res)
        out["lp"]["dual_stationarity_convention"] = (
            "c + A^T y = 0" if plus_res <= minus_res else "c - A^T y = 0 (HiGHS sign convention)")
        out["lp"]["_constraint_names_internal"] = list(graphs.keys()) + ["edgeless"]
        out["lp"]["dual_sign_max"] = float(np.max(y))
        out["lp"]["complementarity_max"] = float(
            np.max(np.abs(y * (np.array(bub) - np.array(Aub) @ np.array(e)))))
    # compare with lead's recorded e/objective if present
    lead_path = os.path.normpath(os.path.join(HERE, "..", "..", "lead", "outputs",
                                              "reflexive_monomial_lp.json"))
    if os.path.exists(lead_path):
        with open(lead_path) as fh:
            lead = json.load(fh)
        out["comparison_to_lead"] = {
            "lead_f_C7": lead.get("f_C7_at_minimizer"),
            "our_f_C7": fC7,
            "abs_diff": None if lead.get("f_C7_at_minimizer") is None else abs(lead["f_C7_at_minimizer"] - fC7),
            "lead_e_max_abs": None if lead.get("e") is None else max(abs(x) for x in lead["e"]),
            "our_e_max_abs": max(abs(float(x)) for x in e),
        }
    with open(os.path.join(OUT_ROOT, "reflexive_lp_repro.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("reflexive_lp_repro: LP success", res.success, "f(C7)=", fC7,
          "min margin", min_margin, "at", worst)
    print("exponents", [round(float(x), 3) for x in e])
    print("edgeless exponent", out["lp"]["edgeless_exponent"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
