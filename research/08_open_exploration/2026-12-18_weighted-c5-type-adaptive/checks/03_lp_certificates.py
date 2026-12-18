#!/usr/bin/env python3
"""W-01 / 03: exact LP dual certificates for the n=2 type-refined test.

For a graph G the fractional clique-cover LP is

    chi_fbar(G) = min { sum_S y_S : y_S >= 0, sum_{S ni v} y_S >= 1 for all v }
                = max { sum_v z_v : z_v >= 0, sum_{v in S} z_v <= 1 for every clique S }

(S ranges over all nonempty cliques of G).  Its optimum is an upper bound on
alpha(G); on every n=2 type-class graph of C5 it equals alpha = H_f^F(T_P^2).

The script solves primal and dual with HiGHS (scipy.optimize.linprog), records
the primal/dual residual and rounds the optimal pair to exact rationals; the
rounded certificate is checked exactly with fractions.Fraction.

It also solves the same LP for the untyped C5^{boxtimes 2} calibration graph.

Run on wick:
    /home/callard/shannon/.venv/bin/python -B 03_lp_certificates.py
Output: results/03_lp_certificates.json
"""
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)


def cyc(a, b):
    d = (a - b) % 5
    return min(d, 5 - d)


def words_of_type(counts):
    letters = []
    for i, c in enumerate(counts):
        letters += [i] * c
    return sorted(set(itertools.permutations(letters)))


def graph(words):
    N = len(words)
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if all(cyc(words[i][t], words[j][t]) <= 1 for t in range(len(words[i]))):
                adj[i][j] = adj[j][i] = True
    return adj


def alpha_exact(adj):
    N = len(adj)
    nb = [0] * N
    for i in range(N):
        for j in range(N):
            if adj[i][j]:
                nb[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        v = (cand & -cand).bit_length() - 1
        rec(cand & ~(1 << v), size)
        rec(cand & ~(1 << v) & ~nb[v], size + 1)

    rec((1 << N) - 1, 0)
    return best


def omega_exact(adj):
    """Maximum clique number: branch on v, then keep only neighbours of v."""
    N = len(adj)
    nb = [0] * N
    for i in range(N):
        for j in range(N):
            if adj[i][j]:
                nb[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        v = (cand & -cand).bit_length() - 1
        rec(cand & ~(1 << v), size)
        rec(cand & ~(1 << v) & nb[v], size + 1)

    rec((1 << N) - 1, 0)
    return best


def all_cliques(adj, omega):
    N = len(adj)
    out = []
    for r in range(1, omega + 1):
        for S in itertools.combinations(range(N), r):
            if all(adj[a][b] for a, b in itertools.combinations(S, 2)):
                out.append(S)
    return out


def solve_lp(adj, label):
    N = len(adj)
    om = omega_exact(adj)
    cliques = all_cliques(adj, om)
    m = len(cliques)
    A = np.zeros((N, m))
    for j, S in enumerate(cliques):
        for v in S:
            A[v, j] = 1.0
    c = np.ones(m)
    rp = linprog(c, A_ub=-A, b_ub=-np.ones(N), bounds=(0, None), method="highs")
    assert rp.success, rp.message
    rd = linprog(-np.ones(N), A_ub=A.T, b_ub=np.ones(m), bounds=(0, None), method="highs")
    assert rd.success, rd.message
    y = np.asarray(rp.x, dtype=float)
    z = np.asarray(rd.x, dtype=float)
    pval = float(rp.fun)
    dval = float(-rd.fun)

    # round to exact rationals (denominators in these tiny LPs are powers of 2)
    yq = [Fraction(float(v)).limit_denominator(24) for v in y]
    zq = [Fraction(float(v)).limit_denominator(24) for v in z]
    yq = [v if v > Fraction(1, 10**9) else Fraction(0) for v in yq]
    zq = [v if v > Fraction(1, 10**9) else Fraction(0) for v in zq]

    # exact checks
    cov = [sum((yq[j] for j, S in enumerate(cliques) if v in S), Fraction(0)) for v in range(N)]
    exact_primal_ok = all(v >= 1 for v in cov) and all(x >= 0 for x in yq)
    dual_ok = all(zq[v] >= 0 for v in range(N)) and all(
        sum((zq[v] for v in S), Fraction(0)) <= 1 for S in cliques)
    pval_q = sum(yq, Fraction(0))
    dval_q = sum(zq, Fraction(0))
    exact_ok = bool(exact_primal_ok and dual_ok and pval_q == dval_q)
    if not exact_ok:
        # if rounding failed, keep the floating certificate but flag it
        pass

    out = {
        "label": label,
        "N": N,
        "omega": om,
        "num_cliques": m,
        "primal_value": pval,
        "dual_value": dval,
        "duality_gap": pval - dval,
        "primal_residual": {
            "min_coverage": float(np.min(A @ y)),
            "max_abs_coverage_minus_1": float(np.max(np.abs(A @ y - 1.0))),
            "min_y": float(np.min(y)),
        },
        "dual_residual": {
            "max_clique_sum": float(np.max(A.T @ z)),
            "max_violation_of_clique_constraint": float(max(0.0, np.max(A.T @ z) - 1.0)),
            "min_z": float(np.min(z)),
        },
        "exact": {
            "primal_value": str(pval_q),
            "dual_value": str(dval_q),
            "ok": exact_ok,
            "min_coverage": str(min(cov)) if cov else "0",
            "max_clique_sum": str(max(sum((zq[v] for v in S), Fraction(0)) for S in cliques)),
        },
        "primal_cover": [
            {"clique": list(S), "weight": str(yq[j])}
            for j, S in enumerate(cliques) if yq[j] != 0
        ],
        "dual_z": [str(v) for v in zq],
    }
    return out


def main():
    pstar = [0.7009033385133604, 0.013183724032965688,
             0.010227557944627553, 0.008450370846843754,
             0.26723500866220257]
    types = [tuple(c) for c in itertools.product(range(3), repeat=5) if sum(c) == 2]
    rows = []
    for counts in types:
        words = words_of_type(counts)
        adj = graph(words)
        res = solve_lp(adj, "n2_type_%s" % (list(counts),))
        res["counts"] = list(counts)
        res["alpha"] = alpha_exact(adj)
        res["words"] = [list(w) for w in words]
        rows.append(res)
        print(counts, "N", res["N"], "omega", res["omega"],
              "LP", res["primal_value"], "dual", res["dual_value"],
              "exact", res["exact"]["ok"])

    # uniform C5 x C5 calibration graph
    verts = list(itertools.product(range(5), repeat=2))
    adj = [[(i != j) and all(cyc(verts[i][t], verts[j][t]) <= 1 for t in range(2))
            for j in range(25)] for i in range(25)]
    c5sq = solve_lp(adj, "C5_squared_uniform_calibration")
    c5sq["vertices"] = [list(v) for v in verts]
    c5sq["alpha"] = alpha_exact(adj)
    print("C5^2: N", c5sq["N"], "omega", c5sq["omega"], "alpha", c5sq["alpha"],
          "LP", c5sq["primal_value"], "dual", c5sq["dual_value"],
          "exact", c5sq["exact"]["ok"])

    out = {
        "meta": {"pstar": pstar, "note": "fractional clique-cover LP; exact rationals rounded from HiGHS"},
        "n2_types": rows,
        "c5_squared_uniform_calibration": c5sq,
    }
    with open(OUT / "03_lp_certificates.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", OUT / "03_lp_certificates.json")


if __name__ == "__main__":
    main()
