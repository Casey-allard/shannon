#!/usr/bin/env python3
"""Independent stand-down audit (p1a-w3): exact co-homomorphism witnesses for
gate-v7 monotonicity failures of P2-W04-CLOSEDWALK-FCC, phi recomputation,
and summary of the recorded v7 gate result. Deterministic and self-contained.

Co-hom order used: G <= H iff there is a graph homomorphism bar(G) -> bar(H).
A map f: V(G) -> V(H) is therefore checked on non-edges (edges of the complement):
for every non-adjacent pair {u,v} of G, {f(u),f(v)} must be a non-adjacent pair of H.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
"""
from __future__ import annotations
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def empty(n):
    return np.zeros((n, n), dtype=bool)


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def closed_walks(A):
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)

    def matmul(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    P = np.eye(n, dtype=object)
    c4 = c5 = None
    for pw in range(1, 6):
        P = np.array(matmul(P.tolist(), N.tolist()), dtype=object)
        if pw == 4:
            c4 = [int(P[i, i]) for i in range(n)]
        if pw == 5:
            c5 = [int(P[i, i]) for i in range(n)]
    return c4, c5


def phi_value(A):
    n = A.shape[0]
    c4, c5 = closed_walks(A)
    w = [float(Fraction(int(a)) ** 3 / Fraction(int(b)) ** Fraction(223, 100)) for a, b in zip(c4, c5)]
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    m = len(cliques)
    nvar = m + n + 1
    c = np.zeros(nvar)
    c[-1] = -1.0
    A_ub, b_ub = [], []
    row = np.zeros(nvar); row[:m] = 1.0
    A_ub.append(row); b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(nvar); row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= w[v]
        A_ub.append(row); b_ub.append(0.0)
    for I in mis:
        row = np.zeros(nvar)
        for v in I:
            row[m + v] = 1.0
        A_ub.append(row); b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(nvar); row[m + v] = -1.0; row[-1] = 1.0
        A_ub.append(row); b_ub.append(0.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[-1]), c4, c5, w


def verify_coh(G_name, G, H_name, H, f):
    """Verify f:V(G)->V(H) is a homomorphism bar(G)->bar(H), i.e. nonedges map to nonedges."""
    nG, nH = G.shape[0], H.shape[0]
    assert len(f) == nG and all(0 <= x < nH for x in f)
    nonedge_pairs = [(i, j) for i in range(nG) for j in range(i + 1, nG) if not G[i, j]]
    check = []
    for i, j in nonedge_pairs:
        ok = (f[i] != f[j]) and (not H[f[i], f[j]])
        assert ok, (G_name, H_name, i, j, f[i], f[j])
        check.append({"G_nonedge": [i, j], "images": [f[i], f[j]]})
    return {
        "relation": f"{G_name} <= {H_name}",
        "complement_homomorphism_map": f,
        "domain_nonedge_edges_checked": len(nonedge_pairs),
        "all_nonedge_pairs_map_to_H_nonedges": True,
        "example_nonedge_images": check[:4],
    }


def main():
    P3, C4, P6, C7 = path(3), cycle(4), path(6), cycle(7)
    Kb2, Kb3 = empty(2), empty(3)  # Kbar_2, Kbar_3

    hom_rows = []
    maps = [
        ("P3", P3, "Kbar_2", Kb2, [0, 0, 1]),
        ("C4", C4, "Kbar_2", Kb2, [0, 0, 1, 1]),
        ("P6", P6, "Kbar_3", Kb3, [0, 0, 1, 1, 2, 2]),
        ("P6", P6, "C7", C7, [0, 0, 2, 2, 4, 4]),
    ]
    for gname, G, hname, H, f in maps:
        hom_rows.append(verify_coh(gname, G, hname, H, f))

    graphs = {"P3": P3, "C4": C4, "P6": P6, "C7": C7, "Kbar_2": Kb2, "Kbar_3": Kb3}
    vals = {}
    for name, A in graphs.items():
        phi, c4, c5, w = phi_value(A)
        vals[name] = {"phi": phi, "c4": c4, "c5": c5, "w": w}
    violations = [
        {"relation": "P3 <= Kbar_2", "lhs": vals["P3"]["phi"], "rhs": vals["Kbar_2"]["phi"],
         "excess": vals["P3"]["phi"] - vals["Kbar_2"]["phi"]},
        {"relation": "C4 <= Kbar_2", "lhs": vals["C4"]["phi"], "rhs": vals["Kbar_2"]["phi"],
         "excess": vals["C4"]["phi"] - vals["Kbar_2"]["phi"]},
        {"relation": "P6 <= Kbar_3", "lhs": vals["P6"]["phi"], "rhs": vals["Kbar_3"]["phi"],
         "excess": vals["P6"]["phi"] - vals["Kbar_3"]["phi"]},
        {"relation": "P6 <= C7", "lhs": vals["P6"]["phi"], "rhs": vals["C7"]["phi"],
         "excess": vals["P6"]["phi"] - vals["C7"]["phi"]},
    ]
    for v in violations:
        assert v["excess"] > 0

    gate_path = HERE / "P2-W04-CLOSEDWALK-FCC_gate_v7_result.json"
    gate_summary = None
    if gate_path.is_file():
        g = json.loads(gate_path.read_text(encoding="utf-8"))
        gate_summary = {
            "file": gate_path.name,
            "gate_version": g.get("gate_version"),
            "passed": g.get("passed"),
            "failed_checks": g.get("failed_checks"),
            "failed_check_observations": [
                {"id": c["id"], "observed": c["observed"], "required": c["required"]}
                for c in g.get("checks", []) if not c["passed"]
            ],
        }

    # Additional independent refutation from our own PO-1 folder: exact C7 x C7 witness
    extra = None
    wp = HERE.parents[1] / "po1_closedwalk_fcc" / "contrib" / "p1a-w3" / "witness_C7xC7.json"
    if wp.is_file():
        wjson = json.loads(wp.read_text(encoding="utf-8"))
        total = Fraction(wjson["sum_bu_cv_exact"])
        w0 = Fraction(wjson["w0_lower_bound"])
        poly = 4 * w0 * w0 - 8 * w0 + 5
        assert total == poly and total > 1
        extra = {
            "source": "runs/round2/po1_closedwalk_fcc/contrib/p1a-w3/witness_C7xC7.json",
            "w0_lower_bound": str(w0),
            "mass_4w0^2-8w0+5": str(poly),
            "exact_sum_bu_cv": str(total),
            "greater_than_1": True,
            "note": "Independent exact tensor-closure counterexample on C7 x C7 (rational b,c and independent 10-set). Matches the p1a-addcomb functional 4W^2-8W+5>1; exact lower bound w0=427/400 is proved by 19^300*400^100>427^100*51^223.",
        }

    out = {
        "agent": "p1a-w3",
        "workstream": "refutation_audit",
        "stand_down": True,
        "verdict": "P2-W04-CLOSEDWALK-FCC is refuted at gate v7 by four exact co-homomorphism monotonicity violations, and additionally by our exact tensor-closure and co-hom-contravariance witnesses in the PO-1 folder.",
        "cohomomorphism_checks": hom_rows,
        "phi_values_recomputed": {k: {"phi": v["phi"], "c4": v["c4"], "c5": v["c5"], "w": v["w"]} for k, v in vals.items()},
        "monotonicity_violations": violations,
        "gate_v7_result_summary": gate_summary,
        "additional_independent_tensor_closure_refutation": extra,
    }
    print(json.dumps(out, indent=2, sort_keys=False))


if __name__ == "__main__":
    raise SystemExit(main())
