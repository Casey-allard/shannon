#!/usr/bin/env python3
"""Exact / dual-solver calibration for the corner track.

* alpha(C7)=3 (exact brute force), alpha(C7^2)=10 and alpha(C5^2)=5 and alpha(G27)=6
  (exact MILP via scipy/HiGHS), alpha(C5^4)=25 (explicit nonlinear code, plus theta(C5^4)=25
  by multiplicativity of theta so alpha=25 exactly).
* Lovasz theta by CVXPY SDP with two solvers (CLARABEL, SCS) on C5, C7, C7bar, C7^2, G27;
  compare with closed forms and multiplicativity.
* Entropy (= max geometric mean) evaluation of the standard corners VP(Gbar) (gives
  chibar_f) and VP(G) (trap: gives chi_f, not a spectral point).
* Explicit C5^2 code {(t,2t)} and C5^4 nonlinear keyed-flat 25-code, zero-conflict checks.

Outputs: outputs/03_calibration_exact.json
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A):
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = ((np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))) > 0).astype(int)
    return M - np.eye(n * m, dtype=int)


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tv in ("a", "b") and tu == "c":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = 27
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if inter(verts[i], verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def is_independent(A, vertices):
    for a, b in itertools.combinations(vertices, 2):
        if A[a, b]:
            return False
    return True


def alpha_exact_small(A, limit_n=60):
    """Bitmask exact max independent set by branch and bound with greedy coloring bound."""
    n = A.shape[0]
    assert n <= limit_n
    adjmask = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                adjmask[i] |= 1 << j
    best = [0]

    def color_bound(P):
        # number of colors in a greedy coloring of induced subgraph P (upper bound on alpha)
        cols = []
        q = P
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            q ^= lsb
            nb = adjmask[v] & P
            placed = False
            for k in range(len(cols)):
                if cols[k] & nb == 0:
                    cols[k] |= 1 << v
                    placed = True
                    break
            if not placed:
                cols.append(1 << v)
        return len(cols)

    def rec(P, cur):
        if P == 0:
            best[0] = max(best[0], cur)
            return
        if cur + color_bound(P) <= best[0]:
            return
        lsb = P & -P
        v = lsb.bit_length() - 1
        # include v
        rec(P & ~(1 << v) & ~adjmask[v], cur + 1)
        # exclude v
        rec(P & ~(1 << v), cur)

    rec((1 << n) - 1, 0)
    return best[0]


def alpha_milp(A, time_limit=None):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    m = len(edges)
    M = lil_matrix((m, n), dtype=float)
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1
        M[r, j] = 1
    c = -np.ones(n)
    opts = {}
    if time_limit is not None:
        opts["time_limit"] = time_limit
    res = milp(
        c=c,
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix(M), -np.inf, np.ones(m)),
        options=opts,
    )
    val = None if res.fun is None else int(round(-res.fun))
    witness = None
    if res.x is not None:
        witness = [int(i) for i in range(n) if res.x[i] > 0.5]
    return {
        "value": val,
        "status": int(res.status),
        "message": str(res.message),
        "witness": witness,
        "witness_is_independent": (
            None if witness is None else is_independent(A, witness)
        ),
        "witness_size": None if witness is None else len(witness),
    }


def theta_sdp(A, solver="CLARABEL"):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges):
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        val = prob.solve(solver=solver)
        return {"value": float(val), "status": str(prob.status), "solver": solver}
    except Exception as e:  # pragma: no cover
        return {"value": None, "status": str(e), "solver": solver}


def max_geo_mean_corner(atom_vectors, n):
    """max (prod_v x_v)^{1/n} over down-closure conv{atom_vectors} via CVXPY log."""
    k = len(atom_vectors)
    atoms = np.array(atom_vectors, dtype=float)  # shape (k, n)
    lam = cp.Variable(k, nonneg=True)
    x = atoms.T @ lam
    prob = cp.Problem(cp.Maximize((1.0 / n) * cp.sum(cp.log(x))), [cp.sum(lam) == 1])
    val = prob.solve(solver="CLARABEL")
    return float(math.exp(val)), str(prob.status)


def c5_nonlinear_keyed_flat_4d():
    pts = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    return pts


def main():
    res = {}
    C5, C7 = cycle(5), cycle(7)
    C5c, C7c = complement(C5), complement(C7)
    C7sq = strong(C7, C7)
    C5sq = strong(C5, C5)
    G27 = build_g27()

    # ---------------- exact alpha -------------------------------------------
    res["alpha"] = {}
    res["alpha"]["C5"] = {"value": alpha_exact_small(C5), "method": "exact branch&bound"}
    res["alpha"]["C7"] = {"value": alpha_exact_small(C7), "method": "exact branch&bound"}
    res["alpha"]["C5^2"] = alpha_milp(C5sq)
    res["alpha"]["C5^2"]["method"] = "exact MILP (HiGHS)"
    res["alpha"]["C7^2"] = alpha_milp(C7sq)
    res["alpha"]["C7^2"]["method"] = "exact MILP (HiGHS)"
    res["alpha"]["G27"] = alpha_milp(G27)
    res["alpha"]["G27"]["method"] = "exact MILP (HiGHS)"
    # recorded C7^3; short MILP only for information, not required
    res["alpha"]["C7^3_recorded"] = 33
    res["alpha"]["C7^3_note"] = (
        "recorded exact value alpha(C7^3)=33 (calibration suite / step-21 synthesis). "
        "A 30s HiGHS run on the 343-vertex graph reached only 31 (status time limit), "
        "so we do not claim an independent MILP certificate for this value here."
    )
    print("alpha:", {k: v.get("value", v) if isinstance(v, dict) else v for k, v in res["alpha"].items() if k in ("C5", "C7", "C5^2", "C7^2", "G27")})

    # ---------------- explicit C5^2 and C5^4 codes -------------------------
    S = [(t, (2 * t) % 5) for t in range(5)]
    ok = is_independent(C5sq, [5 * a + b for a, b in S])
    res["C5^2_code"] = {"size": len(S), "independent": bool(ok)}
    KF = c5_nonlinear_keyed_flat_4d()
    # verify zero-conflict directly via cyclic Chebyshev distance (strong product)
    def conflict(p, q):
        return all(min((p[i] - q[i]) % 5, (q[i] - p[i]) % 5) <= 1 for i in range(len(p)))

    conflicts = sum(1 for a, b in itertools.combinations(range(len(KF)), 2) if conflict(KF[a], KF[b]))
    res["C5^4_nonlinear_code"] = {
        "size": len(KF),
        "conflicts": int(conflicts),
        "independent": conflicts == 0,
        "achieves_sqrt5^4": bool(len(KF) == 25 and conflicts == 0),
    }
    print("C5^2 code ok", ok, "C5^4 code size/conflicts", len(KF), conflicts)

    # ---------------- theta SDP, two solvers --------------------------------
    res["theta"] = {}
    for name, A in [("C5", C5), ("C7", C7), ("C7bar", C7c), ("C7^2", C7sq), ("G27", G27)]:
        r1 = theta_sdp(A, "CLARABEL")
        r2 = theta_sdp(A, "SCS")
        res["theta"][name] = {"CLARABEL": r1, "SCS": r2}
    res["theta"]["closed_forms"] = {
        "theta_C5": SQRT5,
        "theta_C7": THETA_C7,
        "theta_C7bar": 7.0 / THETA_C7,
        "theta_C7^2_expected": THETA_C7**2,
        "theta_G27": 9.0,
    }
    for name in ["C5", "C7", "C7bar", "C7^2", "G27"]:
        print("theta", name, res["theta"][name]["CLARABEL"]["value"], res["theta"][name]["SCS"]["value"])
    # Haemers rank-7 witness on G27
    rank_I_minus_A = int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float)))
    res["haemers_G27"] = {
        "rank(I-A_G27)": rank_I_minus_A,
        "note": "A_G27 has spectrum 10^1,1^20,-5^6; I-A has eigenvalues -9^1,0^20,6^6, rank 7, giving H(G27)<=7<9=theta(G27).",
    }
    print("Haemers rank G27:", rank_I_minus_A)

    # ---------------- entropy of VP corners --------------------------------
    # independent sets of C7: empty, 7 singletons, 7 nonadjacent pairs, 7 max triples
    def independent_sets(A):
        n = A.shape[0]
        out = []
        for mask in range(1 << n):
            S = [i for i in range(n) if mask >> i & 1]
            if is_independent(A, S):
                out.append(S)
        return out

    def vp_atoms(A):
        n = A.shape[0]
        atoms = []
        for S in independent_sets(A):
            v = [0.0] * n
            for i in S:
                v[i] = 1.0
            atoms.append(v)
        return atoms

    res["VP_entropy"] = {}
    for label, A in [
        ("C7bar (valid: chibar_f)", C7c),
        ("C5 (valid: chibar_f)", C5),
        ("C7 (trap: chi_f)", C7),
        ("C5bar=C5", C5c),
    ]:
        atoms = vp_atoms(A)
        v, st = max_geo_mean_corner(atoms, A.shape[0])
        res["VP_entropy"][label] = {
            "num_atoms": len(atoms),
            "max_geo_mean": v,
            "value": 1.0 / v,
            "status": st,
        }
        print("VP", label, "value", 1.0 / v)
    res["VP_entropy"]["exact_uniform_checks"] = {
        "VP(C7bar) uniform point": "x_v=2/7 (all 7 maximum cliques of C7, i.e. 2-cliques? no: "
        "max independent sets of C7bar are the 7 edges (2-cliques) of C7; each vertex lies in "
        "2 of the 7 edges -> uniform coordinate 2/7), geo=2/7, value=7/2.",
        "VP(C7) uniform point": "x_v=3/7 (7 max independent triples, each vertex in 3 -> 3/7), geo=3/7, value=7/3.",
        "VP(C5) uniform point": "x_v=2/5 (5 max independent pairs, each vertex in 2 -> 2/5), geo=2/5, value=5/2.",
    }

    (OUT / "03_calibration_exact.json").write_text(json.dumps(res, indent=2))
    print("wrote", OUT / "03_calibration_exact.json")


if __name__ == "__main__":
    main()
