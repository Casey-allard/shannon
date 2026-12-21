#!/usr/bin/env python3
"""qd-p4-w08: spectral-point axiom calibration + finite-family screening on C7.

Runs with: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_axiom_calibration.py
Outputs: outputs/axiom_calibration.json (also prints a compact summary).

Everything here is numerical (CLARABEL SDP for Lovasz theta, HiGHS LP for the
fractional clique cover / fractional stable set).  No claim is float-only
theoretical: exact/known values are cross-checked against the SDP/LP numbers.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

THETA_LO = 3.2588407547461085
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
SQRT5 = math.sqrt(5.0)

# ---------------------------------------------------------------- graph defs

def cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def path(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def empty(q: int) -> np.ndarray:
    return np.zeros((q, q), dtype=np.int8)


def complete(q: int) -> np.ndarray:
    A = np.ones((q, q), dtype=np.int8) - np.eye(q, dtype=np.int8)
    return A.astype(np.int8)


def build_g27() -> np.ndarray:
    """Haemers G27 = SRG(27,10,1,5) (complement of Schlafli), from 27 lines."""
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    assert len(verts) == 27

    def inter(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if tu == "a" and tv == "b":
            return u[1] != v[1]
        if tu == "b" and tv == "a":
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    nonadj = (A == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[nonadj] == 5)
    return A


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


# ---------------------------------------------------------------- theta SDP

def vartheta(A: np.ndarray) -> tuple[float, str]:
    """Lovasz theta (independence convention): max sum X, X>=0, tr=1, X_ij=0 on edges."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges):
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    return float(prob.value), str(prob.status)


# ------------------------------------------------------- fractional clique cover LP

def _bron_kerbosch(A: np.ndarray):
    n = A.shape[0]
    nbr = [set(np.flatnonzero(A[i]).tolist()) for i in range(n)]
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        # pivot
        u = max(P | X, key=lambda z: len(P & nbr[z])) if (P | X) else None
        for v in list(P - (nbr[u] if u is not None else set())):
            bk(R | {v}, P & nbr[v], X & nbr[v])
            P = P - {v}
            X = X | {v}

    bk(set(), set(range(n)), set())
    return out


def frac_clique_cover(A: np.ndarray) -> tuple[float, str, int]:
    """min sum_C w_C s.t. sum_{C ni v} w_C >= 1; equals fractional stable set dual.

    On vertex-transitive graphs equals n/omega(G); used as a numerical cross-check.
    """
    n = A.shape[0]
    cliques = _bron_kerbosch(A)
    # keep maximal cliques only
    clq_sets = [set(c) for c in cliques]
    maximal = []
    for i, c in enumerate(clq_sets):
        if not any(i != j and c < d for j, d in enumerate(clq_sets)):
            maximal.append(sorted(c))
    k = len(maximal)
    M = np.zeros((n, k))
    for j, c in enumerate(maximal):
        M[c, j] = 1.0
    res = linprog(c=np.ones(k), A_ub=-M, b_ub=-np.ones(n),
                  bounds=(0, None), method="highs")
    return float(res.fun), str(res.message), k


# ---------------------------------------------------------------- co-hom maps

def is_coh(fmap, A_low, A_high) -> bool:
    """Check fmap: V(low)->V(high) is a co-homomorphism: hom of complements.

    Edge of complement(low) = distinct non-edge of low must map to edge of
    complement(high) = distinct non-edge of high.
    """
    n = A_low.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            if A_low[i, j] == 0:  # non-edge of low (incl. nonadjacent distinct)
                a, b = fmap[i], fmap[j]
                if a == b:
                    return False
                if A_high[a, b] == 1:
                    return False
    return True


def main() -> int:
    t0 = time.time()
    A5, A7 = cycle(5), cycle(7)
    A7c = complement(A7)
    P3, P6 = path(3), path(6)
    K2, K2b, K3b, K4b = complete(2), empty(2), empty(3), empty(4)
    G27 = build_g27()
    graphs = {
        "K2": K2, "Kbar_2": K2b, "Kbar_3": K3b, "Kbar_4": K4b,
        "P3": P3, "P6": P6, "C5": A5, "C7": A7, "Cbar7": A7c,
        "G27": G27, "C5_sq": strong(A5, A5), "C7_sq": strong(A7, A7),
        "C7_x_Cbar7": strong(A7, A7c), "P3_sq": strong(P3, P3),
        "P3_x_C5": strong(P3, A5),
    }
    theta = {}
    theta_status = {}
    for name, A in graphs.items():
        v, st = vartheta(A)
        theta[name] = v
        theta_status[name] = st
        print(f"theta({name:10s}, n={A.shape[0]:2d}) = {v:.12f}  [{st}]")

    # exact/known reference values
    known_theta = {
        "K2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "P6": 3.0, "C5": SQRT5, "C7": THETA_C7,
        "Cbar7": THETA_C7C, "G27": 9.0, "C5_sq": 5.0,
        "C7_sq": THETA_C7 ** 2, "C7_x_Cbar7": 7.0,
        "P3_sq": 4.0, "P3_x_C5": 2.0 * SQRT5,
    }
    theta_err = {k: abs(theta[k] - known_theta[k]) for k in graphs}

    chi = {}
    chi_nclq = {}
    chi_status = {}
    for name in ["Kbar_2", "Kbar_3", "Kbar_4", "K2", "P3", "P6", "C5", "C7",
                 "Cbar7", "G27", "C5_sq", "C7_sq", "C7_x_Cbar7", "P3_sq"]:
        v, st, k = frac_clique_cover(graphs[name])
        chi[name] = v
        chi_status[name] = st
        chi_nclq[name] = k
        print(f"chi_bar_f({name:10s}) = {v:.12f} ({k} max cliques) [{st}]")

    # candidate families built from theta (theta) and chi_bar_f (chi)
    # only defined where both were computed
    cand_names = {
        "geom_t0.25": lambda t, c: t ** 0.75 * c ** 0.25,
        "geom_t0.50": lambda t, c: t ** 0.50 * c ** 0.50,
        "geom_t0.75": lambda t, c: t ** 0.25 * c ** 0.75,
    }
    arith = {
        "arith_t0.25": lambda t, c: 0.75 * t + 0.25 * c,
        "arith_t0.50": lambda t, c: 0.50 * t + 0.50 * c,
        "arith_t0.75": lambda t, c: 0.25 * t + 0.75 * c,
    }
    power = {
        "pow2_t0.50": lambda t, c: math.sqrt(0.5 * t * t + 0.5 * c * c),
        "pow0.5_t0.50": lambda t, c: (0.5 * math.sqrt(t) + 0.5 * math.sqrt(c)) ** 2,
    }
    both = sorted(set(chi) & set(theta))
    candidates = {}
    for fam, fn in [("geom", cand_names), ("arith", arith), ("power", power)]:
        for cname, f in cand_names.items() if fam == "geom" else (arith.items() if fam == "arith" else power.items()):
            vals = {g: float(f(theta[g], chi[g])) for g in both}
            candidates[cname] = vals

    products = [
        ("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"), ("P3_sq", "P3", "P3"),
        ("P3_x_C5", "P3", "C5"),
    ]
    def find_coh(A_low, A_high):
        n, m = A_low.shape[0], A_high.shape[0]
        f = [-1] * n
        # symmetry breaking: first vertex -> 0 not valid if H has no automorphism?
        # small exhaustive backtracking with full range; n <= 7, m <= 7
        def bt(i):
            if i == n:
                return True
            for v in range(m):
                good = True
                for j in range(i):
                    if A_low[i, j] == 0:  # nonedge of low -> must be nonedge of high, distinct
                        if f[j] == v or A_high[f[j], v] == 1:
                            good = False
                            break
                if good:
                    f[i] = v
                    if bt(i + 1):
                        return True
                    f[i] = -1
            return False

        return list(f) if bt(0) else None

    cohom = [
        ("P3", "Kbar_2", [0, 0, 1]),
        ("C4", "Kbar_2", [0, 0, 1, 1]),
        ("P6", "Kbar_3", [0, 0, 1, 1, 2, 2]),
        ("P6", "C7", [0, 0, 2, 2, 4, 4]),
        ("Cbar7", "C5", None),
        ("C5", "C7", None),
    ]
    graphs["C4"] = cycle(4)
    cohom_verified = {}
    for lo, hi, fm in cohom:
        if fm is None:
            fm = find_coh(graphs[lo], graphs[hi])
            assert fm is not None, (lo, hi)
            cohom = [(a, b, (fm if (a, b) == (lo, hi) else m)) for a, b, m in cohom]
        ok = is_coh(fm, graphs[lo], graphs[hi])
        cohom_verified[f"{lo}_le_{hi}"] = {"map": fm, "verified": bool(ok)}
        assert ok, (lo, hi, fm)

    additivity_tests = [
        ("C5", "C5", 2 * theta["C5"]),
        ("P3", "P3", 2 * theta["P3"]),
        ("Kbar_2", "Kbar_2", 4.0),
    ]

    def axiom_report(vals, has_Kbar4=True):
        rep = {"normalization": {}, "multiplicativity": {}, "cohom_monotone": {},
               "additivity": {}, "notes": []}
        for m, key in [(2, "Kbar_2"), (3, "Kbar_3")]:
            if key in vals:
                rep["normalization"][key] = {"value": vals[key], "required": float(m),
                                             "ok": abs(vals[key] - m) < 1e-6}
        if has_Kbar4 and "Kbar_4" in vals:
            rep["normalization"]["Kbar_4"] = {"value": vals["Kbar_4"], "required": 4.0,
                                              "ok": abs(vals["Kbar_4"] - 4.0) < 1e-6}
        for lhs, a, b in products:
            if lhs in vals and a in vals and b in vals:
                rhs = vals[a] * vals[b]
                rep["multiplicativity"][lhs] = {
                    "lhs": vals[lhs], "rhs": rhs,
                    "excess": vals[lhs] - rhs,
                    "ok": abs(vals[lhs] - rhs) < 1e-6 * max(1.0, abs(rhs)),
                }
        for lo, hi, _ in cohom:
            if lo in vals and hi in vals:
                rep["cohom_monotone"][f"{lo}_le_{hi}"] = {
                    "lo": vals[lo], "hi": vals[hi],
                    "ok": vals[lo] <= vals[hi] + 1e-6 * max(1.0, abs(vals[hi])),
                }
        for a, b, rhs in additivity_tests:
            if a in vals and b in vals:
                lhs = vals[a] + vals[b]
                # phi(G disjoint-union H) is not in our graph list except via
                # theta's additivity; test directly through known values below.
                rep["additivity"][f"{a}+{b}"] = {"candidate_rhs": rhs}
        return rep

    # Direct additivity test of candidate formulas on G = C5+C5 (2 copies):
    # theta(C5+C5)=2 sqrt5, chi_bar_f(C5+C5)=5 (multiplicative? additive: 2*2.5).
    # For each formula f(theta, chi) the candidate value on the disjoint union
    # is f(2 theta(C5), 2 chi(C5)); additivity requires this equal 2 f(theta,chi).
    additivity_candidates = {}
    for cname, f in list(cand_names.items()) + list(arith.items()) + list(power.items()):
        same_lhs = float(f(2 * theta["C5"], 2 * chi["C5"]))
        same_rhs = 2.0 * float(f(theta["C5"], chi["C5"]))
        # mixed test: G = C5 disjoint-union C7.  Both theta and chi_bar_f are
        # additive: theta = theta5+theta7, chi = 2.5+3.5 = 6.
        mixed_lhs = float(f(theta["C5"] + theta["C7"], chi["C5"] + chi["C7"]))
        mixed_rhs = float(f(theta["C5"], chi["C5"])) + float(f(theta["C7"], chi["C7"]))
        additivity_candidates[cname] = {
            "phi(C5+C5)": same_lhs, "2*phi(C5)": same_rhs,
            "same_graph_ok": abs(same_lhs - same_rhs) < 1e-8,
            "phi(C5+C7)": mixed_lhs, "phi(C5)+phi(C7)": mixed_rhs,
            "ok": abs(mixed_lhs - mixed_rhs) < 1e-8,
            "violation": mixed_lhs - mixed_rhs,
        }

    all_points = {}
    for g in both:
        all_points[g] = {"theta": theta[g], "chi_bar_f": chi[g]}

    results = {
        "script": "run_axiom_calibration.py",
        "constants": {"Theta_lo": THETA_LO, "vartheta_C7": THETA_C7,
                      "vartheta_C7bar": THETA_C7C, "sqrt5": SQRT5},
        "graphs": {"n": {k: int(v.shape[0]) for k, v in graphs.items()},
                   "edges": {k: int(v.sum() // 2) for k, v in graphs.items()}},
        "theta_values": theta,
        "theta_solver_status": theta_status,
        "theta_reference_abs_error": theta_err,
        "theta_max_abs_error": max(theta_err.values()),
        "chi_bar_f_values": chi,
        "chi_bar_f_max_cliques": chi_nclq,
        "chi_bar_f_status": chi_status,
        "candidate_values": candidates,
        "candidate_additivity_on_C5_plus_C5": additivity_candidates,
        "axioms": {
            "theta": axiom_report(theta),
            "chi_bar_f": axiom_report(chi, has_Kbar4=False),
            **{cname: axiom_report(vals) for cname, vals in candidates.items()},
        },
        "cohom_maps_verified": cohom_verified,
        "theta_C7_over_vartheta": theta["C7"] / THETA_C7,
        "elapsed_s": time.time() - t0,
    }
    (OUT / "axiom_calibration.json").write_text(json.dumps(results, indent=2))

    print("\n=== SUMMARY ===")
    print("max |theta_est - known| =", results["theta_max_abs_error"])
    for cname in list(cand_names) + list(arith) + list(power):
        ax = results["axioms"][cname]
        mult_ok = all(v["ok"] for v in ax["multiplicativity"].values())
        add_ok = additivity_candidates[cname]["ok"]
        mono_ok = all(v["ok"] for v in ax["cohom_monotone"].values())
        norm_ok = all(v["ok"] for v in ax["normalization"].values())
        print(f"{cname:14s} C7={results['candidate_values'][cname]['C7']:.6f} "
              f"mult={mult_ok} add={add_ok} mono={mono_ok} norm={norm_ok} "
              f"add_viol={additivity_candidates[cname]['violation']:+.4g}")
    # theta and chi
    ax = results["axioms"]["theta"]
    print("theta axioms:",
          "norm", all(v["ok"] for v in ax["normalization"].values()),
          "mult", all(v["ok"] for v in ax["multiplicativity"].values()),
          "mono", all(v["ok"] for v in ax["cohom_monotone"].values()))
    ax = results["axioms"]["chi_bar_f"]
    print("chi_bar_f axioms:",
          "norm", all(v["ok"] for v in ax["normalization"].values()),
          "mult", all(v["ok"] for v in ax["multiplicativity"].values()),
          "mono", all(v["ok"] for v in ax["cohom_monotone"].values()))
    print("elapsed_s =", results["elapsed_s"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
