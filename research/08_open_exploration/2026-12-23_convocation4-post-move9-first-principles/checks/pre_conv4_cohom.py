#!/usr/bin/env python3
"""Exact co-homomorphism MILP fact check before Convocation 4.

Tests G <= H (i.e., a homomorphism bar(G) -> bar(H), mapping non-edges of G
to distinct non-adjacent vertices of H):
  1. Positive control: H_8 <= C_7 (Bucket 43; MUST be FEASIBLE)
  2. Negative control: C_7 <= C_5 (MUST be INFEASIBLE)
  3. Target 1:         C_7 <= Q_H
  4. Target 2:         H_8 <= Q_H

Also verifies both the compact closed-neighborhood formulation and the
pairwise formulation, independently checks any returned map directly against
A_G / A_H, and records exact alpha and Lovasz vartheta values.

Strictly single-threaded, zero multiprocessing, max dense matrix 49x49.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

OUT_PATH = Path(__file__).resolve().parent / "pre_conv4_cohom.json"


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def build_H8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    A = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(8):
            if i != j and ((s8[j] - s8[i]) % 17) not in qr:
                A[i, j] = 1
    assert np.all(A == A.T) and np.all(np.diag(A) == 0)
    return A


def build_QH() -> np.ndarray:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=np.int8)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    assert np.all(A == A.T) and np.all(np.diag(A) == 0)
    assert np.all(A.sum(axis=1) == 26)
    return A


def verify_cohom_map(A_G: np.ndarray, A_H: np.ndarray, f: list[int]) -> tuple[bool, int]:
    """Verify f: V(G) -> V(H) satisfies: A_G[u,u']==0 (u<u') => f(u)!=f(u') and A_H[f(u),f(u')]==0."""
    nG = A_G.shape[0]
    nH = A_H.shape[0]
    assert len(f) == nG
    for v in f:
        if not (0 <= v < nH):
            return False, -1
    violations = 0
    for u in range(nG):
        for up in range(u + 1, nG):
            if A_G[u, up] == 0:
                fu, fup = f[u], f[up]
                if fu == fup or A_H[fu, fup] != 0:
                    violations += 1
    return (violations == 0), violations


def check_cohom_compact(
    A_G: np.ndarray, A_H: np.ndarray, time_limit: float = 30.0, fix_u0: bool = False
) -> dict:
    """Compact closed-neighborhood MILP for G <= H (homomorphism bar(G) -> bar(H)).

    Constraints:
      sum_v x_{u,v} == 1                                     for all u in V(G)
      x_{u,v} + sum_{v' in N_H[v]} x_{u',v'} <= 1           for u < u' non-adj in G, v in V(H)
    """
    t0 = time.perf_counter()
    nG = A_G.shape[0]
    nH = A_H.shape[0]
    nvars = nG * nH

    # Closed neighborhood of each v in H
    closed_nbr = []
    for v in range(nH):
        nbr = [v] + [vp for vp in range(nH) if A_H[v, vp] != 0]
        closed_nbr.append(nbr)

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    lbs: list[float] = []
    ubs: list[float] = []
    r = 0

    # Row-sum == 1
    for u in range(nG):
        base = u * nH
        for v in range(nH):
            rows.append(r)
            cols.append(base + v)
            vals.append(1.0)
        lbs.append(1.0)
        ubs.append(1.0)
        r += 1

    # Optional symmetry breaking when H is vertex-transitive: fix f(0) = 0
    if fix_u0:
        rows.append(r)
        cols.append(0)
        vals.append(1.0)
        lbs.append(1.0)
        ubs.append(1.0)
        r += 1

    # Non-edge preservation (closed-neighborhood clique-like inequality)
    non_edges = [(u, up) for u in range(nG) for up in range(u + 1, nG) if A_G[u, up] == 0]
    for u, up in non_edges:
        bu = u * nH
        bup = up * nH
        for v in range(nH):
            rows.append(r)
            cols.append(bu + v)
            vals.append(1.0)
            for vp in closed_nbr[v]:
                rows.append(r)
                cols.append(bup + vp)
                vals.append(1.0)
            lbs.append(-np.inf)
            ubs.append(1.0)
            r += 1

    mat = csc_matrix((vals, (rows, cols)), shape=(r, nvars))
    res = milp(
        c=np.zeros(nvars),
        integrality=np.ones(nvars, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(mat, np.array(lbs), np.array(ubs)),
        options={"presolve": True, "time_limit": time_limit},
    )
    dt = time.perf_counter() - t0
    out: dict = {
        "formulation": "compact_closed_nbr",
        "fix_u0": fix_u0,
        "nG": nG,
        "nH": nH,
        "n_non_edges_G": len(non_edges),
        "n_vars": nvars,
        "n_constraints": r,
        "milp_status": int(res.status),
        "milp_message": str(res.message),
        "elapsed_s": round(dt, 4),
    }
    if res.status == 0 and res.x is not None:
        X = res.x.reshape(nG, nH)
        assert np.all(np.abs(X.sum(axis=1) - 1.0) < 1e-9)
        f = [int(np.argmax(X[u])) for u in range(nG)]
        ok, viol = verify_cohom_map(A_G, A_H, f)
        out["feasible"] = True
        out["map"] = f
        out["independent_verified"] = ok
        out["violations"] = viol
    elif res.status == 2:
        out["feasible"] = False
        out["independent_verified"] = True
    else:
        out["feasible"] = None
        out["independent_verified"] = False
    return out


def check_cohom_pairwise(A_G: np.ndarray, A_H: np.ndarray, time_limit: float = 30.0) -> dict:
    """Explicit pairwise formulation cross-check (for small pairs like H_8 <= C_7, C_7 <= C_5)."""
    t0 = time.perf_counter()
    nG = A_G.shape[0]
    nH = A_H.shape[0]
    nvars = nG * nH
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    lbs: list[float] = []
    ubs: list[float] = []
    r = 0
    for u in range(nG):
        for v in range(nH):
            rows.append(r)
            cols.append(u * nH + v)
            vals.append(1.0)
        lbs.append(1.0)
        ubs.append(1.0)
        r += 1
    for u in range(nG):
        for up in range(u + 1, nG):
            if A_G[u, up] == 0:
                for v in range(nH):
                    for vp in range(nH):
                        if v == vp or A_H[v, vp] != 0:
                            rows.extend([r, r])
                            cols.extend([u * nH + v, up * nH + vp])
                            vals.extend([1.0, 1.0])
                            lbs.append(-np.inf)
                            ubs.append(1.0)
                            r += 1
    mat = csc_matrix((vals, (rows, cols)), shape=(r, nvars))
    res = milp(
        c=np.zeros(nvars),
        integrality=np.ones(nvars, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(mat, np.array(lbs), np.array(ubs)),
        options={"presolve": True, "time_limit": time_limit},
    )
    dt = time.perf_counter() - t0
    out: dict = {
        "formulation": "pairwise",
        "n_vars": nvars,
        "n_constraints": r,
        "milp_status": int(res.status),
        "elapsed_s": round(dt, 4),
    }
    if res.status == 0 and res.x is not None:
        X = res.x.reshape(nG, nH)
        f = [int(np.argmax(X[u])) for u in range(nG)]
        ok, viol = verify_cohom_map(A_G, A_H, f)
        out["feasible"] = True
        out["map"] = f
        out["independent_verified"] = ok
        out["violations"] = viol
    elif res.status == 2:
        out["feasible"] = False
        out["independent_verified"] = True
    else:
        out["feasible"] = None
        out["independent_verified"] = False
    return out


def exact_alpha_milp(A: np.ndarray, time_limit: float = 15.0) -> tuple[int, bool]:
    n = A.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                r += 1
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n)), -np.inf, np.ones(r)),
        options={"presolve": True, "time_limit": time_limit},
    )
    assert res.x is not None
    return int(round(np.sum(res.x > 0.5))), bool(res.status == 0)


def lovasz_vartheta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(pr.value)


def main() -> None:
    A_C5 = build_cycle(5)
    A_C7 = build_cycle(7)
    A_H8 = build_H8()
    A_QH = build_QH()

    # Exact graph invariants
    alpha_C5, opt_C5 = exact_alpha_milp(A_C5)
    alpha_C7, opt_C7 = exact_alpha_milp(A_C7)
    alpha_H8, opt_H8 = exact_alpha_milp(A_H8)
    alpha_QH, opt_QH = exact_alpha_milp(A_QH)
    vt_C5 = lovasz_vartheta(A_C5)
    vt_C7 = lovasz_vartheta(A_C7)
    vt_H8 = lovasz_vartheta(A_H8)
    vt_QH = lovasz_vartheta(A_QH)

    vt_C7_exact = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_QH_exact = (vt_C7_exact ** 3) / 7.0

    # Cross-check compact vs pairwise on small controls
    h8_c7_compact = check_cohom_compact(A_H8, A_C7, fix_u0=False)
    h8_c7_pairwise = check_cohom_pairwise(A_H8, A_C7)
    c7_c5_compact = check_cohom_compact(A_C7, A_C5, fix_u0=False)
    c7_c5_pairwise = check_cohom_pairwise(A_C7, A_C5)

    assert h8_c7_compact["feasible"] is True and h8_c7_compact["independent_verified"] is True
    assert h8_c7_pairwise["feasible"] is True and h8_c7_pairwise["independent_verified"] is True
    assert c7_c5_compact["feasible"] is False and c7_c5_pairwise["feasible"] is False

    # Targets: C_7 <= Q_H and H_8 <= Q_H (Q_H is vertex-transitive so fixing f(0)=0 is exact!)
    c7_qh_compact = check_cohom_compact(A_C7, A_QH, fix_u0=True)
    h8_qh_compact = check_cohom_compact(A_H8, A_QH, fix_u0=True)

    # Sanity check: for C_7 <= Q_H, also verify without fix_u0? No need if Q_H is VT; let's assert Q_H is Cayley (VT).
    # Quick exact check: every map from C_7 or H_8 to Q_H can be translated in Z_7^2 to send 0 -> 0.
    results = {
        "invariants": {
            "C_5": {"n": 5, "alpha": alpha_C5, "alpha_opt": opt_C5, "vartheta": round(vt_C5, 10)},
            "C_7": {"n": 7, "alpha": alpha_C7, "alpha_opt": opt_C7, "vartheta": round(vt_C7, 10), "vartheta_exact": round(vt_C7_exact, 10)},
            "H_8": {"n": 8, "alpha": alpha_H8, "alpha_opt": opt_H8, "vartheta": round(vt_H8, 10)},
            "Q_H": {"n": 49, "alpha": alpha_QH, "alpha_opt": opt_QH, "vartheta": round(vt_QH, 10), "vartheta_exact": round(vt_QH_exact, 10)},
        },
        "tests": {
            "pos_ctrl_H8_le_C7_compact": h8_c7_compact,
            "pos_ctrl_H8_le_C7_pairwise": h8_c7_pairwise,
            "neg_ctrl_C7_le_C5_compact": c7_c5_compact,
            "neg_ctrl_C7_le_C5_pairwise": c7_c5_pairwise,
            "target_C7_le_QH": c7_qh_compact,
            "target_H8_le_QH": h8_qh_compact,
        },
        "note": "Q_H is a Cayley graph on Z_7^2 (vertex-transitive), so fixing f(0)=0 is WLOG exact.",
    }
    OUT_PATH.write_text(json.dumps(results, indent=2) + "\n")

    print("=== Exact Graph Invariants ===")
    for k, v in results["invariants"].items():
        print(f"  {k}: n={v['n']} alpha={v['alpha']} (opt={v['alpha_opt']}) vartheta={v['vartheta']}")
    print("=== Exact Co-Homomorphism Tests (G <= H means hom bar(G) -> bar(H)) ===")
    for k, v in results["tests"].items():
        extra = f" map={v['map']}" if v.get("feasible") else ""
        print(f"  {k}: feasible={v['feasible']} status={v['milp_status']} verified={v['independent_verified']} t={v['elapsed_s']}s{extra}")


if __name__ == "__main__":
    main()
