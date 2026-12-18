#!/usr/bin/env python3
"""
W32.3 Gate Harness for Asymptotic Upper-Bound Candidates on Theta(C_7).

Provides 12 benchmark graphs with certified independence numbers alpha(G),
enforces the W32.3 duality lock, soundness across all 12 graphs, and the
strict Theta(C_7) < vartheta(C_7) target beat.

Includes a built-in self-test validating Lovasz vartheta(G).
"""

import json
import math
import time
from typing import Callable, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np

VART_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VART_C7C = 7.0 / VART_C7
SQRT5 = math.sqrt(5.0)


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=np.int8)
    np.fill_diagonal(A, 0)
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    Ac = 1 - A
    np.fill_diagonal(Ac, 0)
    return Ac.astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    r"""Adjacency matrix of G \boxtimes H: (A + I) \otimes (B + I) - I."""
    na, nb = A.shape[0], B.shape[0]
    Ia = np.eye(na, dtype=np.int8)
    Ib = np.eye(nb, dtype=np.int8)
    P = np.kron(A + Ia, B + Ib) - np.eye(na * nb, dtype=np.int8)
    return (P > 0).astype(np.int8)


def adj_paley(p: int) -> np.ndarray:
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr:
                A[i, j] = 1
    return A


def adj_W196() -> np.ndarray:
    r"""Induced subgraph W_{(1,2,3)}({0,1,2,3}) \subset C_7^{\boxtimes 3} (196 vertices)."""
    verts = []
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                if (x0 + 2 * x1 + 3 * x2) % 7 in (0, 1, 2, 3):
                    verts.append((x0, x1, x2))
    assert len(verts) == 196
    V = np.array(verts, dtype=np.int8)
    diff = np.abs(V[:, None, :] - V[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    # Adjacent in C_7^{\boxtimes 3} iff max_i dist_i <= 1 and not equal
    adj = (np.max(dist, axis=2) <= 1).astype(np.int8)
    np.fill_diagonal(adj, 0)
    return adj


def build_benchmark_suite() -> List[Dict]:
    """Return the 12 benchmark graphs with exact certified alpha(G)."""
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    C7c = adj_complement(C7)

    suite = [
        {"name": "K_3", "adj": adj_complete(3), "alpha": 1, "power_c7": None},
        {"name": "C_4", "adj": adj_cycle(4), "alpha": 2, "power_c7": None},
        {"name": "C_5", "adj": C5, "alpha": 2, "power_c7": None},
        {"name": "C_6", "adj": adj_cycle(6), "alpha": 3, "power_c7": None},
        {"name": "C_7", "adj": C7, "alpha": 3, "power_c7": 1},
        {"name": "C_7^c", "adj": C7c, "alpha": 2, "power_c7": None},
        {"name": "C_5^2", "adj": strong_product(C5, C5), "alpha": 5, "power_c7": None},
        {"name": "C_7^2", "adj": strong_product(C7, C7), "alpha": 10, "power_c7": 2},
        {"name": "(C_7^c)^2", "adj": strong_product(C7c, C7c), "alpha": 4, "power_c7": None},
        {"name": "C_7 x C_7^c", "adj": strong_product(C7, C7c), "alpha": 7, "power_c7": None},
        {"name": "Paley(13)", "adj": adj_paley(13), "alpha": 3, "power_c7": None},
        {"name": "W_{196}", "adj": adj_W196(), "alpha": 32, "power_c7": None},
    ]
    return suite


def lovasz_vartheta(A: np.ndarray, solver: Optional[str] = None) -> float:
    """
    Compute Lovasz vartheta(G) via standard primal SDP:
      max  <J, X>
      s.t. tr(X) = 1, X_{ij} = 0 for edges (i,j) in E(G), X >= 0.
    Uses CLARABEL for n <= 60 (machine precision) and SCS for larger graphs.
    """
    n = A.shape[0]
    if solver is None:
        solver = "CLARABEL" if n <= 60 else "SCS"
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    rows, cols = np.where(np.triu(A, k=1) == 1)
    if len(rows) > 0:
        constraints.append(X[rows, cols] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    if solver == "CLARABEL":
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    else:
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"SDP failed with status {prob.status}")
    return float(prob.value)


def evaluate_candidate(
    name: str,
    phi_fn: Callable[[np.ndarray, str], float],
    suite: Optional[List[Dict]] = None,
    include_w196: bool = True,
    tol: float = 1e-5,
    beat_tol: float = 1e-4,
) -> Dict:
    """
    Run the full W32.3 torture-test gate on a candidate upper-bound functional Phi(G).
    phi_fn(adj_matrix, graph_name) -> float.
    """
    if suite is None:
        suite = build_benchmark_suite()

    results = {}
    soundness_ok = True
    soundness_failures = []

    t0 = time.time()
    for item in suite:
        gname = item["name"]
        if not include_w196 and gname == "W_{196}":
            continue
        A = item["adj"]
        alpha = item["alpha"]
        tg0 = time.time()
        val = float(phi_fn(A, gname))
        dt = time.time() - tg0
        ok = val >= alpha - tol
        if not ok:
            soundness_ok = False
            soundness_failures.append({"graph": gname, "phi": val, "alpha": alpha})
        results[gname] = {
            "n": int(A.shape[0]),
            "alpha": alpha,
            "phi": val,
            "sound": ok,
            "time_s": round(dt, 4),
        }

    # W32.3 Duality Lock checks
    phi_c5 = results["C_5"]["phi"]
    phi_c7 = results["C_7"]["phi"]
    phi_c7c = results["C_7^c"]["phi"]
    phi_c7_c7c = results["C_7 x C_7^c"]["phi"]
    phi_c7_2 = results["C_7^2"]["phi"]

    w323_c5_ok = abs(phi_c5 - SQRT5) <= tol
    w323_c7c_ok = (phi_c7c > VART_C7C + 1e-9) and (phi_c7c <= SQRT5 + tol)
    w323_prod_ok = phi_c7_c7c >= 7.0 - tol
    w323_lock_ok = w323_c5_ok and w323_c7c_ok and w323_prod_ok

    # Target beat check
    c7_d1_beat = phi_c7 < VART_C7 - beat_tol
    c7_d2_root = math.sqrt(max(phi_c7_2, 0.0))
    c7_d2_beat = (c7_d2_root < VART_C7 - beat_tol) and (c7_d2_root <= phi_c7 + 1e-4)
    target_beat_ok = c7_d1_beat or c7_d2_beat

    # Submultiplicativity diagnostics
    submult_checks = {
        "C_5^2 <= C_5^2_prod": results["C_5^2"]["phi"] <= phi_c5 ** 2 + tol,
        "C_7^2 <= C_7^2_prod": phi_c7_2 <= phi_c7 ** 2 + tol,
        "(C_7^c)^2 <= (C_7^c)^2_prod": results["(C_7^c)^2"]["phi"] <= phi_c7c ** 2 + tol,
        "C_7 x C_7^c <= C_7 * C_7^c": phi_c7_c7c <= phi_c7 * phi_c7c + tol,
    }

    report = {
        "candidate": name,
        "total_time_s": round(time.time() - t0, 3),
        "graphs": results,
        "gates": {
            "soundness_all_12": soundness_ok,
            "soundness_failures": soundness_failures,
            "w323_c5_eq_sqrt5": w323_c5_ok,
            "w323_c7c_in_open_interval": w323_c7c_ok,
            "w323_c7_x_c7c_ge_7": w323_prod_ok,
            "w323_lock_pass": w323_lock_ok,
            "c7_d1_val": phi_c7,
            "c7_d2_root": c7_d2_root,
            "target_beat_pass": target_beat_ok,
            "overall_breakthrough": soundness_ok and w323_lock_ok and target_beat_ok,
        },
        "submultiplicativity": submult_checks,
        "reference": {
            "vartheta_C7": VART_C7,
            "vartheta_C7c": VART_C7C,
            "sqrt5": SQRT5,
        },
    }
    return report


def print_report(report: Dict) -> None:
    print(f"=== W32.3 Gate Harness Report: {report['candidate']} ===")
    print(f"{'Graph':<14} {'n':>4} {'alpha':>5} {'Phi(G)':>14} {'Sound':>6} {'Time(s)':>8}")
    for gname, d in report["graphs"].items():
        print(
            f"{gname:<14} {d['n']:>4} {d['alpha']:>5} {d['phi']:>14.8f} "
            f"{str(d['sound']):>6} {d['time_s']:>8.3f}"
        )
    g = report["gates"]
    print("\nGate Summary:")
    print(f"  Soundness (all graphs):   {g['soundness_all_12']}")
    print(f"  W32.3 C_5 == sqrt(5):     {g['w323_c5_eq_sqrt5']}  (val={report['graphs']['C_5']['phi']:.8f})")
    print(f"  W32.3 C_7^c in (2.1099, sqrt(5)]: {g['w323_c7c_in_open_interval']}  (val={report['graphs']['C_7^c']['phi']:.8f})")
    print(f"  W32.3 C_7 x C_7^c >= 7:   {g['w323_c7_x_c7c_ge_7']}  (val={report['graphs']['C_7 x C_7^c']['phi']:.8f})")
    print(f"  Target Beat (< vartheta): {g['target_beat_pass']}  (d=1: {g['c7_d1_val']:.8f}, d=2^1/2: {g['c7_d2_root']:.8f}, vartheta={VART_C7:.8f})")
    print(f"  OVERALL BREAKTHROUGH:     {g['overall_breakthrough']}")


def self_test_lovasz() -> Dict:
    report = evaluate_candidate("Lovasz_vartheta", lambda A, _: lovasz_vartheta(A))
    print_report(report)
    # Assertions for Lovasz vartheta self-test
    assert report["gates"]["soundness_all_12"], "Lovasz vartheta must be sound on all 12 graphs!"
    assert report["gates"]["w323_c5_eq_sqrt5"], "vartheta(C_5) must equal sqrt(5)"
    assert abs(report["graphs"]["C_7"]["phi"] - VART_C7) < 1e-6
    assert abs(report["graphs"]["C_7^c"]["phi"] - VART_C7C) < 1e-6
    assert report["gates"]["w323_c7_x_c7c_ge_7"]
    assert not report["gates"]["target_beat_pass"], "Lovasz vartheta cannot beat itself!"
    assert not report["gates"]["w323_c7c_in_open_interval"], "Lovasz vartheta hits lower endpoint 2.109916264"
    print("\n[PASS] Lovasz vartheta self-test verified all 12 benchmark graphs and W32.3 gate logic.")
    return report


if __name__ == "__main__":
    self_test_lovasz()
