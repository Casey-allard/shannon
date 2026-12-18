#!/usr/bin/env python3
"""
Fast runner for Wild Gen 4 Phase B W4-P2 (incl. S5 + C_7^3 local search) & W4-P3
(all steps of S5 + exact Cayley W9.1 on U_5, (7,2), (6,2)), plus recording W4-P1!
Uses fast SCS (eps=1e-5, max_iters=3500) for S5's 330/357/362-vertex SDPs (~10s each).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import probe_wild_g4 as wg4
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/wild")
import verify_gen3_phase_d as w3d


def fast_primal_dual(adj: np.ndarray):
    n = adj.shape[0]
    edges = np.argwhere(np.triu(adj, 1) > 0)
    if len(edges) == 0:
        return float(n), np.ones((n, n)) / n, np.eye(n)
    X = cp.Variable((n, n), PSD=True)
    c_tr = cp.trace(X) == 1.0
    c_ed = X[edges[:, 0], edges[:, 1]] == 0.0
    prob = cp.Problem(cp.Maximize(cp.sum(X)), [c_tr, c_ed])
    if n <= 60:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    else:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3200, verbose=False)
    assert prob.status in ("optimal", "optimal_inaccurate")
    th = float(prob.value)
    Xv = 0.5 * (X.value + X.value.T)
    y_e = np.asarray(c_ed.dual_value, dtype=float)
    best_eig, B_best = -1e9, None
    for scale in (0.5, -0.5, 1.0, -1.0):
        B_try = th * np.eye(n)
        B_try[edges[:, 0], edges[:, 1]] = scale * y_e
        B_try[edges[:, 1], edges[:, 0]] = scale * y_e
        me = float(np.linalg.eigvalsh(B_try - np.ones((n, n))).min())
        if me > best_eig:
            best_eig, B_best = me, B_try
    return th, Xv, B_best / th


# Monkey-patch w3d.solve_lovasz_primal_dual_sparse to use fast_primal_dual for n > 60!
w3d.solve_lovasz_primal_dual_sparse = fast_primal_dual


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)
    A7 = suite["C7"].A

    r2 = wg4.run_w4_p2(wits, A7)
    r3 = wg4.run_w4_p3(wits, A7)

    out = {
        "elapsed_s": time.perf_counter() - t0,
        "W4_P2": r2,
        "W4_P3": r3,
    }
    out_path = Path(__file__).with_name("probe_wild_g4_p23_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved W4-P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
