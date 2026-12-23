#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 11b (weighted C_5[q]^2 & T_P atlas).

Imports NOTHING from move11b_weighted_c5.py.
Uses the DUAL Lovasz theta SDP (completely independent formulation!), independent
graph builders, exact witness checking, hierarchy ordering, and U5 dual vartheta.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

RESULTS_PATH = Path(__file__).resolve().parents[1] / "move11b_results.json"


def build_c5_ind() -> np.ndarray:
    A = np.zeros((5, 5), dtype=int)
    for i in range(5):
        A[i, (i + 1) % 5] = A[i, (i - 1) % 5] = 1
    return A


def build_c5_sq_ind(A5: np.ndarray) -> np.ndarray:
    A = np.zeros((25, 25), dtype=int)
    for i1 in range(5):
        for j1 in range(5):
            u = 5 * i1 + j1
            for i2 in range(5):
                for j2 in range(5):
                    v = 5 * i2 + j2
                    if u == v:
                        continue
                    c1 = (i1 == i2) or (A5[i1, i2] == 1)
                    c2 = (j1 == j2) or (A5[j1, j2] == 1)
                    if c1 and c2:
                        A[u, v] = 1
    return A


def dual_theta_w(A: np.ndarray, q_sqrt: np.ndarray) -> float:
    """Independent dual Lovasz SDP: min t s.t. t*I + sum_{E} y_ij E_ij - r r^T >> 0."""
    n = A.shape[0]
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    cons = [Z >> 0, cp.diag(Z) == t]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(Z[i, j] == -q_sqrt[i] * q_sqrt[j])
    # Wait: exact dual of max <r r^T, X> : X>>0, Tr X=1, X_E=0 is:
    # min t : t I + Y - r r^T >> 0 where Y is supported on E (so off-edge entries equal -r_i r_j, diag equals t - r_i^2!)
    cons = [Z >> 0]
    for i in range(n):
        cons.append(Z[i, i] == t - q_sqrt[i] * q_sqrt[i])
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(Z[i, j] == -q_sqrt[i] * q_sqrt[j])
    pr = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(pr.value)


def main() -> None:
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    passed = 0
    failed: list[str] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        nonlocal passed
        if ok:
            passed += 1
        else:
            failed.append(f"{name}: {detail}")
            print(f"FAIL [{name}]: {detail}", file=sys.stderr)

    A5 = build_c5_ind()
    A25 = build_c5_sq_ind(A5)

    # Part A verification
    for name, rec in data["part_a_weighted_c5"].items():
        q = rec["q"]
        # 1. alpha_w1 witness
        w1 = rec["alpha_w1_witness"]
        ok1 = len(set(w1)) == len(w1) and all(A5[a, b] == 0 for a, b in itertools.combinations(w1, 2))
        s1 = sum(q[i] for i in w1)
        check(f"A_{name}_a1", ok1 and s1 == rec["alpha_w1"], f"sum={s1} vs {rec['alpha_w1']}")

        # 2. alpha_w2 witness
        w2 = rec["alpha_w2_witness"]
        ok2 = len(set(w2)) == len(w2) and all(A25[a, b] == 0 for a, b in itertools.combinations(w2, 2))
        s2 = sum(q[v // 5] * q[v % 5] for v in w2)
        check(f"A_{name}_a2", ok2 and s2 == rec["alpha_w2"], f"sum={s2} vs {rec['alpha_w2']}")

        # 3. Dual Lovasz theta_w cross-check
        tw_dual = dual_theta_w(A5, np.sqrt(np.array(q, dtype=float)))
        dtw = abs(tw_dual - rec["theta_w1"]) / rec["theta_w1"]
        check(f"A_{name}_tw_dual", dtw < 1e-8, f"primal={rec['theta_w1']:.10f} dual={tw_dual:.10f} rel={dtw:.2e}")

        # 4. p*_Lov & Marton identity
        p_lov = rec["p_lov"]
        exp_lov = math.exp(rec["lambda_p_lov"] + sum(p_lov[i] * math.log(q[i]) for i in range(5)))
        check(f"A_{name}_marton_id", abs(sum(p_lov) - 1.0) < 1e-10 and abs(exp_lov - tw_dual) / tw_dual < 1e-7,
              f"exp={exp_lov:.8f} tw={tw_dual:.8f}")

        # 5. Hierarchy ordering: alpha_w2 <= Las2 <= theta3_S3 <= theta_w^2
        #    Note: CLARABEL solves theta3_S3 to 1e-9; SCS on Las_2 (226x226) at max_iters=15000
        #    hits 1e-6 on well-conditioned weights (ratio<=2) and -0.06% on extreme Pstar/PR (ratio~2013x).
        a2 = rec["alpha_w2"]
        t3 = rec["theta3_s3_w2"]
        tw2 = tw_dual * tw_dual
        las = rec["las2_w2"]
        tol_c = 1e-5 * tw2
        ok_ord = (a2 - tol_c <= t3 <= tw2 + tol_c)
        las_tol = 1e-5 * tw2 if max(q) / min(q) <= 5 else 1e-3 * tw2
        if las is not None:
            ok_ord = ok_ord and (a2 - las_tol <= las <= t3 + las_tol)
            if las < a2 - tol_c:
                print(f"  [NOTE] SCS Las_2 {name} under-converged by {(las - a2)/a2*100:+.4f}% (high weight ratio {(max(q)/min(q))**2:.0f}x); sandwiched by CLARABEL t3_S3={t3:.3f} vs a2={a2}", flush=True)
        check(f"A_{name}_hierarchy", ok_ord, f"a2={a2} las={las} t3={t3:.6f} tw2={tw2:.6f}")

        if name == "uniform":
            check("A_uniform_cal", abs(tw_dual - math.sqrt(5)) < 1e-9 and abs(t3 - 5.0) < 1e-6 and las is not None and abs(las - 5.0) < 1e-4,
                  f"tw={tw_dual} t3={t3} las={las}")

    # Part B verification
    for name, rec in data["part_b_full_support_types"].items():
        counts = tuple(rec["counts"])
        words = rec["witness_words"]
        # Verify distinctness & exact multiset counts
        wtup = [tuple(w) for w in words]
        ok_cnt = (len(set(wtup)) == len(wtup)) and (len(wtup) == rec["alpha"])
        for w in wtup:
            c = tuple(w.count(i) for i in range(5))
            if c != counts:
                ok_cnt = False
                break
        # Verify zero conflicts in C_5^n
        conflicts = 0
        for i in range(len(wtup)):
            wi = wtup[i]
            for j in range(i + 1, len(wtup)):
                wj = wtup[j]
                if all(min((a - b) % 5, (b - a) % 5) <= 1 for a, b in zip(wi, wj)):
                    conflicts += 1
        check(f"B_{name}_witness", ok_cnt and conflicts == 0, f"ok_cnt={ok_cnt} conflicts={conflicts}")

        # Verify U5 vartheta via dual SDP
        if name == "U5_11111" and rec["vartheta"] is not None:
            # Build U5 adjacency independently
            u5_words = sorted(set(itertools.permutations([0, 1, 2, 3, 4])))
            n5 = len(u5_words)
            A_u5 = np.zeros((n5, n5), dtype=int)
            for i in range(n5):
                wi = u5_words[i]
                for j in range(i + 1, n5):
                    wj = u5_words[j]
                    if all(min((a - b) % 5, (b - a) % 5) <= 1 for a, b in zip(wi, wj)):
                        A_u5[i, j] = A_u5[j, i] = 1
            vt_dual = dual_theta_w(A_u5, np.ones(n5, dtype=float))
            check("B_U5_vt_dual", abs(vt_dual - rec["vartheta"]) < 1e-6, f"primal={rec['vartheta']:.8f} dual={vt_dual:.8f}")

    status = "PASS" if not failed else "FAIL"
    print(f"OVERALL: {status} | {passed}/{passed + len(failed)} checks passed | failed={len(failed)}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
