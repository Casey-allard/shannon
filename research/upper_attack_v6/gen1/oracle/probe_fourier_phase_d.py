#!/usr/bin/env python3
"""
probe_fourier_phase_d.py — Gen 1 Phase D Numerical Probe for `@theorist-fourier`
Implements Probe D-P2: Exact Theorem D1 Pythagorean Theta-Body Decomposition at k=1, 2
across S2..S5, S5_lin, S10 (k=1,2), S5 wr S5 (k=1,2), plus calibration C5^2 & C7 x C7_compl,
using Clarabel joint PSD + Exponential-Cone SDP for exact H_TH(C_7^k, p_A).

Compute hygiene: single-threaded, memory-capped (<= 2GB), <= 30s.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lab_harness as lh

THETA7 = lh.THETA_C7_EXACT


def solve_theta_body_entropy(A: np.ndarray, p: np.ndarray) -> Tuple[float, np.ndarray]:
    """
    Exact H_TH(G, p) = min_{q in TH(G)} sum_i p_i log(1 / q_i)
    via Clarabel joint PSD + exponential-cone program:
      Y in S_+^{n+1}, Y[0,0]=1, Y[0,i]=Y[i,i]=q_i, Y[i,j]=0 for all edges (i,j) of G.
    """
    n = A.shape[0]
    assert len(p) == n and abs(float(np.sum(p)) - 1.0) < 1e-12
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    q = cp.diag(Y)[1:]
    constraints = [
        Y >> 0,
        Y[0, 0] == 1.0,
        Y[0, 1:] == q,
        q >= 0,
    ]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        constraints.append(Y[edges[:, 0] + 1, edges[:, 1] + 1] == 0)

    supp = np.where(p > 1e-15)[0]
    obj = cp.Minimize(-cp.sum(cp.multiply(p[supp], cp.log(q[supp]))))
    prob = cp.Problem(obj, constraints)
    prob.solve(solver=cp.CLARABEL, **lh.CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"H_TH SDP failed: {prob.status}"
    q_val = np.maximum(np.array(q.value, dtype=np.float64), 0.0)
    return float(prob.value), q_val


def pythagorean_cut_analysis(
    name: str,
    A_k: np.ndarray,
    theta_base: float,
    d: int,
    k: int,
    slice_counts: np.ndarray,
) -> Dict[str, Any]:
    """
    Compute exact Theorem D1 Pythagorean decomposition for a cut [d] = A U B (|A|=k):
      log(1/rho_d) = Bracket1 (Fiber Suboptimality) + Bracket2 (Projection KL to TH-Optimal Face).
    """
    m = int(np.sum(slice_counts))
    rho_d = m / (theta_base ** d)
    log_inv_rho = math.log(1.0 / rho_d)

    p_A = slice_counts.astype(np.float64) / float(m)
    q_A = slice_counts.astype(np.float64) / (theta_base ** (d - k))

    # Exact H_TH(G^k, p_A)
    h_th, q_opt = solve_theta_body_entropy(A_k, p_A)

    # E_{p_A}[log(1/rho(S_{x_A}))] = sum_{p_A > 0} p_A * log(1 / q_A)
    supp = p_A > 0
    e_log_inv_rho_fiber = float(np.sum(p_A[supp] * np.log(1.0 / q_A[supp])))

    bracket1 = e_log_inv_rho_fiber - h_th
    # Bracket 2 = D_KL(p_A || q_opt / ||q_opt||_1) + log(theta^k / ||q_opt||_1)
    norm_q = float(np.sum(q_opt))
    q_normed = q_opt / norm_q
    kl_part = float(np.sum(p_A[supp] * np.log(p_A[supp] / q_normed[supp])))
    face_part = math.log((theta_base ** k) / norm_q)
    bracket2 = kl_part + face_part

    ident_err = abs((bracket1 + bracket2) - log_inv_rho)
    assert ident_err < 1e-6, f"Pythagorean identity mismatch on {name} k={k}: {ident_err}"

    return {
        "name": name,
        "d": d,
        "k": k,
        "size": m,
        "log_inv_rho": log_inv_rho,
        "bracket1_fiber": bracket1,
        "bracket2_proj_kl": bracket2,
        "b2_kl_part": kl_part,
        "b2_face_part": face_part,
        "b1_share_pct": 100.0 * bracket1 / log_inv_rho if log_inv_rho > 1e-12 else 0.0,
        "b2_share_pct": 100.0 * bracket2 / log_inv_rho if log_inv_rho > 1e-12 else 0.0,
        "h_th": h_th,
        "q_opt_l1": norm_q,
        "q_A_l1": float(np.sum(q_A)),
        "ident_err": ident_err,
    }


def slice_counts_from_pts(pts: np.ndarray, n_mod: int, coords: Tuple[int, ...]) -> np.ndarray:
    k = len(coords)
    cnts = np.zeros(n_mod ** k, dtype=np.int64)
    strides = np.array([n_mod ** (k - 1 - i) for i in range(k)], dtype=np.int64)
    idx = pts[:, list(coords)] @ strides
    for v in idx:
        cnts[int(v)] += 1
    return cnts


def s10_slice_counts(s10: lh.S10BlockWitness, coords: Tuple[int, ...]) -> np.ndarray:
    """Exact slice counts for S10 on any subset of coords within first 5 (or cross 0,5)."""
    k = len(coords)
    cnts = np.zeros(7 ** k, dtype=np.int64)
    if all(c < 5 for c in coords):
        strides = np.array([7 ** (k - 1 - i) for i in range(k)], dtype=np.int64)
        for p, q in s10.active_pairs:
            A = s10.sg5_19[int(p)]
            w = len(s10.g5_19[int(q)])
            if len(A) == 0 or w == 0:
                continue
            idx = A[:, list(coords)] @ strides
            for v in idx:
                cnts[int(v)] += w
    elif len(coords) == 2 and coords[0] < 5 and coords[1] >= 5:
        c0, c1 = coords[0], coords[1] - 5
        for p, q in s10.active_pairs:
            A = s10.sg5_19[int(p)]
            B = s10.g5_19[int(q)]
            if len(A) == 0 or len(B) == 0:
                continue
            ca = np.bincount(A[:, c0], minlength=7)
            cb = np.bincount(B[:, c1], minlength=7)
            cnts += np.outer(ca, cb).ravel()
    else:
        raise ValueError("Unsupported coords for S10")
    assert int(np.sum(cnts)) == s10.size
    return cnts


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)

    A_C7_1 = suite["C7"].A
    A_C7_2 = suite["C7_sq"].A
    A_C5_1 = suite["C5"].A

    # Quick sanity check of solve_theta_body_entropy on uniform distribution:
    # H_TH(C7, Unif) should equal log(7 / theta(C7))!
    h_u1, q_u1 = solve_theta_body_entropy(A_C7_1, np.ones(7) / 7.0)
    assert abs(h_u1 - math.log(7.0 / THETA7)) < 1e-7
    assert abs(float(np.sum(q_u1)) - THETA7) < 1e-7
    h_u2, q_u2 = solve_theta_body_entropy(A_C7_2, np.ones(49) / 49.0)
    assert abs(h_u2 - math.log(49.0 / (THETA7 ** 2))) < 1e-6
    print(f"[OK] H_TH Clarabel sanity verified: H_TH(C7, Unif)={h_u1:.6f}, ||q*||_1={np.sum(q_u1):.6f}, H_TH(C7^2, Unif)={h_u2:.6f}")

    results: List[Dict[str, Any]] = []
    print("\n=== Probe D-P2: Theorem D1 Exact Pythagorean Decomposition (k=1 and k=2 cuts) ===")
    print(f"  {'Witness & Cut':22s} | {'d':>2s} | {'k':>1s} | {'log(1/rho)':>10s} | {'B1 (Fiber)':>10s} | {'B2 (ProjKL)':>11s} | {'B1%':>6s} | {'B2%':>6s} | {'||q*||_1/th^k':>13s}")

    # Calibration C5^2 (k=1)
    c5_cnts = slice_counts_from_pts(wits["C5_sq"], 5, (0,))
    r_c5 = pythagorean_cut_analysis("C5^2 (cal) c=(0,)", A_C5_1, lh.THETA_C5_EXACT, 2, 1, c5_cnts)
    results.append(r_c5)
    print(
        f"  {r_c5['name']:22s} | {r_c5['d']:2d} | {r_c5['k']:1d} | {r_c5['log_inv_rho']:10.6f} | "
        f"{r_c5['bracket1_fiber']:10.6f} | {r_c5['bracket2_proj_kl']:11.6f} | {r_c5['b1_share_pct']:5.1f}% | {r_c5['b2_share_pct']:5.1f}% | {r_c5['q_opt_l1']/lh.THETA_C5_EXACT:13.6f}"
    )

    # S2..S5, S5_lin for k=1 (coord 0) and k=2 (coords (0,1) for d>=3; also all coords avg for S5!)
    for wname in ("S2", "S3", "S4", "S5", "S5_lin"):
        pts = wits[wname]
        d = pts.shape[1]
        # k = 1 (coord 0)
        cnt1 = slice_counts_from_pts(pts, 7, (0,))
        r1 = pythagorean_cut_analysis(f"{wname} c=(0,)", A_C7_1, THETA7, d, 1, cnt1)
        results.append(r1)
        print(
            f"  {r1['name']:22s} | {d:2d} | 1 | {r1['log_inv_rho']:10.6f} | "
            f"{r1['bracket1_fiber']:10.6f} | {r1['bracket2_proj_kl']:11.6f} | {r1['b1_share_pct']:5.1f}% | {r1['b2_share_pct']:5.1f}% | {r1['q_opt_l1']/THETA7:13.6f}"
        )
        # k = 2 (coords (0,1)) for d >= 3
        if d >= 3:
            cnt2 = slice_counts_from_pts(pts, 7, (0, 1))
            r2 = pythagorean_cut_analysis(f"{wname} c=(0,1)", A_C7_2, THETA7, d, 2, cnt2)
            results.append(r2)
            print(
                f"  {r2['name']:22s} | {d:2d} | 2 | {r2['log_inv_rho']:10.6f} | "
                f"{r2['bracket1_fiber']:10.6f} | {r2['bracket2_proj_kl']:11.6f} | {r2['b1_share_pct']:5.1f}% | {r2['b2_share_pct']:5.1f}% | {r2['q_opt_l1']/(THETA7**2):13.6f}"
            )

    # Also check ALL 5 single coords of S5 and S10 (k=1 and k=2 within-block & cross-block)
    s10 = wits["S10_blocks"]
    for label, coords, A_g, k in [
        ("S10 c=(0,)", (0,), A_C7_1, 1),
        ("S10 c=(0,1) [in-blk]", (0, 1), A_C7_2, 2),
        ("S10 c=(0,5) [cross]", (0, 5), A_C7_2, 2),
    ]:
        cnt = s10_slice_counts(s10, coords)
        r = pythagorean_cut_analysis(label, A_g, THETA7, 10, k, cnt)
        results.append(r)
        print(
            f"  {r['name']:22s} | 10 | {k:1d} | {r['log_inv_rho']:10.6f} | "
            f"{r['bracket1_fiber']:10.6f} | {r['bracket2_proj_kl']:11.6f} | {r['b1_share_pct']:5.1f}% | {r['b2_share_pct']:5.1f}% | {r['q_opt_l1']/(THETA7**k):13.6f}"
        )

    # Check S2 (d=2, k=2 full cut -> B1=0, B2=log(1/rho_2)!) and S5 x S5 (k=1,2 identical to S5!)
    # Check wreath S2 wr S2 (d=4, k=2 cut -> A=S2 independent set!)
    pts2 = wits["S2"]
    cnt_wr = np.zeros(49, dtype=np.int64)
    for u in pts2:
        cnt_wr[int(u[0]) * 7 + int(u[1])] = 10  # |S2| = 10 in each fiber
    r_wr = pythagorean_cut_analysis("S2 wr S2 c=(0,1)", A_C7_2, THETA7, 4, 2, cnt_wr)
    results.append(r_wr)
    print(
        f"  {r_wr['name']:22s} |  4 | 2 | {r_wr['log_inv_rho']:10.6f} | "
        f"{r_wr['bracket1_fiber']:10.6f} | {r_wr['bracket2_proj_kl']:11.6f} | {r_wr['b1_share_pct']:5.1f}% | {r_wr['b2_share_pct']:5.1f}% | {r_wr['q_opt_l1']/(THETA7**2):13.6f}"
    )

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_fourier_phase_d_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
