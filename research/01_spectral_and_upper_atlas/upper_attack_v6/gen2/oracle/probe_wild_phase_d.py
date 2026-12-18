#!/usr/bin/env python3
"""
probe_wild_phase_d.py — Gen 2 Phase D Check W2-D1 for `@theorist-wild`
1. Separates Theorem W7.2's 7-slice imbalance theta(C7) * I_d(S) vs primal-SDP sparsity bonus
   on S3, S4, S5 (singleton-fiber set U_1 along last coord), and S5_lin!
2. Exhaustively verifies Proposition W7.3: max non-edges separated by a single reflexive
   homomorphism C_7^c -> C_7 is 2 (hence m_min = ceil(7/2) = 4), and directly verifies the
   explicit 4-coordinate induced embedding C_7^c -> C_7^{boxtimes 4}.

Compute hygiene: single-threaded, memory-capped (<= 2GB), <= 30s.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List

import cvxpy as cp
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../gen1/oracle"))
import lab_harness as lh
import probe_fourier_g2 as p_fg2

THETA7 = lh.THETA_C7_EXACT
LAM1 = lh.C7_LAMBDA1
LAM2 = lh.C7_LAMBDA2


def verify_prop_w73() -> Dict[str, Any]:
    """Exhaustive verification over all 7^6 = 117,649 maps f: Z_7 -> Z_7 with f(0)=0."""
    # Use the exact standard complement C_7^c (edges: dist 2,3; non-edges: dist 1)
    # (Isomorphic via t -> 3t to dist 1,2 edges & dist 3 non-edges!)
    A_c7 = lh.adj_cycle(7)
    A_c7c = lh.adj_complement(A_c7)
    c7_closed = (A_c7 > 0) | np.eye(7, dtype=bool)
    edges_c7c = [(i, j) for i in range(7) for j in range(i + 1, 7) if A_c7c[i, j] == 1]
    nonedges_c7c = [(i, j) for i in range(7) for j in range(i + 1, 7) if A_c7c[i, j] == 0]
    assert len(edges_c7c) == 14 and len(nonedges_c7c) == 7

    # Enumerate ALL reflexive homomorphisms f: C_7^c -> C_7 with f(0)=0
    max_sep = 0
    best_maps = []
    n_hom = 0
    for tail in itertools.product(range(7), repeat=6):
        f = (0,) + tail
        # Reflexive hom: every edge (i,j) of C_7^c maps to closed edge of C_7
        ok = True
        for i, j in edges_c7c:
            if not c7_closed[f[i], f[j]]:
                ok = False
                break
        if not ok:
            continue
        n_hom += 1
        # Count separated non-edges of C_7^c (mapped to non-edge of C_7)
        sep = sum(1 for i, j in nonedges_c7c if not c7_closed[f[i], f[j]])
        if sep > max_sep:
            max_sep = sep
            best_maps = [f]
        elif sep == max_sep:
            best_maps.append(f)

    # Verify explicit 4-coord embedding from Prop W7.3 (using relabeled t -> 3t where edges=dist 1,2 & non-edges=dist 3):
    # Pattern p(t) = (0, 1, 1, 2, 1, 1, 0) with peak at t=3; shifts with peaks at t=0,1,2,3!
    pat = [0, 1, 1, 2, 1, 1, 0]
    # Shift so peak (val=2) sits at t0 in {0, 1, 2, 3}: f_{t0}(t) = pat[(t - t0 + 3) % 7]
    coords = np.array([[pat[(t - t0 + 3) % 7] for t0 in (0, 1, 2, 3)] for t in range(7)], dtype=np.int64)
    # Build induced adjacency in C_7^4 on these 7 points
    A_ind = p_fg2.induced_adj_strong_power(coords, A_c7)
    # Compare with relabeled C_7^c (edges iff |i-j|_7 in {1, 2}, non-edges iff |i-j|_7 == 3)
    A_target = np.zeros((7, 7), dtype=np.int64)
    for i in range(7):
        for j in range(7):
            dist = min((i - j) % 7, (j - i) % 7)
            if dist in (1, 2):
                A_target[i, j] = 1
    exact_embed = bool(np.array_equal(A_ind, A_target))
    assert exact_embed, "Explicit 4-coord embedding failed!"

    return {
        "total_reflexive_homs_f0_eq_0": n_hom,
        "max_nonedges_separated_1coord": max_sep,
        "m_min_lower_bound": math.ceil(7 / max_sep),
        "num_optimal_maps_f0_eq_0": len(best_maps),
        "explicit_4coord_embedding_verified": exact_embed,
        "explicit_coords": coords.tolist(),
    }


def analyze_w72_on_witness(name: str, pts: np.ndarray, theta_override: float | None = None) -> Dict[str, Any]:
    """Separate Theorem W7.2's slice-imbalance theta(C7)*I_d(S) vs primal-SDP sparsity bonus on U_1."""
    m, d = pts.shape
    A7 = lh.adj_cycle(7)
    # Project onto first d-1 coordinates and identify singleton-fiber set U_1!
    proj = pts[:, :-1]
    uniq, inv, cnts = np.unique(proj, axis=0, return_inverse=True, return_counts=True)
    sing_mask = (cnts == 1)
    U1_pts = uniq[sing_mask]
    # Find f(x) in Z_7 for each x in U_1
    sing_u_indices = np.where(sing_mask)[0]
    # Map inv -> last coord
    f_vals = np.empty(len(U1_pts), dtype=np.int64)
    pt_of_u = {}
    for pt_i, u_i in enumerate(inv):
        if cnts[u_i] == 1:
            pt_of_u[int(u_i)] = int(pts[pt_i, -1])
    for idx_k, u_i in enumerate(sing_u_indices):
        f_vals[idx_k] = pt_of_u[int(u_i)]

    # Slice fractions alpha_t on U_1
    alpha = np.array([np.sum(f_vals == t) for t in range(7)], dtype=np.float64) / float(len(U1_pts))
    # Compute I_d(S) = lam1 * |sum alpha_t e^{2pi i t/7}|^2 + lam2 * |sum alpha_t e^{4pi i t/7}|^2
    t_arr = np.arange(7)
    f1 = abs(np.sum(alpha * np.exp(2j * math.pi * t_arr / 7.0))) ** 2
    f2 = abs(np.sum(alpha * np.exp(4j * math.pi * t_arr / 7.0))) ** 2
    I_d = LAM1 * f1 + LAM2 * f2
    imbalance_term = THETA7 * I_d

    # Exact theta(G_{U_1})
    A_U1 = p_fg2.induced_adj_strong_power(U1_pts, A7)
    avg_deg = float(np.mean(np.sum(A_U1, axis=1)))
    if theta_override is not None:
        th_U1 = theta_override
    elif len(U1_pts) <= 150:
        th_U1 = p_fg2.solve_lovasz_theta_reduced(A_U1)
    else:
        m_u = len(U1_pts)
        X = cp.Variable((m_u, m_u), symmetric=True)
        edges = np.argwhere(np.triu(A_U1, 1) == 1)
        cons = [X >> 0, cp.trace(X) == 1.0, X[edges[:, 0], edges[:, 1]] == 0]
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3000)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        th_U1 = float(prob.value)

    total_excess = (th_U1 * THETA7 / float(len(U1_pts))) - 1.0
    sparsity_bonus = total_excess - imbalance_term
    assert sparsity_bonus >= -1e-5, f"Theorem W7.2 violated on {name}: {sparsity_bonus}"

    return {
        "name": name, "d": d, "size": m, "U1_size": len(U1_pts),
        "singleton_frac": len(U1_pts) / m,
        "avg_deg_G_U1": avg_deg,
        "edge_density_G_U1": avg_deg / max(1, len(U1_pts) - 1),
        "theta_G_U1": th_U1,
        "total_excess": total_excess,
        "slice_imbalance": imbalance_term,
        "sparsity_bonus": sparsity_bonus,
        "sparsity_share_pct": 100.0 * sparsity_bonus / total_excess if total_excess > 1e-9 else 0.0,
    }


def main() -> None:
    t0 = time.perf_counter()
    wits = lh.load_witnesses(verify=False)

    print("=== Probe W2-D1(a): Exhaustive Verification of Proposition W7.3 (C_7^c -> C_7^m) ===")
    w73 = verify_prop_w73()
    print(
        f"  Total reflexive homs C_7^c -> C_7 (f(0)=0): {w73['total_reflexive_homs_f0_eq_0']} | "
        f"max non-edges separated = {w73['max_nonedges_separated_1coord']} (count={w73['num_optimal_maps_f0_eq_0']}) => "
        f"m_min = {w73['m_min_lower_bound']} | explicit 4-coord embedding verified = {w73['explicit_4coord_embedding_verified']}"
    )

    print("\n=== Probe W2-D1(b): Theorem W7.2 Slice-Imbalance vs Primal-SDP Sparsity Bonus ===")
    print(f"  {'Witness':8s} | {'|U1|/|S|':>9s} | {'avg_deg':>7s} | {'theta(GU1)':>10s} | {'TotalEx':>9s} | {'Imbal':>9s} | {'Sparsity':>9s} | {'Spars%':>7s}")
    rows = []
    # For S5_lin, we already computed exact theta(G_U4) = 106.231142 via Cayley LP!
    # For S5 (|U_1| = 358?), SCS on 358x358 is fast (~5s); let's compute exact!
    for wname, th_ov in [("S3", None), ("S4", None), ("S5", None), ("S5_lin", 106.231142317)]:
        r = analyze_w72_on_witness(wname, wits[wname], theta_override=th_ov)
        rows.append(r)
        print(
            f"  {wname:8s} | {r['U1_size']:3d}/{r['size']:3d}   | {r['avg_deg_G_U1']:7.2f} | {r['theta_G_U1']:10.5f} | "
            f"{r['total_excess']:+9.6f} | {r['slice_imbalance']:+9.6f} | {r['sparsity_bonus']:+9.6f} | {r['sparsity_share_pct']:6.1f}%"
        )

    out = {"prop_w73": w73, "thm_w72_rows": rows, "elapsed_s": time.perf_counter() - t0}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_wild_phase_d_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
