#!/usr/bin/env python3
"""
u1_scheme_sdp.py — (Z/7Z)^d ⋊ B_d Bose-Mesner & Cosine DFT Symmetrized SDPs for C_7^⊠d.

Computes for d in {1, 2, 3, 4, 5}:
  - Lovasz theta
  - Schrijver theta'
  - Szegedy theta^+
  - N_+ (Lovasz-Schrijver PSD + nonnegativity)
  - Las_1 + N_+ + RLT(geometric cuts + slices + odd cycles) for d=4 and d=5

Saves primal and dual solutions to /mnt/nvme2tb/shannon_upper_scratch/u1_scheme_results.json
and records peak RSS (ru_maxrss <= 2097152 KiB).
"""

from __future__ import annotations

import itertools
import json
import math
import os
import resource
import time
from typing import Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

SCRATCH_OUT = "/mnt/nvme2tb/shannon_upper_scratch/u1_scheme_results.json"

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-10,
    "tol_gap_rel": 1e-10,
    "tol_feas": 1e-10,
    "max_iter": 5000,
}


def peak_rss_kib() -> int:
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def build_scheme(d: int) -> Dict[str, object]:
    """
    Build the (Z/7Z)^d ⋊ B_d association scheme for C_7^{⊠ d}:
      - orbits: sorted tuples c = (c_1 <= ... <= c_d) in {0,1,2,3}^d (size C(d+3, 3))
      - weights: |O_c|
      - is_edge: True iff c != (0,...,0) and c[-1] <= 1
      - P: m x m cosine DFT matrix P[chi_idx, c_idx] = sum_{x in O_c} cos(2*pi/7 * chi . x)
    """
    orbits = list(itertools.combinations_with_replacement(range(4), d))
    m = len(orbits)
    orb_to_idx = {c: i for i, c in enumerate(orbits)}

    weights = np.zeros(m, dtype=np.int64)
    is_edge = np.zeros(m, dtype=bool)
    fact_d = math.factorial(d)

    # Enumerate representatives of O_c efficiently via signed coordinate permutations
    # To avoid enumerating 7^d directly for d=5 (16807 is still small, ~16k!),
    # 7^5 = 16807 is tiny, so direct enumeration of Z_7^d takes < 20 ms!
    vecs_by_orb: List[List[Tuple[int, ...]]] = [[] for _ in range(m)]
    for x in itertools.product(range(7), repeat=d):
        c = tuple(sorted(min(v, 7 - v) for v in x))
        idx = orb_to_idx[c]
        vecs_by_orb[idx].append(x)

    for i, c in enumerate(orbits):
        counts = [c.count(r) for r in range(4)]
        denom = 1
        for cnt in counts:
            denom *= math.factorial(cnt)
        expected_w = (fact_d // denom) * (2 ** (d - counts[0]))
        assert len(vecs_by_orb[i]) == expected_w
        weights[i] = expected_w
        is_edge[i] = (i != 0) and (c[-1] <= 1)

    # Cosine DFT matrix P[chi_idx, c_idx]
    cos_lut = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    P = np.zeros((m, m), dtype=np.float64)
    for c_idx in range(m):
        pts = np.array(vecs_by_orb[c_idx], dtype=np.int64)  # (w_c, d)
        for chi_idx, chi in enumerate(orbits):
            chi_arr = np.array(chi, dtype=np.int64)
            dots = (pts @ chi_arr) % 7
            P[chi_idx, c_idx] = float(np.sum(cos_lut[dots]))

    # Sanity check: sum_chi w_chi P[chi, c] == 7^d * delta_{c, 0}
    ortho_check = weights @ P
    expected_ortho = np.zeros(m)
    expected_ortho[0] = float(7 ** d)
    max_ortho_err = float(np.max(np.abs(ortho_check - expected_ortho)))
    assert max_ortho_err < 1e-8, f"DFT orthogonality failed: {max_ortho_err}"

    return {
        "d": d,
        "n": 7 ** d,
        "m": m,
        "orbits": orbits,
        "orb_to_idx": orb_to_idx,
        "weights": weights,
        "is_edge": is_edge,
        "P": P,
        "max_ortho_err": max_ortho_err,
    }


def solve_theta_family(scheme: Dict[str, object], mode: str) -> Dict[str, object]:
    """
    Solve Lovasz theta ('theta'), Schrijver theta' ('theta_prime'), or Szegedy theta^+ ('theta_plus').
    """
    t0 = time.perf_counter()
    n = int(scheme["n"])
    m = int(scheme["m"])
    w = np.array(scheme["weights"], dtype=np.float64)
    is_edge = np.array(scheme["is_edge"], dtype=bool)
    P = np.array(scheme["P"], dtype=np.float64)

    # Scale z = n * x so z[0] == 1.0 (vastly better conditioning for d=4,5)
    z = cp.Variable(m)
    lam = P @ z
    constraints = [
        z[0] == 1.0,
        lam >= 0,
    ]
    edge_idx = np.where(is_edge)[0]
    nonedge_idx = np.where(~is_edge)[0][1:]  # exclude 0

    edge_cons = None
    nonneg_cons = None
    if mode == "theta":
        edge_cons = (z[edge_idx] == 0)
        constraints.append(edge_cons)
    elif mode == "theta_prime":
        edge_cons = (z[edge_idx] == 0)
        nonneg_cons = (z[nonedge_idx] >= 0)
        constraints.extend([edge_cons, nonneg_cons])
    elif mode == "theta_plus":
        edge_cons = (z[edge_idx] <= 0)
        constraints.append(edge_cons)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Maximize <J, X> = sum_c w_c z_c = lam[0]
    prob = cp.Problem(cp.Maximize(w @ z), constraints)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"{mode} failed: {prob.status}"

    z_val = np.array(z.value, dtype=float)
    x_val = z_val / n
    lam_val = P @ x_val
    # Dual variables: constraints[1] is lam >= 0 -> dual mu >= 0
    mu_val = np.array(constraints[1].dual_value, dtype=float)
    # Stationarity of Lagrangian for z:
    # (P^T mu)_c should equal w_c * (u_c - 1) for c != 0 and (t - 1) for c = 0.
    t_est = 1.0 + float(np.sum(mu_val))
    u_est = 1.0 + (P.T @ mu_val) / w
    u_est[0] = 0.0
    # Project u_est onto dual-feasible cone according to mode:
    #   theta:       u_c free on E, u_c = 0 on Ebar
    #   theta_prime: u_c free on E, u_c <= 0 on Ebar
    #   theta_plus:  u_c >= 0 on E, u_c = 0 on Ebar
    u_feas = np.zeros(m)
    u_feas[edge_idx] = u_est[edge_idx]
    if mode == "theta_plus":
        u_feas[edge_idx] = np.maximum(0.0, u_feas[edge_idx])
    elif mode == "theta_prime":
        u_feas[nonedge_idx] = np.minimum(0.0, u_est[nonedge_idx])

    # Compute exact Fourier eigenvalues of Z_feas = t_est * I - J + sum_{c!=0} u_feas[c] A_c:
    # lambda_chi(Z_feas) = t_est - n * (chi == 0) + sum_{c!=0} u_feas[c] * P[chi, c]
    z_eigs = t_est - n * np.eye(1, m, 0)[0] + P @ u_feas
    eps_shift = max(0.0, float(-np.min(z_eigs)))
    # Shifting Z_feas -> Z_feas + eps_shift * I increases t_est by eps_shift
    rigorous_dual_ub = t_est + eps_shift

    return {
        "mode": mode,
        "status": str(prob.status),
        "primal_val": float(prob.value),
        "rigorous_dual_ub": float(rigorous_dual_ub),
        "t_est": float(t_est),
        "eps_shift": float(eps_shift),
        "min_primal_eig": float(np.min(lam_val)),
        "min_x_nonedge": float(np.min(x_val[nonedge_idx])) if len(nonedge_idx) else 0.0,
        "max_x_edge": float(np.max(x_val[edge_idx])) if len(edge_idx) else 0.0,
        "min_x_edge": float(np.min(x_val[edge_idx])) if len(edge_idx) else 0.0,
        "x_val": x_val.tolist(),
        "u_feas": u_feas.tolist(),
        "elapsed_s": float(time.perf_counter() - t0),
    }


def solve_nplus(scheme: Dict[str, object]) -> Dict[str, object]:
    """
    Solve N_+ (Las_1 + 0 <= Y <= x, 1 - 2x + Y >= 0) in Bose-Mesner algebra.
    Uses explicit 2x2 PSD matrix [[1, sqrt(n)*x], [sqrt(n)*x, lam_0(Y)]] >> 0
    and lam_chi(Y) >= 0 for chi != 0.
    """
    t0 = time.perf_counter()
    n = int(scheme["n"])
    m = int(scheme["m"])
    w = np.array(scheme["weights"], dtype=np.float64)
    is_edge = np.array(scheme["is_edge"], dtype=bool)
    P = np.array(scheme["P"], dtype=np.float64)

    x = cp.Variable()
    y = cp.Variable(m)
    lam = P @ y

    edge_idx = np.where(is_edge)[0]
    nonedge_idx = np.where(~is_edge)[0][1:]

    B0 = cp.bmat([[1.0, math.sqrt(n) * x], [math.sqrt(n) * x, lam[0]]])
    constraints = [
        B0 >> 0,
        lam[1:] >= 0,
        y[0] == x,
        y[edge_idx] == 0,
        y[nonedge_idx] >= 0,
        y[nonedge_idx] <= x,
        1.0 - 2.0 * x + y[nonedge_idx] >= 0,
        x >= 0,
        x <= 1.0,
    ]
    prob = cp.Problem(cp.Maximize(n * x), constraints)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"N_+ failed: {prob.status}"

    x_val = float(x.value)
    y_val = np.array(y.value, dtype=float)
    lam_val = P @ y_val
    B0_val = np.array([[1.0, math.sqrt(n) * x_val], [math.sqrt(n) * x_val, lam_val[0]]])
    min_B0_eig = float(np.min(np.linalg.eigvalsh(B0_val)))

    # Extract duals directly from Clarabel for independent verification
    # Dual of B0 >> 0 is 2x2 PSD matrix Z0
    Z0_dual = np.array(constraints[0].dual_value, dtype=float)
    mu_dual = np.array(constraints[1].dual_value, dtype=float)

    return {
        "mode": "N_plus",
        "status": str(prob.status),
        "primal_val": float(prob.value),
        "x_val": x_val,
        "y_val": y_val.tolist(),
        "min_B0_eig": min_B0_eig,
        "min_lam_rest": float(np.min(lam_val[1:])),
        "Z0_dual": Z0_dual.tolist(),
        "mu_dual": mu_dual.tolist(),
        "dual_y0_eq": float(constraints[2].dual_value),
        "dual_y_edge": np.array(constraints[3].dual_value, dtype=float).tolist(),
        "dual_y_ge_0": np.array(constraints[4].dual_value, dtype=float).tolist(),
        "dual_y_le_x": np.array(constraints[5].dual_value, dtype=float).tolist(),
        "dual_nplus": np.array(constraints[6].dual_value, dtype=float).tolist(),
        "dual_x_ge_0": float(constraints[7].dual_value),
        "dual_x_le_1": float(constraints[8].dual_value),
        "elapsed_s": float(time.perf_counter() - t0),
    }


def generate_orbit_cuts(scheme: Dict[str, object]) -> List[Dict[str, object]]:
    """
    Generate unique B_d-orbit RLT cut coefficient vectors relative to vertex 0.
    Each cut C has sum_{u in C} x_u <= rhs, represented by:
      - size: |C|
      - rhs: alpha(G[C]) upper bound
      - coeffs: integer array of length m, where coeffs[c] = |C intersect O_c|
      - family: string label
    For d=4:
      - cliques: K_2^4 <= 1
      - tubes: K_2^3 x C_7 <= 3
      - slabs: K_2^2 x C_7^2 <= 10
      - bands: K_2 x C_7^3 <= 33
      - slice3: C_7^3 <= 33
      - c7: C_7 <= 3
      - c7sq: C_7^2 <= 10
    For d=5:
      - cliques: K_2^5 <= 1
      - k2_4_c7: K_2^4 x C_7 <= 3
      - k2_3_c7sq: K_2^3 x C_7^2 <= 10
      - k2_2_c7cb: K_2^2 x C_7^3 <= 33
      - k2_c7q: K_2 x C_7^4 <= 115
      - slice1..slice4: C_7^k <= alpha_k (k=1..4: 3, 10, 33, 115)
    """
    d = int(scheme["d"])
    m = int(scheme["m"])
    orb_to_idx: Dict[Tuple[int, ...], int] = scheme["orb_to_idx"]  # type: ignore

    # Precompute map from Z_7^d vector -> orbit index? Faster: per-coordinate map v -> min(v, 7-v)
    # Since a cut is a Cartesian product A_0 x A_1 x ... x A_{d-1},
    # where each A_i is either {a_i} (fixed 1-pt), {a_i, a_i+1} (K_2 pair), or Z_7 (free C_7)!
    # Under B_d, only the unordered multiset of axis-types matters!
    # Specifically, for each axis type:
    #   - fixed {a}: a in {0, 1, 2, 3} (unsigned representative!)
    #   - pair {a, a+1}: unsigned pair sorted tuple of min(v, 7-v) for v in {a, a+1}
    #     has 4 distinct possibilities: (0,1) from {0,1}/{6,0}, (1,2) from {1,2}/{5,6},
    #     (2,3) from {2,3}/{4,5}, (3,3) from {3,4}.
    #   - free Z_7: 1 possibility [0,1,1,2,2,3,3]
    # Because the cut is a Cartesian product, the distribution of sorted min(v,7-v) tuples
    # is just the convolution of the 1D distributions over the d axes!
    fixed_choices = [[a] for a in range(4)]
    pair_choices = [[0, 1], [1, 2], [2, 3], [3, 3]]
    free_choice = [0, 1, 1, 2, 2, 3, 3]

    def build_product_cuts(n_free: int, n_pair: int, n_fixed: int, rhs: int, family: str) -> List[Dict[str, object]]:
        assert n_free + n_pair + n_fixed == d
        seen_coeffs = set()
        cuts_out = []
        # Combinations with replacement within each axis role
        for pair_sel in itertools.combinations_with_replacement(pair_choices, n_pair):
            for fixed_sel in itertools.combinations_with_replacement(fixed_choices, n_fixed):
                axes_lists = [free_choice] * n_free + list(pair_sel) + list(fixed_sel)
                coeffs = np.zeros(m, dtype=np.int64)
                size = 1
                for lst in axes_lists:
                    size *= len(lst)
                # Product of axis choices (max size for d=5 is 7^4*2 = 4802, tiny!)
                for tup in itertools.product(*axes_lists):
                    c = tuple(sorted(tup))
                    coeffs[orb_to_idx[c]] += 1
                key = tuple(coeffs.tolist())
                if key not in seen_coeffs:
                    seen_coeffs.add(key)
                    cuts_out.append({
                        "family": family,
                        "size": int(size),
                        "rhs": int(rhs),
                        "coeffs": coeffs,
                    })
        return cuts_out

    cuts: List[Dict[str, object]] = []
    if d == 4:
        cuts.extend(build_product_cuts(0, 4, 0, 1, "clique_K2_4"))
        cuts.extend(build_product_cuts(1, 3, 0, 3, "tube_K2_3_C7"))
        cuts.extend(build_product_cuts(2, 2, 0, 10, "slab_K2_2_C7_2"))
        cuts.extend(build_product_cuts(3, 1, 0, 33, "band_K2_C7_3"))
        cuts.extend(build_product_cuts(3, 0, 1, 33, "slice_C7_3"))
        cuts.extend(build_product_cuts(2, 0, 2, 10, "slice_C7_2"))
        cuts.extend(build_product_cuts(1, 0, 3, 3, "slice_C7"))
    elif d == 5:
        cuts.extend(build_product_cuts(0, 5, 0, 1, "clique_K2_5"))
        cuts.extend(build_product_cuts(1, 4, 0, 3, "k2_4_c7"))
        cuts.extend(build_product_cuts(2, 3, 0, 10, "k2_3_c7_2"))
        cuts.extend(build_product_cuts(3, 2, 0, 33, "k2_2_c7_3"))
        cuts.extend(build_product_cuts(4, 1, 0, 115, "k2_c7_4"))
        cuts.extend(build_product_cuts(4, 0, 1, 115, "slice_C7_4"))
        cuts.extend(build_product_cuts(3, 0, 2, 33, "slice_C7_3"))
        cuts.extend(build_product_cuts(2, 0, 3, 10, "slice_C7_2"))
        cuts.extend(build_product_cuts(1, 0, 4, 3, "slice_C7"))
    else:
        raise ValueError(f"Cut generator supports d=4 or d=5, got {d}")
    return cuts


def solve_las1_nplus_rlt(scheme: Dict[str, object]) -> Dict[str, object]:
    """
    Solve Las_1 + N_+ + RLT(all geometric cuts + slices + odd cycles) in Bose-Mesner algebra.
    Includes linear cuts (|C|*x <= rhs), x_0-RLT (coeffs @ y <= rhs*x),
    and (1 - x_0)-RLT (coeffs @ y >= (|C| + rhs)*x - rhs).
    """
    t0 = time.perf_counter()
    d = int(scheme["d"])
    n = int(scheme["n"])
    m = int(scheme["m"])
    P = np.array(scheme["P"], dtype=np.float64)
    is_edge = np.array(scheme["is_edge"], dtype=bool)
    edge_idx = np.where(is_edge)[0]
    nonedge_idx = np.where(~is_edge)[0][1:]

    cuts = generate_orbit_cuts(scheme)
    C_mat = np.vstack([np.array(c["coeffs"], dtype=np.float64) for c in cuts])  # (K, m)
    sizes = np.array([c["size"] for c in cuts], dtype=np.float64)
    rhs = np.array([c["rhs"] for c in cuts], dtype=np.float64)

    x = cp.Variable()
    y = cp.Variable(m)
    lam = P @ y
    B0 = cp.bmat([[1.0, math.sqrt(n) * x], [math.sqrt(n) * x, lam[0]]])

    constraints = [
        B0 >> 0,
        lam[1:] >= 0,
        y[0] == x,
        y[edge_idx] == 0,
        y[nonedge_idx] >= 0,
        y[nonedge_idx] <= x,
        1.0 - 2.0 * x + y[nonedge_idx] >= 0,
        x >= 0,
        x <= 1.0,
        sizes * x <= rhs,
        C_mat @ y <= rhs * x,
        C_mat @ y >= (sizes + rhs) * x - rhs,
    ]
    prob = cp.Problem(cp.Maximize(n * x), constraints)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Las1+N+RLT failed: {prob.status}"

    x_val = float(x.value)
    y_val = np.array(y.value, dtype=float)
    lam_val = P @ y_val
    B0_val = np.array([[1.0, math.sqrt(n) * x_val], [math.sqrt(n) * x_val, lam_val[0]]])
    min_B0_eig = float(np.min(np.linalg.eigvalsh(B0_val)))

    # Family breakdown
    family_counts: Dict[str, int] = {}
    for c in cuts:
        family_counts[str(c["family"])] = family_counts.get(str(c["family"]), 0) + 1

    return {
        "mode": f"Las1_Nplus_RLT_d{d}",
        "status": str(prob.status),
        "primal_val": float(prob.value),
        "n_unique_cuts": len(cuts),
        "family_counts": family_counts,
        "x_val": x_val,
        "y_val": y_val.tolist(),
        "min_B0_eig": min_B0_eig,
        "min_lam_rest": float(np.min(lam_val[1:])),
        "max_linear_cut_res": float(np.max(sizes * x_val - rhs)),
        "max_xrlt_res": float(np.max(C_mat @ y_val - rhs * x_val)),
        "max_1mx_rlt_res": float(np.max(((sizes + rhs) * x_val - rhs) - C_mat @ y_val)),
        "Z0_dual": np.array(constraints[0].dual_value, dtype=float).tolist(),
        "mu_dual": np.array(constraints[1].dual_value, dtype=float).tolist(),
        "dual_y0_eq": float(constraints[2].dual_value),
        "dual_y_edge": np.array(constraints[3].dual_value, dtype=float).tolist(),
        "dual_y_ge_0": np.array(constraints[4].dual_value, dtype=float).tolist(),
        "dual_y_le_x": np.array(constraints[5].dual_value, dtype=float).tolist(),
        "dual_nplus": np.array(constraints[6].dual_value, dtype=float).tolist(),
        "dual_x_ge_0": float(constraints[7].dual_value),
        "dual_x_le_1": float(constraints[8].dual_value),
        "dual_lin": np.array(constraints[9].dual_value, dtype=float).tolist(),
        "dual_xrlt": np.array(constraints[10].dual_value, dtype=float).tolist(),
        "dual_1mx_rlt": np.array(constraints[11].dual_value, dtype=float).tolist(),
        "cuts_meta": [
            {"family": c["family"], "size": c["size"], "rhs": c["rhs"], "coeffs": c["coeffs"].tolist()}
            for c in cuts
        ],
        "elapsed_s": float(time.perf_counter() - t0),
    }


def main() -> None:
    t_start = time.perf_counter()
    results: Dict[str, object] = {
        "script": "search/upper/u1_scheme_sdp.py",
        "solver": "CLARABEL",
        "solver_opts": CLARABEL_OPTS,
        "dimensions": {},
    }

    for d in (1, 2, 3, 4, 5):
        scheme = build_scheme(d)
        dim_res: Dict[str, object] = {
            "d": d,
            "n": int(scheme["n"]),
            "m_orbits": int(scheme["m"]),
            "max_ortho_err": float(scheme["max_ortho_err"]),
            "weights": scheme["weights"].tolist(),
            "orbits": [list(o) for o in scheme["orbits"]],
            "is_edge": scheme["is_edge"].tolist(),
        }
        for mode in ("theta", "theta_prime", "theta_plus"):
            dim_res[mode] = solve_theta_family(scheme, mode)
        dim_res["N_plus"] = solve_nplus(scheme)
        if d in (4, 5):
            dim_res["Las1_Nplus_RLT"] = solve_las1_nplus_rlt(scheme)
        results["dimensions"][f"d{d}"] = dim_res
        print(
            f"d={d} (m={scheme['m']}): "
            f"theta={dim_res['theta']['primal_val']:.8f}, "
            f"theta'={dim_res['theta_prime']['primal_val']:.8f}, "
            f"theta+={dim_res['theta_plus']['primal_val']:.8f}, "
            f"N+={dim_res['N_plus']['primal_val']:.8f}"
            + (
                f", Las1+N+RLT={dim_res['Las1_Nplus_RLT']['primal_val']:.8f} "
                f"({dim_res['Las1_Nplus_RLT']['n_unique_cuts']} unique cuts)"
                if d in (4, 5)
                else ""
            ),
            flush=True,
        )

    results["peak_rss_kib"] = peak_rss_kib()
    results["total_elapsed_s"] = float(time.perf_counter() - t_start)
    assert results["peak_rss_kib"] <= 2097152, f"RSS exceeded 2 GiB: {results['peak_rss_kib']} KiB"

    os.makedirs(os.path.dirname(SCRATCH_OUT), exist_ok=True)
    with open(SCRATCH_OUT, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"Saved {SCRATCH_OUT} | peak_rss_kib={results['peak_rss_kib']} | elapsed={results['total_elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
