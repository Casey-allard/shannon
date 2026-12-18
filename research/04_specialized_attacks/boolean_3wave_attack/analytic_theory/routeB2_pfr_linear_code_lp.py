#!/usr/bin/env python3
"""
Route B2: Exact F_7^x-Linear Delsarte/MacWilliams LP (Case 1 of F_7-PFR Dichotomy)
=================================================================================
1. Exact calibration on F_5^d (C_5^d) for d = 2, 4, 6, 8, 10, 12 (target: exact 5^{d/2}).
2. Exact General B_d Delsarte LP on F_7^d (target: exact vartheta(C_7)^d).
3. Exact F_7^x-Linear Delsarte/MacWilliams LP on F_7^d across
   d = 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 15, 18, 20, 23, 25
   using symmetric orthogonal scaling (kappa(U) = 1) and Z_3-orbit folding.
4. Rigorous dual feasibility certification absorbing any numerical residual.
"""

import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog


OUT_PATH = Path("/home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB2_out.json")

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def build_1d_orthogonal_U(p: int) -> np.ndarray:
    """Build the ((p+1)//2) x ((p+1)//2) symmetric orthogonal 1D Fourier matrix U^(1) on F_p / {+-1}."""
    k = (p + 1) // 2
    v = np.array([1.0] + [2.0] * (k - 1), dtype=np.float64)
    U1 = np.zeros((k, k), dtype=np.float64)
    for m in range(k):
        for n in range(k):
            U1[m, n] = math.sqrt(v[m] * v[n]) * math.cos(2.0 * math.pi * m * n / p) / math.sqrt(p)
    return U1


def enumerate_types(d: int, k: int):
    """Enumerate all k-tuples (n_0, ..., n_{k-1}) summing to d."""
    if k == 1:
        return [(d,)]
    res = []
    for n0 in range(d + 1):
        for rest in enumerate_types(d - n0, k - 1):
            res.append((n0,) + rest)
    return res


def build_sym_power_U_sequence(U1: np.ndarray, max_d: int):
    """
    Build U^(d) = Sym^d(U1) inductively for d = 1..max_d using the exact recurrence:
      U^(d)_{m, n} = sum_{j: n_j >= 1} U1_{i, j} * sqrt(n_j / m_i) * U^(d-1)_{m - e_i, n - e_j}
    where i is any coordinate with m_i >= 1 (we pick argmax m_i for maximal numerical stability).
    Returns dict mapping d -> (types_list, U_d).
    """
    k = U1.shape[0]
    results = {}

    types_prev = enumerate_types(1, k)
    # Order types_prev so (1,0,...,0) is index 0, etc.
    # Actually let's make sure the 0-type (d, 0, ..., 0) is always index 0!
    types_prev = sorted(types_prev, key=lambda t: (-t[0],) + t[1:])
    idx_map_prev = {t: idx for idx, t in enumerate(types_prev)}
    U_prev = np.zeros((k, k), dtype=np.float64)
    for r, mt in enumerate(types_prev):
        i = mt.index(1)
        for c, nt in enumerate(types_prev):
            j = nt.index(1)
            U_prev[r, c] = U1[i, j]
    results[1] = (types_prev, U_prev)

    for d in range(2, max_d + 1):
        types_d = sorted(enumerate_types(d, k), key=lambda t: (-t[0],) + t[1:])
        N_d = len(types_d)
        N_prev = len(types_prev)
        U_d = np.zeros((N_d, N_d), dtype=np.float64)

        # Precompute column maps: for each j in 0..k-1, which columns n have n_j >= 1
        col_n_j = [[] for _ in range(k)]
        col_prev_idx = [[] for _ in range(k)]
        col_sqrt_nj = [[] for _ in range(k)]
        for c_idx, nt in enumerate(types_d):
            for j in range(k):
                if nt[j] >= 1:
                    nt_prev = list(nt)
                    nt_prev[j] -= 1
                    col_n_j[j].append(c_idx)
                    col_prev_idx[j].append(idx_map_prev[tuple(nt_prev)])
                    col_sqrt_nj[j].append(math.sqrt(nt[j]))
        for j in range(k):
            col_n_j[j] = np.array(col_n_j[j], dtype=np.int32)
            col_prev_idx[j] = np.array(col_prev_idx[j], dtype=np.int32)
            col_sqrt_nj[j] = np.array(col_sqrt_nj[j], dtype=np.float64)

        # Group rows by chosen pivot i = argmax(m)
        for i in range(k):
            rows_i = []
            prev_rows_i = []
            inv_sqrt_mi = []
            for r_idx, mt in enumerate(types_d):
                if int(np.argmax(mt)) == i:
                    mt_prev = list(mt)
                    mt_prev[i] -= 1
                    rows_i.append(r_idx)
                    prev_rows_i.append(idx_map_prev[tuple(mt_prev)])
                    inv_sqrt_mi.append(1.0 / math.sqrt(mt[i]))
            if not rows_i:
                continue
            rows_i = np.array(rows_i, dtype=np.int32)
            prev_rows_i = np.array(prev_rows_i, dtype=np.int32)
            inv_sqrt_mi = np.array(inv_sqrt_mi, dtype=np.float64)[:, None]

            sub_prev = U_prev[prev_rows_i, :]  # (len(rows_i), N_prev)
            acc = np.zeros((len(rows_i), N_d), dtype=np.float64)
            for j in range(k):
                u_ij = U1[i, j]
                if u_ij == 0.0:
                    continue
                acc[:, col_n_j[j]] += u_ij * sub_prev[:, col_prev_idx[j]] * col_sqrt_nj[j][None, :]
            U_d[rows_i, :] = acc * inv_sqrt_mi

        # Symmetrize tiny floating-point asymmetry
        U_d = 0.5 * (U_d + U_d.T)
        results[d] = (types_d, U_d)
        types_prev = types_d
        idx_map_prev = {t: idx for idx, t in enumerate(types_d)}
        U_prev = U_d

    return results


def fold_cyclic_orbits(types_d, U_d, p: int):
    """
    Fold U_d onto orbits of the cyclic permutation on nonzero residue classes (1, ..., k-1).
    For p=5: Z_2 swapping (n1, n2) <-> (n2, n1).
    For p=7: Z_3 cycling (n1, n2, n3) -> (n2, n3, n1) -> (n3, n1, n2).
    Preserves exact real symmetric orthogonality: U_fold^T = U_fold, U_fold^2 = I.
    """
    k = (p + 1) // 2
    idx_map = {t: i for i, t in enumerate(types_d)}
    visited = set()
    orbits = []
    for t in types_d:
        if t in visited:
            continue
        orb = []
        cur = t
        for _ in range(k - 1):
            if cur not in orb:
                orb.append(cur)
                visited.add(cur)
            # Cyclic shift on indices 1..k-1
            cur = (cur[0],) + cur[2:] + (cur[1],)
        orbits.append(orb)

    # Ensure the 0-type (d, 0, ..., 0) is orbit 0
    assert orbits[0] == [types_d[0]]
    M = len(orbits)
    # Build isometry matrix S of shape (N, M) where column c has 1/sqrt(|orb_c|) on entries in orb_c
    # Even faster: compute U_fold = S^T U_d S directly
    N = len(types_d)
    S = np.zeros((N, M), dtype=np.float64)
    orb_sizes = np.zeros(M, dtype=np.int32)
    for c, orb in enumerate(orbits):
        s = len(orb)
        orb_sizes[c] = s
        inv_s = 1.0 / math.sqrt(s)
        for t in orb:
            S[idx_map[t], c] = inv_s

    U_fold = S.T @ (U_d @ S)
    U_fold = 0.5 * (U_fold + U_fold.T)
    return orbits, orb_sizes, U_fold


def solve_delsarte_lp(U: np.ndarray, p: int, d: int, allowed_indices: np.ndarray):
    """
    Solve the orthogonally scaled Delsarte LP:
      max  c^T x  (where c_n = p^{d/2} * U_{0, n}, so c_0 = 1)
      s.t. x_0 = 1,
           x_n >= 0 for n in allowed_indices,
           x_n = 0  otherwise,
           (U x)_m >= 0 for all m.

    Also verifies exact dual feasibility from the HiGHS dual vector z >= 0:
      If c_n + (U z)_n <= eps * c_n for all n in allowed_indices, then
      every feasible x satisfies c^T x <= (1 + (U z)_0 - eps) / (1 - eps).
    """
    M = U.shape[0]
    p_half_d = p ** (0.5 * d)
    # Use O(1)-normalized objective u0 = U[0, :] so all LP entries lie in [-1, 1].
    # True objective is p_half_d * (u0[0] + u0[A_idx]^T x_A).
    u0 = U[0, :]

    # Variables are x_A for n in allowed_indices (excluding index 0, since x_0 = 1 is fixed).
    A_idx = allowed_indices[allowed_indices != 0]
    n_vars = len(A_idx)

    # Objective: minimize -u0[A_idx]^T x_A
    c_obj = -u0[A_idx]

    # Constraints: U[:, A_idx] @ x_A >= -U[:, 0]  <=>  -U[:, A_idx] @ x_A <= U[:, 0]
    A_ub = -U[:, A_idx]
    b_ub = U[:, 0].copy()

    t0 = time.perf_counter()
    res = linprog(
        c_obj,
        A_ub=A_ub,
        b_ub=b_ub,
        bounds=(0.0, None),
        method="highs-ipm",
        options={
            "presolve": True,
            "dual_feasibility_tolerance": 1e-10,
            "primal_feasibility_tolerance": 1e-10,
            "ipm_optimality_tolerance": 1e-11,
        },
    )
    elapsed = time.perf_counter() - t0

    if not res.success:
        raise RuntimeError(f"HiGHS failed at p={p}, d={d}: {res.message}")

    x_A = res.x
    primal_scaled = float(u0[0] + np.dot(u0[A_idx], x_A))
    primal_obj = float(p_half_d * primal_scaled)

    # Check primal feasibility
    x_full = np.zeros(M, dtype=np.float64)
    x_full[0] = 1.0
    x_full[A_idx] = x_A
    y_full = U @ x_full
    min_y = float(np.min(y_full))
    min_x = float(np.min(x_A)) if n_vars > 0 else 0.0

    # Extract dual variables z >= 0 for -U[:, A_idx] x_A <= u0
    # In normalized units: u0[A_idx] + (U z)[A_idx] <= 0, and dual_scaled = u0[0] + (U z)[0]
    marg = res.ineqlin.marginals
    z = np.maximum(-marg, 0.0)
    Uz = U @ z
    dual_scaled_raw = float(u0[0] + Uz[0])
    dual_raw = float(p_half_d * dual_scaled_raw)

    # Rigorous dual residual check on A_idx: r_n = u0[n] + (U z)[n] <= eps * u0[n]
    if n_vars > 0:
        r_A = u0[A_idx] + Uz[A_idx]
        max_rel_viol = float(max(0.0, np.max(r_A / u0[A_idx])))
        max_abs_viol = float(max(0.0, np.max(r_A)))
    else:
        max_rel_viol = 0.0
        max_abs_viol = 0.0

    if max_rel_viol < 1.0:
        dual_cert_ub = float(p_half_d * (dual_scaled_raw - max_rel_viol * u0[0]) / (1.0 - max_rel_viol))
    else:
        dual_cert_ub = float("inf")

    c_full = p_half_d * u0

    return {
        "n_orbits": int(M),
        "n_vars": int(n_vars),
        "primal_opt": primal_obj,
        "dual_raw": dual_raw,
        "dual_cert_ub": dual_cert_ub,
        "primal_dual_gap": float(abs(dual_cert_ub - primal_obj)),
        "rel_gap": float(abs(dual_cert_ub - primal_obj) / max(1.0, primal_obj)),
        "min_primal_dual_spec": min_y,
        "min_x": min_x,
        "max_dual_abs_viol": max_abs_viol,
        "max_dual_rel_viol": max_rel_viol,
        "solve_sec": float(elapsed),
        "x_full": x_full,
        "y_full": y_full,
        "c_full": c_full,
    }


def main():
    out = {
        "theta_C7": THETA_C7,
        "log7_theta_C7": math.log(THETA_C7, 7),
        "calibration_F5_linear": [],
        "F7_general_Bd": [],
        "F7_linear_code": [],
    }

    # =========================================================================
    # 1. Exact calibration on F_5^d (C_5^d), d = 2, 4, 6, 8, 10, 12
    # =========================================================================
    print("=" * 78)
    print("CALIBRATION 1: F_5^x-Linear Delsarte/MacWilliams LP on F_5^d (C_5^d)")
    print("=" * 78)
    U1_5 = build_1d_orthogonal_U(5)
    seq5 = build_sym_power_U_sequence(U1_5, 12)
    for d in [2, 4, 6, 8, 10, 12]:
        types_d, U_d = seq5[d]
        ortho_err = float(np.max(np.abs(U_d @ U_d.T - np.eye(len(types_d)))))
        orbits, orb_sizes, U_fold = fold_cyclic_orbits(types_d, U_d, 5)
        fold_ortho_err = float(np.max(np.abs(U_fold @ U_fold.T - np.eye(len(orbits)))))
        # Allowed orbits for F_5^x-linear edge-free code:
        # Must use BOTH classes {+-1} and {+-2}, i.e. n1 > 0 and n2 > 0 (plus the 0-orbit)
        allowed = []
        for idx, orb in enumerate(orbits):
            t = orb[0]
            if t[0] == d or (t[1] > 0 and t[2] > 0):
                allowed.append(idx)
        allowed = np.array(allowed, dtype=np.int32)
        sol = solve_delsarte_lp(U_fold, 5, d, allowed)
        exact_target = 5.0 ** (0.5 * d)
        err = abs(sol["primal_opt"] - exact_target) / exact_target
        print(
            f"d={d:2d} | orbs={sol['n_orbits']:3d} | LP_lin={sol['primal_opt']:12.6f} "
            f"| 5^(d/2)={exact_target:12.6f} | rel_err={err:.2e} "
            f"| dual_ub={sol['dual_cert_ub']:12.6f} | ortho={fold_ortho_err:.1e}"
        )
        out["calibration_F5_linear"].append({
            "d": d,
            "n_orbits_folded": sol["n_orbits"],
            "primal_opt": sol["primal_opt"],
            "dual_cert_ub": sol["dual_cert_ub"],
            "exact_5_pow_d_over_2": exact_target,
            "rel_err_to_exact": err,
            "ortho_err": ortho_err,
            "fold_ortho_err": fold_ortho_err,
            "max_dual_rel_viol": sol["max_dual_rel_viol"],
        })

    # =========================================================================
    # 2 & 3. F_7^d: General B_d Delsarte LP & F_7^x-Linear Delsarte LP
    # =========================================================================
    print("\n" + "=" * 78)
    print("Building exact Sym^d(U1) for F_7^d up to d = 25 ...")
    print("=" * 78)
    t_build = time.perf_counter()
    U1_7 = build_1d_orthogonal_U(7)
    seq7 = build_sym_power_U_sequence(U1_7, 25)
    print(f"Built U^(1..25) in {time.perf_counter() - t_build:.2f}s")

    # Calibration 2: General B_d Delsarte LP (forbid only (n1 > 0, n2 = 0, n3 = 0))
    print("\n" + "=" * 78)
    print("CALIBRATION 2: General B_d Delsarte LP on F_7^d (target: vartheta(C_7)^d)")
    print("=" * 78)
    for d in [3, 4, 5, 6, 7, 8, 9, 10]:
        types_d, U_d = seq7[d]
        ortho_err = float(np.max(np.abs(U_d @ U_d.T - np.eye(len(types_d)))))
        allowed = []
        for idx, t in enumerate(types_d):
            # Forbidden: edge of C_7^d <=> n1 > 0 and n2 == 0 and n3 == 0
            if not (t[1] > 0 and t[2] == 0 and t[3] == 0):
                allowed.append(idx)
        allowed = np.array(allowed, dtype=np.int32)
        sol = solve_delsarte_lp(U_d, 7, d, allowed)
        exact_target = THETA_C7 ** d
        rel_err = abs(sol["primal_opt"] - exact_target) / exact_target
        print(
            f"d={d:2d} | orbs={sol['n_orbits']:4d} | LP_Bd={sol['primal_opt']:14.4f} "
            f"| theta^d={exact_target:14.4f} | rel_err={rel_err:.2e} "
            f"| base={sol['primal_opt']**(1.0/d):.8f} | {sol['solve_sec']:.2f}s"
        )
        out["F7_general_Bd"].append({
            "d": d,
            "n_orbits": sol["n_orbits"],
            "primal_opt": sol["primal_opt"],
            "dual_cert_ub": sol["dual_cert_ub"],
            "exact_theta_pow_d": exact_target,
            "rel_err_to_exact": rel_err,
            "eff_base": sol["primal_opt"] ** (1.0 / d),
            "ortho_err": ortho_err,
            "solve_sec": sol["solve_sec"],
        })

    # Target: F_7^x-Linear Delsarte/MacWilliams LP for d = 3..25
    print("\n" + "=" * 78)
    print("TARGET: F_7^x-Linear Delsarte/MacWilliams LP on F_7^d (d = 3..25)")
    print("  Forbids A(n1,0,0) = A(0,n2,0) = A(0,0,n3) = 0 (n_i > 0) + Z_3 symmetry")
    print("=" * 78)
    target_ds = [3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 15, 18, 20, 23, 25]
    for d in target_ds:
        types_d, U_d = seq7[d]
        orbits, orb_sizes, U_fold = fold_cyclic_orbits(types_d, U_d, 7)
        fold_ortho_err = float(np.max(np.abs(U_fold @ U_fold.T - np.eye(len(orbits)))))

        # Allowed orbits: 0-orbit (n0 = d) OR at least TWO of (n1, n2, n3) are > 0
        allowed = []
        for idx, orb in enumerate(orbits):
            t = orb[0]
            nonzero_classes = int(t[1] > 0) + int(t[2] > 0) + int(t[3] > 0)
            if t[0] == d or nonzero_classes >= 2:
                allowed.append(idx)
        allowed = np.array(allowed, dtype=np.int32)
        sol = solve_delsarte_lp(U_fold, 7, d, allowed)

        eff_base = sol["primal_opt"] ** (1.0 / d)
        dual_eff_base = sol["dual_cert_ub"] ** (1.0 / d)
        rate_log7 = math.log(sol["primal_opt"], 7) / d
        ratio_to_theta_d = sol["primal_opt"] / (THETA_C7 ** d)

        # Inspect top active primal orbits (weighted by a(n) = c_n * x_n)
        a_weights = sol["c_full"] * sol["x_full"]
        top_idx = np.argsort(-a_weights)[:5]
        top_orbs = []
        for idx in top_idx:
            if a_weights[idx] > 1e-6:
                top_orbs.append({
                    "rep_type": list(orbits[idx][0]),
                    "orb_mult": int(orb_sizes[idx]),
                    "mass_frac": float(a_weights[idx] / sol["primal_opt"]),
                })

        print(
            f"d={d:2d} | orbs={sol['n_orbits']:4d} | LP_lin={sol['primal_opt']:15.4f} "
            f"| base={eff_base:.8f} | dual_base={dual_eff_base:.8f} "
            f"| rate={rate_log7:.6f} | LP/th^d={ratio_to_theta_d:.6f} "
            f"| gap={sol['rel_gap']:.1e} | {sol['solve_sec']:.2f}s"
        )
        out["F7_linear_code"].append({
            "d": d,
            "n_orbits_folded": sol["n_orbits"],
            "n_vars": sol["n_vars"],
            "primal_opt": sol["primal_opt"],
            "dual_raw": sol["dual_raw"],
            "dual_cert_ub": sol["dual_cert_ub"],
            "eff_base": eff_base,
            "dual_eff_base": dual_eff_base,
            "rate_log7": rate_log7,
            "ratio_to_theta_d": ratio_to_theta_d,
            "rel_gap": sol["rel_gap"],
            "fold_ortho_err": fold_ortho_err,
            "max_dual_rel_viol": sol["max_dual_rel_viol"],
            "solve_sec": sol["solve_sec"],
            "top_primal_orbits": top_orbs,
        })
        OUT_PATH.write_text(json.dumps(out, indent=2))

    print(f"\nSaved {OUT_PATH}")


if __name__ == "__main__":
    main()
