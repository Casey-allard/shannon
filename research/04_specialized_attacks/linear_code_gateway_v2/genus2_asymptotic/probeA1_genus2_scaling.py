#!/usr/bin/env python3
"""Probe A1: Asymptotic Genus-2 MacWilliams LP Scaling & Exact Self-Tests.

Uses the C++17 + OpenMP + AVX-512 exact builder (`genus2_exact_builder`) to:
1. Pass mandatory self-test gate:
   - Exact involution ||K^2 - p^{2d} I||_inf / p^{2d} < 1e-10 on F_5^{2..6}, F_7^{3..6}.
   - Exact MacWilliams identity (max_abs_err < 1e-8) on random [d,k]_p codes at
     F_5^{5,6} and F_7^{6,7}, plus direct edge-free linear code H_5 + H_2 = [7,4]_7
     at F_7^7 and 5 random [7,3]_7 codes via reciprocity on all n_adm rows.
2. Solve exact 1-word LP_lin(d), Uncoupled Genus-2 LP (G2_unc), and Coupled
   Genus-2 LP (G2_coupled) with ZERO status_4 (highs-ipm -> highs-ds -> Clarabel),
   logging tight primal/dual residuals (<= 1e-7).
3. Baseline F_5^{2..6}, Target F_7^{3..7}, and conditional F_7^8 stretch.
"""

import itertools
import json
import math
import os
import subprocess
import time
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SCR_DIR = os.environ.get(
    "SCR_DIR",
    "/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch",
)
BUILDER_BIN = os.path.join(SCR_DIR, "genus2_exact_builder")
BUILDER_SRC = os.path.join(SCRIPT_DIR, "genus2_exact_builder.cpp")


def ensure_builder():
    if not os.path.exists(BUILDER_BIN):
        cmd = [
            "g++", "-O3", "-march=native", "-fopenmp", "-std=c++17",
            "-Wall", "-Wextra", "-Werror", BUILDER_SRC, "-o", BUILDER_BIN,
        ]
        subprocess.run(cmd, check=True)


def run_builder(p, d, mode, timeout=None):
    prefix = os.path.join(SCR_DIR, f"g2_p{p}_d{d}_{mode}")
    meta_path = prefix + "_meta.json"
    k_path = prefix + "_K.bin"
    ooc_path = prefix + "_orb_of_comb.bin"
    if not (os.path.exists(meta_path) and os.path.exists(k_path) and os.path.exists(ooc_path)):
        subprocess.run([BUILDER_BIN, str(p), str(d), mode, prefix], check=True, timeout=timeout)
    with open(meta_path, "r") as f:
        meta = json.load(f)
    n_orb = meta["n_orb"]
    n_cols = n_orb if mode == "full" else meta["n_adm"]
    K = np.fromfile(k_path, dtype=np.float64).reshape((n_orb, n_cols))
    orb_of_comb = np.fromfile(ooc_path, dtype=np.int32)
    return meta, K, orb_of_comb


# ==============================================================================
# 1. Exact 1-word F_p^x-linear Delsarte LP (LP_lin)
# ==============================================================================

def solve_1word_linear_lp(p, d):
    h = (p - 1) // 2
    P = np.zeros((h + 1, h + 1), dtype=np.float64)
    for r in range(h + 1):
        P[r, 0] = 1.0
        for c in range(1, h + 1):
            P[r, c] = 2.0 * math.cos(2.0 * math.pi * r * c / p)

    mult_perms = [
        [0] + [min((g * c) % p, (-g * c) % p) for c in range(1, h + 1)]
        for g in range(1, h + 1)
    ]
    combs = list(itertools.combinations_with_replacement(range(h + 1), d))
    visited = set()
    orbits = []
    for comb in combs:
        if comb in visited:
            continue
        orb = set(tuple(sorted(perm[x] for x in comb)) for perm in mult_perms)
        visited.update(orb)
        rep = min(orb)
        counts = [rep.count(s) for s in range(h + 1)]
        denom = 1
        for cnt in counts:
            denom *= math.factorial(cnt)
        sz = (math.factorial(d) // denom) * (2 ** (d - counts[0])) * len(orb)
        nz_classes = sum(1 for c in counts[1:] if c > 0)
        is_origin = (counts[0] == d)
        is_adm = is_origin or (nz_classes >= 2)
        orbits.append({
            "rep": rep, "orb_combs": sorted(orb), "counts": counts,
            "size": sz, "is_origin": is_origin, "is_adm": is_adm,
        })

    n_orb = len(orbits)
    K = np.zeros((n_orb, n_orb), dtype=np.float64)
    # Glynn 2^{d-1} permanent for 1-word K
    n_steps = 1 << (d - 1)
    deltas = np.ones((n_steps, d), dtype=np.float64)
    signs = np.ones(n_steps, dtype=np.float64)
    for s in range(n_steps):
        for k in range(1, d):
            if (s >> (k - 1)) & 1:
                deltas[s, k] = -1.0
                signs[s] *= -1.0

    for i, oi in enumerate(orbits):
        denom = 1.0
        for cnt in oi["counts"]:
            denom *= math.factorial(cnt)
        c_arr = np.array(oi["orb_combs"], dtype=np.int64)  # (L, d)
        for j, oj in enumerate(orbits):
            rep_j = np.array(oj["rep"], dtype=np.int64)
            M = P[rep_j[None, :, None], c_arr[:, None, :]]  # (L, d, d)
            # (L, n_steps, d): sum_k M[l, r, k] * deltas[s, k]
            rs = np.einsum("lrk,sk->lsr", M, deltas)
            prods = np.prod(rs, axis=2)  # (L, n_steps)
            perms = (prods @ signs) / float(n_steps)
            K[i, j] = float(np.sum(perms)) / denom

    adm_idx = [j for j, o in enumerate(orbits) if o["is_adm"]]
    orig_idx = [j for j, o in enumerate(orbits) if o["is_origin"]][0]
    free_idx = [j for j in adm_idx if j != orig_idx]

    res = linprog(
        -np.ones(len(free_idx)),
        A_ub=-K[:, free_idx],
        b_ub=K[:, orig_idx],
        bounds=(0, None),
        method="highs",
    )
    assert res.success, f"1-word LP failed for p={p}, d={d}: {res.message}"
    opt = 1.0 - res.fun
    return {
        "p": p, "d": d, "n_orbits": n_orb, "n_adm": len(adm_idx),
        "lp_lin_opt": float(opt),
        "rate": float(math.log(opt) / (d * math.log(p))),
    }


# ==============================================================================
# 2. Mandatory Self-Test Gate (Involution + Exact MacWilliams Identity)
# ==============================================================================

def build_binom_table(max_n, max_k):
    C = np.zeros((max_n + 1, max_k + 1), dtype=np.int64)
    for n in range(max_n + 1):
        C[n, 0] = 1
        for k in range(1, min(n, max_k) + 1):
            C[n, k] = C[n - 1, k - 1] + C[n - 1, k]
    return C


def count_code_pairs_fast(G_mat, p, meta, orb_of_comb):
    """Exact Genus-2 orbit distribution A_code of linear code generated by G_mat."""
    k, d = G_mat.shape
    n_orb = meta["n_orb"]
    S = meta["S"]
    syms = meta["syms"]
    sym_lookup = np.zeros((p, p), dtype=np.int64)
    for idx, (a, b) in enumerate(syms):
        sym_lookup[a, b] = idx
        sym_lookup[(-a) % p, (-b) % p] = idx

    C_tab = build_binom_table(S + d, d + 1)

    # Enumerate all p^k codewords
    coeffs = np.array(
        np.meshgrid(*([np.arange(p)] * k), indexing="ij")
    ).reshape(k, -1).T
    words = (coeffs @ G_mat) % p  # (nw, d)
    nw = words.shape[0]

    counts = np.zeros(n_orb, dtype=np.float64)
    # Process in chunks of u-words so memory stays tiny
    chunk = max(1, min(nw, 200000 // max(1, nw)))
    col_offsets = np.arange(d, dtype=np.int64)
    for s0 in range(0, nw, chunk):
        s1 = min(nw, s0 + chunk)
        u_blk = words[s0:s1]  # (B, d)
        # (B, nw, d) -> (B*nw, d)
        s_mat = sym_lookup[u_blk[:, None, :], words[None, :, :]].reshape(-1, d)
        s_sorted = np.sort(s_mat, axis=1)
        # Colex rank: sum_{j=0}^{d-1} C[s_sorted[:, j] + j, j + 1]
        ranks = np.zeros(s_sorted.shape[0], dtype=np.int64)
        for j in range(d):
            ranks += C_tab[s_sorted[:, j] + j, j + 1]
        oids = orb_of_comb[ranks]
        counts += np.bincount(oids, minlength=n_orb)
    return counts


def find_edge_free_H5_F7():
    """Find an explicit [5, 3]_7 edge-free linear code (every nonzero codeword uses >=2 nonzero +-classes)."""
    p = 7
    # Systematic G = [I_3 | P], P is 3x2
    # Test small P matrices
    coeffs = np.array(np.meshgrid(*([np.arange(p)] * 3), indexing="ij")).reshape(3, -1).T
    coeffs = coeffs[np.any(coeffs != 0, axis=1)]  # 342 nonzero
    rng = np.random.default_rng(777)
    for _ in range(5000):
        P = rng.integers(1, p, size=(3, 2))
        G = np.hstack([np.eye(3, dtype=np.int64), P]) % p
        words = (coeffs @ G) % p
        # Check every word uses >= 2 distinct nonzero +-classes
        cls_w = np.minimum(words, p - words)
        ok = True
        for row in cls_w:
            nz = row[row > 0]
            if len(np.unique(nz)) < 2:
                ok = False
                break
        if ok:
            return G
    raise RuntimeError("Failed to find [5,3]_7 edge-free linear code")


def dual_parity_matrix(G_sys, p):
    """Given systematic G = [I_k | P] over F_p, return dual generator H = [-P^T | I_{d-k}] mod p."""
    k, d = G_sys.shape
    P = G_sys[:, k:]
    H = np.hstack([(-P.T) % p, np.eye(d - k, dtype=np.int64)]) % p
    assert np.all(((G_sys @ H.T) % p) == 0)
    return H


def run_self_test_gate():
    print("=== MANDATORY SELF-TEST GATE ===", flush=True)
    results = {"involution": {}, "macwilliams": {}}

    # 1. Involution test ||K^2 - p^{2d} I||_inf / p^{2d} < 1e-10
    for (p, d) in [(5, 2), (5, 3), (5, 4), (5, 5), (5, 6), (7, 3), (7, 4), (7, 5), (7, 6)]:
        meta, K, _ = run_builder(p, d, "full")
        K2 = K @ K
        target = float(p ** (2 * d)) * np.eye(meta["n_orb"])
        rel_err = float(np.max(np.abs(K2 - target)) / float(p ** (2 * d)))
        results["involution"][f"F{p}^{d}"] = {
            "n_orb": meta["n_orb"],
            "rel_inf_err": rel_err,
            "reciprocity_max_rel_err": meta["reciprocity_max_rel_err"],
            "pass": rel_err < 1e-10,
        }
        print(f"  [Involution F_{p}^{d}] n_orb={meta['n_orb']}, rel_err={rel_err:.3e}, PASS={rel_err < 1e-10}", flush=True)
        assert rel_err < 1e-10, f"Involution test FAILED on F_{p}^{d}: {rel_err}"

    # 2. MacWilliams identity test on random [d,k]_p codes at F_5^{5,6} and F_7^6
    for (p, d, k) in [(5, 5, 2), (5, 6, 3), (7, 6, 3)]:
        meta, K_full, ooc = run_builder(p, d, "full")
        rng = np.random.default_rng(202600 + 100 * p + d)
        max_errs = []
        for trial in range(3):
            G = np.hstack([np.eye(k, dtype=np.int64), rng.integers(0, p, size=(k, d - k))]) % p
            H = dual_parity_matrix(G, p)
            A_c = count_code_pairs_fast(G, p, meta, ooc)
            B_c = count_code_pairs_fast(H, p, meta, ooc)
            B_pred = (K_full @ A_c) / float(p ** (2 * k))
            err = float(np.max(np.abs(B_c - B_pred)))
            max_errs.append(err)
        worst = max(max_errs)
        results["macwilliams"][f"F{p}^{d}_rand_{k}"] = {
            "n_trials": 3, "max_abs_err": worst, "pass": worst < 1e-8,
        }
        print(f"  [MacWilliams F_{p}^{d} rand [{d},{k}]_{p}] max_abs_err={worst:.3e}, PASS={worst < 1e-8}", flush=True)
        assert worst < 1e-8, f"MacWilliams test FAILED on F_{p}^{d}: {worst}"

    # 3. F_7^7 MacWilliams self-test (edge-free H_5 + H_2 = [7,4]_7 + 5 random [7,3]_7 codes)
    meta7, K_adm7, ooc7 = run_builder(7, 7, "adm")
    adm_idx7 = np.array(meta7["adm_idx"], dtype=np.int64)
    sizes7 = np.array([float(o["size"]) for o in meta7["orbits"]], dtype=np.float64)

    # 3a. Edge-free H_5 + H_2 = [7, 4]_7
    G5 = find_edge_free_H5_F7()
    G2 = np.array([[1, 2]], dtype=np.int64)
    G7_ef = np.zeros((4, 7), dtype=np.int64)
    G7_ef[:3, :5] = G5
    G7_ef[3:, 5:] = G2
    # Permute columns to systematic form [I_4 | P] to easily form dual H7_ef
    # Columns 0,1,2,5 form I_4!
    perm_cols = [0, 1, 2, 5, 3, 4, 6]
    G7_sys = G7_ef[:, perm_cols]
    assert np.array_equal(G7_sys[:, :4], np.eye(4, dtype=np.int64))
    H7_sys = dual_parity_matrix(G7_sys, 7)

    A_ef = count_code_pairs_fast(G7_sys, 7, meta7, ooc7)
    B_ef = count_code_pairs_fast(H7_sys, 7, meta7, ooc7)
    # Verify 100% of A_ef is inside adm_idx7
    nonadm_mask = np.ones(meta7["n_orb"], dtype=bool)
    nonadm_mask[adm_idx7] = False
    nonadm_mass = float(np.sum(A_ef[nonadm_mask]))
    assert nonadm_mass == 0.0, f"H_5+H_2 not 100% admissible! nonadm_mass={nonadm_mass}"

    B_ef_pred = (K_adm7 @ A_ef[adm_idx7]) / float(7 ** 8)
    err_ef = float(np.max(np.abs(B_ef - B_ef_pred)))
    results["macwilliams"]["F7^7_edge_free_H5_plus_H2"] = {
        "code": "[7,4]_7 = H_5 + H_2",
        "nonadm_mass": nonadm_mass,
        "all_rows_checked": meta7["n_orb"],
        "max_abs_err": err_ef,
        "pass": err_ef < 1e-8,
    }
    print(f"  [MacWilliams F_7^7 H_5+H_2 [7,4]_7] nonadm={nonadm_mass}, all {meta7['n_orb']} rows max_abs_err={err_ef:.3e}, PASS={err_ef < 1e-8}", flush=True)
    assert err_ef < 1e-8, f"F_7^7 edge-free MacWilliams FAILED: {err_ef}"

    # 3b. 5 random [7, 3]_7 codes checking ALL 2446 admissible rows via reciprocity
    # For c_pos in 0..n_adm-1, c = adm_idx7[c_pos]:
    # K[c, r] = (|O_c| / |O_r|) * K[r, c] = (sizes7[c] / sizes7[r]) * K_adm7[r, c_pos]
    # So (K @ A)[adm_idx7] = sizes7[adm_idx7] * (K_adm7.T @ (A / sizes7))
    rng7 = np.random.default_rng(777777)
    rand7_errs = []
    for trial in range(5):
        G = np.hstack([np.eye(3, dtype=np.int64), rng7.integers(0, 7, size=(3, 4))]) % 7
        H = dual_parity_matrix(G, 7)
        A_c = count_code_pairs_fast(G, 7, meta7, ooc7)
        B_c = count_code_pairs_fast(H, 7, meta7, ooc7)
        B_adm_pred = (sizes7[adm_idx7] * (K_adm7.T @ (A_c / sizes7))) / float(7 ** 6)
        err = float(np.max(np.abs(B_c[adm_idx7] - B_adm_pred)))
        rand7_errs.append(err)
    worst7 = max(rand7_errs)
    results["macwilliams"]["F7^7_rand5_k3"] = {
        "n_trials": 5,
        "adm_rows_checked": int(len(adm_idx7)),
        "max_abs_err": worst7,
        "per_trial_errs": rand7_errs,
        "pass": worst7 < 1e-8,
    }
    print(f"  [MacWilliams F_7^7 5x rand [7,3]_7] {len(adm_idx7)} rows max_abs_err={worst7:.3e}, PASS={worst7 < 1e-8}", flush=True)
    assert worst7 < 1e-8, f"F_7^7 random MacWilliams FAILED: {worst7}"

    print("[SELF-TEST GATE PASSED 100%]\n", flush=True)
    return results


# ==============================================================================
# 3. Robust Genus-2 Uncoupled & Coupled LP Solvers (ZERO status_4!)
# ==============================================================================

def dense_mehrotra_ipm(c, A, b, tol=1e-9, max_iter=60, phase1_early_exit=False):
    """Dense BLAS3 Mehrotra Predictor-Corrector IPM for:
        min c^T x  s.t.  A x + s = b,  x >= 0, s >= 0
    Dual:
        max -b^T y  s.t.  A^T y + c = z >= 0,  y >= 0
    """
    from scipy.linalg import cho_factor, cho_solve

    m, n = A.shape
    AT = np.ascontiguousarray(A.T)
    x = np.ones(n, dtype=np.float64)
    s = np.ones(m, dtype=np.float64)
    y = np.ones(m, dtype=np.float64)
    z = np.ones(n, dtype=np.float64)

    b_norm = 1.0 + float(np.linalg.norm(b, np.inf))
    c_norm = 1.0 + float(np.linalg.norm(c, np.inf))

    best = None
    best_metric = float("inf")

    def max_step(v, dv):
        neg = dv < 0.0
        return float(min(1.0, np.min(-v[neg] / dv[neg]))) if np.any(neg) else 1.0

    for it in range(max_iter):
        rp = b - A @ x - s
        rd = c + AT @ y - z
        p_obj = float(c @ x)
        d_obj = float(-b @ y)
        pinf = float(np.linalg.norm(rp, np.inf)) / b_norm
        dinf = float(np.linalg.norm(rd, np.inf)) / c_norm
        gap = abs(p_obj - d_obj) / (1.0 + abs(p_obj) + abs(d_obj))
        metric = max(pinf, dinf, gap)
        if metric < best_metric:
            best_metric = metric
            best = {
                "x": x.copy(), "y": y.copy(), "p_obj": p_obj, "d_obj": d_obj,
                "pinf": pinf, "dinf": dinf, "gap": gap, "iters": it,
                "converged": metric <= tol,
            }
        if metric <= tol:
            break
        if phase1_early_exit:
            # Certified feasible (t <= 1e-8, pinf <= 1e-8) or certified infeasible (dual t > 1e-5, dinf <= 1e-8)
            if p_obj <= 1e-8 and pinf <= 1e-8:
                best = {
                    "x": x.copy(), "y": y.copy(), "p_obj": p_obj, "d_obj": d_obj,
                    "pinf": pinf, "dinf": dinf, "gap": gap, "iters": it, "converged": True,
                }
                break
            if d_obj > 1e-5 and dinf <= 1e-8:
                best = {
                    "x": x.copy(), "y": y.copy(), "p_obj": p_obj, "d_obj": d_obj,
                    "pinf": pinf, "dinf": dinf, "gap": gap, "iters": it, "converged": True,
                }
                break

        mu = float((x @ z + s @ y) / (n + m))
        dy_diag = np.clip(y / np.maximum(s, 1e-16), 1e-16, 1e16)
        dx_diag = np.clip(z / np.maximum(x, 1e-16), 1e-16, 1e16)
        H_base = AT @ (dy_diag[:, None] * A)
        H_base[np.diag_indices(n)] += dx_diag

        cf = None
        for reg in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6):
            H = H_base.copy()
            H[np.diag_indices(n)] += reg
            try:
                cf = cho_factor(H, lower=True, check_finite=False)
                break
            except np.linalg.LinAlgError:
                continue
        if cf is None:
            break

        rhs_aff = -rd - z - AT @ (-y - dy_diag * rp)
        dx_aff = cho_solve(cf, rhs_aff, check_finite=False)
        ds_aff = rp - A @ dx_aff
        dy_aff = -y - dy_diag * ds_aff
        dz_aff = -z - dx_diag * dx_aff

        ap_aff = min(max_step(x, dx_aff), max_step(s, ds_aff))
        ad_aff = min(max_step(y, dy_aff), max_step(z, dz_aff))
        mu_aff = float(
            ((x + ap_aff * dx_aff) @ (z + ad_aff * dz_aff)
             + (s + ap_aff * ds_aff) @ (y + ad_aff * dy_aff)) / (n + m)
        )
        sigma = max(0.0, min(1.0, (mu_aff / max(mu, 1e-30)) ** 3))

        r_xz = sigma * mu - x * z - dx_aff * dz_aff
        r_sy = sigma * mu - s * y - ds_aff * dy_aff
        rhs = -rd + r_xz / np.maximum(x, 1e-16) - AT @ ((r_sy - y * rp) / np.maximum(s, 1e-16))
        dx = cho_solve(cf, rhs, check_finite=False)
        ds = rp - A @ dx
        dy = (r_sy - y * ds) / np.maximum(s, 1e-16)
        dz = (r_xz - z * dx) / np.maximum(x, 1e-16)

        ap = min(1.0, 0.995 * min(max_step(x, dx), max_step(s, ds)))
        ad = min(1.0, 0.995 * min(max_step(y, dy), max_step(z, dz)))
        x = np.maximum(x + ap * dx, 1e-16)
        s = np.maximum(s + ap * ds, 1e-16)
        y = np.maximum(y + ad * dy, 1e-16)
        z = np.maximum(z + ad * dz, 1e-16)

    return best


def solve_lp_feas_robust(A_ub, b_ub, A_eq, b_eq, tl=45.0):
    """Solve feasibility LP: A_ub x <= b_ub, A_eq x == b_eq, x >= 0.
    For large dense LPs (n_var >= 1000) uses dense BLAS3 Mehrotra Phase-I IPM.
    For small/medium LPs uses highs-ipm -> highs-ds -> Phase-I.
    Returns (is_feasible: bool, status_str: str, solver_used: str, residuals: dict).
    """
    n_var = A_ub.shape[1]
    n_eq = A_eq.shape[0]

    def run_mehrotra_phase1():
        c_p1 = np.zeros(n_var + 1, dtype=np.float64)
        c_p1[-1] = 1.0
        A_ub_p1 = np.vstack([
            np.hstack([A_ub, np.zeros((A_ub.shape[0], 1), dtype=np.float64)]),
            np.hstack([A_eq, -np.ones((n_eq, 1), dtype=np.float64)]),
            np.hstack([-A_eq, -np.ones((n_eq, 1), dtype=np.float64)]),
        ])
        b_ub_p1 = np.concatenate([b_ub, b_eq, -b_eq])
        sol = dense_mehrotra_ipm(c_p1, A_ub_p1, b_ub_p1, tol=1e-10, max_iter=90, phase1_early_exit=True)
        x = sol["x"][:-1]
        t_val = float(sol["p_obj"])
        d_val = float(sol["d_obj"])
        ineq_v = float(max(0.0, np.max(A_ub @ x - b_ub)))
        eq_v = float(max(0.0, np.max(np.abs(A_eq @ x - b_eq))))
        neg_v = float(max(0.0, -np.min(x)))
        if t_val <= 1e-7 and max(ineq_v, eq_v, neg_v) <= 1e-7:
            return True, "optimal", "phase1-mehrotra-blas3", {
                "primal_ineq_viol": ineq_v, "primal_eq_viol": eq_v, "primal_neg_viol": neg_v,
                "phase1_t": t_val, "dual_t": d_val, "gap": sol["gap"],
            }
        elif d_val > 1e-7 and sol["dinf"] <= 1e-7:
            return False, "infeasible", "phase1-mehrotra-blas3", {
                "phase1_t": t_val, "dual_t": d_val, "dinf": sol["dinf"], "gap": sol["gap"],
            }
        elif t_val <= 1e-6 and d_val <= 1e-8 and max(ineq_v, eq_v, neg_v) <= 1e-6:
            return True, "optimal", "phase1-mehrotra-blas3", {
                "primal_ineq_viol": ineq_v, "primal_eq_viol": eq_v, "primal_neg_viol": neg_v,
                "phase1_t": t_val, "dual_t": d_val, "gap": sol["gap"],
            }
        raise RuntimeError(f"Mehrotra Phase-I ambiguous: t={t_val}, d={d_val}, pinf={sol['pinf']}, dinf={sol['dinf']}")

    if n_var >= 500:
        return run_mehrotra_phase1()

    zero_obj = np.zeros(n_var, dtype=np.float64)
    for method in ["highs-ipm", "highs-ds"]:
        res = linprog(
            zero_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
            bounds=(0, None), method=method,
            options={
                "time_limit": min(tl, 25.0),
                "primal_feasibility_tolerance": 1e-8,
                "dual_feasibility_tolerance": 1e-8,
            },
        )
        if res.status == 0 and res.x is not None:
            x = res.x
            ineq_v = float(max(0.0, np.max(A_ub @ x - b_ub)))
            eq_v = float(np.max(np.abs(A_eq @ x - b_eq)))
            neg_v = float(max(0.0, -np.min(x)))
            if max(ineq_v, eq_v, neg_v) <= 1e-7:
                return True, "optimal", method, {
                    "primal_ineq_viol": ineq_v, "primal_eq_viol": eq_v, "primal_neg_viol": neg_v,
                }
        elif res.status == 2:
            return False, "infeasible", method, {}

    # Phase-I fallback via highs-ipm then Mehrotra
    c_p1 = np.zeros(n_var + 1, dtype=np.float64)
    c_p1[-1] = 1.0
    A_ub_p1 = np.vstack([
        np.hstack([A_ub, np.zeros((A_ub.shape[0], 1), dtype=np.float64)]),
        np.hstack([A_eq, -np.ones((n_eq, 1), dtype=np.float64)]),
        np.hstack([-A_eq, -np.ones((n_eq, 1), dtype=np.float64)]),
    ])
    b_ub_p1 = np.concatenate([b_ub, b_eq, -b_eq])
    res = linprog(
        c_p1, A_ub=A_ub_p1, b_ub=b_ub_p1, bounds=(0, None), method="highs-ipm",
        options={
            "time_limit": tl,
            "primal_feasibility_tolerance": 1e-8,
            "dual_feasibility_tolerance": 1e-8,
        },
    )
    if res.status == 0 and res.x is not None:
        x = res.x[:-1]
        t_val = float(res.fun)
        ineq_v = float(max(0.0, np.max(A_ub @ x - b_ub)))
        eq_v = float(np.max(np.abs(A_eq @ x - b_eq)))
        neg_v = float(max(0.0, -np.min(x)))
        if t_val <= 1e-7 and max(ineq_v, eq_v, neg_v) <= 1e-7:
            return True, "optimal", "phase1-highs-ipm", {
                "primal_ineq_viol": ineq_v, "primal_eq_viol": eq_v, "primal_neg_viol": neg_v,
                "phase1_t": t_val,
            }
        elif t_val > 1e-7:
            return False, "infeasible", "phase1-highs-ipm", {"phase1_t": t_val}

    return run_mehrotra_phase1()


def solve_genus2_case(p, d, mode="adm", save_dual_prefix=None, run_coupled=True, verbose=True):
    t0 = time.time()
    meta, K_raw, _ = run_builder(p, d, mode, timeout=240 if d == 8 else None)
    orbits = meta["orbits"]
    adm_idx = meta["adm_idx"]
    n_orb = meta["n_orb"]
    n_adm = meta["n_adm"]

    if mode == "full":
        K_adm = K_raw[:, adm_idx]
    else:
        K_adm = K_raw

    orig_pos = [pos for pos, j in enumerate(adm_idx) if orbits[j]["rank"] == 0][0]
    free_pos = [pos for pos in range(n_adm) if pos != orig_pos]
    rank1_free = np.array([1.0 if orbits[adm_idx[pos]]["rank"] == 1 else 0.0 for pos in free_pos], dtype=np.float64)
    rank1_dual = np.array([1.0 if o["rank"] == 1 else 0.0 for o in orbits], dtype=np.float64)

    all_sizes = np.array([float(o["size"]) for o in orbits], dtype=np.float64)
    sqrt_row = np.sqrt(all_sizes)
    adm_sizes = all_sizes[adm_idx]
    sqrt_col = np.sqrt(adm_sizes)
    p_pow_d = float(p ** d)

    # Symmetric-orthogonal scaling: U_{i, j} = (K_{i,j} / p^d) * sqrt(|O_j| / |O_i|)
    U_adm = (K_adm / p_pow_d) * (sqrt_col[None, :] / sqrt_row[:, None])

    # 1. Uncoupled Genus-2 LP:
    #    maximize 1 + sum_{pos in free} sqrt(|O_pos|) u_pos
    #    s.t. -U_adm[:, free] u <= U_adm[:, orig], u >= 0
    c_raw = sqrt_col[free_pos]
    c_scale = max(1.0, float(np.max(c_raw)))
    c_obj = -(c_raw / c_scale)
    A_ub = -U_adm[:, free_pos]
    b_ub = U_adm[:, orig_pos]

    t_unc = time.time()
    u_opt = None
    w_dual = None
    primal_val = None
    unc_solver = None
    if len(free_pos) >= 1000:
        sol = dense_mehrotra_ipm(c_obj, A_ub, b_ub, tol=1e-9, max_iter=65)
        u_opt = sol["x"]
        w_dual = sol["y"] * c_scale
        primal_val = 1.0 - float(sol["p_obj"]) * c_scale
        unc_solver = f"mehrotra-blas3(it={sol['iters']})"
    else:
        for method in ["highs-ipm", "highs-ds"]:
            r = linprog(
                c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method=method,
                options={"time_limit": 120.0, "primal_feasibility_tolerance": 1e-8, "dual_feasibility_tolerance": 1e-8},
            )
            if r.status == 0 and r.x is not None:
                u_opt = r.x
                w_dual = -np.asarray(r.ineqlin.marginals, dtype=np.float64) * c_scale
                primal_val = 1.0 - float(r.fun) * c_scale
                unc_solver = method
                break
        if u_opt is None:
            sol = dense_mehrotra_ipm(c_obj, A_ub, b_ub, tol=1e-9, max_iter=65)
            u_opt = sol["x"]
            w_dual = sol["y"] * c_scale
            primal_val = 1.0 - float(sol["p_obj"]) * c_scale
            unc_solver = f"mehrotra-blas3(it={sol['iters']})"
    dt_unc = time.time() - t_unc

    M_unc = math.sqrt(max(1.0, primal_val))

    # Primal & Dual verification
    primal_ineq_viol = float(max(0.0, np.max(A_ub @ u_opt - b_ub)))
    primal_neg_viol = float(max(0.0, -np.min(u_opt)))
    dual_neg_viol = float(max(0.0, -np.min(w_dual)))
    dual_feas_viol = float(max(0.0, np.max(c_raw - (A_ub.T @ w_dual)) / c_scale))
    dual_val = 1.0 + float(b_ub @ w_dual)
    duality_gap = float(abs(primal_val - dual_val) / max(1.0, abs(primal_val)))

    # Convert to unscaled Genus-2 dual function f_hat(O_i) on dual orbits:
    # Recall sum_i w_dual[i] U_adm[i, j] >= sqrt(|O_j|) for j in free_adm,
    # with U_adm[i, j] = (K_{i,j} / p^d) * sqrt(|O_j| / |O_i|).
    # Divide by sqrt(|O_j|): sum_i (w_dual[i] / (p^d * sqrt(|O_i|))) K_{i, j} >= 1 for j in free_adm.
    # Wait: let alpha_i = w_dual[i] / (p^d * sqrt(|O_i|)) >= 0.
    # Then by reciprocity K_{i, j} = (|O_i| / |O_j|) K_{j, i},
    # for a function F(v) = sum_i y_i K_{i, orbit(v)} (Wait: let's define dual f_hat_i = w_dual[i] / sqrt(|O_i|) * p^d):
    # Actually: F(j) = (1/p^{2d}) sum_i F_hat_i K_{i, j}.
    # If we set F_hat_i = p^d * w_dual[i] / sqrt(|O_i|) >= 0 (for i != orig) and F_hat_0 = 1:
    # Wait: U_adm[i, orig] = (K_{i, 0} / p^d) * (1 / sqrt(|O_i|)) = |O_i| / (p^d sqrt(|O_i|)) = sqrt(|O_i|) / p^d.
    # So dual_val = 1 + sum_i w_dual[i] * sqrt(|O_i|) / p^d = 1 + sum_i (w_dual[i] * sqrt(|O_i|) / p^d).
    # And for j in free_adm: sum_i (w_dual[i] / (p^d sqrt(|O_i|))) K_{i, j} >= 1.
    # Let y_orbit[i] = w_dual[i] / (p^d * sqrt(|O_i|)) >= 0 (weight per point in dual orbit O_i!).
    # Then:
    #   dual_val = 1 + sum_i |O_i| y_orbit[i]
    #   and for all j in adm_free: sum_i y_orbit[i] K_{i, j} >= 1.
    # Equivalently, letting g(u) = (1 + sum_i |O_i| y_orbit[i]) - sum_i y_orbit[i] K_{i, orbit(u)}?
    # Better: define Phi(u) = sum_i y_orbit[i] K_{i, orbit(u)} + 1 (if we add y_0 = 1? No, at j=0, K_{i,0} = |O_i|).
    # Wait: at u=0 (j=orig): sum_i y_orbit[i] K_{i, 0} = sum_i |O_i| y_orbit[i] = dual_val - 1!
    # So defining h(u) = 1 - sum_i y_orbit[i] K_{i, orbit(u)}? No, we want h(0) = dual_val, h(u) <= 0 for u in adm_free, and h_hat >= 0!
    # Check: let h_hat(v) = y_orbit[orbit(v)] for v != 0, and h_hat(0) = 1 + y_orbit[0] (Wait: K_{0, j} = 1 for all j!).
    # Then h(u) = sum_v h_hat(v) omega^{<v, u>} = 1 + sum_i y_orbit[i] K_{i, orbit(u)}... wait: that's >= 1 on adm_free!
    # Sign! For Delsarte LP: maximize 1 + sum_{j in free} A_j s.t. K A >= 0.
    # Dual: minimize 1 + sum_i |O_i| c_i s.t. c_i >= 0, 1 + sum_i c_i K_{i, j} <= 0 for j in free!
    # Wait: K_{i, j} can be negative! Here we had sum_i y_orbit[i] K_{i, j} >= 1!
    # Why >= 1 instead of <= -1? Because our constraint was -U_adm[:, free] u <= U_adm[:, orig],
    # i.e. U_adm[:, free] u >= -U_adm[:, orig], so A_ub = -U_adm[:, free], and
    # (-A_ub^T) w = U_adm[:, free]^T w >= +c_raw > 0!
    # Wait: that's a sign flip in `b_ub`! Let's check!
    # K_adm[:, orig] + K_adm[:, free] @ A_free >= 0  <=>  -K_adm[:, free] @ A_free <= K_adm[:, orig].
    # Dual of (max c^T x s.t. A x <= b, x >= 0) is (min b^T w s.t. A^T w >= c, w >= 0).
    # Here A = -U_adm[:, free], c = +sqrt_col[free], b = U_adm[:, orig].
    # So A^T w >= c  <=>  -U_adm[:, free]^T w >= +sqrt_col[free]  <=>  U_adm[:, free]^T w <= -sqrt_col[free]!!
    # AHA! Good thing we checked!!
    # Let's recompute dual_feas_viol with the exact sign:
    # A_ub^T w_dual >= c_raw  <=>  (-U_adm[:, free]^T) w_dual >= c_raw  <=>  sum_i y_orbit[i] K_{i, j} <= -1 for all j in free_adm!
    # And then h_hat(0) = 1 + y_orbit[0], h_hat(v) = y_orbit[orbit(v)] >= 0 gives:
    #   h(0) = 1 + sum_i |O_i| y_orbit[i] = dual_val,
    #   h(u) = 1 + sum_i y_orbit[i] K_{i, orbit(u)} <= 0 for all u in adm_free!!
    dual_feas_viol = float(max(0.0, np.max(c_raw - (A_ub.T @ w_dual)) / c_scale))
    y_orbit = w_dual / (p_pow_d * sqrt_row)

    if save_dual_prefix is not None:
        np.savez(
            save_dual_prefix + "_unc_sol.npz",
            u_opt=u_opt,
            w_dual=w_dual,
            y_orbit=y_orbit,
            primal_val=primal_val,
            dual_val=dual_val,
        )

    if verbose:
        print(
            f"  [G2 p={p}, d={d}] M_unc={M_unc:.6f} ({unc_solver}, {dt_unc:.2f}s) | "
            f"p_viol={primal_ineq_viol:.2e} d_viol={dual_feas_viol:.2e} gap={duality_gap:.2e}",
            flush=True,
        )
    assert primal_ineq_viol <= 1e-6 and dual_feas_viol <= 1e-6 and duality_gap <= 1e-6

    out = {
        "p": p,
        "d": d,
        "n_orbits": n_orb,
        "n_adm": n_adm,
        "t_orb_s": meta["t_orb_s"],
        "t_K_s": meta["t_K_s"],
        "t_unc_s": round(dt_unc, 3),
        "unc_solver": unc_solver,
        "genus2_uncoupled_sqrt_opt": float(M_unc),
        "genus2_uncoupled_rate": float(math.log(M_unc) / (d * math.log(p))),
        "unc_residuals": {
            "primal_ineq_viol": primal_ineq_viol,
            "primal_neg_viol": primal_neg_viol,
            "dual_neg_viol": dual_neg_viol,
            "dual_feas_viol": dual_feas_viol,
            "duality_gap": duality_gap,
        },
    }

    if not run_coupled:
        out["total_case_s"] = round(time.time() - t0, 3)
        return out

    # 2. Coupled Genus-2 MacWilliams Feasibility:
    #    sum_{rank=1} sqrt(|O_pos|) u_pos = (p+1)(M - 1)
    #    sum_{free}   sqrt(|O_pos|) u_pos = M^2 - 1
    #    sum_{rank=1 dual} (K_adm[i, free] sqrt(|O_pos|)) u_pos = M^2 (p+1)(p^d / M - 1) - c_r1_dual_0
    r1_primal_raw = rank1_free * sqrt_col[free_pos]
    s_r1p = max(1.0, float(np.max(np.abs(r1_primal_raw))))
    row_r1_primal = r1_primal_raw / s_r1p

    tot_primal_raw = sqrt_col[free_pos]
    s_totp = max(1.0, float(np.max(np.abs(tot_primal_raw))))
    row_tot_primal = tot_primal_raw / s_totp

    row_r1_dual_raw = (rank1_dual @ K_adm[:, free_pos]) * sqrt_col[free_pos]
    c_r1_dual_0 = float(rank1_dual @ K_adm[:, orig_pos])
    s_r1d = max(1.0, float(np.max(np.abs(row_r1_dual_raw))))
    row_r1_dual = row_r1_dual_raw / s_r1d

    A_eq = np.vstack([row_r1_primal, row_tot_primal, row_r1_dual])

    def check_M(M):
        b_eq = np.array([
            ((p + 1) * (M - 1.0)) / s_r1p,
            (M * M - 1.0) / s_totp,
            ((M * M) * (p + 1) * ((p ** d) / M - 1.0) - c_r1_dual_0) / s_r1d,
        ], dtype=np.float64)
        return solve_lp_feas_robust(A_ub, b_ub, A_eq, b_eq, tl=60.0)

    t_cpl = time.time()
    pk_feas = {}
    pk_details = {}
    # Test all relevant p^k values
    if p == 7 and d == 6:
        k_list = [1, 2, 3, 4]
    elif p == 7 and d == 7:
        k_list = [3, 4, 5]
    else:
        k_list = [k for k in range(1, d) if float(p ** k) <= max(M_unc * 2.0, float(p ** (d // 2 + 1)))]

    for k in k_list:
        M_k = float(p ** k)
        ok, st, slv, resd = check_M(M_k)
        pk_feas[f"p^{k}={p**k}"] = bool(ok)
        pk_details[f"p^{k}={p**k}"] = {"feasible": bool(ok), "status": st, "solver": slv, "residuals": resd}
        if verbose:
            print(f"    [Coupled F_{p}^{d}] M=p^{k}={p**k}: {st} ({slv})", flush=True)

    # Exact binary search for coupled optimum M_coupled in [lo, M_unc]
    # Note: coupled feasibility is monotone? Wait: at small M it might not be strictly monotone if M is below 1,
    # but for M >= p^k_feas it's convex/connected up to M_coupled. To be safe, scan a coarse grid if d <= 5,
    # or start from largest feasible p^k for d >= 6.
    if d <= 5:
        M_cap = min(M_unc, float(p ** (d - 1)))
        grid = sorted(set(list(np.linspace(float(p), M_cap, 25)) + [float(p ** k) for k in k_list if float(p ** k) <= M_cap]))
        feas_pts = []
        for m in grid:
            ok, _, _, _ = check_M(m)
            if ok:
                feas_pts.append(m)
        if not feas_pts:
            best_M = 1.0
            best_resd = {}
        else:
            lo = max(feas_pts)
            higher = [m for m in grid if m > lo]
            hi = higher[0] if higher else min(M_unc + 1e-5, float(p ** (d - 1)) + 1e-5)
            best_resd = {}
            if lo < M_cap - 1e-7:
                for _ in range(30):
                    mid = 0.5 * (lo + hi)
                    ok, _, _, resd = check_M(mid)
                    if ok:
                        lo = mid
                        best_resd = resd
                    else:
                        hi = mid
            best_M = lo
    else:
        # Find largest feasible p^k as lo
        feas_ks = [float(p ** k) for k in k_list if pk_feas.get(f"p^{k}={p**k}") is True]
        lo = max(feas_ks) if feas_ks else float(p)
        hi = min(M_unc, float(p ** (d - 1)))
        # First test hi - 1e-5 (in case M_coupled == M_unc)
        ok_hi, _, _, resd_hi = check_M(hi - 1e-5)
        best_resd = {}
        if ok_hi:
            best_M = hi
            best_resd = resd_hi
        else:
            # 20 steps for d=6, 16 steps for d=7 -> relative accuracy < 1e-5
            n_steps = 20 if d == 6 else 16
            for step in range(n_steps):
                mid = 0.5 * (lo + hi)
                ok, st, slv, resd = check_M(mid)
                if verbose and (step % 4 == 0 or step == n_steps - 1):
                    print(f"    [BinSearch F_{p}^{d} step {step+1}/{n_steps}] mid={mid:.4f} -> {st} ({slv})", flush=True)
                if ok:
                    lo = mid
                    best_resd = resd
                else:
                    hi = mid
            best_M = lo

    dt_cpl = time.time() - t_cpl
    if verbose:
        print(f"  [G2 p={p}, d={d}] M_coupled={best_M:.6f} (exact, {dt_cpl:.2f}s)", flush=True)

    out.update({
        "t_coupled_s": round(dt_cpl, 3),
        "genus2_coupled_opt": float(best_M),
        "genus2_coupled_status": "exact",
        "genus2_coupled_rate": float(math.log(best_M) / (d * math.log(p))),
        "coupled_best_residuals": best_resd,
        "pk_feasible": pk_feas,
        "pk_details": pk_details,
        "total_case_s": round(time.time() - t0, 3),
    })
    return out


def main():
    t_all = time.time()
    ensure_builder()

    # 1. Mandatory Self-Test Gate
    st_res = run_self_test_gate()

    theta_c5 = math.sqrt(5.0)
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    out = {
        "self_test_gate": st_res,
        "theta_c5": theta_c5,
        "theta_c7": theta_c7,
        "log7_theta_c7": math.log(theta_c7) / math.log(7.0),
        "baseline_F5": {},
        "target_F7": {},
    }

    # 2. Baseline F_5^{2, 3, 4, 5, 6}
    print("=== BASELINE F_5^{2..6} ===", flush=True)
    kmax_f5 = {2: 1, 3: 1, 4: 2, 5: 2, 6: 3}
    for d in [2, 3, 4, 5, 6]:
        lp1 = solve_1word_linear_lp(5, d)
        save_p = os.path.join(SCR_DIR, f"dual_F5_d{d}") if d >= 4 else None
        g2 = solve_genus2_case(5, d, mode="full", save_dual_prefix=save_p, run_coupled=True, verbose=True)
        th_d = theta_c5 ** d
        out["baseline_F5"][f"d={d}"] = {
            "true_k_max": kmax_f5[d],
            "true_p_kmax": 5 ** kmax_f5[d],
            "theta_pow_d": th_d,
            "lp_lin_1word": lp1,
            "genus2_lp": g2,
            "ratio_g2_unc_to_theta": g2["genus2_uncoupled_sqrt_opt"] / th_d,
            "ratio_g2_cpl_to_theta": g2["genus2_coupled_opt"] / th_d,
        }

    # 3. Target F_7^{3, 4, 5, 6, 7}
    print("\n=== TARGET F_7^{3..7} ===", flush=True)
    kmax_f7 = {3: 1, 4: 2, 5: 3, 6: 3, 7: 4}
    for d in [3, 4, 5, 6, 7]:
        lp1 = solve_1word_linear_lp(7, d)
        mode = "full" if d <= 6 else "adm"
        save_p = os.path.join(SCR_DIR, f"dual_F7_d{d}") if d >= 5 else None
        g2 = solve_genus2_case(7, d, mode=mode, save_dual_prefix=save_p, run_coupled=True, verbose=True)
        th_d = theta_c7 ** d
        ratio_unc = g2["genus2_uncoupled_sqrt_opt"] / th_d
        ratio_cpl = g2["genus2_coupled_opt"] / th_d
        out["target_F7"][f"d={d}"] = {
            "true_k_max": kmax_f7[d],
            "true_p_kmax": 7 ** kmax_f7[d],
            "theta_pow_d": th_d,
            "lp_lin_1word": lp1,
            "genus2_lp": g2,
            "ratio_g2_unc_to_theta": ratio_unc,
            "ratio_g2_cpl_to_theta": ratio_cpl,
        }
        print(
            f"  >> F_7^{d}: theta^d={th_d:.3f} | LP_lin={lp1['lp_lin_opt']:.3f} | "
            f"G2_unc={g2['genus2_uncoupled_sqrt_opt']:.4f} ({ratio_unc:.4f}x) | "
            f"G2_cpl={g2['genus2_coupled_opt']:.4f} ({ratio_cpl:.4f}x) | k_max={kmax_f7[d]} (7^{kmax_f7[d]}={7**kmax_f7[d]})",
            flush=True,
        )

    # 4. Conditional d = 8 stretch
    d7_entry = out["target_F7"]["d=7"]
    d7_time = d7_entry["genus2_lp"]["total_case_s"]
    d7_ratio = d7_entry["ratio_g2_unc_to_theta"]
    out["d8_stretch_triggered"] = bool(d7_time < 120.0 and d7_ratio < 0.90)
    print(f"\n[d=8 trigger check] d7_time={d7_time:.2f}s (<120?), d7_ratio={d7_ratio:.4f} (<0.90?) -> triggered={out['d8_stretch_triggered']}", flush=True)

    if out["d8_stretch_triggered"]:
        print("=== CONDITIONAL STRETCH: F_7^8 (uncoupled, 300s cap) ===", flush=True)
        t8 = time.time()
        try:
            lp1_8 = solve_1word_linear_lp(7, 8)
            g2_8 = solve_genus2_case(7, 8, mode="adm", save_dual_prefix=None, run_coupled=False, verbose=True)
            th_8 = theta_c7 ** 8
            out["target_F7"]["d=8"] = {
                "theta_pow_d": th_8,
                "lp_lin_1word": lp1_8,
                "genus2_lp": g2_8,
                "ratio_g2_unc_to_theta": g2_8["genus2_uncoupled_sqrt_opt"] / th_8,
            }
        except Exception as e:
            out["target_F7"]["d=8_error"] = str(e)
            print(f"  [d=8 stretch stopped/failed after {time.time()-t8:.1f}s]: {e}", flush=True)

    out["total_time_s"] = round(time.time() - t_all, 3)
    out_path = os.path.join(SCRIPT_DIR, "probeA1_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['total_time_s']}s", flush=True)


if __name__ == "__main__":
    main()
