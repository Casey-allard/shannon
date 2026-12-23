#!/usr/bin/env python3
"""Chunk 27 Alpha: Galois-Unit AM-GM + Lovasz Coupling Floor & d=5 Matrix-Free Q_5=0.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-26/).

  - Part A: Exact Type-1 ((5^d - 2*3^d + 1)/2) and Type-2 ((3^d - 1)/2) Galois orbits for d=2..5;
            exact algebraic-integer norm N(O) = |F(xi)|^2 |F(2xi)|^2 |F(3xi)|^2 in Z_{>=0} on
            C_7^2_opt_10, C_7^3_M33, C_7^4_M108, C_7^5_M367 (histograms N=0, 1, 2..10, >10);
            exact Lovasz spectral defect sum_{B0_nz} K_Lov(xi)|F(xi)|^2 == 7^d M (1 - M/vt^d);
            analytic AM-GM + Lovasz coupling floor optimized over tau > 0 (both blind Parseval
            and actual shadow energy); and empirical E[N(O)^{1/3}] on Type-1/Type-2 orbits.
  - Part B: Matrix-free rfftn (r_shape=(7,7,7,7,4), 13,682 real B_{>=1} vars) + finite-diff
            gradient check on C_7^5; 3 deterministic restarts of L-BFGS-B for max Phi_box(Q_5=0)
            and max Phi_both(Q_5=0), saving best_z for independent Gamma verification.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from scipy.optimize import minimize

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[4]
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

SEED_FILES = {
    "C_7^3_M33": REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    "C_7^4_M108": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
    "C_7^5_M367": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
}

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LB_C23 = 3.2588407547461085
RNG_SEED = 20261223


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        toks = (
            line.replace("(", " ").replace(")", " ")
            .replace("[", " ").replace("]", " ")
            .replace(",", " ").split()
        )
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(ch) for ch in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def _rfftn_ps_full(ind: np.ndarray) -> np.ndarray:
    """Compute exact full |F(xi)|^2 array on Z_7^d from rfftn without dense matrices."""
    d = ind.ndim
    Fr = np.fft.rfftn(ind)
    ps_r = np.abs(Fr) ** 2
    shape = (7,) * d
    ps = np.empty(shape, dtype=np.float64)
    # Fill last axis 0..3
    ps[..., :4] = ps_r
    # Conjugate symmetry: |F(-xi)|^2 = |F(xi)|^2 -> ps[idx] = ps[(-idx) mod 7]
    neg_idx = tuple(np.arange(7) * -1 % 7 for _ in range(d - 1))
    # Build reflected slice for last axis k in {4, 5, 6} -> 7-k in {3, 2, 1}
    ps_tail = ps_r[..., [3, 2, 1]]
    for ax in range(d - 1):
        ps_tail = np.take(ps_tail, neg_idx[ax], axis=ax)
    ps[..., 4:] = ps_tail
    return ps


def part_a_galois_orbits_and_amgm(c7_codes: list[tuple[str, list[tuple[int, ...]]]]) -> dict[str, Any]:
    # 1D Lovasz umbrella eigenvalues: mu_k = 1 + cos(2*pi*k/7)/cos(pi/7)
    mu_1d = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(math.pi / 7.0) for k in range(7)], dtype=np.float64)
    assert abs(mu_1d[3]) < 1e-14 and abs(mu_1d[4]) < 1e-14
    assert abs(mu_1d[0] - 7.0 / VARTHETA_C7) < 1e-13

    code_reports = []
    for name, pts in c7_codes:
        m = len(pts)
        d = len(pts[0])
        n = 7 ** d
        shape = (7,) * d
        ind = np.zeros(shape, dtype=np.float64)
        for p in pts:
            ind[p] = 1.0

        ps = _rfftn_ps_full(ind)

        # Build exact K_Lov(xi) = prod mu_{xi_j}
        K = np.ones(shape, dtype=np.float64)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 7
            K = K * mu_1d.reshape(sh)

        # Class presence flags and B_0 / shadow / S_3 masks
        cls_1d = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.uint8)
        has1 = np.zeros(shape, dtype=bool)
        has2 = np.zeros(shape, dtype=bool)
        has3 = np.zeros(shape, dtype=bool)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 7
            cv = cls_1d.reshape(sh)
            has1 |= (cv == 1)
            has2 |= (cv == 2)
            has3 |= (cv == 3)

        n_classes = has1.astype(np.uint8) + has2.astype(np.uint8) + has3.astype(np.uint8)
        b0_nz = (~has3) & (n_classes > 0)
        s3 = (n_classes == 3)
        shadow = has3 & (~s3)

        # Verify exact Lovasz spectral defect
        defect_lhs = float(np.sum(K[b0_nz] * ps[b0_nz]))
        delta_theta = 1.0 - float(m) / (VARTHETA_C7 ** d)
        defect_rhs = float(n) * float(m) * delta_theta
        defect_rel_err = abs(defect_lhs - defect_rhs) / max(1.0, abs(defect_rhs))
        assert defect_rel_err < 1e-9, f"{name}: Lovasz defect rel err={defect_rel_err}"

        # Actual shadow and Parseval energy (sum over full Z_7^d)
        e_shadow = float(np.sum(ps[shadow]))
        e_s3 = float(np.sum(ps[s3]))
        e_b0 = float(np.sum(ps[b0_nz]))
        e_ndc = float(n * m - m * m)
        assert abs((e_b0 + e_shadow + e_s3) - e_ndc) < 1e-8 * e_ndc

        # Enumerate unique Galois orbits of pairs: canonical rep is min among {+/-xi, +/-2xi, +/-3xi}
        # Vectorized integer encoding in base 7 to run d=5 (16,806 pts) in ~0.05s
        flat_idx = np.arange(n, dtype=np.int64)
        coords = np.empty((n, d), dtype=np.int64)
        tmp = flat_idx.copy()
        for ax in range(d - 1, -1, -1):
            coords[:, ax] = tmp % 7
            tmp //= 7
        powers = np.array([7 ** (d - 1 - ax) for ax in range(d)], dtype=np.int64)
        mult_codes = np.empty((6, n), dtype=np.int64)
        for s_i, s in enumerate((1, 2, 3, 4, 5, 6)):
            mult_codes[s_i] = ((coords * s) % 7) @ powers
        # Canonical orbit representative: min over all 6 elements in orbit
        canon = mult_codes.min(axis=0)
        is_rep = (flat_idx > 0) & (canon == flat_idx)
        rep_idx = np.nonzero(is_rep)[0]
        assert len(rep_idx) == (n - 1) // 6

        rep_n_cls = n_classes.ravel()[rep_idx]
        idx1 = mult_codes[0, rep_idx]
        idx2 = mult_codes[1, rep_idx]
        idx3 = mult_codes[2, rep_idx]
        ps_flat = ps.ravel()
        K_flat = K.ravel()

        f1 = ps_flat[idx1]
        f2 = ps_flat[idx2]
        f3 = ps_flat[idx3]
        n_vals = f1 * f2 * f3
        n_round = np.rint(n_vals)
        int_err = np.abs(n_vals - n_round)
        rel_err = int_err / np.maximum(1.0, n_vals)
        max_abs_int_err = float(np.max(int_err))
        max_rel_int_err = float(np.max(rel_err))
        assert max_rel_int_err < 1e-7, f"{name}: norm rel err={max_rel_int_err}"

        # Classify orbits by number of classes present in rep:
        #   n_cls == 1 -> Type-2 (2 pairs in B_0, 1 in shadow)
        #   n_cls == 2 -> Type-1 (1 pair in B_0, 2 in shadow)
        #   n_cls == 3 -> Type-0 (0 pairs in B_0, 3 in S_3)
        t1_mask = (rep_n_cls == 2)
        t2_mask = (rep_n_cls == 1)
        t0_mask = (rep_n_cls == 3)
        exp_t1 = (5 ** d - 2 * (3 ** d) + 1) // 2
        exp_t2 = (3 ** d - 1) // 2
        exp_t0 = (n - 3 * (5 ** d) + 3 * (3 ** d) - 1) // 6
        assert int(np.sum(t1_mask)) == exp_t1
        assert int(np.sum(t2_mask)) == exp_t2
        assert int(np.sum(t0_mask)) == exp_t0

        def hist_for(mask: np.ndarray) -> dict[str, int]:
            nr = n_round[mask].astype(np.int64)
            return {
                "N_eq_0": int(np.sum(nr == 0)),
                "N_eq_1": int(np.sum(nr == 1)),
                "N_2_to_10": int(np.sum((nr >= 2) & (nr <= 10))),
                "N_gt_10": int(np.sum(nr > 10)),
            }

        # For Type-1 orbits: identify the unique element c*rep in {idx1, idx2, idx3} that lies in B_0
        b0_flat = b0_nz.ravel()
        k_t1 = np.empty(exp_t1, dtype=np.float64)
        t1_indices = np.nonzero(t1_mask)[0]
        for j, ri in enumerate(t1_indices):
            cands = (idx1[ri], idx2[ri], idx3[ri])
            in_b0 = [c for c in cands if b0_flat[c]]
            assert len(in_b0) == 1
            k_t1[j] = K_flat[in_b0[0]]

        # For Type-2 orbits: identify the two elements in B_0 (product of their K_Lov)
        k_t2_prod = np.empty(exp_t2, dtype=np.float64)
        t2_indices = np.nonzero(t2_mask)[0]
        for j, ri in enumerate(t2_indices):
            cands = (idx1[ri], idx2[ri], idx3[ri])
            in_b0 = [c for c in cands if b0_flat[c]]
            assert len(in_b0) == 2
            k_t2_prod[j] = K_flat[in_b0[0]] * K_flat[in_b0[1]]

        # AM-GM + Lovasz coupling floor on Type-1 orbits (with factor 2 for +xi and -xi pairs in full Z_7^d sum):
        # For each Type-1 orbit (2 conjugate pairs):
        #   2 * (K_Lov(xi_0) |F(xi_0)|^2 + tau |F(2xi_0)|^2 + tau |F(3xi_0)|^2) >= 2 * 3 * (K_Lov(xi_0) tau^2 N(O))^{1/3}
        # Assuming N(O) >= 1 on all Type-1 orbits:
        #   C_1 = 6 * sum_{Type1} K_Lov(xi_0)^{1/3}
        # Maximize C_1 * tau^{2/3} / (A + tau * B) over tau > 0:
        #   tau* = 2 * A / B, peak_ratio = (2^{2/3} / 3) * C_1 / (A^{1/3} * B^{2/3})
        # Also compute exact combined floor (Type-1 + Type-2 with N>=1):
        #   For Type-2: 2 * 3 * (K_a K_b tau N(O))^{1/3}
        #   LHS(tau) = C_1 * tau^{2/3} + C_2 * tau^{1/3}
        A = defect_rhs
        B_shad = e_shadow
        B_blind = e_ndc
        C_1 = float(6.0 * np.sum(k_t1 ** (1.0 / 3.0)))
        C_2 = float(6.0 * np.sum(k_t2_prod ** (1.0 / 3.0)))

        # Unnormalized per-pair Type-1 constant (as written without +/- factor of 2) is C_1 / 2
        tau_star_shad = 2.0 * A / B_shad
        ratio_t1_shad = float((2.0 ** (2.0 / 3.0) / 3.0) * C_1 / ((A ** (1.0 / 3.0)) * (B_shad ** (2.0 / 3.0))))
        tau_star_blind = 2.0 * A / B_blind
        ratio_t1_blind = float((2.0 ** (2.0 / 3.0) / 3.0) * C_1 / ((A ** (1.0 / 3.0)) * (B_blind ** (2.0 / 3.0))))

        # Joint Type-1 + Type-2 peak ratio via golden-section / grid over log tau
        def joint_ratio(tau: float, B_val: float) -> float:
            return (C_1 * (tau ** (2.0 / 3.0)) + C_2 * (tau ** (1.0 / 3.0))) / (A + tau * B_val)

        taus = np.geomspace(1e-8, 1e4, 2000)
        vals_shad = np.array([joint_ratio(float(t), B_shad) for t in taus])
        best_i = int(np.argmax(vals_shad))
        tau_joint_shad = float(taus[best_i])
        ratio_joint_shad = float(vals_shad[best_i])

        vals_blind = np.array([joint_ratio(float(t), B_blind) for t in taus])
        best_ib = int(np.argmax(vals_blind))
        tau_joint_blind = float(taus[best_ib])
        ratio_joint_blind = float(vals_blind[best_ib])

        # Also check exact upper bound on ratio if we evaluate at the empirical N(O)^{1/3} values
        n_t1 = np.maximum(0.0, n_round[t1_mask])
        n_t2 = np.maximum(0.0, n_round[t2_mask])
        n_t0 = np.maximum(0.0, n_round[t0_mask])
        e_cbrt_t1 = float(np.mean(n_t1 ** (1.0 / 3.0)))
        e_cbrt_t2 = float(np.mean(n_t2 ** (1.0 / 3.0)))
        e_cbrt_t0 = float(np.mean(n_t0 ** (1.0 / 3.0))) if len(n_t0) > 0 else None
        # Exact average of N^{1/3} weighted by K_Lov^{1/3}
        w_cbrt_t1 = float(np.sum((k_t1 * n_t1) ** (1.0 / 3.0)) / np.sum(k_t1 ** (1.0 / 3.0)))
        # Exact geometric mean (in real terms) of Type-1 orbits: exp(mean log(max(1, N)))
        gm_t1 = float(np.exp(np.mean(np.log(np.maximum(1.0, n_t1))))) if int(np.sum(n_t1 == 0)) == 0 else 0.0
        # Reference baseline ratio mentioned in plan: (5.485/23.224)^{3d}
        ref_base = (5.485 / 23.224) ** (3 * d)

        # Verify actual AM-GM sum holds numerically at tau_star_shad
        lhs_actual = float(6.0 * np.sum((k_t1 * (tau_star_shad ** 2) * n_t1) ** (1.0 / 3.0)))
        rhs_actual = A + tau_star_shad * B_shad
        assert lhs_actual <= rhs_actual * (1.0 + 1e-10)

        # Compute exact single-orbit N=1 lower bound on LHS/RHS (scaling of C_1 / (A^{1/3} B^{2/3}))
        # Note what the exact analytic sum sum_{Type1} 3*(K_Lov(xi_0))^{1/3} is:
        sum_3_klov_cbrt = float(3.0 * np.sum(k_t1 ** (1.0 / 3.0)))

        # Compute exact theoretical scaling of sum_{Type1} K_Lov(xi_0)^{1/3} using closed-form factor
        # On 1D: classes 0, 1, 2 have mu_0=7/vt, mu_1, mu_2; pair weights = 1, 2, 2.
        # In Type-1, xi_0 has no class-3 coord, and at least one class-1 and one class-2 coord.
        # Compare analytic floor C_1 / (A^{1/3} B^{2/3}) with 1.0:
        code_reports.append({
            "name": name,
            "d": d,
            "M": m,
            "n": n,
            "delta_theta": delta_theta,
            "lovasz_defect_lhs": defect_lhs,
            "lovasz_defect_rhs": defect_rhs,
            "lovasz_defect_rel_err": defect_rel_err,
            "E_B0_nz": e_b0,
            "E_shadow": e_shadow,
            "E_S3": e_s3,
            "E_ndc": e_ndc,
            "max_abs_int_err": max_abs_int_err,
            "max_rel_int_err": max_rel_int_err,
            "n_orbits": {"Type0_S3": exp_t0, "Type1_1B0": exp_t1, "Type2_2B0": exp_t2},
            "hist_Type0": hist_for(t0_mask),
            "hist_Type1": hist_for(t1_mask),
            "hist_Type2": hist_for(t2_mask),
            "mean_N_cbrt": {
                "Type0": e_cbrt_t0,
                "Type1": e_cbrt_t1,
                "Type2": e_cbrt_t2,
                "Type1_KLov_weighted": w_cbrt_t1,
                "Type1_geom_mean_N": gm_t1,
                "ref_baseline_5p485_23p224_3d": ref_base,
            },
            "amgm_lovasz_floor": {
                "sum_3_KLov_cbrt_Type1": sum_3_klov_cbrt,
                "C_1_full_Type1": C_1,
                "C_2_full_Type2": C_2,
                "Type1_shadow_tau_star": tau_star_shad,
                "Type1_shadow_ratio_Nge1": ratio_t1_shad,
                "Type1_blind_tau_star": tau_star_blind,
                "Type1_blind_ratio_Nge1": ratio_t1_blind,
                "Joint_shadow_tau_star": tau_joint_shad,
                "Joint_shadow_ratio_Nge1": ratio_joint_shad,
                "Joint_blind_tau_star": tau_joint_blind,
                "Joint_blind_ratio_Nge1": ratio_joint_blind,
                "empirical_Type1_shadow_ratio": float(lhs_actual / rhs_actual),
            },
        })

    # Also compute exact asymptotic exponential base of the blind N>=1 AM-GM ratio up to d=20!
    # Sum over xi_0 in B_0 with both class 1 and 2:
    # S_0 = mu_0^{1/3}, S_1 = 2 * mu_1^{1/3}, S_2 = 2 * mu_2^{1/3}
    # Count of ordered pairs (xi_0, -xi_0) = sum_{no 3} - sum_{no 2,3} - sum_{no 1,3} + sum_{only 0}
    s0 = float(mu_1d[0] ** (1.0 / 3.0))
    s1 = float(2.0 * (mu_1d[1] ** (1.0 / 3.0)))
    s2 = float(2.0 * (mu_1d[2] ** (1.0 / 3.0)))
    alpha_t1_num = s0 + s1 + s2
    # A ~ 7^d * theta^d, B_blind ~ 7^d * theta^d -> A^{1/3} B^{2/3} ~ 7^d * theta^d
    # Wait: N_pairs scales as alpha_t1_num^d, so ratio scales as (alpha_t1_num / (7 * theta))^d!
    asymp_base_blind = alpha_t1_num / (7.0 * THETA_LB_C23)
    asymp_base_blind_vt = alpha_t1_num / (7.0 * VARTHETA_C7)
    # Check exact closed-form matches computed C_1 for d=2..5
    for rep in code_reports:
        dd = rep["d"]
        exact_sum_pairs = (s0 + s1 + s2) ** dd - (s0 + s1) ** dd - (s0 + s2) ** dd + s0 ** dd
        assert abs(3.0 * exact_sum_pairs - rep["amgm_lovasz_floor"]["C_1_full_Type1"]) < 1e-8 * exact_sum_pairs

    return {
        "mu_1d": [float(x) for x in mu_1d],
        "codes": code_reports,
        "asymptotic_Nge1_AMGM_scaling": {
            "s0_plus_s1_plus_s2": alpha_t1_num,
            "s0": s0,
            "s1": s1,
            "s2": s2,
            "denom_7_theta_LB": 7.0 * THETA_LB_C23,
            "denom_7_vartheta": 7.0 * VARTHETA_C7,
            "base_ratio_at_theta_LB": asymp_base_blind,
            "base_ratio_at_vartheta": asymp_base_blind_vt,
            "note": (
                "Because C_1 ~ (s0+s1+s2)^d = 5.485..^d while A^{1/3} B^{2/3} ~ (7*theta)^d = 23.224..^d, "
                "the uniform N>=1 AM-GM ratio decays exponentially unless E[N(O)^{1/3}] grows faster than "
                "((7*theta)/(s0+s1+s2))^d."
            ),
            "required_cbrt_N_growth_base_at_theta_LB": 1.0 / asymp_base_blind,
            "required_N_growth_base_at_theta_LB": (1.0 / asymp_base_blind) ** 3,
        },
    }


def part_b_d5_matrix_free_q5() -> dict[str, Any]:
    d = 5
    shape = (7, 7, 7, 7, 7)
    r_shape = (7, 7, 7, 7, 4)
    axes = (0, 1, 2, 3, 4)
    n = 7 ** d
    vt_d = VARTHETA_C7 ** d
    c = vt_d / float(n)
    two_dc = float(1 << d) * c

    b0_f = np.array([min(k, 7 - k) <= 2 for k in range(7)], dtype=bool)
    b0_l = np.array([k <= 2 for k in range(4)], dtype=bool)
    b0_r = b0_f[:, None, None, None, None] & b0_f[None, :, None, None, None] & b0_f[None, None, :, None, None] & b0_f[None, None, None, :, None] & b0_l[None, None, None, None, :]
    b0_nz_r = b0_r.copy()
    b0_nz_r[0, 0, 0, 0, 0] = False
    bge1_r = ~b0_r
    mult = np.array([1.0, 2.0, 2.0, 2.0], dtype=np.float64).reshape((1, 1, 1, 1, 4))

    # Build exact conjugate-pair indices for B_{>=1} in rfftn space
    pos_idx_list: list[tuple[int, int, int, int, int]] = []
    neg_idx_list: list[tuple[int, int, int, int, int]] = []
    seen0: set[tuple[int, int, int, int]] = set()
    for idx in zip(*np.nonzero(bge1_r)):
        i0, i1, i2, i3, i4 = (int(idx[k]) for k in range(5))
        if i4 > 0:
            pos_idx_list.append((i0, i1, i2, i3, i4))
            neg_idx_list.append((-1, -1, -1, -1, -1))
        else:
            t = (i0, i1, i2, i3)
            nt = tuple((-v) % 7 for v in t)
            if t in seen0 or nt in seen0:
                continue
            seen0.add(t)
            seen0.add(nt)
            pos_idx_list.append((i0, i1, i2, i3, 0))
            neg_idx_list.append((nt[0], nt[1], nt[2], nt[3], 0))

    n_pairs = len(pos_idx_list)
    k_vars = 2 * n_pairs
    assert k_vars == n - 5 ** d  # 13,682

    p_arr = np.array(pos_idx_list, dtype=np.int64)
    pi0, pi1, pi2, pi3, pi4 = (p_arr[:, k] for k in range(5))
    has_neg = np.array([x[0] >= 0 for x in neg_idx_list], dtype=bool)
    ni_arr = np.array([x for x in neg_idx_list if x[0] >= 0], dtype=np.int64)
    ni0, ni1, ni2, ni3 = (ni_arr[:, k] for k in range(4))

    def unpack_g(z: np.ndarray) -> np.ndarray:
        Gr = np.zeros(r_shape, dtype=np.complex128)
        vals = z[:n_pairs] + 1j * z[n_pairs:]
        Gr[pi0, pi1, pi2, pi3, pi4] = vals
        Gr[ni0, ni1, ni2, ni3, 0] = np.conj(vals[has_neg])
        return np.fft.irfftn(Gr, s=shape, axes=axes)

    def pack_grad(grad_g: np.ndarray) -> np.ndarray:
        G_hat = np.fft.rfftn(grad_g)
        vals = (2.0 / float(n)) * G_hat[pi0, pi1, pi2, pi3, pi4]
        return np.concatenate([vals.real, vals.imag])

    h1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    hf = np.conj(np.fft.fft(h1))
    hr = np.conj(np.fft.rfft(h1))
    Hr = hf[:, None, None, None, None] * hf[None, :, None, None, None] * hf[None, None, :, None, None] * hf[None, None, None, :, None] * hr[None, None, None, None, :]
    Hr_conj = np.conj(Hr)

    def eval_metrics(g: np.ndarray) -> dict[str, float]:
        g2 = g * g
        fhr = np.fft.rfftn(g2)
        ps_w = mult * (np.abs(fhr) ** 2)
        num = float(np.sum(ps_w[b0_nz_r]) / float(n))
        den = float((np.sum(ps_w) - ps_w[0, 0, 0, 0, 0]) / float(n))
        q_val = float(num / den) if den > 1e-24 else 0.0
        mn, mx = float(np.min(g)), float(np.max(g))
        g2_sum = float(np.sum(g2))
        t_box = min(c / (-mn), (1.0 - c) / mx) if (mn < -1e-15 and mx > 1e-15) else 0.0
        phi_box = float(c + t_box * t_box * g2_sum / vt_d)
        yg = np.fft.irfftn(np.fft.rfftn(g) * Hr, s=shape, axes=axes)
        ymx = float(np.max(yg))
        t_both = min(c / (-mn), (1.0 - two_dc) / ymx) if (mn < -1e-15 and ymx > 1e-15) else 0.0
        phi_both = float(c + t_both * t_both * g2_sum / vt_d)
        return {"Q_5": q_val, "Phi_box": phi_box, "Phi_both": phi_both}

    def fg_Q(z: np.ndarray) -> tuple[float, np.ndarray]:
        g = unpack_g(z)
        g2 = g * g
        fhr = np.fft.rfftn(g2)
        ps_w = mult * (np.abs(fhr) ** 2)
        num = float(np.sum(ps_w[b0_nz_r]) / float(n))
        mean_g2 = float(fhr[0, 0, 0, 0, 0].real / float(n))
        h = g2 - mean_g2
        den = float(np.sum(h * h))
        if den <= 1e-24:
            return 1.0, np.zeros_like(z)
        qv = num / den
        p_b0 = np.fft.irfftn(fhr * b0_nz_r, s=shape, axes=axes)
        grad_g = (4.0 / den) * g * (p_b0 - qv * h)
        return qv, pack_grad(grad_g)

    def fg_opt(z: np.ndarray, lam: float, mu: float, use_cliques: bool) -> tuple[float, np.ndarray]:
        g = unpack_g(z)
        g2 = g * g
        g2_sum = float(np.sum(g2))
        fhr = np.fft.rfftn(g2)
        ps_w = mult * (np.abs(fhr) ** 2)
        num = float(np.sum(ps_w[b0_nz_r]) / float(n))
        mean_g2 = float(fhr[0, 0, 0, 0, 0].real / float(n))
        h = g2 - mean_g2
        den = float(np.sum(h * h))
        if den <= 1e-24:
            qv = 1.0
            grad_q = np.zeros_like(g)
        else:
            qv = num / den
            p_b0 = np.fft.irfftn(fhr * b0_nz_r, s=shape, axes=axes)
            grad_q = (4.0 / den) * g * (p_b0 - qv * h)

        phi = c + g2_sum / vt_d
        grad = -2.0 * g / vt_d + lam * grad_q
        x = c + g
        neg_v = np.maximum(0.0, -x)
        pen = float(np.sum(neg_v * neg_v))
        grad -= 2.0 * mu * neg_v
        if use_cliques:
            y = two_dc + np.fft.irfftn(np.fft.rfftn(g) * Hr, s=shape, axes=axes)
            yv = np.maximum(0.0, y - 1.0)
            pen += float(np.sum(yv * yv))
            grad += 2.0 * mu * np.fft.irfftn(np.fft.rfftn(yv) * Hr_conj, s=shape, axes=axes)
        else:
            hiv = np.maximum(0.0, x - 1.0)
            pen += float(np.sum(hiv * hiv))
            grad += 2.0 * mu * hiv
        return float(-phi + lam * qv + mu * pen), pack_grad(grad)

    # Finite-difference gradient check on both modes
    rng = np.random.default_rng(RNG_SEED)
    zc = rng.standard_normal(k_vars) * 0.2
    eps = 1e-6
    fd_checks = {}
    for use_cl in (False, True):
        _, ga = fg_opt(zc, 10.0, 100.0, use_cl)
        max_err = 0.0
        for idx_c in (0, n_pairs):
            zp, zm = zc.copy(), zc.copy()
            zp[idx_c] += eps
            zm[idx_c] -= eps
            fd = (fg_opt(zp, 10.0, 100.0, use_cl)[0] - fg_opt(zm, 10.0, 100.0, use_cl)[0]) / (2.0 * eps)
            rel = abs(fd - float(ga[idx_c])) / max(1.0, abs(fd))
            max_err = max(max_err, rel)
            assert rel < 1e-4, f"d5 grad err cl={use_cl} idx={idx_c}: {fd} vs {ga[idx_c]}"
        fd_checks["both" if use_cl else "box"] = max_err

    def run_mode(use_cliques: bool) -> dict[str, Any]:
        best_val = -1.0
        best_m = None
        best_z = None
        restarts = []
        for r_i in range(3):
            z = rng.standard_normal(k_vars) * (20.0 / math.sqrt(float(k_vars)))
            for lam, mu in ((1e2, 1e3), (1e4, 1e5), (1e6, 1e6)):
                rr = minimize(
                    lambda zv, la=lam, m_=mu: fg_opt(zv, la, m_, use_cliques),
                    z,
                    jac=True,
                    method="L-BFGS-B",
                    options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": 100},
                )
                z = rr.x
            rp = minimize(fg_Q, z, jac=True, method="L-BFGS-B", options={"ftol": 1e-14, "gtol": 1e-10, "maxiter": 100})
            q_pol = float(rp.fun)
            if q_pol <= 1e-7:
                zn = rp.x / np.linalg.norm(rp.x)
                m = eval_metrics(unpack_g(zn))
                key = "Phi_both" if use_cliques else "Phi_box"
                restarts.append({"restart": r_i, "Q_polished": q_pol, "metrics": m})
                if m[key] > best_val:
                    best_val = m[key]
                    best_m = m
                    best_z = [float(x) for x in zn]
            else:
                restarts.append({"restart": r_i, "Q_polished": q_pol, "metrics": None})
        return {"restarts": restarts, "best_metrics": best_m, "best_z": best_z}

    max_box = run_mode(use_cliques=False)
    max_both = run_mode(use_cliques=True)
    return {
        "d": d,
        "n": n,
        "c": c,
        "n_pairs": n_pairs,
        "n_real_vars": k_vars,
        "fd_grad_max_rel_err": fd_checks,
        "max_Phi_box_on_Q5_0": max_box,
        "max_Phi_both_on_Q5_0": max_both,
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    c7_opt_10 = [
        (0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
        (3, 4), (4, 1), (4, 6), (5, 3), (6, 5),
    ]
    c7_codes: list[tuple[str, list[tuple[int, ...]]]] = [("C_7^2_opt_10", c7_opt_10)]
    for name, spath in SEED_FILES.items():
        assert spath.exists(), f"Missing seed file: {spath}"
        c7_codes.append((name, load_seed(spath)))

    pa = part_a_galois_orbits_and_amgm(c7_codes)
    pb = part_b_d5_matrix_free_q5()
    dt = time.perf_counter() - t0

    mb = pb["max_Phi_box_on_Q5_0"]["best_metrics"]
    mo = pb["max_Phi_both_on_Q5_0"]["best_metrics"]
    d5_code = pa["codes"][-1]
    return {
        "metadata": {
            "team": "Alpha-Galois-Unit-AMGM-And-d5-Q5-Zero",
            "chunk": 27,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_galois_amgm": pa,
        "part_b_d5_Q5_zero": pb,
        "summary": {
            "d5_M367_max_rel_int_err": float(d5_code["max_rel_int_err"]),
            "d5_M367_lovasz_defect_rel_err": float(d5_code["lovasz_defect_rel_err"]),
            "d5_M367_Type1_N_eq_0": int(d5_code["hist_Type1"]["N_eq_0"]),
            "d5_M367_Type1_N_eq_1": int(d5_code["hist_Type1"]["N_eq_1"]),
            "d5_M367_Type1_shadow_ratio_Nge1": round(d5_code["amgm_lovasz_floor"]["Type1_shadow_ratio_Nge1"], 6),
            "d5_M367_Joint_shadow_ratio_Nge1": round(d5_code["amgm_lovasz_floor"]["Joint_shadow_ratio_Nge1"], 6),
            "asymp_AMGM_Nge1_base_theta_LB": round(pa["asymptotic_Nge1_AMGM_scaling"]["base_ratio_at_theta_LB"], 6),
            "C7_d5_c": round(pb["c"], 6),
            "C7_d5_max_Phi_box_Q5_0": round(mb["Phi_box"], 6) if mb else None,
            "C7_d5_max_Phi_both_Q5_0": round(mo["Phi_both"], 6) if mo else None,
            "C7_d5_Q5_box": float(mb["Q_5"]) if mb else None,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_galois_amgm"]
    pb = res["part_b_d5_Q5_zero"]
    s = res["summary"]
    asc = pa["asymptotic_Nge1_AMGM_scaling"]
    lines = [
        "# Chunk 27 — `Alpha-Galois-Unit-AMGM-And-d5-Q5-Zero` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Exact Galois Orbits, `N(O)` Histograms & Lovász Defect (`d = 2..5`)",
        "",
        "| Code | `d` | `max rel int err` | Lovász defect rel err | Type-1 (`N=0, 1, 2..10, >10`) | Type-2 (`N=0, 1, 2..10, >10`) |",
        "|---|---:|---:|---:|---|---|",
    ]
    for c in pa["codes"]:
        h1 = c["hist_Type1"]
        h2 = c["hist_Type2"]
        lines.append(
            f"| `{c['name']}` | {c['d']} | {c['max_rel_int_err']:.2e} | {c['lovasz_defect_rel_err']:.2e} | "
            f"`({h1['N_eq_0']}, {h1['N_eq_1']}, {h1['N_2_to_10']}, {h1['N_gt_10']})` | "
            f"`({h2['N_eq_0']}, {h2['N_eq_1']}, {h2['N_2_to_10']}, {h2['N_gt_10']})` |"
        )
    lines.extend(
        [
            "",
            "### Analytic AM–GM + Lovász Coupling Floor (`N >= 1`) & Empirical `E[N(O)^{1/3}]`",
            "",
            "| Code | Type-1 `N>=1` shadow ratio | Joint `N>=1` shadow ratio | Type-1 `N>=1` blind ratio | Emp Type-1 `E[N^{1/3}]` | Emp Type-2 `E[N^{1/3}]` |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for c in pa["codes"]:
        af = c["amgm_lovasz_floor"]
        mc = c["mean_N_cbrt"]
        lines.append(
            f"| `{c['name']}` | {af['Type1_shadow_ratio_Nge1']:.6f} | {af['Joint_shadow_ratio_Nge1']:.6f} | "
            f"{af['Type1_blind_ratio_Nge1']:.6f} | {mc['Type1']:.4f} | {mc['Type2']:.4f} |"
        )
    lines.extend(
        [
            "",
            f"- Closed-form `s0+s1+s2 = {asc['s0_plus_s1_plus_s2']:.6f}` vs `7*theta_LB = {asc['denom_7_theta_LB']:.6f}` (base ratio `{asc['base_ratio_at_theta_LB']:.6f}` per dim; requires `E[N^{1/3}]` growth base `>= {asc['required_cbrt_N_growth_base_at_theta_LB']:.4f}` to stay `O(1)`).",
            "",
            "## 2. Part B — Matrix-Free `rfftn` `d = 5` (`C_7^5`, `16,807` verts, `13,682` real vars)",
            "",
            f"- Reference `c = (vartheta/7)^5 = {s['C7_d5_c']:.6f}`",
            f"- Finite-diff grad max rel err: `{pb['fd_grad_max_rel_err']}`",
            f"- `max Phi_box(Q_5 = 0)`: `{s['C7_d5_max_Phi_box_Q5_0']}` (`Q_5 = {s['C7_d5_Q5_box']}`)",
            f"- `max Phi_both(Q_5 = 0)`: `{s['C7_d5_max_Phi_both_Q5_0']}`",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
