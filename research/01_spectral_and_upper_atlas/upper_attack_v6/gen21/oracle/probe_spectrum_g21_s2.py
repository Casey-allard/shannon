#!/usr/bin/env python3
r"""
Generation 21 Oracle Verification & Frontier Probe — Track Spectrum (`G21-S2` & `G21-S1(2)`)

  - G21-S2 (Adversarial Band-Pass Localization Search on P_3^3 \ {0}, 2,088 Subsets):
      * Independently reproduces P_3^3 \ {0} (2,088 indep subsets) and exact Lovasz 8-pt
        pseudo-distribution p_Lov (441 neg subsets, 314 with G_I^2 > 1, min = -0.233242).
      * Optimizes nonnegative band-pass/polynomial weights W(S) >= 0 minimizing
        E_Lov[W(S) * (G_I(0)^2 - (1 - x_0))] across:
          (1) Arbitrary function W(N_2) >= 0 (band-pass in N_2 alone!)
          (2) Arbitrary function W(N_1, N_2, N_3) >= 0 (exact Galois-triple band-pass!)
          (3) Low-degree polynomials W(N_1, N_2, N_3) >= 0 of deg <= 1, 2, 3!
          (4) Signed deg-3 G_I(0) with band-pass W(N_1, N_2, N_3) >= 0 (checking E[W * G_I] vs min real)!
      * Checks whether any violating band-pass cut passes G1 (C_5^2) & G2 (C_7 x C_7^c) and
        whether ANY degree-2 local cut supported on P_3^3 breaks Schrijver theta'(C_7^3) = 36.517283!

  - G21-S1(2) (Exact Parseval ADMM + Zero-Solver-Trust Dual Sandwich on Las_2^+(C_7^4[1^perp])):
      * Calibrates on C_7^3[1^perp] (N=49, K=21, C=8 -> exact 14.000000 from Thm S69(c)!).
      * Solves FULL S_4 x {+-1}-reduced Las_2^+(C_7^4[1^perp]) (N=343, deg=18, K=162, C=20
        full 163x163/164x164 blocks, 4.05 MB) using C++ -O3 AVX2 Parseval ADMM + bracketed
        Phase-2 feasibility polish + zero-solver-trust dual UB Z = Pi_{>=0}(-rho U), comparing
        directly against Fourier's theta = 56.428500 and theta' = 55.104943 (`Thm G68`)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_spectrum_g21_s2.py
"""
from __future__ import annotations

import argparse
import ctypes
import itertools
import json
import math
import os
import subprocess
import tempfile
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.linalg import eigh as sp_eigh
from scipy.optimize import linprog

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_spectrum_g21_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R7 = TH7 / 7.0
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
COS7 = [math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
ALPHAS = (1.0 / (-2.0 * COS7[3]), 1.0 / (-2.0 * COS7[2]), 1.0 / (-2.0 * COS7[1]))


def run_g21_s2_bandpass() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G21-S2] Adversarial Band-Pass Localization Search on P_3^3 \\ {0} (2,088 Subsets) ===")
    d = 3
    box = list(itertools.product((-1, 0, 1), repeat=d))
    m_b = len(box)
    z_idx = box.index((0, 0, 0))
    adj_m = [0] * m_b
    for i in range(m_b):
        for j in range(m_b):
            if i != j and all(abs(box[i][k] - box[j][k]) <= 1 for k in range(d)):
                adj_m[i] |= 1 << j
    B_vecs = [np.array([a ** sum(1 for c in pt if c != 0) for pt in box], dtype=float) for a in ALPHAS]
    non0 = [i for i in range(m_b) if i != z_idx]
    indep: List[Tuple[int, Tuple[int, ...]]] = []

    def bt(pos: int, cm: int, fm: int, cl: List[int]) -> None:
        indep.append((cm, tuple(cl)))
        for ip in range(pos, len(non0)):
            v = non0[ip]
            if not (fm & (1 << v)):
                bt(ip + 1, cm | (1 << v), fm | adj_m[v], cl + [v])

    bt(0, 0, 0, [])
    n_sub = len(indep)
    assert n_sub == 2088

    # Exact N1, N2, N3, G, G^2 - 1, and y_Lov(S)
    a_box = np.zeros((m_b, m_b))
    for i in range(m_b):
        for j in range(m_b):
            pa = 1.0
            for k in range(d):
                pa *= A7[(box[i][k] - box[j][k]) % 7]
            a_box[i, j] = pa

    masks_arr = np.array([x[0] for x in indep], dtype=np.int32)
    sz_arr = np.array([len(x[1]) for x in indep], dtype=np.int32)
    N1 = np.zeros(n_sub); N2 = np.zeros(n_sub); N3 = np.zeros(n_sub)
    G_arr = np.zeros(n_sub); y_lov = np.zeros(n_sub)
    for idx, (msk, S) in enumerate(indep):
        N1[idx] = sum(B_vecs[0][i] for i in S)
        N2[idx] = sum(B_vecs[1][i] for i in S)
        N3[idx] = sum(B_vecs[2][i] for i in S)
        gi = (N1[idx] - 1.0) * (N2[idx] - 1.0) * (N3[idx] - 1.0)
        assert abs(gi - round(gi)) < 1e-9 and abs(round(gi)) >= 1
        G_arr[idx] = float(round(gi))
        k = len(S)
        ys = R7 ** (k * d)
        for i in range(k):
            for j in range(i + 1, k):
                ys *= 1.0 - a_box[S[i], S[j]]
        y_lov[idx] = ys

    # Exact Mobius inversion for p_Lov(S)
    p_lov = np.zeros(n_sub)
    for i in range(n_sub):
        mi = masks_arr[i]
        sups = (masks_arr & mi) == mi
        signs = np.where(((sz_arr[sups] - sz_arr[i]) & 1) == 0, 1.0, -1.0)
        p_lov[i] = float(np.dot(signs, y_lov[sups]))
    p_lov[0] -= R7**3
    f_g2 = G_arr**2 - 1.0
    assert abs(float(np.sum(p_lov)) - (1.0 - R7**3)) < 1e-12
    assert abs(float(np.dot(p_lov, f_g2)) - 25.663499) < 1e-4
    n_neg_p = int(np.sum(p_lov < -1e-12))
    n_neg_g2 = int(np.sum((p_lov < -1e-9) & (f_g2 > 0.5)))
    assert n_neg_p == 441 and n_neg_g2 == 314

    # 1. Unrestricted nonnegative band-pass W(N_2) >= 0 (1 var per distinct N_2 value, 0 <= W <= 1)
    n2_keys = np.round(N2, 8)
    uniq_n2, inv_n2 = np.unique(n2_keys, return_inverse=True)
    agg_n2 = np.bincount(inv_n2, weights=p_lov * f_g2)
    min_bin_n2 = float(np.min(agg_n2))
    neg_bins_n2 = np.where(agg_n2 < -1e-12)[0]
    best_band_n2_sum = float(np.sum(agg_n2[neg_bins_n2])) if len(neg_bins_n2) > 0 else 0.0
    best_n2_val = float(uniq_n2[int(np.argmin(agg_n2))])
    print(
        f"  [Band-pass W(N_2) >= 0 ({len(uniq_n2)} unique N_2 values)] "
        f"#neg bins={len(neg_bins_n2)} | worst single N_2={best_n2_val:.4f} (val={min_bin_n2:+.6f}) | total neg mass={best_band_n2_sum:+.6f}"
    )

    # 2. Unrestricted nonnegative band-pass W(N_1, N_2, N_3) >= 0 (unique (N1, N2, N3) triples!)
    trip_keys = [tuple(np.round([N1[i], N2[i], N3[i]], 7)) for i in range(n_sub)]
    uniq_tr = sorted(set(trip_keys))
    tr_idx = np.array([uniq_tr.index(tk) for tk in trip_keys], dtype=np.int64)
    agg_tr = np.bincount(tr_idx, weights=p_lov * f_g2)
    neg_bins_tr = np.where(agg_tr < -1e-12)[0]
    best_band_tr_sum = float(np.sum(agg_tr[neg_bins_tr])) if len(neg_bins_tr) > 0 else 0.0
    worst_tr_i = int(np.argmin(agg_tr))
    print(
        f"  [Band-pass W(N1,N2,N3) >= 0 ({len(uniq_tr)} unique triples)] "
        f"#neg bins={len(neg_bins_tr)} | worst triple={uniq_tr[worst_tr_i]} (val={agg_tr[worst_tr_i]:+.6f}) | total neg mass={best_band_tr_sum:+.6f}"
    )

    # 3. Low-degree polynomial band-pass W(N_1, N_2, N_3) = sum c_a N1^a1 N2^a2 N3^a3 >= 0 on ALL 2,088 subsets,
    #    normalized by sum_S W(S) / 2088 <= 1 (actually 0 <= W(S) <= 1 for all S in P_3^3 -> exact LP!)
    poly_res: Dict[str, Any] = {}
    # Scale N1, N2, N3 to O(1) for numerical conditioning!
    s1, s2, s3 = N1 / np.max(np.abs(N1)), N2 / np.max(np.abs(N2)), N3 / np.max(np.abs(N3))
    for deg in (1, 2, 3, 4):
        # Monomials in (s1, s2, s3) of total degree <= deg
        exps = [(a, b, c) for a in range(deg + 1) for b in range(deg + 1 - a) for c in range(deg + 1 - a - b)]
        Phi = np.column_stack([(s1**a) * (s2**b) * (s3**c) for a, b, c in exps])  # (2088, n_mon)
        # Deduplicate rows by unique triple (tr_idx) so LP is tiny (len(uniq_tr) constraints!)
        rep_rows = [int(np.where(tr_idx == ti)[0][0]) for ti in range(len(uniq_tr))]
        Phi_u = Phi[rep_rows]  # (len(uniq_tr), n_mon)
        c_obj = Phi.T @ (p_lov * f_g2)  # minimize E_Lov[W(S) * (G^2 - 1)]
        # Constraints: 0 <= Phi_u @ coef <= 1 (exact nonnegativity + boundedness on ALL 2,088 subsets!)
        A_ub = np.vstack([-Phi_u, Phi_u])
        b_ub = np.concatenate([np.zeros(len(uniq_tr)), np.ones(len(uniq_tr))])
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        assert res.success
        val_min = float(res.fun)
        # Verify on ALL 2,088 subsets!
        W_all = Phi @ res.x
        assert float(np.min(W_all)) >= -1e-9 and float(np.max(W_all)) <= 1.0 + 1e-9
        # Also test degree-deg polynomial in N_2 ALONE!
        Phi2 = np.column_stack([s2**k for k in range(deg + 1)])
        rep_n2 = [int(np.where(inv_n2 == ni)[0][0]) for ni in range(len(uniq_n2))]
        Phi2_u = Phi2[rep_n2]
        res2 = linprog(
            Phi2.T @ (p_lov * f_g2),
            A_ub=np.vstack([-Phi2_u, Phi2_u]),
            b_ub=np.concatenate([np.zeros(len(uniq_n2)), np.ones(len(uniq_n2))]),
            bounds=(None, None), method="highs",
        )
        assert res2.success
        val_min_n2 = float(res2.fun)
        poly_res[f"deg_{deg}"] = {
            "n_monomials_3var": len(exps),
            "min_E_Lov_W3_G2m1": round(val_min, 6),
            "violates_Lovasz_3var": bool(val_min < -1e-7),
            "min_E_Lov_WN2_G2m1": round(val_min_n2, 6),
            "violates_Lovasz_N2_only": bool(val_min_n2 < -1e-7),
        }
        print(
            f"  [Poly band-pass deg<={deg}] 3-var(N1,N2,N3): min E_Lov={val_min:+.6f} ({'VIOLATES!' if val_min < -1e-7 else 'pos'}) | "
            f"1-var(N2): min E_Lov={val_min_n2:+.6f} ({'VIOLATES!' if val_min_n2 < -1e-7 else 'pos'})"
        )

    # 4. Also check: what is the MINIMUM cardinality |S| of a negative p_Lov(S) subset with G^2 > 1,
    #    and what is the exact degree of the smallest violating band-pass cut W(S)*(G^2 - 1)?
    neg_mask = (p_lov < -1e-12) & (f_g2 > 0.5)
    min_sz_neg = int(np.min(sz_arr[neg_mask]))
    sz_hist_neg = {str(k): int(np.sum(neg_mask & (sz_arr == k))) for k in sorted(set(int(s) for s in sz_arr[neg_mask]))}
    # Check signed G_I(S): does any W(N1,N2,N3) >= 0 with W(S)*G_I(S) >= 0 (i.e. supported on G_I >= 1) violate p_Lov?
    pos_G_agg = np.bincount(tr_idx, weights=p_lov * np.where(G_arr > 0, G_arr, 0.0))
    neg_G_agg = np.bincount(tr_idx, weights=p_lov * np.where(G_arr < 0, -G_arr, 0.0))
    print(
        f"  [Anatomy of 314 neg-p_Lov subsets] min|S|={min_sz_neg}, |S| hist={sz_hist_neg} | "
        f"band-pass on |G_I| (G>0 only): min_bin={np.min(pos_G_agg):+.6f} (tot_neg={np.sum(pos_G_agg[pos_G_agg<0]):+.6f}); "
        f"(G<0 only): min_bin={np.min(neg_G_agg):+.6f} (tot_neg={np.sum(neg_G_agg[neg_G_agg<0]):+.6f})"
    )

    # 5. Crucial check: does ANY valid degree-2 (2-point) inequality supported on P_3^3 violate y_Lov (and break C_7^3)?
    #    Every valid 2-pt inequality c_0 + sum_{i} c_i x_i + sum_{i<j} c_{ij} x_i x_j >= 0 on ALL 2,089 indep sets of P_3^3!
    #    WAIT: By B_3-symmetry, check ALL B_3-invariant 2-pt inequalities on P_3^3 (only 1 + 3 + ~12 vars!!)!
    #    Even better: directly check if the Lovasz 2-pt marginals on P_3^3 lie inside the exact P_3^3 local polytope
    #    (conv hull of all 2,089 independent sets of P_3^3 — INCLUDING x_0 = 1!!)!
    #    If y_Lov|_2 IS in the P_3^3 local polytope, then NO 2-pt inequality supported on P_3^3 can EVER cut y_Lov!
    #    If NOT, the dual certifies the EXACT maximally violating 2-pt cut on P_3^3!
    # Build 1-pt & 2-pt orbits in P_3^3 (including 0!):
    # Note: 0 is adjacent to ALL other 26 vertices of P_3^3! So {0} is the ONLY independent set containing 0!
    # Therefore total indep sets of P_3^3 = 2088 + 1 = 2089!
    # Check feasibility of p_S >= 0, sum p_S = 1, matching y_Lov(0) and y_Lov(d) for all d in P_3^3 - P_3^3!
    coords_b = np.array(box, dtype=np.int64)
    # Differences in Z_7^3 -> B_3 orbit
    b3_orbs_seen: Dict[Tuple[int, int, int], int] = {}
    pair_orb_idx = np.full((m_b, m_b), -1, dtype=np.int64)
    orb_lov_val: List[float] = []
    for i in range(m_b):
        for j in range(m_b):
            df = tuple(sorted(min(int((coords_b[i, k] - coords_b[j, k]) % 7), 7 - int((coords_b[i, k] - coords_b[j, k]) % 7)) for k in range(3)))
            if df not in b3_orbs_seen:
                b3_orbs_seen[df] = len(b3_orbs_seen)
                if df == (0, 0, 0):
                    orb_lov_val.append(R7**3)
                elif all(c in (0, 1) for c in df):
                    orb_lov_val.append(0.0)
                else:
                    pa = 1.0
                    for c in df:
                        pa *= A7[c]
                    orb_lov_val.append((R7**6) * (1.0 - pa))
            pair_orb_idx[i, j] = b3_orbs_seen[df]
    n_bo = len(b3_orbs_seen)
    # Only need non-edge orbits + (0,0,0)!
    # For each subset S in indep + [{z_idx}], compute average count of each orbit!
    all_S = [x[1] for x in indep] + [(z_idx,)]
    n_all_S = len(all_S)
    # Count how many pairs (i, j) in box x box have orbit oi -> normalize
    orb_tot_pairs = np.bincount(pair_orb_idx.ravel(), minlength=n_bo).astype(np.float64)
    A_eq_rows = np.zeros((n_bo, n_all_S), dtype=np.float64)
    for si, S in enumerate(all_S):
        for u in S:
            for v in S:
                A_eq_rows[pair_orb_idx[u, v], si] += 1.0
    # Divide row oi by orb_tot_pairs[oi] -> must equal orb_lov_val[oi]
    nz_orbs = [oi for oi in range(n_bo) if orb_lov_val[oi] > 0.0]
    A_eq = np.vstack([np.ones((1, n_all_S)), A_eq_rows[nz_orbs] / orb_tot_pairs[nz_orbs, None]])
    b_eq = np.concatenate([[1.0], np.array([orb_lov_val[oi] for oi in nz_orbs])])
    # Check feasibility with L1 slack s_plus, s_minus >= 0!
    n_c = len(b_eq)
    c_feas = np.concatenate([np.zeros(n_all_S), np.ones(2 * n_c)])
    A_feas = np.hstack([A_eq, np.eye(n_c), -np.eye(n_c)])
    res_p3_2pt = linprog(c_feas, A_eq=A_feas, b_eq=b_eq, bounds=(0.0, None), method="highs")
    assert res_p3_2pt.success
    p3_2pt_slack = float(res_p3_2pt.fun)
    print(f"  [P_3^3 2-pt local polytope membership of y_Lov] L1 infeasibility = {p3_2pt_slack:.3e} ({'IN POLYTOPE -> 0 valid 2-pt P_3^3 cuts!' if p3_2pt_slack < 1e-8 else 'OUTSIDE -> valid 2-pt P_3^3 cut exists!'})")

    return {
        "n_subsets": n_sub,
        "n_neg_p_lov": n_neg_p,
        "n_neg_p_lov_with_G2_gt_1": n_neg_g2,
        "bandpass_N2_only": {
            "n_unique_N2": len(uniq_n2), "n_neg_bins": len(neg_bins_n2),
            "worst_N2": round(best_n2_val, 5), "worst_bin_val": round(min_bin_n2, 6),
            "total_neg_mass": round(best_band_n2_sum, 6),
        },
        "bandpass_N123": {
            "n_unique_triples": len(uniq_tr), "n_neg_bins": len(neg_bins_tr),
            "worst_triple": [float(v) for v in uniq_tr[worst_tr_i]], "worst_bin_val": round(float(agg_tr[worst_tr_i]), 6),
            "total_neg_mass": round(best_band_tr_sum, 6),
        },
        "poly_bandpass_by_deg": poly_res,
        "neg_subset_size_hist": sz_hist_neg,
        "P3_3_2pt_local_polytope_infeas": float(f"{p3_2pt_slack:.3e}"),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


CPP_HYP_ADMM_SRC = r"""
#include <cstdint>
#include <algorithm>

template <int C_FIX>
static inline void forward_4pt_csr_tmpl(
    int K,
    const int32_t* __restrict__ pair_i, const int32_t* __restrict__ pair_j, int n_pairs,
    const int32_t* __restrict__ ptr, const int16_t* __restrict__ t_arr, const int32_t* __restrict__ oid_arr,
    const double* __restrict__ E_tr, const double* __restrict__ E_ti,
    const double* __restrict__ ph_r, const double* __restrict__ ph_i,
    const double* __restrict__ y, double* __restrict__ M_pp_out
) {
    const size_t stride_c = (size_t)K * (size_t)K;
    alignas(32) double sr[C_FIX], si[C_FIX];
    for (int p = 0; p < n_pairs; ++p) {
        const int start = ptr[p], end = ptr[p + 1];
        if (start == end) continue;
        for (int c = 0; c < C_FIX; ++c) { sr[c] = 0.0; si[c] = 0.0; }
        for (int k = start; k < end; ++k) {
            const double val = y[oid_arr[k]];
            const int t = (int)t_arr[k];
            const double* __restrict__ er = E_tr + (size_t)t * C_FIX;
            const double* __restrict__ ei = E_ti + (size_t)t * C_FIX;
            for (int c = 0; c < C_FIX; ++c) {
                sr[c] += val * er[c];
                si[c] += val * ei[c];
            }
        }
        const int i = pair_i[p], j = pair_j[p];
        const double* __restrict__ pr = ph_r + (size_t)p * C_FIX;
        const double* __restrict__ pi = ph_i + (size_t)p * C_FIX;
        const size_t off_ij = (size_t)i * K + j;
        const size_t off_ji = (size_t)j * K + i;
        if (i != j) {
            for (int c = 0; c < C_FIX; ++c) {
                const double v = pr[c] * sr[c] - pi[c] * si[c];
                double* blk = M_pp_out + (size_t)c * stride_c;
                blk[off_ij] += v;
                blk[off_ji] += v;
            }
        } else {
            for (int c = 0; c < C_FIX; ++c) {
                const double v = pr[c] * sr[c] - pi[c] * si[c];
                M_pp_out[(size_t)c * stride_c + off_ij] += v;
            }
        }
    }
}

template <int C_FIX>
static inline void adjoint_4pt_csr_tmpl(
    int K,
    const int32_t* __restrict__ pair_i, const int32_t* __restrict__ pair_j, int n_pairs,
    const int32_t* __restrict__ ptr, const int16_t* __restrict__ t_arr, const int32_t* __restrict__ oid_arr,
    const double* __restrict__ E_tr, const double* __restrict__ E_ti,
    const double* __restrict__ ph_r, const double* __restrict__ ph_i,
    const double* __restrict__ mult_c, const double* __restrict__ Z_pp, double* __restrict__ adj_out
) {
    const size_t stride_c = (size_t)K * (size_t)K;
    alignas(32) double wr[C_FIX], wi[C_FIX];
    for (int p = 0; p < n_pairs; ++p) {
        const int start = ptr[p], end = ptr[p + 1];
        if (start == end) continue;
        const int i = pair_i[p], j = pair_j[p];
        const double sym = (i == j) ? 1.0 : 2.0;
        const double* __restrict__ pr = ph_r + (size_t)p * C_FIX;
        const double* __restrict__ pi = ph_i + (size_t)p * C_FIX;
        const size_t off_ij = (size_t)i * K + j;
        for (int c = 0; c < C_FIX; ++c) {
            const double z = sym * mult_c[c] * Z_pp[(size_t)c * stride_c + off_ij];
            wr[c] = z * pr[c];
            wi[c] = -z * pi[c];
        }
        for (int k = start; k < end; ++k) {
            const int t = (int)t_arr[k];
            const double* __restrict__ er = E_tr + (size_t)t * C_FIX;
            const double* __restrict__ ei = E_ti + (size_t)t * C_FIX;
            double acc = 0.0;
            for (int c = 0; c < C_FIX; ++c) acc += wr[c] * er[c] + wi[c] * ei[c];
            adj_out[oid_arr[k]] += acc;
        }
    }
}

extern "C" {

void canon_tuples_grp(
    int N, int n_pts, int n_tuples, int n_grp,
    const int32_t* pts_in, const int32_t* diff_tbl, const int32_t* grp_tbl,
    int32_t* out_key
) {
    int32_t tmp[4], best[4], sh[4];
    for (int t = 0; t < n_tuples; ++t) {
        const int32_t* p = pts_in + t * n_pts;
        best[0] = 1000000;
        for (int a = 0; a < n_pts; ++a) {
            int32_t anc = p[a];
            for (int k = 0; k < n_pts; ++k) sh[k] = diff_tbl[p[k] * N + anc];
            for (int g = 0; g < n_grp; ++g) {
                const int32_t* gm = grp_tbl + (size_t)g * N;
                for (int k = 0; k < n_pts; ++k) tmp[k] = gm[sh[k]];
                std::sort(tmp, tmp + n_pts);
                bool less = false;
                for (int k = 0; k < n_pts; ++k) {
                    if (tmp[k] != best[k]) { less = (tmp[k] < best[k]); break; }
                }
                if (less) for (int k = 0; k < n_pts; ++k) best[k] = tmp[k];
            }
        }
        for (int k = 0; k < n_pts; ++k) out_key[t * n_pts + k] = best[k];
    }
}

void forward_4pt_csr(
    int K, int C,
    const int32_t* pair_i, const int32_t* pair_j, int n_pairs,
    const int32_t* ptr, const int16_t* t_arr, const int32_t* oid_arr,
    const double* E_tr, const double* E_ti, const double* ph_r, const double* ph_i,
    const double* y, double* M_pp_out
) {
    if (C == 20) forward_4pt_csr_tmpl<20>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, y, M_pp_out);
    else if (C == 8) forward_4pt_csr_tmpl<8>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, y, M_pp_out);
}

void adjoint_4pt_csr(
    int K, int C,
    const int32_t* pair_i, const int32_t* pair_j, int n_pairs,
    const int32_t* ptr, const int16_t* t_arr, const int32_t* oid_arr,
    const double* E_tr, const double* E_ti, const double* ph_r, const double* ph_i,
    const double* mult_c, const double* Z_pp, double* adj_out
) {
    if (C == 20) adjoint_4pt_csr_tmpl<20>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, mult_c, Z_pp, adj_out);
    else if (C == 8) adjoint_4pt_csr_tmpl<8>(K, pair_i, pair_j, n_pairs, ptr, t_arr, oid_arr, E_tr, E_ti, ph_r, ph_i, mult_c, Z_pp, adj_out);
}

} // extern "C"
"""


def compile_hyp_lib() -> Tuple[ctypes.CDLL, str]:
    fd_c, cpp_p = tempfile.mkstemp(prefix="g21_hyp_", suffix=".cpp", dir="/tmp")
    so_p = cpp_p[:-4] + ".so"
    with os.fdopen(fd_c, "w") as f:
        f.write(CPP_HYP_ADMM_SRC)
    try:
        subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", cpp_p, "-o", so_p], check=True)
    finally:
        if os.path.exists(cpp_p):
            os.unlink(cpp_p)
    lib = ctypes.CDLL(so_p)
    i32p, i16p, f64p = ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int16), ctypes.POINTER(ctypes.c_double)
    lib.canon_tuples_grp.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, i32p, i32p, i32p, i32p]
    lib.forward_4pt_csr.argtypes = [
        ctypes.c_int, ctypes.c_int, i32p, i32p, ctypes.c_int, i32p, i16p, i32p,
        f64p, f64p, f64p, f64p, f64p, f64p,
    ]
    lib.adjoint_4pt_csr.argtypes = [
        ctypes.c_int, ctypes.c_int, i32p, i32p, ctypes.c_int, i32p, i16p, i32p,
        f64p, f64p, f64p, f64p, f64p, f64p, f64p,
    ]
    return lib, so_p


def solve_parity_hyperplane_las2(
    lib: ctypes.CDLL, n: int, opt_iters: int, opt_cap_s: float, feas_cap_s: float, rho_init: float = 4.0
) -> Dict[str, Any]:
    """Exact S_n x {+-1}-reduced Parseval ADMM + dual sandwich on Las_2^+(C_7^n[1^perp]) (n=3 or n=4)."""
    t0 = time.perf_counter()
    p = 7
    d = n - 1
    N = p**d
    # Parameterize 1^perp subset Z_7^n by free coords u in Z_7^d -> v = (u_0, ..., u_{d-1}, -sum(u) mod 7)
    u_coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int32)
    last_c = (-np.sum(u_coords, axis=1)) % p
    V = np.column_stack([u_coords, last_c]).astype(np.int32)  # (N, n)
    strides_d = np.array([p ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    is_edge = np.any(V != 0, axis=1) & np.all((V == 0) | (V == 1) | (V == 6), axis=1)
    is_ne = np.any(V != 0, axis=1) & (~is_edge)
    diff_tbl = ((u_coords[:, None, :] - u_coords[None, :, :]) % p) @ strides_d
    sum_tbl = ((u_coords[:, None, :] + u_coords[None, :, :]) % p) @ strides_d

    reps_idx_list, seen_r = [], set()
    for idx_v in np.where(is_ne)[0]:
        neg_v = int(diff_tbl[0, idx_v])
        if neg_v not in seen_r:
            seen_r.add(int(idx_v))
            reps_idx_list.append(int(idx_v))
    K = len(reps_idx_list)
    rep_idx = np.array(reps_idx_list, dtype=np.int32)
    neg_rep_idx = np.array([int(diff_tbl[0, i]) for i in rep_idx], dtype=np.int32)
    reps_V = V[rep_idx]  # (K, n)

    # Symmetry group G = S_n x {+-1} acting on V (order 2*n!)
    perms_n = list(itertools.permutations(range(n)))
    n_grp = 2 * len(perms_n)
    grp_tbl = np.zeros((n_grp, N), dtype=np.int32)
    gi = 0
    for pm in perms_n:
        Vp = V[:, list(pm)]
        # Map back to u_coords index via first d coordinates!
        grp_tbl[gi] = (Vp[:, :d] % p) @ strides_d; gi += 1
        grp_tbl[gi] = ((-Vp[:, :d]) % p) @ strides_d; gi += 1

    # Dual frequency orbits of Z_7^n / <1> under S_n x {+-1}:
    # Represent each character chi in Z_7^n / <1> by (c_0, ..., c_{d-1}, 0) -> canonicalize under shift +t*1, S_n, +-1!
    chi_counts: Dict[Tuple[int, ...], int] = {}
    chi_rep_vec: Dict[Tuple[int, ...], np.ndarray] = {}
    for u in u_coords:
        c_vec = np.append(u, 0)  # length n, last coord 0
        # Canonical key under shift by t*1, permutation S_n, sign +-1
        best_k = None
        for t in range(p):
            sh = (c_vec + t) % p
            k1 = tuple(sorted(int(x) for x in sh))
            k2 = tuple(sorted(int((-x) % p) for x in sh))
            km = min(k1, k2)
            if best_k is None or km < best_k:
                best_k = km
        assert best_k is not None
        if best_k not in chi_counts:
            chi_counts[best_k] = 0
            chi_rep_vec[best_k] = c_vec.copy()
        chi_counts[best_k] += 1
    chi_keys = sorted(chi_counts.keys())
    C = len(chi_keys)
    mult_c = np.ascontiguousarray([float(chi_counts[k]) for k in chi_keys], dtype=np.float64)
    assert int(round(float(np.sum(mult_c)))) == N
    chi_arr = np.array([chi_rep_vec[k] for k in chi_keys], dtype=np.int32)  # (C, n)

    diff_c = np.ascontiguousarray(diff_tbl, dtype=np.int32)
    grp_c = np.ascontiguousarray(grp_tbl, dtype=np.int32)
    i32p, i16p, f64p = ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_int16), ctypes.POINTER(ctypes.c_double)

    def canon_batch(arr_pts: np.ndarray) -> np.ndarray:
        arr_c = np.ascontiguousarray(arr_pts, dtype=np.int32)
        out_k = np.empty_like(arr_c)
        lib.canon_tuples_grp(
            N, arr_c.shape[1], arr_c.shape[0], n_grp,
            arr_c.ctypes.data_as(i32p), diff_c.ctypes.data_as(i32p),
            grp_c.ctypes.data_as(i32p), out_k.ctypes.data_as(i32p),
        )
        return out_k

    # 1/2/3/4-pt orbits
    orb_id: Dict[Tuple[int, ...], int] = {(0,): 0}
    oid_1 = 0
    ne_idx = np.where(is_ne)[0].astype(np.int32)
    k2 = canon_batch(np.column_stack([np.zeros(len(ne_idx), dtype=np.int32), ne_idx]))
    y2_oid_arr = np.full(N, -1, dtype=np.int32)
    for il, row in enumerate(k2):
        kt = (int(row[0]), int(row[1]))
        if kt not in orb_id:
            orb_id[kt] = len(orb_id)
        y2_oid_arr[int(ne_idx[il])] = orb_id[kt]

    pts3_sp, meta_sp = [], []
    for j in range(K):
        sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
        for t in range(N):
            if t == 0 or t == nsj:
                continue
            t2 = int(sum_tbl[t, sj])
            if is_ne[t] and is_ne[t2]:
                pts3_sp.append((0, t, t2)); meta_sp.append((j, t))
    pts3_pp, meta_pp = [], []
    for i in range(K):
        si = int(rep_idx[i])
        s2i = int(sum_tbl[si, si])
        if is_ne[s2i]:
            pts3_pp.append((0, si, s2i)); meta_pp.append((i, i, 0))
        for j in range(i + 1, K):
            sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
            if is_ne[int(diff_tbl[sj, si])]:
                pts3_pp.append((0, si, sj)); meta_pp.append((i, j, 1))
            if is_ne[int(sum_tbl[si, sj])]:
                pts3_pp.append((0, si, nsj)); meta_pp.append((i, j, 2))
    all3 = np.array(pts3_sp + pts3_pp, dtype=np.int32)
    k3 = canon_batch(all3)
    n_sp = len(pts3_sp)
    sp3_j, sp3_t, sp3_oid = [], [], []
    pp3_i, pp3_j, pp3_kind, pp3_oid = [], [], [], []
    for il in range(len(all3)):
        kt = (int(k3[il, 0]), int(k3[il, 1]), int(k3[il, 2]))
        if kt not in orb_id:
            orb_id[kt] = len(orb_id)
        oid = orb_id[kt]
        if il < n_sp:
            j, t = meta_sp[il]; sp3_j.append(j); sp3_t.append(t); sp3_oid.append(oid)
        else:
            i, j, kd = meta_pp[il - n_sp]; pp3_i.append(i); pp3_j.append(j); pp3_kind.append(kd); pp3_oid.append(oid)

    n_pairs = K * (K + 1) // 2
    pair_i = np.empty(n_pairs, dtype=np.int32)
    pair_j = np.empty(n_pairs, dtype=np.int32)
    ptr = np.zeros(n_pairs + 1, dtype=np.int32)
    t_chunks, pts4_chunks = [], []
    p_idx = 0
    for i in range(K):
        si = int(rep_idx[i])
        ne_di = is_ne[diff_tbl[:, si]]
        for j in range(i, K):
            sj = int(rep_idx[j])
            pair_i[p_idx] = i; pair_j[p_idx] = j
            w_arr = sum_tbl[:, sj]
            m4 = is_ne & is_ne[w_arr] & ne_di & is_ne[diff_tbl[w_arr, si]]
            ts = np.where(m4)[0]
            ptr[p_idx + 1] = ptr[p_idx] + len(ts)
            if len(ts) > 0:
                t_chunks.append(ts.astype(np.int16))
                blk4 = np.empty((len(ts), 4), dtype=np.int32)
                blk4[:, 0] = 0; blk4[:, 1] = si; blk4[:, 2] = ts; blk4[:, 3] = w_arr[ts]
                pts4_chunks.append(blk4)
            p_idx += 1
    t_arr = np.ascontiguousarray(np.concatenate(t_chunks), dtype=np.int16)
    pts4_all = np.vstack(pts4_chunks)
    pts4_sorted = np.sort(pts4_all, axis=1)
    pack64 = (
        (pts4_sorted[:, 0].astype(np.int64) << 27) | (pts4_sorted[:, 1].astype(np.int64) << 18)
        | (pts4_sorted[:, 2].astype(np.int64) << 9) | pts4_sorted[:, 3].astype(np.int64)
    )
    uniq_pack, inv_idx = np.unique(pack64, return_inverse=True)
    uniq_pts4 = np.column_stack([
        (uniq_pack >> 27) & 511, (uniq_pack >> 18) & 511, (uniq_pack >> 9) & 511, uniq_pack & 511
    ]).astype(np.int32)
    k4_uniq = canon_batch(uniq_pts4)
    pack_k4 = (
        (k4_uniq[:, 0].astype(np.int64) << 27) | (k4_uniq[:, 1].astype(np.int64) << 18)
        | (k4_uniq[:, 2].astype(np.int64) << 9) | k4_uniq[:, 3].astype(np.int64)
    )
    uniq_orbs4, orb4_inv = np.unique(pack_k4, return_inverse=True)
    base_oid4 = len(orb_id)
    oid4_arr = np.ascontiguousarray(base_oid4 + orb4_inv[inv_idx], dtype=np.int32)
    n_vars = base_oid4 + len(uniq_orbs4)
    del pts4_all, pts4_sorted, pack64, uniq_pack, uniq_pts4, k4_uniq, pack_k4, t_chunks, pts4_chunks

    # Phase tables (exact half-shift midpoint: using 4 == 2^{-1} mod 7 -> exp(2pi i * 4 * chi.(u-v) / 7) == exp(i pi chi.(u-v) / 7) in Z_7!)
    # CRITICAL CHECK: In Z_7, (-r_j) mod 7 is handled consistently by using 4*r_j mod 7 as the EXACT integer midpoint!
    # Wait: let's use exact mod-7 midpoint: for pair {0, r_j}, center is 4*r_j mod 7 (since 2 * 4 = 8 == 1 mod 7!),
    # so phase is exp(-2pi i * (chi . (4*r_j)) / 7)! That guarantees EXACT real symmetry for ALL chi in Z_7^n / <1>!!
    E_t = np.exp(-2j * math.pi * (V @ chi_arr.T) / 7.0)  # (N, C)
    E_tr = np.ascontiguousarray(E_t.real, dtype=np.float64)
    E_ti = np.ascontiguousarray(E_t.imag, dtype=np.float64)
    ph_0j = np.exp(-2j * math.pi * ((4 * reps_V) @ chi_arr.T) / 7.0)  # (K, C)
    ph_ij_full = np.exp(2j * math.pi * (4 * (reps_V[pair_i] - reps_V[pair_j]) @ chi_arr.T) / 7.0)  # (n_pairs, C)
    ph_r = np.ascontiguousarray(ph_ij_full.real, dtype=np.float64)
    ph_i = np.ascontiguousarray(ph_ij_full.imag, dtype=np.float64)

    ne_y2_oids = y2_oid_arr[ne_idx]
    ne_Etr = E_tr[ne_idx]
    rep_y2_oids = y2_oid_arr[rep_idx]
    sp2_w = ((1.0 + E_t[neg_rep_idx]) * ph_0j).real
    sp3_j_a = np.array(sp3_j, dtype=np.int32)
    sp3_oid_a = np.array(sp3_oid, dtype=np.int32)
    sp3_w = (E_t[np.array(sp3_t, dtype=np.int32)] * ph_0j[sp3_j_a]).real

    pp3_i_a = np.array(pp3_i, dtype=np.int32)
    pp3_j_a = np.array(pp3_j, dtype=np.int32)
    pp3_oid_a = np.array(pp3_oid, dtype=np.int32)
    pp3_w = np.empty((len(pp3_i_a), C), dtype=np.float64)
    for idx_3 in range(len(pp3_i_a)):
        ii, jj, kd = int(pp3_i_a[idx_3]), int(pp3_j_a[idx_3]), int(pp3_kind[idx_3])
        if kd == 0:
            # t = si, -si -> E_t[si] + E_t[-si] = 2 cos(2pi chi.si / 7)
            pp3_w[idx_3] = 2.0 * np.cos(2.0 * math.pi * (chi_arr @ reps_V[ii]) / 7.0)
        elif kd == 1:
            # t = 0 and t = si - sj; phase = exp(2pi i * 4 * chi.(si - sj) / 7)
            # Contribution: (1 + exp(-2pi i chi.(si-sj)/7)) * exp(2pi i * 4 * chi.(si-sj)/7) = 2 cos(2pi * 4 * chi.(si-sj)/7)
            pp3_w[idx_3] = 2.0 * np.cos(2.0 * math.pi * 4.0 * (chi_arr @ (reps_V[ii] - reps_V[jj])) / 7.0)
        else:
            # t = -sj and t = si; phase = exp(2pi i * 4 * chi.(si - sj) / 7)
            # Contribution: (exp(+2pi i chi.sj/7) + exp(-2pi i chi.si/7)) * exp(2pi i * 4 * chi.(si-sj)/7)
            # Wait: 4*(si-sj) + sj = 4*si - 3*sj = 4*(si + sj) mod 7! Check: -3 == 4 mod 7!
            # And 4*(si-sj) - si = 3*si - 4*sj = -4*(si + sj) mod 7! EXACT!!
            pp3_w[idx_3] = 2.0 * np.cos(2.0 * math.pi * 4.0 * (chi_arr @ (reps_V[ii] + reps_V[jj])) / 7.0)
    pp3_sym = np.where(pp3_i_a == pp3_j_a, 1.0, 2.0)
    mask_off_pp3 = pp3_i_a != pp3_j_a
    pp3_i_off = pp3_i_a[mask_off_pp3]; pp3_j_off = pp3_j_a[mask_off_pp3]
    diag_idx = np.arange(K)
    sqrtN = math.sqrt(N)

    def forward_A(y_vec: np.ndarray):
        y_c = np.ascontiguousarray(y_vec, dtype=np.float64)
        b_emp = np.empty(1 + K, dtype=np.float64)
        b_emp[0] = sqrtN * y_c[oid_1]
        b_emp[1:] = sqrtN * y_c[rep_y2_oids]
        b_ss = y_c[oid_1] + (y_c[ne_y2_oids] @ ne_Etr)
        b_sp = (y_c[rep_y2_oids][:, None] * sp2_w).T.copy()
        contrib_sp3 = y_c[sp3_oid_a][:, None] * sp3_w
        for ci in range(C):
            np.add.at(b_sp[ci], sp3_j_a, contrib_sp3[:, ci])
        M_pp = np.zeros((C, K, K), dtype=np.float64)
        M_pp[:, diag_idx, diag_idx] = y_c[rep_y2_oids][None, :]
        c3 = y_c[pp3_oid_a][:, None] * pp3_w
        for ci in range(C):
            np.add.at(M_pp[ci], (pp3_i_a, pp3_j_a), c3[:, ci])
            np.add.at(M_pp[ci], (pp3_j_off, pp3_i_off), c3[mask_off_pp3, ci])
        lib.forward_4pt_csr(
            K, C, pair_i.ctypes.data_as(i32p), pair_j.ctypes.data_as(i32p), n_pairs,
            ptr.ctypes.data_as(i32p), t_arr.ctypes.data_as(i16p), oid4_arr.ctypes.data_as(i32p),
            E_tr.ctypes.data_as(f64p), E_ti.ctypes.data_as(f64p), ph_r.ctypes.data_as(f64p), ph_i.ctypes.data_as(f64p),
            y_c.ctypes.data_as(f64p), M_pp.ctypes.data_as(f64p),
        )
        return b_emp, b_ss, b_sp, M_pp

    def adjoint_A(b_emp: np.ndarray, b_ss: np.ndarray, b_sp: np.ndarray, M_pp: np.ndarray) -> np.ndarray:
        adj = np.zeros(n_vars, dtype=np.float64)
        adj[oid_1] += 2.0 * mult_c[0] * sqrtN * b_emp[0]
        np.add.at(adj, rep_y2_oids, 2.0 * mult_c[0] * sqrtN * b_emp[1:])
        w_ss = mult_c * b_ss
        adj[oid_1] += float(np.sum(w_ss))
        np.add.at(adj, ne_y2_oids, ne_Etr @ w_ss)
        w_sp = (2.0 * mult_c[:, None]) * b_sp
        np.add.at(adj, rep_y2_oids, np.sum(w_sp.T * sp2_w, axis=1))
        np.add.at(adj, sp3_oid_a, np.sum(w_sp[:, sp3_j_a].T * sp3_w, axis=1))
        np.add.at(adj, rep_y2_oids, mult_c @ M_pp[:, diag_idx, diag_idx])
        z3 = M_pp[:, pp3_i_a, pp3_j_a]
        w3 = (mult_c[:, None] * z3).T * pp3_w * pp3_sym[:, None]
        np.add.at(adj, pp3_oid_a, np.sum(w3, axis=1))
        Z_c = np.ascontiguousarray(M_pp, dtype=np.float64)
        lib.adjoint_4pt_csr(
            K, C, pair_i.ctypes.data_as(i32p), pair_j.ctypes.data_as(i32p), n_pairs,
            ptr.ctypes.data_as(i32p), t_arr.ctypes.data_as(i16p), oid4_arr.ctypes.data_as(i32p),
            E_tr.ctypes.data_as(f64p), E_ti.ctypes.data_as(f64p), ph_r.ctypes.data_as(f64p), ph_i.ctypes.data_as(f64p),
            mult_c.ctypes.data_as(f64p), Z_c.ctypes.data_as(f64p), adj.ctypes.data_as(f64p),
        )
        return adj

    # Exact Parseval diagonality & adjoint check (< 1e-12!)
    W_diag = adjoint_A(*forward_A(np.ones(n_vars, dtype=np.float64)))
    rng = np.random.default_rng(2130 + n)
    y_chk = rng.uniform(0.1, 1.0, size=n_vars)
    Ay = forward_A(y_chk)
    AtAy = adjoint_A(*Ay)
    diag_err = float(np.max(np.abs(AtAy - W_diag * y_chk)) / np.max(W_diag * y_chk))
    assert diag_err < 1e-12, f"Parseval diag FAILED: {diag_err}"
    z_emp = rng.standard_normal(1 + K); z_ss = rng.standard_normal(C); z_sp = rng.standard_normal((C, K))
    z_pp = rng.standard_normal((C, K, K)); z_pp = 0.5 * (z_pp + np.swapaxes(z_pp, 1, 2))
    lhs_adj = (
        2.0 * mult_c[0] * float(np.dot(Ay[0], z_emp)) + float(np.sum(mult_c * Ay[1] * z_ss))
        + 2.0 * float(np.sum(mult_c[:, None] * Ay[2] * z_sp)) + float(np.sum(mult_c[:, None, None] * Ay[3] * z_pp))
    )
    rhs_adj = float(np.dot(y_chk, adjoint_A(z_emp, z_ss, z_sp, z_pp)))
    adj_err = abs(lhs_adj - rhs_adj) / max(1.0, abs(lhs_adj))
    assert adj_err < 1e-12, f"Adjoint check FAILED: {adj_err}"
    print(f"  [C_7^{n}[1^perp] AVX2 engine] N={N}, K={K}, C={C}, vars={n_vars:,}, valid_4={len(oid4_arr):,} | diag_err={diag_err:.2e}, adj_err={adj_err:.2e} [EXACT PASS]")

    def pack_blocks(b_emp, b_ss, b_sp, M_pp, add_const: bool = True) -> List[np.ndarray]:
        blks = []
        for ci in range(C):
            if ci == 0:
                M = np.empty((K + 2, K + 2), dtype=np.float64)
                M[0, 0] = 1.0 if add_const else 0.0
                M[0, 1:] = M[1:, 0] = b_emp
                M[1, 1] = b_ss[0]; M[1, 2:] = M[2:, 1] = b_sp[0]; M[2:, 2:] = M_pp[0]
            else:
                M = np.empty((K + 1, K + 1), dtype=np.float64)
                M[0, 0] = b_ss[ci]; M[0, 1:] = M[1:, 0] = b_sp[ci]; M[1:, 1:] = M_pp[ci]
            blks.append(M)
        return blks

    def unpack_blocks(blks: List[np.ndarray]):
        b_emp = blks[0][0, 1:].copy()
        b_ss = np.empty(C, dtype=np.float64)
        b_sp = np.empty((C, K), dtype=np.float64)
        M_pp = np.empty((C, K, K), dtype=np.float64)
        for ci in range(C):
            off = 2 if ci == 0 else 1
            b_ss[ci] = blks[ci][off - 1, off - 1]
            b_sp[ci] = blks[ci][off - 1, off:]
            M_pp[ci] = blks[ci][off:, off:]
        return b_emp, b_ss, b_sp, M_pp

    def psd_proj(M: np.ndarray, floor: float = 0.0) -> np.ndarray:
        Ms = 0.5 * (M + M.T)
        ev, vec = sp_eigh(Ms, driver="evd", check_finite=False)
        return (vec * np.maximum(ev, floor)[None, :]) @ vec.T

    def eval_dual_ub(U_list: List[np.ndarray], rho_val: float) -> Optional[float]:
        Z_psd = [psd_proj(-rho_val * U_list[ci], floor=0.0) for ci in range(C)]
        z_min = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Z_psd)
        if z_min < 0.0:
            sh = -z_min + 1e-13
            for ci in range(C):
                Z_psd[ci][np.diag_indices_from(Z_psd[ci])] += sh
            if min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Z_psd) < 0.0:
                return None
        AZ = adjoint_A(*unpack_blocks(Z_psd))
        denom = -float(AZ[oid_1]) - float(np.sum(np.maximum(0.0, AZ[1:])))
        return (float(N) * float(Z_psd[0][0, 0]) / denom) if denom > 0.0 else None

    # Strictly interior point y_int: tiny uniform independent-set mixture (0.5/N on singletons, 0.25/N^2 on pairs, 0 on 3/4-pts?
    # Better: convex mixture of empty + uniform singletons + tiny uniform independent pairs!)
    # Check: empty (weight 1-a-b) + singletons (a -> y_1 = a/N, y_{>=2} = 0) + uniform valid pairs (b -> y_1 += 2b/N, y_2 = b/(N*K), y_{>=3} = 0)!
    # That is a 100% REAL probability distribution over independent sets of size <= 2 -> STRICTLY PSD for all a, b > 0!
    y_int = np.zeros(n_vars, dtype=np.float64)
    a_m, b_m = 0.25, 0.50
    y_int[oid_1] = (a_m + 2.0 * b_m) / float(N)
    for o2 in set(int(x) for x in rep_y2_oids):
        y_int[o2] = b_m / float(N * K)
    blks_int = pack_blocks(*forward_A(y_int), add_const=True)
    min_eig_int = min(float(np.linalg.eigvalsh(M)[0]) for M in blks_int)
    assert min_eig_int > 1e-7, f"y_int not strictly interior: {min_eig_int}"

    # Phase 1: Over-relaxed Parseval ADMM + Ergodic Dual Averaging!
    y = y_int.copy()
    X_blks = [psd_proj(M, 0.0) for M in pack_blocks(*forward_A(y), add_const=True)]
    U_blks = [np.zeros_like(M) for M in X_blks]
    U_sum = [np.zeros_like(M) for M in X_blks]
    u_cnt = 0
    rho = rho_init
    alpha_relax = 1.55
    t_admm = time.perf_counter()
    best_ub: Optional[float] = None
    it_opt = 0
    for it in range(1, opt_iters + 1):
        Z_blks = [X_blks[ci] - U_blks[ci] for ci in range(C)]
        rhs = adjoint_A(*unpack_blocks(Z_blks))
        rhs[oid_1] += float(N) / rho
        y = np.maximum(0.0, rhs / W_diag)
        Ay_blks = pack_blocks(*forward_A(y), add_const=True)
        r_sq = s_sq = 0.0
        for ci in range(C):
            M_hat = alpha_relax * Ay_blks[ci] + (1.0 - alpha_relax) * X_blks[ci]
            X_new = psd_proj(M_hat + U_blks[ci], floor=0.0)
            dX = X_new - X_blks[ci]
            R_ci = Ay_blks[ci] - X_new
            U_blks[ci] += M_hat - X_new
            X_blks[ci] = X_new
            r_sq += mult_c[ci] * float(np.sum(R_ci * R_ci))
            s_sq += mult_c[ci] * float(np.sum(dX * dX))
        p_res, d_res = math.sqrt(r_sq), rho * math.sqrt(s_sq)
        it_opt = it
        if it <= 120 and it % 20 == 0:
            if p_res > 4.0 * d_res:
                rho *= 1.4
                for ci in range(C): U_blks[ci] /= 1.4
            elif d_res > 4.0 * p_res:
                rho /= 1.4
                for ci in range(C): U_blks[ci] *= 1.4
        if it > 250:
            if it % 200 == 1:
                for ci in range(C): U_sum[ci].fill(0.0)
                u_cnt = 0
            for ci in range(C): U_sum[ci] += U_blks[ci]
            u_cnt += 1
        el = time.perf_counter() - t_admm
        if it in (1, 100, 250, 450, 650, 800, 950, 1100, 1250, opt_iters) or el >= opt_cap_s:
            min_ev = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Ay_blks)
            ub_now = eval_dual_ub(U_blks, rho)
            ub_erg = eval_dual_ub([U_sum[ci] / float(u_cnt) for ci in range(C)], rho) if u_cnt >= 20 else None
            for uc in (ub_now, ub_erg):
                if uc is not None and (best_ub is None or uc < best_ub):
                    best_ub = uc
            ub_s = f"{ub_now:.4f}" if ub_now is not None else "n/a"
            erg_s = f"{ub_erg:.4f}" if ub_erg is not None else "n/a"
            print(f"    [C_7^{n}[1^p] it={it:4d} {el:4.1f}s] obj={N*y[oid_1]:.5f} | p_res={p_res:.2e}, d_res={d_res:.2e}, rho={rho:.2e}, dual_UB={ub_s}, erg_UB={erg_s}")
            if el >= opt_cap_s:
                break

    obj_raw = float(N * y[oid_1])
    obj_ref = min(obj_raw, best_ub) if best_ub is not None else obj_raw
    y_save, X_save = y.copy(), [M.copy() for M in X_blks]

    # Phase 2: Pure Feasibility Polish
    t_f0 = time.perf_counter()
    best_y, best_obj, best_ev, best_lam = y_int, float(N * y_int[oid_1]), min_eig_int, 1.0
    for ratio in (0.997, 0.9990):
        if (time.perf_counter() - t_f0) >= feas_cap_s - 0.5:
            break
        yf = y_save.copy()
        Xf = [M.copy() for M in X_save]
        Uf = [np.zeros_like(M) for M in Xf]
        y_pin = ratio * obj_ref / float(N)
        for it_f in range(1, 211):
            Z_f = [Xf[ci] - Uf[ci] for ci in range(C)]
            yf = np.maximum(0.0, adjoint_A(*unpack_blocks(Z_f)) / W_diag)
            yf[oid_1] = y_pin
            Ay_f = pack_blocks(*forward_A(yf), add_const=True)
            for ci in range(C):
                M_hat = alpha_relax * Ay_f[ci] + (1.0 - alpha_relax) * Xf[ci]
                X_new = psd_proj(M_hat + Uf[ci], floor=1.5e-6)
                Uf[ci] += M_hat - X_new
                Xf[ci] = X_new
            if it_f % 35 == 0 or it_f == 210 or (time.perf_counter() - t_f0) >= feas_cap_s:
                ev_f = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Ay_f)
                if ev_f >= 1e-10 or (time.perf_counter() - t_f0) >= feas_cap_s:
                    break
        Ay_fin = pack_blocks(*forward_A(yf), add_const=True)
        ev_f = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in Ay_fin)
        if ev_f >= 1e-10:
            lam_b = 0.0
        else:
            lo_l, hi_l = 0.0, 1.0
            for _ in range(42):
                mid_l = 0.5 * (lo_l + hi_l)
                mm = min(float(np.linalg.eigvalsh(0.5 * (((1.0 - mid_l) * Ay_fin[ci] + mid_l * blks_int[ci]) + ((1.0 - mid_l) * Ay_fin[ci] + mid_l * blks_int[ci]).T))[0]) for ci in range(C))
                if mm >= 1e-10: hi_l = mid_l
                else: lo_l = mid_l
            lam_b = hi_l
        yc = (1.0 - lam_b) * yf + lam_b * y_int
        ev_c = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in pack_blocks(*forward_A(yc), add_const=True))
        oc = float(N * yc[oid_1])
        print(f"    [feas r={ratio:.4f} tgt={ratio*obj_ref:.4f} {time.perf_counter()-t_f0:4.1f}s] obj_cert={oc:.6f} | blend={lam_b:.2e}, min_eig={ev_c:+.2e}")
        if ev_c >= 0.0 and oc > best_obj:
            best_y, best_obj, best_ev, best_lam = yc, oc, ev_c, lam_b
        if lam_b > 1e-4:
            break

    assert best_ev >= 0.0 and float(np.min(best_y)) >= 0.0
    ub_s = f"{best_ub:.6f}" if best_ub is not None else "None"
    print(f"  === [CERTIFIED Las_2^+(C_7^{n}[1^perp])] LOWER={best_obj:.6f} <= Las_2^+ <= UPPER={ub_s} | ALL {C}/{C} blocks min_eig={best_ev:+.2e} ({time.perf_counter()-t0:.2f}s) ===")
    return {
        "n": n, "N": N, "K": K, "C": C, "n_vars": n_vars, "valid_4": len(oid4_arr),
        "diag_err": float(f"{diag_err:.2e}"), "adj_err": float(f"{adj_err:.2e}"),
        "opt_iters": it_opt, "obj_raw": round(obj_raw, 6),
        "LOWER_CERT": round(best_obj, 6),
        "UPPER_CERT": round(best_ub, 6) if best_ub is not None else None,
        "lam_blend": best_lam, "min_eig_cert": best_ev,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", choices=["all", "h4_dual"], default="all")
    args = parser.parse_args()
    t_all = time.perf_counter()
    results: Dict[str, Any] = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r") as f:
            results = json.load(f)

    if args.only == "all":
        r_s2 = run_g21_s2_bandpass()
        results["G21_S2_P3_3_bandpass"] = r_s2
        print("\n=== [G21-S1(2)] Exact Parseval ADMM + Dual Sandwich on Las_2^+(C_7^n[1^perp]) (n=3 calib & n=4 target!) ===")
        lib, so_p = compile_hyp_lib()
        try:
            r_h3 = solve_parity_hyperplane_las2(lib, n=3, opt_iters=1600, opt_cap_s=5.0, feas_cap_s=2.5, rho_init=12.0)
            assert r_h3["LOWER_CERT"] <= 14.0001 and r_h3["LOWER_CERT"] >= 13.80
            if r_h3["UPPER_CERT"] is not None:
                assert r_h3["UPPER_CERT"] >= 13.9999
            r_h4 = solve_parity_hyperplane_las2(lib, n=4, opt_iters=1800, opt_cap_s=58.0, feas_cap_s=13.0, rho_init=3.0)
        finally:
            if os.path.exists(so_p):
                os.unlink(so_p)
        results["G21_S1_2_Las2_C7_3_1perp_calib"] = r_h3
        results["G21_S1_2_Las2_C7_4_1perp"] = r_h4
    else:
        print("=== [G21-S1(2) Dual Push] Tightening Zero-Solver-Trust Dual UB on Las_2^+(C_7^4[1^perp]) ===")
        lib, so_p = compile_hyp_lib()
        try:
            r_h4 = solve_parity_hyperplane_las2(lib, n=4, opt_iters=1800, opt_cap_s=74.0, feas_cap_s=0.1, rho_init=5.0)
        finally:
            if os.path.exists(so_p):
                os.unlink(so_p)
        prev = results.get("G21_S1_2_Las2_C7_4_1perp", {})
        if prev.get("LOWER_CERT", 0.0) > r_h4["LOWER_CERT"]:
            r_h4["LOWER_CERT"] = prev["LOWER_CERT"]
            r_h4["lam_blend"] = prev.get("lam_blend", 0.0)
            r_h4["min_eig_cert"] = prev.get("min_eig_cert", 0.0)
        if prev.get("UPPER_CERT") is not None and (r_h4["UPPER_CERT"] is None or prev["UPPER_CERT"] < r_h4["UPPER_CERT"]):
            r_h4["UPPER_CERT"] = prev["UPPER_CERT"]
        results["G21_S1_2_Las2_C7_4_1perp"] = r_h4
        print(f"  [MERGED C_7^4[1^perp] SANDWICH]: {r_h4['LOWER_CERT']:.6f} <= Las_2^+ <= {r_h4['UPPER_CERT']}")

    results["s2_and_hyp_elapsed_s"] = round(time.perf_counter() - t_all, 2)
    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved G21-S2 & G21-S1(2) results to {RESULTS_PATH} ({results['s2_and_hyp_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
