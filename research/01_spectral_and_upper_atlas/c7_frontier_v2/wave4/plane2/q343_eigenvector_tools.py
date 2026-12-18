#!/usr/bin/env python3
"""
q343_eigenvector_tools.py — Plane 2 Wave 4 (`P2-H3.v4`) Helper Module:
  1. Extracts canonical top-k (k=1..12, spectrum up to k=16) principal eigenvectors of Z*(chi)
     on Active_A4(n_2 = 0) character orbits of Wave 3's shift quotients Q_125 (G1=0 calibration),
     Q_343^{(1)} = C_7^4/<(1,2,3,1)>, and Q_343^{(2)} = C_7^4/<(1,1,2,2)>, complete with
     min-Lee-norm 4D coset lifts, k_ne energy distributions, 4D Lee-shell profiles, and exact
     overlaps with e_0 and Plane 1's rank-1 quartic SOS vector W_zgal_chi.
  2. Exact 4D Rank-Cliff Probe (r*_4 vs Plane 1's 2D r*_2 = 6..8 from #50) via exact full-Parseval
     subspace-projected ADMM: Pi_{V^T M V >= 0}(W) = W + V proj_PSD(-V^T W V) V^T.
  3. Exact 4D Character-Shell Ablation on Q_343^{(2)} (Active_n2_le_1, Active_all, Z_Gal, wt4<=3, FULL
     all with 1x1 Las_1 on inactive orbits).

Strictly honors FIXED-ITER-W4 (zero wall-clock stops, zero volatile keys in returned dicts),
QUOTIENT-SCOPE, S19-3, zero /tmp, zero __pycache__, -W error clean.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import math
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.linalg import eigh as sp_eigh

W3_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2")
W3_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
for _d in (str(W3_P2_DIR), str(W3_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

from p2_w3_phaseA_shift_las2 import (  # noqa: E402
    TH5,
    TH7,
    ShiftQuotientLas2Engine,
)


def lift_reps_min_lee_4d(eng: ShiftQuotientLas2Engine) -> List[Dict[str, Any]]:
    """
    For each non-edge pair representative r_b (b = 0..K-1) of Q_N = C_p^4 / <s_norm>,
    find the canonical minimum-Lee-L1-norm 4D representative in (0, r_b) + <s_norm> (mod p)
    and its antipodal mirror -(0, r_b) + <s_norm> (since M_2 pair reps are unordered +-r_b!).
    """
    p = eng.p
    s_vec = np.array(eng.s_norm, dtype=np.int64)
    out: List[Dict[str, Any]] = []
    for b in range(eng.K):
        c3 = eng.reps_arr[b]
        base4 = np.array([0, int(c3[0]), int(c3[1]), int(c3[2])], dtype=np.int64)
        best_key = None
        best_v = None
        best_lee = None
        for sgn in (1, -1):
            v0 = (sgn * base4) % p
            for t in range(p):
                cand = (v0 + t * s_vec) % p
                lee = np.minimum(cand, p - cand)
                l1 = int(np.sum(lee))
                k_ne = int(np.sum(lee >= 2))
                wt4 = int(np.sum(lee >= 1))
                lt = tuple(sorted(int(x) for x in lee))
                key = (l1, k_ne, wt4, lt, tuple(int(x) for x in cand))
                if best_key is None or key < best_key:
                    best_key = key
                    best_v = [int(x) for x in cand]
                    best_lee = list(lt)
        assert best_v is not None and best_lee is not None
        out.append({
            "rep_idx": int(b),
            "coset_3d": [int(c3[0]), int(c3[1]), int(c3[2])],
            "lift_4d_min_lee": best_v,
            "lee_type_4d": best_lee,
            "lee_l1": int(sum(best_lee)),
            "k_ne_4d": int(sum(1 for x in best_lee if x >= 2)),
            "wt4_4d": int(sum(1 for x in best_lee if x >= 1)),
        })
    return out


def canonical_eigvec_sign(u: np.ndarray) -> np.ndarray:
    """Deterministic sign normalization for bitwise reproducibility across BLAS builds."""
    if abs(float(u[0])) > 1e-6:
        return u if float(u[0]) > 0.0 else -u
    idx_max = int(np.argmax(np.abs(u)))
    return u if float(u[idx_max]) >= 0.0 else -u


def extract_active_a4_n2_0_eigenvectors(
    eng: ShiftQuotientLas2Engine,
    Z0: np.ndarray,
    Zr: np.ndarray,
    top_k: int = 12,
    spec_k: int = 16,
    export_raw_vecs: bool = True,
) -> Dict[str, Any]:
    """
    Extract canonical top-k (k=1..12, spectrum up to k=16) principal eigenvectors of Z*(chi)
    for EVERY Active_A4(n_2 = 0) character orbit of Q_N, plus aggregated spectrum & k_ne shell
    energy profiles for Plane 1 Phase B (`P1-H2.v4`).
    """
    lifts = lift_reps_min_lee_4d(eng)
    kne_arr = np.array([r["k_ne_4d"] for r in lifts], dtype=np.int32)
    lee_types = [tuple(r["lee_type_4d"]) for r in lifts]
    uniq_shells = sorted(set(lee_types))
    shell_to_reps: Dict[Tuple[int, ...], np.ndarray] = {
        sh: np.array([b for b, lt in enumerate(lee_types) if lt == sh], dtype=np.int32)
        for sh in uniq_shells
    }

    target_orbs = [ci for ci in range(1, eng.C) if bool(eng.chi_in_A[ci]) and int(eng.chi_n2[ci]) == 0]
    ks_cum = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16)

    orbits_out: List[Dict[str, Any]] = []
    tot_tr_w = 0.0
    tot_f2_w = 0.0
    cum_tr_w = {k: 0.0 for k in ks_cum}
    cum_f2_w = {k: 0.0 for k in ks_cum}
    agg_kne_top1 = {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0}
    agg_kne_top4 = {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0}
    agg_kne_top12 = {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0}
    w_top1 = w_top4 = w_top12 = 0.0

    for ci in target_orbs:
        mc = float(eng.mult_c[ci])
        Zc = 0.5 * (Zr[ci - 1] + Zr[ci - 1].T)
        ev_asc, U_asc = sp_eigh(Zc, driver="evd", check_finite=False)
        ev = np.maximum(ev_asc[::-1], 0.0)
        U = U_asc[:, ::-1]

        tr_c = float(np.sum(ev))
        f2_c = float(np.sum(ev * ev))
        tot_tr_w += mc * tr_c
        tot_f2_w += mc * f2_c
        eff_rank = (tr_c * tr_c / f2_c) if f2_c > 1e-24 else 0.0

        cum_tr_arr = np.cumsum(ev) / max(tr_c, 1e-24)
        cum_f2_arr = np.cumsum(ev * ev) / max(f2_c, 1e-24)
        r90 = int(np.searchsorted(cum_tr_arr, 0.90) + 1) if tr_c > 1e-12 else 0
        r95 = int(np.searchsorted(cum_tr_arr, 0.95) + 1) if tr_c > 1e-12 else 0
        r99 = int(np.searchsorted(cum_tr_arr, 0.99) + 1) if tr_c > 1e-12 else 0

        orb_cum_tr = {}
        orb_cum_f2 = {}
        for kv in ks_cum:
            kk = min(kv, len(ev))
            tr_k = float(np.sum(ev[:kk]))
            f2_k = float(np.sum(ev[:kk] ** 2))
            orb_cum_tr[f"k_{kv}"] = round(tr_k / max(tr_c, 1e-24), 6)
            orb_cum_f2[f"k_{kv}"] = round(f2_k / max(f2_c, 1e-24), 6)
            cum_tr_w[kv] += mc * tr_k
            cum_f2_w[kv] += mc * f2_k

        wv = eng.W_zgal_chi[ci]
        wv_norm = float(np.linalg.norm(wv))

        vecs_out: List[Dict[str, Any]] = []
        k_lim = min(top_k, len(ev))
        for j in range(k_lim):
            uj = canonical_eigvec_sign(U[:, j].copy())
            lam_j = float(ev[j])
            u_pairs = uj[1:]
            e_kne = {
                f"kne_{m}": round(float(np.sum(u_pairs[kne_arr == m] ** 2)), 6)
                for m in (1, 2, 3, 4)
            }
            if j == 0:
                w_top1 += mc * lam_j
                for m in (1, 2, 3, 4):
                    agg_kne_top1[m] += mc * lam_j * float(np.sum(u_pairs[kne_arr == m] ** 2))
            if j < 4:
                w_top4 += mc * lam_j
                for m in (1, 2, 3, 4):
                    agg_kne_top4[m] += mc * lam_j * float(np.sum(u_pairs[kne_arr == m] ** 2))
            if j < 12:
                w_top12 += mc * lam_j
                for m in (1, 2, 3, 4):
                    agg_kne_top12[m] += mc * lam_j * float(np.sum(u_pairs[kne_arr == m] ** 2))

            shell_rows = []
            for sh, b_ids in shell_to_reps.items():
                vals = u_pairs[b_ids]
                shell_rows.append({
                    "lee_type_4d": list(sh),
                    "k_ne_4d": int(sum(1 for x in sh if x >= 2)),
                    "n_reps": int(len(b_ids)),
                    "energy": round(float(np.sum(vals * vals)), 6),
                    "signed_mean": round(float(np.mean(vals)), 6),
                })
            shell_rows.sort(key=lambda r: -r["energy"])

            w_cos = float(np.dot(uj, wv) / wv_norm) if wv_norm > 1e-12 else 0.0
            entry: Dict[str, Any] = {
                "rank_idx": int(j + 1),
                "eigval": round(lam_j, 6),
                "trace_frac": round(lam_j / max(tr_c, 1e-24), 6),
                "frob2_frac": round((lam_j * lam_j) / max(f2_c, 1e-24), 6),
                "e0_overlap": round(float(uj[0]), 6),
                "e0_energy": round(float(uj[0] * uj[0]), 6),
                "w_zgal_cos_overlap": round(w_cos, 6),
                "energy_by_4d_kne": e_kne,
                "top6_4d_lee_shells": shell_rows[:6],
            }
            if export_raw_vecs:
                entry["vec_entries"] = [round(float(x), 6) for x in uj]
            vecs_out.append(entry)

        orbits_out.append({
            "cid": int(ci),
            "omega_4d": [int(x) for x in eng.omega_c[ci]],
            "wt4": int(eng.chi_wt4[ci]),
            "n2": int(eng.chi_n2[ci]),
            "mult": int(round(mc)),
            "block_dim": int(len(ev)),
            "trace": round(tr_c, 6),
            "frob2": round(f2_c, 6),
            "weighted_trace": round(mc * tr_c, 6),
            "effective_rank_tr2_over_frob2": round(eff_rank, 4),
            "rank_90pct_trace": r90,
            "rank_95pct_trace": r95,
            "rank_99pct_trace": r99,
            "top16_eigs": [round(float(x), 6) for x in ev[: min(spec_k, len(ev))]],
            "cumulative_trace_capture": orb_cum_tr,
            "cumulative_frob2_capture": orb_cum_f2,
            "top12_eigenvectors": vecs_out,
        })

    # Also record overall non-DC dual trace for context
    tot_all_nondc_tr = float(sum(float(eng.mult_c[c + 1]) * float(np.trace(Zr[c])) for c in range(eng.C - 1)))
    return {
        "p": eng.p,
        "shift_vec": list(eng.s_norm),
        "N_cosets": eng.N,
        "K_reps": eng.K,
        "n_active_a4_n2_0_orbits": len(orbits_out),
        "n_active_a4_n2_0_chars": int(sum(o["mult"] for o in orbits_out)),
        "weighted_trace_active_a4_n2_0": round(tot_tr_w, 6),
        "share_of_all_nondc_trace": round(tot_tr_w / max(tot_all_nondc_tr, 1e-24), 6),
        "aggregate_cumulative_trace_capture": {
            f"k_{kv}": round(cum_tr_w[kv] / max(tot_tr_w, 1e-24), 6) for kv in ks_cum
        },
        "aggregate_cumulative_frob2_capture": {
            f"k_{kv}": round(cum_f2_w[kv] / max(tot_f2_w, 1e-24), 6) for kv in ks_cum
        },
        "aggregate_kne_pair_energy_top1": {
            f"kne_{m}": round(agg_kne_top1[m] / max(w_top1, 1e-24), 6) for m in (1, 2, 3, 4)
        },
        "aggregate_kne_pair_energy_top4": {
            f"kne_{m}": round(agg_kne_top4[m] / max(w_top4, 1e-24), 6) for m in (1, 2, 3, 4)
        },
        "aggregate_kne_pair_energy_top12": {
            f"kne_{m}": round(agg_kne_top12[m] / max(w_top12, 1e-24), 6) for m in (1, 2, 3, 4)
        },
        "orbits": orbits_out,
        "rep_4d_lifts": lifts if export_raw_vecs else [],
    }


def probe_4d_rank_cliff_q343(
    eng: ShiftQuotientLas2Engine,
    Z0_full: np.ndarray,
    Zr_full: np.ndarray,
    full_dual_ub: float,
    ranks: Sequence[int] = (1, 2, 4, 6, 8, 12, 16, 24, 32),
    opt_iters: int = 240,
    rho_init: float = 5.0,
) -> Dict[str, Any]:
    """
    EXACT 4D Rank-Cliff Probe (direct 4D test of Plane 1's #50 2D rank cliff r*=6..8)!
    On Q_343, restricts EVERY non-DC dual block Z*(chi) to span(e_0, u_1(chi), ..., u_r(chi))
    via exact 3-stage tail-averaged Subspace PDHG (Z_c = V_c S_c V_c^T, S_c >= 0, dim <= r+1).
    Zero-solver-trust certified box-dual UBs at every rank r!
    """
    _ = rho_init  # kept in signature for compatibility
    th_p = TH5 if eng.p == 5 else TH7
    th_q = (th_p ** 4) / float(eng.p)
    full_gap = max(th_q - float(full_dual_ub), 1e-12)

    U_list: List[np.ndarray] = []
    ev_list: List[np.ndarray] = []
    tot_nondc_tr = 0.0
    for c in range(eng.C - 1):
        Zc = 0.5 * (Zr_full[c] + Zr_full[c].T)
        ev_a, U_a = sp_eigh(Zc, driver="evd", check_finite=False)
        ev_d = np.maximum(ev_a[::-1], 0.0)
        U_d = U_a[:, ::-1]
        ev_list.append(ev_d)
        U_list.append(U_d)
        tot_nondc_tr += float(eng.mult_c[c + 1]) * float(np.sum(ev_d))

    e0 = np.zeros((eng.K + 1, 1), dtype=np.float64)
    e0[0, 0] = 1.0
    Zr_buf = np.zeros((eng.C - 1, eng.K + 1, eng.K + 1), dtype=np.float64)

    rows: List[Dict[str, Any]] = []
    for r in ranks:
        V_list: List[np.ndarray] = []
        tr_cap_r = 0.0
        for c in range(eng.C - 1):
            kk = min(int(r), eng.K + 1)
            tr_cap_r += float(eng.mult_c[c + 1]) * float(np.sum(ev_list[c][:kk]))
            mat = np.hstack([e0, U_list[c][:, :kk]])
            Q_orth, R_tri = np.linalg.qr(mat, mode="reduced")
            keep = np.abs(np.diag(R_tri)) > 1e-10
            V_list.append(np.ascontiguousarray(Q_orth[:, keep], dtype=np.float64))

        y = eng.build_interior_classical_y()
        Z0 = np.zeros((eng.K + 2, eng.K + 2), dtype=np.float64)
        S_list = [np.zeros((Vc.shape[1], Vc.shape[1]), dtype=np.float64) for Vc in V_list]
        Z0_avg = np.zeros_like(Z0)
        S_avg = [np.zeros_like(Sc) for Sc in S_list]
        n_avg = 0
        s1 = int(0.45 * opt_iters)
        s2 = int(0.75 * opt_iters)
        avg_start = int(0.72 * opt_iters)

        for it in range(1, opt_iters + 1):
            eta = 0.20 if it <= s1 else (1.00 if it <= s2 else 3.20)
            tau = eta / eng.D_diag
            sig = 0.99 / eta

            for c in range(eng.C - 1):
                Vc = V_list[c]
                Zr_buf[c] = (Vc @ S_list[c]) @ Vc.T
            AZ = eng.adjoint_A(Z0, Zr_buf)
            AZ[eng.oid_1] += float(eng.N)
            y_new = np.maximum(0.0, y + tau * AZ)
            y_new[1:] = np.minimum(y_new[1:], float(y_new[eng.oid_1]))
            y_bar = 2.0 * y_new - y
            y = y_new

            A0, Ar = eng.forward_A(y_bar, add_C0=True)
            Z0 = eng._psd_proj(Z0 - sig * A0, 0.0)
            for c in range(eng.C - 1):
                Vc = V_list[c]
                S_list[c] = eng._psd_proj(S_list[c] - sig * (Vc.T @ Ar[c] @ Vc), 0.0)

            if it >= avg_start:
                Z0_avg += Z0
                for c in range(eng.C - 1):
                    S_avg[c] += S_list[c]
                n_avg += 1

        def eval_sub_dual(Z0_d: np.ndarray, S_d: List[np.ndarray]) -> Tuple[float, float, float]:
            Z0c = 0.5 * (Z0_d + Z0_d.T)
            z_ev = float(np.linalg.eigvalsh(Z0c)[0])
            for c in range(eng.C - 1):
                Sc = 0.5 * (S_d[c] + S_d[c].T)
                z_ev = min(z_ev, float(np.linalg.eigvalsh(Sc)[0]))
                Vc = V_list[c]
                Zr_buf[c] = (Vc @ Sc) @ Vc.T
            if z_ev < -1e-10:
                return float("inf"), float("inf"), z_ev
            if z_ev < 0.0:
                sh = -z_ev + 1e-13
                Z0c = Z0c + sh * np.eye(Z0c.shape[0])
                for c in range(eng.C - 1):
                    Vc = V_list[c]
                    Zr_buf[c] += sh * (Vc @ Vc.T)
                z_ev = 0.0
            AZ_d = eng.adjoint_A(Z0c, Zr_buf)
            r0 = float(eng.N) * float(Z0c[0, 0]) / max(-float(AZ_d[eng.oid_1]), 1e-12)
            denom = -float(AZ_d[eng.oid_1]) - float(np.sum(np.maximum(0.0, AZ_d[1:])))
            ub = float(eng.N) * float(Z0c[0, 0]) / denom if denom > 1e-12 else float("inf")
            return r0, ub, z_ev

        r0_l, ub_l, ev_l = eval_sub_dual(Z0, S_list)
        r0_a, ub_a, ev_a = eval_sub_dual(Z0_avg / max(n_avg, 1), [Sc / max(n_avg, 1) for Sc in S_avg])
        if ub_a <= ub_l:
            best_ub, best_r0, best_z_ev = ub_a, r0_a, ev_a
        else:
            best_ub, best_r0, best_z_ev = ub_l, r0_l, ev_l

        gap = th_q - best_ub if math.isfinite(best_ub) else 0.0
        rows.append({
            "rank_r": int(r),
            "max_subspace_dim_with_e0": int(r + 1),
            "dual_trace_capture_frac": round(tr_cap_r / max(tot_nondc_tr, 1e-24), 6),
            "primal_raw": round(float(eng.N * y[eng.oid_1]), 6),
            "dual_r0_raw": round(best_r0, 6) if math.isfinite(best_r0) else None,
            "certified_dual_ub_quotient": round(best_ub, 6) if math.isfinite(best_ub) else None,
            "lifted_shift_dual_ub": round(float(eng.p) * best_ub, 6) if math.isfinite(best_ub) else None,
            "gap_below_lovasz": round(gap, 6) if math.isfinite(best_ub) else None,
            "share_of_full_las2_gap": round(gap / full_gap, 6) if math.isfinite(best_ub) else None,
            "dual_min_eig": float(best_z_ev),
        })

    return {
        "p": eng.p,
        "shift_vec": list(eng.s_norm),
        "lovasz_quotient_th_p4_over_p": round(th_q, 6),
        "full_las2_dual_ub_quotient": round(float(full_dual_ub), 6),
        "opt_iters_per_rank": int(opt_iters),
        "rank_ladder": rows,
    }


def probe_4d_shell_ablation_q343(
    eng: ShiftQuotientLas2Engine,
    opt_iters: int = 320,
    rho_init: float = 5.0,
) -> Dict[str, Any]:
    """
    Exact 4D Character-Shell Ablation on Q_N (all shells retain 1x1 Las_1 scalar PSD on inactive orbits
    so Lovasz TH_p^4 / p is ALWAYS embedded inside every shell!).
    """
    th_p = TH5 if eng.p == 5 else TH7
    th_q = (th_p ** 4) / float(eng.p)
    masks = [
        ("Active_n2_le_1_plus_Las1_all", (eng.chi_wt4 == 0) | (eng.chi_in_A & (eng.chi_n2 <= 1))),
        ("Active_all_plus_Las1_all", (eng.chi_wt4 == 0) | eng.chi_in_A),
        ("Z_Gal_plus_DC_plus_Las1_all", (eng.chi_wt4 == 0) | eng.chi_in_Z),
        ("wt4_le_3_plus_Las1_all", (eng.chi_wt4 <= 3)),
        ("FULL_all_orbits", np.ones(eng.C, dtype=bool)),
    ]

    results: List[Dict[str, Any]] = []
    full_gap = None
    for name, act_m in masks:
        act_rest = [c for c in range(eng.C - 1) if bool(act_m[c + 1])]
        inact_rest = [c for c in range(eng.C - 1) if not bool(act_m[c + 1])]
        y = eng.build_interior_classical_y()
        A0, Ar = eng.forward_A(y, add_C0=True)
        X0 = eng._psd_proj(A0, 0.0)
        Xr = Ar.copy()
        for c in act_rest:
            Xr[c] = eng._psd_proj(Ar[c], 0.0)
        for c in inact_rest:
            Xr[c, 0, 0] = max(0.0, float(Ar[c, 0, 0]))
        U0 = np.zeros_like(X0)
        Ur = np.zeros_like(Xr)
        rho = float(rho_init)
        best_ub = float("inf")

        for it in range(1, opt_iters + 1):
            Z0_r = X0 - U0
            Z0_r[0, 0] -= 1.0
            rhs = eng.adjoint_A(Z0_r, Xr - Ur)
            rhs[eng.oid_1] += float(eng.N) / rho
            y = np.maximum(0.0, rhs / eng.D_diag)
            y[1:] = np.minimum(y[1:], float(y[eng.oid_1]))
            A0, Ar = eng.forward_A(y, add_C0=True)
            M0h = 1.65 * A0 - 0.65 * X0
            X0n = eng._psd_proj(M0h + U0, 0.0)
            U0 += M0h - X0n
            X0 = X0n
            for c in act_rest:
                Mch = 1.65 * Ar[c] - 0.65 * Xr[c]
                Xcn = eng._psd_proj(Mch + Ur[c], 0.0)
                Ur[c] += Mch - Xcn
                Xr[c] = Xcn
            for c in inact_rest:
                a00 = float(Ar[c, 0, 0])
                x00 = float(Xr[c, 0, 0])
                u00 = float(Ur[c, 0, 0])
                m00 = 1.65 * a00 - 0.65 * x00
                x00_n = max(0.0, m00 + u00)
                u00_n = u00 + m00 - x00_n
                Xr[c] = Ar[c].copy()
                Xr[c, 0, 0] = x00_n
                Ur[c].fill(0.0)
                Ur[c, 0, 0] = u00_n
            if it in (opt_iters // 2, opt_iters):
                Z0_c = eng._psd_proj(-rho * U0, 0.0)
                Zr_c = np.zeros_like(Ur)
                for c in act_rest:
                    Zr_c[c] = eng._psd_proj(-rho * Ur[c], 0.0)
                for c in inact_rest:
                    Zr_c[c, 0, 0] = max(0.0, -rho * float(Ur[c, 0, 0]))
                AZ = eng.adjoint_A(Z0_c, Zr_c)
                denom = -float(AZ[eng.oid_1]) - float(np.sum(np.maximum(0.0, AZ[1:])))
                if denom > 1e-12:
                    ub = float(eng.N) * float(Z0_c[0, 0]) / denom
                    if ub < best_ub:
                        best_ub = ub

        gap = th_q - best_ub if math.isfinite(best_ub) else 0.0
        results.append({
            "shell_name": name,
            "n_active_orbits": int(np.sum(act_m)),
            "n_active_chars": int(round(float(np.sum(eng.mult_c[act_m])))),
            "active_char_frac": round(float(np.sum(eng.mult_c[act_m])) / float(eng.N), 6),
            "primal_raw": round(float(eng.N * y[eng.oid_1]), 6),
            "certified_box_dual_ub": round(best_ub, 6) if math.isfinite(best_ub) else None,
            "lifted_shift_dual_ub": round(float(eng.p) * best_ub, 6) if math.isfinite(best_ub) else None,
            "gap_below_lovasz": round(gap, 6) if math.isfinite(best_ub) else None,
        })
        if name == "FULL_all_orbits":
            full_gap = max(gap, 1e-12)

    for row in results:
        if row["gap_below_lovasz"] is not None and full_gap is not None:
            row["share_of_full_gap"] = round(float(row["gap_below_lovasz"]) / full_gap, 6)
        else:
            row["share_of_full_gap"] = None

    return {
        "p": eng.p,
        "shift_vec": list(eng.s_norm),
        "lovasz_quotient_th_p4_over_p": round(th_q, 6),
        "opt_iters": int(opt_iters),
        "shells": results,
    }
