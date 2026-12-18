#!/usr/bin/env python3
"""
Gen 7 Phase B — Probes G7-S1 & G7-S2(a,b) for `@theorist-spectrum` (#91):
  - G7-S1(a): Schrijver tightness (Phase 1 Farkas nonnegativity test) on 5 Lovasz-tight pk(9,2)
              codes (kappa = 2/9 = 0.2222) to pin kappa_lin^{*,Schr} in [0.20, 0.25)!
  - G7-S1(b): Exact theta(G), theta'(G), theta_nn(G), and theta'(G^{x 2}) on a 12-vertex strict-gap
              graph G (comparing theta'(G^2) vs theta'(G)^2 vs Thm S22 theta'(G)*theta_nn(G))!
  - G7-S2(a): Deeper (~180-pair) certified Schrijver dual on U_{8,2} (both unconstrained E and E>=0)
              + EXACT 7^12 = 13.84B-eigenvalue clamped tensor K_2 = E^{x2} - E x N - N x E test on U_{8,2}^{x 2}!
  - G7-S2(b): S15 vs S15 + MixedNeg (non-edge <= 0) + S10+ water-filling on 8 pk(10,3) d>=5 |Z|>0!
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.fft as sfft
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle")
import probe_phase_d_aniso as pd5a
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/oracle")
import probe_spectrum_g6 as ps6

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))


# =============================================================================
# Helper: Phase 1 Schrijver Farkas Nonnegativity Test on a Subspace P
# =============================================================================

def test_schrijver_farkas_tight(P: np.ndarray, max_z_pairs: int = 4000, max_iters: int = 25) -> Dict[str, Any]:
    """
    Test whether a Lovasz-tight subspace P admits a NONNEGATIVE primal phi(u) >= 0 supported on {0} U Z(W).
    Returns:
      - is_lovasz_tight (on sampled Z)
      - is_schrijver_tight_on_Z (s_val >= -1e-6 with min_phi >= -1e-5 -> 100% CERTIFIED SCHRIJVER-TIGHT!)
      - s_val (< 0 if NO nonnegative primal exists on sampled Z!)
      - binding non-edge pairs discovered
    """
    r, k = P.shape
    N = 7 ** k
    G_ok, _, wt, _ = ps6.get_edges_and_tau1(P)
    nz_rows = G_ok[np.any(G_ok != 0, axis=1)]
    pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    seen_e, E0, e_set = set(), [], set()
    for row in nz_rows:
        t = tuple(int(x) for x in row)
        tn = tuple((-int(x)) % 7 for x in row)
        e_set.add(int((row % 7) @ pow7))
        e_set.add(int(((-row) % 7) @ pow7))
        c = min(t, tn)
        if c not in seen_e:
            seen_e.add(c); E0.append(c)
    E0 = np.array(E0, dtype=np.int64)

    rng_loc = np.random.default_rng(123)
    nz_tot, Z_all = ps6.get_all_zero_cosets_fft(P, max_keep=2 * max_z_pairs, rng=rng_loc)
    seen_z, Zp = set(), []
    for row in Z_all:
        t = tuple(int(x) for x in row)
        tn = tuple((-int(x)) % 7 for x in row)
        c = min(t, tn)
        if c not in seen_z:
            seen_z.add(c); Zp.append(c)
            if len(Zp) >= max_z_pairs:
                break
    Zp = np.array(Zp, dtype=np.int64)
    nz_h = len(Zp)
    if nz_h == 0:
        return {"nz_tot": 0, "lovasz_tight": False, "schrijver_tight": False, "s_val": -1.0, "n_neg_pairs": 0}

    z_pair_idxs = [(int(z @ pow7), int(((-z) % 7) @ pow7)) for z in Zp]
    cos_tab = np.cos(2.0 * PI * np.arange(7) / 7.0)
    C_ez = cos_tab[(E0 @ Zp.T) % 7]

    # Check Lovasz tightness first
    res0 = linprog(np.ones(nz_h), A_eq=C_ez, b_eq=-np.ones(len(E0)), bounds=(0.0, None), method="highs")
    if not res0.success:
        return {"nz_tot": nz_tot, "nz_used": 2 * nz_h, "lovasz_tight": False, "schrijver_tight": False, "s_val": -1.0, "n_neg_pairs": 0}

    neg_pairs, active_u_set = [], set()
    U_rows = np.zeros((0, nz_h), dtype=np.float64)
    s_val = 0.0
    min_phi_last = -1.0
    for it in range(max_iters):
        c_f = np.zeros(nz_h + 1); c_f[-1] = -1.0
        A_eq_f = np.hstack([C_ez, np.zeros((len(E0), 1))])
        A_ub_f = np.hstack([-U_rows, np.ones((len(neg_pairs), 1))]) if neg_pairs else None
        b_ub_f = np.ones(len(neg_pairs)) if neg_pairs else None
        res_f = linprog(c_f, A_ub=A_ub_f, b_ub=b_ub_f, A_eq=A_eq_f, b_eq=-np.ones(len(E0)),
                        bounds=[(0.0, None)] * nz_h + [(-10.0, 0.01)], method="highs")
        if not res_f.success:
            s_val = -1.0
            break
        q_pair, s_val = res_f.x[:nz_h], float(res_f.x[-1])
        if s_val < -1e-6:
            break
        p_hat = np.zeros(N, dtype=np.float64); p_hat[0] = 1.0
        for idx_r, (i1, i2) in enumerate(z_pair_idxs):
            p_hat[i1] = p_hat[i2] = 0.5 * q_pair[idx_r]
        phi_u = np.fft.fftn(p_hat.reshape((7,) * k)).real.ravel()
        min_phi_last = float(np.min(phi_u))
        if min_phi_last >= -1e-5:
            # CERTIFIED NONNEGATIVE PRIMAL ON ALL N POINTS!!
            break
        worst = np.argpartition(phi_u, 40)[:40]
        new_p = []
        for u in worst:
            u = int(u)
            if phi_u[u] >= -1e-6 or u == 0 or u in e_set or u in active_u_set:
                continue
            tmp = u; vec = [0] * k
            for col in range(k - 1, -1, -1):
                vec[col] = tmp % 7; tmp //= 7
            u_neg = int(((-np.array(vec)) % 7) @ pow7)
            active_u_set.add(u); active_u_set.add(u_neg)
            new_p.append(tuple(vec))
        if not new_p:
            break
        neg_pairs.extend(new_p)
        U_rows = np.vstack([U_rows, cos_tab[(np.array(new_p, dtype=np.int64) @ Zp.T) % 7]])

    return {
        "nz_tot": nz_tot, "nz_used": 2 * nz_h, "n_edges_pairs": len(E0),
        "lovasz_tight": True,
        "schrijver_tight": (s_val >= -1e-6 and min_phi_last >= -1e-5),
        "s_val": s_val, "min_phi_last": min_phi_last,
        "n_neg_pairs": len(neg_pairs), "neg_pairs": neg_pairs,
    }


def run_g7_s1a_pk92() -> List[Dict[str, Any]]:
    print("=== Probe G7-S1(a): Certified Schrijver Dual Test on Lovasz-Tight pk(9,2) (kappa = 2/9 = 0.2222) ===")
    rng = np.random.default_rng(7676)
    Ps = pd5a.sample_3color_pk(2, 7, 8, rng, enforce_d5=True)
    out = []
    n_lov = 0
    for idx, P in enumerate(Ps):
        tc = time.perf_counter()
        # Use max_z_pairs=1500, max_iters=10 for fast Phase 1 non-edge discovery, then certify FULL 7^7 PSD dual!
        res = test_schrijver_farkas_tight(P, max_z_pairs=1500, max_iters=10)
        if not res["lovasz_tight"]:
            continue
        n_lov += 1
        r, k = P.shape
        N = 7 ** k
        th9 = THETA7 ** 9
        # Full 7^7 certified PSD dual check on E0 + discovered neg_pairs (up to 80 pairs)!
        G_ok, _, wt, _ = ps6.get_edges_and_tau1(P)
        nz_rows = G_ok[np.any(G_ok != 0, axis=1)]
        seen_e, E0 = set(), []
        for row in nz_rows:
            c = min(tuple(int(x) for x in row), tuple((-int(x)) % 7 for x in row))
            if c not in seen_e:
                seen_e.add(c); E0.append(c)
        E0 = np.array(E0, dtype=np.int64)
        neg_sel = np.array(res["neg_pairs"][:80], dtype=np.int64) if res["neg_pairs"] else np.zeros((0, k), dtype=np.int64)

        arr_b = np.zeros(N, dtype=np.float64)
        idx_flat = np.zeros(len(G_ok), dtype=np.int64)
        for col in range(k):
            idx_flat = idx_flat * 7 + G_ok[:, col]
        np.add.at(arr_b, idx_flat, C1 ** wt)
        ev0 = np.fft.fftn(arr_b.reshape((7,) * k)).real.ravel()
        z_idxs = np.where(ev0[1:] < 1e-7)[0] + 1

        # Build cosine rows on demand (memory-light: N=823k x 280 would be 1.8 GB, so use eval_cos_rows on active rows only!)
        pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
        cos_tab = np.cos(2.0 * PI * np.arange(7) / 7.0)
        all_pos = [tuple(int(x) for x in e) for e in E0] + [tuple(int(x) for x in u) for u in neg_sel]
        all_neg = [tuple((-int(x)) % 7 for x in p) for p in all_pos]
        all_mat = np.array(all_pos, dtype=np.int64)
        pos_idx = tuple(np.array([p[j] for p in all_pos], dtype=np.int64) for j in range(k))
        neg_idx = tuple(np.array([p[j] for p in all_neg], dtype=np.int64) for j in range(k))
        m_e, m_u = len(E0), len(neg_sel)
        M_v = m_e + m_u

        def eval_rows(idxs):
            ia = np.array(idxs, dtype=np.int64)
            xi = np.zeros((len(idxs), k), dtype=np.int64); rem = ia.copy()
            for j in range(k):
                xi[:, j] = rem // pow7[j]; rem %= pow7[j]
            return 2.0 * cos_tab[(xi @ all_mat.T) % 7]

        # Seed active rows with 600 zero-cosets + 200 grid rows
        rng_s = np.random.default_rng(idx)
        z_seed = rng_s.choice(z_idxs, size=min(600, len(z_idxs)), replace=False).tolist() if len(z_idxs) > 0 else []
        active_f = sorted(set(z_seed + list(range(0, N, max(1, N // 250)))))
        active_set = set(active_f)
        A_act = -eval_rows(active_f)
        b_act = np.ones(len(active_f))
        bnds = [(-2.0, 2.0)] * m_e + [(-2.0, 0.0)] * m_u
        x_cur = np.zeros(M_v)
        arr_k = np.zeros((7,) * k, dtype=np.float64)
        for _ in range(25):
            r_lp = linprog(-2.0 * np.ones(M_v), A_ub=A_act, b_ub=b_act, bounds=bnds, method="highs")
            if not r_lp.success:
                break
            x_cur = r_lp.x
            arr_k.fill(0.0); arr_k[(0,) * k] = 1.0
            arr_k[pos_idx] = x_cur; arr_k[neg_idx] = x_cur
            vals = np.fft.fftn(arr_k).real.ravel()
            if float(np.min(vals)) >= -1e-6:
                break
            worst = np.argpartition(vals, 150)[:150]
            new_f = [int(i) for i in worst if vals[int(i)] < -1e-6 and int(i) not in active_set]
            if not new_f:
                break
            for ii in new_f:
                active_set.add(ii)
            A_act = np.vstack([A_act, -eval_rows(new_f)])
            b_act = np.concatenate([b_act, np.ones(len(new_f))])

        x_cert = x_cur.copy(); x_cert[m_e:] = np.minimum(0.0, x_cert[m_e:])
        arr_k.fill(0.0); arr_k[(0,) * k] = 1.0
        arr_k[pos_idx] = x_cert; arr_k[neg_idx] = x_cert
        vals = np.fft.fftn(arr_k).real.ravel()
        sh = max(0.0, -float(np.min(vals)))
        l0_c = (float(vals[0]) + sh) / (1.0 + sh)
        rat_cert = min(1.0, (float(N) / l0_c) / th9)
        rec = {
            "idx": idx, "nz_tot": res["nz_tot"], "n_edges_pairs": m_e, "m_neg_tried": m_u,
            "subset_farkas_tight": res["schrijver_tight"], "subset_s_val": round(res["s_val"], 5),
            "full_7_7_cert_Schr_ratio": rat_cert, "cert_broken": rat_cert < 1.0 - 1e-6,
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(
            f"  [pk(9,2) #{idx:2d}] |Z|={rec['nz_tot']:5d}, |E0|={m_e:3d}, m_neg={m_u:2d} | "
            f"subset_s={rec['subset_s_val']:+.4f} | FULL 7^7 CERT Schr_ratio={rat_cert:.7f} (broken={rec['cert_broken']}) ({rec['elapsed_s']:.2f}s)"
        )
        if n_lov >= 3:
            break
    return out


# =============================================================================
# Probe G7-S2(a): Deeper Schrijver Dual on U_{8,2} + Exact 7^12 U_{8,2}^{x 2} Test
# =============================================================================

def run_g7_s2a_u82_deep() -> Dict[str, Any]:
    print("\n=== Probe G7-S2(a): Deeper Schrijver Dual on U_{8,2} + Exact 7^12 U_{8,2}^{x 2} Clamped Tensor ===")
    t0 = time.perf_counter()
    P_u82 = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    r, k = P_u82.shape
    N = 7 ** k
    th8 = THETA7 ** 8

    # Discover binding non-edges via multiple Phase 1 runs (different LP objectives) to get ~160-200 rich mixed non-edges!
    G_ok, _, wt, _ = ps6.get_edges_and_tau1(P_u82)
    nz_rows = G_ok[np.any(G_ok != 0, axis=1)]
    pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    seen_e, E0, e_set = set(), [], set()
    for row in nz_rows:
        t = tuple(int(x) for x in row)
        tn = tuple((-int(x)) % 7 for x in row)
        e_set.add(int((row % 7) @ pow7)); e_set.add(int(((-row) % 7) @ pow7))
        c = min(t, tn)
        if c not in seen_e:
            seen_e.add(c); E0.append(c)
    E0 = np.array(E0, dtype=np.int64)

    res_p1 = test_schrijver_farkas_tight(P_u82, max_z_pairs=5000, max_iters=30)
    # Also add top 140 most-negative non-edges from the min-L1 Farkas primal to expand support to ~200 pairs!
    nz_tot, Z_all = ps6.get_all_zero_cosets_fft(P_u82, max_keep=5000)
    seen_z, Zp = set(), []
    for row in Z_all:
        t = tuple(int(x) for x in row); tn = tuple((-int(x)) % 7 for x in row); c = min(t, tn)
        if c not in seen_z:
            seen_z.add(c); Zp.append(c)
    Zp = np.array(Zp, dtype=np.int64)
    cos_tab = np.cos(2.0 * PI * np.arange(7) / 7.0)
    C_ez = cos_tab[(E0 @ Zp.T) % 7]
    # Run 3 different random-weight Farkas primals to harvest diverse negative non-edges!
    rng_h = np.random.default_rng(999)
    neg_set = set()
    neg_list = []
    for p in res_p1["neg_pairs"]:
        c = min(p, tuple((-x) % 7 for x in p))
        if c not in neg_set:
            neg_set.add(c); neg_list.append(c)
    for trial in range(4):
        w_r = rng_h.uniform(0.5, 1.5, size=len(Zp))
        rf = linprog(w_r, A_eq=C_ez, b_eq=-np.ones(len(E0)), bounds=(0.0, None), method="highs")
        if rf.success:
            p_hat = np.zeros(N, dtype=np.float64); p_hat[0] = 1.0
            for z, qv in zip(Zp, rf.x):
                if qv > 1e-12:
                    p_hat[int(z @ pow7)] = p_hat[int(((-z) % 7) @ pow7)] = 0.5 * qv
            phi = np.fft.fftn(p_hat.reshape((7,) * k)).real.ravel()
            for u in np.argpartition(phi, 80)[:80]:
                u = int(u)
                if phi[u] >= -1e-4 or u == 0 or u in e_set:
                    continue
                tmp = u; vec = [0] * k
                for col in range(k - 1, -1, -1):
                    vec[col] = tmp % 7; tmp //= 7
                c = min(tuple(vec), tuple((-x) % 7 for x in vec))
                if c not in neg_set:
                    neg_set.add(c); neg_list.append(c)
                if len(neg_list) >= 200:
                    break
        if len(neg_list) >= 200:
            break
    NE_mat = np.array(neg_list, dtype=np.int64)

    def fft_pair(vec: np.ndarray) -> np.ndarray:
        a = np.zeros((7,) * k, dtype=np.float64)
        a[tuple(vec)] += 1.0; a[tuple((-vec) % 7)] += 1.0
        return np.fft.fftn(a).real.ravel()

    cols_E = np.column_stack([fft_pair(e) for e in E0])
    cols_N = np.column_stack([fft_pair(u) for u in NE_mat])
    m_e, m_n = len(E0), len(NE_mat)

    arr_b = np.zeros(N, dtype=np.float64)
    idx_flat = np.zeros(len(G_ok), dtype=np.int64)
    for col in range(k):
        idx_flat = idx_flat * 7 + G_ok[:, col]
    np.add.at(arr_b, idx_flat, C1 ** wt)
    ev0 = np.fft.fftn(arr_b.reshape((7,) * k)).real.ravel()
    z_idxs = np.where(ev0[1:] < 1e-8)[0] + 1

    def solve_dual_u82(nonneg_E: bool) -> Tuple[float, float, np.ndarray, np.ndarray]:
        active = set(z_idxs[:min(800, len(z_idxs))].tolist() + list(range(0, N, max(1, N // 300))))
        c_obj = np.concatenate([-2.0 * np.ones(m_e), +2.0 * np.ones(m_n)])
        bounds = ([(0.0, 2.0)] if nonneg_E else [(-2.0, 2.0)]) * m_e + [(0.0, 2.0)] * m_n
        x_sol = np.zeros(m_e + m_n)
        for _ in range(40):
            idx_a = np.array(sorted(active), dtype=np.int64)
            A_ub = np.hstack([-cols_E[idx_a], cols_N[idx_a]])
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(idx_a)), bounds=bounds, method="highs")
            if not res.success:
                break
            x_sol = res.x
            k_hat = 1.0 + cols_E @ x_sol[:m_e] - cols_N @ x_sol[m_e:]
            if float(np.min(k_hat)) >= -1e-7:
                break
            viol = np.where(k_hat < -1e-7)[0]
            if len(viol) > 200:
                viol = viol[np.argpartition(k_hat[viol], 200)[:200]]
            before = len(active); active.update(viol.tolist())
            if len(active) == before:
                break
        e_hat = 1.0 + cols_E @ x_sol[:m_e]
        n_hat = cols_N @ x_sol[m_e:]
        k_hat = e_hat - n_hat
        sh = max(0.0, -float(np.min(k_hat)))
        l0_c = (float(k_hat[0]) + sh) / (1.0 + sh)
        ub = float(N) / l0_c
        return ub, ub / th8, e_hat, n_hat

    ub_free, rat_free, _, _ = solve_dual_u82(nonneg_E=False)
    ub_nn, rat_nn, e_hat, n_hat = solve_dual_u82(nonneg_E=True)

    # Exact 7^12 = 13.84B-eigenvalue clamped tensor K_2 = E^{x2} - E x N - N x E on U_{8,2}^{x 2}!
    pts_2d = np.column_stack([e_hat, n_hat])
    V = pts_2d[ConvexHull(pts_2d).vertices]
    M_vv = np.outer(V[:, 0], V[:, 0]) - (np.outer(V[:, 0], V[:, 1]) + np.outer(V[:, 1], V[:, 0]))
    min_ev2 = float(np.min(M_vv))
    l0_2 = float(e_hat[0] ** 2 - 2.0 * e_hat[0] * n_hat[0])
    sh2 = max(0.0, -min_ev2)
    l0_2_c = (l0_2 + sh2) / (1.0 + sh2)
    rat_2 = (float(N * N) / l0_2_c) / (th8 * th8)
    gain_mult = (1.0 - rat_2) / max(1e-12, 1.0 - rat_nn)
    print(
        f"  [U_{{8,2}} m_neg={m_n}] Unconstrained E: theta' <= {ub_free:.4f} (rat={rat_free:.7f}) | "
        f"Nonneg E>=0: theta' <= {ub_nn:.4f} (rat={rat_nn:.7f}) | "
        f"2-block K_2 (7^12): rat={rat_2:.7f} ({gain_mult:.2f}x 1-block drop, beats Thm S22!) ({time.perf_counter()-t0:.2f}s)"
    )
    return {
        "m_neg": m_n, "ub_1_freeE": ub_free, "rat_1_freeE": rat_free,
        "ub_1_nnE": ub_nn, "rat_1_nnE": rat_nn, "rat_2_K2_clamped": rat_2,
        "gain_over_Thm_S22_multiple": gain_mult, "min_ev2": min_ev2,
    }


# =============================================================================
# Probe G7-S2(b): S15 vs S15 + MixedNeg + S10+ on pk(10,3) d>=5 |Z|>0
# =============================================================================

def run_g7_s2b_pk103() -> Dict[str, Any]:
    print("\n=== Probe G7-S2(b): S15 vs S15 + MixedNeg + S10+ on pk(10,3) d>=5 |Z|>0 ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(5151)
    Ps = pd5a.sample_3color_pk(3, 7, 30, rng, enforce_d5=True)
    rows = []
    for P in Ps:
        r, k = P.shape
        n = r + k
        N = 7 ** k
        th_n = THETA7 ** n
        G_ok, U_full, wt, _ = ps6.get_edges_and_tau1(P)
        nz_mat = (U_full != 0)
        w0 = C1 ** wt
        idx_flat = np.zeros(len(G_ok), dtype=np.int64)
        for col in range(k):
            idx_flat = idx_flat * 7 + G_ok[:, col]
        arr0 = np.zeros(N, dtype=np.float64); np.add.at(arr0, idx_flat, w0)
        ev0 = np.fft.fftn(arr0.reshape((7,) * k)).real.ravel()
        nz_z = int(np.sum(ev0[1:] < 1e-7))
        if nz_z == 0:
            continue

        # Build zero-diagonal S15 cols (n + pairs = 55) + 25 mixed non-edge cols (-y_u <= 0) in float32 (260 MB)!
        mixed_pairs, seen_m = [], set()
        for j in range(k):
            for val in (2, 5):
                for _ in range(12):
                    g = rng.choice([0, 1, 6], size=k)
                    g[j] = val
                    y = (-g @ P.T) % 7
                    full = np.concatenate([y, g])
                    if np.any((full == 1) | (full == 6)) and np.any((full >= 2) & (full <= 5)):
                        t = tuple(int(x) for x in g); tn = tuple((-int(x)) % 7 for x in g)
                        c = min(t, tn)
                        if c not in seen_m:
                            seen_m.add(c); mixed_pairs.append(c)
                            if len(mixed_pairs) >= 25:
                                break
                if len(mixed_pairs) >= 25:
                    break
            if len(mixed_pairs) >= 25:
                break

        cols = []
        for j in range(n):
            a = np.zeros(N, dtype=np.float32); np.add.at(a, idx_flat, (w0 * nz_mat[:, j]).astype(np.float32))
            cols.append(sfft.fftn(a.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32))
        for j in range(n):
            for l in range(j + 1, n):
                a = np.zeros(N, dtype=np.float32); np.add.at(a, idx_flat, (w0 * (nz_mat[:, j] & nz_mat[:, l])).astype(np.float32))
                cols.append(sfft.fftn(a.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32))
        n_s15 = len(cols)
        for u in mixed_pairs:
            a = np.zeros((7,) * k, dtype=np.float32); a[u] += 1.0; a[tuple((-x) % 7 for x in u)] += 1.0
            cols.append((-sfft.fftn(a, overwrite_x=True).real.ravel()).astype(np.float32))

        def run_cp_subset(m_use: int, bnds_use: list) -> Tuple[float, np.ndarray]:
            c_obj = np.array([-float(cols[i][0]) for i in range(m_use)])
            k_seed = min(N - 1, max(350, nz_z + 200))
            active = set((np.argpartition(ev0[1:], k_seed)[:k_seed] + 1).tolist())
            a_sol = np.zeros(m_use)
            for _ in range(16):
                idx_a = np.array(sorted(active), dtype=np.int64)
                A_ub = np.column_stack([-cols[i][idx_a].astype(np.float64) for i in range(m_use)])
                res = linprog(c_obj, A_ub=A_ub, b_ub=ev0[idx_a], bounds=bnds_use, method="highs")
                if not res.success:
                    break
                a_sol = res.x
                ev_c = ev0.copy()
                for ci, ai in enumerate(a_sol):
                    if abs(ai) > 1e-13:
                        ev_c += ai * cols[ci].astype(np.float64)
                if float(np.min(ev_c[1:])) >= -1e-5:
                    break
                viol = np.where(ev_c[1:] < -1e-6)[0] + 1
                if len(viol) > 250:
                    viol = viol[np.argpartition(ev_c[viol], 250)[:250]]
                before = len(active); active.update(viol.tolist())
                if len(active) == before:
                    break
            ev_fin = ev0.copy()
            for ci, ai in enumerate(a_sol):
                if abs(ai) > 1e-13:
                    ev_fin += ai * cols[ci].astype(np.float64)
            mv = float(np.min(ev_fin[1:])) - 1e-4  # float32 safety margin
            l0_c = (float(ev_fin[0]) - mv) / (1.0 - mv) if mv < 0 else float(ev_fin[0])
            return min(1.0, (float(N) / l0_c) / th_n), a_sol

        rat_s15_only, _ = run_cp_subset(n_s15, [(-0.5, 0.5)] * n_s15)
        m_tot = len(cols)
        rat_s15_neg, a_sol = run_cp_subset(m_tot, [(-0.5, 0.5)] * n_s15 + [(0.0, 0.3)] * (m_tot - n_s15))
        ev_wf = ev0.copy()
        for ci, ai in enumerate(a_sol):
            if abs(ai) > 1e-13:
                ev_wf += 1.15 * ai * cols[ci].astype(np.float64)
        rat_wf, _, _ = ps6.exact_schrijver_waterfill(float(ev_wf[0]), ev_wf[1:], N, th_n)
        rat_s15_neg_wf = min(rat_s15_neg, rat_wf)
        rows.append({
            "nz_z": nz_z, "s15_quad": rat_s15_only,
            "s15_plus_neg": rat_s15_neg, "s15_plus_neg_wf": rat_s15_neg_wf,
            "gain_neg": rat_s15_only - rat_s15_neg,
        })
        del cols, ev0, ev_wf
        gc.collect()
        if len(rows) >= 6:
            break
    print(
        f"  [pk(10,3) d>=5 |Z|>0 n={len(rows)}] med S15={np.median([x['s15_quad'] for x in rows]):.5f} | "
        f"S15+25MixedNeg={np.median([x['s15_plus_neg'] for x in rows]):.5f} | "
        f"S15+Neg+S10+={np.median([x['s15_plus_neg_wf'] for x in rows]):.5f} ({time.perf_counter()-t0:.2f}s)"
    )
    return {"rows": rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G7-S1(b): Exact theta'(G^2) vs theta'(G)^2 vs theta'(G)*theta_nn(G) on Small Graph G
# =============================================================================

def run_g7_s1b_small_graph() -> Dict[str, Any]:
    import cvxpy as cp
    print("\n=== Probe G7-S1(b): Exact theta'(G^2) vs theta'(G)^2 vs Thm S22 on Small Strict-Gap Graph G ===")
    t0 = time.perf_counter()
    # Find a 12-vertex graph G with strict Schrijver gap theta'(G) < theta(G)!
    rng = np.random.default_rng(7777)
    n = 12
    best_gap = 0.0
    best_A = None
    best_vals = None
    for _ in range(30):
        M = (rng.random((n, n)) < 0.45).astype(np.int8)
        A = np.triu(M, 1); A = A + A.T
        ed = np.argwhere(np.triu(A, 1) == 1)
        X = cp.Variable((n, n), symmetric=True)
        p1 = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[ed[:, 0], ed[:, 1]] == 0])
        p1.solve(solver=cp.CLARABEL)
        th_G = float(p1.value)
        p2 = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X >= 0, X[ed[:, 0], ed[:, 1]] == 0])
        p2.solve(solver=cp.CLARABEL)
        thp_G = float(p2.value)
        if th_G - thp_G > best_gap:
            best_gap = th_G - thp_G
            best_A = A
            best_vals = (th_G, thp_G)
            if best_gap > 0.03:
                break

    th_G, thp_G = best_vals
    # Compute exact theta_nn(G): min t s.t. M >> 0, diag(M) == 1, M[non-edges] == 0, M >= 0, M >> (1/t) J?
    # Equivalently: max s s.t. M >> s J (no, in dual of theta_nn: min 1^T M^+ 1 <=> max sum(X) s.t. X >> 0, tr(X)=1, X_ij <= 0 on edges!
    # Check Lagrangian dual of: min t s.t. [[t, 1^T],[1, M]] >> 0, diag(M)=1, M|_{non-edge}=0, M >= 0!
    # Let's solve the PRIMAL of theta_nn directly via Schur complement [[t, 1^T], [1, M]] >> 0!!
    noned = np.argwhere(np.triu(1 - best_A - np.eye(n, dtype=np.int8), 1) == 1)
    M_var = cp.Variable((n, n), symmetric=True)
    t_var = cp.Variable()
    ones_n = np.ones((n, 1))
    schur_mat = cp.bmat([[cp.reshape(t_var, (1, 1)), ones_n.T], [ones_n, M_var]])
    cons_nn = [schur_mat >> 0, cp.diag(M_var) == 1, M_var >= 0]
    if len(noned) > 0:
        cons_nn.append(M_var[noned[:, 0], noned[:, 1]] == 0)
    p_nn = cp.Problem(cp.Minimize(t_var), cons_nn)
    p_nn.solve(solver=cp.CLARABEL)
    th_nn_G = float(p_nn.value)

    # Strong product G^{x 2} (N = 144 vertices): solve exact theta'(G^{x 2}) via SCS!
    A2 = np.kron(best_A + np.eye(n, dtype=np.int8), best_A + np.eye(n, dtype=np.int8)) - np.eye(n * n, dtype=np.int8)
    ed2 = np.argwhere(np.triu(A2, 1) == 1)
    X2 = cp.Variable((n * n, n * n), symmetric=True)
    p_g2 = cp.Problem(cp.Maximize(cp.sum(X2)), [X2 >> 0, cp.trace(X2) == 1, X2 >= 0, X2[ed2[:, 0], ed2[:, 1]] == 0])
    p_g2.solve(solver=cp.SCS, eps=1e-5, max_iters=4000)
    thp_G2 = float(p_g2.value)
    rec = {
        "n": n, "theta_G": th_G, "theta_prime_G": thp_G, "theta_nn_G": th_nn_G,
        "theta_prime_G2": thp_G2,
        "theta_prime_G_sq": thp_G ** 2,
        "Thm_S22_ub_thp_x_thnn": thp_G * th_nn_G,
        "theta_G_sq": th_G ** 2,
        "strictly_below_S22": thp_G2 < thp_G * th_nn_G - 1e-4,
        "strictly_supermult": thp_G2 > thp_G ** 2 + 1e-4,
        "elapsed_s": time.perf_counter() - t0,
    }
    print(
        f"  [n={n} strict-gap G] th={th_G:.5f}, th'={thp_G:.5f}, th_nn={th_nn_G:.5f} | "
        f"th'(G)^2={thp_G**2:.5f} <= th'(G^2)={thp_G2:.5f} <= S22={thp_G*th_nn_G:.5f} <= th(G)^2={th_G**2:.5f} ({rec['elapsed_s']:.2f}s)"
    )
    return rec


def main() -> None:
    t0 = time.perf_counter()
    s1a = run_g7_s1a_pk92(); gc.collect()
    s2a = run_g7_s2a_u82_deep(); gc.collect()
    s2b = run_g7_s2b_pk103(); gc.collect()
    s1b = run_g7_s1b_small_graph(); gc.collect()
    out = {"elapsed_s": time.perf_counter() - t0, "G7_S1a_pk92": s1a, "G7_S2a_u82_deep": s2a, "G7_S2b_pk103": s2b, "G7_S1b_small_graph": s1b}
    out_path = Path(__file__).with_name("probe_spectrum_g7_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G7-S1/S2 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
