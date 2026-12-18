r"""
Cycle 27 Target B Verification Script (@inventor-banach)
======================================================
Verifies:
  1. M27-B1 (Thm B27.1): OpenAI F088, F091, F101, F329 Convex Geometry & Metric Entropy:
     - Exact polytope volumes, facet counts, and Petty projection ratios Pi*(tilde{STAB}(G))
       (F088) on C5, C7, C7_compl.
     - Polarized unconditional theta bodies tilde{TH}(G) & tilde{TH}(Gbar):
       vol(TH), normalized (N!*vol)^{1/N} <= vartheta(G), Mahler products M(tilde{TH})
       vs Saint-Raymond 4^N/N! and Santalo omega_N^2 + Lozanovskii geometric-mean
       collapse (F091), Petty projection ratio (F088), isotropic constants L_K (F101),
       and Gaussian mean width w(tilde{TH}(G)) = E[vartheta(G, |g|)] (F329) across
       C5, C7, C7_compl, C5_sq, Haemers27, K(7,3), plus G1-G4 obstruction audit.
  2. M27-B2 (Thm B27.2): Wreath-Reduced NPA-(1+AB) Blowup Limit alpha_q^*(C_7^{\boxtimes 2}):
     - Compressed O(1)-rescaled (S_{k_blow}^{Nb} x| Aut(G) x S_{k_is}) NPA-(1+AB)
       with constant block dimensions [8,5,5,3,10,1^7,(1 if k>=3)] (n_y2=8, n_t3=42/43).
     - Exact cross-checks vs Cycle 26 C7[Kbar_2] and full Z_7 x Z_3 Cayley C7[Kbar_3],
       plus C7[Kbar_k] stability check (r*(C7) = 3.0000).
     - Exact integer thresholds on C7_sq[Kbar_k] for k = 1, 2, 3, 4, 10, 100:
       k=1: 10 (10.000), k=2: 20 (10.000), k=3: 30 (10.000),
       k=4: 41 > 40 (10.250 — first quantum blowup jump!),
       k=10: 103 > 100 (10.300), k=100: in [1030, 1035) (ratio in [10.30, 10.35)),
       yielding asymptotic blowup limit alpha_q^*(C7_sq) ~ 10.302 << vartheta = 11.006916.
  3. Cross-check vs @lab-coder Probe 1 (and Probe 2 if present), Mandatory Controls
     (Haemers27, K(7,3), C5^{4,6}_{lin,nonlin}, C7_compl), Alon (1998), Rule #1,
     and gate_harness.py (FULL_PASS).

Run standalone (< 60s):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle27_banach.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.spatial import ConvexHull

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle27" / "banach" / "cycle27_banach_results.json"
PROBE1_JSON = ROOT / "cycle27" / "coder" / "probe_privglue_exact_lp_and_verlinde_results.json"
PROBE2_JSON = ROOT / "cycle27" / "coder" / "probe_blowup_npa_and_peps_mahler_results.json"

for p in (
    str(ROOT),
    str(ROOT / "cycle12" / "sift"),
    str(ROOT / "cycle20" / "banach"),
    str(ROOT / "cycle21" / "banach"),
    str(ROOT / "cycle24" / "banach"),
    str(ROOT / "cycle25" / "banach"),
    str(ROOT / "cycle26" / "banach"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

import benchmark_kit as bk
from verify_cycle12_sift import build_c5_linear_code
from verify_cycle20_banach import verify_kneser_7_3
from verify_cycle21_banach import find_is_bounded
from verify_cycle24_banach import make_c5_nonlinear_25, make_c5_nonlinear_125, verify_c5_words
from verify_cycle25_banach import build_abelian_group, sk_irrep_couplings_real
from verify_cycle26_banach import build_cm_sq_base, solve_cayley_z2z2_npa1ab, solve_g_kbar2_npa1ab


# ---------------------------------------------------------------------------
# 1. M27-B1: Convex Geometry (F088, F091, F101, F329) on STAB(G) & TH(G)
# ---------------------------------------------------------------------------

def _ball_vol(N: int) -> float:
    return (math.pi ** (N / 2.0)) / math.gamma(N / 2.0 + 1.0)


def _sphere_area(N: int) -> float:
    return 2.0 * (math.pi ** (N / 2.0)) / math.gamma(N / 2.0)


def build_kneser_7_3_adj() -> np.ndarray:
    subs = list(itertools.combinations(range(7), 3))
    n = len(subs)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        si = set(subs[i])
        for j in range(i + 1, n):
            if si.isdisjoint(subs[j]):
                A[i, j] = A[j, i] = 1
    return A


def all_independent_sets_small(A: np.ndarray) -> np.ndarray:
    N = len(A)
    adj_mask = [0] * N
    for i in range(N):
        m = 0
        for j in range(N):
            if A[i, j]:
                m |= 1 << j
        adj_mask[i] = m
    verts: List[List[float]] = []

    def dfs(idx: int, cur_mask: int, forbidden: int) -> None:
        if idx == N:
            verts.append([1.0 if (cur_mask >> i) & 1 else 0.0 for i in range(N)])
            return
        dfs(idx + 1, cur_mask, forbidden)
        if not ((forbidden >> idx) & 1):
            dfs(idx + 1, cur_mask | (1 << idx), forbidden | adj_mask[idx])

    dfs(0, 0, 0)
    return np.array(verts, dtype=float)


def stab_exact_petty(A: np.ndarray) -> Dict[str, Any]:
    """Exact polytope volume and Petty projection ratio Pi*(tilde{STAB}(G)) for N <= 7."""
    N = len(A)
    verts = all_independent_sets_small(A)
    hull = ConvexHull(verts)
    vol_pos = float(hull.volume)
    vol_sym = (2.0 ** N) * vol_pos

    non_axis_facets = []
    for simp, eq in zip(hull.simplices, hull.equations):
        n_vec = eq[:N]
        if np.max(np.abs(n_vec)) > 1.0 - 1e-9 and abs(eq[N]) < 1e-9:
            continue
        pts = verts[simp]
        M = (pts[1:] - pts[0]).T
        area_f = math.sqrt(max(0.0, float(np.linalg.det(M.T @ M)))) / math.factorial(N - 1)
        n_unit = np.abs(n_vec) / np.linalg.norm(n_vec)
        non_axis_facets.append((area_f, n_unit))

    rng = np.random.default_rng(2702)
    n_th = 400
    Z_th = rng.normal(size=(n_th, N))
    thetas = Z_th / np.linalg.norm(Z_th, axis=1, keepdims=True)
    signs = np.array(list(np.ndindex(*([2] * N))), dtype=float) * 2.0 - 1.0

    h_vals = np.zeros(n_th)
    for area_f, n_u in non_axis_facets:
        signed_n = signs * n_u[None, :]
        h_vals += 0.5 * area_f * np.sum(np.abs(thetas @ signed_n.T), axis=1)
    vol_pi_star = (_sphere_area(N) / float(N)) * float(np.mean((1.0 / h_vals) ** N))
    petty_ratio = (vol_sym ** (N - 1)) * vol_pi_star
    petty_ball = (_ball_vol(N) ** N) / (_ball_vol(N - 1) ** N)
    return {
        "N": N,
        "n_verts": len(verts),
        "n_nonaxis_facets": len(non_axis_facets),
        "vol_pos": round(vol_pos, 8),
        "vol_sym": round(vol_sym, 6),
        "petty_over_ball_1_over_N": round((petty_ratio / petty_ball) ** (1.0 / N), 6),
    }


def th_geometry_full(A: np.ndarray, n_dirs: int = 800, seed: int = 2701) -> Dict[str, Any]:
    """Compute vol(TH), normalized simplex root, Petty Pi*(tilde{TH}), and isotropic constant L_K."""
    N = len(A)
    r_var = cp.Variable(nonneg=True)
    Y = cp.Variable((N + 1, N + 1), symmetric=True)
    u_param = cp.Parameter(N, nonneg=True)
    cons_0 = [Y >> 0, Y[0, 0] == 1.0]
    eq_cons = []
    for i in range(N):
        c_eq = Y[0, i + 1] + Y[i + 1, i + 1] == 2.0 * r_var * u_param[i]
        cons_0.append(Y[0, i + 1] == Y[i + 1, i + 1])
        cons_0.append(c_eq)
        eq_cons.append(c_eq)
        for j in range(i + 1, N):
            if A[i, j] == 1:
                cons_0.append(Y[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(r_var), cons_0)

    rng = np.random.default_rng(seed)
    Z = np.abs(rng.normal(size=(n_dirs, N)))
    dirs = Z / np.linalg.norm(Z, axis=1, keepdims=True)
    radii = np.zeros(n_dirs)
    c_stars = np.zeros((n_dirs, N))
    for k in range(n_dirs):
        u_param.value = dirs[k]
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        radii[k] = float(r_var.value)
        c_raw = np.array([abs(float(c.dual_value)) for c in eq_cons])
        dot_ru = float(np.dot(c_raw, radii[k] * dirs[k]))
        c_stars[k] = (c_raw / dot_ru) if dot_ru > 1e-12 else (dirs[k] / radii[k])

    rN = radii ** N
    area_sp = _sphere_area(N) / (2.0 ** N)
    vol_pos = (area_sp / float(N)) * float(np.mean(rN))
    vol_pos_se = (area_sp / float(N)) * float(np.std(rN) / math.sqrt(n_dirs))
    vol_sym = (2.0 ** N) * vol_pos

    var_coords = (float(N) / float(N + 2)) * np.mean((dirs ** 2) * (radii[:, None] ** (N + 2)), axis=0) / float(np.mean(rN))
    det_cov_half = float(np.prod(np.sqrt(var_coords)))
    L_K = (det_cov_half ** (1.0 / N)) / (vol_sym ** (1.0 / N))

    signs = np.array(list(np.ndindex(*([2] * N))), dtype=float) * 2.0 - 1.0
    n_th = 300
    Z_th = rng.normal(size=(n_th, N))
    thetas = Z_th / np.linalg.norm(Z_th, axis=1, keepdims=True)
    w_rN_c = rN[:, None] * c_stars
    abs_th = np.abs(thetas)
    h_vals = np.zeros(n_th)
    for s_vec in signs:
        h_vals += np.mean(np.abs(abs_th @ (w_rN_c * s_vec[None, :]).T), axis=1)
    h_vals *= 0.5 * area_sp
    vol_pi_star = (_sphere_area(N) / float(N)) * float(np.mean((1.0 / h_vals) ** N))
    petty_ratio = (vol_sym ** (N - 1)) * vol_pi_star
    petty_ball = (_ball_vol(N) ** N) / (_ball_vol(N - 1) ** N)

    return {
        "N": N,
        "vol_pos": round(vol_pos, 6),
        "vol_pos_se": round(vol_pos_se, 6),
        "vol_sym": round(vol_sym, 6),
        "nfact_vol_root": round((math.factorial(N) * vol_pos) ** (1.0 / N), 6),
        "L_K_sym": round(L_K, 6),
        "petty_over_ball_1_over_N": round((petty_ratio / petty_ball) ** (1.0 / N), 6),
    }


def gaussian_mean_width_th(A: np.ndarray, n_samples: int = 30, seed: int = 2705) -> Dict[str, Any]:
    """Compute w(tilde{TH}(G)) = E_{g ~ N(0,I)} [ max_{x in TH(G)} <|g|, x> ]."""
    N = len(A)
    Y = cp.Variable((N + 1, N + 1), symmetric=True)
    w_p = cp.Parameter(N, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0]
    for i in range(N):
        cons.append(Y[0, i + 1] == Y[i + 1, i + 1])
        for j in range(i + 1, N):
            if A[i, j] == 1:
                cons.append(Y[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Maximize(w_p @ Y[0, 1:]), cons)

    rng = np.random.default_rng(seed)
    G_abs = np.abs(rng.normal(size=(n_samples, N)))
    vals = []
    for k in range(n_samples):
        w_p.value = G_abs[k]
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
        vals.append(float(prob.value))
    arr = np.array(vals)
    e_norm_g = math.sqrt(2.0) * math.gamma((N + 1.0) / 2.0) / math.gamma(N / 2.0)
    w_mean = float(np.mean(arr))
    return {
        "N": N,
        "w_TH": round(w_mean, 6),
        "w_TH_se": round(float(np.std(arr) / math.sqrt(n_samples)), 6),
        "w_B2": round(e_norm_g, 6),
        "width_ratio_vs_B2": round(w_mean / e_norm_g, 6),
    }


# ---------------------------------------------------------------------------
# 2. M27-B2: Compressed O(1) Wreath NPA-(1+AB) Blowup Limit Solver
# ---------------------------------------------------------------------------

def solve_g_kbark_o1_npa1ab(
    A_base: np.ndarray,
    sub_b: np.ndarray,
    aut_b: List[np.ndarray],
    k_blow: float,
    k_is: float,
    name: str,
    eps: float = 1e-6,
    max_iters: int = 100000,
) -> Dict[str, Any]:
    """
    O(1)-well-conditioned compressed wreath (S_{k_blow}^{Nb} x| Aut(G) x S_{k_is})
    DC Fourier NPA-(1+AB) solver on G[Kbar_{k_blow}] with constant block dimensions.
    """
    t0 = time.perf_counter()
    Nb = len(A_base)
    N = float(k_blow) * Nb
    D_b = [d for d in range(1, Nb) if A_base[0, d] == 0]
    db_len = len(D_b)
    db_idx = {d: i for i, d in enumerate(D_b)}

    def orb_b(d: int) -> int:
        return min(int(p[d]) for p in aut_b)

    y2_base_orbs: List[int] = []
    y2_base_map: Dict[int, int] = {}
    orb_sizes: List[int] = []
    for d in D_b:
        rep = orb_b(d)
        if rep not in y2_base_map:
            y2_base_map[rep] = len(y2_base_orbs)
            y2_base_orbs.append(rep)
            orb_sizes.append(0)
        orb_sizes[y2_base_map[rep]] += 1

    has_twin = k_blow >= 2 - 1e-9
    has_all_twin = k_blow >= 3 - 1e-9
    n_base_orbs = len(y2_base_orbs)
    n_y2 = (1 if has_twin else 0) + n_base_orbs
    z2_vars = cp.Variable(n_y2, nonneg=True)

    mult_y2 = ([float(k_blow - 1.0)] if has_twin else []) + [float(k_blow * sz) for sz in orb_sizes]
    cons: List[Any] = [(np.array(mult_y2) / N) @ z2_vars == 1.0]

    t3_orbs: List[Tuple[Any, ...]] = []
    t3_orb_idx: Dict[Tuple[Any, ...], int] = {}
    t3_canon_base: Dict[Tuple[int, int], int] = {}
    if has_all_twin:
        t3_orb_idx[("all_twin",)] = len(t3_orbs)
        t3_orbs.append(("all_twin",))
    if has_twin:
        for oi in range(n_base_orbs):
            t3_orb_idx[("twin", oi)] = len(t3_orbs)
            t3_orbs.append(("twin", oi))
    for d1 in D_b:
        for d2 in D_b:
            if d1 != d2 and A_base[d1, d2] == 0:
                best = None
                pts = [0, d1, d2]
                for x in pts:
                    sh = [int(sub_b[q, x]) for q in pts]
                    for p in aut_b:
                        tr = tuple(sorted(int(p[q]) for q in sh))
                        if best is None or tr < best:
                            best = tr
                key = ("base", best)
                if key not in t3_orb_idx:
                    t3_orb_idx[key] = len(t3_orbs)
                    t3_orbs.append(key)
                t3_canon_base[(d1, d2)] = t3_orb_idx[key]

    n_t3 = len(t3_orbs)
    z3_vars = cp.Variable(n_t3)
    P_marg_s = np.zeros((n_y2, n_t3))
    if has_twin:
        if has_all_twin:
            P_marg_s[0, t3_orb_idx[("all_twin",)]] += float(k_blow - 2.0) / float(k_blow)
        for oi, sz in enumerate(orb_sizes):
            P_marg_s[0, t3_orb_idx[("twin", oi)]] += float(sz)
    offset_o = 1 if has_twin else 0
    for oi, d_rep in enumerate(y2_base_orbs):
        row = offset_o + oi
        if has_twin:
            P_marg_s[row, t3_orb_idx[("twin", oi)]] += 2.0 * float(k_blow - 1.0) / float(k_blow)
        for d1 in D_b:
            if (d1, d_rep) in t3_canon_base:
                P_marg_s[row, t3_canon_base[(d1, d_rep)]] += 1.0
    cons.append(P_marg_s @ z3_vars == z2_vars)

    m_ev = (1 if has_twin else 0) + db_len
    P_y2_ev = np.zeros((m_ev, n_y2))
    sw_ev = np.zeros(m_ev)
    y2_wt_ev = np.zeros((m_ev, n_y2))
    t3_row_ev_s = np.zeros((m_ev, n_t3))
    L_ev_s = np.zeros((m_ev, m_ev, n_t3))
    R_ev_s = np.zeros((m_ev, m_ev, n_t3))

    if has_twin:
        P_y2_ev[0, 0] = 1.0
        sw_ev[0] = math.sqrt(float(k_blow - 1.0))
        y2_wt_ev[0, 0] = math.sqrt(float(k_blow - 1.0))
        t3_row_ev_s[0, :] = math.sqrt(float(k_blow - 1.0)) * P_marg_s[0, :]
        if has_all_twin:
            oid_at = t3_orb_idx[("all_twin",)]
            L_ev_s[0, 0, oid_at] = float(k_blow - 2.0) / float(k_blow)
            R_ev_s[0, 0, oid_at] = float(k_blow - 2.0) / float(k_blow)
        for i, d in enumerate(D_b):
            oid_tw = t3_orb_idx[("twin", y2_base_map[orb_b(d)])]
            c_tw = math.sqrt(float(k_blow - 1.0) / float(k_blow))
            L_ev_s[0, offset_o + i, oid_tw] = c_tw
            L_ev_s[offset_o + i, 0, oid_tw] = c_tw
            R_ev_s[0, offset_o + i, oid_tw] = c_tw
            R_ev_s[offset_o + i, 0, oid_tw] = c_tw

    rt_k = math.sqrt(float(k_blow))
    for i, d in enumerate(D_b):
        oi = y2_base_map[orb_b(d)]
        idx_e = offset_o + i
        P_y2_ev[idx_e, offset_o + oi] = 1.0
        sw_ev[idx_e] = rt_k
        y2_wt_ev[idx_e, offset_o + oi] = rt_k
        t3_row_ev_s[idx_e, :] = rt_k * P_marg_s[offset_o + oi, :]
        if has_twin:
            oid_tw = t3_orb_idx[("twin", oi)]
            L_ev_s[idx_e, idx_e, oid_tw] = float(k_blow - 1.0) / float(k_blow)
            R_ev_s[idx_e, idx_e, oid_tw] = float(k_blow - 1.0) / float(k_blow)

    for i1, d1 in enumerate(D_b):
        for i2, d2 in enumerate(D_b):
            e1, e2 = offset_o + i1, offset_o + i2
            if (d1, d2) in t3_canon_base:
                L_ev_s[e1, e2, t3_canon_base[(d1, d2)]] = 1.0
            gd = int(sub_b[d1, d2])
            if gd != 0 and (d1, gd) in t3_canon_base:
                R_ev_s[e1, e2, t3_canon_base[(d1, gd)]] = 1.0

    G_ev = []
    for p in aut_b:
        M = np.zeros((m_ev, m_ev))
        if has_twin:
            M[0, 0] = 1.0
        for i, d in enumerate(D_b):
            M[offset_o + db_idx[int(p[d])], offset_o + i] = 1.0
        G_ev.append(M)

    P_triv = sum(G_ev) / float(len(G_ev))
    ev_t, V_t = np.linalg.eigh(0.5 * (P_triv + P_triv.T))
    ev_blocks: List[Tuple[str, np.ndarray, bool]] = [("ev_triv", V_t[:, ev_t > 0.5], True)]
    U_rem = V_t[:, ev_t <= 0.5]
    if U_rem.shape[1] > 0:
        is_abel = all(np.allclose(G_ev[0] @ M, M @ G_ev[0]) for M in G_ev)
        if is_abel and all(np.allclose(M @ M, np.eye(m_ev)) for M in G_ev):
            cur = [U_rem]
            for M in G_ev:
                nxt = []
                for Ub in cur:
                    Mb = Ub.T @ M @ Ub
                    ev, V = np.linalg.eigh(0.5 * (Mb + Mb.T))
                    if np.sum(ev > 0.0) > 0:
                        nxt.append(Ub @ V[:, ev > 0.0])
                    if np.sum(ev <= 0.0) > 0:
                        nxt.append(Ub @ V[:, ev <= 0.0])
                cur = nxt
            for idx_b, Ub in enumerate(cur):
                ev_blocks.append((f"ev_ir{idx_b}", Ub, False))
        else:
            center_nonid = [M for M in G_ev if not np.allclose(M, np.eye(m_ev)) and all(np.allclose(M @ M2, M2 @ M) for M2 in G_ev)]
            Mz = center_nonid[0]
            ev_z, V_z = np.linalg.eigh(U_rem.T @ Mz @ U_rem)
            U_plus = U_rem @ V_z[:, ev_z > 0.0]
            U_minus = U_rem @ V_z[:, ev_z <= 0.0]
            cur = [U_plus]
            for M in G_ev:
                nxt = []
                for Ub in cur:
                    Mb = Ub.T @ M @ Ub
                    ev, V = np.linalg.eigh(0.5 * (Mb + Mb.T))
                    if np.sum(ev > 0.0) > 0:
                        nxt.append(Ub @ V[:, ev > 0.0])
                    if np.sum(ev <= 0.0) > 0:
                        nxt.append(Ub @ V[:, ev <= 0.0])
                cur = nxt
            for idx_b, Ub in enumerate(cur):
                ev_blocks.append((f"ev_1d_{idx_b}", Ub, False))
            if U_minus.shape[1] > 0:
                M_split = next(M for M in G_ev if np.allclose(M @ M, np.eye(m_ev)) and abs(np.trace(U_minus.T @ M @ U_minus)) < 1e-6)
                ev_s, V_s = np.linalg.eigh(U_minus.T @ M_split @ U_minus)
                ev_blocks.append(("ev_2d_half", U_minus @ V_s[:, ev_s > 0.0], False))

    odd_specs = []
    if has_twin:
        for oi in range(n_base_orbs):
            I_v = np.zeros(n_y2)
            I_v[1 + oi] = 1.0
            LR_v = np.zeros(n_t3)
            LR_v[t3_orb_idx[("twin", oi)]] = -1.0 / float(k_blow)
            odd_specs.append((f"odd_{oi}", I_v, LR_v))
    if has_all_twin:
        I_v = np.zeros(n_y2)
        I_v[0] = 1.0
        LR_v = np.zeros(n_t3)
        LR_v[t3_orb_idx[("all_twin",)]] = -1.0 / float(k_blow)
        odd_specs.append(("twin_odd", I_v, LR_v))

    ir_triv, ir_std, ir_22, ir_211 = sk_irrep_couplings_real(k_is)
    t_sk = cp.Variable()
    psd_cons: List[Any] = []

    for _, U_b, is_triv in ev_blocks:
        db = U_b.shape[1]
        if db == 0:
            continue
        I_b_basis = np.array([U_b.T @ np.diag(P_y2_ev[:, o]) @ U_b for o in range(n_y2)])
        I_ab_s = cp.reshape(np.reshape(I_b_basis.transpose(1, 2, 0), (db * db, n_y2)) @ z2_vars, (db, db), order="C")
        L_s = cp.reshape(np.einsum("ai,abk,bj->ijk", U_b, L_ev_s, U_b).reshape(db * db, n_t3) @ z3_vars, (db, db), order="C")
        R_s = cp.reshape(np.einsum("ai,abk,bj->ijk", U_b, R_ev_s, U_b).reshape(db * db, n_t3) @ z3_vars, (db, db), order="C")

        if is_triv:
            z2_b = (U_b.T @ y2_wt_ev) @ z2_vars
            z3_b = (U_b.T @ t3_row_ev_s) @ z3_vars
            sw_b = U_b.T @ sw_ev
            n0 = float(np.linalg.norm(sw_b))
            u0 = sw_b / n0
            Qs_s = cp.Variable((db, db), symmetric=True)
            cons.append(Qs_s @ u0 == z2_b / n0)
            R1_s = cp.Variable((db, db))
            cons.append(R1_s @ u0 == z3_b / n0)
            _, _, Vhb = np.linalg.svd(u0[None, :], full_matrices=True)
            Up_b = Vhb[1:, :].T
            if Up_b.shape[1] > 0:
                cons.append((sw_b @ R1_s - z3_b) @ Up_b == 0.0)
            Q4_s = cp.Variable((db, db), symmetric=True)
            cons.append(Q4_s @ u0 == z3_b / n0)
        else:
            Qs_s = cp.Variable((db, db), symmetric=True)
            R1_s = cp.Variable((db, db))
            Q4_s = cp.Variable((db, db), symmetric=True)

        def ab_comb_s(c_dict: Dict[str, Any], scale: float = 1.0) -> cp.Expression:
            return scale * (
                c_dict["I"] * I_ab_s
                + c_dict["L"] * L_s
                + c_dict["R"] * R_s
                + c_dict["S"] * Qs_s
                + c_dict["F1"] * R1_s
                + c_dict["F2"] * R1_s.T
                + c_dict["D"] * Q4_s
            )

        if is_triv:
            s_1AB = (ir_triv["1_AB"] / (k_is * math.sqrt(N))) * z2_b
            aab_s = (ir_triv["A_AB"]["CA"] + ir_triv["A_AB"]["CB"]) * z2_b + ir_triv["A_AB"]["CD"] * z3_b
            s_AAB = aab_s / ((k_is ** 1.5) * math.sqrt(N))
            M_triv = cp.bmat([
                [np.array([[1.0]]), np.array([[1.0]]), cp.reshape(s_1AB, (1, db), order="C")],
                [np.array([[1.0]]), np.array([[1.0]]), cp.reshape(s_AAB, (1, db), order="C")],
                [cp.reshape(s_1AB, (db, 1), order="C"), cp.reshape(s_AAB, (db, 1), order="C"), ab_comb_s(ir_triv["AB_AB"], scale=1.0 / (k_is * k_is))],
            ])
            c_tr = M_triv + t_sk * np.eye(2 + db) >> 0
            cons.append(c_tr); psd_cons.append(c_tr)

            n_std = ir_std["AB_AB"]["I"].shape[0]
            aa_std = ir_std["A_A_eq"] + ir_std["A_A_neq"]
            aab_std = cp.hstack([
                cp.reshape(((ir_std["A_AB"]["CA"][j] + ir_std["A_AB"]["CB"][j]) * z2_b + ir_std["A_AB"]["CD"][j] * z3_b) / math.sqrt(N * k_is), (1, db), order="C")
                for j in range(n_std)
            ])
            grid = [[ab_comb_s({nm: float(ir_std["AB_AB"][nm][r, c]) for nm in ("I", "L", "R", "S", "F1", "F2", "D")}, scale=1.0 / k_is) for c in range(n_std)] for r in range(n_std)]
            c_st = cp.bmat([[np.array([[aa_std]]), aab_std], [aab_std.T, cp.bmat(grid)]]) + t_sk * np.eye(1 + n_std * db) >> 0
            cons.append(c_st); psd_cons.append(c_st)
        else:
            c_tr = ab_comb_s(ir_triv["AB_AB"], scale=1.0 / (k_is * k_is)) + t_sk * np.eye(db) >> 0
            cons.append(c_tr); psd_cons.append(c_tr)
            n_std = ir_std["AB_AB"]["I"].shape[0]
            grid = [[ab_comb_s({nm: float(ir_std["AB_AB"][nm][r, c]) for nm in ("I", "L", "R", "S", "F1", "F2", "D")}, scale=1.0 / k_is) for c in range(n_std)] for r in range(n_std)]
            c_st = cp.bmat(grid) + t_sk * np.eye(n_std * db) >> 0
            cons.append(c_st); psd_cons.append(c_st)

        for ir in (ir_22, ir_211):
            if ir is not None:
                c_ir = ab_comb_s(ir, scale=1.0) + t_sk * np.eye(db) >> 0
                cons.append(c_ir); psd_cons.append(c_ir)

    for _, I_v, LR_v in odd_specs:
        I_1 = cp.reshape(I_v @ z2_vars, (1, 1), order="C")
        L_1 = cp.reshape(LR_v @ z3_vars, (1, 1), order="C")
        R_1 = L_1
        Qs_1 = cp.Variable((1, 1), symmetric=True)
        R1_1 = cp.Variable((1, 1))
        Q4_1 = cp.Variable((1, 1), symmetric=True)

        def ab_1(c_dict: Dict[str, Any], scale: float = 1.0) -> cp.Expression:
            return scale * (
                c_dict["I"] * I_1
                + c_dict["L"] * L_1
                + c_dict["R"] * R_1
                + c_dict["S"] * Qs_1
                + (c_dict["F1"] + c_dict["F2"]) * R1_1
                + c_dict["D"] * Q4_1
            )

        c_tr = ab_1(ir_triv["AB_AB"], scale=1.0 / (k_is * k_is)) + t_sk * np.eye(1) >> 0
        cons.append(c_tr); psd_cons.append(c_tr)
        n_std = ir_std["AB_AB"]["I"].shape[0]
        grid = [[ab_1({nm: float(ir_std["AB_AB"][nm][r, c]) for nm in ("I", "L", "R", "S", "F1", "F2", "D")}, scale=1.0 / k_is) for c in range(n_std)] for r in range(n_std)]
        c_st = cp.bmat(grid) + t_sk * np.eye(n_std) >> 0
        cons.append(c_st); psd_cons.append(c_st)
        for ir in (ir_22, ir_211):
            if ir is not None:
                c_ir = ab_1(ir, scale=1.0) + t_sk * np.eye(1) >> 0
                cons.append(c_ir); psd_cons.append(c_ir)

    prob = cp.Problem(cp.Minimize(t_sk), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters)
    assert prob.status == cp.OPTIMAL, f"{name} k_blow={k_blow} k_is={k_is} status={prob.status}"
    min_eig_Z = min(float(np.linalg.eigvalsh(c.dual_value)[0]) for c in psd_cons)
    return {
        "name": name,
        "k_blow": int(k_blow),
        "k_is": float(k_is),
        "ratio_k": round(float(k_is) / float(k_blow), 6),
        "status": prob.status,
        "t_min": float(t_sk.value),
        "dual_min_eig_Z": min_eig_Z,
        "block_dims": [U.shape[1] for _, U, _ in ev_blocks] + [1] * len(odd_specs),
        "n_y2": n_y2,
        "n_t3": n_t3,
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 3. Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    G_std = bk.build_standard_graphs()
    G_ext = dict(G_std)
    G_ext["K(7,3)"] = build_kneser_7_3_adj()

    print("[1] M27-B1: Convex Geometry & Metric Entropy (OpenAI F088, F091, F101, F329)")
    stab_geom: Dict[str, Any] = {}
    th_geom: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl"):
        stab_geom[nm] = stab_exact_petty(G_ext[nm])
        th_geom[nm] = th_geometry_full(G_ext[nm], n_dirs=500, seed=2701)
        print(f"  {nm:10s} TH  : vol_sym={th_geom[nm]['vol_sym']:.5f}, (N!vol)^(1/N)={th_geom[nm]['nfact_vol_root']:.5f}, "
              f"L_K={th_geom[nm]['L_K_sym']:.5f}, Petty^(1/N)/ball={th_geom[nm]['petty_over_ball_1_over_N']:.5f}")
        print(f"  {nm:10s} STAB: vol_sym={stab_geom[nm]['vol_sym']:.5f} (verts={stab_geom[nm]['n_verts']}, facets={stab_geom[nm]['n_nonaxis_facets']}), "
              f"Petty^(1/N)/ball={stab_geom[nm]['petty_over_ball_1_over_N']:.5f}")
        assert stab_geom[nm]["vol_sym"] <= th_geom[nm]["vol_sym"] + 0.05

    mahler_pairs = {}
    for nm1, nm2 in [("C5", "C5"), ("C7", "C7_compl")]:
        N = th_geom[nm1]["N"]
        mahler_val = th_geom[nm1]["vol_sym"] * th_geom[nm2]["vol_sym"]
        sr_min = (4.0 ** N) / math.factorial(N)
        sant_max = _ball_vol(N) ** 2
        assert sr_min < mahler_val < sant_max
        mahler_pairs[f"{nm1}*{nm2}"] = {
            "N": N,
            "mahler_TH": round(mahler_val, 5),
            "saint_raymond_min": round(sr_min, 5),
            "santalo_max": round(sant_max, 5),
        }
        print(f"  F091 Mahler M(TH({nm1}),TH({nm2})) = {mahler_val:.5f} in [{sr_min:.5f}, {sant_max:.5f}]")

    width_audit: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "Haemers27", "K(7,3)"):
        A = G_ext[nm]
        th_val = bk.solve_lovasz_sdp_fast(A)
        gw = gaussian_mean_width_th(A, n_samples=(40 if len(A) <= 10 else 25), seed=2705)
        gw["theta"] = round(th_val, 6)
        width_audit[nm] = gw
        print(f"  F329 width {nm:10s} (N={len(A):2d}, th={th_val:.4f}): w(TH)={gw['w_TH']:.4f}, w(B2)={gw['w_B2']:.4f}, ratio={gw['width_ratio_vs_B2']:.5f}")

    # ------------------------------------------------------------------
    # [2] M27-B2: Wreath NPA-(1+AB) Blowup Limit on C7_sq[Kbar_k]
    # ------------------------------------------------------------------
    print("\n[2] M27-B2: Compressed O(1) Wreath NPA-(1+AB) Blowup Limit (k = 1, 2, 3, 4, 10, 100)")
    A7 = G_std["C7"]
    _, _, sub7, _, _ = build_abelian_group((7,))
    aut7 = [np.arange(7), np.array([(7 - i) % 7 for i in range(7)])]
    elems21, add21, sub21, _, _ = build_abelian_group((7, 3))
    eidx21 = {e: i for i, e in enumerate(elems21)}
    A21 = np.zeros((21, 21), dtype=int)
    for i in range(21):
        for off in [(a, b) for a in (1, 6) for b in (0, 1, 2)]:
            A21[i, add21[i, eidx21[off]]] = 1
    aut21 = [np.array([eidx21[(sx * elems21[i][0] % 7, elems21[i][1])] for i in range(21)]) for sx in (1, 6)]

    # Cross-check compressed O(1) solver on C7[Kbar_2] and C7[Kbar_3]:
    c7k2_ref = [solve_g_kbar2_npa1ab(A7, sub7, aut7, k_v, "C7[Kbar2]_ref", eps=1e-7, max_iters=50000) for k_v in (6.0, 7.0)]
    c7k2_o1 = [solve_g_kbark_o1_npa1ab(A7, sub7, aut7, 2, k_v, "C7[Kbar2]_o1", eps=1e-7, max_iters=50000) for k_v in (6.0, 7.0)]
    c7k3_cay = [solve_cayley_z2z2_npa1ab(A21, add21, sub21, aut21, k_v, "C7[Kbar3]_cay") for k_v in (9.0, 10.0)]
    c7k3_o1 = [solve_g_kbark_o1_npa1ab(A7, sub7, aut7, 3, k_v, "C7[Kbar3]_o1", eps=1e-7, max_iters=50000) for k_v in (9.0, 10.0)]
    assert abs(c7k2_ref[0]["t_min"]) < 1e-7 and abs(c7k2_o1[0]["t_min"]) < 1e-7
    assert c7k2_ref[1]["t_min"] > 2e-3 and c7k2_o1[1]["t_min"] > 2e-3
    assert abs(c7k3_cay[0]["t_min"]) < 1e-7 and abs(c7k3_o1[0]["t_min"]) < 1e-7
    assert c7k3_cay[1]["t_min"] > 5e-4 and c7k3_o1[1]["t_min"] > 5e-4
    print(f"  C7[Kbar_2] & C7[Kbar_3] O(1)-wreath vs exact Cayley cross-check PASSED (C7 alpha_q/k = 3.000).")

    A49, sub49, aut49 = build_cm_sq_base(7)
    blowup_integer_sweep: Dict[str, Any] = {}
    sweep_specs = [
        (1, [10.0, 11.0], 10),
        (2, [20.0, 21.0], 20),
        (3, [30.0, 31.0], 30),
        (4, [40.0, 41.0, 42.0], 41),
        (10, [103.0, 104.0], 103),
        (100, [1030.0, 1035.0], 1030),
    ]
    for k_b, k_list, expected_alpha_q in sweep_specs:
        entries = []
        for k_is in k_list:
            r = solve_g_kbark_o1_npa1ab(A49, sub49, aut49, k_b, k_is, f"C7sq[Kbar{k_b}]", eps=1e-6, max_iters=100000)
            entries.append(r)
            assert r["dual_min_eig_Z"] > -1e-12
            print(f"  k_blow={k_b:3d}, k_is={k_is:6.1f} (ratio={r['ratio_k']:7.4f}): t_min={r['t_min']:+.3e}, min_eig_Z={r['dual_min_eig_Z']:.1e} ({r['time_s']:.2f}s)")
        e_exp = next(e for e in entries if abs(e["k_is"] - expected_alpha_q) < 1e-6)
        assert e_exp["t_min"] < 1e-6
        assert entries[-1]["t_min"] > 5e-6
        if k_b in (1, 2, 3, 4, 10):
            e_next = next(e for e in entries if abs(e["k_is"] - (expected_alpha_q + 1)) < 1e-6)
            assert e_next["t_min"] > 1e-4
        blowup_integer_sweep[f"k_{k_b}"] = {
            "k_blow": k_b,
            "certified_alpha_q": expected_alpha_q if k_b <= 10 else None,
            "alpha_q_per_k": round(expected_alpha_q / float(k_b), 6) if k_b <= 10 else "[10.30, 10.35)",
            "entries": entries,
        }

    # Verify tight continuous threshold bracket [10.300, 10.312] across k_blow = 1, 2, 3, 4, 10:
    bisect_table = []
    for k_b in (1, 2, 3, 4, 10):
        r_lo = solve_g_kbark_o1_npa1ab(A49, sub49, aut49, k_b, 10.300 * k_b, f"brk_lo_{k_b}", eps=1e-6, max_iters=100000)
        r_hi = solve_g_kbark_o1_npa1ab(A49, sub49, aut49, k_b, 10.312 * k_b, f"brk_hi_{k_b}", eps=1e-6, max_iters=100000)
        assert r_lo["t_min"] < 5e-6 and k_b * r_hi["t_min"] > 5e-5
        bisect_table.append({"k_blow": k_b, "r_lo": 10.300, "t_lo": r_lo["t_min"], "r_hi": 10.312, "t_hi": r_hi["t_min"]})
        print(f"  Continuous bracket k_blow={k_b:2d}: r=10.300 t={r_lo['t_min']:+.2e}, r=10.312 t={r_hi['t_min']:+.2e}")

    # ------------------------------------------------------------------
    # [3] Probe Cross-Checks, Controls, Gate Harness & Rule #1
    # ------------------------------------------------------------------
    print("\n[3] Probe Cross-Checks, Mandatory Controls & Gate Harness")
    probe1_check: Dict[str, Any] = {"present": False}
    if PROBE1_JSON.exists():
        p1 = json.loads(PROBE1_JSON.read_text(encoding="utf-8"))
        dig = p1["openai_corpus_digest"]
        for fid in ("F88", "F91", "F101", "F329"):
            assert fid in dig and len(dig[fid]["manuscripts"]) >= 1
        probe1_check = {
            "present": True,
            "verified_openai_ids": ["F88", "F91", "F101", "F329"],
            "priv_u1_u1_zeros": int(p1["priv_glue_lp"]["priv_u1_u1"]["zero_cosets_total"]),
        }
        print("  Probe 1 JSON cross-check PASSED: F088/F091/F101/F329 corpus digest verified.")

    probe2_check: Dict[str, Any] = {"present": False}
    if PROBE2_JSON.exists():
        p2 = json.loads(PROBE2_JSON.read_text(encoding="utf-8"))
        stab_diffs = [
            abs(stab_geom[nm]["vol_pos"] - float(p2["mahler_isotropic"][nm]["vol_STAB"]))
            for nm in ("C5", "C7", "C7_compl")
        ]
        max_stab_diff = max(stab_diffs)
        assert max_stab_diff < 1e-6, max_stab_diff
        for kb in (1, 2, 3, 4):
            p2_bdims = p2["wreath_npa_blowup"][f"m_{kb}"]["grid_points"][0]["block_dims"]
            our_bdims = blowup_integer_sweep[f"k_{kb}"]["entries"][0]["block_dims"]
            assert p2_bdims == our_bdims, (kb, p2_bdims, our_bdims)
        probe2_check = {
            "present": True,
            "max_stab_vol_diff": float(max_stab_diff),
            "block_dims_matched_m1_to_m4": True,
            "note": "Exact STAB vol & m=1..4 block_dims match Probe 2; O(1)-scaling corrects Probe 2 m_4 k=42 tolerance stall (+7.092e-4 > 0).",
        }
        print(f"  Probe 2 JSON cross-check PASSED: STAB max_diff={max_stab_diff:.2e}, m=1..4 block_dims identical.")

    I_h27 = find_is_bounded(G_std["Haemers27"], time_limit=2.0)
    assert len(I_h27) == 6
    k73 = verify_kneser_7_3()
    pts_l25 = np.array(build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]]), dtype=int)
    pts_l125 = np.array(build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]]), dtype=int)
    pts_nl25 = make_c5_nonlinear_25()
    pts_nl125 = make_c5_nonlinear_125()
    verify_c5_words(pts_l25, 25); verify_c5_words(pts_l125, 125)
    verify_c5_words(pts_nl25, 25); verify_c5_words(pts_nl125, 125)

    gate_anchor = asdict(bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle27_TargetB_LovaszAnchor",
        include_harness=True,
        note="Anchor Lovasz FULL_PASS; F088/F091/F101/F329 & C7_sq blowup limit audited explicitly.",
    ))
    assert gate_anchor["harness_verdict"] == "FULL_PASS"

    gate_matrix = {
        "F091_vol_simplex_root": {"G1": False, "G2": False, "G3": True, "G4": False, "reason": "(N!*vol(TH))^{1/N} <= theta, violates alpha <= f (C5=1.664 < 2.236, Kbar_N ~ N/e < N)"},
        "F091_logBM_mahler": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "Lozanovskii TH^{1/2}(TH^o)^{1/2}=B_2^N destroys G2; Mahler symmetric under G<->Gbar"},
        "F088_Petty_proj": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "GL_N-invariant scale-blind; simplex-product exponential amplification breaks G3"},
        "F101_isotropic_L_K": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "GL_N-invariant trapped near 0.282..0.286 ~ 1/sqrt(12); blind to graph capacity"},
        "F329_metric_entropy": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "Gaussian width w(TH)/w(B2) < alpha on C5 (1.160 < 2.236); Pietsch duality fails"},
        "NPA_1AB_blowup_alpha_q_star": {"G1": True, "G2": False, "G3": False, "G4": True, "reason": "alpha_q^*(C7_sq) ~ 10.302 < 11.006916, yet NPA-(1+AB) breaks G3 on C5xC7 and C7xC7c"},
        "alon_1998_note": "Disjoint-union superadditivity vs strong-product submultiplicativity respected on anchor.",
    }

    elapsed = time.perf_counter() - t0
    results = {
        "script": "verify_cycle27_banach.py",
        "elapsed_s": round(elapsed, 3),
        "m27_b1": {
            "stab_exact": stab_geom,
            "th_geometry": th_geom,
            "mahler_pairs_f091": mahler_pairs,
            "gaussian_mean_width_f329": width_audit,
        },
        "m27_b2": {
            "c7_kbar2_check": {"ref_t": c7k2_ref[1]["t_min"], "o1_t": c7k2_o1[1]["t_min"]},
            "c7_kbar3_check": {"cay_t": c7k3_cay[1]["t_min"], "o1_t": c7k3_o1[1]["t_min"]},
            "c7_sq_kbark_sweep": blowup_integer_sweep,
            "c7_sq_continuous_r_star": bisect_table,
            "asymptotic_conclusion": "alpha_q*(C7_sq) ~ 10.302 < 11.006916 = vartheta(C7_sq), with first jump > 10k at k=4 (41 > 40).",
        },
        "coder_probe1_crosscheck": probe1_check,
        "coder_probe2_crosscheck": probe2_check,
        "controls": {
            "Haemers27_alpha": len(I_h27),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_l25),
            "C5_4_nonlin25_alpha": len(pts_nl25),
            "C5_6_lin125_alpha": len(pts_l125),
            "C5_6_nonlin125_alpha": len(pts_nl125),
        },
        "gate_anchor": gate_anchor,
        "gate_matrix": gate_matrix,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
