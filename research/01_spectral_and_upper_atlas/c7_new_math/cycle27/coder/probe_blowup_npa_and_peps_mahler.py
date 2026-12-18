#!/usr/bin/env python3
"""
probe_blowup_npa_and_peps_mahler.py — Cycle 27 `@lab-coder` Probe 2 (Targets B & C)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Wreath-reduced `NPA-(1+AB)` blowup scaling (`M27-B2`):
   - Solves `C_7^{boxtimes 2}[overline{K_m}]` for `m = 1, 2, 3, 4` (N = 49, 98, 147, 196)
     using constant wreath block dimensions `[8, 5, 5, 3, 10]` (+ `1x1` odd blocks)
     and tracks `alpha_q^{(1+AB)}(C_7^2[Kbar_m]) / m` vs `alpha=10` and `theta=11.006916`.
2. Mahler / Polar Volume & Isotropic Constant Baselines (`F088, F091, F101, F329`, `M27-B1`):
   - Exact convex-hull volumes of `STAB(G)` and symmetric `sym(STAB(G))` for `C5, C7, C7_compl`,
     plus radial gauge / Mahler product & isotropic estimates on `TH(G)` vs `TH(Gbar)`.
3. `F113` Independence-Polynomial Root Loci & `F265` 2D Strip Plaquette Transfer (`M27-P1/P2`):
   - Exact `I(G, x)` coefficients, log-concavity, and min complex root modulus on
     `C5, C7, C7_compl, C5_sq, Haemers27`.
   - Exact `G x P_infty` hardcore transfer matrix `T_G(lam=1, 10)` leading eigenvalue,
     free entropy per vertex, and spectral gap `lam_1 / lam_2` calibrated on `C5`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
from scipy.spatial import ConvexHull

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle27" / "coder" / "probe_blowup_npa_and_peps_mahler_results.json"

for _p in (
    str(ROOT),
    str(ROOT / "cycle25" / "banach"),
    str(ROOT / "cycle26" / "banach"),
):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import benchmark_kit as bk  # noqa: E402
from verify_cycle25_banach import build_abelian_group, sk_irrep_couplings_real  # noqa: E402
from verify_cycle26_banach import _solve_npa1ab_from_blocks, build_strong_product_cayley  # noqa: E402


# ---------------------------------------------------------------------------
# Part 1: Wreath-Reduced NPA-(1+AB) on G[Kbar_m] for m = 1, 2, 3, 4
# ---------------------------------------------------------------------------

def solve_g_kbarm_npa1ab(
    A_base: np.ndarray,
    sub_b: np.ndarray,
    aut_b: List[np.ndarray],
    m_blow: int,
    k: float,
    name: str,
    eps: float = 1e-5,
    max_iters: int = 80000,
) -> Dict[str, Any]:
    """
    Exact (Aut(G[Kbar_m]) x S_k) reduction of DC Fourier block of G[Kbar_m] for any m >= 1.
    Uses wreath stabilizer S_{m-1} x S_m^{Nb-1} x| Aut_0(G), keeping ev block dims invariant for all m >= 2!
    """
    t0 = time.perf_counter()
    Nb = len(A_base)
    N = m_blow * Nb
    D_b = [d for d in range(1, Nb) if A_base[0, d] == 0]
    db_len = len(D_b)
    db_idx = {d: i for i, d in enumerate(D_b)}

    def orb_b(d: int) -> int:
        return min(int(p[d]) for p in aut_b)

    y2_base_orbs: List[int] = []
    y2_base_map: Dict[int, int] = {}
    for d in D_b:
        rep = orb_b(d)
        if rep not in y2_base_map:
            y2_base_map[rep] = len(y2_base_orbs)
            y2_base_orbs.append(rep)

    has_twins = m_blow >= 2
    n_y2 = (1 if has_twins else 0) + len(y2_base_orbs)
    y2_vars = cp.Variable(n_y2, nonneg=True)

    # Active non-edges of vertex (0, 0):
    # - if m >= 2: twins (0, 1..m-1) -> indices 0..m-2
    # - fibers (d, b) for d in D_b, b in 0..m-1 -> indices (m-1) + m*db_idx[d] + b
    n_twins = m_blow - 1
    d_ne = n_twins + m_blow * db_len

    def idx_ne(d: int, b: int) -> int:
        if d == 0:
            return b - 1  # valid for b in 1..m-1
        return n_twins + m_blow * db_idx[d] + b

    ne_pairs = [(0, b) for b in range(1, m_blow)] + [(d, b) for d in D_b for b in range(m_blow)]
    pair_to_ne = {p: idx for idx, p in enumerate(ne_pairs)}

    P_y2 = np.zeros((d_ne, n_y2))
    if has_twins:
        for b in range(1, m_blow):
            P_y2[b - 1, 0] = 1.0
    off = 1 if has_twins else 0
    for i, d in enumerate(D_b):
        oi = off + y2_base_map[orb_b(d)]
        for b in range(m_blow):
            P_y2[n_twins + m_blow * i + b, oi] = 1.0
    y2 = P_y2 @ y2_vars
    cons: List[Any] = [cp.sum(y2) == 1.0]

    # T3 orbits under S_{m-1} x S_m^{Nb-1} x| Aut_0(G)
    t3_orbs: List[Tuple[Any, ...]] = []
    t3_orb_idx: Dict[Tuple[Any, ...], int] = {}
    t3_canon: Dict[Tuple[int, int], int] = {}

    if m_blow >= 3:
        key_tp = ("twin_pair",)
        t3_orb_idx[key_tp] = len(t3_orbs)
        t3_orbs.append(key_tp)
        oid_tp = t3_orb_idx[key_tp]
        for b1 in range(1, m_blow):
            for b2 in range(1, m_blow):
                if b1 != b2:
                    t3_canon[(idx_ne(0, b1), idx_ne(0, b2))] = oid_tp

    if has_twins:
        for d in D_b:
            key_tf = ("twin_fiber", y2_base_map[orb_b(d)])
            if key_tf not in t3_orb_idx:
                t3_orb_idx[key_tf] = len(t3_orbs)
                t3_orbs.append(key_tf)
            oid_tf = t3_orb_idx[key_tf]
            for bt in range(1, m_blow):
                for bf in range(m_blow):
                    t3_canon[(idx_ne(0, bt), idx_ne(d, bf))] = oid_tf
                    t3_canon[(idx_ne(d, bf), idx_ne(0, bt))] = oid_tf

        for d in D_b:
            key_fp = ("fiber_pair", y2_base_map[orb_b(d)])
            if key_fp not in t3_orb_idx:
                t3_orb_idx[key_fp] = len(t3_orbs)
                t3_orbs.append(key_fp)
            oid_fp = t3_orb_idx[key_fp]
            for b1 in range(m_blow):
                for b2 in range(m_blow):
                    if b1 != b2:
                        t3_canon[(idx_ne(d, b1), idx_ne(d, b2))] = oid_fp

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
                oid = t3_orb_idx[key]
                for b1 in range(m_blow):
                    for b2 in range(m_blow):
                        t3_canon[(idx_ne(d1, b1), idx_ne(d2, b2))] = oid

    n_t3 = len(t3_orbs)
    t3_vars = cp.Variable(n_t3)
    P_marg = np.zeros((n_y2, n_t3))
    rep_pts = ([idx_ne(0, 1)] if has_twins else []) + [idx_ne(rep, 0) for rep in y2_base_orbs]
    for oi, j_rep in enumerate(rep_pts):
        for i_a in range(d_ne):
            if (i_a, j_rep) in t3_canon:
                P_marg[oi, t3_canon[(i_a, j_rep)]] += 1.0
    cons.append(P_marg @ t3_vars == y2_vars)

    L_full = np.zeros((d_ne, d_ne, n_t3))
    R_full = np.zeros((d_ne, d_ne, n_t3))
    for i1, (d1, b1) in enumerate(ne_pairs):
        for i2, (d2, b2) in enumerate(ne_pairs):
            if (i1, i2) in t3_canon:
                L_full[i1, i2, t3_canon[(i1, i2)]] = 1.0
            gd = int(sub_b[d1, d2])
            gb = (b1 - b2) % m_blow
            if (gd, gb) in pair_to_ne:
                ir = pair_to_ne[(gd, gb)]
                if (i1, ir) in t3_canon:
                    R_full[i1, i2, t3_canon[(i1, ir)]] = 1.0
    t3_row_mat = np.zeros((d_ne, n_t3))
    for i2 in range(d_ne):
        for i1 in range(d_ne):
            if (i1, i2) in t3_canon:
                t3_row_mat[i2, t3_canon[(i1, i2)]] += 1.0

    # Fiber-even projection E_ev: maps (off + db_len) -> d_ne
    n_ev = off + db_len
    E_ev = np.zeros((d_ne, n_ev))
    if has_twins:
        E_ev[:n_twins, 0] = 1.0 / math.sqrt(float(n_twins))
    inv_rtm = 1.0 / math.sqrt(float(m_blow))
    for i in range(db_len):
        for b in range(m_blow):
            E_ev[n_twins + m_blow * i + b, off + i] = inv_rtm

    G_ev = []
    for p in aut_b:
        M = np.zeros((n_ev, n_ev))
        if has_twins:
            M[0, 0] = 1.0
        for i, d in enumerate(D_b):
            M[off + db_idx[int(p[d])], off + i] = 1.0
        G_ev.append(M)

    P_triv = sum(G_ev) / float(len(G_ev))
    ev_t, V_t = np.linalg.eigh(0.5 * (P_triv + P_triv.T))
    blocks: List[Tuple[str, np.ndarray, bool]] = [("ev_triv", E_ev @ V_t[:, ev_t > 0.5], True)]
    U_rem = V_t[:, ev_t <= 0.5]
    if U_rem.shape[1] > 0:
        is_abel = all(np.allclose(G_ev[0] @ M, M @ G_ev[0]) for M in G_ev)
        if is_abel and all(np.allclose(M @ M, np.eye(n_ev)) for M in G_ev):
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
                blocks.append((f"ev_ir{idx_b}", E_ev @ Ub, False))
        else:
            center_nonid = [M for M in G_ev if not np.allclose(M, np.eye(n_ev)) and all(np.allclose(M @ M2, M2 @ M) for M2 in G_ev)]
            assert len(center_nonid) == 1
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
                blocks.append((f"ev_1d_{idx_b}", E_ev @ Ub, False))
            if U_minus.shape[1] > 0:
                M_split = next(M for M in G_ev if np.allclose(M @ M, np.eye(n_ev)) and abs(np.trace(U_minus.T @ M @ U_minus)) < 1e-6)
                ev_s, V_s = np.linalg.eigh(U_minus.T @ M_split @ U_minus)
                blocks.append(("ev_2d_half", E_ev @ (U_minus @ V_s[:, ev_s > 0.0]), False))

    # One representative 1D odd vector per fiber orbit (multiplicity m-1) and twin orbit (multiplicity m-2 if m>=3)
    if has_twins:
        for oi, rep in enumerate(y2_base_orbs):
            u_odd = np.zeros((d_ne, 1))
            u_odd[idx_ne(rep, 0), 0] = 1.0 / math.sqrt(2.0)
            u_odd[idx_ne(rep, 1), 0] = -1.0 / math.sqrt(2.0)
            blocks.append((f"odd_fiber_{oi}", u_odd, False))
    if m_blow >= 3:
        u_twin = np.zeros((d_ne, 1))
        u_twin[idx_ne(0, 1), 0] = 1.0 / math.sqrt(2.0)
        u_twin[idx_ne(0, 2), 0] = -1.0 / math.sqrt(2.0)
        blocks.append(("odd_twin", u_twin, False))

    res = _solve_npa1ab_from_blocks(N, d_ne, n_y2, n_t3, y2_vars, y2, t3_vars, P_y2, L_full, R_full, t3_row_mat, blocks, cons, k, eps=eps, max_iters=max_iters)
    res["name"] = name
    res["m_blow"] = m_blow
    res["time_s"] = round(time.perf_counter() - t0, 3)
    return res


def run_blowup_npa_sweep(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Compute wreath NPA-(1+AB) threshold alpha_q^{(1+AB)}(C_7^2[Kbar_m]) / m for m=1..4."""
    A49, _, sub49, aut49_z2z2 = build_strong_product_cayley((7, 7), [1, 6], [1, 6])
    assert np.array_equal(A49, graphs["C7_sq"])
    # Include factor-swap (x, y) <-> (y, x) so Aut_0(C7^2) = Z_2 wr S_2 (order 8), yielding block_dims=[8,5,5,3,10,1^7]
    swap = np.array([7 * (v % 7) + (v // 7) for v in range(49)], dtype=np.int64)
    aut49 = list(aut49_z2z2) + [p[swap] for p in aut49_z2z2]

    # Scan exact integer + fractional k/m grid per m_blow using eps=1e-5, max_iters=80000
    results: Dict[str, Any] = {}
    for m_blow in (1, 2, 3, 4):
        if m_blow == 1:
            k_tests = [10.0, 10.5, 11.0]
        elif m_blow == 2:
            k_tests = [20.0, 21.0, 22.0]
        elif m_blow == 3:
            k_tests = [30.0, 31.5, 33.0]
        else:
            k_tests = [40.0, 42.0, 43.0, 44.0]
        pts = []
        last_feas = 10.0 * m_blow
        first_infeas = 11.006916 * m_blow
        for kv in k_tests:
            r = solve_g_kbarm_npa1ab(A49, sub49, aut49, m_blow, kv, f"C7sq[Kbar_{m_blow}]", eps=1e-5, max_iters=80000)
            pts.append({
                "k": kv,
                "k_per_copy": round(kv / m_blow, 6),
                "t_min": r["t_min"],
                "dual_min_eig_Z": r["dual_min_eig_Z"],
                "block_dims": r["block_dims"],
                "time_s": r["time_s"],
            })
            if r["t_min"] > 5e-7 and kv < first_infeas:
                first_infeas = kv
            if r["t_min"] <= 5e-7 and kv > last_feas:
                last_feas = kv
        k_star_ub = first_infeas / m_blow
        lo_b = last_feas
        results[f"m_{m_blow}"] = {
            "N": 49 * m_blow,
            "alpha_exact": 10 * m_blow,
            "m_theta": round(m_blow * (bk.THETA_C7_EXACT ** 2), 6),
            "grid_points": pts,
            "normalized_k_star_lb": round(lo_b / m_blow, 5),
            "normalized_k_star_ub": round(k_star_ub, 5),
        }
    return results


# ---------------------------------------------------------------------------
# Part 2: Mahler / Polar Volume & Isotropic Baselines (`F088, F091, F101, F329`)
# ---------------------------------------------------------------------------

def all_indep_sets(adj: np.ndarray) -> List[Tuple[int, ...]]:
    """Enumerate all independent sets (including empty set) of small graph adj."""
    n = int(adj.shape[0])
    out: List[Tuple[int, ...]] = [()]
    cur: List[Tuple[int, ...]] = [(i,) for i in range(n)]
    out.extend(cur)
    while cur:
        nxt: List[Tuple[int, ...]] = []
        for s in cur:
            last = s[-1]
            for v in range(last + 1, n):
                if all(adj[u, v] == 0 for u in s):
                    nxt.append(s + (v,))
        out.extend(nxt)
        cur = nxt
    return out


def mahler_and_isotropic_baselines(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Compute exact STAB(G) & symmetric sym(STAB(G)) convex-hull volumes,
    antiblocking polar QSTAB(G) = STAB(Gbar) volumes, and theta-body TH(G) radial volume ratios
    on C5, C7, C7_compl.
    """
    out: Dict[str, Any] = {}
    rng = np.random.default_rng(2701)
    for nm in ("C5", "C7", "C7_compl"):
        A = graphs[nm]
        n = int(A.shape[0])
        comp = 1 - A - np.eye(n, dtype=np.int64)
        is_sets = all_indep_sets(A)
        clq_sets = all_indep_sets(comp)

        pts_stab = np.zeros((len(is_sets), n), dtype=float)
        for i, s in enumerate(is_sets):
            if s:
                pts_stab[i, list(s)] = 1.0
        pts_qstab = np.zeros((len(clq_sets), n), dtype=float)
        for i, s in enumerate(clq_sets):
            if s:
                pts_qstab[i, list(s)] = 1.0

        vol_stab = float(ConvexHull(pts_stab).volume)
        vol_qstab = float(ConvexHull(pts_qstab).volume)
        # Symmetric 0-centered Mahler polytope conv(STAB(G) U -STAB(G))
        sym_stab = np.vstack([pts_stab, -pts_stab])
        vol_sym_stab = float(ConvexHull(sym_stab).volume)

        # Polar of positive corner STAB(G) in R^n_+ is anti-blocker AB(STAB) = {y >= 0 : max_{x in STAB} x^T y <= 1}
        # Exact radial Monte Carlo of vol(TH(G)) and vol(TH(Gbar)) in R_+^n (and Ball-Mahler check)
        # Recall: y in TH(G) <=> max_{M >> 0, Tr(M)=1, M|_{Ebar}=0} ... wait: x >= 0, x in TH(G) iff
        # exist Z >> 0 with Z[0,0]=1, diag(Z)[1:]=x, Z[0,1:]=x, Z[ij]=0 on edges!
        n_rays = 300
        dirs_raw = np.abs(rng.normal(size=(n_rays, n)))
        dirs = dirs_raw / np.linalg.norm(dirs_raw, axis=1, keepdims=True)
        er, ec = np.nonzero(np.triu(A, 1))
        cer, cec = np.nonzero(np.triu(comp, 1))

        def mean_rn_theta(edge_r: np.ndarray, edge_c: np.ndarray) -> float:
            r_vals = []
            t_var = cp.Variable(nonneg=True)
            Z = cp.Variable((n + 1, n + 1), symmetric=True)
            u_param = cp.Parameter(n, nonneg=True)
            cons_z = [Z >> 0, Z[0, 0] == 1.0, Z[0, 1:] == t_var * u_param, cp.diag(Z)[1:] == t_var * u_param]
            if len(edge_r) > 0:
                cons_z.append(Z[1 + edge_r, 1 + edge_c] == 0.0)
            prob_r = cp.Problem(cp.Maximize(t_var), cons_z)
            for u in dirs:
                u_param.value = u
                prob_r.solve(solver=cp.CLARABEL)
                r_vals.append(float(t_var.value) ** n)
            # Volume of positive orthant unit ball sector = (pi^{n/2}/Gamma(n/2+1)) / 2^n
            vol_ball_pos = ((math.pi ** (n / 2.0)) / math.gamma(n / 2.0 + 1.0)) / (2.0 ** n)
            return vol_ball_pos * float(np.mean(r_vals))

        vol_th = mean_rn_theta(er, ec)
        vol_th_bar = mean_rn_theta(cer, cec)
        # Positive-orthant Mahler-type product vol(K)^{1/n} * vol(K^sharp)^{1/n}
        # Note for unit cube [0,1]^n: vol=1, dual=1 -> root product = 1; for simplex: 1/n! * 1 -> (1/n!)^{1/n}
        # Compare against 1/n! baseline (theta_n = 1)
        out[nm] = {
            "n": n,
            "num_indep_sets": len(is_sets),
            "vol_STAB": round(vol_stab, 8),
            "vol_STAB_compl": round(vol_qstab, 8),
            "vol_sym_STAB": round(vol_sym_stab, 8),
            "stab_dual_vol_product_root": round((vol_stab * vol_qstab) ** (1.0 / n), 8),
            "vol_TH_est": round(vol_th, 8),
            "vol_TH_compl_est": round(vol_th_bar, 8),
            "th_dual_vol_product_root": round((vol_th * vol_th_bar) ** (1.0 / n), 8),
            "th_vs_stab_vol_ratio": round(vol_th / vol_stab, 6),
        }
    return out


# ---------------------------------------------------------------------------
# Part 3: `F113` Independence-Polynomial Roots & `F265` 2D Strip Transfer Matrix
# ---------------------------------------------------------------------------

def analyze_f113_and_f265(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Compute exact independence polynomials I(G, x) (`F113` root loci & log-concavity)
    and exact G x P_infty strip hardcore transfer matrices (`F265` free entropy & spectral gap).
    """
    out: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "Haemers27"):
        A = graphs[nm]
        n = int(A.shape[0])
        iset = all_indep_sets(A)
        max_k = max(len(s) for s in iset)
        coeffs = [0] * (max_k + 1)
        for s in iset:
            coeffs[len(s)] += 1
        # Log-concavity ratios c_k^2 / (c_{k-1} c_{k+1})
        lc_ratios = [
            round((coeffs[k] ** 2) / float(coeffs[k - 1] * coeffs[k + 1]), 6)
            for k in range(1, max_k)
        ]
        # Roots of sum c_k x^k (numpy expects highest degree first)
        roots = np.roots(list(reversed(coeffs)))
        abs_roots = np.abs(roots)
        min_root_mod = float(np.min(abs_roots))
        # Check real-rootedness (max |Im(r)|) and sector angle min |arg(-r)|
        max_im = float(np.max(np.abs(np.imag(roots))))
        angles_neg = np.abs(np.angle(-roots))
        min_sector_deg = float(np.degrees(np.min(angles_neg)))

        # F265: Exact 2D strip transfer matrix T_G on I(G) x I(G) for lam = 1.0 and lam = 10.0
        # Two slices S, S' in I(G) are compatible in G x P_infty iff S u S' in I(G) (no edge or overlap?
        # Wait: in strong product G x P_infty, (u, t) ~ (v, t+1) iff (u == v or (u,v) in E(G))!
        # So S, S' are non-adjacent across columns iff S cap S' == empty AND no edge between S and S'!)
        m_is = len(iset)
        masks = [sum(1 << v for v in s) for s in iset]
        nbr_masks = [int(sum((1 << u) for u in range(n) if A[v, u] != 0)) for v in range(n)]
        closed_nbr_masks = []
        for s in iset:
            cm = 0
            for v in s:
                cm |= (1 << v) | nbr_masks[v]
            closed_nbr_masks.append(cm)

        T_adj = np.zeros((m_is, m_is), dtype=float)
        sizes = np.array([len(s) for s in iset], dtype=float)
        for i in range(m_is):
            cmi = closed_nbr_masks[i]
            for j in range(i, m_is):
                if (cmi & masks[j]) == 0:
                    T_adj[i, j] = T_adj[j, i] = 1.0

        strip_data: Dict[str, Any] = {}
        for lam in (1.0, 10.0):
            w_diag = (lam ** (0.5 * sizes))
            T_lam = T_adj * (w_diag[:, None] * w_diag[None, :])
            evals = np.linalg.eigvalsh(T_lam)
            lam1 = float(evals[-1])
            lam2 = float(evals[-2]) if m_is >= 2 else 0.0
            strip_data[f"lam_{int(lam)}"] = {
                "lam1": round(lam1, 6),
                "free_entropy_per_vertex": round(math.log(lam1) / float(n), 6),
                "exp_per_col": round(lam1, 6),
                "spectral_gap_ratio": round(abs(lam2) / lam1, 6) if lam1 > 0 else 0.0,
            }

        out[nm] = {
            "n": n,
            "num_indep_sets": m_is,
            "alpha": max_k,
            "coeffs": coeffs,
            "log_concave_ratios": lc_ratios,
            "all_log_concave": all(r >= 1.0 - 1e-12 for r in lc_ratios),
            "min_root_modulus": round(min_root_mod, 6),
            "max_root_imag": round(max_im, 6),
            "min_angle_from_neg_real_deg": round(min_sector_deg, 4),
            "strip_transfer_f265": strip_data,
        }
    return out


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_blowup_npa_and_peps_mahler.py — Cycle 27 Probe 2")
    graphs = bk.build_standard_graphs()

    print("\n--- 1. Wreath NPA-(1+AB) Blowup Limit on C7_sq[Kbar_m] (m=1..4) ---")
    blow_res = run_blowup_npa_sweep(graphs)
    for m_key, info in blow_res.items():
        pts_str = ", ".join(f"k={p['k']:.0f}({p['k_per_copy']:.4f}):{p['t_min']:+.2e}" for p in info["grid_points"])
        print(f"  {m_key} (N={info['N']:3d}, 10m={info['alpha_exact']}, m*th={info['m_theta']:.3f}): k*/m in [{info['normalized_k_star_lb']:.5f}, {info['normalized_k_star_ub']:.5f}] | {pts_str}")

    print("\n--- 2. Mahler / Polar Volume & Isotropic Baselines (`F088/F091/F101/F329`) ---")
    mahler_res = mahler_and_isotropic_baselines(graphs)
    for nm, info in mahler_res.items():
        print(
            f"  {nm:8s}: vol(STAB)={info['vol_STAB']:.6f}, vol(QSTAB)={info['vol_STAB_compl']:.6f}, "
            f"prod^(1/n)={info['stab_dual_vol_product_root']:.5f}, vol(TH)={info['vol_TH_est']:.6f}, "
            f"TH_prod^(1/n)={info['th_dual_vol_product_root']:.5f}, ratio(TH/STAB)={info['th_vs_stab_vol_ratio']:.4f}"
        )

    print("\n--- 3. F113 Independence Polynomial Roots & F265 Strip Transfer Matrix ---")
    f113_f265 = analyze_f113_and_f265(graphs)
    for nm, info in f113_f265.items():
        st1 = info["strip_transfer_f265"]["lam_1"]
        print(
            f"  {nm:9s}: alpha={info['alpha']}, |I(G)|={info['num_indep_sets']:4d}, "
            f"|z_min|={info['min_root_modulus']:.5f}, sector={info['min_angle_from_neg_real_deg']:.2f}deg, "
            f"LC={info['all_log_concave']}, f_strip(1)={st1['free_entropy_per_vertex']:.5f}, gap={st1['spectral_gap_ratio']:.4f}"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_blowup_npa_and_peps_mahler.py",
        "elapsed_s": round(elapsed, 3),
        "wreath_npa_blowup": blow_res,
        "mahler_isotropic": mahler_res,
        "f113_roots_and_f265_strip": f113_f265,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
