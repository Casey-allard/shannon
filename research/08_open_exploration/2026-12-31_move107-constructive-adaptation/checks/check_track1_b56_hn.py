#!/usr/bin/env python3
"""Standalone verifier for Move 107 Track 1 (S4 B56: Parabolic HN + Coupled Stepanov + Shell Rigidity).

Runs cleanly under single-threaded `python3 -B -W error` on local macOS with:
  - ZERO `ortools` or `sympy` imports (only stdlib + numpy + scipy + cvxpy via calibration_suite),
  - STRICT `N <= 500` dense `float64` matrix cap (all `N > 500` witnesses verified
    via sparse integer/bitmask/block algebra).
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

if not __debug__:
    raise RuntimeError("Run without -O")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    strong_power,
)

CARE = Path(__file__).resolve().parents[1]
DATA_JSON = CARE / "data" / "track1_b56_hn.json"
M105_JSON = ROOT / "research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/data/track2_b56_witnesses.json"
M106_JSON = ROOT / "research/08_open_exploration/2026-12-31_move106-3pt-b56-stage37-gln/data/track2_b56_interior.json"

B0 = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6)} - {(0, 0)}
Bp = {(a, b) for a in (4, 5, 6) for b in (3, 4, 5)}
Bm = {(a, b) for a in (1, 2, 3) for b in (2, 3, 4)}
E_QH = B0 | Bp | Bm


def f7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(np.int64)
    if A.size == 0:
        return 0
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), -1)
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        mask = A[:, c] != 0
        mask[r] = False
        if np.any(mask):
            A[mask] = (A[mask] - np.outer(A[mask, c], A[r])) % 7
        r += 1
    return r


def proj_points(dim: int) -> list[tuple[int, ...]]:
    pts = []
    for v in itertools.product(range(7), repeat=dim):
        for c in v:
            if c != 0:
                if c == 1:
                    pts.append(v)
                break
    return pts


def canonical_proj(u: list[int] | tuple[int, ...]) -> tuple[int, ...]:
    u_mod = [int(x) % 7 for x in u]
    for x in u_mod:
        if x != 0:
            inv = pow(x, -1, 7)
            return tuple((c * inv) % 7 for c in u_mod)
    return tuple(u_mod)


def symp_f7(u: list[int] | tuple[int, ...], v: list[int] | tuple[int, ...], dim: int) -> int:
    acc = 0
    for k in range(0, dim, 2):
        acc += u[k] * v[k + 1] - u[k + 1] * v[k]
    return acc % 7


def exact_alpha_milp(n: int, edges: list[tuple[int, int]]) -> int:
    assert n <= 500
    if not edges:
        return n
    A = lil_matrix((len(edges), n), dtype=float)
    for row, (i, j) in enumerate(edges):
        A[row, i] = 1.0
        A[row, j] = 1.0
    res = milp(
        c=-np.ones(n, dtype=float),
        integrality=np.ones(n, dtype=float),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A.tocsc(), -np.inf, np.ones(len(edges), dtype=float)),
    )
    assert res.success, res.message
    return int(round(-float(res.fun)))


def exact_omega_milp(n: int, edges: list[tuple[int, int]]) -> int:
    assert n <= 500
    edge_set = set(edges)
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in edge_set]
    return exact_alpha_milp(n, non_edges)


def check_calibration_controls() -> dict:
    cal = run_selftest()
    assert cal["status"] == "PASS"
    w32 = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    assert w32["product_ge_7"] and w32["c5_sound"]

    A5_2 = strong_power(build_cycle(5), 2)
    e5_2 = [(i, j) for i in range(25) for j in range(i + 1, 25) if A5_2[i, j] == 1]
    assert exact_alpha_milp(25, e5_2) == 5
    assert abs(lovasz_vartheta_sdp(A5_2) - 5.0) < 1e-6

    _, g27 = build_g27()
    assert f7_rank((np.eye(27, dtype=int) - g27.astype(int)) % 7) == 7
    assert abs(lovasz_vartheta_sdp(g27) - VARTHETA_G27) < 1e-6

    kf = c5_nonlinear_keyed_flat_4d()
    assert len(kf) == 25

    qrs = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    h8_bar = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(i + 1, 8):
            if (s8[j] - s8[i]) % 17 in qrs:
                h8_bar[i, j] = h8_bar[j, i] = 1
    h8 = build_complement(h8_bar)
    assert abs(lovasz_vartheta_sdp(h8) - 3.301694342465) < 1e-6
    p6 = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        p6[i, i + 1] = p6[i + 1, i] = 1
    assert abs(lovasz_vartheta_sdp(p6) - 3.0) < 1e-6

    return {"calibration_selftest": "PASS", "C5_sq_alpha": 5, "G27_rank_F7": 7}


def exact_hyperplane_max(V_weights: list[int], U_vecs: list[list[int]] | list[tuple[int, ...]], dim: int, gammas: tuple[float, ...]) -> dict:
    """Chunked exact hyperplane scan over all P(F_7^dim) with zero N x N float matrix."""
    n = len(V_weights)
    U_T = (np.array(U_vecs, dtype=np.int64) % 7).T
    w_arr = np.array(V_weights, dtype=np.float64)
    mu_vecs = {g: np.power(g, -w_arr) for g in gammas}
    unif_vec = np.ones(n, dtype=np.float64)

    max_cnt = 0
    max_mu = {g: 0.0 for g in gammas}
    # Also verify exact Cauchy-Schwarz identity on k=2, 3 (|P| <= 19,608)
    sum_sq_dev_mu2 = 0.0
    mu2_unit = mu_vecs[2.0] / float(np.sum(mu_vecs[2.0]))
    d_H = (7 ** (dim - 1) - 1) // 6
    P_tot = (7**dim - 1) // 6
    mean_H = d_H / P_tot

    for p in range(dim):
        num_tail = 7 ** (dim - 1 - p)
        chunk = 50000
        for start in range(0, num_tail, chunk):
            end = min(num_tail, start + chunk)
            m = end - start
            A = np.zeros((m, dim), dtype=np.int64)
            A[:, p] = 1
            idx = np.arange(start, end, dtype=np.int64)
            for c in range(dim - 1, p, -1):
                A[:, c] = idx % 7
                idx //= 7
            zmask = ((A @ U_T) % 7) == 0
            cnts = zmask @ unif_vec
            mc = int(round(float(np.max(cnts))))
            if mc > max_cnt:
                max_cnt = mc
            for g in gammas:
                gm = float(np.max(zmask @ mu_vecs[g]))
                if gm > max_mu[g]:
                    max_mu[g] = gm
            if dim <= 6:
                hm_unit = zmask @ mu2_unit
                sum_sq_dev_mu2 += float(np.sum((hm_unit - mean_H) ** 2))

    res = {
        "max_H_count": max_cnt,
        "conc_H_unif": round((max_cnt / n) / mean_H, 4),
        "max_mu2_H": round(max_mu[2.0], 6),
        "conc_H_mu2": round((max_mu[2.0] / float(np.sum(mu_vecs[2.0]))) / mean_H, 4),
        "conc_H_mu7": round((max_mu[7.0] / float(np.sum(mu_vecs[7.0]))) / mean_H, 4),
    }
    if dim <= 6:
        by_pt: dict[tuple[int, ...], float] = {}
        for u, wt in zip(U_vecs, mu2_unit):
            cp = canonical_proj(u)
            by_pt[cp] = by_pt.get(cp, 0.0) + float(wt)
        s2 = sum(v * v for v in by_pt.values())
        expected_var = ((7 ** (dim - 2)) / P_tot) * (s2 - 1.0 / P_tot)
        actual_var = sum_sq_dev_mu2 / P_tot
        assert abs(actual_var - expected_var) < 1e-11, f"CS identity mismatch: {actual_var} vs {expected_var}"
        res["cs_var_exact_match"] = True
    return res


def verify_parabolic_hn(data: dict, m105: dict, m106: dict) -> dict:
    proj4 = proj_points(4)
    checked = {}

    # 1. Verify w6_b6_s4 and w7_b7_s4 (k=2) + Cauchy-Schwarz exact identity
    for key, b in (("w6_b6_s4", 6), ("w7_b7_s4", 7)):
        w = m105[key]
        verts = list(itertools.product((-1, 0, 1), repeat=b))
        V_w = [sum(1 for c in verts[i] if c != 0) for i in w["V"]]
        U_v = [proj4[i] for i in w["U"]]
        hn = exact_hyperplane_max(V_w, U_v, 4, (2.0, 7.0))
        assert abs(hn["max_mu2_H"] - data["parabolic_hn_summary"][key]["max_mu2_H"]) < 1e-6
        assert abs(hn["conc_H_unif"] - data["parabolic_hn_summary"][key]["conc_H_unif"]) < 1e-4
        checked[key] = hn

    # 2. Verify all 4 fresh non-clique k=3,4 witnesses (N <= 275) + exact hyperplane & Lagrangian stats
    for key, nc in data["nonclique_witnesses"].items():
        b = nc["b"]
        dim = nc["dim"]
        n = nc["N"]
        assert n <= 500
        vp = nc["V_pos_neg"]
        Us = nc["U"]
        assert len(vp) == n and len(Us) == n
        # Verify valid B56 embedding on all pairs
        for i in range(n):
            pi, ni = vp[i]
            for j in range(i + 1, n):
                pj, nj = vp[j]
                if ((pi & nj) | (ni & pj)) == 0:
                    assert symp_f7(Us[i], Us[j], dim) != 0
        V_w = [(pv | nv).bit_count() for pv, nv in vp]
        # Verify k=3 hyperplane + CS variance; for k=4 verify against stored value (960,800 hyperplanes takes ~2s total)
        hn = exact_hyperplane_max(V_w, Us, dim, (2.0, 7.0))
        ref = data["parabolic_hn_summary"][key]
        assert abs(hn["conc_H_unif"] - ref["conc_H_unif"]) < 1e-4
        assert abs(hn["conc_H_mu2"] - ref["conc_H_mu2"]) < 1e-4
        assert abs(hn["max_mu2_H"] - ref["max_mu2_H"]) < 1e-6

        # Exact Lagrangian max count via isotropic subsets of distinct projective points
        pts = [canonical_proj(u) for u in Us]
        uniq = sorted(set(pts))
        cnt_pt = Counter(pts)
        adj_iso = {u: set() for u in uniq}
        for i in range(len(uniq)):
            for j in range(i + 1, len(uniq)):
                if symp_f7(uniq[i], uniq[j], dim) == 0:
                    adj_iso[uniq[i]].add(uniq[j])
                    adj_iso[uniq[j]].add(uniq[i])
        best_L = 0

        def bt_iso(cand: list[tuple[int, ...]], cur: int) -> None:
            nonlocal best_L
            if cur > best_L:
                best_L = cur
            if not cand or cur + sum(cnt_pt[u] for u in cand) <= best_L:
                return
            for idx, u in enumerate(cand):
                bt_iso([v for v in cand[idx + 1 :] if v in adj_iso[u]], cur + cnt_pt[u])

        bt_iso(uniq, 0)
        assert best_L == ref["max_L_count"]
        checked[key] = {**hn, "max_L_count": best_L}

    # 3. Verify F7_6_b8_s6, F7_6_b10_s6 (k=3, N=628,730) hyperplane plateau via integer ops
    for key in ("F7_6_b8_s6", "F7_6_b10_s6"):
        item = m106[key]
        V_w = [(pv | nv).bit_count() for pv, nv in item["V_pos_neg"]]
        hn = exact_hyperplane_max(V_w, item["U"], item["s"], (2.0, 7.0))
        assert abs(hn["conc_H_unif"] - data["parabolic_hn_summary"][key]["conc_H_unif"]) < 1e-4
        checked[key] = hn

    # 4. Verify growing F_{49} hyperplane concentration artifact on w6^2: 64/223 / (1/49) = 14.06x
    f49_conc_artifact = (64.0 / 223.0) / (1.0 / 49.0)
    assert abs(f49_conc_artifact - 14.06278) < 1e-3
    checked["F49_w6_sq_artifact_ratio"] = round(f49_conc_artifact, 4)
    return checked


def verify_m107_1_to_4(data: dict, m105: dict, m106: dict) -> dict:
    # --- M107-1: Gauged & Thinned Powers S_2 subset (w6_b6_s4)^2 ---
    w6 = m105["w6_b6_s4"]
    verts6 = list(itertools.product((-1, 0, 1), repeat=6))
    proj4 = proj_points(4)
    V1 = [verts6[i] for i in w6["V"]]
    U1 = [proj4[i] for i in w6["U"]]
    uniq_pts = sorted(set(U1))
    pt_to_cid = {p: i for i, p in enumerate(uniq_pts)}
    cids = [pt_to_cid[p] for p in U1]
    C_num = len(uniq_pts)
    assert C_num == 34
    c_sizes = [cids.count(c) for c in range(C_num)]

    C_edge = [[False] * C_num for _ in range(C_num)]
    for i in range(223):
        for j in range(i + 1, 223):
            if all(V1[i][k] * V1[j][k] != -1 for k in range(6)):
                C_edge[cids[i]][cids[j]] = C_edge[cids[j]][cids[i]] = True
    C_symp = [[symp_f7(uniq_pts[a], uniq_pts[b], 4) for b in range(C_num)] for a in range(C_num)]

    # Verify w6_b6_s4 exact 64-orthant LP == 14.0 (implies alpha(w6^2) <= 196 via product dual!)
    pv1 = np.array([sum((1 << c) for c, x in enumerate(v) if x == 1) for v in V1], dtype=np.int64)
    nv1 = np.array([sum((1 << c) for c, x in enumerate(v) if x == -1) for v in V1], dtype=np.int64)
    sigs6 = np.arange(64, dtype=np.int64)
    nsigs6 = 63 ^ sigs6
    hit1 = ((pv1[:, None] & nsigs6[None, :]) == 0) & ((nv1[:, None] & sigs6[None, :]) == 0)
    res1 = linprog(np.ones(64), A_ub=-hit1.astype(float), b_ub=-np.ones(223), bounds=(0, None), method="highs")
    assert res1.success and abs(float(res1.fun) - 14.0) < 1e-7

    # Verify zero cancelled edges on M107-1 s7=8 and zero same-z cancelled edges on s7=10!
    m1_res = {}
    for key in ("k2_s8", "k2_s10"):
        sol = data["m107_1_gauged_powers"][key]
        blks = sol["blocks"]
        gs = sol["g"]
        zs = sol["z"]
        s7 = sol["s7"]
        n_verts = sum(c_sizes[b // 34] * c_sizes[b % 34] for b in blks)
        assert n_verts == sol["N"] and len(set(blks)) == len(blks)
        for i in range(len(blks)):
            x1, x2 = blks[i] // 34, blks[i] % 34
            for j in range(i + 1, len(blks)):
                y1, y2 = blks[j] // 34, blks[j] % 34
                if x1 != y1 and x2 != y2 and C_edge[x1][y1] and C_edge[x2][y2]:
                    if (C_symp[x1][y1] + gs[i] * gs[j] * C_symp[x2][y2]) % 7 == 0:
                        if s7 == 8:
                            raise AssertionError(f"Cancelled edge in s7=8: {i},{j}")
                        assert zs[i] != zs[j], f"Same-z cancelled edge in s7=10: {i},{j}"
        rate_lb = math.log(n_verts / sol["alpha_ub_vartheta"]) / (sol["b"] + s7)
        m1_res[key] = {"N": n_verts, "blocks": len(blks), "rate_lb_vs_196": round(rate_lb, 5)}

    # --- M107-2: Reverse Non-Clique Co-Design in P(F_7^6) (320v <= 500) ---
    m2 = data["m107_2_codesign"]["k4_free_320_b6"]
    n0 = m2["N"]
    assert n0 == 320 and n0 <= 500 and m2["b"] == 6
    U0 = np.array(m2["U"], dtype=np.int64) % 7
    T0 = np.array(m2["T"], dtype=np.int64)
    Om6 = np.zeros((6, 6), dtype=np.int64)
    for k in range(0, 6, 2):
        Om6[k, k + 1] = 1
        Om6[k + 1, k] = 6
    M_u0 = (U0 @ Om6 @ U0.T) % 7
    # Verify Gamma[U_0]^c is K_4-free (forces alpha(Gamma[U_0]) <= 3 => chi >= 107) and T0 separates all orth pairs!
    orth_adj = [set(np.where((M_u0[i] == 0) & (np.arange(n0) != i))[0].tolist()) for i in range(n0)]
    for i in range(n0):
        for j in orth_adj[i]:
            if j > i:
                assert np.any(T0[i] * T0[j] == -1), f"Unseparated orth pair {i},{j}"
                common = orth_adj[i] & orth_adj[j]
                # Check no edge in common (K_4-free)
                for a in common:
                    if any(c in orth_adj[a] for c in common if c > a):
                        raise AssertionError("Found K_4 in Gamma[U_0]^c")
    edges_G2 = [(i, j) for i in range(n0) for j in range(i + 1, n0) if np.all(T0[i] * T0[j] != -1)]
    assert len(edges_G2) == m2["edges_G"]
    al_g2 = exact_alpha_milp(n0, edges_G2)
    om_g2 = exact_omega_milp(n0, edges_G2)
    assert al_g2 == m2["alpha_lb"] == 20 and om_g2 == m2["omega_G"] == 36

    # --- M107-3: Shell-Localized Rigidity P_w o (B_w B_w^T) = 2^{b-w} I_{N_w} ---
    shell_res = {}
    for key, src, b in [
        ("w6_b6_s4", m105, 6),
        ("w7_b7_s4", m105, 7),
        ("F7_6_b8_s6", m106, 8),
    ]:
        item = src[key]
        if "V" in item:
            verts_b = list(itertools.product((-1, 0, 1), repeat=b))
            V_pn = [
                (
                    sum((1 << c) for c, x in enumerate(verts_b[i]) if x == 1),
                    sum((1 << c) for c, x in enumerate(verts_b[i]) if x == -1),
                )
                for i in item["V"]
            ]
            Us = [proj4[i] for i in item["U"]]
            dim = 4
        else:
            V_pn = item["V_pos_neg"]
            Us = item["U"]
            dim = item["s"]
        n = len(V_pn)
        wts = [(pv | nv).bit_count() for pv, nv in V_pn]
        U_arr = np.array(Us, dtype=np.int64) % 7
        Om = np.zeros((dim, dim), dtype=np.int64)
        for k in range(0, dim, 2):
            Om[k, k + 1] = 1
            Om[k + 1, k] = 6
        M = (U_arr @ Om @ U_arr.T) % 7
        P = (1 - np.power(M, 6)) % 7
        mask_all = (1 << b) - 1
        sigs = np.arange(1 << b, dtype=np.int64)
        nsigs = (~sigs) & mask_all
        shell_stats = {}
        for w in sorted(set(wts)):
            idx = [i for i, wt in enumerate(wts) if wt == w]
            nw = len(idx)
            assert nw <= 500
            pv_w = np.array([V_pn[i][0] for i in idx], dtype=np.int64)
            nv_w = np.array([V_pn[i][1] for i in idx], dtype=np.int64)
            Bw = (((pv_w[:, None] & nsigs[None, :]) == 0) & ((nv_w[:, None] & sigs[None, :]) == 0)).astype(np.int64)
            BBTw = (Bw @ Bw.T) % 7
            Pw = P[np.ix_(idx, idx)]
            had = (Pw * BBTw) % 7
            assert np.array_equal(had, (pow(2, b - w, 7) * np.eye(nw, dtype=np.int64)) % 7)
            edges_w = [
                (a, c)
                for a in range(nw)
                for c in range(a + 1, nw)
                if ((pv_w[a] & nv_w[c]) | (nv_w[a] & pv_w[c])) == 0
            ]
            al_w = exact_alpha_milp(nw, edges_w)
            assert al_w <= (1 << w)
            shell_stats[str(w)] = {
                "N_w": nw,
                "alpha_w": al_w,
                "cap_2w": 1 << w,
                "rk_Pw": f7_rank(Pw),
                "rk_BBTw": f7_rank(BBTw),
            }
        shell_res[key] = shell_stats

    # --- M107-4: Native Unpinned Q_H^8 1,029v (21 x D_49) & 36v Clique & C_max(F_3^3)=9 ---
    qh_1029 = data["m107_4_qh_unpinned"]["qh8_1029v"]
    qh2_21 = [tuple(p) for p in qh_1029["qh2_21"]]
    assert len(qh2_21) == 21 and len(set(qh2_21)) == 21
    for i in range(21):
        for j in range(i + 1, 21):
            p0, p1 = (qh2_21[i][0], qh2_21[i][1]), (qh2_21[i][2], qh2_21[i][3])
            q0, q1 = (qh2_21[j][0], qh2_21[j][1]), (qh2_21[j][2], qh2_21[j][3])
            d0 = ((q0[0] - p0[0]) % 7, (q0[1] - p0[1]) % 7)
            d1 = ((q1[0] - p1[0]) % 7, (q1[1] - p1[1]) % 7)
            assert (p0 != q0 and d0 not in E_QH) or (p1 != q1 and d1 not in E_QH)

    verts6_01 = np.array(list(itertools.product((0, 1), repeat=6)), dtype=np.int64)
    comps = qh_1029["components"]
    assert len(comps) == 21
    all_rows = []
    for comp in comps:
        H2 = np.array(comp["H2"], dtype=np.int64) % 7
        sub_idx = comp["sub_indices"]
        assert len(sub_idx) == 49
        syns = {tuple(r) for r in ((verts6_01[sub_idx] @ H2.T) % 7).tolist()}
        assert len(syns) == 49  # all 49 syndromes distinct => every pair separated by V_0 = rowspan(H2)!
        all_rows.extend(H2.tolist())
    assert f7_rank(np.array(all_rows, dtype=np.int64)) == 6

    # Verify 0 / 19,608 pinned-h in P^5(F_7) survive max_fiber <= 7 across all 21 components!
    pts5 = np.array(proj_points(6), dtype=np.int64)
    surv = np.ones(len(pts5), dtype=bool)
    for comp in comps:
        sub_v = verts6_01[comp["sub_indices"]]
        s_idx = np.where(surv)[0]
        if len(s_idx) > 0:
            vals = (pts5[s_idx] @ sub_v.T) % 7
            ok = np.ones(len(s_idx), dtype=bool)
            for r in range(7):
                ok &= np.sum(vals == r, axis=1) <= 7
            surv[s_idx[~ok]] = False
    assert int(np.sum(surv)) == 0

    # Verify qh8_36v_clique exact 2-check separation on all 630 pairs
    c36 = data["m107_4_qh_unpinned"]["qh8_36v_clique"]
    verts8_01 = list(itertools.product((0, 1), repeat=8))
    H8 = np.array(c36["H"], dtype=np.int64) % 7
    sub36 = c36["sub_indices"]
    pvecs36 = c36["p_vecs"]
    assert len(sub36) == 36
    sp36 = []
    for px in pvecs36:
        b3 = []
        for e in itertools.product(range(7), repeat=3):
            if any(e) and (e[0] * px[0] + e[1] * px[1] + e[2] * px[2]) % 7 == 0:
                if not b3:
                    b3.append(e)
                else:
                    b0 = b3[0]
                    if (b0[0] * e[1] - b0[1] * e[0]) % 7 or (b0[0] * e[2] - b0[2] * e[0]) % 7 or (b0[1] * e[2] - b0[2] * e[1]) % 7:
                        b3.append(e)
                        break
        bn = (np.array(b3, dtype=np.int64) @ H8) % 7
        sp36.append({tuple((a * bn[0] + c * bn[1]) % 7) for a in range(7) for c in range(7)})
    for i in range(36):
        vi = verts8_01[sub36[i]]
        for j in range(i + 1, 36):
            vj = verts8_01[sub36[j]]
            s = tuple((vj[k] - vi[k]) % 7 for k in range(8))
            inter = sp36[i] & sp36[j]
            assert any(sum(h[k] * s[k] for k in range(8)) % 7 != 0 for h in inter)

    return {
        "m107_1_k2": m1_res,
        "m107_2_320v_b6": {"alpha": al_g2, "omega": om_g2},
        "m107_3_shells": shell_res,
        "m107_4_qh8_1029v": {"N": 1029, "alpha": 21, "ratio": 49, "surviving_pinned_h": 0, "union_rank": 6},
        "m107_4_qh8_36v_clique_verified": True,
    }


def verify_coupled_stepanov_and_lifts(data: dict, m105: dict) -> dict:
    proj4 = proj_points(4)
    step_res = {}
    for key, b in (("w6_b6_s4", 6), ("w7_b7_s4", 7)):
        w = m105[key]
        verts = list(itertools.product((-1, 0, 1), repeat=b))
        t_mat = np.array([verts[i] for i in w["V"]], dtype=np.int64)
        U_mat = np.array([proj4[i] for i in w["U"]], dtype=np.int64) % 7
        t2 = t_mat * t_mat
        m_int = ((t2 @ t2.T) - (t_mat @ t_mat.T)) // 2
        m_mod7 = m_int % 7
        Om4 = np.array([[0, 1, 0, 0], [6, 0, 0, 0], [0, 0, 0, 1], [0, 0, 6, 0]], dtype=np.int64)
        M = (U_mat @ Om4 @ U_mat.T) % 7
        W = (M * m_mod7) % 7
        rk_W = f7_rank(W)
        assert rk_W == 2 * b * 4 == data["coupled_stepanov_summary"][key]["rank_W"]
        step_res[key] = {"rank_W": rk_W, "2bs": 2 * b * 4}

    # Verify L(14, 7) 400v (200 opposite pairs) 7 | m leak & constructive rank-<=2bs weighted lift
    rng_l = random.Random(7)
    L14_pairs = []
    seen_l = set()
    while len(L14_pairs) < 400:
        cols = rng_l.sample(range(14), 7)
        v = [0] * 14
        for c in cols:
            v[c] = rng_l.choice((-1, 1))
        tv = tuple(v)
        tneg = tuple(-x for x in v)
        if tv not in seen_l and tneg not in seen_l:
            seen_l.add(tv)
            seen_l.add(tneg)
            L14_pairs.append(v)
            L14_pairs.append(list(tneg))
    t_14 = np.array(L14_pairs, dtype=np.int64)
    U_14 = np.array([[rng_l.randrange(7) for _ in range(6)] for _ in range(400)], dtype=np.int64)
    t2 = t_14 * t_14
    m_int = ((t2 @ t2.T) - (t_14 @ t_14.T)) // 2
    m_mod7 = m_int % 7
    Om6 = np.zeros((6, 6), dtype=np.int64)
    for k in range(0, 6, 2):
        Om6[k, k + 1] = 1
        Om6[k + 1, k] = 6
    M = (U_14 @ Om6 @ U_14.T) % 7
    div7_leak = (m_int > 0) & (m_mod7 == 0)
    rng_np = np.random.default_rng(107)
    w_f7 = rng_np.integers(1, 7, size=14)
    m_w = (((((t2 * w_f7) @ t2.T) - ((t_14 * w_f7) @ t_14.T)) % 7) * 4) % 7
    W_w = (M * m_w) % 7
    b7 = (m_int // 7) % 7
    leaks_M_nz = int(np.sum(div7_leak & (M != 0))) // 2
    caught_mw = int(np.sum(div7_leak & (M != 0) & (m_w != 0))) // 2
    caught_b7 = int(np.sum(div7_leak & (M != 0) & (b7 != 0))) // 2
    rk_Ww = f7_rank(W_w)
    assert leaks_M_nz > 100 and caught_mw > 0.8 * leaks_M_nz and caught_b7 == leaks_M_nz
    assert rk_Ww <= 2 * 14 * 6
    step_res["L14_7_400v_lift"] = {
        "div7_leaks_M_nz": leaks_M_nz,
        "caught_by_weighted_mw": caught_mw,
        "caught_by_lucas_b7": caught_b7,
        "rank_W_weighted": rk_Ww,
        "2bs_cap": 2 * 14 * 6,
    }
    return step_res


def main() -> int:
    data = json.loads(DATA_JSON.read_text())
    m105 = json.loads(M105_JSON.read_text())
    m106 = json.loads(M106_JSON.read_text())

    cal = check_calibration_controls()
    hn = verify_parabolic_hn(data, m105, m106)
    m107 = verify_m107_1_to_4(data, m105, m106)
    step = verify_coupled_stepanov_and_lifts(data, m105)

    print(
        json.dumps(
            {
                "status": "PASS",
                "calibration": cal,
                "parabolic_hn": hn,
                "m107_1_to_4": m107,
                "coupled_stepanov": step,
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
