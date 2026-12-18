#!/usr/bin/env python3
r"""
Stage 33 Phase 2 — Track 33-B Pillars 33-B2 & 33-B3:
1. Exact Ghost G8 Audit of the verified [[23, 14]]_7 near-edge-free code (base = 3.268944 > 3.258841, n_bad = 7 pairs!)
   computing its exact 23-dim bad-edge weight enumerator and exact Thm B33-6 3-term decomposition at s_0 = u_1, 0.65, 0.75, 0.85!
2. Direct Constructive Discrete Ghost G8 Hunt across C_7^2, C_7^3 (Orbit 103 & 974), C_7^4 (I_108), C_7^5 (I_367),
   and Positive Control Haemers G_27^1 & G_27^2 in the exact live window |S| in (alpha_n, vartheta^n]!
3. Continuous Soft-Code & Lovasz-Face Ghost G8 Audit (max_{x in M_n} a_0(x) vartheta^n = 1 - min_{M_n} g_x(u_1) vartheta^n,
   plus general soft-distribution x in Delta(V) with a_0(x) <= e^{eps n} vartheta^{-n}) on C_5^1, C_5^2, G_27^1, C_7^1, C_7^2, C_7^3!
4. Exact Integer Planted Franz-Parisi Overlap Potential V_FP(k) = max{|I'| : |I' cap I*| = k} via OR-Tools CP-SAT
   across C_5^2 (I_5), Positive Control G_27^1 (I_6), C_7^2 (I_10), and C_7^3 (Orbit 103 max-capture & Orbit 974 min-capture!),
   plus exact CP-SAT audit of alpha(G_27^2)!
5. Multi-Replica Exponential-Clock Caro-Wei Rounding Overlap Distribution P(q) & Thm B33-3 Route 1 exact comparison
   on C_5^2, G_27^1, C_7^2, C_7^3, C_7^4!

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from ortools.sat.python import cp_model

from run_33_b1_exact_face_capture import (
    build_cyclic_graph, build_haemers_g27, strong_power_adj,
    build_lovasz_face_general,
)
from run_33_b1_n3_and_controls import load_all_1016_i33_orbits


def build_c7_lovasz_face(n):
    """Exact Lovasz face M_n(C_7): hat{x}(xi) = 0 whenever xi != 0 and xi in {0,1,2,5,6}^n."""
    N = 7 ** n
    freqs = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    in_face = (np.arange(N) == 0) | np.any((freqs == 3) | (freqs == 4), axis=1)
    nf_idx = np.where(~in_face)[0]
    nf_vecs = freqs[nf_idx]
    nf_canon = nf_vecs[nf_idx < (((-nf_vecs) % 7) @ p7)]
    angles = 2.0 * np.pi * ((nf_canon @ freqs.T) % 7) / 7.0
    A_eq = np.vstack([np.ones((1, N)), np.cos(angles), np.sin(angles)])
    b_eq = np.zeros(len(A_eq)); b_eq[0] = 1.0
    return A_eq, b_eq, N - len(A_eq)

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_BAR_C7 = 1.0 + 2.0 * U1_C7
TH_C7 = 7.0 / TH_BAR_C7


def eval_g8_metrics(n, M, wt_counts_ordered, th_base, s0_list):
    a0 = 1.0 / M
    eps = math.log(max(a0 * (th_base ** n), 1e-300)) / n
    g_1 = float(sum(wt_counts_ordered.values())) / (M * M)
    out = {
        "n": n, "M": M, "rate_base": round(M ** (1.0 / n), 6), "eps": round(eps, 6),
        "total_ordered_edges": int(sum(wt_counts_ordered.values())),
        "avg_deg": round(sum(wt_counts_ordered.values()) / M, 4),
        "inv_F1": round(1.0 / (a0 + g_1), 4),
        "inv_F1_root": round((1.0 / (a0 + g_1)) ** (1.0 / n), 6),
        "wt_hist_ordered": {str(k): int(v) for k, v in sorted(wt_counts_ordered.items()) if v > 0},
        "couplings": {},
    }
    for s0 in s0_list:
        g_s = sum(v * (s0 ** k) for k, v in wt_counts_ordered.items()) / (M * M)
        if g_s <= 0.0:
            out["couplings"][f"{s0:.4f}"] = {"g_s": 0.0, "delta": "inf", "tilde_kappa_per": 0.0, "Q_s0": "-inf"}
            continue
        num = sum(k * v * (s0 ** k) for k, v in wt_counts_ordered.items()) / (M * M)
        tk_per = (num / g_s) / n
        m_ref = th_base ** (-n)
        delta = math.log(m_ref / g_s) / n
        Q_val = -delta + tk_per * math.log(1.0 / s0)
        tot_gap = math.log(g_1 / m_ref) / n
        jensen_gap = tot_gap - Q_val
        out["couplings"][f"{s0:.4f}"] = {
            "g_s_over_th_neg_n": round(g_s / m_ref, 8),
            "delta_vs_th": round(delta, 6),
            "tilde_kappa_per": round(tk_per, 6),
            "Q_s0": round(Q_val, 6),
            "jensen_gap": round(jensen_gap, 6),
            "tot_gap_g1": round(tot_gap, 6),
            "defeats_A33_1p_at_s0": bool(Q_val <= 0.0),
        }
    return out


def eval_continuous_g8_metrics(n, x, adj_wt_dict, th_base, s0_list):
    """Exact Thm B33-6 metrics for an arbitrary continuous probability vector x in Delta(V)."""
    x = np.asarray(x, dtype=np.float64)
    x = np.maximum(x, 0.0)
    x = x / np.sum(x)
    a0 = float(np.dot(x, x))
    eps = math.log(max(a0 * (th_base ** n), 1e-300)) / n
    # wt_sums[k] = sum_{u != v, wt(u-v)=k} x_u x_v
    wt_sums = {}
    for k, M_k in adj_wt_dict.items():
        wt_sums[k] = float(x @ (M_k @ x))
    g_1 = sum(wt_sums.values())
    out = {
        "n": n, "a0": round(a0, 8), "a0_times_th_n": round(a0 * (th_base ** n), 8),
        "eps": round(eps, 6), "inv_F1": round(1.0 / (a0 + g_1), 6),
        "inv_F1_root": round((1.0 / (a0 + g_1)) ** (1.0 / n), 6),
        "supp": int(np.sum(x > 1e-9)),
        "couplings": {},
    }
    for s0 in s0_list:
        g_s = sum(val * (s0 ** k) for k, val in wt_sums.items())
        if g_s <= 1e-15:
            out["couplings"][f"{s0:.4f}"] = {"g_s": 0.0, "Q_s0": "-inf", "defeats_A33_1p_at_s0": True}
            continue
        num = sum(k * val * (s0 ** k) for k, val in wt_sums.items())
        tk_per = (num / g_s) / n
        m_ref = th_base ** (-n)
        delta = math.log(m_ref / g_s) / n
        Q_val = -delta + tk_per * math.log(1.0 / s0)
        tot_gap = math.log(g_1 / m_ref) / n
        jensen_gap = tot_gap - Q_val
        out["couplings"][f"{s0:.4f}"] = {
            "g_s_over_th_neg_n": round(g_s / m_ref, 8),
            "delta_vs_th": round(delta, 6),
            "tilde_kappa_per": round(tk_per, 6),
            "Q_s0": round(Q_val, 6),
            "jensen_gap": round(jensen_gap, 6),
            "tot_gap_g1": round(tot_gap, 6),
            "defeats_A33_1p_at_s0": bool(Q_val <= 0.0),
        }
    return out


def audit_best_w2_23_14():
    t0 = time.time()
    path = "/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/best_w2_23_14.json"
    with open(path) as f:
        d = json.load(f)
    A = np.array(d["A"], dtype=np.int64) % 7
    assert A.shape == (9, 14)
    vals = np.array([0, 1, 6], dtype=np.int64)
    M7 = 3 ** 7
    idx = np.arange(M7, dtype=np.int64)
    V7 = np.zeros((M7, 7), dtype=np.int64)
    tmp = idx.copy()
    for j in range(6, -1, -1):
        V7[:, j] = vals[tmp % 3]; tmp //= 3
    w7 = np.sum(V7 != 0, axis=1)
    AL = (V7 @ A[:, :7].T) % 7
    AR = (V7 @ A[:, 7:].T) % 7

    wt_hist = {}
    bad_vecs = []
    for i0 in range(0, M7, 64):
        S = (AL[i0:i0 + 64, None, :] + AR[None, :, :]) % 7
        ok = np.all((S == 0) | (S == 1) | (S == 6), axis=2)
        ii, jj = np.where(ok)
        for a, b in zip(ii.tolist(), jj.tolist()):
            gi = i0 + a
            if gi == 0 and b == 0:
                continue
            w_tot = int(w7[gi] + w7[b] + np.sum(S[a, b] != 0))
            wt_hist[w_tot] = wt_hist.get(w_tot, 0) + 1
            bad_vecs.append((w_tot, int(w7[gi] + w7[b]), int(np.sum(S[a, b] != 0))))
    assert sum(wt_hist.values()) == 14
    M = 7 ** 14
    wt_ord = {w: M * cnt for w, cnt in wt_hist.items()}
    res = eval_g8_metrics(23, M, wt_ord, TH_C7, [U1_C7, 0.65, 0.75, 0.85])
    res["exact_bad_edge_wts_single_vertex"] = {str(k): int(v) for k, v in sorted(wt_hist.items())}
    res["bad_edge_breakdown_wt14_wt9"] = sorted(bad_vecs)
    res["elapsed_sec"] = round(time.time() - t0, 2)
    res["provenance"] = "CERTIFIED NUMERIC — EXACT INTEGER (all 3^14 = 4,782,969 ternary vectors checked)"
    u1_r = res["couplings"][f"{U1_C7:.4f}"]
    s75_r = res["couplings"]["0.7500"]
    print(f"[G8 EXACT [[23,14]]_7] base=3.268944 (eps={res['eps']:.6f}), 14 edges wts={wt_hist} ({res['elapsed_sec']}s)")
    print(f"   at u1=0.5550: g/th^-n={u1_r['g_s_over_th_neg_n']:.6f}, delta={u1_r['delta_vs_th']:+.6f}, tk/n={u1_r['tilde_kappa_per']:.5f}, Q(u1)={u1_r['Q_s0']:+.6f}, J={u1_r['jensen_gap']:.6f}, DEFEATS={u1_r['defeats_A33_1p_at_s0']}")
    print(f"   at s0=0.7500: g/th^-n={s75_r['g_s_over_th_neg_n']:.6f}, delta={s75_r['delta_vs_th']:+.6f}, tk/n={s75_r['tilde_kappa_per']:.5f}, Q(0.75)={s75_r['Q_s0']:+.6f}, DEFEATS={s75_r['defeats_A33_1p_at_s0']}", flush=True)
    return res


def load_c7_cube_orbit(orbit_id):
    for oid, stab, vs in load_all_1016_i33_orbits():
        if oid == orbit_id:
            return list(vs), int(stab)
    raise ValueError(f"Orbit {orbit_id} not found!")


def construct_g8_c7_n(n, base_IS_indices, M_targets, label=""):
    N = 7 ** n
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    b1 = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
    b1_wt = np.sum(b1 != 0, axis=1)
    nz_mask = b1_wt > 0
    b1_nz = b1[nz_mask]
    b1_nz_wt = b1_wt[nz_mask]
    b1_nz_u1 = U1_C7 ** b1_nz_wt
    freqs = np.array(list(product(range(7), repeat=n)), dtype=np.int64)

    def get_neighbors_u1(v_idx):
        v = freqs[v_idx]
        nbrs = ((v[None, :] + b1_nz) % 7) @ p7
        return nbrs, b1_nz_u1, b1_nz_wt

    in_S = np.zeros(N, dtype=bool)
    score = np.zeros(N, dtype=np.float64)
    for v in base_IS_indices:
        in_S[v] = True
        nbrs, wts, _ = get_neighbors_u1(v)
        score[nbrs] += wts
    assert np.max(score[in_S]) < 1e-12, "Base set is NOT an independent set!"

    cur_S = list(base_IS_indices)
    results = {}
    for M in sorted(M_targets):
        while len(cur_S) < M:
            best_u = int(np.argmin(np.where(in_S, 1e18, score)))
            in_S[best_u] = True
            cur_S.append(best_u)
            nbrs, wts, _ = get_neighbors_u1(best_u)
            score[nbrs] += wts
        for _ in range(400):
            s_arr = np.array(cur_S, dtype=np.int64)
            out_pos = int(np.argmax(score[s_arr]))
            u_out = int(s_arr[out_pos])
            if score[u_out] < 1e-12:
                break
            in_S[u_out] = False
            nbrs_o, wts_o, _ = get_neighbors_u1(u_out)
            score[nbrs_o] -= wts_o
            u_in = int(np.argmin(np.where(in_S, 1e18, score)))
            if score[u_in] < score[u_out] - 1e-12:
                in_S[u_in] = True
                cur_S[out_pos] = u_in
                nbrs_i, wts_i, _ = get_neighbors_u1(u_in)
                score[nbrs_i] += wts_i
            else:
                in_S[u_out] = True
                score[nbrs_o] += wts_o
                break
        wt_ord = {}
        S_set = set(cur_S)
        for u in cur_S:
            nbrs, _, hwts = get_neighbors_u1(u)
            for nb, hw in zip(nbrs.tolist(), hwts.tolist()):
                if nb in S_set:
                    wt_ord[hw] = wt_ord.get(hw, 0) + 1
        rec = eval_g8_metrics(n, M, wt_ord, TH_C7, [U1_C7, 0.65, 0.75])
        results[f"M{M}"] = rec
        u1r = rec["couplings"][f"{U1_C7:.4f}"]
        s75r = rec["couplings"]["0.7500"]
        print(f"  [G8 C_7^{n}{label} M={M:3d}] base={rec['rate_base']:.5f} (eps={rec['eps']:+.5f}) | edges={rec['total_ordered_edges']:4d} | u1: delta={u1r['delta_vs_th']:+.5f}, tk/n={u1r['tilde_kappa_per']:.4f}, Q={u1r['Q_s0']:+.5f}, J={u1r['jensen_gap']:.5f} | s=0.75: Q={s75r['Q_s0']:+.5f} | 1/F1={rec['inv_F1']:.2f}", flush=True)
    return results


def construct_g8_g27(n, base_IS, M_targets):
    A1, _ = build_haemers_g27()
    An = strong_power_adj(A1, n)
    N = 27 ** n
    u1_g = 0.20
    nbr_list = []
    for u in range(N):
        nbrs = np.where(An[u] == 1)[0]
        if n == 1:
            hwts = np.ones(len(nbrs), dtype=np.int64)
        else:
            u1c, u2c = u // 27, u % 27
            hwts = np.array([(u1c != int(v) // 27) + (u2c != int(v) % 27) for v in nbrs], dtype=np.int64)
        nbr_list.append((nbrs, u1_g ** hwts, hwts))
    in_S = np.zeros(N, dtype=bool)
    score = np.zeros(N, dtype=np.float64)
    for v in base_IS:
        in_S[v] = True
        nbrs, wts, _ = nbr_list[v]
        score[nbrs] += wts
    cur_S = list(base_IS)
    results = {}
    for M in sorted(M_targets):
        while len(cur_S) < M:
            u = int(np.argmin(np.where(in_S, 1e18, score)))
            in_S[u] = True; cur_S.append(u)
            nbrs, wts, _ = nbr_list[u]; score[nbrs] += wts
        for _ in range(300):
            s_arr = np.array(cur_S, dtype=np.int64)
            out_pos = int(np.argmax(score[s_arr])); u_out = int(s_arr[out_pos])
            if score[u_out] < 1e-12: break
            in_S[u_out] = False
            nbrs_o, wts_o, _ = nbr_list[u_out]; score[nbrs_o] -= wts_o
            u_in = int(np.argmin(np.where(in_S, 1e18, score)))
            if score[u_in] < score[u_out] - 1e-12:
                in_S[u_in] = True; cur_S[out_pos] = u_in
                nbrs_i, wts_i, _ = nbr_list[u_in]; score[nbrs_i] += wts_i
            else:
                in_S[u_out] = True; score[nbrs_o] += wts_o; break
        wt_ord = {}
        S_set = set(cur_S)
        for u in cur_S:
            nbrs, _, hwts = nbr_list[u]
            for nb, hw in zip(nbrs.tolist(), hwts.tolist()):
                if nb in S_set: wt_ord[hw] = wt_ord.get(hw, 0) + 1
        rec = eval_g8_metrics(n, M, wt_ord, 9.0, [0.20, 0.35, 0.50])
        results[f"M{M}"] = rec
        u1r = rec["couplings"]["0.2000"]
        s50r = rec["couplings"]["0.5000"]
        print(f"  [G8 G_27^{n} M={M:2d}] base={rec['rate_base']:.4f} (eps={rec['eps']:+.4f}) | edges={rec['total_ordered_edges']:4d} | u1=0.20: delta={u1r['delta_vs_th']:+.5f}, tk/n={u1r['tilde_kappa_per']:.4f}, Q={u1r['Q_s0']:+.5f} | s=0.50: Q={s50r['Q_s0']:+.5f}", flush=True)
    return results


def build_c7_wt_matrices(n):
    N = 7 ** n
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    freqs = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
    b1 = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
    b1_wt = np.sum(b1 != 0, axis=1)
    adj_wt = {}
    for k in range(1, n + 1):
        offs = b1[b1_wt == k]
        rows, cols = [], []
        for u in range(N):
            nbrs = ((freqs[u][None, :] + offs) % 7) @ p7
            rows.extend([u] * len(nbrs))
            cols.extend(nbrs.tolist())
        adj_wt[k] = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
    return adj_wt


def continuous_face_g8_audit(name, n, A_eq, b_eq, adj_wt, th_base, u1, s0_list, seed_vecs):
    """
    Audit continuous soft-code Ghost G8 on the Lovasz face M_n(G):
    Since F_x(u_1) = a_0(x) + g_x(u_1) = vartheta^{-n} on M_n, maximizing a_0(x) over M_n
    EXACTLY minimizes g_x(u_1) over M_n! Solve max_{M_n} ||x||_2^2 via Frank-Wolfe / exact LP-ascent
    (exact local/global extreme vertices of M_n) from multiple seeds (including exact face-capture optima!).
    """
    N = A_eq.shape[1]
    best_a0 = -1.0
    best_x_a0 = None
    best_Q = 1e9
    best_x_Q = None
    rng = np.random.default_rng(3301)

    all_starts = list(seed_vecs)
    for _ in range(12):
        # Random extreme point of M_n
        c = rng.standard_normal(N)
        r = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if r.success:
            all_starts.append(r.x)

    for x0 in all_starts:
        x = np.maximum(np.asarray(x0, dtype=np.float64), 0.0)
        x = x / np.sum(x)
        # Convex maximization of ||x||_2^2 over polytope M_n via exact gradient-LP ascent (converges to vertex!)
        for _ in range(15):
            r = linprog(-x, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not r.success:
                break
            x_new = np.maximum(r.x, 0.0)
            if float(np.dot(x_new, x_new)) <= float(np.dot(x, x)) + 1e-12:
                break
            x = x_new
        a0_val = float(np.dot(x, x))
        if a0_val > best_a0:
            best_a0 = a0_val
            best_x_a0 = x.copy()
        met = eval_continuous_g8_metrics(n, x, adj_wt, th_base, s0_list)
        q_u1 = met["couplings"][f"{u1:.4f}"]["Q_s0"]
        if q_u1 == "-inf":
            best_Q = -1e9
            best_x_Q = x.copy()
        elif isinstance(q_u1, float) and q_u1 < best_Q:
            best_Q = q_u1
            best_x_Q = x.copy()
    if best_x_Q is None:
        best_x_Q = best_x_a0.copy()

    rec_a0 = eval_continuous_g8_metrics(n, best_x_a0, adj_wt, th_base, s0_list)
    rec_Q = eval_continuous_g8_metrics(n, best_x_Q, adj_wt, th_base, s0_list)
    u1k = f"{u1:.4f}"
    c_u1 = rec_a0["couplings"][u1k]
    if c_u1.get("Q_s0") == "-inf":
        print(f"  [FACE SOFT G8 {name:7s}] max_M a0*th^n = {rec_a0['a0_times_th_n']:.6f} (EXACT ZERO-EDGE IS ON FACE: g(u1)=0, Q(u1)=-inf!)", flush=True)
    else:
        print(f"  [FACE SOFT G8 {name:7s}] max_M a0*th^n = {rec_a0['a0_times_th_n']:.6f} (g(u1)/th^-n={c_u1['g_s_over_th_neg_n']:.6f}, delta={c_u1['delta_vs_th']:+.5f}, tk/n={c_u1['tilde_kappa_per']:.4f}, Q(u1)={c_u1['Q_s0']:+.5f}, DEFEATS={c_u1['defeats_A33_1p_at_s0']})", flush=True)
    return {"max_a0_vertex": rec_a0, "min_Q_u1_vertex": rec_Q, "x_max_a0": best_x_a0}


def build_cube_clique_lists(p, n):
    cliques = []
    for pt in product(range(p), repeat=n):
        clq = []
        for d in product([0, 1], repeat=n):
            v = 0
            for j in range(n):
                v = v * p + ((pt[j] + d[j]) % p)
            clq.append(v)
        cliques.append(clq)
    return cliques


def exact_fp_cpsat(name, N, cliques, I_star, time_limit=12.0):
    """
    EXACT INTEGER Planted Franz-Parisi Overlap Potential via OR-Tools CP-SAT:
      V_FP(k) := max { |I'| : I' in IS(G), |I' cap I*| = k }   for EVERY k = 0..|I*|.
    Records exact OPTIMAL vs FEASIBLE provenance for every k!
    """
    t0 = time.time()
    alpha = len(I_star)
    I_set = set(I_star)
    v_fp = {}
    statuses = {}
    upper_bounds = {}
    for k in range(alpha + 1):
        model = cp_model.CpModel()
        y = [model.NewBoolVar(f"y{v}") for v in range(N)]
        for clq in cliques:
            model.Add(sum(y[v] for v in clq) <= 1)
        model.Add(sum(y[v] for v in I_star) == k)
        model.Maximize(sum(y))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = time_limit
        st = solver.Solve(model)
        st_name = solver.StatusName(st)
        statuses[str(k)] = st_name
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            v_fp[k] = int(round(solver.ObjectiveValue()))
            upper_bounds[str(k)] = int(round(solver.BestObjectiveBound()))
        else:
            v_fp[k] = -1
            upper_bounds[str(k)] = -1
    all_opt = all(s == "OPTIMAL" for s in statuses.values())
    deficits = [alpha - v_fp[k] if v_fp[k] >= 0 else None for k in range(alpha + 1)]
    valid_def = [d for d in deficits if d is not None]
    max_bar = max(valid_def) if valid_def else 0
    ogp_ks = [k for k in range(1, alpha) if v_fp[k] >= 0 and v_fp[k] < alpha]
    el = round(time.time() - t0, 2)
    print(f"[FP CP-SAT {name:12s}] alpha={alpha:2d} all_OPT={all_opt} ({el}s) | max_bar={max_bar} | barrier_ks={len(ogp_ks)}/{alpha-1}")
    print(f"   V_FP(k): {[v_fp[k] for k in range(alpha+1)]}")
    print(f"   Deficit: {deficits}", flush=True)
    return {
        "name": name, "N": N, "alpha": alpha, "all_optimal": all_opt,
        "V_FP": {str(k): v_fp[k] for k in range(alpha + 1)},
        "upper_bounds": upper_bounds, "statuses": statuses,
        "deficits": deficits, "max_barrier": max_bar,
        "num_strict_barrier_overlaps": len(ogp_ks), "total_interior_overlaps": alpha - 1,
        "elapsed_sec": el,
        "provenance": "CERTIFIED NUMERIC — EXACT INTEGER (OR-Tools CP-SAT global optimum)" if all_opt else "CERTIFIED NUMERIC — PARTIAL CP-SAT (check statuses)",
    }


def exact_alpha_g27_sq():
    """Find alpha(G_27^2) via CP-SAT using exact 3-cliques of G_27 -> 9-cliques of G_27^2 + edges!"""
    t0 = time.time()
    A1, _ = build_haemers_g27()
    # Find all maximal cliques (triangles) of G_27 = srg(27, 10, 1, 5): every edge is in a unique triangle (lambda=1)!
    #Wait: 27*10/2 = 135 edges, 135/3 = 45 triangles! Each edge is covered by its unique triangle!
    tris = []
    for i in range(27):
        for j in range(i + 1, 27):
            if A1[i, j]:
                for k in range(j + 1, 27):
                    if A1[i, k] and A1[j, k]:
                        tris.append((i, j, k))
    assert len(tris) == 45, f"Expected 45 triangles in G_27, got {len(tris)}"
    # Every edge of G_27^2 is covered by a 9-clique T_a x T_b (45*45 = 2025 cliques of size 9) + single-coord T_a x {v}?
    # Wait: T_a x T_b covers all pairs (u1, u2) ~ (v1, v2) including u1=v1 (pick any T_a containing u1)!
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y{v}") for v in range(729)]
    for t1 in tris:
        for t2 in tris:
            model.Add(sum(y[a * 27 + b] for a in t1 for b in t2) <= 1)
    # Break symmetry: fix vertex 0 = 1 (G_27^2 is vertex-transitive!)
    model.Add(y[0] == 1)
    model.Maximize(sum(y))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = 15.0
    st = solver.Solve(model)
    st_name = solver.StatusName(st)
    val = int(round(solver.ObjectiveValue()))
    ub = int(round(solver.BestObjectiveBound()))
    el = round(time.time() - t0, 2)
    print(f"[G_27^2 CP-SAT alpha] status={st_name}, best_IS={val}, ub={ub} (vs 6^2=36, Haemers 7^2=49, 9^2=81) ({el}s)", flush=True)
    return {"status": st_name, "alpha_lb": val, "alpha_ub": ub, "n_9cliques": len(tris) ** 2, "elapsed_sec": el}


def multi_replica_caro_wei_overlap(name, n, A_adj, x_opt, I_star, R=400, seed=3307):
    """
    Pillar 33-B3: Multi-replica continuous-time exponential-clock Caro-Wei rounding from x_opt in M_n(G):
      1. Exact analytical Thm B33-3 Route 1 lower bound: E[x(I_CW)] >= sum_v x_v^2 / D_x(v),
         where D_x(v) = sum_{u in N[v]} x_u (closed neighborhood mass)!
      2. Draw R independent rounded sets I^(r) via exponential clocks t_v ~ Exp(x_v), select local minima
         t_v < min_{u ~ v} t_u (exact independent set!), then greedy x-weighted maximal completion.
      3. Compute exact realized capture E[x(I^(r))], E[|I^(r)|], and pairwise replica overlap P(q)
         with q(a, b) = |I^(a) cap I^(b)| / sqrt(|I^(a)| |I^(b)|) AND overlap with planted I*!
    """
    rng = np.random.default_rng(seed)
    N = len(x_opt)
    x = np.maximum(np.asarray(x_opt, dtype=np.float64), 0.0)
    x = x / np.sum(x)
    # Closed neighborhood mass D_x(v) = x_v + (A x)_v
    Dx = x + (A_adj @ x)
    supp_idx = np.where(x > 1e-10)[0]
    cw_route1_lb = float(np.sum((x[supp_idx] ** 2) / Dx[supp_idx]))
    mean_Dx_weighted = float(np.sum(x[supp_idx] * Dx[supp_idx]))
    inv_F1 = 1.0 / mean_Dx_weighted

    # Precompute adjacency lists for fast rounding
    nbrs = [np.where(A_adj[v] > 0)[0] for v in range(N)]
    supp_nbrs = {int(v): [int(u) for u in nbrs[v] if x[u] > 1e-10] for v in supp_idx}
    order_desc = np.argsort(-x)

    sets = []
    raw_caps = []
    comp_caps = []
    raw_sizes = []
    comp_sizes = []
    I_star_set = set(I_star)
    ov_star = []

    for _ in range(R):
        # Continuous-time exponential clocks on supp(x)
        t = np.full(N, np.inf)
        t[supp_idx] = rng.exponential(scale=1.0 / x[supp_idx])
        I_raw = []
        blocked = np.zeros(N, dtype=bool)
        for v in supp_idx:
            tv = t[v]
            ok = True
            for u in supp_nbrs[int(v)]:
                if t[u] <= tv:
                    ok = False
                    break
            if ok:
                I_raw.append(int(v))
                blocked[v] = True
                blocked[nbrs[v]] = True
        raw_caps.append(float(np.sum(x[I_raw])))
        raw_sizes.append(len(I_raw))
        # Greedy x-weighted maximal completion
        I_comp = list(I_raw)
        for v in order_desc:
            if not blocked[v]:
                I_comp.append(int(v))
                blocked[v] = True
                blocked[nbrs[v]] = True
        comp_caps.append(float(np.sum(x[I_comp])))
        comp_sizes.append(len(I_comp))
        s_comp = set(I_comp)
        sets.append(s_comp)
        ov_star.append(len(s_comp & I_star_set) / len(I_star_set))

    # Pairwise replica overlap q(a, b) across all R*(R-1)/2 pairs (subsample 10,000 pairs if R=400)
    qs = []
    idx_a = rng.integers(0, R, size=6000)
    idx_b = rng.integers(0, R, size=6000)
    for a, b in zip(idx_a.tolist(), idx_b.tolist()):
        if a == b:
            continue
        sa, sb = sets[a], sets[b]
        qs.append(len(sa & sb) / math.sqrt(len(sa) * len(sb)))
    qs = np.array(qs)
    hist, edges = np.histogram(qs, bins=[0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.01])
    rec = {
        "name": name, "n": n, "N": N, "R_replicas": R,
        "x_opt_capture_Istar": round(float(np.sum(x[I_star])), 6),
        "cw_route1_exact_lb": round(cw_route1_lb, 6),
        "raw_cw_mean_cap": round(float(np.mean(raw_caps)), 6),
        "comp_cw_mean_cap": round(float(np.mean(comp_caps)), 6),
        "comp_cw_max_cap": round(float(np.max(comp_caps)), 6),
        "raw_mean_size": round(float(np.mean(raw_sizes)), 3),
        "comp_mean_size": round(float(np.mean(comp_sizes)), 3),
        "comp_max_size": int(np.max(comp_sizes)),
        "inv_F1_x_opt": round(inv_F1, 4),
        "overlap_q_mean": round(float(np.mean(qs)), 4),
        "overlap_q_std": round(float(np.std(qs)), 4),
        "overlap_q_p10_p50_p90": [round(float(np.percentile(qs, p)), 4) for p in (10, 50, 90)],
        "overlap_with_Istar_mean": round(float(np.mean(ov_star)), 4),
        "overlap_q_hist_0p1_bins": hist.tolist(),
        "provenance": "CERTIFIED NUMERIC — MONTE CARLO (R=400 replicas) + EXACT ANALYTICAL ROUTE-1 LB",
    }
    print(f"  [CW-REPLICA {name:7s}] x*(I*)={rec['x_opt_capture_Istar']:.4f} | Route1_LB={rec['cw_route1_exact_lb']:.4f} | raw={rec['raw_cw_mean_cap']:.4f} | comp={rec['comp_cw_mean_cap']:.4f} (max|I|={rec['comp_max_size']}) | P(q): mean={rec['overlap_q_mean']:.3f}+/-{rec['overlap_q_std']:.3f}, p10/50/90={rec['overlap_q_p10_p50_p90']} | ov(I*)={rec['overlap_with_Istar_mean']:.3f}", flush=True)
    return rec


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out = {}

    # 1. Exact Ghost G8 audit of [[23, 14]]_7 near-edge-free code!
    print("=== 1. EXACT GHOST G8 AUDIT OF [[23, 14]]_7 NEAR-EDGE-FREE LINEAR CODE ===", flush=True)
    out["g8_w2_23_14"] = audit_best_w2_23_14()

    # 2. Constructive Discrete Ghost G8 hunt on C_7^2..C_7^5 and Positive Control G_27^1, G_27^2!
    print("\n=== 2. CONSTRUCTIVE DISCRETE GHOST G8 HUNT IN LIVE WINDOW (alpha_n, vartheta^n] ===", flush=True)
    # Exact I_10 for C_7^2
    with open(os.path.join(out_dir, "pillar_33_b1_exact_milp.json")) as f:
        b1_p1 = json.load(f)
    with open(os.path.join(out_dir, "pillar_33_b1_part2.json")) as f:
        b1_p2 = json.load(f)
    I10 = b1_p1["C7_n2"]["I_opt"]
    assert len(I10) == 10

    # Load exact Orbit 103 (MAX capture 0.657635) AND Orbit 974 (MIN capture 0.621770) directly from archive!
    I33_orb103, stab103 = load_c7_cube_orbit(103)
    I33_orb974, stab974 = load_c7_cube_orbit(974)
    assert len(I33_orb103) == 33 and len(I33_orb974) == 33

    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        pts108 = np.array(json.load(f)["vertices"], dtype=np.int64) % 7
    I108 = (pts108 @ np.array([343, 49, 7, 1], dtype=np.int64)).tolist(); assert len(I108) == 108

    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json") as f:
        pts367 = np.array(json.load(f)["vertices"], dtype=np.int64) % 7
    I367 = (pts367 @ np.array([2401, 343, 49, 7, 1], dtype=np.int64)).tolist(); assert len(I367) == 367

    out["g8_constructive_c7"] = {
        "C7_n2": construct_g8_c7_n(2, I10, [11, 12]),
        "C7_n3_orb103": construct_g8_c7_n(3, I33_orb103, [34, 35, 36, 37], label="_orb103"),
        "C7_n3_orb974": construct_g8_c7_n(3, I33_orb974, [34, 35, 36, 37], label="_orb974"),
        "C7_n4": construct_g8_c7_n(4, I108, [109, 112, 115, 118, 121]),
        "C7_n5": construct_g8_c7_n(5, I367, [370, 375, 385, 395, 402]),
    }
    out["g8_constructive_g27"] = {
        "G27_n1": construct_g8_g27(1, list(range(6)), [7, 8, 9]),
        "G27_n2": construct_g8_g27(2, [i * 27 + j for i in range(6) for j in range(6)], [40, 50, 60, 70, 81]),
    }

    # 3. Continuous Soft-Code & Lovasz-Face Ghost G8 Audit (max_{M_n} a_0(x) vartheta^n)!
    print("\n=== 3. CONTINUOUS LOVASZ-FACE SOFT-CODE GHOST G8 AUDIT (max_{M_n} a_0 * th^n) ===", flush=True)
    out["g8_continuous_face"] = {}
    # C_5^1, C_5^2
    A_c5 = build_cyclic_graph(5, [1, 4])
    u1_c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    th_c5 = math.sqrt(5.0)
    for n in [1, 2]:
        _, _, _, _, A_eq, b_eq = build_lovasz_face_general(A_c5, n)
        # Build weight matrices for C_5^n
        N = 5 ** n
        p5 = 5 ** np.arange(n - 1, -1, -1, dtype=np.int64)
        fr = np.array(list(product(range(5), repeat=n)), dtype=np.int64)
        b1 = np.array(list(product([0, 1, 4], repeat=n)), dtype=np.int64)
        bw = np.sum(b1 != 0, axis=1)
        adj_wt = {}
        for k in range(1, n + 1):
            offs = b1[bw == k]
            rs, cs = [], []
            for u in range(N):
                nbs = ((fr[u][None, :] + offs) % 5) @ p5
                rs.extend([u] * len(nbs)); cs.extend(nbs.tolist())
            adj_wt[k] = sp.csr_matrix((np.ones(len(rs)), (rs, cs)), shape=(N, N))
        I_seed = [0, 2] if n == 1 else [a * 5 + ((2 * a) % 5) for a in range(5)]
        c_vec = np.zeros(N); c_vec[I_seed] = -1.0
        r_s = linprog(c_vec, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        res_f = continuous_face_g8_audit(f"C5_n{n}", n, A_eq, b_eq, adj_wt, th_c5, u1_c5, [u1_c5, 0.75], [r_s.x])
        del res_f["x_max_a0"]
        out["g8_continuous_face"][f"C5_n{n}"] = res_f

    # Positive Control G_27^1
    A_g27, _ = build_haemers_g27()
    _, _, _, _, A_eq_g, b_eq_g = build_lovasz_face_general(A_g27, 1)
    c_g = np.zeros(27); c_g[:6] = -1.0
    r_g = linprog(c_g, A_eq=A_eq_g, b_eq=b_eq_g, bounds=(0.0, None), method="highs")
    x_g27_opt = r_g.x.copy()
    res_g = continuous_face_g8_audit("G27_n1", 1, A_eq_g, b_eq_g, {1: sp.csr_matrix(A_g27)}, 9.0, 0.20, [0.20, 0.50], [x_g27_opt])
    del res_g["x_max_a0"]
    out["g8_continuous_face"]["G27_n1"] = res_g

    # C_7^1, C_7^2, C_7^3
    x_c7_opts = {}
    for n, I_seed in [(1, [0, 2, 4]), (2, I10), (3, I33_orb103)]:
        A_eq, b_eq, _ = build_c7_lovasz_face(n)
        adj_wt = build_c7_wt_matrices(n)
        c_v = np.zeros(7 ** n); c_v[I_seed] = -1.0
        r_s = linprog(c_v, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        x_c7_opts[n] = r_s.x.copy()
        res_c = continuous_face_g8_audit(f"C7_n{n}", n, A_eq, b_eq, adj_wt, TH_C7, U1_C7, [U1_C7, 0.65, 0.75], [x_c7_opts[n]])
        del res_c["x_max_a0"]
        out["g8_continuous_face"][f"C7_n{n}"] = res_c

    # 4. Exact Integer Planted Franz-Parisi Overlap Potential V_FP(k) via OR-Tools CP-SAT!
    print("\n=== 4. EXACT INTEGER PLANTED FRANZ-PARISI OVERLAP POTENTIAL V_FP(k) (CP-SAT) ===", flush=True)
    I5 = [a * 5 + ((2 * a) % 5) for a in range(5)]
    clq_c5_2 = build_cube_clique_lists(5, 2)
    clq_c7_2 = build_cube_clique_lists(7, 2)
    clq_c7_3 = build_cube_clique_lists(7, 3)
    # 45 triangles of G_27 cover all 135 edges!
    tris_g27 = []
    for i in range(27):
        for j in range(i + 1, 27):
            if A_g27[i, j]:
                for k in range(j + 1, 27):
                    if A_g27[i, k] and A_g27[j, k]:
                        tris_g27.append([i, j, k])

    out["franz_parisi_exact"] = {
        "C5_n2": exact_fp_cpsat("C5_n2", 25, clq_c5_2, I5, time_limit=10.0),
        "G27_n1": exact_fp_cpsat("G27_n1", 27, tris_g27, list(range(6)), time_limit=10.0),
        "C7_n2": exact_fp_cpsat("C7_n2", 49, clq_c7_2, I10, time_limit=10.0),
        "C7_n3_orb103": exact_fp_cpsat("C7_n3_orb103", 343, clq_c7_3, I33_orb103, time_limit=10.0),
        "C7_n3_orb974": exact_fp_cpsat("C7_n3_orb974", 343, clq_c7_3, I33_orb974, time_limit=10.0),
    }
    out["g27_sq_alpha_cpsat"] = exact_alpha_g27_sq()

    # 5. Multi-Replica Exponential-Clock Caro-Wei Rounding Overlap Distribution P(q)!
    print("\n=== 5. MULTI-REPLICA EXPONENTIAL-CLOCK CARO-WEI ROUNDING OVERLAP P(q) ===", flush=True)
    A_c5_2 = strong_power_adj(A_c5, 2)
    A_c7_1 = build_cyclic_graph(7, [1, 6])
    A_c7_2 = strong_power_adj(A_c7_1, 2)
    A_c7_3 = strong_power_adj(A_c7_1, 3)
    x_c5_2_opt = np.zeros(25); x_c5_2_opt[I5] = 0.2
    out["caro_wei_replica_overlap"] = {
        "C5_n2": multi_replica_caro_wei_overlap("C5_n2", 2, A_c5_2, x_c5_2_opt, I5, R=400),
        "G27_n1": multi_replica_caro_wei_overlap("G27_n1", 1, A_g27, x_g27_opt, list(range(6)), R=400),
        "C7_n2": multi_replica_caro_wei_overlap("C7_n2", 2, A_c7_2, x_c7_opts[2], I10, R=400),
        "C7_n3": multi_replica_caro_wei_overlap("C7_n3", 3, A_c7_3, x_c7_opts[3], I33_orb103, R=400),
    }

    out_path = os.path.join(out_dir, "pillar_33_b2_b3_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
