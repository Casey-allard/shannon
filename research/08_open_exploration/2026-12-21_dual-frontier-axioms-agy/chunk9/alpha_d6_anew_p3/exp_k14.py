#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast experiment:
1. Benchmark build timings & optimize build_all_3pt_cut_families (drop duplicate k8_off_ly).
2. Check conditioned P_2(C_7^2) 2-layer slab maps e_2d^(a) (a in {0,1,2,3}) on ALL 6 witnesses!
3. Run active-set 3-point cutting-plane loop on k=13 (pure, w3w5) and k=14 (pure)!
4. Check if Clarabel hits clean `Solved` on k=13 with symmetric Ruiz-10 scaling!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p3_phys_tools as pt
import p3_solver as ps


def build_fast_fams(data, lin, phys):
    """Same exact families as pt.build_all_3pt_cut_families, minus duplicate k8_off_ly
    and minus slow k8_2clq_lo (we keep a separate targeted builder for k8_2clq_lo if needed).
    """
    q = data["q"]
    N = data["N"]
    sigma = float(data["sigma"])
    inv_c = float(N) / sigma
    n_vars = data["n_vars"]
    V = data["info"]["V"]
    orb2_list = data["info"]["orb2_list"]
    orb2_reps = data["info"]["orb2_reps"]
    v_to_idx = data["info"]["v_to_idx"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    S_map = phys["S_map"]
    s_const = phys["s_const"]
    orb3_o2 = phys["orb3_o2"]
    orb3_kind = phys["orb3_kind"]
    get_o2 = phys["get_o2"]
    canon_triple = phys["canon_triple"]
    orb3_id = phys["orb3_id"]
    n_orb3 = phys["n_orb3"]

    def make_fam():
        return ([], [], [])

    def add_row(fam, row, rhs, tag):
        fam[0].append(row)
        fam[1].append(float(rhs))
        fam[2].append(tag)

    o3_cache_u = {}
    for o in orb2_list:
        u = orb2_reps[o]
        arr = np.empty(N, dtype=np.int32)
        for iv, v in enumerate(V):
            arr[iv] = orb3_id[canon_triple(u, v)]
        o3_cache_u[u] = arr

    ct_cache = {}
    def get_o3_fast(a, b):
        if a in o3_cache_u:
            return int(o3_cache_u[a][v_to_idx[b]])
        if b in o3_cache_u:
            return int(o3_cache_u[b][v_to_idx[a]])
        key = (a, b) if a <= b else (b, a)
        v = ct_cache.get(key)
        if v is None:
            v = int(orb3_id[canon_triple(a, b)])
            ct_cache[key] = v
        return v

    f_s_ge_0 = make_fam()
    f_s_le_p = make_fam()
    f_rlt_11x = make_fam()
    f_rlt_111 = make_fam()
    f_edge_eq = make_fam()

    for oi in range(n_orb3):
        kind = orb3_kind[oi]
        sr = S_map[oi]
        sc = s_const[oi]
        o0u, o0v, ouv = orb3_o2[oi]
        if kind == "edge":
            add_row(f_edge_eq, sr, -sc, f"edge_le0_{oi}")
            add_row(f_edge_eq, -sr, sc, f"edge_ge0_{oi}")
        elif kind == "indep":
            add_row(f_s_ge_0, -sr, sc, f"s_ge_0_{oi}")
            for od in sorted({o0u, o0v, ouv}):
                add_row(f_s_le_p, sr - P_inv[od], p_inv_const[od] - sc, f"s_le_p_{oi}_{od}")
            for ia, ib in sorted({(min(a, b), max(a, b)) for a, b in ((o0u, o0v), (o0u, ouv), (o0v, ouv))}):
                add_row(f_rlt_11x, P_inv[ia] + P_inv[ib] - sr, 1.0 - p_inv_const[ia] - p_inv_const[ib] + sc, f"rlt11x_{oi}_{ia}_{ib}")
            add_row(f_rlt_111, sr - P_inv[o0u] - P_inv[o0v] - P_inv[ouv],
                    (inv_c - 3.0) + p_inv_const[o0u] + p_inv_const[o0v] + p_inv_const[ouv] - sc, f"rlt111_{oi}")

    import itertools
    cube = list(itertools.product((0, 1), repeat=3))
    zero_v = (0, 0, 0)

    def is_adj_or_eq(a, b):
        return max(min((x - y) % q, (y - x) % q) for x, y in zip(a, b)) <= 1

    f_k8_u_C = make_fam()
    f_k8_1m_u_C = make_fam()
    seen_u_C = set()
    seen_1m_u_C = set()
    for o in orb2_list:
        u = orb2_reps[o]
        if u == zero_v or is_adj_or_eq(zero_v, u):
            continue
        ou = get_o2(u)
        cu = o3_cache_u[u]
        for w in V:
            C = [((w[0] + s[0]) % q, (w[1] + s[1]) % q, (w[2] + s[2]) % q) for s in cube]
            if zero_v in C or u in C:
                continue
            o3s = tuple(sorted(int(cu[v_to_idx[v]]) for v in C))
            if all(orb3_kind[oi] == "edge" for oi in o3s):
                continue
            key_u = (ou, o3s)
            if key_u not in seen_u_C:
                seen_u_C.add(key_u)
                row = -P_inv[ou].copy()
                rhs = p_inv_const[ou]
                for oi in o3s:
                    if orb3_kind[oi] == "indep":
                        row += S_map[oi]
                        rhs -= s_const[oi]
                add_row(f_k8_u_C, row, rhs, f"k8_uC_{ou}")

            p_v_orbs = tuple(sorted(get_o2(v) for v in C))
            key_1m = (ou, o3s, p_v_orbs)
            if key_1m not in seen_1m_u_C:
                seen_1m_u_C.add(key_1m)
                row = P_inv[ou].copy()
                rhs = 1.0 - p_inv_const[ou]
                for ov in p_v_orbs:
                    row += P_inv[ov]
                    rhs -= p_inv_const[ov]
                for oi in o3s:
                    if orb3_kind[oi] != "edge":
                        row -= S_map[oi]
                        rhs += s_const[oi]
                add_row(f_k8_1m_u_C, row, rhs, f"k8_1muC_{ou}")

    f_slab_10 = make_fam()
    f_slab_u_10 = make_fam()
    seen_su = set()
    for a in (0, 1, 2, 3):
        Sa = [v for v in V if v[0] in (a, (a + 1) % q)]
        row2 = np.zeros(n_vars, dtype=np.float64)
        rhs2 = 10.0
        for v in Sa:
            ov = get_o2(v)
            row2 += P_inv[ov]
            rhs2 -= p_inv_const[ov]
        add_row(f_slab_10, row2, rhs2, f"slab10_a{a}")
        for o in orb2_list:
            u = orb2_reps[o]
            if u == zero_v or is_adj_or_eq(zero_v, u):
                continue
            ou = get_o2(u)
            cu = o3_cache_u[u]
            for ax in (0, 1, 2):
                Sax = [v for v in V if v[ax] in (a, (a + 1) % q)]
                o3ax = tuple(sorted(int(cu[v_to_idx[v]]) for v in Sax))
                key = (ou, o3ax)
                if key in seen_su:
                    continue
                seen_su.add(key)
                row3 = -10.0 * P_inv[ou].copy()
                rhs3 = 10.0 * p_inv_const[ou]
                for oi in o3ax:
                    if orb3_kind[oi] != "edge":
                        row3 += S_map[oi]
                        rhs3 -= s_const[oi]
                add_row(f_slab_u_10, row3, rhs3, f"slabu10_a{a}_ax{ax}_u{ou}")

    f_cond_1d_A1 = make_fam()
    seen_1d = set()
    for y in range(4):
        for z in range(y, 4):
            if y == 0 and z == 0:
                continue
            s0_p = tuple(sorted(get_o2((t, y, z)) for t in range(q)))
            s2_o = tuple(sorted(get_o3_fast((t, y, z), ((t + 2) % q, y, z)) for t in range(q)))
            s3_o = tuple(sorted(get_o3_fast((t, y, z), ((t + 3) % q, y, z)) for t in range(q)))
            key = (s0_p, s2_o, s3_o)
            if key in seen_1d:
                continue
            seen_1d.add(key)
            r0 = np.zeros(n_vars); c0 = 0.0
            for ov in s0_p: r0 += P_inv[ov]; c0 += p_inv_const[ov]
            r2 = np.zeros(n_vars); c2 = 0.0
            for oi in s2_o:
                if orb3_kind[oi] != "edge": r2 += S_map[oi]; c2 += s_const[oi]
            r3 = np.zeros(n_vars); c3 = 0.0
            for oi in s3_o:
                if orb3_kind[oi] != "edge": r3 += S_map[oi]; c3 += s_const[oi]
            add_row(f_cond_1d_A1, -(r0 - 2.0 * r2 + r3), c0 - 2.0 * c2 + c3, f"c1d_0_{y}_{z}")
            add_row(f_cond_1d_A1, -(2.0 * r0 - r2 - 4.0 * r3), 2.0 * c0 - c2 - 4.0 * c3, f"c1d_1_{y}_{z}")
            add_row(f_cond_1d_A1, (2.0 * r0 - r2 - r3), 3.0 - (2.0 * c0 - c2 - c3), f"c1d_2_{y}_{z}")
            add_row(f_cond_1d_A1, (r0 - r2 - r3), 1.0 - (c0 - c2 - c3), f"c1d_3_{y}_{z}")

    out = {}
    for name, (rs, bs, ts_) in {
        "edge_eq": f_edge_eq, "s_ge_0": f_s_ge_0, "s_le_p": f_s_le_p,
        "rlt_11x": f_rlt_11x, "rlt_111": f_rlt_111, "k8_u_C": f_k8_u_C,
        "k8_1m_u_C": f_k8_1m_u_C, "slab_10": f_slab_10, "slab_u_10": f_slab_u_10,
        "cond_1d_A1": f_cond_1d_A1,
    }.items():
        out[name] = (np.asarray(rs, dtype=np.float64), np.asarray(bs, dtype=np.float64), ts_) if rs else (np.zeros((0, n_vars)), np.zeros(0), [])
    return out


def build_ctx_fast(k: int, V7: np.ndarray) -> dict:
    from scipy import sparse
    import clarabel
    t0 = time.perf_counter()
    rho = float(k) ** (1.0 / 3.0)
    data = ps.ts.build_terwilliger_sdp_data(7, 3, rho, eff_only=False, use_clique_localizer=True)
    t1 = time.perf_counter()
    lin = ps.ts._build_objectives_and_linear_constraints(data)
    phys = pt.build_phys_3pt_info(data)
    t2 = time.perf_counter()
    fams = build_fast_fams(data, lin, phys)
    t3 = time.perf_counter()
    n_vars = data["n_vars"]
    M_n, c_n = ps.p3.build_p_to_n3d_map(data)
    eq_rows = [lin["phi_c"], lin["ee_c"]]
    eq_rhs = [1.0 - float(lin["phi_const"]), -float(lin["ee_const"])]
    ub_parts = [sparse.csc_matrix(lin["A_ub_2pt"])]
    bub_parts = [lin["b_ub_2pt"].astype(float).copy()]
    p_var_idx = data["p_var_idx"]
    p_nn = np.zeros((len(p_var_idx), n_vars), dtype=float)
    for r_i, vid in enumerate(sorted(p_var_idx.values())):
        p_nn[r_i, vid] = -1.0
    ub_parts.append(sparse.csc_matrix(p_nn))
    bub_parts.append(np.zeros(len(p_var_idx), dtype=float))
    r0 = np.zeros(17); r0[0] = 1.0 / 343.0
    r2 = np.zeros(17); r2[1] = 1.0 / (6.0 * 343.0)
    r3 = np.zeros(17); r3[2] = 1.0 / (6.0 * 343.0)
    A1_n = np.array([-(r0 - 2*r2 + r3), -(2*r0 - r2 - 4*r3), (2*r0 - r2 - r3), (r0 - r2 - r3)], dtype=float)
    b1_n = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0], dtype=float)
    ub_parts.append(sparse.csc_matrix(A1_n @ M_n))
    bub_parts.append(b1_n - (A1_n @ c_n))
    A_ub_base = sparse.vstack(ub_parts, format="csc")
    b_ub_base = np.concatenate(bub_parts)
    E2, c2 = ps.p3.build_p_to_e2d_map(data)
    K = V7.shape[0]
    A_eq = sparse.vstack([
        sparse.hstack([sparse.csc_matrix(np.array(eq_rows)), sparse.csc_matrix((len(eq_rows), K))]),
        sparse.hstack([sparse.csc_matrix(E2), sparse.csc_matrix(-V7.T)]),
        sparse.hstack([sparse.csc_matrix((1, n_vars)), sparse.csc_matrix(np.ones((1, K)))]),
    ], format="csc")
    b_eq = np.concatenate([np.array(eq_rhs), -c2, [1.0]])
    m_eq = len(b_eq)
    A_lam = sparse.hstack([sparse.csc_matrix((K, n_vars)), -sparse.eye(K, format="csc")], format="csc")
    psd_A_parts, psd_b_parts, psd_cones, blk_sizes = [], [], [], []
    for bd in data["blocks"]:
        mb = bd["size"]
        ns = mb * (mb + 1) // 2
        perm, sc = ps.pp.triu_row_to_clarabel_svec(mb)
        Dsc = sparse.diags(sc, format="csc")
        pad = sparse.csc_matrix((ns, K))
        for mat_a, vec_c in (
            (bd["A_m0"], bd["c_m0"]),
            (bd["A_x"] - bd["A_ly"], bd["cx_vec"] - bd["c_ly"]),
            (bd["A_x"] - bd["A_m0"], bd["cx_vec"] - bd["c_m0"]),
            (bd["A_ly"], bd["c_ly"]),
        ):
            psd_A_parts.append(sparse.hstack([(-Dsc @ mat_a.tocsr()[perm, :]).tocsc(), pad], format="csc"))
            psd_b_parts.append(sc * np.asarray(vec_c, dtype=float)[perm])
            psd_cones.append(clarabel.PSDTriangleConeT(mb))
            blk_sizes.append(mb)
    t4 = time.perf_counter()
    print(f"  [build k={k:2d}] sdp={t1-t0:.1f}s phys={t2-t1:.1f}s fams={t3-t2:.1f}s mat={t4-t3:.1f}s", flush=True)
    return {
        "k": k, "data": data, "lin": lin, "phys": phys, "fams": fams,
        "n_vars": n_vars, "K": K, "M_n": M_n, "c_n": c_n,
        "A_eq": A_eq, "b_eq": b_eq, "m_eq": m_eq,
        "A_ub_base": A_ub_base, "b_ub_base": b_ub_base, "A_lam": A_lam,
        "psd_A_parts": psd_A_parts, "psd_b_parts": psd_b_parts,
        "psd_cones": psd_cones, "blk_sizes": blk_sizes,
    }


def main():
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    fams_use = ["s_ge_0", "s_le_p", "k8_u_C", "slab_u_10", "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1"]

    print(f"=== TEST 1: Clean Solved k=13 (pure, w3w5) with Symmetric Ruiz-10 (cost_scale=True, tol=1e-8) ===")
    ctx13 = build_ctx_fast(13, V7)
    for lbl, av in (("pure", a_p), ("w3w5", a_w)):
        r, _ = ps.solve_once(ctx13, av, ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-8, max_iter=300)
        print(f"  k=13 [{lbl:4s}] base: st={r['status']:14s} it={r['iters']:3d} pv={r['primal_val']:+.6f} dv={r['dual_UB_proj']:+.6f} "
              f"err={r['err_bnd']:.2e} RIG={r['RIG_UB']:+.6f} minZ={r['min_eig_raw']:+.2e} miny={r['min_y_raw']:+.2e} ({r['solve_s']:.1f}s)", flush=True)

    print(f"\n=== TEST 2: Active-Set 3pt Cutting Planes on k=14 [pure] (tau={tau:+.6f}) ===")
    ctx14 = build_ctx_fast(14, V7)
    out14 = ps.solve_active_set(ctx14, "pure", a_p, fams_use, max_rounds=6, eps_add=1e-4, max_add_per_round=400, ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-8)
    print("  added_by_family:", out14["added_by_family"], flush=True)

    print(f"\n=== TEST 3: Active-Set 3pt Cutting Planes on k=31 [pure] ===")
    ctx31 = build_ctx_fast(31, V7)
    out31 = ps.solve_active_set(ctx31, "pure", a_p, fams_use, max_rounds=4, eps_add=1e-4, max_add_per_round=400, ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-8)
    print("  added_by_family:", out31["added_by_family"], flush=True)


if __name__ == "__main__":
    main()
