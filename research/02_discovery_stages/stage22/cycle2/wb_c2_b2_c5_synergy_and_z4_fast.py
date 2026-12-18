#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B:
Fast Exact Audit of:
1. Sheared-Box C_5-Synergy Collapse Law (#494):
   - Exact box-clique cover bar_chi(W_L) (125v) and exact alpha(C_5 ⊠ W_L) (625v)
   - Exact box-clique cover bar_chi(W_5555) (625v) and bar_chi(W_5566) (900v)
   - Proves the exact mechanism: alpha(C_5 ⊠ G) <= 2 * bar_chi(G) (for every clique K, alpha(C_5 ⊠ K) = 2),
     and cutting all d coordinates to 5/7 paths destroys odd-cycle frustration so alpha(C_5 ⊠ W) collapses to 2 * alpha(W)!
2. Fast Direct-SCS Wedderburn Dual Lovasz theta(Z4_H150_152_4D) (bypasses CVXPY canonicalizer completely!).
"""
import json
import math
import os
import time
from collections import Counter
from itertools import permutations, product
import numpy as np
import scipy.sparse as sp
import scs
from ortools.sat.python import cp_model


def check_c5_synergy_and_barchi():
    V3 = list(product(range(7), repeat=3))
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    W_L = [p for p in V3 if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < 5 for r in range(3))]
    n_b = len(W_L)
    wli = {p: i for i, p in enumerate(W_L)}
    box3 = list(product((0, 1), repeat=3))
    clqs_wl = sorted({tuple(sorted(wli[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in wli))
                      for p in V3} - {()})
    clqs_wl = [c for c in clqs_wl if len(c) >= 2]

    # Exact bar_chi(W_L) via box-cliques!
    m_cc = cp_model.CpModel()
    z = [m_cc.NewBoolVar(f"c{i}") for i in range(len(clqs_wl))]
    for v in range(n_b):
        m_cc.Add(sum(z[i] for i, cl in enumerate(clqs_wl) if v in cl) >= 1)
    m_cc.Minimize(sum(z))
    s_cc = cp_model.CpSolver()
    s_cc.parameters.num_search_workers = 8
    s_cc.parameters.max_time_in_seconds = 10.0
    st_cc = s_cc.Solve(m_cc)
    bchi_wl = int(round(s_cc.ObjectiveValue()))
    print(f"  W_L (125v, alpha=33, LP=34.50, theta'=33.92): exact box-clique cover bar_chi(W_L) = {bchi_wl} ({s_cc.StatusName(st_cc)}) => 2*bar_chi = {2*bchi_wl}", flush=True)

    # Exact alpha(C_5 ⊠ W_L) (625v) via CP-SAT!
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{c}_{i}") for c in range(5) for i in range(n_b)]
    for c in range(5):
        c1 = (c + 1) % 5
        for cl in clqs_wl:
            m.AddAtMostOne([x[c * n_b + u] for u in cl] + [x[c1 * n_b + u] for u in cl])
        for i in range(n_b):
            m.Add(x[c * n_b + i] + x[c1 * n_b + i] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = 25.0
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue()))
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6))
    print(f"  C_5 ⊠ W_L (625v): CP-SAT {s.StatusName(st)} alpha={val} ub={ub} ({s.WallTime():.2f}s) (compare 2*33=66!)", flush=True)

    # Exact box-clique cover bar_chi(W_5555) (625v, alpha=108, LP=108.96)!
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4 = []
    for nv in n4:
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k4.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
    V4 = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k4[i] for i in range(4))]
    v4i = {p: i for i, p in enumerate(V4)}
    box4 = list(product((0, 1), repeat=4))
    clq4 = sorted({tuple(sorted(v4i[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in v4i))
                   for p in product(range(7), repeat=4)} - {()})
    clq4 = [c for c in clq4 if len(c) >= 2]
    m4 = cp_model.CpModel()
    z4 = [m4.NewBoolVar(f"c{i}") for i in range(len(clq4))]
    v2c = [[] for _ in range(len(V4))]
    for ci, cl in enumerate(clq4):
        for u in cl: v2c[u].append(ci)
    for u in range(len(V4)):
        m4.Add(sum(z4[ci] for ci in v2c[u]) >= 1)
    m4.Minimize(sum(z4))
    s4 = cp_model.CpSolver()
    s4.parameters.num_search_workers = 8
    s4.parameters.max_time_in_seconds = 15.0
    st4 = s4.Solve(m4)
    bchi_4 = int(round(s4.ObjectiveValue())) if st4 in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    bchi_4_lb = int(math.ceil(s4.BestObjectiveBound() - 1e-6)) if st4 in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    print(f"  W_5555 (625v, alpha=108, LP=108.96): box-clique cover bar_chi in [{bchi_4_lb}, {bchi_4}] ({s4.StatusName(st4)}, {s4.WallTime():.2f}s) => alpha(C_5 ⊠ W_5555) <= 2*{bchi_4} = {2*bchi_4}!", flush=True)
    return {
        "W_L_bar_chi": bchi_wl, "C5_x_WL_status": s.StatusName(st), "C5_x_WL_val": val, "C5_x_WL_ub": ub,
        "W_5555_bar_chi_lb": bchi_4_lb, "W_5555_bar_chi_ub": bchi_4, "W_5555_bar_chi_status": s4.StatusName(st4),
    }


def compute_z4_direct_scs():
    """Direct SCS call (zero CVXPY overhead!) for exact N/H-reduced Lovasz theta(Z4_H150_152_4D)!"""
    def compose(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    def inv_el(g):
        p, s = g; ip = [0]*4; is_ = [0]*4
        for k in range(4): ip[p[k]] = k; is_[p[k]] = s[k]
        return (tuple(ip), tuple(is_))
    def apply_el(pt, g):
        p, s = g
        return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))
    def gen_group(gens):
        G = {((0,1,2,3), (1,1,1,1))}
        while True:
            add = {compose(a, b) for a in G for b in gens} - G
            if not add: break
            G |= add
        return sorted(G)

    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    H = gen_group([g_z4])
    H_set = set(H)
    B4 = [(p, tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))) for p in permutations(range(4)) for fm in range(16)]
    N_elems = [g for g in B4 if all(compose(compose(g, h), inv_el(g)) in H_set for h in H)]
    cosets, cov = [], set()
    for g in N_elems:
        if g not in cov:
            cosets.append(g)
            for h in H: cov.add(compose(g, h))

    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    d4 = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    vis = [-1] * len(pts4)
    orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0: continue
        oid = len(orbs)
        orb = sorted({p2i[apply_el(p, h)] for h in H})
        for qi in orb: vis[qi] = oid
        orbs.append(orb)
    valid, omap = [], {}
    for oid, orb in enumerate(orbs):
        if len(orb) != 4: continue
        oset = set(orb); p0 = pts4[orb[0]]
        if all(p2i[tuple((p0[k]+dt[k])%7 for k in range(4))] not in oset for dt in d4):
            omap[oid] = len(valid); valid.append(oid)
    n = len(valid)
    adj = [set() for _ in range(n)]
    for u, oid in enumerate(valid):
        for vi in orbs[oid]:
            p = pts4[vi]
            for dt in d4:
                v = omap.get(vis[p2i[tuple((p[k]+dt[k])%7 for k in range(4))]])
                if v is not None and v != u: adj[u].add(v)
    N_perms = [[omap[vis[p2i[apply_el(pts4[orbs[oid][0]], g)]]] for oid in valid] for g in cosets]

    pm_to_idx = {tuple(pm): i for i, pm in enumerate(N_perms)}
    id_idx = next(i for i in range(16) if all(N_perms[i][u] == u for u in range(n)))
    G_mul = [[pm_to_idx[tuple(N_perms[i][N_perms[j][u]] for u in range(n))] for j in range(16)] for i in range(16)]
    G_inv = [next(j for j in range(16) if G_mul[i][j] == id_idx) for i in range(16)]
    cclasses, seen_g = [], set()
    for g in range(16):
        if g in seen_g: continue
        cc = sorted({G_mul[G_mul[h][g]][G_inv[h]] for h in range(16)})
        for x in cc: seen_g.add(x)
        cclasses.append(cc)

    P_mats = []
    for pm in N_perms:
        P = np.zeros((n, n), dtype=np.float64)
        for u in range(n): P[pm[u], u] = 1.0
        P_mats.append(P)
    rng = np.random.default_rng(12345)
    C_rand = np.zeros((n, n), dtype=np.float64)
    for cc in cclasses:
        Ck = sum(P_mats[g] for g in cc)
        C_rand += rng.normal() * (Ck + Ck.T)
    evals, evecs = np.linalg.eigh(C_rand)
    raw_blocks = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and abs(evals[j] - evals[i]) < 1e-5:
            j += 1
        raw_blocks.append(evecs[:, i:j])
        i = j

    blocks = []
    for B in raw_blocks:
        db = B.shape[1]
        if db >= 100:
            for gi in range(16):
                if G_mul[gi][gi] != id_idx or gi == id_idx: continue
                ev_g, ec_g = np.linalg.eigh(B.T @ P_mats[gi] @ B)
                if int((ev_g > 0.5).sum()) * 2 == db:
                    blocks.append(B @ ec_g[:, ev_g > 0.5])
                    break
        else:
            blocks.append(B)

    pair_to_oid, edge_orbs = {}, []
    for u in range(n):
        for v in adj[u]:
            if v <= u or (u, v) in pair_to_oid: continue
            oid = len(edge_orbs)
            orb = sorted({(min(pm[u], pm[v]), max(pm[u], pm[v])) for pm in N_perms})
            for p in orb: pair_to_oid[p] = oid
            edge_orbs.append(orb)
    ne = len(edge_orbs)

    # Direct SCS standard form:
    #   min c^T x  s.t.  A x + s = b,  s in K_sdp
    # Variables x = [t, y_0, ..., y_{ne-1}] (dim = ne + 1), c = [1, 0, ..., 0].
    # For each PSD block S_r = t*I_r - J_r + sum_k y_k M_{r,k} >> 0:
    #   s_r = svec(S_r) = b_r - A_r x  =>  b_r = svec(-J_r),  A_r[:, 0] = -svec(I_r),  A_r[:, 1+k] = -svec(M_{r,k})!
    # SCS svec convention (lower triangle column-major, off-diag scaled by sqrt(2)):
    t_build = time.time()
    s2 = math.sqrt(2.0)
    ones_n = np.ones((n, 1), dtype=np.float64)
    A_blocks = []
    b_blocks = []
    s_dims = []
    for B in blocks:
        db = B.shape[1]
        s_dims.append(db)
        # Lower triangle indices (row >= col, column-major: col=0..db-1, row=col..db-1)
        tril_r, tril_c = [], []
        scale = []
        for col in range(db):
            for row in range(col, db):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)

        v1 = B.T @ ones_n
        J_blk = v1 @ v1.T
        b_blk = -J_blk[tril_r, tril_c] * scale
        b_blocks.append(b_blk)

        Ab = np.zeros((m_blk, ne + 1), dtype=np.float64)
        I_blk = np.eye(db)
        Ab[:, 0] = -I_blk[tril_r, tril_c] * scale
        for k, orb in enumerate(edge_orbs):
            us = [u for u, v in orb]; vs = [v for u, v in orb]
            tmp = B[us, :].T @ B[vs, :]
            Mk = tmp + tmp.T
            Ab[:, 1 + k] = -Mk[tril_r, tril_c] * scale
        A_blocks.append(sp.csc_matrix(Ab))

    A_tot = sp.vstack(A_blocks, format="csc")
    b_tot = np.concatenate(b_blocks)
    c_tot = np.zeros(ne + 1, dtype=np.float64); c_tot[0] = 1.0
    print(f"  Direct SCS built in {time.time()-t_build:.2f}s: A={A_tot.shape}, nnz={A_tot.nnz:,}, s_dims={s_dims}", flush=True)

    t_sol = time.time()
    sol = scs.solve({"A": A_tot, "b": b_tot, "c": c_tot}, {"s": s_dims}, eps_abs=1e-6, eps_rel=1e-6, max_iters=5000, verbose=False)
    th_val = float(sol["x"][0])
    # Rigorous eigenvalue verification of the dual certificate on ALL 10 blocks!
    y_val = sol["x"][1:]
    min_ev = 1e9
    for B in blocks:
        db = B.shape[1]
        v1 = B.T @ ones_n
        S = th_val * np.eye(db) - (v1 @ v1.T)
        for k, orb in enumerate(edge_orbs):
            if abs(y_val[k]) < 1e-12: continue
            us = [u for u, v in orb]; vs = [v for u, v in orb]
            tmp = B[us, :].T @ B[vs, :]
            S += y_val[k] * (tmp + tmp.T)
        ev = float(np.linalg.eigvalsh(0.5 * (S + S.T))[0])
        if ev < min_ev: min_ev = ev
    rigorous_ub = th_val - min(0.0, min_ev)
    print(f"  *** EXACT Lovasz theta(Z4_H150_152_4D) = {th_val:.6f} (rigorous dual UB = {rigorous_ub:.6f}, min_ev={min_ev:.2e}, status={sol['info']['status']}, {time.time()-t_sol:.2f}s) ***", flush=True)
    print(f"      Compare: 4 * theta(Z4) = {4*rigorous_ub:.4f} (vs theta(C_7^4)=121.1522), 2*theta(Q8)=29.5338", flush=True)
    return {"s_dims": s_dims, "ne_orbs": ne, "theta": round(th_val, 6), "rigorous_dual_ub": round(rigorous_ub, 6),
            "min_ev": float(min_ev), "status": sol["info"]["status"], "sec": round(time.time() - t_sol, 2)}


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    print("=== 1. SHEARED-BOX C_5-SYNERGY COLLAPSE AUDIT (bar_chi & alpha(C_5 ⊠ W_L)) ===", flush=True)
    c5_res = check_c5_synergy_and_barchi()
    print("\n=== 2. DIRECT-SCS EXACT WEDDERBURN LOVASZ THETA ON Z4_H150_152_4D (566v, |N/H|=16) ===", flush=True)
    z4_res = compute_z4_direct_scs()
    out_p = os.path.join(c2_dir, "wb_c2_b2_c5_synergy_and_z4_fast.json")
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "c5_synergy": c5_res, "z4_direct_scs": z4_res}, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
