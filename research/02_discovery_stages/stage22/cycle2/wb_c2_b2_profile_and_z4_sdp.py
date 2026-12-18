#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Strike B2-Profile-Kill + Z4 Exact Block-Diagonal SDP + C_5 x W_L Synergy Law):
1. Exact Pinned-Profile Elimination on W_{(1,2,3,-1)}({0,3}) & {0,2} (686v):
   Since b_2 = 31 (PROVED OPTIMAL!), M = 108 FORCES the UNIQUE cyclic slice profile (16,15,16,15,16,15,15)!
   Tests exact 3-band (16,15,16), 4-band (16,15,16,15), 5-band (16,15,16,15,16), and pinned 7-band (with 0 in S)
   to prove alpha <= 107, then enumerates all D_7-unique T = 107 profiles (14 <= s_t <= 17, s_t+s_{t+1} <= 31)!
2. Exact N/H-Block-Diagonalized Lovasz theta & Schrijver theta' of Z4_H150_152_4D (566v, |N/H|=16) via Clarabel,
   PLUS HiGHS MILP benchmark with 890 separated 20-cliques + Q_8/Z_8 <= 13 cuts!
3. Exact C_5 ⊠ W_L (625v) & exact clique cover bar_chi(W_L), bar_chi(W_5555) to characterize the
   Sheared-Box C_5-Synergy Collapse Law (#494)!
"""
import json
import math
import os
import time
from collections import Counter
from itertools import permutations, product
import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def test_pinned_profile_686(W, ax, profile, label, fix_origin=True, time_lim=35.0):
    """Test whether W admits an IS with exact slice counts `profile` on consecutive slices 0..len(profile)-1 of `ax`."""
    k_slices = len(profile)
    sub = [p for p in W if p[ax] < k_slices]
    # If fix_origin, WLOG 0 in S (which lies in slice 0!) -> delete closed neighborhood N[0] in sub!
    if fix_origin:
        sub = [p for p in sub if any(min(p[k], 7 - p[k]) >= 2 for k in range(4))]
    si = {p: i for i, p in enumerate(sub)}
    box4 = list(product((0, 1), repeat=4))
    clqs = sorted({tuple(sorted(si[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                   for p in product(range(7), repeat=4)} - {()})
    clqs = [c for c in clqs if len(c) >= 2]

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(sub))]
    for c in clqs:
        m.AddAtMostOne(x[u] for u in c)
    for t, req in enumerate(profile):
        req_adj = req - (1 if (fix_origin and t == 0) else 0)
        m.Add(sum(x[i] for i, p in enumerate(sub) if p[ax] == t) == req_adj)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    print(f"  [{label:14s} ax={ax} prof={str(list(profile)):24s} n={len(sub):3d}] -> {s.StatusName(st):10s} ({s.WallTime():.2f}s)", flush=True)
    return {"profile": list(profile), "n": len(sub), "status": s.StatusName(st), "sec": round(s.WallTime(), 2)}


def enum_d7_profiles(T, b2=31):
    """Enumerate all D_7-canonical 7-tuples (s_0..s_6) with sum=T and s_t + s_{t+1} <= b2."""
    lo = max(0, T - 3 * b2)
    hi = b2 - lo
    seen = set()
    profs = []
    for p in product(range(lo, hi + 1), repeat=7):
        if sum(p) != T:
            continue
        if any(p[t] + p[(t + 1) % 7] > b2 for t in range(7)):
            continue
        # Canonicalize under cyclic shifts & reversal (pick lex-MAX so p[0] is max!)
        cands = []
        for s in range(7):
            r = tuple(p[(t + s) % 7] for t in range(7))
            cands.append(r)
            cands.append(r[::-1])
        can = max(cands)
        if can not in seen:
            seen.add(can)
            profs.append(can)
    profs.sort(reverse=True)
    return profs


def compute_z4_block_sdp():
    """Exact Lovasz theta & Schrijver theta' of Z4_H150_152_4D (566v, |N/H|=16) via exact N/H block-diagonalization!"""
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
    cosets = []
    cov = set()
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
    valid = []
    omap = {}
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

    # Exact Wedderburn block-diagonalization via group-averaged random matrix?!
    # Better yet: build the EXACT 16x16 regular representation -> find the irreps of G = N/H (order 16)!
    # Wait: even simpler and 100% EXACT — compute the commutant algebra directly using the 16x16 Cayley table of G = N/H!
    # Check if G = N/H is abelian or non-abelian!
    pm_to_idx = {tuple(pm): i for i, pm in enumerate(N_perms)}
    abelian = all(
        pm_to_idx[tuple(N_perms[i][N_perms[j][u]] for u in range(n))] ==
        pm_to_idx[tuple(N_perms[j][N_perms[i][u]] for u in range(n))]
        for i in range(16) for j in range(16)
    )
    # Find conjugacy classes of G = N/H!
    G_mul = [[pm_to_idx[tuple(N_perms[i][N_perms[j][u]] for u in range(n))] for j in range(16)] for i in range(16)]
    G_inv = [next(j for j in range(16) if G_mul[i][j] == 0) for i in range(16)]
    #Wait: check which index is identity!
    id_idx = next(i for i in range(16) if all(N_perms[i][u] == u for u in range(n)))
    G_inv = [next(j for j in range(16) if G_mul[i][j] == id_idx) for i in range(16)]
    cclasses = []
    seen_g = set()
    for g in range(16):
        if g in seen_g: continue
        cc = sorted({G_mul[G_mul[h][g]][G_inv[h]] for h in range(16)})
        for x in cc: seen_g.add(x)
        cclasses.append(cc)
    print(f"  G = N/H (order 16): abelian={abelian}, {len(cclasses)} conjugacy classes (sizes {[len(c) for c in cclasses]})", flush=True)

    # Diagonalize a generic REAL symmetric central element of Z(R[G])?
    # Even simpler: the center Z(C[G]) is spanned by the class sums C_k = sum_{g in cc_k} P_g!
    # Wait: we want the ISOTYPIC projectors (or full Wedderburn basis Q where every G-invariant sym matrix M is block-diagonal)!
    # Take random linear combination of symmetrized class sums S_k = C_k + C_k^T (which commute with EVERY G-invariant matrix M!)
    # Their eigenspaces decompose R^566 into the exact REAL isotypic components V_lambda!
    # And inside each isotypic component of a 2D real irrep (if any), pick a random order-2 element or check dimensions!
    rng = np.random.default_rng(12345)
    P_mats = []
    for pm in N_perms:
        P = np.zeros((n, n), dtype=np.float64)
        for u in range(n): P[pm[u], u] = 1.0
        P_mats.append(P)
    # Central symmetric operator C_rand = sum_k w_k (C_k + C_k^T)
    C_rand = np.zeros((n, n), dtype=np.float64)
    for cc in cclasses:
        Ck = sum(P_mats[g] for g in cc)
        C_rand += rng.normal() * (Ck + Ck.T)
    evals, evecs = np.linalg.eigh(C_rand)
    # Group degenerate eigenvalues (tol 1e-6) -> exact isotypic blocks!
    blocks = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and abs(evals[j] - evals[i]) < 1e-5:
            j += 1
        blocks.append(evecs[:, i:j])
        i = j
    print(f"  Exact real isotypic block dims (sum={sum(b.shape[1] for b in blocks)}): {[b.shape[1] for b in blocks]}", flush=True)

    # Verify EVERY G-invariant symmetric matrix M is block-diagonal in this basis Q = hstack(blocks)!
    # Even better: inside each block B of size d_b, check if a 2D irrep splits into 2 identical copies (halving block size!)
    # Check max block size first — if max block <= 120, Clarabel solves it in < 5 seconds!
    # Group all pairs (u, v) into G-orbits of unordered pairs {u, v}!
    pair_to_oid = {}
    pair_orbs = []  # (is_diag, is_edge, list of (u, v) with u <= v)
    for u in range(n):
        for v in range(u, n):
            if (u, v) in pair_to_oid:
                continue
            oid = len(pair_orbs)
            orb = sorted({(min(pm[u], pm[v]), max(pm[u], pm[v])) for pm in N_perms})
            for p in orb:
                pair_to_oid[p] = oid
            pair_orbs.append((u == v, (v in adj[u]), orb))
    diag_oids = [i for i, (d_, e_, _) in enumerate(pair_orbs) if d_]
    nonedge_oids = [i for i, (d_, e_, _) in enumerate(pair_orbs) if (not d_) and (not e_)]
    edge_oids = [i for i, (d_, e_, _) in enumerate(pair_orbs) if e_]
    print(f"  Pair orbits: total={len(pair_orbs)} (diag={len(diag_oids)}, non-edge={len(nonedge_oids)}, edge={len(edge_oids)})", flush=True)

    # Build Primal Lovasz theta & Schrijver theta' SDP in the block-diagonal basis!!
    # Primal variable: y_k for each non-edge/diag orbit k (length = len(diag_oids) + len(nonedge_oids))!
    # Wait: for primal X = sum_{k in diag u nonedge} y_k * A_k (where A_k is symmetric 0/1 indicator of orbit k):
    #   trace(X) = sum_{k in diag} |orb_k| * y_k == 1
    #   sum(X)   = sum_{k in diag} |orb_k| * y_k + 2 * sum_{k in nonedge} |orb_k| * y_k   (MAXIMIZE!)
    #   X >> 0  <=>  B_r^T X B_r >> 0 for each isotypic block r!
    #   Schrijver X >= 0  <=>  y_k >= 0 for ALL k in nonedge (and diag)!!
    # Look how TINY that variable vector is: ONLY len(diag_oids) + len(nonedge_oids) ~ 1,500 scalar variables!!
    active_oids = diag_oids + nonedge_oids
    n_vars = len(active_oids)
    # Precompute compressed block matrices M_{r, k} = B_r^T A_k B_r for each block r and active orbit k!
    # Vectorized: for each orbit k, A_k is sparse with <= 32 nonzeros!
    # So (B_r^T A_k B_r) = sum_{(u,v) in orb_k} (b_u b_v^T + b_v b_u^T) (or b_u b_u^T if u==v)!!
    # Flatten upper triangle or use cp.sum([y[k] * M_rk])? No, build sparse matrix (d_r^2 x n_vars) per block r!
    t_sdp = time.time()
    y = cp.Variable(n_vars)
    obj_coeffs = np.array([len(pair_orbs[oid][2]) * (1.0 if pair_orbs[oid][0] else 2.0) for oid in active_oids])
    tr_coeffs = np.array([len(pair_orbs[oid][2]) if pair_orbs[oid][0] else 0.0 for oid in active_oids])

    constraints_th = [tr_coeffs @ y == 1.0]
    for bi, B in enumerate(blocks):
        db = B.shape[1]
        # Build sparse matrix mapping y (n_vars) -> vec(B^T X B) (db*db)
        # Actually B^T A_k B is dense (db x db), so build dense (db*db, n_vars) matrix!
        # Max db ~ 70 -> 4900 * 1500 * 8 bytes = 58 MB (tiny!)!
        M_blk = np.zeros((db * db, n_vars), dtype=np.float64)
        for vi, oid in enumerate(active_oids):
            is_d, _, orb = pair_orbs[oid]
            acc = np.zeros((db, db), dtype=np.float64)
            if is_d:
                us = [u for u, _ in orb]
                Bu = B[us, :]  # (|orb|, db)
                acc = Bu.T @ Bu
            else:
                us = [u for u, v in orb]
                vs = [v for u, v in orb]
                Bu = B[us, :]; Bv = B[vs, :]
                tmp = Bu.T @ Bv
                acc = tmp + tmp.T
            M_blk[:, vi] = acc.reshape(-1)
        expr = cp.reshape(M_blk @ y, (db, db), order='C')
        constraints_th.append(expr >> 0)

    # 1. Exact Lovasz theta!
    p_th = cp.Problem(cp.Maximize(obj_coeffs @ y), constraints_th)
    p_th.solve(solver=cp.CLARABEL, verbose=False)
    th_val = float(p_th.value)
    print(f"  EXACT Lovasz theta(Z4_H150_152_4D) = {th_val:.6f} (status={p_th.status}, {time.time()-t_sdp:.2f}s)", flush=True)

    # 2. Exact Schrijver theta' (just add y >= 0!!)!
    t_thp = time.time()
    p_thp = cp.Problem(cp.Maximize(obj_coeffs @ y), constraints_th + [y >= 0])
    p_thp.solve(solver=cp.CLARABEL, verbose=False)
    thp_val = float(p_thp.value)
    print(f"  EXACT Schrijver theta'(Z4_H150_152_4D) = {thp_val:.6f} (status={p_thp.status}, {time.time()-t_thp:.2f}s)", flush=True)

    return {
        "n": n, "abelian": abelian, "block_dims": [int(b.shape[1]) for b in blocks],
        "n_pair_orbs": len(pair_orbs), "n_active_vars": n_vars,
        "theta": round(th_val, 6), "theta_status": p_th.status,
        "theta_prime": round(thp_val, 6), "theta_prime_status": p_thp.status,
    }


def check_c5_x_wl_exact():
    """Exact alpha(C_5 ⊠ W_L) (625v) and clique cover bar_chi(W_L) (125v) to explain #494 Sheared-Box C_5 Collapse!"""
    V3 = list(product(range(7), repeat=3))
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    W_L = [p for p in V3 if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < 5 for r in range(3))]
    n_b = len(W_L)
    arr = np.array(W_L, dtype=np.int32)
    diff = np.minimum((arr[:, None, :] - arr[None, :, :]) % 7, (arr[None, :, :] - arr[:, None, :]) % 7)
    adj_b = (diff.max(axis=2) <= 1)
    np.fill_diagonal(adj_b, False)

    # Exact bar_chi(W_L) via box-cliques + all maximal cliques!
    # First find all maximal cliques of W_L (125v, deg=7.92 -> tiny!)
    # Actually test alpha(C_5 ⊠ W_L) directly via CP-SAT (625v, 20s) AND check 2*33 = 66 vs >66!
    wli = {p: i for i, p in enumerate(W_L)}
    box3 = list(product((0, 1), repeat=3))
    clqs_wl = sorted({tuple(sorted(wli[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in wli))
                      for p in V3} - {()})
    clqs_wl = [c for c in clqs_wl if len(c) >= 2]
    # Exact clique cover number bar_chi(W_L) using box cliques (set cover!)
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
    print(f"  W_L (125v, alpha=33): exact box-clique cover bar_chi(W_L) = {bchi_wl} ({s_cc.StatusName(st_cc)}) => 2*bar_chi = {2*bchi_wl}!", flush=True)

    # Test C_5 ⊠ W_L (625v) with CP-SAT asking >= 67 (> 2*33 = 66!)!
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{c}_{i}") for c in range(5) for i in range(n_b)]
    for c in range(5):
        c1 = (c + 1) % 5
        for cl in clqs_wl:
            # Every clique K of W_L lifts to a clique ({c, c+1} x K) of size 2|K| in C_5 ⊠ W_L!!
            m.AddAtMostOne([x[c * n_b + u] for u in cl] + [x[c1 * n_b + u] for u in cl])
    # Also cover single-vertex edges (c, i) ~ (c+1, i) just in case any vertex wasn't in a box clique
    for c in range(5):
        c1 = (c + 1) % 5
        for i in range(n_b):
            m.Add(x[c * n_b + i] + x[c1 * n_b + i] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = 25.0
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6)) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    print(f"  C_5 ⊠ W_L (625v): CP-SAT {s.StatusName(st)} alpha={val} ub={ub} ({s.WallTime():.2f}s) (compare 2*33=66!)", flush=True)
    return {"bar_chi_WL": bchi_wl, "c5_x_wl_status": s.StatusName(st), "val": val, "ub": ub, "sec": round(s.WallTime(), 2)}


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    out = {}

    # 1. Exact Pinned-Profile Elimination on W_{(1,2,3,-1)}({0,3}) & {0,2} (targeting <= 107 -> <= 106 -> <= 105 -> <= 104!)
    print("=== 1. PINNED-PROFILE ELIMINATION ON 686v WAVEGUIDES (M = 108 -> 107 -> 106 -> 105) ===", flush=True)
    prof_res = {}
    for label, normal, allowed, ax in [
        ("W_123m1_03", (1, 2, 3, 6), {0, 3}, 2),
        ("W_123m1_02", (1, 2, 3, 6), {0, 2}, 1),
    ]:
        W = [p for p in product(range(7), repeat=4) if sum(normal[k]*p[k] for k in range(4)) % 7 in allowed]
        recs = []
        # For M=108: UNIQUE profile is (16, 15, 16, 15, 16, 15, 15)!
        # Test progressive prefixes: 3-band (16,15,16), 4-band (16,15,16,15), 5-band (16,15,16,15,16), full 7-band!
        closed_108 = False
        for pref in [(16, 15, 16), (16, 15, 16, 15), (16, 15, 16, 15, 16), (16, 15, 16, 15, 16, 15, 15)]:
            r = test_pinned_profile_686(W, ax, pref, label, fix_origin=True, time_lim=25.0)
            recs.append(r)
            if r["status"] == "INFEASIBLE":
                closed_108 = True
                print(f"  *** PROVED alpha({label}) <= 107 via {len(pref)}-band pinned profile {pref}!! ***", flush=True)
                break
        t107_recs = []
        if closed_108:
            profs107 = enum_d7_profiles(107, b2=31)
            print(f"  Enumerated {len(profs107)} D_7-unique T=107 profiles for {label}: {profs107}", flush=True)
            all_107_dead = True
            for pr in profs107:
                r7 = test_pinned_profile_686(W, ax, pr, f"{label}_107", fix_origin=True, time_lim=25.0)
                t107_recs.append(r7)
                if r7["status"] != "INFEASIBLE":
                    all_107_dead = False
            if all_107_dead:
                print(f"  *** PROVED alpha({label}) <= 106 (ALL {len(profs107)} profiles INFEASIBLE)!! ***", flush=True)
        prof_res[label] = {"t108_closed": closed_108, "t108_steps": recs, "t107_steps": t107_recs}
    out["waveguide_profiles"] = prof_res

    # 2. Exact Block-Diagonal Lovasz theta & Schrijver theta' of Z4_H150_152_4D!
    print("\n=== 2. EXACT N/H-BLOCK-DIAGONALIZED SDP ON Z4_H150_152_4D (566v, |N/H|=16) ===", flush=True)
    out["z4_sdp"] = compute_z4_block_sdp()

    # 3. Exact C_5 ⊠ W_L & Clique Cover bar_chi(W_L)!
    print("\n=== 3. SHEARED-BOX C_5-SYNERGY TEST: EXACT bar_chi(W_L) & alpha(C_5 ⊠ W_L) ===", flush=True)
    out["c5_x_wl"] = check_c5_x_wl_exact()

    out_p = os.path.join(c2_dir, "wb_c2_b2_profile_and_z4_sdp.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
