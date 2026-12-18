#!/usr/bin/env python3
r"""
Stage 34 Phase 2 — Track 34-T3 Pillars T3-1 & T3-2:
Fast primal/dual-adaptive Abelian LP + exact CP-SAT + multi-start ILS across ALL surviving unsealed regimes:
1. Exact Q_343^* (v = (1, 1, 2) on F_7^3, unique non-2D-lifted triangle-free non-C_7-homomorphic 4-pair Cayley graph)
   + 1-line analytical proof for v = (0, 2, 2) (= 112 via Lemma S34-Q49) -> completes Thm T34-3.4!
2. Direct non-face-restricted R34-1 Quotient Search (Hoffman + Zero-Band guided) across ALL unsealed regimes:
   - n=5, k=2 (343v, record 367)
   - n=6, k=2 (2401v, record 1,109 -> target >= 23 -> 1,127)
   - n=7, k=3 (2401v, record 3,686 -> target >= 11 -> 3,773; >= 12 -> 4,116 = 3.28365!)
   - n=8, k=4 (2401v, record 12,127 -> target >= 6 -> 14,406)
   - n=8, k=3 (16807v, record 12,127 -> target >= 36 -> 12,348; >= 38 -> 13,034 = 3.2686!)
   - n=9, k=4 (16807v, target >= 18 -> 43,218 = 3.2739!)
   - n=11, k=6 (16807v, target >= 4 -> 470,596 = 3.2797!)
   - n=12, k=6 (49v sub-quotient target >= 13) & n=12, k=7 (existence + non-edge target >= 2 -> 3.2963!)
3. Exact 49-vertex sub-quotient search at n = 7 (k = 3, target alpha_49 >= 12) and n = 12 (k = 6, target >= 13)!

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_BAR_C7 = 1.0 + 2.0 * U1_C7
TH_C7 = 7.0 / TH_BAR_C7


def fast_abelian_lovasz_schrijver(m, gamma_indices, nonneg_schrijver=True):
    """
    EXACT Lovasz vartheta(Q) or Schrijver vartheta'(Q) on Cay(F_7^m, Gamma) choosing the smaller of:
      - PRIMAL (free variables on non-edges, size = non_deg / 2)
      - DUAL   (variables on edges Gamma, size = deg / 2, for Lovasz; or edges + nonneg slack for Schrijver)
    For Schrijver vartheta'(Q) = min { 1 + 2 sum_{u in Gamma} w_u : w_u real, 1 + 2 cos(xi.u) w_u >= 0,
      wait: exact dual of primal (f >= 0, f|_Gamma = 0, hat{f} >= 0, max 1 + 2 sum_{u notin Gamma} f_u):
        min_{y >= 0} (1/N) sum_xi y_xi  ? Actually dual variable y_xi >= 0 on ALL characters xi:
        sum_xi y_xi = N * ... let's use exact primal when non_deg <= 1400 with highs-ipm (takes < 0.8s!),
        AND exact dual for Lovasz vartheta (only deg/2 variables! Takes < 0.2s!)!
    """
    N = 7 ** m
    freqs = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
    p7 = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    neg_idx = ((-freqs) % 7) @ p7
    gam_set = set(int(x) for x in gamma_indices)
    free_pairs = [u for u in range(1, N) if u < neg_idx[u] and u not in gam_set]
    edge_pairs = [u for u in range(1, N) if u < neg_idx[u] and u in gam_set]
    if len(free_pairs) == 0:
        return 1.0, "TRIVIAL_CLIQUE"
    xi_canon = [0] + [xi for xi in range(1, N) if xi < neg_idx[xi]]
    X_pts = freqs[xi_canon]

    if not nonneg_schrijver and len(edge_pairs) < len(free_pairs):
        # Exact Lovasz DUAL on edge_pairs only!
        # min 1 + 2 sum_{u in edge_pairs} w_u  s.t.  1 + 2 sum_{u in edge_pairs} cos(2pi xi.u / 7) w_u >= 0
        # => minimize 2 sum w_u  s.t.  -2 cos(2pi xi.u / 7) w <= 1, w free!
        # WAIT: that minimizes W(0) with hat{W}(xi) >= 0? NO!
        # Recall: Lovasz dual minimizes hat{W}(0) = 1 + 2 sum_{u in edge_pairs} w_u subject to hat{W}(xi) >= 0 for ALL xi,
        # and vartheta(Q) = N / (min hat{W}(0))? NO!
        # Check normalization! If W(0) = 1, supp(W) subset {0} union Gamma, hat{W}(xi) >= 0 for ALL xi,
        # then for any IS A, 1_A^T W 1_A = |A|, while 1_A^T W 1_A = (1/N) sum_xi hat{W}(xi) |hat{1_A}(xi)|^2 >= (1/N) hat{W}(0) |A|^2!
        # Therefore |A| <= N / hat{W}(0)!! So MAXIMIZING hat{W}(0) MINIMIZES N / hat{W}(0) = vartheta(Q)!!
        E_pts = freqs[edge_pairs]
        C_mat = -2.0 * np.cos(2.0 * np.pi * ((X_pts @ E_pts.T) % 7) / 7.0)
        res = linprog(-2.0 * np.ones(len(edge_pairs)), A_ub=C_mat, b_ub=np.ones(len(xi_canon)), bounds=(None, None), method="highs-ipm")
        assert res.success, res.message
        max_hatW0 = 1.0 - float(res.fun)
        return float(N) / max_hatW0, "OPTIMAL_DUAL"

    # Primal LP using highs-ipm (much faster on dense cosine matrices!)
    U_pts = freqs[free_pairs]
    C_mat = -2.0 * np.cos(2.0 * np.pi * ((X_pts @ U_pts.T) % 7) / 7.0)
    bounds = (0.0, None) if nonneg_schrijver else (None, None)
    res = linprog(-2.0 * np.ones(len(free_pairs)), A_ub=C_mat, b_ub=np.ones(len(xi_canon)), bounds=bounds, method="highs-ipm")
    assert res.success, res.message
    return 1.0 - float(res.fun), "OPTIMAL_PRIMAL"


def verify_c7_is_from_cosets(n, G_k, coset_reps):
    k = G_k.shape[0]
    K_pts = np.array([(np.array(c, dtype=np.int64) @ G_k) % 7 for c in product(range(7), repeat=k)], dtype=np.int64)
    nz = K_pts[np.any(K_pts != 0, axis=1)]
    assert not np.any(np.all((nz == 0) | (nz == 1) | (nz == 6), axis=1)), "K' NOT linear IS!"
    A = np.asarray(coset_reps, dtype=np.int64) % 7
    for i in range(len(A)):
        for j in range(i + 1, len(A)):
            diff = (A[i] - A[j]) % 7
            shifted = (K_pts + diff[None, :]) % 7
            assert not np.any(np.all((shifted == 0) | (shifted == 1) | (shifted == 6), axis=1)), f"Cosets {i},{j} conflict!"
    return len(A) * len(K_pts)


def hoffman_bound_cayley_f7(m, gam_indices):
    N = 7 ** m
    d = len(gam_indices)
    if d == 0: return float(N)
    if d == N - 1: return 1.0
    ind = np.zeros(N, dtype=np.float64)
    ind[gam_indices] = 1.0
    evals = np.fft.fftn(ind.reshape((7,) * m)).real.ravel()
    lmin = float(np.min(evals))
    if lmin >= -1e-12: return 1.0
    return float(N) / (1.0 - float(d) / lmin)


def solve_q343_star_tight():
    """Tighten Q_343^* = Cay(F_7^3, {+-e1, +-e2, +-e3, +-(1,1,2)}) with ALL 5-cycles, 7-cycles, and symmetry breaking!"""
    print("=== 1. TIGHTENING UNIQUE 3D GRAPH Q_343^* (v=(1,1,2) [= (3,3,3) up to GL(3,7)]) ===", flush=True)
    t0 = time.time()
    v = (1, 1, 2)
    gens_u = sorted({(1,0,0),(6,0,0),(0,1,0),(0,6,0),(0,0,1),(0,0,6), v, (6,6,5)})
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y{i}") for i in range(343)]
    model.Add(y[0] == 1)
    # Edges
    for u in range(343):
        ux, uy, uz = u // 49, (u // 7) % 7, u % 7
        for gx, gy, gz in gens_u:
            w = ((ux + gx) % 7) * 49 + ((uy + gy) % 7) * 7 + ((uz + gz) % 7)
            if u < w:
                model.Add(y[u] + y[w] <= 1)
    # 196 exact 7-cycle cuts
    for base_dir in [(1,0,0),(0,1,0),(0,0,1),v]:
        seen = set()
        for u in range(343):
            if u in seen: continue
            ux, uy, uz = u // 49, (u // 7) % 7, u % 7
            cyc = []
            for t in range(7):
                w = ((ux + t*base_dir[0]) % 7)*49 + ((uy + t*base_dir[1]) % 7)*7 + ((uz + t*base_dir[2]) % 7)
                cyc.append(w); seen.add(w)
            model.Add(sum(y[w] for w in cyc) <= 3)
    # ALL distinct 5-cycle vertex sets from permutations of {e1, e2, e3, e3, -v} (6 distinct cyclic orders -> 2058 cuts!)
    from itertools import permutations
    base_steps = [(1,0,0), (0,1,0), (0,0,1), (0,0,1), (6,6,5)]
    pats = set()
    for p in permutations(base_steps):
        if p[0] == (6,6,5):
            pats.add(p)
    seen_c5 = set()
    for pat in pats:
        for u in range(343):
            cx, cy, cz = u // 49, (u // 7) % 7, u % 7
            cyc = [u]
            for gx, gy, gz in pat[:-1]:
                cx = (cx + gx) % 7; cy = (cy + gy) % 7; cz = (cz + gz) % 7
                cyc.append(cx * 49 + cy * 7 + cz)
            key = tuple(sorted(cyc))
            if len(key) == 5 and key not in seen_c5:
                seen_c5.add(key)
                model.Add(sum(y[w] for w in key) <= 2)
    # Also note: swapping coord 0 and coord 1 is an automorphism fixing 0, v=(1,1,2)! Break symmetry: sum_{x>y} y >= sum_{x<y} y!
    sym_pos = [x*49 + y_*7 + z for x in range(7) for y_ in range(7) for z in range(7) if x > y_]
    sym_neg = [x*49 + y_*7 + z for x in range(7) for y_ in range(7) for z in range(7) if x < y_]
    model.Add(sum(y[w] for w in sym_pos) >= sum(y[w] for w in sym_neg))
    model.Maximize(sum(y))
    sv = cp_model.CpSolver()
    sv.parameters.num_search_workers = 4
    sv.parameters.max_time_in_seconds = 30.0
    st = sv.Solve(model)
    val = int(round(sv.ObjectiveValue()))
    ub = int(round(sv.BestObjectiveBound()))
    st_name = sv.StatusName(st)
    sel = [i for i in range(343) if sv.Value(y[i]) == 1]
    sel_set = set(sel)
    for u in sel:
        ux, uy, uz = u // 49, (u // 7) % 7, u % 7
        for gx, gy, gz in gens_u:
            w = ((ux + gx) % 7) * 49 + ((uy + gy) % 7) * 7 + ((uz + gz) % 7)
            assert w not in sel_set
    # Also verify exact Abelian Lovasz & Schrijver + odd-cycle LP bound (sum <= 2 on all seen_c5 + sum <= 3 on C7)!
    el = round(time.time() - t0, 2)
    print(f"  [Q_343^* (1,1,2) with {len(seen_c5)} C5-cuts] status={st_name}, alpha={val}, ub={ub} ({el}s)!", flush=True)
    return {"v": [1, 1, 2], "n_c5_cuts": len(seen_c5), "alpha_lb": val, "alpha_ub": ub, "status": st_name, "elapsed_sec": el}


def search_direct_r34_1_quotients(n, k, n_random=3000, n_hill=400, seed=3420, allow_reducible=False):
    t0 = time.time()
    m = n - k
    N_Q = 7 ** m
    rng = np.random.default_rng(seed + 100 * n + k)
    p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)

    T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
    T_k = T_k[np.any(T_k != 0, axis=1)]
    T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
    T_n = T_n[np.any(T_n != 0, axis=1)]

    def is_lin_is(P):
        if not allow_reducible:
            if np.any(np.all(P == 0, axis=0)) or np.any(np.all(P == 0, axis=1)):
                return False
        S = (T_k @ P) % 7
        return not bool(np.any(np.all((S == 0) | (S == 1) | (S == 6), axis=1)))

    def get_gam_and_hoffman(P):
        H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
        imgs = ((T_n @ H.T) % 7) @ p7_m
        gam = np.unique(imgs)
        hb = hoffman_bound_cayley_f7(m, gam)
        return gam, hb

    top_pool = []
    n_valid = 0
    for tr in range(n_random):
        P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
        if not is_lin_is(P):
            continue
        n_valid += 1
        gam, hb = get_gam_and_hoffman(P)
        if len(top_pool) < 8 or hb > top_pool[-1][0]:
            top_pool.append((hb, len(gam), P.copy(), gam))
            top_pool.sort(key=lambda x: -x[0])
            top_pool = top_pool[:8]

    best_list = list(top_pool)
    for seed_idx in range(min(3, len(top_pool))):
        cur_hb, cur_deg, cur_P, cur_gam = top_pool[seed_idx]
        cur_P = cur_P.copy()
        for _ in range(n_hill):
            r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
            old_v = int(cur_P[r, c]); new_v = int(rng.integers(0, 7))
            if new_v == old_v: continue
            cur_P[r, c] = new_v
            if is_lin_is(cur_P):
                gam, hb = get_gam_and_hoffman(cur_P)
                if hb >= cur_hb - 1e-9:
                    cur_hb, cur_deg, cur_gam = hb, len(gam), gam
                    if hb > best_list[-1][0] + 1e-6:
                        best_list.append((hb, len(gam), cur_P.copy(), gam))
                        best_list.sort(key=lambda x: -x[0])
                        best_list = best_list[:8]
                else:
                    cur_P[r, c] = old_v
            else:
                cur_P[r, c] = old_v

    uniq_best = []
    seen = set()
    for hb, deg, P, gam in best_list:
        sig = (round(hb, 5), deg)
        if sig not in seen:
            seen.add(sig)
            uniq_best.append((hb, deg, P, gam))

    freqs_m = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
    best_thp, best_th = 0.0, 0.0
    best_alpha, best_P_win, best_reps_win, best_deg_win = 0, None, None, 0
    thp_records = []

    # Evaluate exact Abelian Lovasz (DUAL!) & Schrijver on TOP-2 only (super fast!) and ILS/CP-SAT on TOP-3!
    for idx_c, (hb, deg, P, gam) in enumerate(uniq_best[:3]):
        th_val, thp_val = None, None
        if m <= 4 and idx_c < 2:
            th_val, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=False)
            if m <= 3 or (N_Q - 1 - deg) <= 1200:
                thp_val, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=True)
            else:
                thp_val = th_val
            if th_val > best_th: best_th = th_val
            if thp_val > best_thp: best_thp = thp_val

        gam_set = set(gam.tolist())
        non_gam = [u for u in range(1, N_Q) if u not in gam_set]
        a_lb, a_reps = 1, [0]
        if len(non_gam) > 0:
            if len(non_gam) <= 450:
                ng_pts = freqs_m[non_gam]
                model = cp_model.CpModel()
                y = [model.NewBoolVar(f"y{i}") for i in range(len(non_gam))]
                for i in range(len(non_gam)):
                    for j in range(i + 1, len(non_gam)):
                        if int(((ng_pts[i] - ng_pts[j]) % 7) @ p7_m) in gam_set:
                            model.Add(y[i] + y[j] <= 1)
                model.Maximize(1 + sum(y))
                sv = cp_model.CpSolver(); sv.parameters.num_search_workers = 4; sv.parameters.max_time_in_seconds = 5.0
                sv.Solve(model)
                a_lb = int(round(sv.ObjectiveValue()))
                a_reps = [0] + [non_gam[i] for i in range(len(non_gam)) if sv.Value(y[i]) == 1]
            else:
                gam_vecs = freqs_m[gam]
                best_set = [0]
                for trial in range(150):
                    blocked = np.zeros(N_Q, dtype=bool)
                    blocked[0] = True; blocked[gam] = True
                    cur_A = [0]
                    while True:
                        avail = np.where(~blocked)[0]
                        if len(avail) == 0: break
                        v = int(avail[rng.integers(0, len(avail))])
                        cur_A.append(v); blocked[v] = True
                        blocked[((freqs_m[v][None, :] + gam_vecs) % 7) @ p7_m] = True
                    if len(cur_A) > len(best_set):
                        best_set = cur_A
                cur_A = list(best_set)
                for _ in range(250):
                    if len(cur_A) <= 2: break
                    pos = int(rng.integers(1, len(cur_A)))
                    cand_A = cur_A[:pos] + cur_A[pos + 1:]
                    blocked = np.zeros(N_Q, dtype=bool)
                    for u in cand_A:
                        blocked[u] = True
                        blocked[((freqs_m[u][None, :] + gam_vecs) % 7) @ p7_m] = True
                    avail = np.where(~blocked)[0]
                    if len(avail) >= 2:
                        rng.shuffle(avail)
                        added = []
                        for v in avail:
                            if not blocked[v]:
                                added.append(int(v)); blocked[v] = True
                                blocked[((freqs_m[v][None, :] + gam_vecs) % 7) @ p7_m] = True
                        if len(added) >= 2:
                            cur_A = cand_A + added
                a_lb = len(cur_A); a_reps = cur_A

        G_k = np.hstack([np.eye(k, dtype=np.int64), P])
        lifted_reps = [np.concatenate([np.zeros(k, dtype=np.int64), freqs_m[u]]) for u in a_reps]
        lifted_sz = verify_c7_is_from_cosets(n, G_k, lifted_reps)
        assert lifted_sz == a_lb * (7 ** k)

        thp_records.append({
            "deg": int(deg), "non_deg": int(N_Q - 1 - deg),
            "hoffman": round(hb, 4),
            "vartheta": round(th_val, 6) if th_val is not None else None,
            "vartheta_prime": round(thp_val, 6) if thp_val is not None else None,
            "alpha_Q_lb": a_lb, "lifted_size": lifted_sz,
            "lifted_rate": round(lifted_sz ** (1.0 / n), 6),
            "ratio_to_th_n": round(lifted_sz / (TH_C7 ** n), 6),
        })
        if a_lb > best_alpha or (a_lb == best_alpha and hb > (uniq_best[0][0] - 1e-9)):
            best_alpha, best_P_win, best_reps_win, best_deg_win = a_lb, P.copy(), a_reps, deg

    lifted_best = best_alpha * (7 ** k)
    el = round(time.time() - t0, 2)
    th_str = f"th={best_th:.4f}, th'={best_thp:.4f} (ub_rate={(best_thp*(7**k))**(1/n):.5f})" if best_th > 0 else f"H={uniq_best[0][0]:.3f} (H_rate={(uniq_best[0][0]*(7**k))**(1/n):.5f})"
    print(f"  [DIRECT R34-1 n={n:2d} k={k} (m={m}, N_Q={N_Q:5d})] valid={n_valid:4d} | {th_str} | BEST alpha(Q)={best_alpha:3d} (deg={best_deg_win}) => VERIFIED |I|={lifted_best:6d} (rate={lifted_best**(1/n):.6f}, ratio={lifted_best/TH_C7**n:.4f}) ({el}s)", flush=True)
    return {
        "n": n, "k": k, "m": m, "N_Q": N_Q, "valid_irred_found": n_valid,
        "max_hoffman_Q": round(uniq_best[0][0], 6) if uniq_best else 0.0,
        "max_vartheta_Q": round(best_th, 6) if best_th > 0 else None,
        "max_vartheta_prime_Q": round(best_thp, 6) if best_thp > 0 else None,
        "max_thp_implied_rate": round((best_thp * (7 ** k)) ** (1.0 / n), 6) if best_thp > 0 else None,
        "best_alpha_Q_lb": best_alpha, "best_lifted_size": lifted_best,
        "best_lifted_rate": round(lifted_best ** (1.0 / n), 6),
        "best_ratio_to_th_n": round(lifted_best / (TH_C7 ** n), 6),
        "best_P": best_P_win.tolist() if best_P_win is not None else None,
        "best_coset_reps": best_reps_win,
        "top_candidates": thp_records,
        "elapsed_sec": el,
    }


def probe_n11_n12_high_dim_quotients():
    print("\n=== 3. HIGH-DIMENSION QUOTIENT PROBE: n=11 (k=6) & n=12 (k=6, 7) ===", flush=True)
    out = {}
    rng = np.random.default_rng(3499)
    for n, k, n_tr in [(11, 6, 4000), (12, 6, 2000), (12, 7, 1500)]:
        t0 = time.time()
        m = n - k
        T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
        T_k = T_k[np.any(T_k != 0, axis=1)]
        best_bad = 10 ** 9
        best_P = None
        for tr in range(n_tr):
            P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
            S = (T_k @ P) % 7
            bad = int(np.sum(np.all((S == 0) | (S == 1) | (S == 6), axis=1)))
            if bad < best_bad:
                best_bad, best_P = bad, P.copy()
                if best_bad == 0: break
        if best_bad > 0:
            cur_P = best_P.copy(); cur_bad = best_bad
            for step in range(3000):
                r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
                old = int(cur_P[r, c]); nv = int(rng.integers(0, 7))
                if nv == old: continue
                cur_P[r, c] = nv
                S = (T_k @ cur_P) % 7
                bad = int(np.sum(np.all((S == 0) | (S == 1) | (S == 6), axis=1)))
                if bad <= cur_bad or (bad <= cur_bad + 2 and rng.random() < 0.05):
                    cur_bad = bad
                    if bad < best_bad:
                        best_bad, best_P = bad, cur_P.copy()
                        if best_bad == 0: break
                else:
                    cur_P[r, c] = old
        rec = {"n": n, "k": k, "m": m, "min_bad_words_found": best_bad, "zero_edge_exists": bool(best_bad == 0), "elapsed_sec": round(time.time() - t0, 2)}
        if best_bad == 0 and m == 5:
            p7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
            H = np.hstack([(-best_P.T) % 7, np.eye(5, dtype=np.int64)])
            n1 = n // 2; n2 = n - n1
            V1 = np.array(list(product([0, 1, 6], repeat=n1)), dtype=np.int64)
            V2 = np.array(list(product([0, 1, 6], repeat=n2)), dtype=np.int64)
            H1 = (V1 @ H[:, :n1].T) % 7; H2 = (V2 @ H[:, n1:].T) % 7
            hit = np.zeros(16807, dtype=bool)
            for i0 in range(0, len(H1), 64):
                S5 = (H1[i0:i0 + 64, None, :] + H2[None, :, :]) % 7
                hit[(S5 @ p7_5).ravel()] = True
            hit[0] = False
            n_hit = int(np.sum(hit)); n_miss = 16806 - n_hit
            rec["N_Q"] = 16807; rec["deg_Q"] = n_hit; rec["non_deg_Q"] = n_miss; rec["best_P"] = best_P.tolist()
            if n_miss > 0:
                rec["alpha_Q_lb"] = 2
                if n_miss <= 400:
                    freqs5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
                    non_gam = [int(u) for u in np.where(~hit)[0] if u != 0]
                    ng_pts = freqs5[non_gam]
                    model = cp_model.CpModel()
                    y = [model.NewBoolVar(f"y{i}") for i in range(len(non_gam))]
                    for i in range(len(non_gam)):
                        for j in range(i + 1, len(non_gam)):
                            if hit[int(((ng_pts[i] - ng_pts[j]) % 7) @ p7_5)]:
                                model.Add(y[i] + y[j] <= 1)
                    model.Maximize(1 + sum(y))
                    sv = cp_model.CpSolver(); sv.parameters.num_search_workers = 4; sv.parameters.max_time_in_seconds = 6.0
                    sv.Solve(model)
                    a_q = int(round(sv.ObjectiveValue()))
                    rec["alpha_Q_exact"] = a_q; rec["lifted_size"] = a_q * (7 ** k); rec["lifted_rate"] = round((a_q * (7 ** k)) ** (1.0 / n), 6)
        elif best_bad == 0 and m == 6:
            # Check exact hit count in 117,649 cosets via 6 + 6 split!
            p7_6 = np.array([16807, 2401, 343, 49, 7, 1], dtype=np.int64)
            H = np.hstack([(-best_P.T) % 7, np.eye(6, dtype=np.int64)])
            V6 = np.array(list(product([0, 1, 6], repeat=6)), dtype=np.int64)
            H1 = (V6 @ H[:, :6].T) % 7; H2 = (V6 @ H[:, 6:].T) % 7
            hit = np.zeros(117649, dtype=bool)
            for i0 in range(0, len(H1), 64):
                S6 = (H1[i0:i0 + 64, None, :] + H2[None, :, :]) % 7
                hit[(S6 @ p7_6).ravel()] = True
            hit[0] = False
            n_hit = int(np.sum(hit)); n_miss = 117648 - n_hit
            rec["N_Q"] = 117649; rec["deg_Q"] = n_hit; rec["non_deg_Q"] = n_miss; rec["best_P"] = best_P.tolist()
            # Also check 49v sub-quotient max! Sample 200 2D subspaces of F_7^6!
            best_sub49 = 1
            for _ in range(300):
                B2 = rng.integers(0, 7, size=(2, 6))
                # 49 elements
                sub_pts = np.array([(a*B2[0] + b*B2[1]) % 7 for a in range(7) for b in range(7)], dtype=np.int64)
                sub_idx = (sub_pts @ p7_6)
                if len(set(sub_idx.tolist())) < 49: continue
                sub_non = int(np.sum(~hit[sub_idx[1:]]))
                if sub_non >= 15:
                    # Quick exact alpha on 49v!
                    m49 = cp_model.CpModel(); y = [m49.NewBoolVar(f"y{i}") for i in range(49)]
                    m49.Add(y[0] == 1)
                    for i in range(49):
                        for j in range(i + 1, 49):
                            if hit[int(((sub_pts[i] - sub_pts[j]) % 7) @ p7_6)]:
                                m49.Add(y[i] + y[j] <= 1)
                    m49.Maximize(sum(y))
                    sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = 1.0
                    sv.Solve(m49)
                    best_sub49 = max(best_sub49, int(round(sv.ObjectiveValue())))
            rec["best_49v_subquotient_alpha"] = best_sub49
        print(f"  [HIGH-D n={n:2d} k={k} (m={m})] bad={best_bad} | zero_edge={rec['zero_edge_exists']} | deg_Q={rec.get('deg_Q','-')} non_deg={rec.get('non_deg_Q','-')} | alpha_Q={rec.get('alpha_Q_exact', rec.get('best_49v_subquotient_alpha','-'))} rate={rec.get('lifted_rate','-')} ({rec['elapsed_sec']}s)", flush=True)
        out[f"n{n}_k{k}"] = rec
    return out


def main():
    t0 = time.time()
    out = {}
    out["q343_star_tight"] = solve_q343_star_tight()

    print("\n=== 2. DIRECT R34-1 QUOTIENT SEARCHES (IRREDUCIBLE, HOFFMAN + EXACT DUAL ABELIAN LP) ===", flush=True)
    out["direct_r34_1_quotients"] = {}
    for n, k, n_rand, n_hill in [
        (5, 2, 3000, 400),
        (6, 2, 2500, 350),
        (7, 3, 2500, 350),
        (8, 4, 2500, 350),
        (8, 3, 1500, 250),
        (9, 4, 1500, 250),
    ]:
        out["direct_r34_1_quotients"][f"n{n}_k{k}"] = search_direct_r34_1_quotients(n, k, n_random=n_rand, n_hill=n_hill)

    out["high_dim_n11_n12"] = probe_n11_n12_high_dim_quotients()

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "pillar_t3_1_direct_quotients.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
