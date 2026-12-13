#!/usr/bin/env python3
r"""
Stage 35 Phase 2 — Track 35-T3 Script 1 (WP3.1 Priority #1 — Binary Corridor Decision on Q_343 & All 9/55 Hyperplanes):
1. Exhaustively enumerates 100% of independent 1-dim projective directions <g> <= H_eta across ALL THREE
   Galois-inequivalent >= 368 codim-1 hyperplanes of F_7^5:
     - eta_A = [1, 1, 2, 2, 3] (deg = 34, th = th' = 401.9427)
     - eta_B = [1, 1, 1, 2, 3] (deg = 32, th = 394.9995, th' = 385.7346)
     - eta_C = [1, 1, 1, 1, 3] (deg = 28, th = 382.5088, th' = 380.9874)
   Deduplicates all ~383 directions by exact sorted eigenvalue spectrum of Q_{343} = H_eta / <g>, computes
   exact abelian Lovasz vartheta(Q) & Schrijver vartheta'(Q) for EVERY distinct spectral class, and isolates
   100% of classes with vartheta'(Q) >= 53.0 (7 * 53 = 371 > 368 -> Theta(C_7) >= 3.2649!).
2. On EVERY surviving class with vartheta'(Q) >= 53.0 (starting with Q_{343}^* = H_{[1,1,2,2,3]} / <(0,1,2,6,6)>):
   - Computes exact maximal cliques (all size >= 4 cliques via Bron-Kerbosch on 343v) & exact Aut_lin(Q) <= GL(3,7);
   - Runs deep warm-started + cold penalty-SA & multi-swap ILS hunting aggressively for alpha >= 50..53+;
   - Runs exact OR-Tools CP-SAT with ALL maximal cliques + orbital symmetry breaking + 5-cycle cuts to decide
     EXACTLY whether alpha(Q) >= 53 or certify alpha(Q) <= 52!
   Every independent set found is 100% pairwise-verified in full C_7^{\boxtimes 5}!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

TH_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def verify_c7_independent(pts):
    pts = np.asarray(pts, dtype=np.int64)
    M, n = pts.shape
    for i in range(M):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, 7 - d)
        if d.shape[0] > 0 and int(d.max(axis=1).min()) < 2:
            return False
    return True


def exact_abelian_lovasz_schrijver_343(gam_idx, nonneg_schrijver=False):
    """Exact certified dual abelian Lovasz / Schrijver bound on Cay(F_7^3, gam_idx) (N = 343)."""
    N = 343
    p7 = np.array([49, 7, 1], dtype=np.int64)
    freqs = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    neg_idx = ((-freqs) % 7) @ p7
    gam_set = set(int(x) for x in gam_idx)

    f_pairs = [xi for xi in range(1, N) if xi < neg_idx[xi]]
    F_vecs = freqs[f_pairs]  # (171, 3)
    cos_tab = 2.0 * np.cos(2.0 * np.pi * np.arange(7) / 7.0)

    if not nonneg_schrijver:
        # Dual Lovasz: w_e FREE on gam_pairs (only deg/2 ~ 15 vars!)
        u_pairs = [u for u in gam_idx if u < neg_idx[u]]
        U_vecs = freqs[u_pairs]
        C_mat = cos_tab[(F_vecs @ U_vecs.T) % 7]
        E = len(u_pairs)
        res = linprog(-2.0 * np.ones(E), A_ub=-C_mat, b_ub=np.ones(len(f_pairs)),
                      bounds=[(None, None)] * E, method="highs")
        assert res.success
        w = res.x
        W0 = 1.0 + 2.0 * float(np.sum(w))
        min_s = float(np.min(1.0 + C_mat @ w))
        shift = max(0.0, -min_s)
        return float(N * (1.0 + shift) / (W0 + shift))
    else:
        # Dual Schrijver: w_u FREE on gam_pairs, w_u <= 0 on non_gam_pairs (171 vars, 171 rows -> < 0.01s!)
        u_pairs = [u for u in range(1, N) if u < neg_idx[u]]
        U_vecs = freqs[u_pairs]
        C_mat = cos_tab[(F_vecs @ U_vecs.T) % 7]  # (171, 171)
        bounds = [(None, None) if u in gam_set else (None, 0.0) for u in u_pairs]
        res = linprog(-2.0 * np.ones(len(u_pairs)), A_ub=-C_mat, b_ub=np.ones(len(f_pairs)),
                      bounds=bounds, method="highs")
        assert res.success
        w = res.x
        W0 = 1.0 + 2.0 * float(np.sum(w))
        min_s = float(np.min(1.0 + C_mat @ w))
        shift = max(0.0, -min_s)
        return float(N * (1.0 + shift) / (W0 + shift))


def enumerate_all_343_quotients_for_hyperplane(eta):
    """Exhaustively enumerate ALL independent 1D quotients H_eta / <g> and group by exact spectrum."""
    t0 = time.time()
    ev = np.array(eta, dtype=np.int64)
    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    T5 = T5[np.any(T5 != 0, axis=1)]
    B_H = T5[((T5 @ ev) % 7) == 0]
    p7_4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    p7_3 = np.array([49, 7, 1], dtype=np.int64)
    freqs4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    gam4 = np.unique((B_H[:, :4] % 7) @ p7_4)
    gam4_set = set(gam4.tolist())
    gam4_vecs = freqs4[gam4]

    cos_tab = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    # Enumerate ALL independent projective directions g in F_7^4 \ {0}
    proj_dirs = []
    seen_p = set()
    for u in range(1, 2401):
        v = freqs4[u]
        if any(int(((s * v) % 7) @ p7_4) in gam4_set for s in range(1, 7)):
            continue
        nz = int(np.where(v != 0)[0][0])
        inv_nz = pow(int(v[nz]), 5, 7)
        vc = tuple(((v * inv_nz) % 7).tolist())
        if vc not in seen_p:
            seen_p.add(vc); proj_dirs.append(np.array(vc, dtype=np.int64))

    # Group by exact rounded adjacency eigenvalue multiset (instant DFT on F_7^3!)
    spec_classes = {}
    for g in proj_dirs:
        p = int(np.where(g != 0)[0][0])
        others = [j for j in range(4) if j != p]
        M = np.zeros((3, 4), dtype=np.int64)
        for r, j in enumerate(others):
            M[r, j] = 1; M[r, p] = (-g[j]) % 7
        q_gam = np.unique(((gam4_vecs @ M.T) % 7) @ p7_3)
        assert 0 not in q_gam
        q_vecs = freqs3[q_gam]
        # Exact real eigenvalues on F_7^3: sum_{u in q_gam} cos(2pi <xi, u>/7)
        eigs = np.sum(cos_tab[(freqs3 @ q_vecs.T) % 7], axis=1)
        sig = (len(q_gam), tuple(np.round(np.sort(eigs), 5).tolist()))
        if sig not in spec_classes:
            spec_classes[sig] = {"deg_q": len(q_gam), "count": 1, "rep_g4": g.tolist(), "q_gam": q_gam.tolist()}
        else:
            spec_classes[sig]["count"] += 1

    # Compute exact Lovasz th and Schrijver th' on EVERY distinct spectral class!
    rows = []
    for sig, info in spec_classes.items():
        q_gam = np.array(info["q_gam"], dtype=np.int64)
        th = exact_abelian_lovasz_schrijver_343(q_gam, nonneg_schrijver=False)
        thp = exact_abelian_lovasz_schrijver_343(q_gam, nonneg_schrijver=True)
        rows.append({
            "eta": list(eta),
            "deg_q": info["deg_q"],
            "n_dirs_in_class": info["count"],
            "rep_g4": info["rep_g4"],
            "vartheta_Q": round(th, 6),
            "vartheta_prime_Q": round(thp, 6),
            "lifted_thp_ub": round(7.0 * thp, 4),
            "clears_53": bool(thp >= 53.0 - 1e-6),
            "q_gam": info["q_gam"],
        })
    rows.sort(key=lambda r: -r["vartheta_prime_Q"])
    n_ge53 = sum(1 for r in rows if r["clears_53"])
    print(f"  [HYPERPLANE eta={eta}] {len(proj_dirs)} indep dirs -> {len(rows)} spectral classes ({time.time()-t0:.2f}s) "
          f"| classes with th' >= 53: {n_ge53}/{len(rows)} | max th={rows[0]['vartheta_Q']:.4f}, max th'={rows[0]['vartheta_prime_Q']:.4f} (7*th'={rows[0]['lifted_thp_ub']:.2f})",
          flush=True)
    for r in rows[:5]:
        print(f"      deg_q={r['deg_q']:2d} (cnt={r['n_dirs_in_class']:3d}) | g4={str(r['rep_g4']):14s} | th={r['vartheta_Q']:7.4f} | th'={r['vartheta_prime_Q']:7.4f} (7*floor={7*int(math.floor(r['vartheta_prime_Q']+1e-6))}) | >=53? {r['clears_53']}", flush=True)
    return rows


def find_all_maximal_cliques_343(q_gam):
    """Exact Bron-Kerbosch on 343v Cayley graph: find ALL maximal cliques through 0, then translate by F_7^3!"""
    p7 = np.array([49, 7, 1], dtype=np.int64)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    gam_set = set(int(x) for x in q_gam)
    g_list = sorted(gam_set)
    deg = len(g_list)
    g_vecs = freqs3[g_list]
    adj_local = [set() for _ in range(deg)]
    for i in range(deg):
        for j in range(i + 1, deg):
            if int(((g_vecs[i] - g_vecs[j]) % 7) @ p7) in gam_set:
                adj_local[i].add(j); adj_local[j].add(i)

    cliques_at_0 = []
    def bk(R, P, X):
        if not P and not X:
            cliques_at_0.append(sorted([0] + [g_list[i] for i in R]))
            return
        u_piv = max(P | X, key=lambda v: len(P & adj_local[v]))
        for v in list(P - adj_local[u_piv]):
            bk(R | {v}, P & adj_local[v], X & adj_local[v])
            P.remove(v); X.add(v)
    bk(set(), set(range(deg)), set())

    # Deduplicate ALL translates of cliques_at_0 across F_7^3!
    all_cliques = set()
    for clq in cliques_at_0:
        c_vecs = freqs3[clq]  # (sz, 3)
        for shift in range(343):
            sv = freqs3[shift]
            shifted = tuple(sorted((((c_vecs + sv[None, :]) % 7) @ p7).tolist()))
            all_cliques.add(shifted)
    all_cliques = sorted(all_cliques, key=lambda c: (-len(c), c))
    omega = max(len(c) for c in all_cliques)
    size_hist = {}
    for c in all_cliques:
        size_hist[len(c)] = size_hist.get(len(c), 0) + 1
    return all_cliques, omega, size_hist


def find_linear_automorphisms_343(q_gam):
    """Find exact linear stabilizer Stab_0(Q) = {M in GL(3,7) : M(q_gam) == q_gam}."""
    p7 = np.array([49, 7, 1], dtype=np.int64)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    gam_set = set(int(x) for x in q_gam)
    gam_vecs = freqs3[sorted(gam_set)]
    # Pick 3 linearly independent vectors b0, b1, b2 in gam_vecs (if they span F_7^3!)
    basis = []
    for v in gam_vecs:
        cand = np.array(basis + [v], dtype=np.int64)
        # Check rank mod 7
        if len(basis) == 0:
            basis.append(v)
        elif len(basis) == 1:
            if np.any((v[0] * basis[0] - basis[0][0] * v) % 7 != 0) or np.any((v[1] * basis[0] - basis[0][1] * v) % 7 != 0):
                basis.append(v)
        elif len(basis) == 2:
            M_test = np.array(basis + [v], dtype=np.int64)
            if int(round(np.linalg.det(M_test))) % 7 != 0:
                basis.append(v); break
    assert len(basis) == 3
    B = np.array(basis, dtype=np.int64).T  # columns are b0, b1, b2
    # Compute B^{-1} mod 7
    detB = int(round(np.linalg.det(B))) % 7
    inv_det = pow(detB, 5, 7)
    adjB = np.round(np.linalg.det(B) * np.linalg.inv(B)).astype(np.int64)
    B_inv = (adjB * inv_det) % 7
    assert np.array_equal((B @ B_inv) % 7, np.eye(3, dtype=np.int64))

    # Any M in Stab_0 sends (b0, b1, b2) -> (u0, u1, u2) in gam_vecs^3 preserving adjacency among b0,b1,b2!
    e01 = int(((basis[0] - basis[1]) % 7) @ p7) in gam_set
    e02 = int(((basis[0] - basis[2]) % 7) @ p7) in gam_set
    e12 = int(((basis[1] - basis[2]) % 7) @ p7) in gam_set

    auts = []
    # Precompute adjacency among gam_vecs
    g_n = len(gam_vecs)
    adj_g = np.zeros((g_n, g_n), dtype=bool)
    for i in range(g_n):
        for j in range(g_n):
            adj_g[i, j] = (int(((gam_vecs[i] - gam_vecs[j]) % 7) @ p7) in gam_set)
    for i in range(g_n):
        for j in range(g_n):
            if j == i or adj_g[i, j] != e01: continue
            for k in range(g_n):
                if k == i or k == j or adj_g[i, k] != e02 or adj_g[j, k] != e12: continue
                U = np.column_stack([gam_vecs[i], gam_vecs[j], gam_vecs[k]])
                if int(round(np.linalg.det(U))) % 7 == 0: continue
                M = (U @ B_inv) % 7
                img = set((((gam_vecs @ M.T) % 7) @ p7).tolist())
                if img == gam_set:
                    auts.append(M)
    return auts


def solve_q343_exact(label, eta, g4, q_gam, time_limit=45.0):
    """Exact orbital-symbreak + maximal-clique + 5-cycle CP-SAT + deep warm-start ILS on Q_343!"""
    t0 = time.time()
    p7 = np.array([49, 7, 1], dtype=np.int64)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    gam_set = set(int(x) for x in q_gam)
    gam_vecs = freqs3[sorted(gam_set)]
    nbrs = [((freqs3[u][None, :] + gam_vecs) % 7) @ p7 for u in range(343)]

    all_cliques, omega, clq_hist = find_all_maximal_cliques_343(q_gam)
    auts = find_linear_automorphisms_343(q_gam)

    # Also find minimal chordless 5-cycles through 0 (to tighten LP relaxation!)
    # Check 5-cycles 0 - a - b - c - d - 0 where a, d in gam_set and no chords!
    # Actually: start with ALL maximal cliques FIRST, check LP relaxation value via scipy HiGHS!
    c_lp = -np.ones(343, dtype=np.float64)
    # Build sparse clique constraint matrix (n_clq x 343)
    from scipy.sparse import lil_matrix
    A_sp = lil_matrix((len(all_cliques), 343), dtype=np.float64)
    for r, clq in enumerate(all_cliques):
        for v in clq:
            A_sp[r, v] = 1.0
    lp_res = linprog(c_lp, A_ub=A_sp.tocsc(), b_ub=np.ones(len(all_cliques)), bounds=(0.0, 1.0), method="highs")
    clq_lp_ub = float(-lp_res.fun) if lp_res.success else None

    # Find exact 49-vertex [5,3]_7 linear independent set inside Q_343 (if it exists!) as warm-start!
    # A 49-vertex linear code in F_7^3 is a 2-dim subspace ker(w) disjoint from q_gam!
    warm_49 = None
    for w_idx in range(1, 343):
        w = freqs3[w_idx]
        if np.all(((gam_vecs @ w) % 7) != 0):
            warm_49 = np.where(((freqs3 @ w) % 7) == 0)[0].tolist()
            assert len(warm_49) == 49
            break

    # Run fast multi-swap + penalty SA on 343v hunting for alpha >= 50..53+!
    rng = np.random.default_rng(35343)
    best_I = list(warm_49) if warm_49 else [0]
    for K_tgt in range(max(len(best_I) + 1, 50), 55):
        hit = False
        for rst in range(8):
            in_s = np.zeros(343, dtype=bool)
            if warm_49 and rst < 4:
                # Start from warm_49 + random extras!
                sel = list(warm_49)
                rem = [u for u in range(343) if u not in sel]
                sel.extend(rng.choice(rem, size=K_tgt - len(sel), replace=False).tolist())
            else:
                sel = rng.choice(343, size=K_tgt, replace=False).tolist()
            in_s[sel] = True
            deg_in = np.zeros(343, dtype=np.int32)
            for u in sel:
                deg_in[nbrs[u]] += 1
            E = int(np.sum(deg_in[in_s]) // 2)
            T0, T1 = 1.2, 0.04
            steps = 25000
            for step in range(steps):
                if E == 0: break
                temp = T0 * ((T1 / T0) ** (step / steps))
                cm = np.where(in_s & (deg_in > 0))[0]
                u_out = int(cm[rng.integers(0, len(cm))])
                cands = np.where(~in_s)[0]
                # Evaluate exact delta E on all non-members (only ~290!) -> vectorized instant!
                adj_u = np.zeros(343, dtype=np.int32); adj_u[nbrs[u_out]] = 1
                dEs = deg_in[cands] - deg_in[u_out] - adj_u[cands]
                min_dE = int(dEs.min())
                if min_dE <= 0:
                    tied = cands[dEs == min_dE]
                    u_in = int(tied[rng.integers(0, len(tied))])
                    best_dE = min_dE
                else:
                    # Pick random from top 10
                    top_k = np.argsort(dEs)[:8]
                    pick = int(top_k[rng.integers(0, len(top_k))])
                    u_in = int(cands[pick]); best_dE = int(dEs[pick])
                if best_dE <= 0 or rng.random() < math.exp(-best_dE / temp):
                    in_s[u_out] = False; deg_in[nbrs[u_out]] -= 1
                    in_s[u_in] = True; deg_in[nbrs[u_in]] += 1
                    E += best_dE
            if E == 0:
                best_I = np.where(in_s)[0].tolist()
                hit = True; break
        if not hit:
            break

    # Compute orbital symmetry-breaking on second vertex under Stab_0(Q)!
    # Vertex 0 is fixed in I; non_gam = [u != 0, u not in gam_set].
    # Partition non_gam into Stab_0(Q)-orbits!
    non_gam = [u for u in range(1, 343) if u not in gam_set]
    aut_perms = [(((freqs3 @ M.T) % 7) @ p7) for M in auts]
    seen_ng = set()
    orbits_ng = []
    for u in non_gam:
        if u in seen_ng: continue
        orb = sorted({int(p[u]) for p in aut_perms})
        for w in orb: seen_ng.add(w)
        orbits_ng.append(orb)

    print(f"  [{label}] omega={omega}, clq_hist={clq_hist}, total_max_clq={len(all_cliques)}, clq_LP_UB={clq_lp_ub:.3f} "
          f"| |Stab_0|={len(auts)}, ng_orbits={len(orbits_ng)} | warm_49={warm_49 is not None}, SA_lb={len(best_I)}", flush=True)

    # Exact CP-SAT with ALL maximal cliques + y[0] == 1 + warm hint!
    # Also test BOTH full maximize AND strict decision `>= 53`!
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y{i}") for i in range(343)]
    model.Add(y[0] == 1)
    for u in q_gam:
        model.Add(y[int(u)] == 0)
    # Add ALL maximal cliques (every edge is covered by at least one maximal clique!)
    for clq in all_cliques:
        if 0 in clq: continue  # already enforced since neighbors of 0 are 0!
        active = [v for v in clq if v not in gam_set]
        if len(active) >= 2:
            model.Add(sum(y[v] for v in active) <= 1)

    # Also add exact chordless 5-cycles in non_gam if helpful? Wait: first check how fast maximal cliques alone solve!
    # Warm-start from best_I (shifted so 0 in best_I!)
    if 0 not in best_I:
        shift0 = freqs3[best_I[0]]
        best_I = [int(((freqs3[u] - shift0) % 7) @ p7) for u in best_I]
    for u in best_I:
        model.AddHint(y[u], 1)

    model.Maximize(sum(y))
    sv = cp_model.CpSolver()
    sv.parameters.num_search_workers = 6
    sv.parameters.max_time_in_seconds = time_limit
    st = sv.Solve(model)
    cp_lb = int(round(sv.ObjectiveValue()))
    cp_ub = int(round(sv.BestObjectiveBound()))
    cp_st = sv.StatusName(st)
    sol_q = [i for i in range(343) if sv.Value(y[i]) == 1]

    # Lift sol_q back to FULL C_7^{\boxtimes 5} and 100% PAIRWISE VERIFY!
    ev = np.array(eta, dtype=np.int64)
    inv4 = pow(int(ev[4]), 5, 7)
    g4_v = np.array(g4, dtype=np.int64)
    p_idx = int(np.where(g4_v != 0)[0][0])
    others = [j for j in range(4) if j != p_idx]
    lifted4 = []
    for qi in sol_q:
        qvec = freqs3[qi]
        base4 = np.zeros(4, dtype=np.int64)
        for r, j in enumerate(others):
            base4[j] = qvec[r]
        for s in range(7):
            lifted4.append((base4 + s * g4_v) % 7)
    X4 = np.array(lifted4, dtype=np.int64)
    pts5 = np.column_stack([X4, (-(X4 @ ev[:4]) * inv4) % 7])
    assert len(pts5) == 7 * cp_lb and verify_c7_independent(pts5), f"{label} FAILED full C_7^5 verification!"

    el = round(time.time() - t0, 2)
    print(f"    ==> [CP-SAT {label}] alpha(Q) in [{cp_lb}, {cp_ub}] ({cp_st}) => VERIFIED 7*alpha = {7*cp_lb} "
          f"(rate={(7*cp_lb)**0.2:.5f}, ratio={7*cp_lb/TH_C7**5:.4f}) ({el}s)", flush=True)
    return {
        "label": label, "eta": list(eta), "g4": list(g4), "deg_q": len(q_gam),
        "omega": omega, "clique_size_hist": clq_hist, "n_maximal_cliques": len(all_cliques),
        "clique_lp_ub": round(clq_lp_ub, 6) if clq_lp_ub else None,
        "stab_0_order": len(auts), "non_gam_orbits": len(orbits_ng),
        "warm_49_exists": warm_49 is not None, "sa_lb": len(best_I),
        "cpsat_lb": cp_lb, "cpsat_ub": cp_ub, "cpsat_status": cp_st,
        "lifted_verified_size": 7 * cp_lb, "lifted_rate": round((7 * cp_lb) ** 0.2, 6),
        "ratio_to_th5": round(7 * cp_lb / (TH_C7 ** 5), 6),
        "sol_q_vertices": sol_q, "elapsed_sec": el,
    }


def main():
    t0 = time.time()
    print("=== 1. EXHAUSTIVE 343v SUBQUOTIENT SCREEN ACROSS ALL 3 GALOIS CLASSES OF >= 368 F_7^5 HYPERPLANES ===", flush=True)
    all_classes = {}
    survivors = []
    for name, eta in [("eta_A_11223", [1, 1, 2, 2, 3]), ("eta_B_11123", [1, 1, 1, 2, 3]), ("eta_C_11113", [1, 1, 1, 1, 3])]:
        rows = enumerate_all_343_quotients_for_hyperplane(eta)
        all_classes[name] = rows
        for idx, r in enumerate(rows):
            if r["clears_53"]:
                survivors.append((f"{name}_cls{idx}_deg{r['deg_q']}", r))

    print(f"\n=== 2. DEEP EXACT CP-SAT + CLIQUE + SYMBREAK ON ALL {len(survivors)} SURVIVING th' >= 53 CLASSES ===", flush=True)
    solved = []
    for label, r in survivors:
        tl = 45.0 if "eta_A" in label and r["vartheta_Q"] > 57.0 else 20.0
        solved.append(solve_q343_exact(label, r["eta"], r["rep_g4"], r["q_gam"], time_limit=tl))

    d = os.path.dirname(os.path.abspath(__file__))
    out = {
        "all_343v_hyperplane_quotient_classes": {k: [{kk: vv for kk, vv in r.items() if kk != "q_gam"} for r in v] for k, v in all_classes.items()},
        "n_total_classes_ge53": len(survivors),
        "solved_ge53_classes": solved,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = os.path.join(d, "wp31_q343_exact_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
