#!/usr/bin/env python3
r"""
Stage 34 Phase 1 Beat 1 — Track 34-T3 (Challenge #3: Exact Cleaning of Structured Near-Face Sets)
Fast CPU-only (<= 4T) diagnostic probe testing FIVE concrete mechanisms:
  1. Exact conflict-graph rank, Cayley topology, & exact cleaned alpha(G[H]) of [[23, 14]]_7 (best_w2_23_14.json)!
  2. Coupled (non-product) linear face sets K = (3D)^perp in M_n(C_7) for n = 3, 4, 5, 6 (exact d_bar_W,
     conflict topology, non-line structure, and exact CP-SAT alpha(G[K]) vs product 49 * C_7^2 = 490)!
  3. Nonlinear Fourier-dual quasicrystals S_tau(Omega_n) built from our certified nonlinear C_7_bar^{boxtimes n}
     champions (d=4 M=17, d=6 M=73) via Thm B33-7, plus head-to-head G0 random-set comparison & n=3 non-subgroup
     max_{M_3} a_0*th^3 check against R33-1's 0.745251!
  4. Non-Cayley quadratic-form level sets S_Q = {v : Q(v) in W} on Z_7^3 and Z_7^4!
  5. Exact CP-SAT cleaning of low-weight-free (k=1 forbidden) dense seeds on C_7^3 and C_7^4!

CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_BAR_C7 = 1.0 + 2.0 * U1_C7
TH_C7 = 7.0 / TH_BAR_C7


def gf7_rref_rank(M):
    """Exact rank over GF(7) of integer matrix M."""
    A = (np.array(M, dtype=np.int64) % 7).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)  # Fermat inverse mod 7
        A[r] = (A[r] * inv) % 7
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r, A[:r]


def verify_is_c7(pts):
    """Exact pairwise independent-set check in C_7^{boxtimes n}."""
    pts = np.asarray(pts, dtype=np.int64) % 7
    M = len(pts)
    if M <= 1:
        return True
    diffs = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
    np.fill_diagonal(adj, False)
    return not bool(np.any(adj))


def verify_is_c7bar(pts):
    """Exact pairwise independent-set check in C_7_bar^{boxtimes n}: every pair has SOME coord in {1, 6}."""
    pts = np.asarray(pts, dtype=np.int64) % 7
    M = len(pts)
    diffs = (pts[:, None, :] - pts[None, :, :]) % 7
    has_pm1 = np.any((diffs == 1) | (diffs == 6), axis=2)
    np.fill_diagonal(has_pm1, True)
    return bool(np.all(has_pm1))


def exact_clean_subset_cpsat(pts, time_limit=8.0):
    """
    Given a subset S of Z_7^n (shape (M, n)), compute exact conflict graph G[S] = C_7^{boxtimes n}[S],
    exact d_bar_W(S), unweighted d_bar(S), connected components, and exact/CP-SAT cleaned alpha(G[S])!
    """
    pts = np.asarray(pts, dtype=np.int64) % 7
    M, n = pts.shape
    diffs = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
    np.fill_diagonal(adj, False)
    wts = np.sum(diffs != 0, axis=2)
    ei, ej = np.where(np.triu(adj, 1))
    n_edges = len(ei)
    d_bar = 2.0 * n_edges / M if M > 0 else 0.0
    if n_edges > 0:
        ewts = wts[ei, ej]
        d_bar_W = float(2.0 * np.sum(U1_C7 ** ewts) / M)
        wt_hist = {int(k): int(np.sum(ewts == k)) for k in sorted(set(ewts.tolist()))}
    else:
        d_bar_W = 0.0
        wt_hist = {}

    # Connected components of G[S]
    parent = list(range(M))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for u, v in zip(ei.tolist(), ej.tolist()):
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
    comps = {}
    for i in range(M):
        r = find(i)
        comps.setdefault(r, []).append(i)
    comp_sizes = sorted([len(c) for c in comps.values()], reverse=True)

    # Solve exact max IS per component via CP-SAT!
    adj_lists = [[] for _ in range(M)]
    for u, v in zip(ei.tolist(), ej.tolist()):
        adj_lists[u].append(v); adj_lists[v].append(u)

    total_alpha = 0
    total_ub = 0
    all_opt = True
    chosen = []
    # Group isomorphic/same-size components? No, solve each component directly if M <= 4000!
    per_comp_tl = max(0.5, time_limit / max(1, sum(1 for c in comps.values() if len(c) > 2)))
    for comp in comps.values():
        sz = len(comp)
        if sz == 1:
            total_alpha += 1; total_ub += 1; chosen.append(comp[0])
            continue
        if sz == 2:
            total_alpha += 1; total_ub += 1; chosen.append(comp[0])
            continue
        loc = {v: i for i, v in enumerate(comp)}
        model = cp_model.CpModel()
        y = [model.NewBoolVar(f"y{i}") for i in range(sz)]
        # Add edge constraints (and find triangles if sparse)
        for v in comp:
            iv = loc[v]
            for u in adj_lists[v]:
                iu = loc[u]
                if iv < iu:
                    model.Add(y[iv] + y[iu] <= 1)
        model.Maximize(sum(y))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = per_comp_tl
        st = solver.Solve(model)
        if st != cp_model.OPTIMAL:
            all_opt = False
        val = int(round(solver.ObjectiveValue()))
        ub = int(round(solver.BestObjectiveBound()))
        total_alpha += val
        total_ub += ub
        for i, v in enumerate(comp):
            if solver.Value(y[i]) == 1:
                chosen.append(v)

    assert verify_is_c7(pts[chosen]), "Cleaned set is NOT a valid independent set!"
    return {
        "M": M, "n": n, "n_edges": n_edges, "d_bar": round(d_bar, 4),
        "d_bar_W": round(d_bar_W, 6), "wt_hist_undir": wt_hist,
        "n_comps": len(comp_sizes), "top_comp_sizes": comp_sizes[:8],
        "alpha": total_alpha, "ub": total_ub, "all_opt": all_opt,
        "clean_ratio": round(total_alpha / M, 6) if M > 0 else 0.0,
        "clean_rate": round(total_alpha ** (1.0 / n), 6) if total_alpha > 0 else 0.0,
        "raw_rate": round(M ** (1.0 / n), 6) if M > 0 else 0.0,
        "face_ratio_th_g": round((TH_C7 ** n) * (1.0 + d_bar_W) / M, 6) if M > 0 else 0.0,
    }


def probe_1_w2_23_14_conflict_topology():
    print("=== PROBE 1: EXACT CONFLICT TOPOLOGY & CLEANING OF [[23, 14]]_7 ===", flush=True)
    path = "/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/best_w2_23_14.json"
    with open(path) as f:
        d = json.load(f)
    A = np.array(d["A"], dtype=np.int64) % 7  # (9, 14)
    # Enumerate all 3^14 ternary vectors to extract the exact 14 bad vectors!
    vals = np.array([0, 1, 6], dtype=np.int64)
    M7 = 3 ** 7
    idx = np.arange(M7, dtype=np.int64)
    V7 = np.zeros((M7, 7), dtype=np.int64)
    tmp = idx.copy()
    for j in range(6, -1, -1):
        V7[:, j] = vals[tmp % 3]; tmp //= 3
    AL = (V7 @ A[:, :7].T) % 7
    AR = (V7 @ A[:, 7:].T) % 7
    bad_info = []
    bad_full = []
    for i0 in range(0, M7, 64):
        S = (AL[i0:i0 + 64, None, :] + AR[None, :, :]) % 7
        ok = np.all((S == 0) | (S == 1) | (S == 6), axis=2)
        ii, jj = np.where(ok)
        for a, b in zip(ii.tolist(), jj.tolist()):
            gi = i0 + a
            if gi == 0 and b == 0:
                continue
            u14 = np.concatenate([V7[gi], V7[b]])
            v23 = np.concatenate([u14, S[a, b]])
            bad_info.append(u14)
            bad_full.append(v23)
    bad_info = np.array(bad_info, dtype=np.int64)
    bad_full = np.array(bad_full, dtype=np.int64)
    assert len(bad_info) == 14
    # Keep canonical 7 pairs (first nonzero entry == 1)
    pairs = []
    for row in bad_info:
        nz = np.where(row != 0)[0]
        if row[nz[0]] == 1:
            pairs.append(row)
    pairs = np.array(pairs, dtype=np.int64)
    assert len(pairs) == 7
    r, rref = gf7_rref_rank(pairs)
    print(f"  [[23, 14]]_7: 14 conflict vectors (7 pairs), GF(7) rank r = dim(L_H) = {r} (out of 7 pairs!)")
    if r == 7:
        print(f"  EXACT TOPOLOGY: L_H = F_7^7, Cay(L_H, Gamma_H) = C_7^{{square 7}} (7D CARTESIAN product, ZERO diagonal conflicts!)")
        alpha_ratio = 3.0 / 7.0
        rate = (3.0 * (7.0 ** 13)) ** (1.0 / 23.0)
        print(f"  EXACT CLEANED ALPHA(G[H]) = 3 * 7^13 = (3/7)|H|, rate = {rate:.6f} (vs raw 7^{14/23} = {7**(14/23):.6f}, cost = single 3/7 factor!)")
    else:
        print(f"  DEPENDENT PAIRS! r = {r} < 7! Computing exact Cayley graph on F_7^{r} ({7**r} vertices)...")
        # Express all 7 pairs in basis of first r linearly independent pairs
        basis = []
        for p in pairs:
            cand = basis + [p]
            if gf7_rref_rank(cand)[0] > len(basis):
                basis.append(p)
        B = np.array(basis, dtype=np.int64)  # (r, 14)
        # Solve c @ B = p (mod 7) for each pair p!
        # Find pivot columns of B
        coords = []
        # Simple check: enumerate all 7^r combinations of B to map each of the 14 bad_info vectors!
        lut = {}
        for coeff in product(range(7), repeat=r):
            vec = (np.array(coeff, dtype=np.int64) @ B) % 7
            lut[tuple(vec.tolist())] = coeff
        gen_r = [lut[tuple(row.tolist())] for row in bad_info]
        print(f"  Exact generators in F_7^{r}: {gen_r}")
        # Check if any linear functional l in F_7^r maps ALL gen_r into {1, 6}!
        hom_exists = False
        for lv in product(range(7), repeat=r):
            if all(x == 0 for x in lv):
                continue
            vals_l = {sum(a * b for a, b in zip(lv, g)) % 7 for g in gen_r}
            if vals_l <= {1, 6}:
                hom_exists = True
                break
        print(f"  Homomorphism to C_7 exists? {hom_exists} (if True -> exact alpha = (3/7)|H|!)")
    return r


def probe_2_coupled_linear_face_sets():
    print("\n=== PROBE 2: COUPLED (NON-PRODUCT) LINEAR FACE SETS K = (3D)^perp IN M_n(C_7) ===", flush=True)
    # 1. n = 3: D = <(1,2,3)> (reference calibration: |K|=49, 7 C_7, alpha=21)
    # 2. n = 6, k = 2 (|D|=49, |K|=2401, th_bar^6 / 49 = 1.80043 -> d_bar_W = 0.80043!)
    # Compare product D_prod = <(1,2,3,0,0,0), (0,0,0,1,2,3)> vs COUPLED [6, 2]_7 codes in I_lin(C_7_bar^6)!
    def is_valid_D_lin(G_mat):
        """Check every nonzero codeword of D = rowspace(G_mat) has SOME coord in {1, 6} (IS of C_7_bar^n)."""
        k, n = G_mat.shape
        for c in product(range(7), repeat=k):
            if all(x == 0 for x in c):
                continue
            w = (np.array(c, dtype=np.int64) @ G_mat) % 7
            if not np.any((w == 1) | (w == 6)):
                return False
        return True

    def annihilator_points(G_mat):
        """Return all points in K = (3D)^perp <= Z_7^n (exact face set!)."""
        k, n = G_mat.shape
        H3 = (3 * G_mat) % 7  # parity check for K
        pts = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
        syn = (pts @ H3.T) % 7
        mask = np.all(syn == 0, axis=1)
        return pts[mask]

    # Product D_prod for n=6, k=2
    G_prod = np.array([[1, 2, 3, 0, 0, 0], [0, 0, 0, 1, 2, 3]], dtype=np.int64)
    assert is_valid_D_lin(G_prod)
    K_prod = annihilator_points(G_prod)
    r_prod = exact_clean_subset_cpsat(K_prod, time_limit=6.0)
    print(f"  [n=6 PROD H+H] |K|={r_prod['M']} | d_bar={r_prod['d_bar']}, d_bar_W={r_prod['d_bar_W']:.6f} (exact {TH_BAR_C7**6/49 - 1:.6f}) | wts={r_prod['wt_hist_undir']} | comps={r_prod['n_comps']} (top={r_prod['top_comp_sizes'][:3]}) | alpha={r_prod['alpha']} (opt={r_prod['all_opt']}, rate={r_prod['clean_rate']:.5f})")

    # Search for COUPLED [6, 2]_7 codes maximizing min conflict weight / alpha(G[K])!
    rng = np.random.default_rng(3403)
    # Build random coupled 2x6 matrices with first row = [1,2,3,a,b,c] and second row = [d,e,f,1,2,3] or fully random!
    found_coupled = []
    seen_sigs = set()
    for trial in range(15000):
        if trial < 5000:
            G = np.array([
                [1, 2, 3, int(rng.integers(0, 7)), int(rng.integers(0, 7)), int(rng.integers(0, 7))],
                [int(rng.integers(0, 7)), int(rng.integers(0, 7)), int(rng.integers(0, 7)), 1, 2, 3],
            ], dtype=np.int64)
        else:
            G = rng.integers(0, 7, size=(2, 6), dtype=np.int64)
        if gf7_rref_rank(G)[0] < 2:
            continue
        if not is_valid_D_lin(G):
            continue
        # Fast conflict vector count on K = (3D)^perp without full 7^6 enumeration:
        # Check all 3^6 = 729 ternary vectors v in {0, 1, 6}^6 satisfying (3G) v = 0 mod 7!
        # (Wait: precompute ternary array once outside loop!)
        found_coupled.append(G)
        if len(found_coupled) >= 40:
            break

    # Precompute ternary vectors in {0, 1, 6}^6
    T6 = np.array(list(product([0, 1, 6], repeat=6)), dtype=np.int64)
    T6_wt = np.sum(T6 != 0, axis=1)
    nz6 = T6_wt > 0
    T6_nz = T6[nz6]; T6_wt_nz = T6_wt[nz6]

    distinct_topos = []
    for G in found_coupled:
        H3 = (3 * G) % 7
        syn = (T6_nz @ H3.T) % 7
        gam = T6_nz[np.all(syn == 0, axis=1)]
        gwts = T6_wt_nz[np.all(syn == 0, axis=1)]
        w_hist = tuple(sorted((int(w), int(np.sum(gwts == w))) for w in set(gwts.tolist())))
        rk_L, _ = gf7_rref_rank(gam) if len(gam) > 0 else (0, None)
        sig = (len(gam), rk_L, w_hist)
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            distinct_topos.append((int(np.min(gwts)), len(gam), rk_L, w_hist, G))

    distinct_topos.sort(key=lambda x: (-x[0], x[1]))
    print(f"  Found {len(found_coupled)} valid [6,2]_7 face codes across {len(distinct_topos)} distinct conflict topologies! Testing top 6:", flush=True)
    for wmin, deg, rkL, whist, G in distinct_topos[:6]:
        K = annihilator_points(G)
        # Note: Cay(L_K, Gamma_K) has size 7^rkL! Solve on ONE component of size 7^rkL if rkL <= 3, else full CP-SAT!
        if rkL <= 3:
            # Exact solve on single component (size <= 343) -> multiply by 7^(4 - rkL)!!
            syn_all = (T6_nz @ ((3 * G) % 7).T) % 7
            gam = T6_nz[np.all(syn_all == 0, axis=1)]
            # Build exact L_K of size 7^rkL
            _, basis = gf7_rref_rank(gam)
            L_pts = np.array([(np.array(c, dtype=np.int64) @ basis) % 7 for c in product(range(7), repeat=rkL)], dtype=np.int64)
            rc = exact_clean_subset_cpsat(L_pts, time_limit=6.0)
            mult = 7 ** (4 - rkL)
            tot_a = rc["alpha"] * mult
            tot_ub = rc["ub"] * mult
            rate = tot_a ** (1.0 / 6.0)
            print(f"    [COUPLED w_min={wmin} deg={deg:2d} rkL={rkL}] whist={dict(whist)} | comp_sz={7**rkL:3d} -> alpha_comp={rc['alpha']:3d} (ub={rc['ub']}, opt={rc['all_opt']}) => EXACT alpha(K)={tot_a:4d} (rate={rate:.5f} vs prod 490={490**(1/6):.5f}!)", flush=True)
        else:
            # rkL == 4 (single connected component of 2401 vertices!) -> check linear homomorphism to C_7 FIRST!
            syn_all = (T6_nz @ ((3 * G) % 7).T) % 7
            gam = T6_nz[np.all(syn_all == 0, axis=1)]
            # Check if ANY l in F_7^6 maps gam into {1, 6} (giving EXACT (3/7)*2401 = 1029 by Thm T34-3.1!)
            # Actually work on L_K basis (4D -> 7^4 = 2401 vectors, instant!)
            _, basis = gf7_rref_rank(gam)
            # Express gam in basis coordinates
            # Solve c @ basis = g mod 7 for each g in gam (only 10-16 vectors!)
            # Find pivot cols of basis (rref!)
            pivs = [int(np.argmax(basis[i] != 0)) for i in range(4)]
            gam_c = gam[:, pivs] % 7
            hom_l = None
            for lv in product(range(7), repeat=4):
                if all(x == 0 for x in lv):
                    continue
                vals_l = (gam_c @ np.array(lv, dtype=np.int64)) % 7
                if np.all((vals_l == 1) | (vals_l == 6)):
                    hom_l = lv
                    break
            if hom_l is not None:
                # Build exact 1029-vertex IS and pairwise verify!
                K_c = K[:, pivs] % 7
                sel = np.isin((K_c @ np.array(hom_l, dtype=np.int64)) % 7, [0, 2, 4])
                I_1029 = K[sel]
                assert len(I_1029) == 1029 and verify_is_c7(I_1029)
                print(f"    [COUPLED w_min={wmin} deg={deg:2d} rkL={rkL}] whist={dict(whist)} | EXACT C_7-HOMOMORPHISM l={hom_l} => PROVED EXACT alpha(K)=1029 = (3/7)*2401 (rate={1029**(1/6):.5f}, G={G.tolist()})!", flush=True)
            else:
                rc = exact_clean_subset_cpsat(K, time_limit=8.0)
                print(f"    [COUPLED w_min={wmin} deg={deg:2d} rkL={rkL}] whist={dict(whist)} | NO C_7-hom | 1 comp 2401v -> alpha(K)>={rc['alpha']:4d} (ub={rc['ub']}, opt={rc['all_opt']}, rate={rc['clean_rate']:.5f})", flush=True)


def probe_3_nonlinear_c7bar_fourier_quasicrystals():
    print("\n=== PROBE 3: NONLINEAR FOURIER-DUAL QUASICRYSTALS FROM CERTIFIED C_7_bar CHAMPIONS ===", flush=True)
    # 3A: d = 4 nonlinear C_7_bar champion M = 17!
    with open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/witness_wb_c2_c7c_d4_M17.json") as f:
        om4 = np.array(json.load(f)["vertices"], dtype=np.int64) % 7
    assert len(om4) == 17 and verify_is_c7bar(om4), "d=4 M17 failed C_7_bar IS check!"
    n = 4; N = 7 ** n
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    W4 = (3 * om4) % 7
    ind = np.zeros(N, dtype=np.float64)
    ind[W4 @ p7] = 1.0
    fW = np.fft.fftn(ind.reshape((7,) * n)).ravel()
    x_psi = (fW.real ** 2 + fW.imag ** 2) / (N * len(om4))
    # Verify exact M_4 membership!
    freqs = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
    lam1 = np.array([1.0 + 2.0 * U1_C7 * math.cos(2 * math.pi * k / 7.0) for k in range(7)])
    lam_u1 = np.prod(lam1[freqs], axis=1)
    fx = np.fft.fftn(x_psi.reshape((7,) * n)).ravel()
    F_u1 = float(np.sum(lam_u1 * (fx.real ** 2 + fx.imag ** 2)) / N)
    face_err = abs(F_u1 - TH_C7 ** (-n)) / (TH_C7 ** (-n))
    a0_th = float(np.dot(x_psi, x_psi)) * (TH_C7 ** n)
    print(f"  [d=4 M=17 C_7_bar] verified IS! x_psi in M_4 (err={face_err:.2e}), max_x*th^4={np.max(x_psi)*TH_C7**4:.4f} (=17/th_bar^4={17/TH_BAR_C7**4:.4f}), a0*th^4={a0_th:.4f}")

    # Sweep top-M super-level sets S_tau of x_psi AND compare vs matched-M G0 random sets!
    order = np.argsort(-x_psi)
    rng = np.random.default_rng(3404)
    for M in [115, 130, 150, 180, 220, 300]:
        S_pts = freqs[order[:M]]
        rec = exact_clean_subset_cpsat(S_pts, time_limit=6.0)
        # Matched-M G0 random set control (average of 3 draws)
        g0_alphas, g0_dW, g0_d = [], [], []
        for _ in range(3):
            ridx = rng.choice(N, size=M, replace=False)
            rg0 = exact_clean_subset_cpsat(freqs[ridx], time_limit=4.0)
            g0_alphas.append(rg0["alpha"]); g0_dW.append(rg0["d_bar_W"]); g0_d.append(rg0["d_bar"])
        print(f"    [d=4 TOP M={M:3d}] S_tau: d_bar={rec['d_bar']:5.2f}, d_bar_W={rec['d_bar_W']:.4f}, comps={rec['n_comps']:3d} (top={rec['top_comp_sizes'][:3]}), EXACT alpha={rec['alpha']:3d} (opt={rec['all_opt']}, rate={rec['clean_rate']:.5f}) | G0 ctrl: d_bar={np.mean(g0_d):5.2f}, d_bar_W={np.mean(g0_dW):.4f}, alpha={np.mean(g0_alphas):5.1f} (rate={np.mean(g0_alphas)**0.25:.5f})", flush=True)

    # 3B: d = 6 nonlinear C_7_bar champion M = 73!
    with open("/home/callard/shannon/research/02_discovery_stages/stage20/engines/witness_c1_c7c_d6_M73_lifted.json") as f:
        d6 = json.load(f)
    om6 = np.array([v[1] for v in d6["vertices"]], dtype=np.int64) % 7
    assert len(om6) == 73 and verify_is_c7bar(om6), "d=6 M73 failed C_7_bar IS check!"
    n = 6; N6 = 7 ** 6
    p7_6 = 7 ** np.arange(5, -1, -1, dtype=np.int64)
    W6 = (3 * om6) % 7
    ind6 = np.zeros(N6, dtype=np.float64)
    ind6[W6 @ p7_6] = 1.0
    fW6 = np.fft.fftn(ind6.reshape((7,) * 6)).ravel()
    x_psi6 = (fW6.real ** 2 + fW6.imag ** 2) / (N6 * 73.0)
    a0_th6 = float(np.dot(x_psi6, x_psi6)) * (TH_C7 ** 6)
    print(f"  [d=6 M=73 C_7_bar] verified IS! max_x*th^6={np.max(x_psi6)*TH_C7**6:.4f} (=73/th_bar^6={73/TH_BAR_C7**6:.4f}), a0*th^6={a0_th6:.4f} (vs linear 49/th_bar^6={49/TH_BAR_C7**6:.4f})")
    ord6 = np.argsort(-x_psi6)
    # Decode indices to 6-tuples cleanly
    def idx_to_vec6(idxs):
        arr = np.asarray(idxs, dtype=np.int64)
        out = np.zeros((len(arr), 6), dtype=np.int64)
        tmp = arr.copy()
        for j in range(5, -1, -1):
            out[:, j] = tmp % 7; tmp //= 7
        return out
    for M in [1100, 1400, 1800]:
        S6 = idx_to_vec6(ord6[:M])
        # Compute exact d_bar, d_bar_W, and fast greedy + short CP-SAT clean!
        diffs = (S6[:, None, :] - S6[None, :, :]) % 7
        adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        np.fill_diagonal(adj, False)
        wts = np.sum(diffs != 0, axis=2)
        ei, ej = np.where(np.triu(adj, 1))
        d_bar = 2.0 * len(ei) / M
        d_bar_W = float(2.0 * np.sum(U1_C7 ** wts[ei, ej]) / M) if len(ei) > 0 else 0.0
        # Fast min-degree greedy IS inside S6!
        degs = adj.sum(axis=1).astype(np.int64)
        alive = np.ones(M, dtype=bool)
        I_gr = []
        while np.any(alive):
            cands = np.where(alive)[0]
            v = cands[int(np.argmin(degs[cands]))]
            I_gr.append(int(v))
            kill = np.where(alive & (adj[v] | (np.arange(M) == v)))[0]
            alive[kill] = False
            if np.any(alive):
                degs[alive] -= adj[alive][:, kill].sum(axis=1)
        assert verify_is_c7(S6[I_gr])
        # Compare vs G0 random set of size M in Z_7^6!
        ridx = rng.choice(N6, size=M, replace=False)
        G6 = idx_to_vec6(ridx)
        dg = (G6[:, None, :] - G6[None, :, :]) % 7
        ag = np.all((dg == 0) | (dg == 1) | (dg == 6), axis=2)
        np.fill_diagonal(ag, False)
        gi, gj = np.where(np.triu(ag, 1))
        gd_bar = 2.0 * len(gi) / M
        gd_bar_W = float(2.0 * np.sum(U1_C7 ** np.sum(dg != 0, axis=2)[gi, gj]) / M) if len(gi) > 0 else 0.0
        print(f"    [d=6 TOP M={M:4d}] S_tau: d_bar={d_bar:6.2f}, d_bar_W={d_bar_W:.4f}, greedy_IS={len(I_gr):4d} (rate={len(I_gr)**(1/6):.5f}, clean={len(I_gr)/M:.4f}) | G0: d_bar={gd_bar:6.2f}, d_bar_W={gd_bar_W:.4f}", flush=True)


def probe_4_quadratic_noncayley_near_face():
    print("\n=== PROBE 4: NON-CAYLEY QUADRATIC-FORM LEVEL SETS S_Q ON Z_7^3 & Z_7^4 ===", flush=True)
    # Test S_Q = {v in Z_7^3 : Q(v) == 0 mod 7} (size ~49, same as R33-1 K!) on Z_7^3
    # and S_Q = {v in Z_7^4 : Q(v) in {0}} (size ~343) on Z_7^4!
    rng = np.random.default_rng(3405)
    for n, target_size in [(3, 49), (4, 343)]:
        freqs = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
        best = None
        for tr in range(400):
            # Random symmetric matrix M + linear b mod 7
            R = rng.integers(0, 7, size=(n, n))
            Qmat = (R + R.T) % 7
            bvec = rng.integers(0, 7, size=n)
            # Evaluate Q(v) = (v^T Q v + b^T v) mod 7
            qv = (np.einsum("ij,jk,ik->i", freqs, Qmat, freqs) + freqs @ bvec) % 7
            S_pts = freqs[qv == 0]
            if len(S_pts) < int(0.8 * target_size):
                continue
            # Fast d_bar_W filter
            diffs = (S_pts[:, None, :] - S_pts[None, :, :]) % 7
            adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
            np.fill_diagonal(adj, False)
            ei, ej = np.where(np.triu(adj, 1))
            d_bar = 2.0 * len(ei) / len(S_pts)
            d_bar_W = float(2.0 * np.sum(U1_C7 ** np.sum(diffs != 0, axis=2)[ei, ej]) / len(S_pts)) if len(ei) > 0 else 0.0
            score = len(S_pts) / (1.0 + d_bar_W)
            if best is None or score > best[0]:
                best = (score, d_bar, d_bar_W, S_pts)
        rec = exact_clean_subset_cpsat(best[3], time_limit=8.0)
        print(f"  [QUAD Z_7^{n} best of 400] |S_Q|={rec['M']:3d} | d_bar={rec['d_bar']:5.2f}, d_bar_W={rec['d_bar_W']:.4f}, th^n*g={rec['face_ratio_th_g']:.4f} | comps={rec['n_comps']} (top={rec['top_comp_sizes'][:3]}) | alpha={rec['alpha']:3d} (ub={rec['ub']}, opt={rec['all_opt']}, rate={rec['clean_rate']:.5f}, clean={rec['clean_ratio']:.4f})", flush=True)


def probe_5_delsarte_l2_n3_check():
    print("\n=== PROBE 5: CAN NON-SUBGROUP x IN M_3(C_7) BEAT R33-1's a_0*th^3 = 0.745251? ===", flush=True)
    # Build exact M_3(C_7) equalities and run Frank-Wolfe vertex LP ascent seeded FROM:
    # (a) R33-1 annihilator x_K (a_0*th^3 = 0.745251), (b) perturbed x_K, (c) nonlinear Omega_3 wavefunctions!
    from scipy.optimize import linprog
    n = 3; N = 343
    freqs = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    p7 = np.array([49, 7, 1], dtype=np.int64)
    in_face = (np.arange(N) == 0) | np.any((freqs == 3) | (freqs == 4), axis=1)
    nf_idx = np.where(~in_face)[0]
    nf_vecs = freqs[nf_idx]
    nf_canon = nf_vecs[nf_idx < (((-nf_vecs) % 7) @ p7)]
    angles = 2.0 * np.pi * ((nf_canon @ freqs.T) % 7) / 7.0
    A_eq = np.vstack([np.ones((1, N)), np.cos(angles), np.sin(angles)])
    b_eq = np.zeros(len(A_eq)); b_eq[0] = 1.0

    # Exact R33-1 seed: K = (3<(1,2,3)>)^perp = <(3,6,2)>^perp
    mask_K = ((freqs @ np.array([3, 6, 2])) % 7) == 0
    x_K = np.where(mask_K, 1.0 / 49.0, 0.0)
    assert np.max(np.abs(A_eq @ x_K - b_eq)) < 1e-13
    best_a0 = float(np.dot(x_K, x_K))
    rng = np.random.default_rng(3406)
    best_x = x_K.copy()
    for tr in range(40):
        c = -(x_K + 0.01 * rng.standard_normal(N)) if tr < 20 else rng.standard_normal(N)
        r0 = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not r0.success:
            continue
        x = np.maximum(r0.x, 0.0)
        assert np.max(np.abs(A_eq @ x - b_eq)) < 1e-9
        for _ in range(15):
            r = linprog(-x, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not r.success:
                break
            xn = np.maximum(r.x, 0.0)
            if float(np.dot(xn, xn)) <= float(np.dot(x, x)) + 1e-12:
                break
            x = xn
        assert np.max(np.abs(A_eq @ x - b_eq)) < 1e-9
        v = float(np.dot(x, x))
        if v > best_a0 + 1e-9:
            best_a0 = v; best_x = x.copy()
    print(f"  R33-1 x_K exact: a0*th^3 = {float(np.dot(x_K,x_K))*TH_C7**3:.6f} (7^3*a0 = 7.000000)")
    print(f"  Best perturbed-FW on M_3 (25 starts): a0*th^3 = {best_a0*TH_C7**3:.6f} (7^3*a0 = {best_a0*343:.6f}, supp={int(np.sum(best_x>1e-9))})", flush=True)


def probe_6_coupled_n9_face_sets():
    print("\n=== PROBE 6: COUPLED [9, 3]_7 FACE CODES K=(3D)^perp (|K|=7^6=117649, d_bar_W=1.4177) ===", flush=True)
    # Build coupled 3x9 generator matrices D in I_lin(C_7_bar^9) by perturbing block-diagonal H+H+H!
    # Check ALL 3^9 - 1 = 19,682 ternary vectors for exact conflict set Gamma_K!
    T9 = np.array(list(product([0, 1, 6], repeat=9)), dtype=np.int64)
    T9_wt = np.sum(T9 != 0, axis=1)
    nz9 = T9_wt > 0
    T9_nz = T9[nz9]; T9_wt_nz = T9_wt[nz9]
    coeffs3 = np.array([c for c in product(range(7), repeat=3) if any(x != 0 for x in c)], dtype=np.int64)

    def is_valid_D9(G):
        W = (coeffs3 @ G) % 7
        return bool(np.all(np.any((W == 1) | (W == 6), axis=1)))

    # Reference product H + H + H:
    G_p9 = np.array([
        [1, 2, 3, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 2, 3, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 2, 3],
    ], dtype=np.int64)
    assert is_valid_D9(G_p9)
    # Sample coupled 3x9 codes by mixing rows / perturbing off-blocks!
    rng = np.random.default_rng(3409)
    best_codes = []
    seen = set()
    # Include block-coupled [6,2] + [3,1] and fully 3-block coupled codes!
    for tr in range(8000):
        G = G_p9.copy()
        # Inject 2 to 6 random off-diagonal couplings
        n_mut = int(rng.integers(1, 8))
        for _ in range(n_mut):
            r = int(rng.integers(0, 3))
            c = int(rng.integers(0, 9))
            G[r, c] = int(rng.integers(0, 7))
        if not is_valid_D9(G):
            continue
        H3 = (3 * G) % 7
        syn = (T9_nz @ H3.T) % 7
        mask = np.all(syn == 0, axis=1)
        gam = T9_nz[mask]
        gwts = T9_wt_nz[mask]
        # Verify exact Opus identity 1 + d_bar_W == th_bar^9 / 343!
        dW = float(np.sum(U1_C7 ** gwts))
        assert abs((1.0 + dW) - (TH_BAR_C7 ** 9) / 343.0) < 1e-8
        wmin = int(np.min(gwts))
        deg = len(gam)
        rk, basis = gf7_rref_rank(gam)
        sig = (wmin, deg, rk)
        if sig not in seen:
            seen.add(sig)
            best_codes.append((wmin, deg, rk, {int(w): int(np.sum(gwts == w)) for w in sorted(set(gwts.tolist()))}, G, gam, basis))
    best_codes.sort(key=lambda x: (-x[0], x[1]))
    print(f"  Found {len(best_codes)} distinct coupled [9,3]_7 face topologies (exact d_bar_W = {TH_BAR_C7**9/343 - 1:.6f})!")
    for wmin, deg, rk, whist, G, gam, basis in best_codes[:6]:
        # Test whether a 2D quotient phi: K -> F_7^2 (49 vertices!) yields a sparse Cayley graph with alpha >= 18!
        # Wait: if rk <= 3, solve exact alpha(Cay(L_K, Gamma_K)) directly; if rk >= 4, sample 300 random 2D projections phi: F_7^rk -> F_7^2 avoiding 0!
        pivs = [int(np.argmax(basis[i] != 0)) for i in range(rk)]
        gam_c = gam[:, pivs] % 7  # (deg, rk)
        if rk <= 3:
            L_pts = np.array([(np.array(c, dtype=np.int64) @ basis) % 7 for c in product(range(7), repeat=rk)], dtype=np.int64)
            rc = exact_clean_subset_cpsat(L_pts, time_limit=5.0)
            tot_a = rc["alpha"] * (7 ** (6 - rk))
            print(f"    [n=9 w_min={wmin} deg={deg:2d} rkL={rk}] whist={whist} | EXACT alpha(K)={tot_a:5d} (rate={tot_a**(1/9):.5f})", flush=True)
        else:
            # Find best 2D quotient projection P (rk x 2) with (gam_c @ P) mod 7 != (0,0) for all conflicts!
            best_q2 = (0, 99, None)
            for _ in range(1500):
                P = rng.integers(0, 7, size=(rk, 2))
                img = (gam_c @ P) % 7
                if np.any(np.all(img == 0, axis=1)):
                    continue
                # Deduplicate image generators in F_7^2!
                gens = sorted({(int(r[0]), int(r[1])) for r in img})
                if len(gens) < best_q2[1]:
                    # Quick exact alpha of 49-vertex Cayley graph Cay(F_7^2, gens)!
                    model = cp_model.CpModel()
                    y = [model.NewBoolVar(f"y{i}") for i in range(49)]
                    for u in range(49):
                        ux, uy = u // 7, u % 7
                        for gx, gy in gens:
                            v = ((ux + gx) % 7) * 7 + ((uy + gy) % 7)
                            if u < v:
                                model.Add(y[u] + y[v] <= 1)
                    model.Maximize(sum(y))
                    sv = cp_model.CpSolver(); sv.parameters.num_search_workers = 4; sv.parameters.max_time_in_seconds = 1.0
                    sv.Solve(model)
                    a49 = int(round(sv.ObjectiveValue()))
                    if a49 > best_q2[0] or (a49 == best_q2[0] and len(gens) < best_q2[1]):
                        best_q2 = (a49, len(gens), gens)
            a_tot = best_q2[0] * (7 ** 4)
            rate = a_tot ** (1.0 / 9.0) if a_tot > 0 else 0.0
            print(f"    [n=9 w_min={wmin} deg={deg:2d} rkL={rk}] whist={whist} | best 2D-quotient alpha_49={best_q2[0]:2d} (|gens|={best_q2[1]:2d}) => alpha(K)>={a_tot:5d} (rate={rate:.5f} vs prod 33*7^3={33*343} [{(33*343)**(1/9):.5f}])", flush=True)


def main():
    t0 = time.time()
    probe_1_w2_23_14_conflict_topology()
    probe_2_coupled_linear_face_sets()
    probe_3_nonlinear_c7bar_fourier_quasicrystals()
    probe_4_quadratic_noncayley_near_face()
    probe_5_delsarte_l2_n3_check()
    probe_6_coupled_n9_face_sets()
    print(f"\nALL 6 BEAT-1 TRACK 34-T3 PROBES FINISHED IN {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
