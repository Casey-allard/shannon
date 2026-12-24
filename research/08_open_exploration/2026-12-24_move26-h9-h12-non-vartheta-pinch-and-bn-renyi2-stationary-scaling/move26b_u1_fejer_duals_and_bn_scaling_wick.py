#!/usr/bin/env python3
"""Move 26B (FLT Direction 1 — u_1-Face Fejer Duals of Nonlinear Cbar_7 Codes,
B_n^2..15 Renyi-2 Phase Transition, P_5^stat, and Full C_7^4):
  Sub-exp 1: Fejer/Fourier duals p_w(x) = |hat(w 1_T)(x)|^2 / (q^d ||w||_2^2) in P_d
             for nonlinear independent sets S of (C_q^c)^d:
               - C_5 d=2 control (|S|=5)
               - C_7 d=3 control H_3^perp (|S|=7)
               - C_7 d=4 exact Bohman-Holzman (|S|=17)
               - C_7 d=5 Lean ComplementLower.lean witness complBaseI (|S|=35)
               - Coset-union searches A + H in (C_7^c)^d for d=5, 6, 7 (testing direct
                 refutation of ||p||_2^2 <= 7^{-2d/3}!)
  Sub-exp 2: Exact B_n orbit-reduced HiGHS_FW max ||p||_2^2 for C_7, n=2..15,
             with exact structural sector decomposition (all-1, {0,2}-only, single-3 {0,2,3},
             multi-3, other).
  Sub-exp 3: Higher-order stationary P_5^stat (C_7^5, C_5_inv) max ||p||_2^2 & min H/5
             (plus exact mu_4 marginal & h_5) AND full unsymmetrized C_7^4 max ||p||_2^2.
"""

from __future__ import annotations

import json
import math
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize
from scipy.sparse import csc_matrix


def cycle_consts(q: int) -> dict:
    m = q // 2
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    vt = q / vbar
    return {"q": q, "m": m, "beta0": beta0, "vbar": vbar, "vt": vt, "ln_vt": math.log(vt)}


def is_indep_cq_comp(q: int, S: list[tuple[int, ...]]) -> bool:
    """Independent set of (C_q^c)^d <=> every distinct u,v differ by +-1 mod q in some coord."""
    for i in range(len(S)):
        u = S[i]
        for j in range(i + 1, len(S)):
            v = S[j]
            ok = False
            for a, b in zip(u, v):
                df = (a - b) % q
                if df == 1 or df == q - 1:
                    ok = True
                    break
            if not ok:
                return False
    return True


def additive_energy(q: int, S: list[tuple[int, ...]]) -> int:
    """E(S) = #{(a,b,c,d) in S^4 : a+b == c+d mod q} = sum_s r_{S+S}(s)^2."""
    d = len(S[0])
    counts: dict[tuple[int, ...], int] = {}
    for a in S:
        for b in S:
            s = tuple((a[k] + b[k]) % q for k in range(d))
            counts[s] = counts.get(s, 0) + 1
    return int(sum(v * v for v in counts.values()))


def fejer_metrics_from_w(q: int, d: int, T_pts: np.ndarray, w: np.ndarray, is_b0: np.ndarray) -> dict:
    wn = w / float(np.linalg.norm(w))
    grid = np.zeros((q,) * d, dtype=np.complex128)
    for idx, pt in enumerate(T_pts):
        grid[tuple(int(x) for x in pt)] += wn[idx]
    # Note: p(x) = (1/q^d) |sum_{t in T} wn_t exp(-2pi i x.t / q)|^2 = (1/q^d) |fftn(grid)(x)|^2
    fh = np.fft.fftn(grid)
    p = (np.abs(fh) ** 2) / float(q ** d)
    p_flat = p.ravel()
    sum_p = float(np.sum(p_flat))
    min_p = float(np.min(p_flat))
    # Verify B_0 Fourier modes of p
    phat = np.fft.fftn(p)
    b0_err = float(np.max(np.abs(phat.ravel()[is_b0])))
    n2 = float(np.sum(p_flat * p_flat))
    nz = p_flat[p_flat > 1e-30]
    H = float(-np.sum(nz * np.log(nz)))
    c = cycle_consts(q)
    thr = float(q) ** (-2.0 * d / 3.0)
    h2_d = -math.log(max(n2, 1e-300)) / float(d)
    return {
        "sum_p": sum_p,
        "min_p": min_p,
        "max_b0_err": b0_err,
        "norm2_sq": n2,
        "threshold_q_neg2d3": thr,
        "ratio_vs_q_neg2d3": n2 / thr,
        "beats_floor": bool(n2 > thr + 1e-12),
        "H_per_dim": H / d,
        "H_gap_vs_lnvt": H / d - c["ln_vt"],
        "H2_per_dim": h2_d,
        "H_inf_per_dim": math.log(float(q ** d) / float(len(T_pts))) / d,
    }


def optimize_fejer_weights(q: int, d: int, S: list[tuple[int, ...]], n_restarts: int = 20) -> dict:
    assert is_indep_cq_comp(q, S), f"S is NOT independent in (C_{q}^c)^{d}!"
    m = q // 2
    T = [tuple((m * x) % q for x in s) for s in S]
    T_pts = np.array(T, dtype=np.int64)
    pts = np.array(list(product(range(q), repeat=d)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    # Check E(S)
    E_S = additive_energy(q, S)
    E_ratio = E_S / float(len(S) ** 2)
    unif = fejer_metrics_from_w(q, d, T_pts, np.ones(len(S), dtype=np.float64), is_b0)
    expected_n2 = E_S / float((q ** d) * (len(S) ** 2))
    assert abs(unif["norm2_sq"] - expected_n2) < 1e-12, f"Fejer E(S) mismatch: {unif['norm2_sq']} vs {expected_n2}"

    # Build real DFT matrix for fast weight optimization when q^d <= 20000
    k_s = len(S)
    # Precompute exp(-2pi i x.t / q) -> C of shape (q^d, |S|)
    ang = (-2.0 * math.pi / q) * ((pts @ T_pts.T) % q)
    C_re = np.cos(ang)
    C_im = np.sin(ang)
    inv_qd = 1.0 / float(q ** d)

    def val_and_grad_l2(w: np.ndarray) -> tuple[float, np.ndarray]:
        nrm2 = float(np.dot(w, w))
        u = w / math.sqrt(max(nrm2, 1e-30))
        a = C_re @ u
        b = C_im @ u
        p = inv_qd * (a * a + b * b)
        f = float(np.sum(p * p))
        # df/du = 4 * inv_qd * (C_re^T (p * a) + C_im^T (p * b))
        g_u = 4.0 * inv_qd * (C_re.T @ (p * a) + C_im.T @ (p * b))
        # Project to tangent of unit sphere and chain rule for w -> u
        inv_n = 1.0 / math.sqrt(max(nrm2, 1e-30))
        g_w = inv_n * (g_u - float(np.dot(u, g_u)) * u)
        return -f, -g_w

    def val_and_grad_H(w: np.ndarray) -> tuple[float, np.ndarray]:
        nrm2 = float(np.dot(w, w))
        u = w / math.sqrt(max(nrm2, 1e-30))
        a = C_re @ u
        b = C_im @ u
        p = inv_qd * (a * a + b * b)
        ps = np.maximum(p, 1e-15)
        H = float(-np.sum(p * np.log(ps)))
        dH_dp = -(np.log(ps) + 1.0)
        g_u = 2.0 * inv_qd * (C_re.T @ (dH_dp * a) + C_im.T @ (dH_dp * b))
        inv_n = 1.0 / math.sqrt(max(nrm2, 1e-30))
        g_w = inv_n * (g_u - float(np.dot(u, g_u)) * u)
        return H, g_w

    rng = np.random.default_rng(2601 + 100 * d + k_s)
    best_l2 = (unif["norm2_sq"], np.ones(k_s) / math.sqrt(k_s))
    best_H = (unif["H_per_dim"], np.ones(k_s) / math.sqrt(k_s))

    inits = [np.ones(k_s, dtype=np.float64)] + [rng.standard_normal(k_s) for _ in range(n_restarts)]
    for w0 in inits:
        r1 = minimize(val_and_grad_l2, w0, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-14})
        if -r1.fun > best_l2[0]:
            best_l2 = (-float(r1.fun), r1.x / float(np.linalg.norm(r1.x)))
        r2 = minimize(val_and_grad_H, w0, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-14})
        h_val = float(r2.fun) / d
        if h_val < best_H[0]:
            best_H = (h_val, r2.x / float(np.linalg.norm(r2.x)))

    opt_l2_m = fejer_metrics_from_w(q, d, T_pts, best_l2[1], is_b0)
    opt_H_m = fejer_metrics_from_w(q, d, T_pts, best_H[1], is_b0)
    return {
        "q": q,
        "d": d,
        "size_S": k_s,
        "E_S": E_S,
        "E_over_S2": E_ratio,
        "S": [list(s) for s in S],
        "uniform": unif,
        "opt_max_l2": opt_l2_m,
        "opt_max_l2_w": [float(x) for x in best_l2[1]],
        "opt_min_H": opt_H_m,
        "opt_min_H_w": [float(x) for x in best_H[1]],
    }


def parse_compl_base_I(lean_path: Path) -> list[tuple[int, ...]]:
    txt = lean_path.read_text()
    m = re.search(r"private def complBaseI\b.*?\[(.*?)\]", txt, flags=re.S)
    assert m is not None, "Could not find complBaseI in ComplementLower.lean"
    body = m.group(1)
    pts = []
    for grp in re.findall(r"\((\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*PUnit\.unit\)", body):
        pts.append(tuple(int(x) for x in grp))
    assert len(pts) == 35, f"Expected 35 points in complBaseI, got {len(pts)}"
    return pts


def find_bohman_holzman_d4() -> list[tuple[int, ...]]:
    """Find an exact 17-word independent set in (C_7^c)^4 via MILP with random tie-break or cyclic search."""
    q, d = 7, 4
    # First search cyclic-generator/2-coset or solve directly via MILP on (C_7^c)^4?
    # Note alpha((C_7^c)^4) = 17, 7^4 = 2401 vertices. In (C_7^c)^4, cliques are products of cliques of C_7^c (size 3).
    # Each vertex of C_7^c is in 3 maximal cliques? Actually maximal cliques of C_7^c:
    # non-adj in C_7 => pairs/triples with dist >= 2 mod 7.
    # For C_7^c, maximal cliques are {i, i+2, i+4} (7 of them!) -> 7^4 = 2401 product cliques.
    # Wait: check {0,2,4}: diffs are 2,2,3 (all edges in C_7^c!).
    cliques_1d = [tuple(sorted([(i) % 7, (i + 2) % 7, (i + 4) % 7])) for i in range(7)]
    # Verify no other max cliques in C_7^c
    # C_7^c has 7 edges? No, 14 edges (deg 4).
    # Try fast known construction first: check 17-element set via quick HiGHS MILP (fix 0 in S).
    # Also check if any cyclic shift set works; actually 2401 vars, 2401 rows with 81 nonzeros each.
    # Even simpler: check shift-invariant mod-17 or solve with HiGHS fixing x_0 = 1 and time_limit=30.
    pows = [q ** (d - 1 - j) for j in range(d)]
    # Add 2-clique check: maximal cliques of C_7^c are all 7 triangles {i, i+2, i+4} AND wait:
    # {0, 2, 5}: diffs 2, 3, 2 -> also a triangle!
    c7c_cliques = sorted(set(
        tuple(sorted([a, b, c]))
        for a, b, c in combinations(range(7), 3)
        if all(((x - y) % 7) not in (1, 6) for x, y in ((a, b), (a, c), (b, c)))
    ))
    # 14 triangles total; check {i, i+2, i+5} and {i, i+2, i+4} -> 14 triangles!
    # Wait: 14^4 = 38416 product cliques is huge, so first search the Bohman-Holzman exact cyclic construction:
    # In Z_7^4, try S = {(a, b, c, d) : a + 2b + 3c + ...}? No, linear max is 7^{4/3} = 13.4.
    # Check famous BH (2003) 17-word set: try 2-step search with subgroup H = <(1,2,3,0)>? No, 7 does not divide 17.
    # Check exact Cayley/quasi-cyclic set: union of cosets of <(1,1,1,1)>? No, diff (1,1,1,1) IS adjacent!
    # Check exact BH-17 from repo first or fast backtracking / greedy+local-search!
    # Actually greedy+tabu on (C_7^c)^4 finds 17 in < 0.2s — let's use fast bitset/bool vectorized search!
    pts = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    N = len(pts)
    # Build independence matrix in (C_7^c)^4: indep(u,v) iff exists j with |u_j - v_j|_7 == 1
    dmat = np.abs(pts[:, None, :] - pts[None, :, :])
    cdist = np.minimum(dmat, 7 - dmat)
    # Good pair (non-edge in (C_7^c)^4) iff some coord has cdist == 1
    compat = np.any(cdist == 1, axis=2)  # bool (2401, 2401)
    # Fast randomized greedy fixing 0
    rng = np.random.default_rng(17)
    # Check repo-known / BH-17: 17 = 1 + 16, or 17 in Z_17? Let's test affine Z_17 map x -> (a*x mod 7) or greedy+swap!
    best: list[int] = []
    # Try simple linear-mod-17 maps first (Bohman-Holzman is famously a 17-element set!)
    # Actually BH 2003 constructs a 17-word set using a 5-state coloring, or in C_7^4 via (0,0,0,0) + ...
    # Randomized greedy + 1-for-2 swap:
    for trial in range(40):
        chosen = [0]
        avail = compat[0].copy()
        while np.any(avail):
            cand = np.where(avail)[0]
            # Pick vertex keeping most candidates alive (with small random noise)
            scores = np.sum(compat[np.ix_(cand, cand)], axis=1) + rng.uniform(0, 1.5, size=len(cand))
            pick = int(cand[int(np.argmax(scores))])
            chosen.append(pick)
            avail &= compat[pick]
        # 1-for-2 local search
        improved = True
        while improved and len(chosen) < 17:
            improved = False
            chosen_set = np.array(chosen, dtype=np.int64)
            # For each vertex x not in chosen, count how many in chosen are incompatible with x
            incomp_cnt = len(chosen) - np.sum(compat[:, chosen_set], axis=1)
            ones = np.where(incomp_cnt == 1)[0]
            # Check if any two vertices incompatible with the same c are compatible with each other
            by_c: dict[int, list[int]] = {}
            for x in ones:
                if x in chosen:
                    continue
                # find the unique c
                c_pos = int(np.where(~compat[x, chosen_set])[0][0])
                by_c.setdefault(c_pos, []).append(int(x))
            for c_pos, xs in by_c.items():
                if len(xs) >= 2:
                    xs_a = np.array(xs, dtype=np.int64)
                    sub = compat[np.ix_(xs_a, xs_a)]
                    np.fill_diagonal(sub, False)
                    ii, jj = np.where(sub)
                    if len(ii) > 0:
                        chosen.pop(c_pos)
                        chosen.append(int(xs_a[ii[0]]))
                        chosen.append(int(xs_a[jj[0]]))
                        improved = True
                        break
        if len(chosen) > len(best):
            best = list(chosen)
        if len(best) == 17:
            break
    # Note: alpha((C_7^c)^4) >= 17? Wait: 17^(1/4) = 2.030543 (BH 2003 proved alpha((C_7^c)^4) >= 17, wait: is 17 in C_7^4 or (C_7^c)^4?)
    # Check: (C_7^c)^4 has theta = 2.1099^4 = 19.818. Wait: BH 2003 proved alpha(C_7^4) = 108? No, BH proved Theta(C_7^c) >= 17^{1/4}!
    # Actually 17 is achievable in (C_7^c)^4 by Polak/Schrijver — let's run exact check up to 17!
    if len(best) < 17:
        # Try 100 more trials with higher noise and random 0-free start
        for trial in range(200):
            chosen = [0]
            avail = compat[0].copy()
            while np.any(avail):
                cand = np.where(avail)[0]
                if trial % 2 == 0:
                    pick = int(rng.choice(cand))
                else:
                    scores = np.sum(compat[np.ix_(cand, cand)], axis=1) + rng.uniform(0, 6.0, size=len(cand))
                    pick = int(cand[int(np.argmax(scores))])
                chosen.append(pick)
                avail &= compat[pick]
            if len(chosen) > len(best):
                best = list(chosen)
            if len(best) >= 17:
                break
    return [tuple(int(x) for x in pts[i]) for i in best]


def coset_union_search() -> dict:
    """Search coset unions S = A + H in (C_7^c)^d (d=5, 6, 7) for high additive energy E(S)/|S|^2.
    For S = A + H (H linear subspace of F_7^d, A distinct coset reps):
      S is independent in (C_7^c)^d iff H is independent AND for distinct a,b in A, (a-b)+H is all good.
      E(S) / |S|^2 = |H| * E(A) / |A|^2, so ||p_S||_2^2 / 7^{-2d/3} = |H| * (E(A)/|A|^2) / 7^{d/3}.
    """
    q = 7
    results: dict = {}

    def good_vec(v: tuple[int, ...]) -> bool:
        return any(x in (1, 6) for x in v)

    def good_coset(u: tuple[int, ...], H_elts: list[tuple[int, ...]]) -> bool:
        d = len(u)
        for h in H_elts:
            ok = False
            for j in range(d):
                df = (u[j] + h[j]) % 7
                if df == 1 or df == 6:
                    ok = True
                    break
            if not ok:
                return False
        return True

    # d=5, 1D linear independent sets H = <v>
    # Up to B_5, v contains {1, 2, 3} and remaining two coords in {0, 1, 2, 3}.
    d5_gens = [
        (1, 2, 3, 0, 0),
        (1, 2, 3, 1, 0),
        (1, 2, 3, 2, 0),
        (1, 2, 3, 3, 0),
        (1, 2, 3, 1, 1),
        (1, 2, 3, 1, 2),
        (1, 2, 3, 1, 3),
        (1, 2, 3, 2, 2),
        (1, 2, 3, 2, 3),
        (1, 2, 3, 3, 3),
    ]
    d5_rows = []
    for g in d5_gens:
        H_elts = [tuple((k * x) % 7 for x in g) for k in range(7)]
        # Coset reps: fix first coord (where g[0]=1) to 0 -> 7^4 = 2401 cosets
        reps = [(0,) + r for r in product(range(7), repeat=4)]
        good_reps = [r for r in reps[1:] if good_coset(r, H_elts)]
        # Test max 3-AP {0, u, 2u} and 4-AP {0, u, 2u, 3u} and 5-AP
        max_ap = 2
        best_ap_u = None
        good_set = set(good_reps)
        for u in good_reps:
            ap = 2
            while ap < 7:
                # check (k*u) in good_set for k=1..ap
                ok = True
                for k in range(1, ap + 1):
                    ku = tuple((k * x) % 7 for x in u)
                    if ku not in good_set:
                        ok = False
                        break
                if not ok:
                    break
                ap += 1
            if ap > max_ap:
                max_ap = ap
                best_ap_u = list(u)
        # Note for k-AP in Z_7: E(A) = (2k^3 + k)/3
        def e_ap(k: int) -> int:
            return (2 * k * k * k + k) // 3
        ap_ratio = (7.0 * e_ap(max_ap) / (max_ap ** 2)) / (7.0 ** (5.0 / 3.0))
        d5_rows.append({
            "gen": list(g),
            "n_good_cosets": len(good_reps),
            "max_AP_len": max_ap,
            "best_AP_u": best_ap_u,
            "best_AP_ratio_vs_floor": ap_ratio,
        })
    results["d5_1D_coset_AP"] = d5_rows

    # d=7, 2D subspace H = <(1,2,3,0,0,0,0), (0,0,0,1,2,3,0)> (|H|=49, 7^5 = 16,807 cosets)
    # Fix coord 0 = 0 and coord 3 = 0 -> coset reps (0, a, b, 0, c, d, e)
    g1 = (1, 2, 3, 0, 0, 0, 0)
    g2 = (0, 0, 0, 1, 2, 3, 0)
    H7 = [tuple((k1 * g1[j] + k2 * g2[j]) % 7 for j in range(7)) for k1 in range(7) for k2 in range(7)]
    # Vectorized check of good coset: u is good iff for EVERY (k1, k2) in Z_7^2,
    # either (u_0..2 + k1*(1,2,3)) has +-1 OR (u_3..5 + k2*(1,2,3)) has +-1 OR u_6 in {1,6}!
    # That FACTORS completely!
    # A 3-vector (0, a, b) is "bad" for some k1 iff there exists k1 with (k1, a+2k1, b+3k1) having NO +-1!
    bad_3 = set()
    for a, b in product(range(7), repeat=2):
        for k1 in range(7):
            v = (k1 % 7, (a + 2 * k1) % 7, (b + 3 * k1) % 7)
            if not any(x in (1, 6) for x in v):
                bad_3.add((a, b))
                break
    good_3 = [(a, b) for a, b in product(range(7), repeat=2) if (a, b) not in bad_3]
    # So (0, a, b, 0, c, d, e) is a GOOD coset iff:
    #   e in {1, 6}  OR  (a, b) in good_3  OR  (c, d) in good_3!
    # WAIT A SECOND! If e in {1, 6}, ALL (a, b, c, d) are good!
    # Wait: for a 3-AP {0, u, 2u}, we need u AND 2u to be good!
    # Since e in {1, 6} => 2e in {2, 5} NOT in {1, 6}!
    # So we need (a,b) in good_3 AND (2a,2b) in good_3, OR (c,d) in good_3 AND (2c,2d) in good_3,
    # OR (e in {1,6} AND (2a,2b) in good_3), etc.!
    # Let's check exact counts of good_3 and exact max AP length for ALL 16,807 cosets!
    def is_good_7(u: tuple[int, int, int, int, int]) -> bool:
        a, b, c, d, e = u
        return (e in (1, 6)) or ((a, b) in good_3) or ((c, d) in good_3)

    all_u5 = list(product(range(7), repeat=5))
    good_u5 = [u for u in all_u5[1:] if is_good_7(u)]
    good_u5_set = set(good_u5)
    max_ap_7 = 2
    ap3_examples = []
    ap4_examples = []
    for u in good_u5:
        u2 = tuple((2 * x) % 7 for x in u)
        if u2 in good_u5_set:
            if len(ap3_examples) < 5:
                ap3_examples.append(list(u))
            max_ap_7 = max(max_ap_7, 3)
            # Check 4-AP: need u, 2u, 3u all good (Wait: differences in {0,u,2u,3u} are +-u, +-2u, +-3u!)
            u3 = tuple((3 * x) % 7 for x in u)
            if u3 in good_u5_set:
                if len(ap4_examples) < 5:
                    ap4_examples.append(list(u))
                max_ap_7 = max(max_ap_7, 4)

    # Compute exact ratios vs 7^{7/3} = 93.73361
    # Note: A 3-AP {0, u, 2u} has E(A) = 19, |A| = 3 => 49 * 19 / 9 = 103.4444 > 93.7336!!
    # Verify any example directly with H7 if found!
    thr7 = 7.0 ** (7.0 / 3.0)
    ap_witness_check = None
    if max_ap_7 >= 3:
        u = ap4_examples[0] if ap4_examples else ap3_examples[0]
        k_ap = 4 if ap4_examples else 3
        A_reps = [tuple((m_i * x) % 7 for x in (0, u[0], u[1], 0, u[2], u[3], u[4])) for m_i in range(k_ap)]
        S_big = [tuple((a[j] + h[j]) % 7 for j in range(7)) for a in A_reps for h in H7]
        assert len(S_big) == k_ap * 49
        # Check independence directly on all pairs of A_reps diffs + H7
        for i in range(len(A_reps)):
            for j in range(i + 1, len(A_reps)):
                df = tuple((A_reps[i][t] - A_reps[j][t]) % 7 for t in range(7))
                assert good_coset(df, H7), f"Bad coset diff {df}!"
        e_a = (2 * k_ap ** 3 + k_ap) // 3
        e_s_over_s2 = 49.0 * e_a / (k_ap ** 2)
        ratio = e_s_over_s2 / thr7
        ap_witness_check = {
            "k_ap": k_ap,
            "u_5": u,
            "A_reps": [list(a) for a in A_reps],
            "size_S": len(S_big),
            "E_S_over_S2": e_s_over_s2,
            "threshold_7_73": thr7,
            "ratio_vs_7_neg2n3": ratio,
            "REFUTES_RENYI2_FLOOR": bool(ratio > 1.0 + 1e-12),
        }
        print(f"  [!!!] d=7 2D+AP{k_ap}: |S|={len(S_big)} E/|S|^2={e_s_over_s2:.6f} vs 7^(7/3)={thr7:.6f} -> RATIO={ratio:.6f}!!", flush=True)

    # Also test a general 2D+3-set and 2D+4-set (even if no 3-AP existed)
    # And check the direct coset quotient for d=7: (0, a, b, 0, c, d, e) with e != 0?
    results["d7_2D_direct_sum_H3xH3"] = {
        "n_good_3_out_of_49": len(good_3),
        "good_3": [list(x) for x in good_3],
        "n_good_u5_out_of_16806": len(good_u5),
        "max_AP_len": max_ap_7,
        "n_ap3_found_cap5": len(ap3_examples),
        "n_ap4_found_cap5": len(ap4_examples),
        "ap_witness_check": ap_witness_check,
    }
    print(f"  d=7 H3xH3: |good_3|={len(good_3)}/49 |good_cosets|={len(good_u5)}/16806 max_AP={max_ap_7}", flush=True)
    return results


# ---------- Sub-exp 2: Exact B_n (n=2..15) Renyi-2 Phase Transition ----------

def orb_sum_cos_row(q: int, rep: tuple[int, ...], orb_cnts: list[tuple[int, ...]]) -> list[float]:
    n, m = len(rep), q // 2
    wv_all = [[2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)] for j in range(n)]
    row = []
    for cnt in orb_cnts:
        dp = {cnt: 1.0}
        for j in range(n):
            wv = wv_all[j]
            ndp: dict[tuple[int, ...], float] = {}
            rem = n - j
            for st, val in dp.items():
                if rem - sum(st) > 0:
                    ndp[st] = ndp.get(st, 0.0) + val
                for idx in range(m):
                    si = st[idx]
                    if si > 0:
                        nst = st[:idx] + (si - 1,) + st[idx + 1:]
                        ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
            dp = ndp
        row.append(dp.get((0,) * m, 0.0))
    return row


def build_bn_case(q: int, n: int) -> dict:
    m = q // 2
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    orb_cnts = [tuple(o.count(v) for v in range(1, m + 1)) for o in orbs]
    nnz = np.array([sum(1 for x in o if x != 0) for o in orbs], dtype=np.int64)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=np.float64,
    )
    F_orb = np.array([orb_sum_cos_row(q, r, orb_cnts) for r in orbs], dtype=np.float64)
    P_mat = F_orb / sizes[None, :]
    is_b0 = np.array([max(o) < m and o != (0,) * n for o in orbs], dtype=bool)
    rows = [np.ones(no, dtype=np.float64)]
    for fi in np.where(is_b0)[0]:
        r = P_mat[fi]
        rows.append(r / max(float(np.max(np.abs(r))), 1.0))
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return {
        "q": q, "n": n, "orbs": [list(o) for o in orbs],
        "sizes": sizes, "P_mat": P_mat, "A_eq": A_eq, "b_eq": b_eq, "is_b0": is_b0,
    }


def _fw_l2_worker(args: tuple) -> tuple[float, np.ndarray]:
    seed, A_eq_in, b_eq, sizes, y_init, max_iters = args
    no = len(sizes)
    A_eq = csc_matrix(A_eq_in) if (no >= 250 and A_eq_in.shape[0] >= 60) else A_eq_in
    rng = np.random.default_rng(seed)
    if y_init is None:
        g0 = rng.standard_normal(no)
        res = linprog(g0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        y = np.maximum(res.x, 0.0) if res.success else sizes / float(np.sum(sizes))
        y /= float(np.sum(y))
    else:
        y = y_init.copy()

    def obj(x: np.ndarray) -> float:
        return float(np.sum((x * x) / sizes))

    best_val = obj(y)
    best_y = y.copy()
    for _ in range(max_iters):
        grad = 2.0 * y / sizes
        res = linprog(-grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success:
            break
        v = np.maximum(res.x, 0.0)
        v /= float(np.sum(v))
        if float(np.dot(grad, v - y)) <= 1e-12:
            break
        vv = obj(v)
        if vv <= best_val + 1e-14:
            break
        y, best_val = v, vv
        best_y = y.copy()
    return best_val, best_y


def _fw_ent_worker(args: tuple) -> tuple[float, np.ndarray]:
    """Frank-Wolfe minimizing H(p) = sum_i y_i ln(s_i / y_i) over {A_eq y = b_eq, y >= 0}."""
    seed, A_eq_in, b_eq, sizes, y_init, max_iters = args
    no = len(sizes)
    A_eq = csc_matrix(A_eq_in) if (no >= 250 and A_eq_in.shape[0] >= 60) else A_eq_in
    rng = np.random.default_rng(seed)
    if y_init is None:
        g0 = rng.standard_normal(no)
        res = linprog(g0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        y = np.maximum(res.x, 0.0) if res.success else sizes / float(np.sum(sizes))
        y /= float(np.sum(y))
    else:
        y = y_init.copy()

    def ent(x: np.ndarray) -> float:
        m = x > 1e-30
        return float(np.sum(x[m] * np.log(sizes[m] / x[m])))

    for _ in range(max_iters):
        p = np.maximum(y / sizes, 1e-30)
        grad = -(np.log(p) + 1.0)
        res = linprog(grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success:
            break
        v = np.maximum(res.x, 0.0)
        v /= float(np.sum(v))
        gap = float(np.dot(grad, y - v))
        if gap <= 1e-10:
            break
        # Exact 1D golden-section line search on [0, 1]
        dvec = v - y
        lo, hi = 0.0, 1.0
        phi = (math.sqrt(5.0) - 1.0) / 2.0
        a = hi - phi * (hi - lo)
        b = lo + phi * (hi - lo)
        fa, fb = ent(y + a * dvec), ent(y + b * dvec)
        for _ in range(28):
            if fa < fb:
                hi, b, fb = b, a, fa
                a = hi - phi * (hi - lo)
                fa = ent(y + a * dvec)
            else:
                lo, a, fa = a, b, fb
                b = lo + phi * (hi - lo)
                fb = ent(y + b * dvec)
        alpha = 0.5 * (lo + hi)
        if ent(y + alpha * dvec) < ent(y):
            y = np.maximum(y + alpha * dvec, 0.0)
            y /= float(np.sum(y))
        else:
            break
    return ent(y), y


def sector_decomp(orbs: list[list[int]], y: np.ndarray) -> dict:
    m_all1 = 0.0
    m_02 = 0.0
    m_s3_02 = 0.0
    m_multi3 = 0.0
    m_other = 0.0
    nz_all1_p = 0.0
    for o, yi in zip(orbs, y):
        if yi < 1e-12:
            continue
        s = set(o)
        c3 = o.count(3)
        if s == {1}:
            m_all1 += float(yi)
        elif s <= {0, 2}:
            m_02 += float(yi)
        elif c3 == 1 and s <= {0, 2, 3}:
            m_s3_02 += float(yi)
        elif c3 >= 2:
            m_multi3 += float(yi)
        else:
            m_other += float(yi)
    return {
        "mass_all1": m_all1,
        "mass_02_only": m_02,
        "mass_single3_02": m_s3_02,
        "mass_multi3": m_multi3,
        "mass_other": m_other,
    }


def build_c5_inv_case(q: int = 7, n: int = 5) -> dict:
    m = q // 2
    N = q ** n
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    parent = list(range(N))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    sh = np.empty_like(pts)
    sh[:, :-1] = pts[:, 1:]
    sh[:, -1] = pts[:, 0]
    shi = sh @ pows
    negi = ((-pts) % q) @ pows
    for i in range(N):
        union(i, int(shi[i]))
        union(i, int(negi[i]))

    grps: dict[int, list[int]] = {}
    for i in range(N):
        grps.setdefault(find(i), []).append(i)
    orbits = [np.array(grps[r], dtype=np.int64) for r in sorted(grps)]
    sizes = np.array([len(o) for o in orbits], dtype=np.float64)
    orb_of = np.empty(N, dtype=np.int64)
    for oi, o in enumerate(orbits):
        orb_of[o] = oi

    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    # Because x -> -x is in C_5_inv, all sin rows vanish and each B_0 orbit yields one cos row.
    seen_orbs = set()
    rows = [np.ones(len(orbits), dtype=np.float64)]
    for xi in np.where(is_b0)[0]:
        ox = int(orb_of[xi])
        if ox in seen_orbs:
            continue
        seen_orbs.add(ox)
        ang = (2.0 * math.pi / q) * ((pts @ pts[xi]) % q)
        ca = np.cos(ang)
        rc = np.array([float(np.mean(ca[o])) for o in orbits], dtype=np.float64)
        mx = float(np.max(np.abs(rc)))
        if mx > 1e-12:
            rows.append(rc / mx)
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return {
        "q": q, "n": n, "N": N, "orbits": orbits, "sizes": sizes,
        "A_eq": A_eq, "b_eq": b_eq, "is_b0": is_b0,
    }


def expand_and_verify_fft(q: int, n: int, orbits: list[np.ndarray], sizes: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    p_flat = np.zeros(q ** n, dtype=np.float64)
    for o, yi, si in zip(orbits, y, sizes):
        p_flat[o] = yi / si
    p_nd = p_flat.reshape((q,) * n)
    phat = np.fft.fftn(p_nd)
    m = q // 2
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    b0_err = float(np.max(np.abs(phat.ravel()[is_b0])))
    nz = p_flat[p_flat > 1e-30]
    H = float(-np.sum(nz * np.log(nz)))
    # Marginal mu_{n-1}
    p_prev = np.sum(p_nd, axis=-1).ravel()
    nz_p = p_prev[p_prev > 1e-30]
    H_prev = float(-np.sum(nz_p * np.log(nz_p)))
    return b0_err, H, H - H_prev


def build_full_b0_eqs(q: int, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    m = q // 2
    N = q ** n
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    rows = [np.ones(N, dtype=np.float64)]
    seen = set()
    for xi in np.where(is_b0)[0]:
        if int(xi) in seen:
            continue
        xv = pts[xi]
        neg_xi = int(((-xv) % q) @ pows)
        seen.add(int(xi))
        seen.add(neg_xi)
        ang = (2.0 * math.pi / q) * ((pts @ xv) % q)
        rows.append(np.cos(ang))
        if neg_xi != int(xi):
            rows.append(np.sin(ang))
    A_eq = np.vstack(rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0
    return A_eq, b_eq, is_b0


def _dykstra_proj_pn(x0: np.ndarray, q: int, n: int, b0_mask_nd: np.ndarray,
                     max_iter: int = 2000, tol: float = 1e-13) -> tuple[np.ndarray, float, float]:
    """Dykstra projection onto P_n = {p >= 0} n {sum p = 1, hat(p)(w) = 0 on B_0 \\ {0}}."""
    shape = (q,) * n
    z = x0.reshape(shape).copy()
    p1 = np.zeros(shape, dtype=np.float64)
    p2 = np.zeros(shape, dtype=np.float64)
    zero_idx = (0,) * n
    b0_err = 1.0
    min_p = -1.0
    for it in range(max_iter):
        y = np.maximum(z + p1, 0.0)
        p1 = z + p1 - y
        tmp = y + p2
        fh = np.fft.fftn(tmp)
        fh[zero_idx] = 1.0
        fh[b0_mask_nd] = 0.0
        z_new = np.fft.ifftn(fh).real
        p2 = tmp - z_new
        z = z_new
        if (it + 1) % 25 == 0 or it == max_iter - 1:
            fh_c = np.fft.fftn(z)
            b0_err = float(np.max(np.abs(fh_c[b0_mask_nd])))
            min_p = float(np.min(z))
            sum_err = abs(float(np.sum(z)) - 1.0)
            if b0_err < tol and min_p >= -tol and sum_err < tol:
                break
    return z.ravel(), b0_err, min_p


def _pg_l2_c7_4_worker(args: tuple) -> tuple[float, np.ndarray, float, float]:
    """Projected gradient ascent maximizing ||p||_2^2 on P_n using FFT Dykstra projection."""
    seed, x_init, max_steps, q, n, b0_mask_nd = args
    N = q ** n
    if x_init is None:
        rng = np.random.default_rng(seed)
        raw = rng.exponential(1.0, size=N)
        raw /= float(np.sum(raw))
        p, _, _ = _dykstra_proj_pn(raw, q, n, b0_mask_nd, max_iter=500, tol=1e-11)
    else:
        p, _, _ = _dykstra_proj_pn(x_init, q, n, b0_mask_nd, max_iter=500, tol=1e-11)
    p = np.maximum(p, 0.0)
    p /= float(np.sum(p))
    val = float(np.sum(p * p))
    step = 1.0
    for _ in range(max_steps):
        grad = 2.0 * p
        gn = float(np.linalg.norm(grad))
        if gn < 1e-15:
            break
        improved = False
        s_try = max(step, 1e-3)
        for _ in range(18):
            cand, _, _ = _dykstra_proj_pn(p + s_try * (grad / gn), q, n, b0_mask_nd, max_iter=300, tol=1e-10)
            c_pos = np.maximum(cand, 0.0)
            c_val = float(np.sum(c_pos * c_pos))
            if c_val > val + 1e-13:
                diff = float(np.linalg.norm(cand - p))
                p = cand
                val = c_val
                step = min(s_try * 1.4, 2.0)
                improved = True
                if diff < 1e-10:
                    improved = False
                break
            s_try *= 0.5
        if not improved:
            break
    p_fin, b0_err, min_p = _dykstra_proj_pn(p, q, n, b0_mask_nd, max_iter=2000, tol=1e-13)
    p_pos = np.maximum(p_fin, 0.0)
    val_fin = float(np.sum(p_pos * p_pos))
    return val_fin, p_fin, b0_err, min_p


def get_best_p1_c7() -> np.ndarray:
    """Exact max ||p_1||_2^2 on B_1 (Z_7)."""
    c1 = build_bn_case(7, 1)
    best = None
    for sgn in (-1.0, 1.0):
        r = linprog(np.array([0.0, sgn, 0.0, 0.0]), A_eq=c1["A_eq"], b_eq=c1["b_eq"], bounds=(0.0, None), method="highs")
        if r.success:
            y = np.maximum(r.x, 0.0)
            y /= float(np.sum(y))
            v = float(np.sum((y * y) / c1["sizes"]))
            if best is None or v > best[0]:
                best = (v, y)
    assert best is not None
    y1 = best[1]
    p1 = np.zeros(7, dtype=np.float64)
    p1[0] = y1[0]
    for k in range(1, 4):
        p1[k] = y1[k] / 2.0
        p1[7 - k] = y1[k] / 2.0
    return p1


def lift_p1_to_bn(p1: np.ndarray, orbs: list[list[int]], sizes: np.ndarray) -> np.ndarray:
    y = np.empty(len(orbs), dtype=np.float64)
    for i, o in enumerate(orbs):
        prod_v = 1.0
        for c in o:
            prod_v *= float(p1[c])
        y[i] = sizes[i] * prod_v
    y /= float(np.sum(y))
    return y


def get_best_p2_c7() -> np.ndarray:
    """Best known p_2^* on Z_7^2 via FFT Dykstra PG."""
    pts = np.array(list(product(range(7), repeat=2)), dtype=np.int64)
    b0_mask = np.all(np.minimum(pts, 7 - pts) < 3, axis=1)
    b0_mask[0] = False
    b0_nd = b0_mask.reshape((7, 7))
    best = (0.0, np.ones(49) / 49.0)
    for seed in range(25):
        v, p, _, _ = _pg_l2_c7_4_worker((500 + seed, None, 200, 7, 2, b0_nd))
        if v > best[0]:
            best = (v, np.maximum(p, 0.0))
    p = best[1] / float(np.sum(best[1]))
    return p


def build_h3_on_z7_3() -> np.ndarray:
    """Uniform distribution on exact H_3 = {(k, 2k, 3k)^perp} (49 points in Z_7^3)."""
    p = np.zeros((7, 7, 7), dtype=np.float64)
    for a, b, c in product(range(7), repeat=3):
        if (a + 2 * b + 3 * c) % 7 == 0:
            p[a, b, c] = 1.0 / 49.0
    return p.ravel()


def main() -> None:
    t0 = time.perf_counter()
    c7 = cycle_consts(7)
    n_workers = min(14, max(1, (os.cpu_count() or 4) // 2))
    out_path = Path(__file__).resolve().parent / "move26b_u1_fejer_duals_and_bn_scaling_wick_out.json"
    out: dict = {"total_elapsed_s": 0.0}

    def save_ckpt() -> None:
        out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    # --- Sub-exp 1: Fejer/Fourier duals ---
    print("=== Sub-exp 1: Fejer/Fourier Duals of Nonlinear (C_q^c)^d Codes ===", flush=True)
    fejer_out: dict = {}

    # C_5 d=2 control
    S_c5_2 = [(k, (2 * k) % 5) for k in range(5)]
    fejer_out["C5_d2_linear"] = optimize_fejer_weights(5, 2, S_c5_2, n_restarts=10)
    print(f"  C5_d2_linear (|S|=5): unif ratio={fejer_out['C5_d2_linear']['uniform']['ratio_vs_q_neg2d3']:.6f}, opt_l2 ratio={fejer_out['C5_d2_linear']['opt_max_l2']['ratio_vs_q_neg2d3']:.6f}, opt_H gap={fejer_out['C5_d2_linear']['opt_min_H']['H_gap_vs_lnvt']:.6f}", flush=True)

    # C_7 d=3 control (H_3^perp)
    S_h3p = [(k, (2 * k) % 7, (3 * k) % 7) for k in range(7)]
    fejer_out["C7_d3_H3perp"] = optimize_fejer_weights(7, 3, S_h3p, n_restarts=15)
    print(f"  C7_d3_H3perp (|S|=7): unif ratio={fejer_out['C7_d3_H3perp']['uniform']['ratio_vs_q_neg2d3']:.6f}, opt_l2 ratio={fejer_out['C7_d3_H3perp']['opt_max_l2']['ratio_vs_q_neg2d3']:.6f}, opt_H gap={fejer_out['C7_d3_H3perp']['opt_min_H']['H_gap_vs_lnvt']:.6f}", flush=True)

    # C_7 d=4 Bohman-Holzman search
    S_bh4 = find_bohman_holzman_d4()
    fejer_out["C7_d4_nonlinear"] = optimize_fejer_weights(7, 4, S_bh4, n_restarts=20)
    r4 = fejer_out["C7_d4_nonlinear"]
    print(f"  C7_d4_nonlinear (|S|={r4['size_S']}, E/|S|^2={r4['E_over_S2']:.4f}): unif ratio={r4['uniform']['ratio_vs_q_neg2d3']:.6f}, opt_l2 ratio={r4['opt_max_l2']['ratio_vs_q_neg2d3']:.6f}, opt_H gap={r4['opt_min_H']['H_gap_vs_lnvt']:.6f}", flush=True)

    # C_7 d=5 Lean ComplementLower.lean witness complBaseI (|S|=35)
    lean_path = Path(__file__).resolve().parent / "ComplementLower.lean"
    if not lean_path.exists():
        lean_path = Path(__file__).resolve().parents[3] / "ShannonC7" / "ComplementLower.lean"
    S_35 = parse_compl_base_I(lean_path)
    fejer_out["C7_d5_Lean35"] = optimize_fejer_weights(7, 5, S_35, n_restarts=12)
    r5 = fejer_out["C7_d5_Lean35"]
    print(f"  C7_d5_Lean35 (|S|={r5['size_S']}, E/|S|^2={r5['E_over_S2']:.4f}): unif ratio={r5['uniform']['ratio_vs_q_neg2d3']:.6f}, opt_l2 ratio={r5['opt_max_l2']['ratio_vs_q_neg2d3']:.6f}, opt_H gap={r5['opt_min_H']['H_gap_vs_lnvt']:.6f}, b0_err={r5['uniform']['max_b0_err']:.1e}", flush=True)
    out["subexp1_fejer_duals"] = fejer_out
    save_ckpt()

    # Coset-union searches (d=5 1D, d=7 2D)
    print("\n--- Coset-Union Search in (C_7^c)^d (d=5, 7) ---", flush=True)
    coset_out = coset_union_search()
    out["subexp1b_coset_unions"] = coset_out
    save_ckpt()

    # --- Sub-exp 2: Exact B_n (n=2..15) Renyi-2 Phase Transition (warm-started with p_1^n) ---
    print("\n=== Sub-exp 2: Exact B_n Renyi-2 Phase Transition (n=2..15, p_1^n warm-start) ===", flush=True)
    p1_c7 = get_best_p1_c7()
    p1_l2 = float(np.sum(p1_c7 * p1_c7))
    print(f"  p_1(C_7): {np.round(p1_c7, 6).tolist()} (||p_1||^2={p1_l2:.8f}, H2={-math.log(p1_l2):.6f})", flush=True)
    bn_out = []
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for n in range(2, 16):
            tb = time.perf_counter()
            case = build_bn_case(7, n)
            n_starts = 28 if n <= 10 else 20
            y_p1n = lift_p1_to_bn(p1_c7, case["orbs"], case["sizes"])
            tasks = [(26000 + 100 * n + s, case["A_eq"], case["b_eq"], case["sizes"], None, 120) for s in range(n_starts)]
            tasks.append((26900 + n, case["A_eq"], case["b_eq"], case["sizes"], y_p1n, 120))
            res = list(pool.map(_fw_l2_worker, tasks))
            res.sort(key=lambda t: -t[0])
            val, y = res[0]
            p1n_val = float(np.sum((y_p1n * y_p1n) / case["sizes"]))
            assert val >= p1n_val - 1e-12, f"B_{n} fell below p_1^n: {val} < {p1n_val}"
            b0_res = float(np.max(np.abs((case["P_mat"] @ y)[case["is_b0"]])))
            thr = 7.0 ** (-2.0 * n / 3.0)
            h2_n = -math.log(max(val, 1e-300)) / n
            nz_mask = y > 1e-30
            H = float(np.sum(y[nz_mask] * np.log(case["sizes"][nz_mask] / y[nz_mask])))
            sec = sector_decomp(case["orbs"], y)
            nz_orbs = [{"o": case["orbs"][i], "y": float(y[i]), "s": float(case["sizes"][i])} for i in np.where(y > 1e-9)[0]]
            dt = round(time.perf_counter() - tb, 2)
            print(
                f"  B_{n:2d} (no={len(case['orbs']):3d}, eq={case['A_eq'].shape[0]:3d}): "
                f"||p||^2={val:.3e} ratio={val/thr:.5f} H2/n={h2_n:.6f} vs_p1n={val/p1n_val:.4f}x H/n-lnvt={H/n-c7['ln_vt']:.5f} "
                f"nz={len(nz_orbs):2d} [1^n={sec['mass_all1']:.3f} 02={sec['mass_02_only']:.3f} s3={sec['mass_single3_02']:.3f} m3={sec['mass_multi3']:.3f}] [{dt}s]",
                flush=True,
            )
            bn_out.append({
                "n": n,
                "n_orbs": len(case["orbs"]),
                "n_eq": int(case["A_eq"].shape[0]),
                "max_norm2_sq": float(val),
                "p1n_norm2_sq": p1n_val,
                "ratio_vs_p1n": float(val / p1n_val),
                "threshold_7_neg2n3": thr,
                "ratio_vs_7_neg2n3": float(val / thr),
                "beats_floor": bool(val > thr + 1e-12),
                "H2_per_dim": h2_n,
                "H_per_dim": H / n,
                "H_gap_vs_lnvt": H / n - c7["ln_vt"],
                "b0_err": b0_res,
                "n_nz_orbs": len(nz_orbs),
                "sectors": sec,
                "top_orbs": sorted(nz_orbs, key=lambda x: -x["y"])[:20],
                "elapsed_s": dt,
            })
        out["subexp2_bn_scaling"] = bn_out
        save_ckpt()

        # --- Sub-exp 3a: P_5^stat (C_5_inv) ---
        print("\n=== Sub-exp 3a: P_5^stat (C_7^5, C_5_inv) ===", flush=True)
        t5 = time.perf_counter()
        c5i = build_c5_inv_case(7, 5)
        print(f"  C_5_inv C_7^5: n_orbs={len(c5i['orbits'])}, n_eq={c5i['A_eq'].shape[0]} (build {time.perf_counter()-t5:.2f}s)", flush=True)
        tasks_5l2 = [(27000 + s, c5i["A_eq"], c5i["b_eq"], c5i["sizes"], None, 80) for s in range(14)]
        res_5l2 = list(pool.map(_fw_l2_worker, tasks_5l2))
        res_5l2.sort(key=lambda t: -t[0])
        v5_l2, y5_l2 = res_5l2[0]
        b0_5l2, H_5l2, h5_l2 = expand_and_verify_fft(7, 5, c5i["orbits"], c5i["sizes"], y5_l2)
        thr5 = 7.0 ** (-10.0 / 3.0)
        print(f"  P_5^stat max||p||^2={v5_l2:.8f} ratio={v5_l2/thr5:.5f} H/5-lnvt={H_5l2/5-c7['ln_vt']:.6f} h5={h5_l2:.6f} b0_err={b0_5l2:.1e}", flush=True)

        # Warm-start min_H from y5_l2 + 8 random restarts, 100 FW iters
        tasks_5h = [(27500 + s, c5i["A_eq"], c5i["b_eq"], c5i["sizes"], None, 100) for s in range(8)]
        tasks_5h.append((27999, c5i["A_eq"], c5i["b_eq"], c5i["sizes"], y5_l2, 100))
        res_5h = list(pool.map(_fw_ent_worker, tasks_5h))
        res_5h.sort(key=lambda t: t[0])
        _, y5_h = res_5h[0]
        b0_5h, H_5h, h5_h = expand_and_verify_fft(7, 5, c5i["orbits"], c5i["sizes"], y5_h)
        n2_5h = float(np.sum((y5_h * y5_h) / c5i["sizes"]))
        print(f"  P_5^stat min H/5-lnvt={H_5h/5-c7['ln_vt']:.6f} h5={h5_h:.6f} ||p||^2={n2_5h:.8f} ratio={n2_5h/thr5:.5f} b0_err={b0_5h:.1e}", flush=True)

        out["subexp3a_p5_stat"] = {
            "n_orbs": len(c5i["orbits"]),
            "n_eq": int(c5i["A_eq"].shape[0]),
            "max_l2": {
                "norm2_sq": float(v5_l2),
                "threshold_7_neg10_3": thr5,
                "ratio_vs_floor": float(v5_l2 / thr5),
                "beats_floor": bool(v5_l2 > thr5 + 1e-12),
                "H2_per_dim": -math.log(max(v5_l2, 1e-300)) / 5.0,
                "H_per_dim": H_5l2 / 5.0,
                "H_gap_vs_lnvt": H_5l2 / 5.0 - c7["ln_vt"],
                "h5": h5_l2,
                "b0_err": b0_5l2,
                "n_nz_orbs": int(np.sum(y5_l2 > 1e-9)),
                "y_nz": [[int(i), float(y5_l2[i])] for i in np.where(y5_l2 > 1e-12)[0]],
            },
            "min_H": {
                "norm2_sq": n2_5h,
                "ratio_vs_floor": float(n2_5h / thr5),
                "H_per_dim": H_5h / 5.0,
                "H_gap_vs_lnvt": H_5h / 5.0 - c7["ln_vt"],
                "h5": h5_h,
                "b0_err": b0_5h,
                "n_nz_orbs": int(np.sum(y5_h > 1e-9)),
                "y_nz": [[int(i), float(y5_h[i])] for i in np.where(y5_h > 1e-12)[0]],
            },
        }
        save_ckpt()

        # --- Sub-exp 3b: Full Unsymmetrized C_7^4 via FFT_Dykstra_PG ---
        print("\n=== Sub-exp 3b: Full Unsymmetrized C_7^4 max ||p||_2^2 (FFT_Dykstra_PG) ===", flush=True)
        t4 = time.perf_counter()
        pts4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
        b0_4_flat = np.all(np.minimum(pts4, 7 - pts4) < 3, axis=1)
        b0_4_flat[0] = False
        b0_4_nd = b0_4_flat.reshape((7, 7, 7, 7))
        h3 = build_h3_on_z7_3()
        p2s = get_best_p2_c7()
        w_h3_p1 = np.outer(h3, p1_c7).ravel()
        w_p2_p2 = np.outer(p2s, p2s).ravel()
        w_unif = np.ones(7 ** 4, dtype=np.float64) / float(7 ** 4)
        print(f"  Warm starts: H3xp1 ||p||^2={float(np.sum(w_h3_p1**2)):.8f}, p2*xp2*={float(np.sum(w_p2_p2**2)):.8f}", flush=True)

        tasks_4 = [
            (28000, w_h3_p1, 300, 7, 4, b0_4_nd),
            (28001, w_p2_p2, 300, 7, 4, b0_4_nd),
            (28002, w_unif, 300, 7, 4, b0_4_nd),
        ] + [(28100 + s, None, 300, 7, 4, b0_4_nd) for s in range(25)]
        res_4 = list(pool.map(_pg_l2_c7_4_worker, tasks_4))
        res_4.sort(key=lambda t: -t[0])
        v4, p4, b0_4, min_p4 = res_4[0]
        p4_pos = np.maximum(p4, 0.0)
        p4_pos /= float(np.sum(p4_pos))
        thr4 = 7.0 ** (-8.0 / 3.0)
        nz4 = p4_pos[p4_pos > 1e-30]
        H4 = float(-np.sum(nz4 * np.log(nz4)))
        supp4 = int(np.sum(p4_pos > 1e-9))
        print(f"  Full C_7^4 (FFT_Dykstra_PG): max||p||^2={v4:.8f} ratio={v4/thr4:.5f} H/4-lnvt={H4/4-c7['ln_vt']:.6f} supp={supp4} b0_err={b0_4:.1e} min_p={min_p4:.1e} [{time.perf_counter()-t4:.2f}s]", flush=True)
        out["subexp3b_full_c7_4"] = {
            "method": "FFT_Dykstra_PG",
            "n_vars": 7 ** 4,
            "n_restarts": len(tasks_4),
            "h3_x_p1_norm2_sq": float(np.sum(w_h3_p1 ** 2)),
            "p2star_x_p2star_norm2_sq": float(np.sum(w_p2_p2 ** 2)),
            "max_norm2_sq": float(v4),
            "threshold_7_neg8_3": thr4,
            "ratio_vs_floor": float(v4 / thr4),
            "beats_floor": bool(v4 > thr4 + 1e-12),
            "H2_per_dim": -math.log(max(v4, 1e-300)) / 4.0,
            "H_per_dim": H4 / 4.0,
            "H_gap_vs_lnvt": H4 / 4.0 - c7["ln_vt"],
            "support_size": supp4,
            "b0_err": b0_4,
            "min_p": min_p4,
            "y_nz": [[int(i), float(p4_pos[i])] for i in np.where(p4_pos > 1e-12)[0]],
            "elapsed_s": round(time.perf_counter() - t4, 2),
        }
        save_ckpt()

    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
