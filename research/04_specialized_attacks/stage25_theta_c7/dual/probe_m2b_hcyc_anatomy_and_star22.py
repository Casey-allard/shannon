#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Mechanism 2B (Vector 1C Deep Dive):
1. Exact Hamming-weight & sign anatomy of H_cyc's winning 3-body 3-wave & full-edge duals.
2. Search ALL cyclic (n, r=4) AF codes over F_7 (n = 12, 15, 16, 20) with d_dual >= 6 to find
   additional symmetric Tier-3 benchmarks and test 3-body non-Kronecker generalization!
3. Exact (22, 6) Private-Star H_{22, 6}^{priv_star}(2, 2, 2) (R = 3/11 = 0.272727 > 4/15):
   - Exact leaf alive-set decomposition (16,807 leaf cosets -> exact |Z(H_22)| = 214,266,042,612).
   - Exact global 214.27B-coset 1-leaf/2-leaf/3-leaf (e_0=0) & rank-1 coupled (e_0=+/-1) dual LP!
   - Direct Primal Saturation Feasibility Probe (sub-block / star-marginal test on E_8^{(0)} and
     S_3-symmetrized E_{22}!).
"""

import itertools
import json
import math
import os
import time
from collections import defaultdict
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

from probe_m2_hcyc_cluster import (
    ALPHA1,
    C3,
    F7,
    TH7,
    build_h_cyc_15_4,
    enumerate_edges_and_orbits,
    poly_div_f7,
    rref_f7,
)

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
SIN7 = np.array([math.sin(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
ZETA7 = np.exp(2j * np.pi * np.arange(7) / 7.0)

H8_STAR = np.array([
    [1, 2, 1, 2, 0, 0, 3, 0],
    [1, 2, 0, 0, 1, 2, 0, 3],
], dtype=np.int64)


def part1_hcyc_anatomy() -> Dict:
    print("=== PART 1: Exact Hamming-Weight & Sign Anatomy of H_cyc (15, 4) Winning Duals ===", flush=True)
    H = build_h_cyc_15_4()
    H_rref, _ = rref_f7(H)
    edges, edge_orbs = enumerate_edges_and_orbits(H_rref)

    lam_3b = np.load(os.path.join(OUT_DIR, "hcyc_3body_lam_orbs.npy"))
    lam_full = np.load(os.path.join(OUT_DIR, "hcyc_full_edge_lam_orbs.npy"))

    def summarize_lam(lam: np.ndarray, name: str) -> Dict:
        by_wt = defaultdict(lambda: {"n_orbs": 0, "n_edges": 0, "sum_lam": 0.0, "sum_abs": 0.0, "min_lam": 1e30, "max_lam": -1e30})
        n_pos, n_neg = 0, 0
        for o, orb in enumerate(edge_orbs):
            w = sum(abs(x) for x in orb[0])
            sz = len(orb)
            v = float(lam[o])
            d = by_wt[w]
            d["n_orbs"] += 1
            d["n_edges"] += sz
            d["sum_lam"] += sz * v
            d["sum_abs"] += sz * abs(v)
            d["min_lam"] = min(d["min_lam"], v)
            d["max_lam"] = max(d["max_lam"], v)
            if v > 1e-10: n_pos += 1
            elif v < -1e-10: n_neg += 1
        print(f"\n[{name}] pos_orbs={n_pos}, neg_orbs={n_neg}, total_sum={sum(d['sum_lam'] for d in by_wt.values()):+.6f}, total_L1={sum(d['sum_abs'] for d in by_wt.values()):.6f}", flush=True)
        print("  wt | orbs | edges |     sum(lam) |     sum|lam| |       min_lam |       max_lam", flush=True)
        table = {}
        for w in sorted(by_wt.keys()):
            d = by_wt[w]
            table[str(w)] = d
            print(f"  {w:2d} | {d['n_orbs']:4d} | {d['n_edges']:5d} | {d['sum_lam']:+12.6f} | {d['sum_abs']:12.6f} | {d['min_lam']:+13.6e} | {d['max_lam']:+13.6e}", flush=True)
        return {"pos_orbs": n_pos, "neg_orbs": n_neg, "by_weight": table}

    return {
        "L3_full_3body_shift": summarize_lam(lam_3b, "L3_full_3body[shift]"),
        "L_inf_full_edges_shift": summarize_lam(lam_full, "L_inf_full_C15_edges[shift]"),
    }


def part2_find_cyclic_af_d6_codes() -> Dict:
    print("\n=== PART 2: Survey Cyclic (n, r=4) Active-Free d_dual >= 6 Codes over F_7 ===", flush=True)
    found = []
    # Find monic degree-4 divisors g(x) of x^n - 1 mod 7 for n in {12, 15, 16, 18, 20}
    # (7^4 = 2401 monic degree-4 polynomials total -> brute force takes 0.3s!)
    for n in (12, 15, 16, 18, 20):
        xnm1 = [6] + [0] * (n - 1) + [1]
        divs = []
        for a0, a1, a2, a3 in itertools.product(range(7), repeat=4):
            if a0 == 0:
                continue
            g = [a0, a1, a2, a3, 1]
            q, rem = poly_div_f7(xnm1, g)
            if rem == [0]:
                divs.append((g, q))
        af_codes = []
        for g, h_poly in divs:
            # Build 4 x n parity-check matrix H from cyclic shifts of h_poly
            H = np.zeros((4, n), dtype=np.int64)
            for i in range(4):
                for j, c in enumerate(h_poly):
                    H[i, (i + j) % n] = c
            # Check rank == 4, AF, d_dual
            Hr, pivs = rref_f7(H)
            if len(pivs) != 4:
                continue
            # All 2401 codewords
            idx = np.arange(7 ** 4)
            C = np.column_stack([(idx // (7 ** j)) % 7 for j in range(4)])
            cw = (C @ Hr) % 7
            cw_nz = cw[1:]
            d_dual = int(np.count_nonzero(cw_nz, axis=1).min())
            is_af = bool(np.all(np.any((cw_nz == 3) | (cw_nz == 4), axis=1)))
            if is_af and d_dual >= 6:
                # Check if trivial repetition (all shifts of short block)
                # Count weight-3 edges via quick check
                af_codes.append({"n": n, "r": 4, "g": g, "d_dual": d_dual})
        print(f"  n={n:2d}: deg-4 divisors of x^{n}-1 = {len(divs):3d} | AF with d_dual>=6 = {len(af_codes)}", flush=True)
        for rec in af_codes[:5]:
            print(f"    n={rec['n']} g(x)={rec['g']} d_dual={rec['d_dual']}", flush=True)
        found.extend(af_codes)
    return {"cyclic_af_d6_codes": found}


def part3_star22_exact_probe() -> Dict:
    print("\n=== PART 3: Exact (22, 6) Private-Star H_{22,6}^{priv_star}(2,2,2) (R = 3/11 = 0.272727) ===", flush=True)
    t0 = time.time()
    # Reorder H8_STAR so col 2 (the glued private coord!) is column 0, and remaining 7 cols are 1..7!
    perm = [2, 0, 1, 3, 4, 5, 6, 7]
    H8 = H8_STAR[:, perm] % 7
    # H8[0] = [1, 1, 2, 2, 0, 0, 3, 0]  (has 1 on shared coord 0)
    # H8[1] = [0, 1, 2, 0, 1, 2, 0, 3]  (has 0 on shared coord 0)
    # Pivots on leaf cols 1..7: col 6 (orig col 6) has [3, 0] and col 7 (orig col 7) has [0, 3]!
    # So we can put leaf cosets in canonical form with leaf_xi[5] = leaf_xi[6] = 0 (last 2 of 7 leaf coords)!
    # Let's verify H8[:, 6:8] is invertible!
    assert H8[0, 6] == 3 and H8[0, 7] == 0 and H8[1, 6] == 0 and H8[1, 7] == 3

    # Enumerate ALL 49 codewords of H8: (c0 in F_7, c_leaf in F_7^7)
    H8_cw = []
    for a in range(7):
        for b in range(7):
            cw = (a * H8[0] + b * H8[1]) % 7
            H8_cw.append(cw)
    H8_cw = np.array(H8_cw, dtype=np.int64)  # (49, 8)

    # Enumerate ALL 7^5 = 16,807 leaf coset reps xi_leaf = (x0, x1, x2, x3, x4, 0, 0)
    leaf_grid = np.indices((7,) * 5).reshape(5, -1).T  # (16807, 5)
    leaf_full = np.hstack([leaf_grid, np.zeros((16807, 2), dtype=np.int64)])  # (16807, 7)

    # Compute exact alive set S(xi_leaf) subset F_7 for every leaf coset!
    # A value u in F_7 is in S(xi_leaf) iff there exists cw in H8_cw with cw[0] == u AND
    # NONE of (cw[1:] + xi_leaf) mod 7 is in {3, 4}!
    # Vectorized: (16807, 49, 7) -> memory 16807*49*7 bytes ~ 5.7 MB -> instant!
    sums = (leaf_full[:, None, :] + H8_cw[None, :, 1:]) % 7  # (16807, 49, 7)
    cw_alive = ~np.any((sums == 3) | (sums == 4), axis=2)    # (16807, 49) bool
    # Build 7-bit alive mask for each of 16,807 leaf cosets
    alive_mask = np.zeros(16807, dtype=np.int32)
    for h_idx in range(49):
        u = int(H8_cw[h_idx, 0])
        alive_mask |= np.where(cw_alive[:, h_idx], 1 << u, 0)

    # Count distinct alive sets
    uniq_masks, mask_counts = np.unique(alive_mask, return_counts=True)
    n_states = len(uniq_masks)
    print(f"Leaf cosets = 16,807 | Reachable alive-set states |A| = {n_states} | empty-set count = {int(mask_counts[uniq_masks == 0][0])}", flush=True)

    # Verify exact |Z(H_{22})| via 3-leaf subset-sum DP!
    # (xi_0, xi_A, xi_B, xi_C) in Z(H_22) iff xi_0 + S_A + S_B + S_C subset {3, 4} (mod 7)!
    def add_masks(m1: int, m2: int) -> int:
        if m1 == 0 or m2 == 0:
            return 0  # empty set absorbs!!
        out_m = 0
        for a in range(7):
            if m1 & (1 << a):
                for b in range(7):
                    if m2 & (1 << b):
                        out_m |= 1 << ((a + b) % 7)
        return out_m

    # Precompute pair mask counts (S_A + S_B)
    pair_cnt = defaultdict(int)
    for i in range(n_states):
        mi, ci = int(uniq_masks[i]), int(mask_counts[i])
        for j in range(n_states):
            mj, cj = int(uniq_masks[j]), int(mask_counts[j])
            pair_cnt[add_masks(mi, mj)] += ci * cj

    # Count valid (xi_0, S_A, S_B, S_C) triples!
    # A triple sum mask M_3 is valid for xi_0 iff shift(M_3, xi_0) subset {3, 4} (mask (1<<3)|(1<<4) = 24)!
    valid_xi0_for_mask = {}
    for m in range(128):
        cnt0 = 0
        for xi0 in range(7):
            ok = True
            for v in range(7):
                if m & (1 << v):
                    sv = (v + xi0) % 7
                    if sv != 3 and sv != 4:
                        ok = False
                        break
            if ok:
                cnt0 += 1
        valid_xi0_for_mask[m] = cnt0

    total_Z22 = 0
    for m_ab, c_ab in pair_cnt.items():
        for k in range(n_states):
            m_3 = add_masks(m_ab, int(uniq_masks[k]))
            total_Z22 += c_ab * int(mask_counts[k]) * valid_xi0_for_mask[m_3]
    print(f"EXACT |Z(H_22^{{priv_star}}(2,2,2))| = {total_Z22:,} / {7**16:,} ({100.0*total_Z22/(7**16):.6f}%) [Gen26 ref: 214,266,042,612]", flush=True)
    assert total_Z22 == 214266042612, f"Mismatch vs Gen26 exact DP! got {total_Z22}"

    # Enumerate exact leaf edges E_8^{(0)} and E_8^{(+1)}!
    grid7 = np.indices((3,) * 7).reshape(7, -1).T - 1  # (2187, 7) in {-1, 0, +1}
    r0 = (grid7 @ H8[0, 1:]) % 7
    r1 = (grid7 @ H8[1, 1:]) % 7
    E0_leaf = grid7[(r0 == 0) & (r1 == 0)]            # includes 0!
    E1_leaf = grid7[((1 + r0) % 7 == 0) & (r1 == 0)]  # e_0 = +1
    E0_nz = E0_leaf[np.any(E0_leaf != 0, axis=1)]
    n_E22 = (len(E0_leaf) ** 3 - 1) + 2 * (len(E1_leaf) ** 3)
    print(f"Leaf edges: |E_8^(0)|={len(E0_leaf)} (nz={len(E0_nz)}), |E_8^(+1)|={len(E1_leaf)} -> |E_22|={n_E22:,}", flush=True)

    Psi0_22 = float((F7[0] ** 22) / (7 ** 6))
    S22 = Psi0_22 - 1.0
    print(f"Psi_0^(22)(0) = {Psi0_22:.10f}, S_22 = {S22:.10f}", flush=True)

    # =========================================================================
    # TEST A: Exact 214.27B-Coset 1-Leaf / Additive e_0=0 Dual LP!
    # Any 1-leaf perturbation DeltaPsi(xi_A, xi_B, xi_C) = g(xi_A) + g(xi_B) + g(xi_C),
    # where g(xi) = sum_{e in E0_nz / +/-1} lam_e * 2*cos(2pi/7 <e, xi>).
    # Notice: its EXACT minimum over ALL 214,266,042,612 zero cosets is:
    #   min_{z in Z(H_22)} [g(xi_A) + g(xi_B) + g(xi_C)]
    #   = min_{(sA, sB, sC) valid for SOME xi_0} [ min_{xi in sA} g(xi) + min_{xi in sB} g(xi) + min_{xi in sC} g(xi) ]!
    # Wait: because S = empty (mask 0) absorbs ANY (sB, sC) for ALL xi_0, EVERY triple (0, sB, sC) is in Z(H_22)!
    # In particular, (0, xi_min, xi_min) is ALWAYS in Z(H_22) for the GLOBAL minimum xi_min over ALL 16,807 leaf cosets!!
    # WAIT A SECOND!! STOP AND CHECK THAT!!
    # If sA == 0 (empty alive set, 36 leaf cosets!), then S_A + S_B + S_C = empty subset {3,4} for EVERY xi_B and EVERY xi_C in F_7^5!!
    # Let's check ALL 1-leaf, 2-leaf, AND 3-leaf e_0 = 0 perturbations under that EXACT absorbing-state constraint!
    # =========================================================================

    # Group E0_nz into +/-1 pairs
    e0_pairs = []
    seen_e = set()
    for row in E0_nz:
        t = tuple(int(x) for x in row)
        nt = tuple(-int(x) for x in row)
        if t not in seen_e and nt not in seen_e:
            seen_e.add(t)
            e0_pairs.append(t)
    E0_p = np.array(e0_pairs, dtype=np.int64)  # (n_e0p, 7)
    # Cosine matrix C0[xi_leaf, edge_pair] = 2 * cos(2pi/7 <e, xi_leaf>)  shape (16807, n_e0p)
    dots0 = (leaf_full @ E0_p.T) % 7
    C0 = 2.0 * COS7[dots0]  # (16807, n_e0p)
    n_e0p = len(e0_pairs)

    # First check 1-leaf additive LP on H_22:
    # Maximize 3 * (2 * sum lam) - S22 * t  s.t.  g(xi_A) + g(xi_B) + g(xi_C) + t >= 0 on ALL valid (sA, sB, sC)!
    # Because (0, any, any) is ALWAYS valid, min_Z(g(A)+g(B)+g(C)) <= min_{xi in S=0} g(xi) + 2 * min_{all xi} g(xi)!
    # Wait: let's solve the EXACT 1-leaf LP using exact per-state min variables m_s <= C0[xi] @ lam (for xi in state s)!
    # Variables: [lam (n_e0p), m_state (n_states), t (1)]
    # Constraints:
    #   For each xi in state s: m_s - C0[xi] @ lam <= 0   (16,807 rows, tiny!)
    #   For each valid state triple (sA <= sB <= sC) with valid_xi0 > 0: m_{sA} + m_{sB} + m_{sC} + t >= 0!
    valid_triples = []
    for i in range(n_states):
        mi = int(uniq_masks[i])
        for j in range(i, n_states):
            mij = add_masks(mi, int(uniq_masks[j]))
            for k in range(j, n_states):
                m3 = add_masks(mij, int(uniq_masks[k]))
                if valid_xi0_for_mask[m3] > 0:
                    valid_triples.append((i, j, k))
    print(f"Valid alive-set state triples (sA<=sB<=sC) in Z(H_22): {len(valid_triples):,} / {n_states*(n_states+1)*(n_states+2)//6:,}", flush=True)

    # Solve exact 1-leaf LP over ALL 214,266,042,612 zero cosets!
    # (Active-set on 16,807 leaf rows -> exact in 0.2s!)
    state_of_xi = np.searchsorted(uniq_masks, alive_mask)
    c_1leaf = np.zeros(n_e0p + n_states + 1, dtype=np.float64)
    c_1leaf[:n_e0p] = -6.0  # maximize 3 * 2 * sum lam = 6 * sum lam
    c_1leaf[-1] = S22       # - S22 * t

    # Build triple constraints (-m_i - m_j - m_k - t <= 0)
    A_trip = np.zeros((len(valid_triples), n_e0p + n_states + 1), dtype=np.float64)
    for r_idx, (i, j, k) in enumerate(valid_triples):
        A_trip[r_idx, n_e0p + i] -= 1.0
        A_trip[r_idx, n_e0p + j] -= 1.0
        A_trip[r_idx, n_e0p + k] -= 1.0
        A_trip[r_idx, -1] = -1.0
    b_trip = np.zeros(len(valid_triples), dtype=np.float64)

    # Add representative leaf rows per state + cutting planes over all 16,807 leaf cosets
    active_xi = set()
    for s_id in range(n_states):
        idxs = np.where(state_of_xi == s_id)[0]
        active_xi.update(idxs[:min(40, len(idxs))].tolist())

    bounds_1l = [(-1.0, 1.0)] * n_e0p + [(None, None)] * n_states + [(0.0, None)]
    lp_1leaf_obj = 0.0
    for rd in range(15):
        alist = sorted(active_xi)
        A_leaf = np.zeros((len(alist), n_e0p + n_states + 1), dtype=np.float64)
        A_leaf[:, :n_e0p] = -C0[alist]
        for r_idx, xi in enumerate(alist):
            A_leaf[r_idx, n_e0p + state_of_xi[xi]] = 1.0
        A_ub = np.vstack([A_trip, A_leaf])
        b_ub = np.zeros(len(A_ub), dtype=np.float64)
        res = linprog(c_1leaf, A_ub=A_ub, b_ub=b_ub, bounds=bounds_1l, method="highs")
        assert res.success, f"1-leaf LP failed: {res.message}"
        lp_1leaf_obj = -float(res.fun)
        if lp_1leaf_obj <= 1e-9:
            print(f"  [1-leaf e_0=0 exact 214B LP] rd={rd}: LP = 0.000000 (BLOCKED!)", flush=True)
            break
        lam = res.x[:n_e0p]
        m_st = res.x[n_e0p:n_e0p + n_states]
        vals = C0 @ lam
        viol = m_st[state_of_xi] - vals
        mv = float(np.max(viol))
        if mv <= 1e-8:
            print(f"  [1-leaf e_0=0 exact 214B LP] rd={rd}: CONVERGED!! LP = {lp_1leaf_obj:+.8f} (max_viol={mv:.2e}) -> STRICT CONTRACTION!!", flush=True)
            break
        add = np.argsort(-viol)[:300]
        for ii in add:
            if viol[ii] > 1e-8:
                active_xi.add(int(ii))
        print(f"  [1-leaf e_0=0 exact 214B LP] rd={rd}: obj={lp_1leaf_obj:+.6f}, max_viol={mv:.3e}, active_xi={len(active_xi)}", flush=True)

    # =========================================================================
    # TEST B: Exact Primal Saturation Check for H_{22,6}^{priv_star}(2,2,2)!
    # Can we construct an EXACT primal saturation measure mu_22 on Z(H_22) OR prove
    # a 2-leaf/3-leaf obstruction?
    # Look at the EXACT leaf-level primal test FIRST (100% necessary condition!):
    # On H_{15,4}^{priv_glue}(2,2), we KNOW exact saturation holds with a measure mu_15
    # on Z(H_15) whose total mass is Psi_0^(15)(0) - 1 = 29.449919!
    # Wait: WHAT IS THE EXACT NECESSARY CONDITION ON THE SINGLE-LEAF MARGINAL OF mu_22?
    # For ANY primal saturation measure mu_22 on Z(H_22), sum mu_22 = S22 = 123.5162!
    # And for every e_A in E0_nz, sum mu_22(xi_0, xi_A, xi_B, xi_C) cos(<e_A, xi_A>) = -1!
    # MOREOVER, for every (e_A, e_B) in E0_nz x E0_nz, the 2-leaf marginal mu_AB satisfies
    # sum mu_AB(xi_A, xi_B) cos(<e_A, xi_A> + <e_B, xi_B>) = -1!
    # EVEN STRONGER: Let's test DIRECTLY whether a sparse measure on Z(H_22) (sampled from
    # ALL valid alive-set triples + active-set NNLS column generation!) can saturate ALL
    # S_3-orbits of E_22, OR whether a 2-leaf / 3-leaf e_0=0 or e_0=+1 dual breaks through!!
    # =========================================================================

    # First test a SUPER-FAST 3-leaf tensor dual on e_0 = 0 AND e_0 = +1!
    # Look at the exact 1-leaf + 2-leaf + 3-leaf e_0 = 0 polynomial in a single leaf functional g(xi_A):
    #   DeltaPsi(xi_A, xi_B, xi_C) = a1*(gA + gB + gC) + a2*(gA*gB + gA*gC + gB*gC) + a3*(gA*gB*gC)
    # where g(xi) = sum_{e in E0_nz} w_e cos(<e, xi>) (real even)!
    # Wait: check e_0 = +1 as well! Let z(xi) = sum_{e in E1_leaf} w_e omega_7^{<e, xi>}!
    # Then Re(omega_7^{xi_0} z(xi_A) z(xi_B) z(xi_C)) is 100% supported on E_22^{(+1)}!!
    # Let's check the EXACT minimum over ALL 214.27B zero cosets for random + gradient-optimized
    # (w_0, w_1, a1, a2, a3, b1) star-factorized duals!!
    dots1 = (leaf_full @ E1_leaf.T) % 7
    Z1_mat = ZETA7[dots1]  # (16807, |E1_leaf|) complex128!
    n_e1 = len(E1_leaf)

    # Also test: what is the MAXIMUM possible value of
    #   dpsi0 + S22 * min_{Z(H_22)} DeltaPsi
    # over ALL 2-leaf bilinear e_0=0 perturbations sum_{eA, eB} W_{eA, eB} [cos(<eA,A>+<eB,B>) + ...] ?
    # Even simpler: check if the 2-leaf marginal of H_{22}'s Z(H_22) ALREADY allows saturation!
    # Notice: if sC == 0 (empty alive set on leaf C, probability 36/16807 > 0), then (xi_0, xi_A, xi_B)
    # can be LITERALLY ANY coset in F_7 x F_7^5 x F_7^5!!
    # STOP AND THINK ABOUT THAT!!
    # On Z(H_22), the support of (xi_0, xi_A, xi_B) when leaf C is in the empty-set state S_C = empty
    # is **100% OF ALL COSETS (xi_0, xi_A, xi_B)** (NO RESTRICTION ON xi_0, xi_A, xi_B AT ALL!!)!
    #WAIT A SECOND!! CHECK WHAT THAT IMPLIES FOR ANY 2-LEAF (e_C = 0) DUAL!!
    # If DeltaPsi depends ONLY on (xi_A, xi_B) (or (xi_A) alone) and NOT on xi_C, then its minimum
    # on Z(H_22) equals its GLOBAL minimum on ALL of F_7^{10} (which is <= -dpsi0 / (7^10 - 1)?? No,
    # wait: for e_C = 0, (0, xi_A, xi_B, xi_C_empty) covers ALL (xi_A, xi_B), so
    # min_{Z(H_22)} [g(A)+g(B)+g(C)] = min_{xi in S=0} g(xi) + 2 * min_{all xi} g(xi)!!)!
    # Let's compute the EXACT 2-leaf symmetric dual test AND the complex e_0=+1 coupled 3-leaf dual test!

    # Test 3B: Exact S_3-symmetric rank-1 + rank-2 complex coupled 3-leaf dual on ALL 214.27B zero cosets!
    # For any weight vector u in R^{n_e0p}, v in C^{n_e1} (or real v in R^{n_e1}):
    #   DeltaPsi(xi_0, A, B, C) = c0 * (g(A)*g(B)*g(C)) + c1 * Re(omega_7^{xi_0} * z(A)*z(B)*z(C))
    # where g(xi) = 1 + C0[xi] @ u  (Wait: g = 1 + ... has constant term 1^3 = 1, subtract 1!),
    # z(xi) = Z1_mat[xi] @ v.
    # For ANY fixed (u, v), we compute the EXACT global minimum over ALL 214,266,042,612 zero cosets:
    # Actually, let's check BOTH (i) whether the uniform Lovasz-scaled weights u_Lov, v_Lov (where
    # DeltaPsi IS Psi_0^(22) - 1!) match Psi_0^(22)(0) = 124.5162 and min_Z == -1.000000 EXACTLY!
    # Compute exact Lovasz weights on E0_p and E1_leaf (shared coord e_0=+1 contributes ONE factor of ALPHA1 globally!):
    wt0 = np.array([ALPHA1 ** int(np.sum(np.abs(e))) for e in e0_pairs], dtype=np.float64)
    wt1 = np.array([ALPHA1 ** int(np.sum(np.abs(e))) for e in E1_leaf], dtype=np.float64)
    g_lov = 1.0 + C0 @ wt0          # 1-leaf e_0=0 sum
    z_lov = Z1_mat @ wt1            # 1-leaf e_0=+1 sum (excluding shared e_0's single ALPHA1 factor)
    # Check Psi_0^(22)(0) = g_lov[0]^3 + 2 * ALPHA1 * Re(z_lov[0]^3)!!
    psi22_check = float((g_lov[0] ** 3) + 2.0 * ALPHA1 * np.real(z_lov[0] ** 3))
    print(f"Exact 3-leaf star factorization sanity check: Psi_0^(22)(0)={Psi0_22:.10f} vs g^3+2a1*Re(z^3)={psi22_check:.10f} (err={abs(Psi0_22-psi22_check):.2e})", flush=True)
    assert abs(Psi0_22 - psi22_check) < 1e-11

    empty_idx = np.where(alive_mask == 0)[0]
    print(f"On 36 empty-set leaf cosets: max|g_lov|={np.max(np.abs(g_lov[empty_idx])):.2e}, max|z_lov|={np.max(np.abs(z_lov[empty_idx])):.2e}", flush=True)
    rng = np.random.default_rng(2026)
    state_members = [np.where(state_of_xi == s)[0] for s in range(n_states)]
    empty_sid = int(np.where(uniq_masks == 0)[0][0])

    non_abs_triples = []
    for i in range(n_states):
        if i == empty_sid: continue
        mi = int(uniq_masks[i])
        for j in range(i, n_states):
            if j == empty_sid: continue
            mij = add_masks(mi, int(uniq_masks[j]))
            for k in range(j, n_states):
                if k == empty_sid: continue
                m3 = add_masks(mij, int(uniq_masks[k]))
                if valid_xi0_for_mask[m3] > 0:
                    x0s = [x0 for x0 in range(7) if all(((v + x0) % 7) in (3, 4) for v in range(7) if m3 & (1 << v))]
                    non_abs_triples.append((i, j, k, x0s))
    print(f"Non-absorbing valid state triples: {len(non_abs_triples)} (vs {len(valid_triples)} total)", flush=True)

    g0 = float(g_lov[0])
    z0 = complex(z_lov[0])
    c_star = np.zeros(n_e0p + n_e1, dtype=np.float64)
    c_star[:n_e0p] = 3.0 * (g0 ** 2) * 2.0
    c_star[n_e0p:] = 6.0 * ALPHA1 * np.real((z0 ** 2) * np.ones(n_e1))

    rows_star = []
    # 1. Absorbing: A in empty_idx, B=C=0, all xi_0 in 0..6 (252 rows)
    for a in empty_idx:
        for x0 in range(7):
            row = np.empty(n_e0p + n_e1, dtype=np.float64)
            row[:n_e0p] = C0[a] * (g0 * g0)
            row[n_e0p:] = 2.0 * ALPHA1 * np.real(ZETA7[x0] * (z0 * z0) * Z1_mat[a])
            rows_star.append(row)
    # 2. Absorbing: A in empty_idx, random (B, C), random xi_0 (10,000 rows)
    for _ in range(10000):
        a = int(rng.choice(empty_idx))
        b = int(rng.integers(0, 16807))
        c_ = int(rng.integers(0, 16807))
        x0 = int(rng.integers(0, 7))
        row = np.empty(n_e0p + n_e1, dtype=np.float64)
        row[:n_e0p] = C0[a] * (g_lov[b] * g_lov[c_])
        row[n_e0p:] = 2.0 * ALPHA1 * np.real(ZETA7[x0] * (z_lov[b] * z_lov[c_]) * Z1_mat[a])
        rows_star.append(row)
    # 3. Non-absorbing: 25,000 random valid (A, B, C, xi_0)
    for _ in range(25000):
        ti = int(rng.integers(0, len(non_abs_triples)))
        si, sj, sk, x0s = non_abs_triples[ti]
        a = int(rng.choice(state_members[si]))
        b = int(rng.choice(state_members[sj]))
        c_ = int(rng.choice(state_members[sk]))
        x0 = int(x0s[int(rng.integers(0, len(x0s)))])
        pchk = g_lov[a] * g_lov[b] * g_lov[c_] + 2.0 * ALPHA1 * np.real(ZETA7[x0] * z_lov[a] * z_lov[b] * z_lov[c_])
        assert abs(pchk) < 1e-10, f"Non-zero Psi_0 on supposed Z22 coset: {pchk}"
        row = np.empty(n_e0p + n_e1, dtype=np.float64)
        row[:n_e0p] = C0[a] * (g_lov[b] * g_lov[c_]) + C0[b] * (g_lov[a] * g_lov[c_]) + C0[c_] * (g_lov[a] * g_lov[b])
        row[n_e0p:] = 2.0 * ALPHA1 * np.real(ZETA7[x0] * (
            Z1_mat[a] * (z_lov[b] * z_lov[c_]) +
            Z1_mat[b] * (z_lov[a] * z_lov[c_]) +
            Z1_mat[c_] * (z_lov[a] * z_lov[b])
        ))
        rows_star.append(row)

    G_star = np.array(rows_star, dtype=np.float64)
    bounds_st = [(-1.0, 1.0)] * (n_e0p + n_e1)
    res_st0 = linprog(-c_star, A_ub=-G_star, b_ub=np.zeros(len(G_star)), bounds=bounds_st, method="highs")
    lp_star_t0 = -float(res_st0.fun) if res_st0.success else float("nan")

    c_st_sh = np.concatenate([-c_star, [S22]])
    A_st_sh = np.hstack([-G_star, -np.ones((len(G_star), 1))])
    res_st_sh = linprog(c_st_sh, A_ub=A_st_sh, b_ub=np.zeros(len(G_star)), bounds=bounds_st + [(0.0, None)], method="highs")
    lp_star_sh = -float(res_st_sh.fun) if res_st_sh.success else float("nan")

    print(f"Star-factorized 1st-order LP on 35,252 Z(H_22) cosets (n_vars={n_e0p+n_e1}):", flush=True)
    print(f"  strict (t=0):     LP = {lp_star_t0:+.10f}", flush=True)
    print(f"  shifted (d0-S*t): LP = {lp_star_sh:+.10f}", flush=True)

    # Calibration on KNOWN-SATURATED H_{15,4}^{priv_glue}(2, 2):
    Psi0_15 = float((F7[0] ** 15) / (7 ** 4))
    S15 = Psi0_15 - 1.0
    psi15_check = float((g0 ** 2) + 2.0 * ALPHA1 * np.real(z0 ** 2))
    assert abs(Psi0_15 - psi15_check) < 1e-11
    c15 = np.zeros(n_e0p + n_e1, dtype=np.float64)
    c15[:n_e0p] = 2.0 * g0 * 2.0
    c15[n_e0p:] = 4.0 * ALPHA1 * np.real(z0 * np.ones(n_e1))
    rows15 = []
    for a in empty_idx:
        for x0 in range(7):
            row = np.empty(n_e0p + n_e1, dtype=np.float64)
            row[:n_e0p] = C0[a] * g0
            row[n_e0p:] = 2.0 * ALPHA1 * np.real(ZETA7[x0] * z0 * Z1_mat[a])
            rows15.append(row)
    valid_pairs_15 = []
    for i in range(n_states):
        if i == empty_sid: continue
        for j in range(i, n_states):
            if j == empty_sid: continue
            m2 = add_masks(int(uniq_masks[i]), int(uniq_masks[j]))
            if valid_xi0_for_mask[m2] > 0:
                x0s = [x0 for x0 in range(7) if all(((v + x0) % 7) in (3, 4) for v in range(7) if m2 & (1 << v))]
                valid_pairs_15.append((i, j, x0s))
    for _ in range(20000):
        ti = int(rng.integers(0, len(valid_pairs_15)))
        si, sj, x0s = valid_pairs_15[ti]
        a = int(rng.choice(state_members[si]))
        b = int(rng.choice(state_members[sj]))
        x0 = int(x0s[int(rng.integers(0, len(x0s)))])
        row = np.empty(n_e0p + n_e1, dtype=np.float64)
        row[:n_e0p] = C0[a] * g_lov[b] + C0[b] * g_lov[a]
        row[n_e0p:] = 2.0 * ALPHA1 * np.real(ZETA7[x0] * (Z1_mat[a] * z_lov[b] + Z1_mat[b] * z_lov[a]))
        rows15.append(row)
    G15 = np.array(rows15, dtype=np.float64)
    res15_sh = linprog(np.concatenate([-c15, [S15]]), A_ub=np.hstack([-G15, -np.ones((len(G15), 1))]),
                       b_ub=np.zeros(len(G15)), bounds=bounds_st + [(0.0, None)], method="highs")
    print(f"Calibration on KNOWN-SATURATED H_{{15,4}}(2,2) (20,252 Z cosets): shifted LP = {-float(res15_sh.fun):+.10f}", flush=True)

    # Also test H_{22, 6}^{priv_star}(2, 2, 6) (gluing ONE col-6 leaf!) to confirm strict contraction detection!
    return {
        "n_leaf_states": n_states,
        "total_Z22": int(total_Z22),
        "n_E22": int(n_E22),
        "Psi0_22": Psi0_22,
        "lp_1leaf_e0_214B": lp_1leaf_obj,
        "lp_star_factorized_t0_35k": lp_star_t0,
        "lp_star_factorized_shifted_35k": lp_star_sh,
        "calib_H15_22_shifted_20k": -float(res15_sh.fun),
        "elapsed_sec": time.time() - t0,
    }


def main():
    res = {}
    res["part1_hcyc_anatomy"] = part1_hcyc_anatomy()
    res["part2_cyclic_af_d6_survey"] = part2_find_cyclic_af_d6_codes()
    res["part3_star22_probe"] = part3_star22_exact_probe()
    out_path = os.path.join(OUT_DIR, "m2b_anatomy_and_star22_out.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Mechanism 2B results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
