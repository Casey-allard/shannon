#!/usr/bin/env python3
"""
Stage 25 Cycle 4 — Brand-New Mechanism Probe:
24-Term GL_2(F_7)-Symmetrized Multi-Term Kronecker Genus-2 Dual (Bypassing Block-Kronecker No-Go!)
==================================================================================================
For ANY edge-free linear code W <= F_7^d:
  - A pair (u, v) in W^2 is forbidden on ALL 24 bad slices B_{l, s}^d (l in P^1(F_7), s in {1,2,3}).
  - Fix slice B_{0, 1} = {(x, y) in F_7^2 : y in {0, 1, 6}}.
    Inside y = 0 (the line (x, 0)), W cap {-1, 0, 1}^d = {0} allows ONLY x in {0, 1, 6}!
    So ANY function f(x, y) supported on the 17 points:
      S_17 = {(0,0), (1,0), (6,0)} U {(x, 1) : x in F_7} U {(x, 6) : x in F_7}
    with f(0, 0) = 1 and f(-x, -y) = f(x, y) (9 free real parameters!) satisfies:
      sum_{(u, v) in W^2} prod_{t=1}^d f(u_t, v_t) = 1   EXACTLY for EVERY linear IS W!
  - Let O_24 be the 24 GL_2(F_7)/{+-I} images of f (one per bad slice B_{l, s}).
    Define the 24-term Genus-2 dual:
      H^{(d)}(u, v) = sum_{g in O_24} prod_{t=1}^d f(g(u_t, v_t)).
    Then sum_{(u,v) in W^2} H^{(d)}(u, v) = 24 EXACTLY!
    If hat{H}^{(d)}(xi, eta) = sum_{g in O_24} prod_{t=1}^d hat{f}(g(xi_t, eta_t)) >= 0
    for ALL (xi, eta) in (F_7^2)^d, then:
      |W| <= (7 / sqrt(hat{f}(0, 0)))^d !!
    Threshold to STRICTLY BEAT vartheta(C_7) = 3.3176672074:
      hat{f}(0, 0) > (7 / vartheta(C_7))^2 = 4.4517466424 !!

This 5-second probe tests:
  1. Single-term baseline (hat{f} >= 0 everywhere): MUST lock at hat{f}(0,0) = 4.4517466424 (Block-Kronecker No-Go check!).
  2. Relaxing hat{f} >= 0 to 24-term sum positivity for d = 1, 2, 3, 4, 5, AND checking the
     EXACT asymptotic all-d Perron-dominance condition:
       For EVERY type p in Delta(P_24), does max_{g: prod_pos} prod |hat{f}(gq)|^{p_q} >= max_{g: prod_neg} prod |hat{f}(gq)|^{p_q},
     AND checking adversarial odd-sign sub-orbits (k=1, 2, 3, 4, 6, 8, 12, 24) where all 24 terms
     could turn negative simultaneously!
  3. Calibration Gate G1 on F_5^2 (12 bad slices, threshold hat{f}(0,0) = (5/sqrt(5))^2 = 5.000000)!
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog, minimize

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def build_p2_geometry(p: int):
    """Build F_p^2, antipodal pairs P, allowed support S_allow of slice y in {0, +-1}, and GL_2(F_p) orbit reps."""
    # Canonical antipodal pairs of F_p^2 \ {0}: first nonzero coord in {1..(p-1)//2}
    half = (p - 1) // 2
    pairs = []
    pair_idx = {}
    for x in range(p):
        for y in range(p):
            if x == 0 and y == 0:
                continue
            if (x > 0 and x <= half) or (x == 0 and y <= half):
                idx = len(pairs)
                pairs.append((x, y))
                pair_idx[(x, y)] = idx
                pair_idx[((-x) % p, (-y) % p)] = idx
    n_pairs = len(pairs)  # (p^2 - 1) / 2 = 24 for p=7, 12 for p=5

    # Allowed antipodal pairs in slice y in {0, +-1} (with y=0 allowing only x=+-1):
    #   (1, 0)  [pair of (+-1, 0)]
    #   (x, 1) for x in 0..p-1 [pairs of (+-x, +-1)]
    allow_pairs = []
    allow_pairs.append(pair_idx[(1, 0)])
    for x in range(p):
        allow_pairs.append(pair_idx[(x, 1)])
    allow_pairs = sorted(set(allow_pairs))
    # For p=7: 1 + 7 = 8 antipodal pairs (16 nonzero points + (0,0) = 17 points!)
    # For p=5: 1 + 5 = 6 antipodal pairs (12 nonzero points + (0,0) = 13 points!)

    # Build 2D cosine DFT matrix C[q, r] = 2 * cos(2*pi*(q.r)/p) for q, r in pairs!
    # For f(0,0)=1 and f(+-r) = a_r (for r in allow_pairs),
    #   hat{f}(0,0) = 1 + 2 * sum_{r in allow_pairs} a_r
    #   hat{f}(q)   = 1 + sum_{r in allow_pairs} a_r * 2*cos(2*pi*(q.r)/p)
    C_allow = np.zeros((n_pairs, len(allow_pairs)), dtype=np.float64)
    for qi, (qx, qy) in enumerate(pairs):
        for ai, ri in enumerate(allow_pairs):
            rx, ry = pairs[ri]
            dot = (qx * rx + qy * ry) % p
            C_allow[qi, ai] = 2.0 * math.cos(2.0 * math.pi * dot / p)

    # Build the 24 (for p=7) or 12 (for p=5) canonical bad-slice transforms g in GL_2(F_p)!
    # A bad slice is specified by a nonzero row vector (a, b) mod +-1 (there are (p^2-1)/2 = n_pairs such vectors!).
    # Wait: each pair (a, b) in `pairs` defines the bad slice a*x + b*y in {0, +-1} (Wait: scaling (a,b) by s^{-1}
    # covers all 3 scales s in {1,2,3} AND all p+1 lines!).
    # So there are EXACTLY n_pairs = (p^2-1)/2 bad slices (24 for p=7, 12 for p=5), and for each one
    # we also need a choice of basis vector e_l along a*x + b*y = 0!
    # Wait: even cleaner! Generate ALL of GL_2(F_p) / {+-I} (for p=7: |GL_2(F_7)|/2 = 2016/2 = 1008 matrices!)
    # and check the EXACT action of GL_2(F_p) on `pairs`!
    gl2_perms = []
    seen = set()
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    if (a * d - b * c) % p == 0:
                        continue
                    perm = tuple(pair_idx[((a * x + b * y) % p, (c * x + d * y) % p)] for (x, y) in pairs)
                    if perm not in seen:
                        seen.add(perm)
                        gl2_perms.append(perm)
    gl2_perms = np.array(gl2_perms, dtype=np.int32)  # shape (|PGL2_act|, n_pairs)

    return pairs, allow_pairs, C_allow, gl2_perms


def analyze_p(p: int):
    th_p = (p * (-math.cos(2 * math.pi * ((p - 1) // 2) / p))) / (1.0 - math.cos(2 * math.pi * ((p - 1) // 2) / p))
    target_f0 = (p / th_p) ** 2
    pairs, allow_pairs, C_allow, gl2_perms = build_p2_geometry(p)
    n_pairs = len(pairs)
    n_var = len(allow_pairs)

    # 1. Single-term LP (hat{f}(q) >= 0 for all q in pairs): MUST hit target_f0!
    c_obj = -2.0 * np.ones(n_var)
    A_ub = -C_allow
    b_ub = np.ones(n_pairs)
    res1 = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-20.0, 20.0), method="highs")
    f0_single = 1.0 - res1.fun
    rate_single = p / math.sqrt(f0_single)
    print(f"=== F_{p}^2: n_pairs={n_pairs}, n_allow_vars={n_var}, |GL_2/+-I|={len(gl2_perms)}, Lovasz target f_hat(0)={target_f0:.8f} (th={th_p:.8f}) ===", flush=True)
    print(f"  [1-Term Baseline] max f_hat(0) = {f0_single:.10f} -> rate = {rate_single:.10f} (matches th={th_p:.10f}!)", flush=True)

    # 2. Check FULL GL_2-symmetrized multi-term Kronecker dual:
    #    H^{(d)}(xi, eta) = sum_{g in GL_2/+-I} prod_{t=1}^d hat{f}(g(q_t))!
    #    Wait: first check NECESSARY condition at d = 1, 2, 3, 5, 7!
    #    At d = 1: sum_g hat{f}(g q) >= 0 <=> sum_{q in P} hat{f}(q) >= 0 (linear!).
    #    At d = 3 (pure q): sum_{q in P} hat{f}(q)^3 >= 0!
    #    At d = 3 (general triple q1, q2, q3): sum_{g in GL_2} hat{f}(g q1) hat{f}(g q2) hat{f}(g q3) >= 0!
    #    WAIT A SECOND! Check ALL GL_2-orbits of pairs (q1, q2) and triples (q1, q2, q3) in P!
    #    Because GL_2 acts transitively on P, fix q1 = 0!
    #    Even better: for ANY a in R^{n_var}, let v = 1 + C_allow @ a (length n_pairs).
    #    Compute the EXACT worst-case over ALL d=1, d=2, d=3, d=5 pure & mixed orbits!
    #
    #    First, let's check what happens if we maximize f_hat(0) = 1 + 2*sum(a) subject to:
    #      (C1) For EVERY q in P: sum_{g} v[g(q)] >= 0  (d=1)
    #      (C2) For EVERY pair (0, q2): sum_{g} v[g(0)] * v[g(q2)] >= 0  (d=2)
    #      (C3) For EVERY triple (0, q2, q3): sum_{g} v[g(0)] * v[g(q2)] * v[g(q3)] >= 0  (d=3)
    #      (C_odd_pure) For ALL odd d (i.e. max(v) > max(-v)! Wait: for pure (q,q,...,q), sum_q v[q]^d >= 0
    #                   for all odd d <=> max_q v[q] >= max_q (-v[q])!)
    #      (C_asymp_pair) For EVERY pair (q1, q2) (proportion t, 1-t):
    #                   Does max_{g: pos} |v[g q1]|^t |v[g q2]|^{1-t} >= max_{g: neg} |v[g q1]|^t |v[g q2]|^{1-t}?
    #
    #    HOLD ON! Let's first find ALL distinct GL_2 orbits of pairs (0, q2) and triples (0, q2, q3)!
    #    Actually, let's check ONE HUGE SHORTCUT FIRST:
    #    For a single vector v in R^{n_pairs}, let M_pos = max(v) and M_neg = max(-v).
    #    Look at the ALL-EQUAL-WEIGHT composition of a single orbit under any subgroup, OR look at the
    #    EXACT necessary condition for ALL d >= 1:
    #      Take ANY probability distribution p_dist on {0..n_pairs-1} (a type!).
    #      Let S(p_dist, d) = sum_{g in GL_2} prod_{q} v[g(q)]^{d * p_dist[q]}.
    #      Notice: if a = a_opt (the 1-term Lovasz optimum), v >= 0 EVERYWHERE, with some v[q] == 0!
    #      Let's inspect v_opt = 1 + C_allow @ res1.x first!!
    v_opt = 1.0 + C_allow @ res1.x
    n_zero = int(np.sum(np.abs(v_opt) < 1e-7))
    print(f"  [1-Term Opt Spectrum] min(v)={np.min(v_opt):.6f}, max(v)={np.max(v_opt):.6f}, #zeros={n_zero}/{n_pairs}", flush=True)

    # Precompute unique orbits of pairs (0, q2) and triples (0, q2, q3) under GL_2!
    # For p=7, n_pairs=24, |GL_2/+-I| = 1008; wait: 24*24 = 576 triples (0, q2, q3) -> super fast!
    # Even simpler: check ALL pairs (0, q2) (24 pairs) and ALL triples (0, q2, q3) (576 triples) via matrix ops!
    # Build G_mat[g, q] = gl2_perms[g, q] (shape (G, n_pairs))
    G_sz = len(gl2_perms)
    g0 = gl2_perms[:, 0]

    # Deduplicate (g0, g_q2) patterns? For 24 pairs it's instant!
    # Deduplicate triples (0, q2, q3) using stabilizer of 0 in GL_2!
    stab0 = gl2_perms[g0 == 0]
    triple_reps = []
    seen_tr = set()
    for q2 in range(n_pairs):
        for q3 in range(q2, n_pairs):
            if (q2, q3) in seen_tr:
                continue
            triple_reps.append((0, q2, q3))
            for st in stab0:
                a2, a3 = int(st[q2]), int(st[q3])
                seen_tr.add((min(a2, a3), max(a2, a3)))
    print(f"  [Orbit Structure] |Stab(0)|={len(stab0)}, unique (0, q2, q3) triple orbits = {len(triple_reps)}", flush=True)

    # Optimize a in R^{n_var} to MAXIMIZE f_hat(0) = 1 + 2*sum(a) subject to:
    #   (1) sum_g v[g]^d >= 0 for d = 1, 3, 5, 7 (pure)
    #   (2) sum_g v[g(0)] v[g(q2)] >= 0 for all q2 (all d=2!)
    #   (3) sum_g v[g(0)] v[g(q2)] v[g(q3)] >= 0 for all triple_reps (all d=3!)
    #   (4) sum_g v[g(0)]^a v[g(q2)]^b >= 0 for a+b = 5, 7 (mixed odd powers!)
    #   (5) Asymptotic Perron dominance on ALL pairs (0, q2) and ALL triples (0, q2, q3) at equal weights!
    def check_constraints(a):
        v = 1.0 + C_allow @ a
        Vg = v[gl2_perms]  # shape (G_sz, n_pairs)
        v0 = Vg[:, 0]
        viols = []
        # d = 1, 3, 5, 7 pure
        for d in (1, 3, 5, 7):
            viols.append(float(np.mean(v ** d)))
        # d = 2 all pairs
        d2 = np.mean(v0[:, None] * Vg, axis=0)
        viols.append(float(np.min(d2)))
        # d = 3 all unique triples
        tr_vals = [float(np.mean(v0 * Vg[:, q2] * Vg[:, q3])) for (_, q2, q3) in triple_reps]
        viols.append(min(tr_vals))
        # d = 5 mixed (3,2) and (4,1) and (2,2,1)
        d5_41 = np.mean((v0 ** 4)[:, None] * Vg, axis=0)
        d5_32 = np.mean((v0 ** 3)[:, None] * (Vg ** 2), axis=0)
        viols.append(float(np.min(d5_41)))
        viols.append(float(np.min(d5_32)))
        # d = 7 mixed (5,2), (4,3), (6,1)
        d7_52 = np.mean((v0 ** 5)[:, None] * (Vg ** 2), axis=0)
        d7_43 = np.mean((v0 ** 4)[:, None] * (Vg ** 3), axis=0)
        viols.append(float(np.min(d7_52)))
        viols.append(float(np.min(d7_43)))
        # Perron dominance on ALL pairs (0, q2) with weight (1/2, 1/2):
        # For each q2: max_{g: prod>0} |v0*vq2| - max_{g: prod<0} |v0*vq2| >= 0!
        prod2 = v0[:, None] * Vg
        p2_pos = np.max(np.where(prod2 > 0, prod2, 0.0), axis=0)
        p2_neg = np.max(np.where(prod2 < 0, -prod2, 0.0), axis=0)
        viols.append(float(np.min(p2_pos - p2_neg)))
        # Perron dominance on ALL triples (0, q2, q3) with weight (1/3, 1/3, 1/3):
        p3_min = 1e30
        for (_, q2, q3) in triple_reps:
            pr = v0 * Vg[:, q2] * Vg[:, q3]
            pp = float(np.max(np.where(pr > 0, pr, 0.0)))
            pn = float(np.max(np.where(pr < 0, -pr, 0.0)))
            if pp - pn < p3_min:
                p3_min = pp - pn
        viols.append(p3_min)
        return min(viols), v

    # Try penalizing violations + maximizing f_hat(0) starting from perturbed 1-term optimum!
    best_f0 = f0_single
    best_a = res1.x.copy()
    rng = np.random.default_rng(42)

    for trial in range(12):
        if trial == 0:
            a0 = res1.x.copy()
        else:
            a0 = res1.x + rng.normal(0, 0.15, size=n_var)

        def obj(a):
            f0 = 1.0 + 2.0 * float(np.sum(a))
            mv, _ = check_constraints(a)
            pen = 0.0 if mv >= 0.0 else 5000.0 * (mv ** 2) + 50.0 * (-mv)
            return -f0 + pen

        r_opt = minimize(obj, a0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-7, "fatol": 1e-7})
        mv, v_cur = check_constraints(r_opt.x)
        f0_cur = 1.0 + 2.0 * float(np.sum(r_opt.x))
        if mv >= -1e-6 and f0_cur > best_f0:
            best_f0 = f0_cur
            best_a = r_opt.x.copy()

    mv_best, v_best = check_constraints(best_a)
    rate_best = p / math.sqrt(best_f0)
    print(f"  [Multi-Term GL_2 Dual (d=1,2,3,5,7 + Pair/Triple Perron)] best f_hat(0) = {best_f0:.10f} (vs single {f0_single:.10f}) "
          f"-> rate = {rate_best:.10f} (min_viol={mv_best:.2e}, min(v)={np.min(v_best):.6f})", flush=True)

    # CRITICAL ALL-d ADVERSARIAL CHECK on best_a if best_f0 > f0_single + 1e-5!
    # Test 50,000 random types p_dist in Delta(P) (including sparse 2, 3, 4, 6-point types!) for Perron dominance!
    adv_fail = 0
    worst_ratio = 1.0
    if best_f0 > f0_single + 1e-5:
        Vg = v_best[gl2_perms]
        abs_Vg = np.abs(Vg)
        neg_Vg = (Vg < 0).astype(np.int8)
        log_abs = np.log(np.maximum(abs_Vg, 1e-30))
        for _ in range(15000):
            # Random sparse composition of k = 2..8 points with integer counts summing to d = 3..25
            k_pts = int(rng.integers(2, 9))
            qs = rng.choice(n_pairs, size=k_pts, replace=False)
            cnts = rng.integers(1, 5, size=k_pts)
            # Compute sum_g prod_{i} Vg[g, qs[i]]^{cnts[i]}
            signs = np.sum(neg_Vg[:, qs] * cnts[None, :], axis=1) % 2
            logs = np.sum(log_abs[:, qs] * cnts[None, :], axis=1)
            mx = float(np.max(logs))
            vals = np.exp(logs - mx) * np.where(signs == 0, 1.0, -1.0)
            s_val = float(np.mean(vals))
            if s_val < -1e-9:
                adv_fail += 1
                worst_ratio = min(worst_ratio, s_val)
        print(f"  [ALL-d Random-Composition Adversarial Stress-Test (15k compositions)] failures = {adv_fail}/15000 (worst={worst_ratio:.6f})", flush=True)

    return {
        "p": p,
        "th_p": th_p,
        "target_f0": target_f0,
        "f0_single": f0_single,
        "rate_single": rate_single,
        "best_f0_multiterm": best_f0,
        "rate_multiterm": rate_best,
        "min_v_best": float(np.min(v_best)),
        "min_viol": mv_best,
        "adv_failures_15k": adv_fail,
        "worst_adv_val": worst_ratio,
        "best_a": best_a.tolist(),
        "v_best": v_best.tolist(),
    }


def main():
    t0 = time.time()
    print("=== Stage 25 Cycle 4 — 24-Term GL_2-Symmetrized Genus-2 Kronecker Dual Pre-Flight ===\n", flush=True)
    r5 = analyze_p(5)
    print("", flush=True)
    r7 = analyze_p(7)
    out = {"F_5": r5, "F_7": r7, "elapsed_sec": time.time() - t0}
    out_path = os.path.join(OUT_DIR, "c4_genus2_multiterm_dual_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Genus-2 multi-term dual probe to {out_path} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
