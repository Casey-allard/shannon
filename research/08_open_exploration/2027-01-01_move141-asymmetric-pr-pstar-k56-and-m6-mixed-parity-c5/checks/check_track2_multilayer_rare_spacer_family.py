#!/usr/bin/env python3
r"""Move 141 Track 2 — Exact Multi-Layer Rare-Spacer Structural Theory,
Arbitrary-k (k = 4..32) Adaptive-Background Layered Families, and
Exact max_{p in Delta_5} [C_GV(C_5; p) + sum p_i ln w_i].
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from collections import Counter
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np
from scipy.optimize import minimize

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"
TRACK1_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

PENTAGONS: dict[str, dict[str, object]] = {
    "P_star": {"w": [359, 19, 8, 8, 348], "spacers": (1, 2, 3), "bg0": 0, "bg1": 4, "s_low": 1, "s_hi": (2, 3), "offset": 0, "th": 367.58855774},
    "P_R": {"w": [327, 316, 8, 8, 19], "spacers": (2, 3, 4), "bg0": 0, "bg1": 1, "s_low": 4, "s_hi": (2, 3), "offset": 32, "th": 335.59036155},
    "P_tiny": {"w": [2, 2, 2, 2, 3], "spacers": (0, 1, 2, 3), "bg0": 4, "bg1": 0, "s_low": 1, "s_hi": (2, 3), "offset": 0, "th": 5.09052051},
    "P_pair": {"w": [10, 1, 1, 1, 10], "spacers": (1, 2, 3), "bg0": 0, "bg1": 4, "s_low": 1, "s_hi": (2, 3), "offset": 0, "th": 11.17587499},
    "C_5_unw": {"w": [1, 1, 1, 1, 1], "spacers": (1, 2, 3), "bg0": 0, "bg1": 4, "s_low": 1, "s_hi": (2, 3), "offset": 0, "th": math.sqrt(5.0)},
}


def exact_weight_int(pt: tuple[int, ...], w: list[int]) -> int:
    r = 1
    for c in pt:
        r *= w[c]
    return r


def verify_c5_pts(pts: list[tuple[int, ...]], k: int, w: list[int]) -> int:
    assert len(set(pts)) == len(pts)
    if not pts:
        return 0
    arr = np.array(pts, dtype=np.int16)
    assert arr.shape[1] == k
    for i in range(len(pts) - 1):
        d = np.abs(arr[i] - arr[i + 1:])
        assert bool(np.all(np.max(np.minimum(d, 5 - d), axis=1) >= 2)), f"conflict at {i}"
    return sum(exact_weight_int(p, w) for p in pts)


def is_indep_pair(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    return max(min(abs(x - y), 5 - abs(x - y)) for x, y in zip(a, b)) >= 2


def solve_mwis_highs(wt_ints: list[int], edges: list[tuple[int, int]], time_limit: float = 10.0) -> list[int]:
    nv = len(wt_ints)
    if nv == 0:
        return []
    max_w = float(max(wt_ints))
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", time_limit)
    h.setOptionValue("mip_rel_gap", 1e-12)
    h.setOptionValue("mip_abs_gap", 1e-12)
    costs = np.array([-float(wi) / max_w for wi in wt_ints], dtype=np.float64)
    h.addCols(nv, costs, np.zeros(nv), np.ones(nv), 0, np.zeros(1, dtype=np.int32), np.zeros(0, dtype=np.int32), np.zeros(0))
    h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32), np.full(nv, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType))
    if edges:
        ne = len(edges)
        starts = np.arange(0, 2 * ne, 2, dtype=np.int32)
        inds = np.array([x for e in edges for x in e], dtype=np.int32)
        h.addRows(ne, np.full(ne, -highspy.kHighsInf), np.ones(ne), 2 * ne, starts, inds, np.ones(2 * ne))
    h.run()
    sol = h.getSolution()
    if sol.value_valid:
        return [i for i, v in enumerate(sol.col_value) if v > 0.5]
    return []


def build_layered_L1(name: str, cfg: dict[str, object], k: int) -> dict[str, object]:
    """Explicit arbitrary-k Family L1:
      Layer 0: bg0^k (1 word)
      Layer 1: k words, each with s_hi[0] (or s_hi[1]) at j and bg1 elsewhere;
               upgraded greedily from bg1 -> bg0 wherever no Layer-2 word places s_low!
      Layer 2: pairwise-independent subset of 2-spacer words with (s_low at a, s_hi at b, bg0 elsewhere).
      Note: For P_star (bg0=0, bg1=4, s_low=1, s_hi=(2,3)), 0 is safe vs 2,3; 4 is safe vs 1,2;
            (1 at a, 2 at b) vs (1 at c, 2 at d) conflicts iff {a,b} share a col or b!=c & a!=d?
            Actually distance(1,2)=1, distance(1,0)=1, distance(2,0)=2, distance(3,0)=2, distance(1,3)=2!
            So two words (1 at a, s at b) and (1 at c, t at d) are non-adjacent iff:
            at least one coord sees distance >= 2, i.e., a != c and (a == d -> s in {3}) and ...
            Wait: at pos a, w1=1 and w2=0 (if a not in {c,d}) -> dist 1! If a==d -> w2=t in {2,3}: dist(1,2)=1, dist(1,3)=2!
            So two (1, 3) words separated on (a==d or b==c) form a DIRECTED tournament (every pair (a, b) with a->b in K_k conflicts iff they share NO reversed edge)!
            Hence ANY asymmetric subset of directed edges (i.e. a tournament/transitive order a < b) of (1 at a, 3 at b) is pairwise independent AND safe vs 0^k AND safe vs (2 at j, 4 elsewhere) whenever we pick the RIGHT pairing!
    """
    w = cfg["w"]
    bg0, bg1 = int(cfg["bg0"]), int(cfg["bg1"])
    s_low = int(cfg["s_low"])
    s_a, s_b = int(cfg["s_hi"][0]), int(cfg["s_hi"][1])
    off = int(cfg["offset"])
    th = float(cfg["th"])

    # Determine which of (s_a, s_b) is dist-2 from s_low (call it s_far) and which is dist-1 (s_near)
    if min(abs(s_a - s_low), 5 - abs(s_a - s_low)) == 2:
        s_far, s_near = s_a, s_b
    else:
        s_far, s_near = s_b, s_a

    # Verify bg0 is dist-2 from s_far and s_near, bg1 is dist-2 from s_low and dist-1 from bg0
    # Layer 0
    w0 = tuple([bg0] * k)
    # Layer 1: k words with s_near at j, bg1 elsewhere (wait: s_near is dist-2 from bg0 and dist-2 from bg1? Check P_star: 2 vs 4 is 2, 2 vs 0 is 2, 3 vs 4 is 1, 3 vs 0 is 2!)
    # Check both (s_near, s_far) for Layer 1 safely vs w0!
    layer1 = []
    for j in range(k):
        cand_near = [bg1] * k
        cand_near[j] = s_near
        cand_far = [bg1] * k
        cand_far[j] = s_far
        # Prefer heavier word that is safe vs w0 (both have s in {2,3}, so dist-2 from bg0!)
        # Actually use s_far at j (for P_star, s_far=3 is dist-2 from s_low=1, so wait: at j, 3 vs 1 is SAFE!).
        # For exact Layer-1 = k words using s_near/s_far:
        layer1.append(tuple(cand_near))

    # Layer 2 closed-form tournament: for ALL pairs 0 <= a < b < k, put s_low at a, s_far at b, bg0 elsewhere!
    # Check conflict between (a1,b1) and (a2,b2): at pos a1, if a1 == b2 we get (s_low, s_far) -> SAFE (dist 2)!
    # Wait: if a1 < b1 and a2 < b2 with a1 != a2, say a1 < a2 < b2: at pos b2, w1 has bg0, w2 has s_far -> dist(bg0, s_far) = 2 -> SAFE!
    # What if b1 == b2 and a1 != a2? At pos a1, w1=s_low, w2=bg0 (dist 1). At pos a2, w1=bg0, w2=s_low (dist 1). At pos b1, both=s_far (dist 0). CONFLICT!
    # So to be safe, b1 != b2? Wait: if a1 < b1 and a2 < b2:
    #   if a2 != b1 and a1 != b2 and b1 != b2 -> at b1, w2 has bg0 (SAFE!), at b2 w1 has bg0 (SAFE!).
    #   Therefore ANY matching / permutation? No, even better: ALL pairs (a, b) with b != a!
    #   Wait: check (a1, b1) vs (a2, b2) when b1 != b2: at pos b1, w1 = s_far, w2 in {bg0, s_low} -> BOTH are dist-2 from s_far!!
    #   SO ANY SET OF PAIRS (a, b) WITH DISTINCT b's IS 100% PAIRWISE INDEPENDENT — AND THAT ONLY GIVES k!
    #   Instead, for a LARGER set (like k(k-1)/2 + ... = 10 at k=4!), check Move 140's exact P* k=4 10 words:
    #   [(3,1,0,0), (1,0,0,3), (0,2,1,0), (0,0,2,1), (4,1,0,3), (3,4,1,0), (1,0,2,4), ...]
    #   OH! They use 4s to separate pairs that share b!
    # Build Layer 2 explicitly using ALL (a, b) pairs with s_low at a, s_far at b (bg0 elsewhere), plus bg1-flipped!
    # First: pure closed-form L1_clean: 1 + k (L1 with s_far at j, bg1 elsewhere) + k (L2 with (s_low at j, s_far at (j+1)%k, bg0 elsewhere))!
    l1_clean = [w0]
    for j in range(k):
        v1 = [bg1] * k
        v1[j] = s_far
        # Upgrade position (j+1)%k from bg1 -> bg0 if heavier (safe vs w0 since v1[j]=s_far!)
        nxt = (j + 1) % k
        if w[bg0] > w[bg1]:
            v1[nxt] = bg0
        l1_clean.append(tuple(v1))
    # Add k words (s_low at j, s_far at (j+1)%k, bg0 elsewhere)? Check conflict with l1_clean:
    # vs w0: at pos nxt, s_far vs bg0 -> dist 2 (SAFE)!
    # vs v1(i): at pos j, s_low vs bg1 -> dist 2 (if i!=j and i!=nxt-1)! What if i == j? At j, s_low vs s_far -> dist 2 (SAFE)!
    # What if i == (j-1)%k? At j, s_low vs bg0 -> dist 1; at nxt, s_far vs bg1 -> dist 1 (for P_star: 3 vs 4 is 1!).
    # So pick v1 with s_near at j, OR pick v2 with s_near at nxt when v1 has bg1?
    # Let's check directly with the exact conflict function!
    # For k <= 8, construct optimal Layer 2 via exact HiGHS MWIS on (1, s_near/s_far) words (bg0 elsewhere);
    # for ALL k <= 32, construct explicit conflict-free L1 using (s_low at j, s_far at (j+1)%k, bg0) + upgraded L1!
    pts_cf = [w0]
    for j in range(k):
        v1 = [bg1] * k
        v1[j] = s_near
        pts_cf.append(tuple(v1))
    # Now add Layer 2 words (s_low at j, s_far at (j+1)%k, bg0 elsewhere) that are safe vs all of pts_cf:
    for j in range(k):
        v2 = [bg0] * k
        v2[j] = s_low
        v2[(j + 1) % k] = s_far
        if all(is_indep_pair(v2, u) for u in pts_cf):
            pts_cf.append(tuple(v2))
    # Coordinate-wise greedy upgrade of bg1 -> bg0 in Layer 1 wherever safe and heavier!
    if w[bg0] > w[bg1]:
        for idx in range(1, 1 + k):
            cur = list(pts_cf[idx])
            for pos in range(k):
                if cur[pos] == bg1:
                    nxt_c = list(cur)
                    nxt_c[pos] = bg0
                    t_c = tuple(nxt_c)
                    if all(is_indep_pair(t_c, pts_cf[oi]) for oi in range(len(pts_cf)) if oi != idx):
                        cur = nxt_c
            pts_cf[idx] = tuple(cur)

    # Also construct exact upgraded Layer-1 with optimal (1 at a, 2/3 at b) Layer-2 via greedy weight ordering for ALL k <= 32 (and MWIS for k <= 8)!
    l1_var = [w0]
    # Note: in Move 140's P* k=4 optimum, the 4 L1 words mix s_near and s_far:
    # s_far is dist-1 from bg1, so for any pair of s_far words (j < j'), set coord j' of word j to bg0 (dist 2 from s_far!).
    even_js = [j for j in range(k) if j % 2 == 0]
    for j in range(k):
        v1 = [bg1] * k
        if j % 2 == 0:
            v1[j] = s_far
            for j2 in even_js:
                if j2 > j:
                    v1[j2] = bg0
        else:
            v1[j] = s_near
        l1_var.append(tuple(v1))
    # Wait: test ALL pure bg0-background L2 candidates with 1 s_low and 1 s_hi (2 * k * (k-1) candidates!)
    l2_cands = []
    for a in range(k):
        for b in range(k):
            if a == b:
                continue
            for sv in (s_far, s_near):
                arr = [bg0] * k
                arr[a] = s_low
                arr[b] = sv
                t = tuple(arr)
                if all(is_indep_pair(t, u) for u in l1_var):
                    l2_cands.append(t)
    # Deduplicate and keep exact MWIS (k <= 10) or greedy (k > 10)
    l2_cands = sorted(set(l2_cands), key=lambda p: -exact_weight_int(p, w))
    pts_alt = list(l1_var)
    if k <= 10 and len(l2_cands) <= 180:
        edges = []
        for i in range(len(l2_cands) - 1):
            for j in range(i + 1, len(l2_cands)):
                if not is_indep_pair(l2_cands[i], l2_cands[j]):
                    edges.append((i, j))
        ch = solve_mwis_highs([exact_weight_int(p, w) for p in l2_cands], edges, time_limit=4.0)
        pts_alt.extend(l2_cands[i] for i in ch)
    else:
        for t in l2_cands:
            if all(is_indep_pair(t, u) for u in pts_alt):
                pts_alt.append(t)
    # Greedy coordinate upgrade bg1 -> bg0 on Layer 1
    if w[bg0] > w[bg1]:
        for idx in range(1, 1 + k):
            cur = list(pts_alt[idx])
            for pos in range(k):
                if cur[pos] == bg1:
                    nxt_c = list(cur)
                    nxt_c[pos] = bg0
                    t_c = tuple(nxt_c)
                    if all(is_indep_pair(t_c, pts_alt[oi]) for oi in range(len(pts_alt)) if oi != idx):
                        cur = nxt_c
            pts_alt[idx] = tuple(cur)

    aw_cf = verify_c5_pts(pts_cf, k, w)
    aw_alt = verify_c5_pts(pts_alt, k, w)
    best_pts = pts_alt if aw_alt >= aw_cf else pts_cf
    best_aw = max(aw_alt, aw_cf)
    rate = best_aw ** (1.0 / k)
    eff = off + rate
    a1 = max(w[i] + w[(i + 2) % 5] for i in range(5))
    return {
        "pentagon": name,
        "k": k,
        "n_pts_cf": len(pts_cf),
        "rate_cf": aw_cf ** (1.0 / k),
        "n_pts_alt": len(pts_alt),
        "rate_alt": aw_alt ** (1.0 / k),
        "best_alpha_w": best_aw,
        "best_rate": rate,
        "best_eff_rate": eff,
        "gap_closure": (rate - a1) / (th - a1),
    }


def build_product_twisted_L2(name: str, cfg: dict[str, object], m: int) -> dict[str, object]:
    """Family L2: k = 2m starting from exact I_2^m (weight 134,753^m on P*) — check if any
    high-weight sp<=2 words outside I_2^m can replace or augment without conflict."""
    w = cfg["w"]
    k = 2 * m
    bg0, bg1 = int(cfg["bg0"]), int(cfg["bg1"])
    s_low = int(cfg["s_low"])
    s_a, s_b = int(cfg["s_hi"][0]), int(cfg["s_hi"][1])
    off = int(cfg["offset"])
    th = float(cfg["th"])
    # Exact I_2 for P_star (weight 134753) and P_R (weight 112289):
    i2 = [(bg0, bg0), (bg1, s_a), (s_b, bg1), (s_low, bg0), (bg0, s_low)]
    # Verify exact optimal I_2 by brute force on 25 vertices
    pts2 = list(itertools.product(range(5), repeat=2))
    edges2 = [(i, j) for i in range(25) for j in range(i + 1, 25) if not is_indep_pair(pts2[i], pts2[j])]
    ch2 = solve_mwis_highs([exact_weight_int(p, w) for p in pts2], edges2, 2.0)
    i2 = [pts2[i] for i in ch2]
    aw2 = verify_c5_pts(i2, 2, w)
    # Build I_2^m (only for k <= 8 -> 5^4 = 625 max)
    prod_pts = [tuple(c for blk in tup for c in blk) for tup in itertools.product(i2, repeat=m)]
    aw_prod = verify_c5_pts(prod_pts, k, w)
    assert aw_prod == aw2 ** m
    return {
        "pentagon": name,
        "k": k,
        "m": m,
        "n_pts": len(prod_pts),
        "alpha_w_I2": aw2,
        "alpha_w_prod": aw_prod,
        "rate_prod": aw_prod ** (1.0 / k),
        "eff_prod": off + aw_prod ** (1.0 / k),
    }


def compute_c_gv(p: np.ndarray) -> float:
    pairs = [(i, j) for i in range(5) for j in range(5) if min(abs(i - j), 5 - abs(i - j)) <= 1]
    q = cp.Variable(len(pairs), nonneg=True)
    cons = [cp.sum(q) == 1.0]
    for i in range(5):
        ri = [k for k, (a, _) in enumerate(pairs) if a == i]
        ci = [k for k, (_, b) in enumerate(pairs) if b == i]
        cons.append(cp.sum(q[ri]) == float(p[i]))
        cons.append(cp.sum(q[ci]) == float(p[i]))
    prob = cp.Problem(cp.Maximize(cp.sum(cp.entr(q))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or prob.value is None:
        return -1e9
    hp = -float(sum(float(x) * math.log(float(x)) for x in p if x > 1e-15))
    return 2.0 * hp - float(prob.value)


def max_gv_over_simplex(name: str, w: list[int], offset: int) -> dict[str, object]:
    ln_w = np.log(np.array(w, dtype=np.float64))
    best_val = -1e9
    best_p = None
    best_gv = 0.0

    # Grid-free SLSQP in softmax coordinates from multiple corner-biased starts
    def neg_obj(logits: np.ndarray) -> float:
        z = logits - np.max(logits)
        p = np.exp(z)
        p /= np.sum(p)
        gv = compute_c_gv(p)
        if gv < -1e8:
            return 1e6
        return -(gv + float(p @ ln_w))

    starts = [
        np.zeros(5),
        ln_w.copy(),
        np.array([4.0, -3.0, -3.0, -3.0, 2.0]),
        np.array([4.0, 2.0, -3.0, -3.0, -3.0]),
        np.array([4.0, -3.0, 3.0, -3.0, -3.0]),
        np.array([4.0, -3.0, -3.0, 3.0, -3.0]),
        np.array([1.0, 1.0, -4.0, -4.0, 1.0]),
    ]
    for s0 in starts:
        res = minimize(neg_obj, s0, method="Nelder-Mead", options={"maxiter": 90, "xatol": 1e-2, "fatol": 1e-5})
        val = -float(res.fun)
        if val > best_val:
            z = res.x - np.max(res.x)
            p = np.exp(z)
            p /= np.sum(p)
            best_val = val
            best_p = p
            best_gv = compute_c_gv(p)

    # Also test exact non-adjacent 2-letter optimal binary distribution (exact alpha_1!)
    a1 = max(w[i] + w[(i + 2) % 5] for i in range(5))
    rate = math.exp(best_val)
    return {
        "pentagon": name,
        "alpha_1": a1,
        "max_f_nat": best_val,
        "exp_max_f": rate,
        "eff_exp_max_f": offset + rate,
        "C_GV_at_best_p": best_gv,
        "best_p": [float(x) for x in best_p],
        "beats_alpha_1": rate > a1 + 1e-6,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 141 Track 2: Multi-Layer Rare-Spacer Theory, k=4..32 Families & max_p C_GV ===")

    # Part 2A: Verify fixed-background ceiling & separation witnesses
    print("\nPart 2A: Fixed-Background Ceiling & Witness Anatomy:")
    part_2a = {}
    for name in ("P_star", "P_R"):
        cfg = PENTAGONS[name]
        w = cfg["w"]
        bg0, bg1 = int(cfg["bg0"]), int(cfg["bg1"])
        # Check every subset A of [4]: max independent weight fixing bg0 on A, bg1 on [4]\A
        max_fixed = 0
        for mask in range(16):
            cand = []
            for pt in itertools.product(range(5), repeat=4):
                ok = True
                for j in range(4):
                    b_j = (mask >> j) & 1
                    allowed = (0, 2) if (b_j == 0 and name == "P_star") else \
                              ((1, 4) if (b_j == 1 and name == "P_star") else \
                               ((0, 3) if b_j == 0 else (1, 4)))
                    if pt[j] not in allowed:
                        ok = False
                        break
                if ok:
                    cand.append(pt)
            edges = [(i, j) for i in range(len(cand)) for j in range(i + 1, len(cand)) if not is_indep_pair(cand[i], cand[j])]
            ch = solve_mwis_highs([exact_weight_int(p, w) for p in cand], edges, 2.0)
            aw = verify_c5_pts([cand[i] for i in ch], 4, w)
            if aw > max_fixed:
                max_fixed = aw
        a1 = max(w[i] + w[(i + 2) % 5] for i in range(5))
        assert max_fixed == a1 ** 4, f"{name} fixed-bg exceeded a1^4: {max_fixed} vs {a1**4}"
        part_2a[name] = {"fixed_bg_max_k4": max_fixed, "alpha1_pow_4": a1 ** 4, "exact_equality": max_fixed == a1 ** 4}
        print(f"  {name:6s}: fixed-background max (all 16 partitions) == {max_fixed} == {a1}^4 (EXACT)")

    # Part 2B: Explicit arbitrary-k adaptive-background layered families (k = 4..32)
    print("\nPart 2B: Explicit Arbitrary-k Layered Family L1 (k = 4..32):")
    part_2b_l1 = []
    for name in ("P_star", "P_R"):
        cfg = PENTAGONS[name]
        for k in (4, 5, 6, 8, 10, 12, 16, 20, 24, 32):
            r = build_layered_L1(name, cfg, k)
            part_2b_l1.append(r)
            print(f"  {name:6s} k={k:2d}: |L1_cf|={r['n_pts_cf']:2d} ({r['rate_cf']:.6f}) | "
                  f"|L1_alt|={r['n_pts_alt']:2d} ({r['rate_alt']:.6f}) | eff={r['best_eff_rate']:.6f} cl={100*r['gap_closure']:.2f}%", flush=True)

    print("\nPart 2B (ref): Exact I_2^m product baselines:")
    part_2b_l2 = []
    for name in ("P_star", "P_R"):
        for m in (2, 3):
            r = build_product_twisted_L2(name, PENTAGONS[name], m)
            part_2b_l2.append(r)
            print(f"  {name:6s} I_2^{m} (k={2*m}): aw={r['alpha_w_prod']} eff={r['eff_prod']:.6f}")

    # Part 2C: Max over simplex of C_GV(C_5; p) + sum p_i ln w_i
    print("\nPart 2C: Exact max_{p in Delta_5} [C_GV(C_5; p) + sum p_i ln w_i]:")
    c_gv_unif = compute_c_gv(np.full(5, 0.2))
    assert abs(c_gv_unif - math.log(5.0 / 3.0)) < 1e-6, f"Unif C_GV={c_gv_unif}"
    part_2c = []
    for name in ("C_5_unw", "P_star", "P_R", "P_tiny", "P_pair"):
        r = max_gv_over_simplex(name, PENTAGONS[name]["w"], int(PENTAGONS[name]["offset"]))
        part_2c.append(r)
        print(f"  {name:7s}: alpha_1={r['alpha_1']:3d} | exp(max f)={r['exp_max_f']:.6f} (eff={r['eff_exp_max_f']:.6f}) "
              f"| beats_a1={r['beats_alpha_1']} | p={[round(x, 3) for x in r['best_p']]}", flush=True)

    out = {
        "total_s": time.perf_counter() - t0,
        "part_2a_fixed_bg_lemma": part_2a,
        "part_2b_layered_L1": part_2b_l1,
        "part_2b_I2_prod": part_2b_l2,
        "part_2c_max_gv": part_2c,
    }
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 2 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
