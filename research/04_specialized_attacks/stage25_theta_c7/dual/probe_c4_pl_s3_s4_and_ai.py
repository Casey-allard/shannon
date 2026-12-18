#!/usr/bin/env python3
"""
Stage 25 Cycle 4 — Fast Verification of:
  1. 1D Asymmetric Prekopa-Leindler on S_4 = {+-1, +-2} (target 2*theta = log_4 7 = 1.403677)
     and 3-fold on S_3 = {0, +-3} (target 3*theta = log_3 7 = 1.771244 -> kills 43.55% of
     pure-kernel line vs Gen 18's 2k=12 40.9%!).
  2. Architecture A-I (Thm C4-1 Surplus Chevalley-Warning & Thm C4-2 Subcode Truncation)
     empirical audit on EF(5,2), EF(10,4), EF(12,5).
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

from probe_m2_hcyc_cluster import F7, TH7

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
PHI7 = F7 / F7[0]
R_CRIT = 1.0 - math.log(TH7, 7)


def audit_pl_2fold(vals, label: str):
    """Adversarial audit of 2-fold asymmetric Prekopa-Leindler on `vals` subset Z_7."""
    m = len(vals)
    add_pairs = [[] for _ in range(7)]
    for i, vi in enumerate(vals):
        for j, vj in enumerate(vals):
            add_pairs[(vi + vj) % 7].append((i, j))
    n_sum = sum(1 for z in range(7) if len(add_pairs[z]) > 0)
    two_theta = math.log(n_sum) / math.log(m)
    theta = 0.5 * two_theta

    def ratio(a, b, th):
        sa, sb = float(np.sum(a)), float(np.sum(b))
        if sa <= 1e-18 or sb <= 1e-18:
            return 1e9
        lhs = 0.0
        for z in range(7):
            mx = 0.0
            for (i, j) in add_pairs[z]:
                v = a[i] * b[j]
                if v > mx:
                    mx = v
            if mx > 0.0:
                lhs += mx ** th
        return lhs / ((sa ** th) * (sb ** th))

    rng = np.random.default_rng(777 + m)
    def find_min(th):
        best = 1e9
        ba, bb = np.ones(m), np.ones(m)
        # All binary corners
        bins = [np.array([(mask >> i) & 1 for i in range(m)], dtype=float) for mask in range(1, 1 << m)]
        for v1 in bins:
            for v2 in bins:
                r = ratio(v1, v2, th)
                if r < best:
                    best, ba, bb = r, v1.copy(), v2.copy()
        # 50,000 random
        for t in range(50000):
            if t % 2 == 0:
                a = rng.exponential(1.0, size=m)
                b = rng.exponential(1.0, size=m)
            else:
                a = np.exp(rng.uniform(-6, 2, size=m))
                b = np.exp(rng.uniform(-6, 2, size=m))
            r = ratio(a, b, th)
            if r < best:
                best, ba, bb = r, a.copy(), b.copy()
        # Nelder-Mead
        for _ in range(25):
            x0 = rng.normal(0.0, 1.5, size=2 * m)
            res = minimize(lambda xy: ratio(np.exp(np.clip(xy[:m], -15, 15)), np.exp(np.clip(xy[m:], -15, 15)), th),
                           x0, method="Nelder-Mead", options={"maxiter": 2500})
            if res.fun < best:
                va = np.exp(np.clip(res.x[:m], -15, 15))
                vb = np.exp(np.clip(res.x[m:], -15, 15))
                best, ba, bb = float(res.fun), va / va.sum(), vb / vb.sum()
        return best, ba, bb

    r_min, ba, bb = find_min(theta)
    max_2th = two_theta
    if r_min < 1.0 - 1e-6:
        lo, hi = 1.0, two_theta
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            rm, _, _ = find_min(0.5 * mid)
            if rm >= 1.0 - 1e-6:
                lo = mid
            else:
                hi = mid
        max_2th = lo
    print(f"  [2-fold {label}] |B|={m}, |B+B|={n_sum}, target 2*theta=log_{m}({n_sum})={two_theta:.6f} | "
          f"asym min={r_min:.8f} (PASS={r_min >= 1-1e-6}) | max_valid_2theta={max_2th:.6f}", flush=True)
    return {"label": label, "m": m, "n_sum": n_sum, "target_2theta": two_theta,
            "asym_min": r_min, "passes": bool(r_min >= 1 - 1e-6), "max_valid_2theta": max_2th,
            "argmin_a": ba.tolist(), "argmin_b": bb.tolist()}


def audit_pl_3fold_s3():
    """Adversarial audit of 3-fold asymmetric Prekopa-Leindler on S_3 = {0, 3, 4} subset Z_7: |A+B+C| >= (|A||B||C|)^{(1/3)log_3 7}."""
    vals = [0, 3, 4]
    m = 3
    add_triples = [[] for _ in range(7)]
    for i, vi in enumerate(vals):
        for j, vj in enumerate(vals):
            for k, vk in enumerate(vals):
                add_triples[(vi + vj + vk) % 7].append((i, j, k))
    three_theta = math.log(7.0) / math.log(3.0)  # 1.77124375
    theta = three_theta / 3.0

    def ratio(a, b, c, th):
        sa, sb, sc = float(np.sum(a)), float(np.sum(b)), float(np.sum(c))
        if sa <= 1e-18 or sb <= 1e-18 or sc <= 1e-18:
            return 1e9
        lhs = 0.0
        for z in range(7):
            mx = 0.0
            for (i, j, k) in add_triples[z]:
                v = a[i] * b[j] * c[k]
                if v > mx:
                    mx = v
            if mx > 0.0:
                lhs += mx ** th
        return lhs / ((sa * sb * sc) ** th)

    rng = np.random.default_rng(333)
    def find_min(th):
        best = 1e9
        ba, bb, bc = np.ones(3), np.ones(3), np.ones(3)
        bins = [np.array([(mask >> i) & 1 for i in range(3)], dtype=float) for mask in range(1, 8)]
        for v1 in bins:
            for v2 in bins:
                for v3 in bins:
                    r = ratio(v1, v2, v3, th)
                    if r < best:
                        best, ba, bb, bc = r, v1.copy(), v2.copy(), v3.copy()
        for t in range(50000):
            if t % 2 == 0:
                a, b, c = rng.exponential(1.0, 3), rng.exponential(1.0, 3), rng.exponential(1.0, 3)
            else:
                a, b, c = np.exp(rng.uniform(-6, 2, 3)), np.exp(rng.uniform(-6, 2, 3)), np.exp(rng.uniform(-6, 2, 3))
            r = ratio(a, b, c, th)
            if r < best:
                best, ba, bb, bc = r, a.copy(), b.copy(), c.copy()
        for _ in range(25):
            x0 = rng.normal(0.0, 1.5, size=9)
            res = minimize(lambda xyz: ratio(np.exp(np.clip(xyz[:3], -15, 15)),
                                             np.exp(np.clip(xyz[3:6], -15, 15)),
                                             np.exp(np.clip(xyz[6:], -15, 15)), th),
                           x0, method="Nelder-Mead", options={"maxiter": 2500})
            if res.fun < best:
                va = np.exp(np.clip(res.x[:3], -15, 15))
                vb = np.exp(np.clip(res.x[3:6], -15, 15))
                vc = np.exp(np.clip(res.x[6:], -15, 15))
                best, ba, bb, bc = float(res.fun), va / va.sum(), vb / vb.sum(), vc / vc.sum()
        return best, ba, bb, bc

    r_min, ba, bb, bc = find_min(theta)
    max_3th = three_theta
    if r_min < 1.0 - 1e-6:
        lo, hi = 1.0, three_theta
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            rm, _, _, _ = find_min(mid / 3.0)
            if rm >= 1.0 - 1e-6:
                lo = mid
            else:
                hi = mid
        max_3th = lo
    # Gen 18 pure-kernel line kill fraction!
    e_box_coeff = 0.678099
    q3_max = R_CRIT / e_box_coeff  # 0.56593
    q3_cut = R_CRIT / (max_3th * e_box_coeff)
    kill_frac = (q3_max - q3_cut) / q3_max
    print(f"  [3-fold S_3={{0,+-3}}] target 3*theta=log_3(7)={three_theta:.6f} | asym min={r_min:.8f} (PASS={r_min >= 1-1e-6}) "
          f"| max_valid_3theta={max_3th:.6f} -> kills q_3 in ({q3_cut:.4f}, {q3_max:.4f}] = {100*kill_frac:.2f}% (vs Gen 18 2k=12 40.9%!)", flush=True)
    return {"target_3theta": three_theta, "asym_min": r_min, "passes": bool(r_min >= 1 - 1e-6),
            "max_valid_3theta": max_3th, "q3_cut": q3_cut, "q3_max": q3_max, "pure_kernel_kill_frac": kill_frac,
            "argmin_a": ba.tolist(), "argmin_b": bb.tolist(), "argmin_c": bc.tolist()}


def verify_thm_c4_1_ai(H5_2: np.ndarray):
    """Verify Thm C4-1 (Surplus Chevalley-Warning) empirically on EF(5,2), EF(10,4), EF(12,5)!"""
    H2_1 = np.array([[1, 2]], dtype=int)
    H10_4 = np.zeros((4, 10), dtype=int)
    H10_4[0:2, 0:5] = H5_2
    H10_4[2:4, 5:10] = H5_2
    H12_5 = np.zeros((5, 12), dtype=int)
    H12_5[0:2, 0:5] = H5_2
    H12_5[2:4, 5:10] = H5_2
    H12_5[4:5, 10:12] = H2_1

    out = []
    for label, H in [("EF(5,2)", H5_2), ("EF(10,4)", H10_4), ("EF(12,5)", H12_5)]:
        r, n = H.shape
        # Exact surplus |S| < 3r - n
        s_max = 3 * r - n - 1
        # Enumerate all active codewords of H
        NH = 7 ** r
        act = []
        for idx in range(1, NH):
            t = idx
            v = np.zeros(n, dtype=int)
            for i in range(r):
                c = t % 7
                t //= 7
                if c:
                    v += c * H[i]
            v %= 7
            if np.all((v != 3) & (v != 4)):
                act.append(v)
        act = np.array(act, dtype=int) if act else np.zeros((0, n), dtype=int)
        # Check EVERY subset S of size s_max!
        n_subsets = 0
        min_hits = 10**9
        max_min_phi = 0.0
        for S in itertools.combinations(range(n), s_max):
            n_subsets += 1
            sub = act[:, list(S)]
            ok = np.all((sub == 0) | (sub == 1) | (sub == 6), axis=1)
            hits = int(np.sum(ok))
            if hits < min_hits:
                min_hits = hits
            if hits > 0:
                phis = np.prod(PHI7[act[ok]], axis=1)
                max_min_phi = max(max_min_phi, float(np.min(phis)))
        print(f"  [Thm C4-1 {label:8s}] n={n:2d}, r={r}, |S|=3r-n-1={s_max} ({n_subsets} subsets): "
              f"|A(H)|={len(act)}, min_hits={min_hits} (>=1 PASS={min_hits>=1}), worst min_phi={max_min_phi:.6f}", flush=True)
        out.append({"label": label, "n": n, "r": r, "s_max": s_max, "n_subsets": n_subsets,
                    "n_act": len(act), "min_hits": min_hits, "passes": bool(min_hits >= 1)})
    return out


def main():
    t0 = time.time()
    print("=== Stage 25 Cycle 4 — Prekopa-Leindler S_4/S_3 Upgrade & Thm C4-1 Audit ===\n", flush=True)
    pl_s4 = audit_pl_2fold([1, 2, 5, 6], "S_4={+-1,+-2}")
    pl_s3_2 = audit_pl_2fold([0, 3, 4], "S_3={0,+-3} 2-fold")
    pl_s3_3 = audit_pl_3fold_s3()
    print("", flush=True)
    with open(os.path.join(OUT_DIR, "c3_u2_phase2_adversary_out.json")) as f:
        p2 = json.load(f)
    H5_2 = np.array(p2["experiments"]["exp4_lin_is_boundary"][0]["H_rref"], dtype=int)
    c4_1 = verify_thm_c4_1_ai(H5_2)

    out = {"pl_s4_2fold": pl_s4, "pl_s3_2fold": pl_s3_2, "pl_s3_3fold": pl_s3_3,
           "thm_c4_1_check": c4_1, "elapsed_sec": time.time() - t0}
    out_path = os.path.join(OUT_DIR, "c4_pl_s3_s4_and_ai_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved to {out_path} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
