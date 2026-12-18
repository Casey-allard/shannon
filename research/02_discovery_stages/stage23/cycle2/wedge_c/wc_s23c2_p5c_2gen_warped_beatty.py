#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 2, Probe 5C (`wc_s23c2_p5c_2gen_warped_beatty.py`)

BREAKTHROUGH PRIMAL TEST: **2-GENERATOR & MOD-7 DOUBLE-PHASE-LOCKED WARPED BEATTY LATTICES!**

Why 1-generator Beatty stalled at d=3: 31 (<33), d=4: 105 (<108), d=6: 1,050 (<1,109):
  A single cyclic generator Z_M forces rank-1 geometry on [0, 7)^d.
  Upgrading to a **2-generator Beatty lattice** (a, b) in Z_{M_1} x Z_{M_2}:
    u(a, b) = frac( a * w1 / M_1 + b * w2 / M_2 + phi ) in [0, 1)^d
    x(a, b) = Q_7(u(a, b)) in Z_7^d   (with BOTH uniform 1/7 AND 5/7 raised-cosine warped bins!)
  unlocks genuine 2D lattice packing on the 7-torus AND **double Mod-7 phase-locking**!

Targets tested (with exact 0-conflict verification in C_7^d!):
  - d = 3: M = 32 (4x8, 2x16), M = 33 (3x11!), M = 34 (2x17), M = 35 (5x7!) — can 2-gen Beatty HIT EXACT alpha(C_7^3) = 33?!
  - d = 4: M = 108 (3x36, 4x27, 6x18, 9x12!), M = 109 (1-gen warped), M = 110 (5x22, 10x11!), M = 112 (7x16, 4x28, 8x14!)!
  - d = 5: M = 360 (10x36, 15x24), M = 364 (7x52, 14x26), M = 368 (8x46, 16x23), M = 371 (7x53)!
  - d = 6: M = 1,085 (7x155, 31x35), M = 1,100 (10x110, 20x55), M = 1,110 (10x111, 15x74, 30x37), M = 1,113 (7x159)!
"""
import json
import math
import os
import time
import numpy as np

from wc_s23c2_p5_warped_57_beatty_primal import count_conflicts_and_extract_is

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_c"


def search_2gen_beatty(d, M1, M2, n_samples=150000, n_eval_top=80, seed=0):
    r"""Ultra-fast vectorized 2-generator Beatty lattice search on C_7^d!
    Because u(a, b) = (a * w1/M1 + b * w2/M2) mod 1 is an ADDITIVE GROUP homomorphism
    Z_{M1} x Z_{M2} -> (R/Z)^d, we can screen 150,000 (w1, w2) pairs in ~1 second by checking
    the continuous torus l_inf distance to 0 of ALL nonzero elements (a, b) != (0, 0):
      dist(a, b) = max_j | 7 * frac_centered(a * w1_j / M1 + b * w2_j / M2) |!
    Any (w1, w2) with min_{(a,b)!=(0,0)} dist(a, b) >= 2.0 is AUTOMATICALLY 0-CONFLICT for uniform 1/7!
    And any (w1, w2) with very few pairs < 2.0 (especially with Mod-7 phase-locking!) is tested
    EXACTLY in C_7^d with BOTH uniform 7-bin AND warped 5/7 thresholds + phase optimization!
    """
    t0 = time.time()
    M = M1 * M2
    rng = np.random.default_rng(seed + 1000 * d + 31 * M1 + M2)

    # Precompute half of nonzero (a, b) in Z_{M1} x Z_{M2} (mod +/- negation -> ~M/2 pairs!)
    ab_list = []
    seen = set()
    for a in range(M1):
        for b in range(M2):
            if a == 0 and b == 0:
                continue
            neg = ((-a) % M1, (-b) % M2)
            if neg in seen:
                continue
            seen.add((a, b))
            ab_list.append((a, b))
    ab_arr = np.array(ab_list, dtype=np.float64)
    A_vec = ab_arr[:, 0] / float(M1)  # (H,)
    B_vec = ab_arr[:, 1] / float(M2)  # (H,)
    H = len(ab_list)

    # Screen in batches of 500 (memory <= 500 * H * d * 8 bytes ~ few MB)
    batch = 400 if H <= 600 else 120
    n_batches = max(1, n_samples // batch)

    # Keep top candidates by (deficit_sum = sum max(0, 2.0 - linf)^2, -min_linf)
    top_pool = []  # list of (def_sum, -min_linf, w1_list, w2_list)

    for bi in range(n_batches):
        W1 = rng.integers(0, M1, size=(batch, d))
        W2 = rng.integers(0, M2, size=(batch, d))
        # Optional symmetry breaking: enforce nonzero rows
        # If 7 divides M1 or M2, dedicate half the batches to Mod-7 phase-locking on last coord(s)!
        if bi % 2 == 1:
            if M1 % 7 == 0:
                W1[:, d - 1] = (2 * (M1 // 7)) % M1
                W2[:, d - 1] = 0
            elif M2 % 7 == 0:
                W2[:, d - 1] = (2 * (M2 // 7)) % M2
                W1[:, d - 1] = 0
            if M1 % 7 == 0 and M2 % 7 == 0 and d >= 2:
                W2[:, d - 2] = (2 * (M2 // 7)) % M2
                W1[:, d - 2] = 0
        # Compute U: (batch, H, d) = (W1[:, None, :] * A_vec[None, :, None] + W2[:, None, :] * B_vec[None, :, None])
        U = (W1[:, None, :] * A_vec[None, :, None] + W2[:, None, :] * B_vec[None, :, None] + 0.5) % 1.0 - 0.5
        linf = 7.0 * np.max(np.abs(U), axis=2)  # (batch, H)
        # Threshold 2.0 (strict 0-conflict for uniform 1/7) AND also check 1.999
        deficit = np.maximum(0.0, 2.0 - linf)
        def_sum = np.sum(deficit * deficit, axis=1)  # (batch,)
        min_d = np.min(linf, axis=1)

        # Keep best 4 from each batch
        k_keep = min(4, batch)
        idx_k = np.argpartition(def_sum, k_keep - 1)[:k_keep]
        for idx in idx_k:
            top_pool.append((float(def_sum[idx]), -float(min_d[idx]), W1[idx].tolist(), W2[idx].tolist()))

    top_pool.sort(key=lambda z: (z[0], z[1]))
    # Deduplicate roughly
    cands = []
    seen_w = set()
    for ds, nmd, w1, w2 in top_pool:
        key = (tuple(w1), tuple(w2))
        if key in seen_w:
            continue
        seen_w.add(key)
        cands.append((ds, -nmd, w1, w2))
        if len(cands) >= n_eval_top:
            break

    # Exact discrete C_7^d verification on top candidates with BOTH uniform 7-bin & 5/7 warped bins + phases!
    a_full = np.repeat(np.arange(M1, dtype=np.float64), M2) / float(M1)  # (M,)
    b_full = np.tile(np.arange(M2, dtype=np.float64), M1) / float(M2)    # (M,)
    unif7 = np.arange(1, 7) / 7.0
    # Continuous family of 5/7-warped 7-bin thresholds (leaving 2 consecutive bins narrower!)
    warp_profiles = [
        ("Unif7", unif7),
        ("Warp_0.12", np.cumsum([0.145, 0.155, 0.16, 0.155, 0.145, 0.12, 0.12])[:-1]),
        ("Warp_0.09", np.cumsum([0.145, 0.175, 0.18, 0.175, 0.145, 0.09, 0.09])[:-1]),
        ("Warp_0.06", np.cumsum([0.135, 0.195, 0.22, 0.195, 0.135, 0.06, 0.06])[:-1]),
    ]

    best_nc = 10**9
    best_is = 0
    best_info = None

    for ds, md, w1, w2 in cands:
        W1v = np.array(w1, dtype=np.float64)
        W2v = np.array(w2, dtype=np.float64)
        U_base = (a_full[:, None] * W1v[None, :] + b_full[:, None] * W2v[None, :]) % 1.0
        for pname, thr in warp_profiles:
            # Test 4 phases (0, 0.5/M, 0.25/7, 0.5/7)
            for phi_s in (0.0, 0.5 / M, 0.035, 0.0714):
                U = (U_base + phi_s) % 1.0
                X = np.searchsorted(thr, U, side="right").astype(np.int64)
                nc, is_sz, _ = count_conflicts_and_extract_is(X)
                if is_sz > best_is or (is_sz == best_is and nc < best_nc):
                    best_is = is_sz
                    best_nc = nc
                    best_info = {
                        "d": d, "M1": M1, "M2": M2, "M": M,
                        "best_IS": is_sz, "min_conf": nc, "profile": pname,
                        "phi": round(phi_s, 6), "w1": w1, "w2": w2,
                        "cont_min_dist": round(md, 5), "cont_def_sum": round(ds, 5),
                    }
                if nc == 0:
                    break
            if best_nc == 0:
                break
        if best_nc == 0:
            break

    # If close to 0 conflicts (0 < best_nc <= 12), try coordinate-wise phase & threshold jitter polish!
    if best_info is not None and 0 < best_nc <= 16:
        W1v = np.array(best_info["w1"], dtype=np.float64)
        W2v = np.array(best_info["w2"], dtype=np.float64)
        U_base = (a_full[:, None] * W1v[None, :] + b_full[:, None] * W2v[None, :]) % 1.0
        cur_phi = np.full(d, best_info["phi"], dtype=np.float64)
        cur_thr = unif7.copy()
        for trial in range(120):
            cand_phi = (cur_phi + rng.normal(0, 0.03, size=d)) % 1.0
            cand_thr = np.sort(np.clip(cur_thr + rng.normal(0, 0.01, size=6), 0.02, 0.98)) if trial % 2 == 1 else cur_thr
            U = (U_base + cand_phi[None, :]) % 1.0
            X = np.searchsorted(cand_thr, U, side="right").astype(np.int64)
            nc, is_sz, _ = count_conflicts_and_extract_is(X)
            if is_sz > best_is or (is_sz == best_is and nc < best_nc):
                best_is = is_sz; best_nc = nc
                cur_phi = cand_phi; cur_thr = cand_thr
                best_info["best_IS"] = is_sz; best_info["min_conf"] = nc
                best_info["profile"] = "Polished_vec_phi_thr"
                best_info["phi_vec"] = [round(float(z), 5) for z in cur_phi]
                best_info["thr_vec"] = [round(float(z), 5) for z in cur_thr]
                if nc == 0:
                    break

    best_info["elapsed_s"] = round(time.time() - t0, 2)
    print(f"  [2-Gen Beatty d={d} {M1:2d}x{M2:3d}={M:4d}] best_IS={best_info['best_IS']:4d} (min_conf={best_info['min_conf']:3d}, "
          f"cont_d={best_info['cont_min_dist']:.4f}) | {best_info['profile']} | w1={best_info['w1']} w2={best_info['w2']} "
          f"[{best_info['elapsed_s']}s]", flush=True)
    return best_info


def main():
    t0 = time.time()
    out = []
    print("=== 2-GENERATOR & DOUBLE-PHASE-LOCKED WARPED BEATTY LATTICES ON C_7^d ===", flush=True)
    tasks = [
        # d = 3 (Cycle 1 1-gen max = 31; alpha = 33!)
        (3, 3, 11, 200000),
        (3, 2, 16, 150000),
        (3, 4, 8, 150000),
        (3, 5, 7, 150000),
        # d = 4 (Cycle 1 1-gen max = 105; alpha = 108!)
        (4, 3, 36, 120000),
        (4, 4, 27, 120000),
        (4, 6, 18, 120000),
        (4, 9, 12, 120000),
        (4, 7, 16, 120000),
        (4, 5, 22, 100000),
        # d = 5 (target 367!)
        (5, 7, 52, 60000),
        (5, 8, 46, 60000),
        (5, 10, 36, 60000),
        (5, 15, 24, 60000),
        # d = 6 (Cycle 1 1-gen = 1,050 / 1,078; target 1,109!)
        (6, 7, 155, 25000),
        (6, 10, 110, 25000),
        (6, 15, 74, 25000),
        (6, 30, 37, 25000),
    ]
    for (d, m1, m2, ns) in tasks:
        out.append(search_2gen_beatty(d, m1, m2, n_samples=ns, n_eval_top=60 if d <= 4 else 25))

    out_path = os.path.join(OUT_DIR, "wc_s23c2_p5c_2gen_beatty.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
