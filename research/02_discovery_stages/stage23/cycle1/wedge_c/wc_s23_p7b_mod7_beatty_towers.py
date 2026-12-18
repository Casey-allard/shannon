#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 7b (`wc_s23_p7b_mod7_beatty_towers.py`)

BREAKTHROUGH DISCOVERY FROM PROBE 7:
  `M = 1,050 = 7 * 150`, `w = [1, 3, 10, 30, 102, 300]` gave a **0-CONFLICT EXACT 1,050-IS**
  in C_7^6 EVEN THOUGH its continuous torus distance was ONLY `1.8667 < 2.000`!

WHY IT WORKED (Mod-7 Phase-Locked Beatty Tower Mechanism!):
  When `M = 7 * K`, setting `w_{d-1} = 2*K` (or `3*K`) makes
    x_{d-1}(t) = floor(7 * (2*K*t mod 7K) / (7K)) = (2*t) mod 7,
  which INSTANTLY eliminates 4/7 of ALL differences `delta = t1 - t2`!
  ONLY `delta mod 7 in {0, 3, 4}` (for `2*K`) or `{0, 2, 5}` (for `3*K`) can EVER collide!
  Even better: if TWO coordinates have `w_{d-1} = 2K`, `w_{d-2} = ...`, or `w` is optimized
  DIRECTLY against ONLY the surviving `delta` with `dist_7(2*delta, 0) <= 1` (and `delta <= 2K+1`!),
  the continuous barrier `2.0` drops dramatically!

This script:
  1. Independently verifies `d=6 M=1050, w=[1,3,10,30,102,300]` via exact O(M^2) pairwise check!
  2. Directly searches Mod-7 Phase-Locked Beatty Towers (`M = 7*K`, `w_0 = 1`, `w_{d-1} = 2*K`,
     PLUS arbitrary multiples of divisors of K!) optimizing EXACT filtered distance + EXACT
     discrete conflicts across:
       - d = 4: M = 105 (7*15), 112 (7*16)
       - d = 5: M = 343 (7*49), 350 (7*50), 357 (7*51), 364 (7*52), 371 (7*53 > 367!!), 378 (7*54)
       - d = 6: M = 1050 (7*150), 1078 (7*154), 1085 (7*155), 1092 (7*156), 1099 (7*157),
                1106 (7*158), 1113 (7*159 >= 1110!!), 1120 (7*160)
       - d = 7: M = 3500 (7*500), 3675 (7*525), 3689 (7*527 >= 3687!!), 3780 (7*540), 3906 (7*558 > 3904!!)
  3. Also tests DOUBLE phase-lock (`w_{d-1} = 2K`, `w_{d-2} = 3K` -> kills BOTH, leaving ONLY `7 | delta`!!
     Wait: if `7 | delta`, then `delta = 7*s`, so `w_0 = 1` reduces `M = 7*K` to a `(d-2)`-dim packing of size `K`?
     CHECK! If `7 | delta`, `x_0` needs `7*s >= 2K`, i.e., `s >= 2K/7` — let's check BOTH single & double phase lock!)
"""
import json
import math
import os
import time
import numpy as np

from wc_s23_p6_beatty_korobov_nonlinear_primal import verify_is_exact, discrete_beatty_conflicts

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def score_mod7_tower_batch(K, W_mid_batch, lock_mult=2):
    r"""Exact filtered continuous-distance scorer for Mod-7 Phase-Locked Beatty Tower:
      M = 7 * K, w = [1, W_mid..., lock_mult * K].
    Since w_0 = 1, only `delta in 1 .. 2*K - 1` can have |x_0(t) - x_0(t+delta)| <= 1 (actually `2*K` can't!
    Wait: for M = 7*K, x_0(t) = floor(t / K), so x_0(t + delta) - x_0(t) in {floor(delta/K), ceil(delta/K)}!
    Thus coord 0 can collide ONLY IF delta <= 2*K - 1!).
    AND since w_{d-1} = lock_mult * K, x_{d-1}(t) = (lock_mult * t) mod 7, so coord d-1 can collide
    ONLY IF |(lock_mult * delta) mod 7|_{Lee} <= 1!
    For lock_mult = 2: delta mod 7 in {0, 3, 4}!
    For lock_mult = 3: delta mod 7 in {0, 2, 5}!
    For EACH surviving active delta, we need max_{j in mid} dist_{7K}(delta * w_j, 0) >= 2*K (EXACT!)!
    """
    M = 7 * K
    thr = 2 * K  # EXACT threshold for M = 7*K (since bins have exact width K!)
    all_t = np.arange(1, 2 * K, dtype=np.int64)
    # Filter by lock_mult * t mod 7 in {0, 1, 6}!
    rem7 = (lock_mult * all_t) % 7
    act_t = all_t[(rem7 == 0) | (rem7 == 1) | (rem7 == 6)]
    ts = act_t[:, None, None]  # (Ta, 1, 1)

    B, dm = W_mid_batch.shape
    min_dist = np.full(B, M, dtype=np.int64)
    def_sum = np.zeros(B, dtype=np.int64)
    n_viol = np.zeros(B, dtype=np.int32)

    b_chunk = 2048
    for b0 in range(0, B, b_chunk):
        b1 = min(B, b0 + b_chunk)
        Wb = W_mid_batch[b0:b1]
        rem = (ts * Wb[None, :, :]) % M
        dist = np.minimum(rem, M - rem)
        linf = dist.max(axis=2)  # (Ta, bc)
        min_dist[b0:b1] = linf.min(axis=0)
        gap = np.maximum(0, thr - linf)
        def_sum[b0:b1] = (gap * gap).sum(axis=0)
        n_viol[b0:b1] = (gap > 0).sum(axis=0)
    return min_dist, def_sum, n_viol, act_t


def exact_discrete_confl_mod7(K, w_full):
    r"""EXACT O(M * |act_t|) discrete conflict count for M = 7*K with w_0 = 1 and w_{d-1} = 2*K!
    ZERO missed pairs (since x_0(t) = floor(t/K) has exact width K -> delta >= 2K ALWAYS has |dx_0| >= 2,
    and x_{d-1}(t) = 2t mod 7 -> ONLY delta mod 7 in {0, 3, 4} can collide!)."""
    M = 7 * K
    d = len(w_full)
    t = np.arange(M, dtype=np.int64)
    pts = np.empty((M, d), dtype=np.int8)
    for j in range(d):
        pts[:, j] = (((t * int(w_full[j])) % M) // K).astype(np.int8)
    all_t = np.arange(1, 2 * K, dtype=np.int64)
    rem7 = (2 * all_t) % 7
    act_t = all_t[(rem7 == 0) | (rem7 == 1) | (rem7 == 6)]
    confl = 0
    for delta in act_t.tolist():
        shifted = np.roll(pts, -delta, axis=0)
        diff = np.abs(pts.astype(np.int16) - shifted.astype(np.int16))
        lee = np.minimum(diff, 7 - diff)
        confl += int(np.sum(np.all(lee <= 1, axis=1)))
    return confl, pts


def search_mod7_tower(d, K, n_samples=150000, n_climb=14, seed=7):
    t0 = time.time()
    M = 7 * K
    dm = d - 2  # middle coords between w_0 = 1 and w_{d-1} = 2*K!
    half_M = M // 2
    rng = np.random.default_rng(seed + 10000 * d + K)

    # Generate rich candidate pool:
    #   (1) Geometric chain + multiples of divisors of K!
    #   (2) General random in [1..half_M]
    #   (3) Structured divisor-aligned candidates (multiples of small divisors of K, like 2, 3, 5, 6, 10, 15, 30!)
    divs = [dv for dv in range(1, min(K + 1, 60)) if K % dv == 0]
    n_rand = n_samples // 2
    n_geom = n_samples // 4
    n_div = n_samples - n_rand - n_geom

    W_rand = rng.integers(1, half_M + 1, size=(n_rand, dm), dtype=np.int64)

    # Geometric chain around 3.2^j!
    W_geom = np.ones((n_geom, dm), dtype=np.int64)
    for j in range(dm):
        lo = max(1, int(round((2.2 ** (j + 1)))))
        hi = min(half_M, int(round((4.0 ** (j + 1)))) + 5)
        W_geom[:, j] = rng.integers(lo, max(lo + 1, hi + 1), size=n_geom)

    # Divisor-aligned!
    W_div = np.ones((n_div, dm), dtype=np.int64)
    for j in range(dm):
        # Pick random divisor dv from divs and multiply by random integer!
        dv_choice = rng.choice(divs, size=n_div)
        max_m = np.maximum(1, half_M // dv_choice)
        mults = (rng.random(n_div) * max_m).astype(np.int64) + 1
        W_div[:, j] = np.minimum(half_M, dv_choice * mults)

    W_all = np.vstack([W_rand, W_geom, W_div])
    md, ds, nv, _ = score_mod7_tower_batch(K, W_all, lock_mult=2)

    order_ds = np.lexsort((-md, ds))[:n_climb // 2]
    order_md = np.lexsort((ds, -md))[:n_climb // 2]
    seeds = list(dict.fromkeys(order_ds.tolist() + order_md.tolist()))

    # Hill-climb on filtered continuous deficit (ds, -md)!
    top_sols = []
    for s_idx in seeds:
        cur = W_all[s_idx].copy()
        cur_md, cur_ds, cur_nv = int(md[s_idx]), int(ds[s_idx]), int(nv[s_idx])
        if cur_ds == 0:
            top_sols.append((0, cur_md, 0, cur.copy()))
            break
        for _ in range(5):
            imp = False
            for c_ax in range(dm):
                if half_M <= 2500:
                    vals = np.arange(1, half_M + 1, dtype=np.int64)
                else:
                    loc = np.arange(max(1, cur[c_ax] - 300), min(half_M + 1, cur[c_ax] + 301), dtype=np.int64)
                    # Also include ALL multiples of top divisors of K!
                    div_cands = []
                    for dv in divs[-6:]:
                        div_cands.append(np.arange(dv, half_M + 1, dv, dtype=np.int64))
                    rnd = rng.integers(1, half_M + 1, size=1000)
                    vals = np.unique(np.concatenate([loc, rnd] + div_cands))
                W_try = np.repeat(cur[None, :], vals.size, axis=0)
                W_try[:, c_ax] = vals
                m_t, d_t, n_t, _ = score_mod7_tower_batch(K, W_try, lock_mult=2)
                bi = int(np.lexsort((-m_t, d_t))[0])
                if int(d_t[bi]) < cur_ds or (int(d_t[bi]) == cur_ds and int(m_t[bi]) > cur_md):
                    cur_ds, cur_md, cur_nv = int(d_t[bi]), int(m_t[bi]), int(n_t[bi])
                    cur = W_try[bi].copy()
                    imp = True
                    if cur_ds == 0:
                        break
            if cur_ds == 0 or not imp:
                break
        top_sols.append((cur_ds, cur_md, cur_nv, cur.copy()))
        if cur_ds == 0:
            break

    top_sols.sort(key=lambda x: (x[0], -x[1]))

    # Now evaluate EXACT discrete conflicts on top 8 + direct discrete coordinate polish on winner!
    best_c = 10**9
    best_w = None
    best_pts = None
    best_meta = top_sols[0]
    for (ds_i, md_i, nv_i, w_mid) in top_sols[:8]:
        wf = [1] + w_mid.tolist() + [2 * K]
        c, pts = exact_discrete_confl_mod7(K, wf)
        if c < best_c:
            best_c = c; best_w = list(wf); best_pts = pts; best_meta = (ds_i, md_i, nv_i, w_mid)
        if c == 0:
            break

    # Direct discrete-conflict local polish around best_w (checking +-1..+-20 on each middle coord!)
    if 0 < best_c <= 200 and M <= 4000:
        cur_w = list(best_w)
        for _ in range(2):
            imp = False
            for j in range(1, d - 1):
                orig = cur_w[j]
                cands_j = sorted(set([max(1, min(half_M, orig + dlt)) for dlt in range(-15, 16) if dlt != 0]))
                for cv in cands_j:
                    cur_w[j] = cv
                    c_try, pts_try = exact_discrete_confl_mod7(K, cur_w)
                    if c_try < best_c:
                        best_c = c_try; best_w = list(cur_w); best_pts = pts_try; orig = cv; imp = True
                        if best_c == 0:
                            break
                cur_w[j] = orig
                if best_c == 0:
                    break
            if best_c == 0 or not imp:
                break

    tag = ""
    if best_c == 0:
        tag = " *** EXACT 0-CONFLICT MOD-7 BEATTY TOWER!! ***"
        if M <= 4500:
            ok, vc = verify_is_exact(best_pts, d)
            assert ok and vc == 0, f"EXACT O(M^2) VERIFY FAILED d={d} M={M}!"
        if (d == 4 and M >= 109) or (d == 5 and M >= 368) or (d == 6 and M >= 1110) or (d == 7 and M >= 3687):
            tag = " !!! WORLD RECORD BREAKTHROUGH !!!"
            wpath = os.path.join(OUT_DIR, f"BREAKTHROUGH_mod7_beatty_d{d}_M{M}.txt")
            np.savetxt(wpath, best_pts, fmt="%d")
            print(f"  !!! SAVED WORLD RECORD: {wpath} !!!", flush=True)
        elif (d == 5 and M >= 343) or (d == 6 and M >= 1050) or (d == 7 and M >= 3400):
            wpath = os.path.join(OUT_DIR, f"witness_mod7_beatty_d{d}_M{M}.txt")
            np.savetxt(wpath, best_pts, fmt="%d")

    ds_i, md_i, nv_i, _ = best_meta
    print(f"  [d={d} M=7*{K:3d}={M:4d}] filt_cont_d={md_i/K:.4f} (thr=2.0, nv={nv_i:2d}, ds={ds_i:5d}) | "
          f"EXACT_confl={best_c:4d} (LB>={M-best_c:4d}) | w={best_w} [{time.time()-t0:.2f}s]{tag}", flush=True)
    return {
        "d": d, "K": K, "M": M, "filt_cont_d": float(md_i / K), "nv": nv_i, "ds": ds_i,
        "exact_confl": best_c, "pruned_lb": M - best_c, "w": best_w,
    }


def main():
    t_all = time.time()
    # 0. Independently verify our Probe 7 discovery d=6 M=1050!
    print("=== (0) INDEPENDENT O(M^2) VERIFICATION OF d=6 M=1,050 MOD-7 BEATTY TOWER ===", flush=True)
    c1050, pts1050 = exact_discrete_confl_mod7(150, [1, 3, 10, 30, 102, 300])
    ok1050, vc1050 = verify_is_exact(pts1050, 6)
    print(f"  d=6 M=1,050 w=[1,3,10,30,102,300]: fast_confl={c1050}, FULL O(M^2) verify ok={ok1050}, conflicts={vc1050}!", flush=True)
    assert ok1050 and vc1050 == 0

    print("\n=== (1) MOD-7 PHASE-LOCKED BEATTY TOWERS (M = 7*K, w_{d-1} = 2*K) ===", flush=True)
    targets = [
        # d = 4
        (4, 15, 40000),   # M = 105
        (4, 16, 60000),   # M = 112 (world record!)
        # d = 5
        (5, 48, 80000),   # M = 336
        (5, 49, 100000),  # M = 343
        (5, 50, 120000),  # M = 350 (> L_343!)
        (5, 51, 150000),  # M = 357
        (5, 52, 180000),  # M = 364
        (5, 53, 200000),  # M = 371 (> 367 -> Wave27!!)
        # d = 6
        (6, 150, 80000),  # M = 1050 (known 0!)
        (6, 154, 100000), # M = 1078
        (6, 155, 100000), # M = 1085
        (6, 156, 120000), # M = 1092 (> 33^2 = 1089!)
        (6, 158, 120000), # M = 1106
        (6, 159, 150000), # M = 1113 (>= 1110 WORLD RECORD!!)
        (6, 160, 150000), # M = 1120
        # d = 7
        (7, 500, 60000),  # M = 3500
        (7, 525, 60000),  # M = 3675
        (7, 527, 80000),  # M = 3689 (>= 3687 WORLD RECORD!!)
        (7, 558, 80000),  # M = 3906 (> Wave26Lower!!)
    ]
    out = []
    for (d, K, ns) in targets:
        out.append(search_mod7_tower(d, K, n_samples=ns))

    out_path = os.path.join(OUT_DIR, "wc_s23_p7b_mod7_beatty_towers.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t_all:.2f}s", flush=True)


if __name__ == "__main__":
    main()
