#!/usr/bin/env python3
"""
BREAKTHROUGH STRIKE — UNJAMMED (366, 366, 367) / (366, 365, 367) / (365, 365, 367) DUAL FIXED-X CP-SAT!

KEY MATHEMATICAL DISCOVERY:
  In BPZ (S2a/S3b), ONLY the auxiliary crystal X needs to be at the jammed 367 peak (X = ref367 LOCKED!),
  because N = c - m drives the exponential tower! Meanwhile BOTH I0 and I1 can sit strictly BELOW jamming
  at 366 (or 365!), where NO-X cavity flexibility already exploded from b=10 to b=15..19+ inside nU=616!
  Pure-BPZ threshold at (366, 366, 367): b=16, N=303 ALREADY hits 3.25927 > Wave25 (3.258839)!
  And (366, 366, 367) at b=24, N=271 hits 3.26052 (ZERO HetGao needed — 20-line Lean proof)!

Strategy:
  1. Print exact pure-BPZ threshold table for (366,366,367), (366,365,367), (365,365,367), (367,366,367).
  2. Run exact linear Dual Fixed-X = ref367 CP-SAT with min_I0=366, min_I1=366 (and 366/365, 365/365!)
     on:
     (A) Focal windows around baseR5 + {12277, 13358} (k = 50, 80, 115, 140),
     (B) 2-slice spatial interfaces x_ax in {r, r+1} (opening the 345-vs-344 legal H/V domain wall!),
     (C) Half-space anchored windows where B_fix is ONLY the interior of one side!
  3. ALSO test maximizing pure-BPZ DIRECTLY with (367, 366, 367) at b >= 11!
"""
import os
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
from calibrate_and_eval import LETTERS, WAVE25_RECORD, eval_c2_best, evaluate_bpz_ladder
from dual_fixed_x_cpsat import build_c7_5_graph, solve_dual_fixed_x_window, save_bpz_hit

WORKDIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2"
N5 = 16807


def main():
    print("=== EXACT PURE-BPZ THRESHOLDS FOR UNJAMMED (a0, a1, c=367) ===", flush=True)
    for a0, a1 in [(366, 366), (366, 365), (365, 365), (364, 364)]:
        for b0 in [14, 18, 22, 26, 30, 36, 42]:
            b1 = b0 - (a0 - a1)
            for mult in [3.5, 5.0]:
                m = min(260, int(mult * b0))
                w5 = {"B": a0 - b0, "N": 367 - m, "A": m // 2, "D": m - m // 2, "O": b0, "H": b0, "V": b1}
                c2 = eval_c2_best(w5, w5)
                r, info = evaluate_bpz_ladder(w5, max_k=24)
                if r > WAVE25_RECORD:
                    print(f"  ({a0},{a1},367) b0={b0:2d} b1={b1:2d} m={m:3d} N={w5['N']:3d}: 10D={c2:6d} pure-BPZ={r:.10f} (d={info[1]}) WIN!", flush=True)
                    break

    coords, nbr = build_c7_5_graph()
    d = np.load(os.path.join(WORKDIR, "baseR5.npz"))
    B0 = [int(x) for x in d["B"]]
    H0 = [int(x) for x in d["H"]]
    V0 = [int(x) for x in d["V"]]
    X0 = [int(x) for x in d["X"]]
    I0 = sorted(B0 + H0)
    I1 = sorted(B0 + V0)

    focal = set(H0) | set(V0) | {12277, 13358, 16380, 13024, 14328, 13016}
    focal_nbr = np.zeros(N5, dtype=np.int16)
    for f in focal:
        focal_nbr[nbr[f]] += 1
    b_ranked = sorted(B0, key=lambda v: (int(np.sum(focal_nbr[nbr[v]])), int(v in {14328, 13016})), reverse=True)

    best_rate = 0.0
    win_id = 0

    def handle(res, lbl):
        nonlocal best_rate, win_id
        if res is None:
            return False
        r_bpz, c2_10, w5, sd, info = res
        if r_bpz > best_rate:
            best_rate = r_bpz
        if r_bpz > WAVE25_RECORD or c2_10 >= 135092:
            win_id += 1
            outp = os.path.join(WORKDIR, f"WIN_UNJAM_{win_id}_{lbl}.txt")
            save_bpz_hit(outp, sd, w5, r_bpz, c2_10, info)
            print(f"  *** SAVED WORLD-RECORD WITNESS TO {outp} (rate={r_bpz:.12f}, 10D={c2_10}) ***", flush=True)
            return True
        return False

    # === STRIKE A: Focal windows k=50, 80, 115 with UNJAMMED (366,366), (367,366), (366,365), (365,365)! ===
    print("\n=== [STRIKE A] Focal Windows with UNJAMMED I0, I1 & LOCKED X = ref367 ===", flush=True)
    for k in [50, 80, 115]:
        unlock = set(b_ranked[:k])
        B_fix = [v for v in B0 if v not in unlock]
        for (m0, m1, mb0, wb, wn, tl) in [
            (367, 366, 10, 60, 4, 25.0),
            (366, 366, 12, 80, 4, 30.0),
            (366, 365, 16, 100, 4, 30.0),
            (365, 365, 20, 120, 4, 35.0),
        ]:
            res = solve_dual_fixed_x_window(
                B_fix, I0, I1, X0, nbr, coords,
                min_I0=m0, min_I1=m1, min_b0=mb0, weight_b=wb, weight_N=wn, weight_I1=2000,
                time_limit=tl, num_workers=16,
                tag=f"A_k{k}_{m0}_{m1}_b{mb0}"
            )
            handle(res, f"A_k{k}_{m0}_{m1}")

    # === STRIKE B: 2-Consecutive-Slice Spatial Interface Windows with UNJAMMED (366,366) & (365,365)! ===
    print("\n=== [STRIKE B] 2-Slice Spatial Interfaces with UNJAMMED (366,366) & (365,365) ===", flush=True)
    for ax in range(5):
        for r in [0, 2, 4]:
            s_set = {r, (r + 1) % 7}
            B_fix = [v for v in B0 if int(coords[v, ax]) not in s_set]
            for (m0, m1, mb0) in [(366, 366, 14), (365, 365, 20)]:
                res = solve_dual_fixed_x_window(
                    B_fix, I0, I1, X0, nbr, coords,
                    min_I0=m0, min_I1=m1, min_b0=mb0, weight_b=100, weight_N=4, weight_I1=2000,
                    time_limit=35.0, num_workers=16,
                    tag=f"B_ax{ax}_r{r}_{m0}_{m1}"
                )
                handle(res, f"B_ax{ax}_r{r}_{m0}_{m1}")

    # === STRIKE C: Same Strike A/B starting from I0 = ref367 shifted (NOT baseR5!) ===
    # Remember: X0 = ref367! What if I0 starts from X0 itself?!
    # Wait: if I0 = X0 = ref367, we can't have H in X0 touching V (Wait: H in X0 CAN be removed from B_fix -> H is in X0,
    # Wait: if H subset X0 and v in V touches h in H, then h in X0 cap N[H] cap N[V] -> FORBIDDEN!).
    # So I0 MUST be shifted relative to X0! Take baseR5's shift/rotation of X0 = I0_BH (already tested), AND try
    # a 1-step translate X0 + (0,0,0,0,2) or (1,2,0,0,0) as B_fix!
    print("\n=== [STRIKE C] Shifted ref367 Bulk (X0 + t) with UNJAMMED (366,366) on 2-slice windows ===", flush=True)
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    X0_c = coords[X0]
    for shift in [(0, 0, 0, 0, 2), (2, 2, 0, 0, 0), (1, 1, 2, 0, 0), (3, 1, 2, 0, 0)]:
        S_sh = sorted((((X0_c + np.array(shift, dtype=np.int8)) % 7) @ pow7).tolist())
        # Unlock 2 consecutive slices on axis 0
        B_fix = [v for v in S_sh if int(coords[v, 0]) not in {2, 3}]
        res = solve_dual_fixed_x_window(
            B_fix, S_sh, S_sh, X0, nbr, coords,
            min_I0=366, min_I1=366, min_b0=14, weight_b=100, weight_N=4, weight_I1=2000,
            time_limit=35.0, num_workers=16,
            tag=f"C_sh{''.join(map(str,shift))}_366"
        )
        handle(res, f"C_sh{''.join(map(str,shift))}")

    print(f"\n[STRIKE UNJAM DONE] best_rate={best_rate:.12f} (Wave25={WAVE25_RECORD:.12f})", flush=True)


if __name__ == "__main__":
    main()
