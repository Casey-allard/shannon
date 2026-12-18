#!/usr/bin/env python3
"""
Stage 5 Track 1A — Large-Window Dual Fixed-X CP-SAT (`nU = 600..2,500`) + 2-Slice Interface Windows!
Key upgrades over v1 (which solved nU=308 in 0.72s):
  1. Unlocks k = 90, 130, 170, 210 vertices of baseR5.B around the 8 ports + {12277, 13358} +
     shadow-blocker neighborhoods of {16380, 13024} (gives nU = 600..2,200!).
  2. Unlocks 2-consecutive-slice spatial interfaces x_ax in {r, (r+1)%7} (~105 vertices -> nU ~ 700!),
     directly opening the 345-vs-344 spatial domain-wall interface discovered in our half-space test!
  3. Tests BOTH |I0|=367,|I1|=367 AND sacrificial |I1| in {366, 365, 364} (where pure-BPZ beats Wave25
     already at b0=16, b1=14, N=303 or b0=20, b1=17, N=287!).
"""
import os
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2")
from calibrate_and_eval import LETTERS, WAVE25_RECORD
from dual_fixed_x_cpsat import build_c7_5_graph, solve_dual_fixed_x_window, save_bpz_hit

WORKDIR = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2"
N5 = 16807


def main():
    coords, nbr = build_c7_5_graph()
    d = np.load(os.path.join(WORKDIR, "baseR5.npz"))
    B0 = [int(x) for x in d["B"]]
    H0 = [int(x) for x in d["H"]]
    V0 = [int(x) for x in d["V"]]
    X0 = [int(x) for x in d["X"]]
    I0 = sorted(B0 + H0)
    I1 = sorted(B0 + V0)

    # Distance of each vertex in B0 to the 2 shadow-hit vertices {16380, 13024} and ports H0 U V0 U {12277, 13358}
    focal = set(H0) | set(V0) | {12277, 13358, 16380, 13024, 14328, 13016}
    focal_nbr = np.zeros(N5, dtype=np.int16)
    for f in focal:
        focal_nbr[nbr[f]] += 1
    b_ranked = sorted(B0, key=lambda v: (int(np.sum(focal_nbr[nbr[v]])), int(v in {14328, 13016})), reverse=True)

    best_rate = 0.0
    hit_id = 0

    def handle(res, lbl):
        nonlocal best_rate, hit_id
        if res is None:
            return
        r_bpz, c2_10, w5, sd, info = res
        if r_bpz > best_rate:
            best_rate = r_bpz
        if r_bpz > WAVE25_RECORD or c2_10 >= 135092:
            hit_id += 1
            outp = os.path.join(WORKDIR, f"WIN_LARGE_{hit_id}_{lbl}.txt")
            save_bpz_hit(outp, sd, w5, r_bpz, c2_10, info)
            print(f"  *** SAVED WORLD-RECORD WITNESS TO {outp} ***", flush=True)

    print("=== [LARGE-1] Focal expansion around baseR5 + {12277, 13358} + {16380, 13024}: k = 80, 115, 150, 185 ===", flush=True)
    for k in [80, 115, 150, 185]:
        unlock = set(b_ranked[:k])
        B_fix = [v for v in B0 if v not in unlock]
        # Test exact (367, 367) pushing b >= 9 (or N >= 323 at b = 8!)
        res = solve_dual_fixed_x_window(
            B_fix, I0, I1, X0, nbr, coords,
            min_I0=367, min_I1=367, min_b0=8, weight_b=50, weight_N=6, weight_I1=5000,
            time_limit=60.0 if k <= 115 else 90.0, num_workers=16,
            tag=f"L1_367_k{k}"
        )
        handle(res, f"L1_367_k{k}")

        # Test sacrificial (367, 365) pushing b0 >= 14!
        res2 = solve_dual_fixed_x_window(
            B_fix, I0, I1, X0, nbr, coords,
            min_I0=367, min_I1=365, min_b0=14, weight_b=90, weight_N=5, weight_I1=2500,
            time_limit=60.0 if k <= 115 else 90.0, num_workers=16,
            tag=f"L1_365_k{k}"
        )
        handle(res2, f"L1_365_k{k}")

    print("\n=== [LARGE-2] 2-Consecutive-Slice Spatial Interface Windows (x_ax in {r, r+1} -> nU ~ 700-1000!) ===", flush=True)
    for ax in range(5):
        for r in [2, 5]:  # representative 2-slice windows around each axis
            s_set = {r, (r + 1) % 7}
            B_fix = [v for v in B0 if int(coords[v, ax]) not in s_set]
            res = solve_dual_fixed_x_window(
                B_fix, I0, I1, X0, nbr, coords,
                min_I0=367, min_I1=366, min_b0=9, weight_b=70, weight_N=5, weight_I1=3000,
                time_limit=60.0, num_workers=16,
                tag=f"L2_2sl_ax{ax}_r{r}"
            )
            handle(res, f"L2_ax{ax}_r{r}")

    print(f"\n[LARGE-WINDOW CP-SAT DONE] best_rate={best_rate:.12f}", flush=True)


if __name__ == "__main__":
    main()
