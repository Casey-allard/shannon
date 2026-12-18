#!/usr/bin/env python3
"""Check directional shift compatibility on Gate LB-1 idx 4 & idx 26 for unrestricted 49-vertex s(u0, u4)."""

import json
import time
import numpy as np


def main():
    t0 = time.time()
    with open("/home/callard/shannon/research/02_discovery_stages/stage14/stage3_gate_lb1/gate_lb1_summary.json") as f:
        lb1 = json.load(f)

    d8_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 8), indexing="ij")).reshape(8, -1).T  # 6561
    e5_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 5), indexing="ij")).reshape(5, -1).T  # 243
    base7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)

    for label, A_raw, c3_cols in [
        ("idx26", lb1["best_by_seed_group"]["random"]["A"], [0, 4]),
        ("idx4", lb1["deep_candidates"][0]["A"], [5, 7]),
    ]:
        A = np.array(A_raw, dtype=np.int64) % 7
        y_full = (d8_full @ A) % 7  # 6561 x 5
        d3 = d8_full[:, c3_cols]  # 6561 x 2
        # For each of the 9 values of d3 in {0, 1, 6}^2, find which shifts s in F_7^5 have ZERO conflicts with that d3!
        print(f"=== {label} (2D coords {c3_cols}) ===")
        for a in (0, 1, 6):
            for b in (0, 1, 6):
                mask = (d3[:, 0] == a) & (d3[:, 1] == b)
                y_sub = y_full[mask]  # 729 x 5
                # Shift s collides on d3=(a,b) iff s = e - y_sub mod 7 for some e in e5_full, y in y_sub
                bad_s = ((e5_full[:, None, :] - y_sub[None, :, :]) % 7).reshape(-1, 5) @ base7_5
                n_bad = len(np.unique(bad_s))
                n_free = 16807 - n_bad
                print(f"  d3=({a},{b}): free_shifts = {n_free}/16807 ({100*n_free/16807:.1f}%)")
                if a == 0 and b == 0:
                    pass
    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
