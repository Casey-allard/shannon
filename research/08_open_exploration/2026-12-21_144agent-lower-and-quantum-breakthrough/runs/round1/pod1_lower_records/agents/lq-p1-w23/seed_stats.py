#!/usr/bin/env python3
"""Compute exact/polished Lovasz-field statistics of the d=5 and d=6 seeds.

Outputs seed_stats_output.json in this agent directory.
"""
import json
import math
import time
from pathlib import Path

import numpy as np

import lovasz_field as lf

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEEDS = CAMP / "seeds"
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def main():
    out = {
        "theta_c7": THETA7,
        "c1": lf.DEFAULT_C1,
        "c1_minimal_polynomial": "t^3 - 2 t^2 - t + 1",
        "identity_1_plus_2c1": 1 + 2 * lf.DEFAULT_C1,
        "identity_7_over_theta": 7 / THETA7,
        "seeds": {},
    }
    for d, M in [(5, 367), (6, 1118)]:
        t0 = time.time()
        pts = lf.load_points(SEEDS / f"d{d}_M{M}.txt")
        assert pts.shape == (M, d), pts.shape
        indep = lf.is_independent_exact(pts, d)
        stats, phi, counts, trip = lf.field_stats(pts, d, with_exact_thresholds=True)
        stats["independent_exact"] = bool(indep)
        stats["mean_phi_predicted_M_over_theta_d"] = M / THETA7 ** d
        stats["seconds"] = round(time.time() - t0, 3)
        # deepest void inventory
        order = np.argsort(phi)
        deepest = []
        for idx in order[:10]:
            deepest.append({"site_flat": int(idx), "phi": float(phi[idx]),
                            "bare_occupancy": int(counts[:, idx].sum()),
                            "triple": [int(x) for x in trip[idx]]})
        stats["deepest_10_sites"] = deepest
        out["seeds"][f"d{d}_M{M}"] = stats
        print(f"d={d} M={M}: indep={indep} var={stats['var_phi']:.6g} "
              f"mean={stats['mean_phi']:.6f} min={stats['min_phi']:.6g} "
              f"phi0={stats['phi_zero_exact']} <0.7={stats['phi_lt_0p7_count_exact']} "
              f"(float {stats['phi_le_0p7_count']}) bare0={stats['bare_occupancy_zero_sites']} "
              f"fft_diff={stats['fft_vs_direct_max_abs_diff']:.2e} t={stats['seconds']}s")
    # compare against theoretical mean / variance decomposition identity
    out["notes"] = [
        "Phi_I(x) = sum_{y in I} c1^{wt(x-y)} 1[x-y in {-1,0,1}^d], c1=1/(2cos(pi/7)).",
        "For an independent set, Phi_I(y)=1 exactly at every y in I, and "
        "sum_x Phi_I(x) = M (1+2 c1)^d = M (7/theta)^d, hence mean Phi = M/theta^d.",
        "Bare occupancy N_I(x) counts y in I with x-y in {-1,0,1}^d. "
        "N_I(x)=0 <=> Phi_I(x)=0 <=> x is directly insertable.",
        "Phi<0.7 count is classified exactly from the integer algebraic triples "
        "(a + b c1 + c c1^2) with rational interval arithmetic on c1.",
    ]
    with open(HERE / "seed_stats_output.json", "w") as f:
        json.dump(out, f, indent=2)
    print("wrote seed_stats_output.json")


if __name__ == "__main__":
    main()
