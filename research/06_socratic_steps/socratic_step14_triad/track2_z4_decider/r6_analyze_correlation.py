#!/usr/bin/env python3
"""Merge r6_all_candidates.json with r6_cpp_mis_out.txt and compute exact Spearman correlations."""
from __future__ import annotations
import json
from scipy.stats import spearmanr

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"

def main():
    with open(f"{OUT_DIR}/r6_all_candidates.json") as f:
        mats = json.load(f)
    mis_map = {}
    with open(f"{OUT_DIR}/r6_cpp_mis_out.txt") as f:
        for line in f:
            nm, ib, ex = line.split()
            mis_map[nm] = (int(ib), int(ex))
    for m in mats:
        ib, ex = mis_map[m["name"]]
        m["box_MIS"] = ib
        m["box_MIS_fullFree"] = ex
        m["box_rate"] = round(ex ** (1.0 / 6.0), 5)

    with open(f"{OUT_DIR}/r6_r2_vs_mis_summary.json", "w") as f:
        json.dump(mats, f, indent=2)

    nondec = [m for m in mats if not m["decomp"]]
    print(f"=== SPEARMAN CORRELATIONS WITH B_0(M) MIS (all n={len(mats)}, non-decomposable n={len(nondec)}) ===")
    for lbl, sub in [("ALL 17 r=6 EF", mats), ("NON-DECOMP 13 r=6 EF", nondec)]:
        y = [m["box_MIS_fullFree"] for m in sub]
        print(f"  [{lbl}]:")
        for feat in ["R2", "nZ", "avgDegB0", "B2_in", "det_Z", "F2"]:
            xs = [m[feat] for m in sub if m[feat] is not None]
            ys = [m["box_MIS_fullFree"] for m in sub if m[feat] is not None]
            rho, pval = spearmanr(xs, ys)
            print(f"    Spearman({feat:9s} vs MIS) = {rho:+.4f} (p={pval:.4f}, n={len(xs)})")

if __name__ == "__main__":
    main()
