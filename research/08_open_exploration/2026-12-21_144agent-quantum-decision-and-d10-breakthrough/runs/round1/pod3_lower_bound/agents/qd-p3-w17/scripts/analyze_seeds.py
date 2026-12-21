#!/usr/bin/env python3
"""Verify read-only seeds exactly and measure their slice/difference structure."""
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wd_common as wc

MY = HERE.parent
CAMP = MY.parents[4]
INPUTS = MY / "inputs"
OUT = MY / "outputs"
OUT.mkdir(exist_ok=True)

t0 = time.time()
res = {}

# --- d4 seed ---
P4 = wc.load_txt(INPUTS / "d4_M108.txt", 4)
ok4, info4 = wc.is_independent_exact(P4, 4)
res["d4"] = {"M": int(len(P4)), "indep": ok4, "beats": wc.beats_baseline(len(P4), 4),
             "threshold": wc.THRESHOLDS[4]}
print("d4 seed", len(P4), "indep", ok4, "beats", wc.explain_M(len(P4), 4))

# --- d7 seed ---
P7 = wc.load_txt(INPUTS / "d7_M3686.txt", 7)
ok7, info7 = wc.is_independent_exact(P7, 7)
slices7 = [[int((P7[:, k] == v).sum()) for v in range(7)] for k in range(7)]
print("d7 seed", len(P7), "indep", ok7, "beats", wc.explain_M(len(P7), 7))
print("d7 slice profiles:", slices7)
res["d7"] = {"M": int(len(P7)), "indep": ok7, "beats": wc.beats_baseline(len(P7), 7),
             "threshold": wc.THRESHOLDS[7], "slice_profiles": slices7,
             "sha256_input": "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a"}

# --- d8 seed ---
t1 = time.time()
P8 = wc.load_txt(INPUTS / "d8_M12143.txt", 8)
ok8, info8 = wc.is_independent_exact(P8, 8)
slices8 = [[int((P8[:, k] == v).sum()) for v in range(7)] for k in range(8)]
print("d8 seed", len(P8), "indep", ok8, "beats", wc.explain_M(len(P8), 8),
      "verify_s", round(time.time() - t1, 2))
print("d8 slice profiles:", slices8)
res["d8"] = {"M": int(len(P8)), "indep": ok8, "beats": wc.beats_baseline(len(P8), 8),
             "threshold": wc.THRESHOLDS[8], "slice_profiles": slices8,
             "sha256_input": "79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59"}

# --- d6 M=1120 seed (campaign seed, read-only) ---
P6doc = json.loads((CAMP / "seeds" / "d6_M1120.json").read_text())
P6 = np.array(P6doc["points"], dtype=np.int64)
ok6, info6 = wc.is_independent_exact(P6, 6)
print("d6 M1120 seed", len(P6), "indep", ok6, "beats", wc.explain_M(len(P6), 6))
res["d6"] = {"M": int(len(P6)), "indep": ok6,
             "beats": wc.beats_baseline(len(P6), 6), "threshold": wc.THRESHOLDS[6]}

# --- difference / conflict statistics for d7 seed ---
t1 = time.time()
H7 = wc.difference_hist(P7, 7)
C7 = wc.conflict_counts_from_hist(H7, 7)
print("d7 diff hist computed in", round(time.time() - t1, 2), "s; max mult", int(H7.max()),
      "nonzero diff support", int((H7 > 0).sum()), "of", 7 ** 7)
# shift delta allowed as cyclic phase iff C7[delta] == 0 (includes delta=0 impossible)
allowed7 = np.flatnonzero(C7 == 0)
order = np.argsort(C7)
# exclude shifts in box (delta in B => delta+B contains 0? C includes identity term)
res["d7_diff"] = {
    "support": int((H7 > 0).sum()), "space": 7 ** 7, "max_mult": int(H7.max()),
    "conflict_zero_shifts": [wc.decode(np.array([int(x)]), 7)[0].tolist() for x in allowed7[:50]],
    "conflict_zero_count": int(allowed7.size),
    "min_conflict": int(C7.min()), "min_conflict_shift": wc.decode(np.array([int(order[0])]), 7)[0].tolist(),
    "quantiles_conflict": {str(q): int(np.quantile(C7, q)) for q in [0, 0.001, 0.01, 0.1, 0.5]},
}
print("d7 conflict(shift): zero count", int(allowed7.size), "min", int(C7.min()),
      "at", res["d7_diff"]["min_conflict_shift"])
# histogram of low conflict values
vals, cnts = np.unique(C7, return_counts=True)
print("d7 lowest conflict values:", list(zip(vals[:12].tolist(), cnts[:12].tolist())))

# --- difference / conflict statistics for d6 seed ---
t1 = time.time()
H6 = wc.difference_hist(P6, 6)
C6 = wc.conflict_counts_from_hist(H6, 6)
allowed6 = np.flatnonzero(C6 == 0)
order6 = np.argsort(C6)
res["d6_diff"] = {
    "support": int((H6 > 0).sum()), "space": 7 ** 6, "max_mult": int(H6.max()),
    "conflict_zero_count": int(allowed6.size),
    "min_conflict": int(C6.min()),
    "min_conflict_shift": wc.decode(np.array([int(order6[0])]), 6)[0].tolist(),
    "quantiles_conflict": {str(q): int(np.quantile(C6, q)) for q in [0, 0.001, 0.01, 0.1, 0.5]},
}
print("d6 conflict(shift): zero count", int(allowed6.size), "min", int(C6.min()),
      "at", res["d6_diff"]["min_conflict_shift"])
vals, cnts = np.unique(C6, return_counts=True)
print("d6 lowest conflict values:", list(zip(vals[:12].tolist(), cnts[:12].tolist())))
np.save(OUT / "conflict_d7.npy", C7)
np.save(OUT / "conflict_d6.npy", C6)
np.save(OUT / "diffhist_d7.npy", H7)
np.save(OUT / "diffhist_d6.npy", H6)

res["elapsed_s"] = round(time.time() - t0, 2)
(OUT / "analyze_seeds.json").write_text(json.dumps(res, indent=1))
print("wrote", OUT / "analyze_seeds.json", "elapsed", round(time.time() - t0, 1))
