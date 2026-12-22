#!/usr/bin/env python3
"""Exhaustive n3 hitting-code classification and additive n21+n3 lift check."""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24lib as L
OUT = HERE.parent / "outputs"

t0 = time.time()
out = {"member": "c7-pod-e/p82-w1", "phase": 82, "task": "n3 additive lift exhaustive check"}

# ---- rank-1 lines (projective points) ----
lines = []
for v in itertools.product(range(7), repeat=3):
    if not any(v):
        continue
    nz = next(i for i, x in enumerate(v) if x)
    if v[nz] != 1:
        continue
    v = np.array(v, dtype=np.int64)
    hit = all(np.any((((t * v) % 7) == 3) | (((t * v) % 7) == 4)) for t in range(1, 7))
    D = np.array([d for d in itertools.product([0, 1, 6], repeat=3)
                  if int(v @ np.array(d)) % 7 == 0], dtype=np.int8)
    wt = (D != 0).sum(1)
    Rs = [L.stats_fast(D[:, p], wt, 3)["R_phi"] for p in itertools.permutations(range(3))]
    lines.append({"v": [int(x) for x in v], "hitting": bool(hit), "D": int(len(D)),
                  "R_phi_min": float(min(Rs)), "R_phi_max": float(max(Rs)),
                  "order_variation": float(max(Rs) - min(Rs)), "R_phi_all": [float(x) for x in Rs]})
hit_lines = [x for x in lines if x["hitting"]]
out["rank1"] = {"projective_points": len(lines), "hitting_count": len(hit_lines),
                "hitting": hit_lines,
                "nonhitting_D_values": sorted(set(x["D"] for x in lines if not x["hitting"])),
                "nonhitting_R_phi_values": sorted(set(round(x["R_phi_min"], 15) for x in lines if not x["hitting"]))}
assert len(lines) == 57 and len(hit_lines) == 8
assert all(x["D"] == 3 and x["order_variation"] < 1e-15 for x in hit_lines)

# ---- rank-2 planes via orthogonal projective point ----
planes = {}
for a in itertools.product(range(7), repeat=3):
    if not any(a):
        continue
    nz = next(i for i, x in enumerate(a) if x)
    if a[nz] != 1:
        continue
    piv = next(j for j in range(3) if a[j])
    basis = []
    for j in range(3):
        if j == piv:
            continue
        row = np.zeros(3, dtype=np.int64)
        row[j] = 1
        row[piv] = (-a[j] * pow(int(a[piv]), 5, 7)) % 7
        basis.append(row)
    K = np.array(basis, dtype=np.int64)
    hit = True
    for c in itertools.product(range(7), repeat=2):
        if not any(c):
            continue
        val = (np.array(c) @ K) % 7
        if not np.any((val == 3) | (val == 4)):
            hit = False
            break
    key = tuple(int(x) for x in K.flatten())
    planes[key] = {"K_rows": [list(map(int, r)) for r in K], "hitting": bool(hit)}
out["rank2"] = {"planes": len(planes), "hitting_count": sum(x["hitting"] for x in planes.values()),
                "note": "rank-2 n3 rowspace = full 2-dim subspace of F7^3; all 57 fail hitting"}
assert len(planes) == 57 and out["rank2"]["hitting_count"] == 0
out["rank3"] = {"note": "full F7^3 rowspace contains (1,1,1) with no coordinate in {3,4}; no rank3 hitting code"}

# ---- additive lift Rphi21 + Rphi3; direct blockdiag checks for all 8 hitting lines ----
K21 = np.array(L.K21_BASE, dtype=np.int64)
D21, wt21 = L.buildD_n(K21)
s21 = L.stats_fast(D21, wt21, 21)
out["n21"] = {"D": int(len(D21)), "R_phi": s21["R_phi"], "R2": s21["R2"]}
add_expected = s21["R_phi"] + hit_lines[0]["R_phi_min"]
checks = []
for x in hit_lines:
    v = np.array(x["v"], dtype=np.int64)
    K24 = np.zeros((8, 24), dtype=np.int64)
    K24[:7, :21] = K21
    K24[7, 21:] = v
    rec, info = L.evalK(K24)
    checks.append({"v": x["v"], "D": rec["D"], "R_phi": rec["R_phi"], "R2": rec["R2"],
                   "R_J": rec["R_J"], "R_full": rec["R_full"],
                   "delta_vs_baseline_Rphi": rec["R_phi"] - 1.0993884731214152,
                   "delta_vs_additive_sum": rec["R_phi"] - add_expected,
                   "pivots": rec["pivots"]})
out["additive_lift_direct"] = {"expected_sum_R_phi": add_expected,
                               "baseline_R_phi_float": 1.0993884731214152,
                               "checks": checks,
                               "all_tie_baseline_within_1e-12": all(abs(c["delta_vs_baseline_Rphi"]) < 1e-12 for c in checks),
                               "all_D_23163": all(c["D"] == 23163 for c in checks)}
out["conclusion"] = ("Only 8 n3 hitting codes exist (all rank1, D=3, Rphi=.15249066295365..., "
                     "order-invariant); all additive n21+n3 lifts tie baseline n24 D23163 within "
                     "float rounding; no additive n3 lift lowers Rphi.")
out["seconds"] = round(time.time() - t0, 2)
L.save_json(OUT / "30_n3_lift_check.json", out)
print(json.dumps({k: out[k] for k in ["rank1", "rank2", "n21", "additive_lift_direct", "conclusion"]}, indent=1)[:3500])
