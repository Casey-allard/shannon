#!/usr/bin/env python3
"""Exact Q(c1) weighted-Lovasz-field analysis of d6 M1120, M1119 and M1118.

Phi_I(x) = sum_{y in I, x-y in {-1,0,1}^6} c1^{wt(x-y)},  c1 = 1/(2 cos(pi/7)),
c1^3 = 2 c1^2 + c1 - 1.  Every Phi_I(x) is stored EXACTLY as an integer triple
(a,b,c) = a + b*c1 + c*c1^2 (Q(c1) arithmetic).  Threshold counts are decided
exactly by rational interval arithmetic on c1.
"""
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np

import lovasz_field as lf
from search_engine import Engine

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
R2 = CAMP / "runs" / "round2" / "pod1_d6_push"
W09 = CAMP / "runs" / "round1" / "pod1_lower_records" / "agents" / "lq-p1-w09"
D = 6
N = 7 ** D


def triple_add(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def triple_mul(u, v):
    a, b, c = u
    d, e, f = v
    t0 = a * d
    t1 = a * e + b * d
    t2 = a * f + b * e + c * d
    t3 = b * f + c * e
    t4 = c * f
    # t^3 = -1 + t + 2t^2 ; t^4 = -2 + t + 5t^2
    return (t0 - t3 - 2 * t4, t1 + t3 + t4, t2 + 2 * t3 + 5 * t4)


def triple_pow(u, k):
    out = (1, 0, 0)
    for _ in range(k):
        out = triple_mul(out, u)
    return out


def triple_eval(u, c1=lf.DEFAULT_C1):
    return u[0] + u[1] * c1 + u[2] * c1 * c1


def analyze(name, points):
    t0 = time.time()
    pts = np.asarray(points, dtype=np.int64)
    M = len(pts)
    sha = hashlib.sha256(json.dumps(pts.tolist()).encode()).hexdigest()
    stats, phi, counts, trip = lf.field_stats(pts, D, with_exact_thresholds=True)
    interval = lf.c1_interval(140)
    # exact unique-triple histogram and threshold classification
    uniq, mult = np.unique(trip, axis=0, return_counts=True)
    hist = []
    for t, m in zip(uniq, mult):
        tt = (int(t[0]), int(t[1]), int(t[2]))
        hist.append({"triple": list(tt), "count": int(m), "value": triple_eval(tt)})
    hist.sort(key=lambda r: r["value"])
    thresholds = [(1, 2), (7, 10), (9, 10), (1, 1)]
    band_counts = {}
    codes = {thr: [] for thr in thresholds}
    for row in hist:
        tt = tuple(row["triple"])
        for thr in thresholds:
            codes[thr].append(lf.compare_triple_to_rational(tt, thr[0], thr[1], interval))
    for thr in thresholds:
        arr = np.array(codes[thr])
        cts = np.array([row["count"] for row in hist])
        band_counts[f"{thr[0]}/{thr[1]}"] = {
            "lt": int(cts[arr < 0].sum()), "eq": int(cts[arr == 0].sum()),
            "gt": int(cts[arr > 0].sum())}
    # exact moments via Q(c1) arithmetic
    S1 = (0, 0, 0)
    S2 = (0, 0, 0)
    for row in hist:
        tt = tuple(row["triple"])
        m = row["count"]
        S1 = triple_add(S1, (tt[0] * m, tt[1] * m, tt[2] * m))
        sq = triple_mul(tt, tt)
        S2 = triple_add(S2, (sq[0] * m, sq[1] * m, sq[2] * m))
    expected_S1 = triple_pow((1, 2, 0), D)
    expected_S1 = (expected_S1[0] * M, expected_S1[1] * M, expected_S1[2] * M)
    mean_exact = triple_eval(S1) / N
    second_exact = triple_eval(S2) / N
    var_from_exact = second_exact - mean_exact ** 2
    # engine-based relocation candidates
    eng = Engine(pts, D)
    xs, pids = eng.exclusive_sites()
    per_point = {}
    for x, pid in zip(xs, pids):
        per_point.setdefault(int(pid), []).append(int(x))
    alt_counts = [len(v) for v in per_point.values()]
    # tight sites: exact comparison to 1
    cmp1 = np.array(codes[(1, 1)])
    cts = np.array([row["count"] for row in hist])
    rec = {
        "name": name, "M": int(M), "d": D,
        "points_sha256_json": sha,
        "mean_phi": stats["mean_phi"], "var_phi": stats["var_phi"],
        "min_phi": stats["min_phi"], "max_phi": stats["max_phi"],
        "phi_zero_exact": stats["phi_zero_exact"],
        "phi_lt_0p7_exact": stats["phi_lt_0p7_count_exact"],
        "phi_eq_1_sites": stats["phi_eq_one_sites"],
        "phi_lt_1_sites": int(cts[cmp1 < 0].sum()),
        "phi_gt_1_sites": int(cts[cmp1 > 0].sum()),
        "fft_vs_direct_max_abs_diff": stats["fft_vs_direct_max_abs_diff"],
        "exact_vs_direct_max_abs_diff": stats["exact_vs_direct_max_abs_diff"],
        "exact_moments": {
            "sum_phi_triple": list(S1),
            "sum_phi_expected_M_times_(1+2c1)^6_triple": list(expected_S1),
            "sum_phi_identity_holds": S1 == expected_S1,
            "sum_phi2_triple": list(S2),
            "mean_from_exact": mean_exact,
            "variance_from_exact": var_from_exact,
            "variance_float_difference": var_from_exact - stats["var_phi"],
        },
        "threshold_bands_exact": band_counts,
        "bare_occupancy_histogram": stats["bare_occupancy_histogram"],
        "bare_le_1_sites": stats["bare_le_1_sites"],
        "exclusive_alt_sites_not_in_I": int(len(xs)),
        "points_with_alt": len(per_point),
        "alternatives_per_point_hist": {str(k): int(v) for k, v in
                                        zip(*np.unique(alt_counts, return_counts=True))} if alt_counts else {},
        "deepest_12_sites": [{"site_flat": int(idx), "phi": float(phi[idx]),
                              "bare": int(counts[:, idx].sum()),
                              "triple": [int(x) for x in trip[idx]]}
                             for idx in np.argsort(phi)[:12]],
        "smallest_8_exact_values_and_counts": hist[:8],
        "largest_4_exact_values_and_counts": hist[-4:],
        "distinct_exact_values": len(hist),
        "seconds": round(time.time() - t0, 2),
    }
    return rec, phi, trip, pts


def main():
    with open(R2 / "START_d6_M1120.json") as f:
        start = json.load(f)
    p1120 = start["points"]
    with open(W09 / "witness_d6_M1119.json") as f:
        p1119 = json.load(f)["points"]
    p1118 = lf.load_points(CAMP / "seeds" / "d6_M1118.txt").tolist()
    out = {"c1": lf.DEFAULT_C1, "definition": "Phi_I(x)=sum_{y in I, x-y in {-1,0,1}^6} c1^{wt(x-y)}; exact triples a+b*c1+c*c1^2 with c1^3=2c1^2+c1-1",
           "sets": {}}
    for name, pts in [("M1118_seed", p1118), ("M1119_w09", p1119), ("M1120_start", p1120)]:
        rec, *_ = analyze(name, pts)
        out["sets"][name] = rec
        print(f"{name}: M={rec['M']} var={rec['var_phi']:.8g} min={rec['min_phi']:.6f} "
              f"phi0={rec['phi_zero_exact']} <0.7={rec['phi_lt_0p7_exact']} "
              f"<1={rec['phi_lt_1_sites']} >1={rec['phi_gt_1_sites']} "
              f"excl={rec['exclusive_alt_sites_not_in_I']} distvals={rec['distinct_exact_values']} "
              f"sum_phi_identity={rec['exact_moments']['sum_phi_identity_holds']} "
              f"var_exact_diff={rec['exact_moments']['variance_float_difference']:.1e} t={rec['seconds']}s")
    # pairwise set comparisons
    s = {k: {tuple(p) for p in v} for k, v in
         [("M1118", p1118), ("M1119", p1119), ("M1120", p1120)]}
    out["pairwise"] = {}
    for a, b in [("M1118", "M1119"), ("M1119", "M1120"), ("M1118", "M1120")]:
        out["pairwise"][f"{a}_vs_{b}"] = {
            "intersection": len(s[a] & s[b]),
            "only_in_first": len(s[a] - s[b]),
            "only_in_second": len(s[b] - s[a]),
            "union": len(s[a] | s[b]),
        }
    out["rates"] = {k: {"M": len(v), "M_to_1_over_6": len(v) ** (1 / 6),
                        "beats_baseline": len(v) >= 1198,
                        "root_of_threshold_1198": 1198 ** (1 / 6)} for k, v in s.items()}
    with open(HERE / "d6_field_analysis_output.json", "w") as f:
        json.dump(out, f, indent=2)
    print("wrote d6_field_analysis_output.json")


if __name__ == "__main__":
    main()
