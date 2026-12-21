#!/usr/bin/env python3
"""Phi_I void statistics for the five read-only seeds d=4..8 (lq-p1-w22 audit).

PRIMARY (literal assignment formula):
    K_1(z) = 1 if z in {-1,0,1} mod 7 else 0      (indicator kernel)
    Phi_I(x) = (1_I * K_1^{otimes d})(x)
             = exact integer number of y in I with x-y in {-1,0,1}^d
             = |I cap (x + {-1,0,1}^d)|  (closed-neighbourhood local degree).

    Computed with exact int32 cyclic box convolutions along the d axes
    (no FFT, no floating point).  Phi is integer valued, so Phi < 0.7 <=> Phi = 0.
    Phi(x) = 0 means x is uncovered by, and insertable into, I.

SECONDARY (explicitly labelled diagnostic; weighted Lovasz field consistent
with COMMON_BRIEF's c1 and the prior-cycle local Lovasz field):
    c1 = 1/(2 cos(pi/7))
    K_wt(0) = 1, K_wt(+-1) = c1, support {-1,0,1} mod 7
    Phi_I^{(0)}(x) = (1_I * K_wt^{otimes d})(x)
                   = sum_{y in I, x-y in {-1,0,1}^d} c1^{Hamming(x,y)}.
    Computed in float64 by the same cyclic axis convolution; certified
    identities (sum = M (1+2c1)^d and Phi=1 on I) are checked and reported,
    and the distance of every value from the 0.7 threshold is reported so the
    classification is not numerically ambiguous.

Writes phi_stats.json plus optional insertable_points_d{d}.json / void files.
Audit only -- no record claim.
"""

from __future__ import annotations

import json
import math
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEEDS = CAMP / "seeds"

SEED_SIZES = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}
QS = [0, 0.1, 1, 5, 10, 25, 50, 75, 90, 95, 99, 99.9, 100]


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def parse_seed(path: Path):
    pts = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        vals = tuple(int(t) for t in s.split())
        pts.append(vals)
    return pts


def quantiles_from_hist(counts: np.ndarray, total: int, qs=QS):
    """Linear-interpolation quantiles from an exact integer histogram."""
    cum = np.cumsum(counts, dtype=np.int64)
    out = {}
    for q in qs:
        pos = (float(q) / 100.0) * (total - 1)
        lo = int(math.floor(pos))
        hi = int(math.ceil(pos))
        frac = pos - lo
        v_lo = int(np.searchsorted(cum, lo + 1, side="left"))
        v_hi = int(np.searchsorted(cum, hi + 1, side="left"))
        out[str(q)] = float(v_lo + (v_hi - v_lo) * frac)
    return out


def indicator_field(ind: np.ndarray, d: int):
    """Exact int32 cyclic closed-neighbourhood count (indicator kernel)."""
    a = ind.astype(np.int32, copy=True)
    for axis in range(d):
        left = np.roll(a, 1, axis=axis)
        right = np.roll(a, -1, axis=axis)
        a = a + left + right
    return a


def weighted_field(ind: np.ndarray, d: int, c1: float):
    """Float64 cyclic convolution with K_wt(0)=1, K_wt(+-1)=c1."""
    w = ind.astype(np.float64, copy=True)
    for axis in range(d):
        left = np.roll(w, 1, axis=axis)
        right = np.roll(w, -1, axis=axis)
        w = w + c1 * (left + right)
    return w


def main():
    t_all = time.perf_counter()
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    out = {
        "agent": "lq-p1-w22",
        "pod": "pod1_lower_records",
        "role": "independent audit: Phi_I void statistics for seeds d4..d8 (no record claim)",
        "generated_utc": utc_now(),
        "c1": c1,
        "theta_c7": theta7,
        "definitions": {
            "primary_indicator_kernel": (
                "Phi_I(x) = (1_I * K_1^{otimes d})(x), K_1(z)=1_{z in {-1,0,1}} mod 7; "
                "exact integer closed-neighbourhood count |I cap (x+{-1,0,1}^d)|."
            ),
            "secondary_weighted_lovasz_field": (
                "Phi_I^{(0)}(x) = (1_I * K_wt^{otimes d})(x), K_wt(0)=1, K_wt(+-1)=c1, "
                "c1=1/(2 cos(pi/7)); float64 diagnostic consistent with prior-cycle local Lovasz field."
            ),
            "quantile_method": "linear interpolation between exact order statistics (numpy default)",
        },
        "seeds": [],
    }

    for d, M_expected in sorted(SEED_SIZES.items()):
        t0 = time.perf_counter()
        path = SEEDS / ("d%d_M%d.txt" % (d, M_expected))
        pts = parse_seed(path)
        M = len(pts)
        assert M == M_expected, (d, M, M_expected)
        assert all(len(p) == d for p in pts)
        assert all(0 <= v <= 6 for p in pts for v in p)
        assert len(set(pts)) == M
        pts_arr = np.asarray(pts, dtype=np.int64)
        total = 7 ** d

        ind = np.zeros((7,) * d, dtype=np.int32)
        ind[tuple(pts_arr.T)] = 1
        assert int(ind.sum()) == M

        # ---------------- primary: indicator kernel (exact integer) ----------------
        a = indicator_field(ind, d)
        flat_i = a.reshape(-1)
        counts = np.bincount(flat_i)
        total_i = int(flat_i.size)
        assert total_i == total
        sum_i = int(flat_i.sum(dtype=np.int64))
        sum_sq_i = int(np.sum(flat_i.astype(np.int64) ** 2))
        mean_i = sum_i / total_i
        var_i = sum_sq_i / total_i - mean_i * mean_i
        nonzero_vals = np.nonzero(counts)[0]
        max_i = int(nonzero_vals[-1])
        min_i = int(nonzero_vals[0])
        zero_count_i = int(counts[0]) if len(counts) > 0 else 0
        lt07_i = int(np.count_nonzero(flat_i < 0.7))
        hist_small = {str(v): int(counts[v]) for v in range(min(len(counts), 11))}
        ind_stats = {
            "kernel": "indicator_{-1,0,1} (exact integer, int32)",
            "grid_points": total_i,
            "min": min_i,
            "max": max_i,
            "mean": mean_i,
            "variance_population": var_i,
            "std_population": math.sqrt(max(var_i, 0.0)),
            "quantiles_percent": quantiles_from_hist(counts, total_i),
            "count_Phi_eq_0": zero_count_i,
            "count_Phi_lt_0p7": lt07_i,
            "integrality_note": "Phi is integer valued; Phi<0.7 is identical to Phi=0.",
            "distinct_values": int(len(nonzero_vals)),
            "histogram_values_0_to_10": hist_small,
            "sum": sum_i,
            "expected_sum_M_times_3powd": int(M * 3 ** d),
            "sum_identity_exact": bool(sum_i == M * 3 ** d),
            "sum_sq": sum_sq_i,
            "elapsed_s": None,
        }

        # ---------------- secondary: weighted Lovasz field (float64) ----------------
        w = weighted_field(ind, d, c1)
        flat_w = w.reshape(-1)
        sum_w = float(flat_w.sum(dtype=np.float64))
        expected_sum_w = float(M) * ((1.0 + 2.0 * c1) ** d)
        rel_err_sum = abs(sum_w - expected_sum_w) / expected_sum_w
        w_on_I = w[tuple(pts_arr.T)]
        dev_on_I = float(np.max(np.abs(w_on_I - 1.0))) if M else 0.0
        mean_w = sum_w / total
        sq_w = float(np.dot(flat_w, flat_w))
        var_w = sq_w / total - mean_w * mean_w
        zero_count_w = int(np.count_nonzero(flat_w == 0.0))
        lt07_w = int(np.count_nonzero(flat_w < 0.7))
        lt1_w = int(np.count_nonzero(flat_w < 1.0))
        gt1_w = int(np.count_nonzero(flat_w > 1.0))
        pos = flat_w[flat_w > 0.0]
        min_pos_w = float(pos.min()) if pos.size else None
        diff07 = np.abs(flat_w - 0.7)
        min_gap_07 = float(diff07.min())
        near07 = int(np.count_nonzero(diff07 <= 1e-9))
        # a few deepest voids
        kdeep = min(20, total_i)
        idx_part = np.argpartition(flat_w, kdeep - 1)[:kdeep]
        idx_sorted = idx_part[np.argsort(flat_w[idx_part])]
        deepest = []
        for ix in idx_sorted[:20]:
            coord = np.unravel_index(int(ix), (7,) * d)
            deepest.append({"x": [int(v) for v in coord], "Phi_wt": float(flat_w[int(ix)])})
        pcts_w = np.percentile(flat_w, QS)
        w_stats = {
            "kernel": "K_wt(0)=1, K_wt(+-1)=c1, c1=1/(2cos(pi/7)) (float64 diagnostic)",
            "c1": c1,
            "grid_points": total,
            "min": float(flat_w.min()),
            "max": float(flat_w.max()),
            "mean": mean_w,
            "variance_population": var_w,
            "std_population": math.sqrt(max(var_w, 0.0)),
            "quantiles_percent": {str(q): float(v) for q, v in zip(QS, pcts_w)},
            "count_Phi_eq_0": zero_count_w,
            "count_Phi_lt_0p7": lt07_w,
            "count_Phi_lt_1": lt1_w,
            "count_Phi_gt_1": gt1_w,
            "min_positive_value": min_pos_w,
            "min_abs_gap_to_0p7": min_gap_07,
            "count_within_1e-9_of_0p7": near07,
            "max_abs_deviation_on_I_from_1": dev_on_I,
            "sum": sum_w,
            "expected_sum_M_times_(1+2c1)^d": expected_sum_w,
            "relative_sum_error": rel_err_sum,
            "zero_set_matches_indicator_zero_set": bool(zero_count_w == zero_count_i),
            "deepest_voids": deepest,
        }

        # ---------------- insertable / uncovered points ----------------
        zidx = np.argwhere(a == 0)
        zcount = int(zidx.shape[0])
        assert zcount == zero_count_i
        insertable_coords = [[int(v) for v in row] for row in zidx]
        saved_file = None
        if zcount > 0:
            if zcount <= 200000:
                saved_file = "insertable_points_d%d.json" % d
                (HERE / saved_file).write_text(
                    json.dumps(
                        {
                            "d": d,
                            "seed": str(path),
                            "count": zcount,
                            "points": insertable_coords,
                        },
                        indent=1,
                    )
                    + "\n",
                    encoding="utf-8",
                )
            else:
                saved_file = "insertable_points_d%d_first50000.json" % d
                (HERE / saved_file).write_text(
                    json.dumps(
                        {
                            "d": d,
                            "seed": str(path),
                            "count": zcount,
                            "truncated": True,
                            "points_in_file": 50000,
                            "points": insertable_coords[:50000],
                        },
                        indent=1,
                    )
                    + "\n",
                    encoding="utf-8",
                )
        insertable = {
            "definition": "Phi_indicator(x)=0  <=>  no y in I with x-y in {-1,0,1}^d  <=> x can be added to I preserving 0 conflicts",
            "count": zcount,
            "coordinates_first_20": insertable_coords[:20],
            "all_points_file": saved_file,
            "insertion_check_note": (
                "No insertable point exists: every x in Z7^d is within cyclic Chebyshev distance <=1 of some y in I."
                if zcount == 0
                else "Insertable points exist; coordinates listed / saved."
            ),
        }

        ind_stats["elapsed_s"] = round(time.perf_counter() - t0, 4)
        rec = {
            "d": d,
            "seed_path": str(path),
            "seed_M": M,
            "grid_points": total,
            "indicator_kernel_Phi_I": ind_stats,
            "weighted_lovasz_field_Phi_I_0": w_stats,
            "insertable_points": insertable,
            "elapsed_s": round(time.perf_counter() - t0, 4),
        }
        out["seeds"].append(rec)
        print(
            "d=%d M=%d | INDICATOR: min=%d max=%d mean=%.4f var=%.4f q50=%s q99=%s zero=%d lt0.7=%d sum_ok=%s"
            % (
                d,
                M,
                min_i,
                max_i,
                mean_i,
                var_i,
                ind_stats["quantiles_percent"]["50"],
                ind_stats["quantiles_percent"]["99"],
                zero_count_i,
                lt07_i,
                ind_stats["sum_identity_exact"],
            )
        )
        print(
            "        | WEIGHTED : min=%.6g max=%.6g mean=%.6f var=%.6f q50=%.6g q99=%.6g zero=%d lt0.7=%d gap0.7=%.3g sum_relerr=%.2e devOnI=%.2e"
            % (
                w_stats["min"],
                w_stats["max"],
                mean_w,
                var_w,
                w_stats["quantiles_percent"]["50"],
                w_stats["quantiles_percent"]["99"],
                zero_count_w,
                lt07_w,
                min_gap_07,
                rel_err_sum,
                dev_on_I,
            )
        )
        print(
            "        | INSERTABLE Phi=0: count=%d%s"
            % (zcount, "" if zcount == 0 else " saved=%s" % saved_file)
        )

    out["total_elapsed_s"] = round(time.perf_counter() - t_all, 3)
    p = HERE / "phi_stats.json"
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("wrote", p)
    print("total_elapsed_s=%.3f" % out["total_elapsed_s"])


if __name__ == "__main__":
    main()
