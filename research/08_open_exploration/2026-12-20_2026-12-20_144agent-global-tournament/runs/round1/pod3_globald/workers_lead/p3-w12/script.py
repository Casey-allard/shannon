#!/usr/bin/env python3
"""p3-w12: dimensional scaling audit across the Pod-3 margin portfolio.

Loads the five staged record codes through the read-only Pod-3 loader
(pod3_globald/lib/seed_io.py):
  d=4: M108 ; d=5: M367 ; d=6: M1109 ; d=7: M3670 and M3686.
For each code the full 7^d indicator and its unnormalised DFT
xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7) are computed, and the
15 margins below are evaluated from ALL 7^d characters.  At each dimension
d the minimum over the staged codes at that d is reported (d=7 has two).

Canonical conventions (identical to lib/seed_io.py):
  * B_0 = {0, +-1, +-2}^d ; outside coordinate iff coordinate is +-3 (3 or 4 mod 7).
  * b(chi) = number of coordinates of chi outside B_0.
  * nonprincipal mass denominator = sum_{chi != 0} |xhat(chi)|^2.
  * natural logarithms; threshold 0.25 for heavy b=1 modes; F_7 rank.

Definitions of the 15 margins (value at each d; baseline (3/7)^d for all):
 1 bohr_linf            = max_{chi != 0} |xhat(chi)| / M
 2 l4np                 = sum_{chi != 0} |xhat|^4 / M^4
 3 b1_surplus           = (sum_{b(chi)=1} |xhat|^2 / sum_{chi != 0} |xhat|^2)
                          - d * 2 * 5^{d-1} / (7^d - 1)
 4 spec_ent             = (log(7^d - 1) - H(p)) / d,
                          p(chi) = |xhat|^2 / sum_{chi' != 0} |xhat'|^2
 5 clique_balance       = (3^d M^2 - 7^d M) / (7^d M^2)
 6 sixth_moment         = sum_{chi != 0} |xhat|^6 / M^6
 7 heavy_rank_frac      = rank_{F_7}({chi : b(chi)=1, |xhat|/M >= 0.25}) / d
 8 slab3                = max over coordinate j and cyclic 3-window W
                          of sum_{chi != 0 : chi_j in W} |xhat|^2
                             / sum_{chi' != 0} |xhat'|^2
 9 size_entropy         = log(7) - log(M) / d
10 fourier_l1l2         = (sum_{chi != 0} |xhat| / sqrt(sum_{chi != 0} |xhat|^2))^{1/d}
11 mean_pair_mutual_info= mean_{i<j} I(X_i ; X_j), X uniform on the code, nats
12 ipr_per_coord        = (sum_{chi != 0} p(chi)^2)^{1/d}
13 collision            = (1 / 7^d) * sum_{chi} |xhat(chi)|^4 / M^3
14 s3_eff               = S3 / S3_abs, S3 = 7^{2d} M,
                          S3_abs = sum_{a+b+c=0} |xhat(a)||xhat(b)||xhat(c)|
                          (triple cyclic convolution of |xhat|)
15 b0_leakage           = sum_{chi != 0 : all coords in B_0} |xhat|^2
                          / sum_{chi' != 0} |xhat'|^2

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      python3 -B -W error script.py > output.json
"""
from __future__ import annotations

import datetime
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POD3 = HERE.parent.parent  # workers_lead/p3-w12 -> workers_lead -> pod3_globald
LIB = POD3 / "lib"
if str(LIB) not in sys.path:
    sys.path.insert(0, str(LIB))
import seed_io  # noqa: E402  (read-only canonical loader)

DIMS = (4, 5, 6, 7)
LOCAL_ROOT = 3.0 / 7.0
HEAVY_THRESHOLD = 0.25
MARGINS = [
    "bohr_linf",
    "l4np",
    "b1_surplus",
    "spec_ent",
    "clique_balance",
    "sixth_moment",
    "heavy_rank_frac",
    "slab3",
    "size_entropy",
    "fourier_l1l2",
    "mean_pair_mutual_info",
    "ipr_per_coord",
    "collision",
    "s3_eff",
    "b0_leakage",
]


def f7_rank(rows: list[tuple[int, ...]], d: int) -> int:
    """Exact rank over F_7 of a list of length-d integer vectors."""
    mat = [[int(v) % 7 for v in row] for row in rows]
    rank = 0
    for col in range(d):
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col] % 7, -1, 7)
        mat[rank] = [(v * inv) % 7 for v in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] % 7 != 0:
                f = mat[i][col] % 7
                mat[i] = [(a - f * b) % 7 for a, b in zip(mat[i], mat[rank])]
        rank += 1
        if rank == len(mat):
            break
    return rank


def mean_pair_mutual_info(pts: list[tuple[int, ...]], d: int) -> tuple[float, list[float]]:
    """Mean over coordinate pairs of I(X_i;X_j) (nats) for uniform X on the code."""
    arr = np.asarray(pts, dtype=np.int64)
    M = arr.shape[0]
    per_pair: list[float] = []
    for i in range(d):
        for j in range(i + 1, d):
            codes = arr[:, i] * 7 + arr[:, j]
            joint = np.bincount(codes, minlength=49).reshape(7, 7).astype(np.float64) / M
            pi = joint.sum(axis=1)
            pj = joint.sum(axis=0)
            prod = pi[:, None] * pj[None, :]
            nz = joint > 0
            mi = float(np.sum(joint[nz] * np.log(joint[nz] / prod[nz])))
            # mutual information is nonnegative; clamp only roundoff-level negatives
            if mi < 0.0:
                if mi < -1e-10:
                    raise RuntimeError(f"negative mutual information {mi} at pair ({i},{j})")
                mi = 0.0
            per_pair.append(mi)
    return float(np.mean(per_pair)), per_pair


def compute_record(rec: dict) -> dict:
    name = str(rec["name"])
    d = int(rec["d"])
    M_declared = int(rec["M"])
    pts = seed_io.load_points(rec)
    M = len(pts)
    if M != M_declared:
        raise RuntimeError(f"{name}: loaded M={M}, declared M={M_declared}")
    audit = seed_io.independence_audit(pts, d)
    if not audit["independent"] or audit["adjacent_pairs"] != 0:
        raise RuntimeError(f"{name}: not an independent set: {audit}")

    x = seed_io.indicator(pts, d)
    n = 7 ** d
    xh = seed_io.fourier(x)
    a = np.abs(xh)
    a2 = a * a
    zero_idx = (0,) * d
    tot2 = float(a2.sum())
    principal2 = float(a2[zero_idx])
    np2 = tot2 - principal2
    parseval_check = tot2 / (n * M)
    if abs(parseval_check - 1.0) > 1e-8:
        raise RuntimeError(f"{name}: Parseval check failed: {parseval_check}")
    if abs(principal2 - float(M) ** 2) > 1e-6 * float(M) ** 2:
        raise RuntimeError(f"{name}: principal Fourier coefficient mismatch")

    a_np = a.copy()
    a_np[zero_idx] = 0.0
    a2_np = a2.copy()
    a2_np[zero_idx] = 0.0
    r = a / M
    r_np = r.copy()
    r_np[zero_idx] = 0.0

    # coordinate classification of all 7^d characters
    idx = np.indices((7,) * d, dtype=np.int8)
    b = np.zeros((7,) * d, dtype=np.int8)
    for j in range(d):
        b += ((idx[j] == 3) | (idx[j] == 4)).astype(np.int8)
    b0_mask = b == 0
    b1_mask = b == 1

    # 1 bohr_linf
    max_nonprincipal_abs = float(a_np.max())
    bohr_linf = max_nonprincipal_abs / M

    # 2 l4np ; 6 sixth_moment
    l4np = float(np.sum(r_np ** 4))
    sixth_moment = float(np.sum(r_np ** 6))
    l4_all_over_M4 = float(np.sum(r ** 4))

    # 3 b1_surplus
    mass_b1 = float(a2[b1_mask].sum())  # b=1 never contains chi=0
    b1_mass_fraction_nonprincipal = mass_b1 / np2
    b1_uniform_share = (d * 2 * (5 ** (d - 1))) / (7 ** d - 1)
    b1_surplus = b1_mass_fraction_nonprincipal - b1_uniform_share

    # 4 spec_ent (natural logs)
    p = a2_np / np2
    pos = a2_np > 0
    entropy = math.log(np2) - float(np.sum(a2_np[pos] * np.log(a2_np[pos]))) / np2
    spec_ent = (math.log(n - 1) - entropy) / d

    # 5 clique_balance
    clique_balance = float((3 ** d * M * M - n * M) / (n * M * M))

    # 7 heavy_rank_frac
    heavy_mask = b1_mask & (a >= HEAVY_THRESHOLD * M)
    heavy_rows = [tuple(int(c) for c in row) for row in np.argwhere(heavy_mask)]
    heavy_rank = f7_rank(heavy_rows, d)
    heavy_rank_frac = heavy_rank / d

    # 8 slab3
    slab3 = -1.0
    slab3_j = -1
    slab3_start = -1
    per_coord_max = []
    for j in range(d):
        marg = np.bincount(idx[j].ravel(), weights=a2.ravel(), minlength=7)
        best_j = -1.0
        for start in range(7):
            window = [(start + t) % 7 for t in range(3)]
            numer = float(sum(marg[q] for q in window))
            if 0 in window:
                numer -= principal2
            frac = numer / np2
            if frac > best_j:
                best_j = frac
            if frac > slab3:
                slab3 = frac
                slab3_j = j
                slab3_start = start
        per_coord_max.append(float(best_j))

    # 9 size_entropy
    size_entropy = math.log(7.0) - math.log(M) / d

    # 10 fourier_l1l2
    l1_np = float(a_np.sum())
    fourier_l1l2 = (l1_np / math.sqrt(np2)) ** (1.0 / d)

    # 11 mean_pair_mutual_info
    mean_mi, per_pair_mi = mean_pair_mutual_info(pts, d)

    # 12 ipr_per_coord
    ipr = float(np.sum(p * p))
    ipr_per_coord = ipr ** (1.0 / d)

    # 13 collision
    sum_a4_all = float(np.sum(a2 * a2))
    collision = sum_a4_all / (n * (M ** 3))

    # 14 s3_eff via triple cyclic convolution of |xhat|
    F = np.fft.fftn(a)
    conv1 = np.fft.ifftn(F * F).real
    conv2 = np.fft.ifftn(np.fft.fftn(conv1) * F).real
    s3_abs_conv = float(conv2[zero_idx])
    s3_abs_fft = float(np.fft.ifftn(F * F * F)[zero_idx].real)
    s3_abs_rel_diff = abs(s3_abs_conv - s3_abs_fft) / abs(s3_abs_conv)
    S3 = float((7 ** (2 * d)) * M)
    s3_eff = S3 / s3_abs_conv
    Fh = np.fft.fftn(xh)
    complex_s3 = np.fft.ifftn(Fh * Fh * Fh)[zero_idx]
    s3_identity_rel_err = float(abs(complex_s3 - S3) / S3)

    # 15 b0_leakage
    mass_b0_nonprincipal = float(a2[b0_mask].sum()) - principal2
    b0_leakage = mass_b0_nonprincipal / np2

    margins = {
        "bohr_linf": float(bohr_linf),
        "l4np": float(l4np),
        "b1_surplus": float(b1_surplus),
        "spec_ent": float(spec_ent),
        "clique_balance": float(clique_balance),
        "sixth_moment": float(sixth_moment),
        "heavy_rank_frac": float(heavy_rank_frac),
        "slab3": float(slab3),
        "size_entropy": float(size_entropy),
        "fourier_l1l2": float(fourier_l1l2),
        "mean_pair_mutual_info": float(mean_mi),
        "ipr_per_coord": float(ipr_per_coord),
        "collision": float(collision),
        "s3_eff": float(s3_eff),
        "b0_leakage": float(b0_leakage),
    }
    diagnostics = {
        "n": int(n),
        "M": int(M),
        "independent": bool(audit["independent"]),
        "adjacent_pairs": int(audit["adjacent_pairs"]),
        "parseval_check_tot2_over_nM": float(parseval_check),
        "principal_mass_fraction": float(principal2 / tot2),
        "nonprincipal_mass_fraction": float(np2 / tot2),
        "sum_nonprincipal_abs_xhat": l1_np,
        "max_nonprincipal_abs_xhat": max_nonprincipal_abs,
        "max_nonprincipal_abs_xhat_over_M": float(bohr_linf),
        "l4_all_over_M4": l4_all_over_M4,
        "l4np_plus_principal_unit": float(l4np + 1.0),
        "b1_count_structural": int(d * 2 * (5 ** (d - 1))),
        "b1_mass_fraction_nonprincipal": float(b1_mass_fraction_nonprincipal),
        "b1_uniform_share_d2_5d1_over_7d1": float(b1_uniform_share),
        "heavy_threshold": float(HEAVY_THRESHOLD),
        "heavy_b1_count": int(len(heavy_rows)),
        "heavy_b1_f7_rank": int(heavy_rank),
        "slab3_argmax_coord_j": int(slab3_j),
        "slab3_argmax_window_start": int(slab3_start),
        "slab3_argmax_window_residues": [(slab3_start + t) % 7 for t in range(3)],
        "slab3_max_per_coord": per_coord_max,
        "entropy_nats": float(entropy),
        "entropy_max_log_n_minus_1": float(math.log(n - 1)),
        "ipr_nonprincipal": ipr,
        "sum_all_a4_over_nM3": float(collision),
        "S3": S3,
        "S3_abs_conv": s3_abs_conv,
        "S3_abs_fft_cube": s3_abs_fft,
        "S3_abs_fft_vs_conv_rel_diff": float(s3_abs_rel_diff),
        "S3_complex_trilinear": [float(complex_s3.real), float(complex_s3.imag)],
        "S3_complex_identity_rel_err": float(s3_identity_rel_err),
        "per_pair_mutual_info": [float(v) for v in per_pair_mi],
    }
    return {"d": d, "M": M, "margins": margins, "diagnostics": diagnostics,
            "input_path": str(seed_io.TXT_SEEDS[d] if rec["kind"] == "txt" else seed_io.JSON_SEED_3670)}


def fit_log_linear(values: dict[int, float]) -> dict:
    """Least-squares fit log(value_d) = intercept + slope * d over d=4..7."""
    if any(values[d] <= 0.0 for d in DIMS):
        return {
            "defined": False,
            "reason": "nonpositive value at one or more d in 4..7; log-linear fit not defined",
            "log_value_slope_per_dim": None,
            "log_value_intercept": None,
            "fit_rate": None,
            "fit_rate_over_local_root": None,
            "fit_rate_gt_3_7": False,
            "note": "ordinary least-squares fit on four finite-level points d=4..7; diagnostic only",
        }
    xs = [float(d) for d in DIMS]
    ys = [math.log(values[d]) for d in DIMS]
    xbar = sum(xs) / len(xs)
    ybar = sum(ys) / len(ys)
    sxx = sum((x - xbar) ** 2 for x in xs)
    sxy = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = ybar - slope * xbar
    fit_rate = math.exp(slope)
    return {
        "defined": True,
        "log_value_slope_per_dim": float(slope),
        "log_value_intercept": float(intercept),
        "fit_rate": float(fit_rate),
        "fit_rate_over_local_root": float(fit_rate / LOCAL_ROOT),
        "fit_rate_gt_3_7": bool(fit_rate > LOCAL_ROOT),
        "note": "ordinary least-squares fit on four finite-level points d=4..7; diagnostic only",
    }


def main() -> int:
    t0 = time.monotonic()
    per_code: dict[str, dict] = {}
    input_records = []
    for rec in seed_io.RECORDS:
        row = compute_record(rec)
        per_code[rec["name"]] = row
        input_records.append({
            "name": rec["name"], "d": int(rec["d"]), "M_declared": int(rec["M"]),
            "M_loaded": row["M"], "kind": rec["kind"], "input_path": row["input_path"],
            "independent": row["diagnostics"]["independent"],
            "adjacent_pairs": row["diagnostics"]["adjacent_pairs"],
        })
        print(f"[p3-w12] loaded {rec['name']} (d={rec['d']}, M={row['M']}) in {time.monotonic()-t0:.2f}s", file=sys.stderr)

    scaling_table = []
    rate_fits: dict[str, dict] = {}
    for margin in MARGINS:
        values_by_d: dict[int, float] = {}
        min_code_by_d: dict[int, str] = {}
        for d in DIMS:
            names = [rec["name"] for rec in seed_io.RECORDS if int(rec["d"]) == d]
            vals = {nm: per_code[nm]["margins"][margin] for nm in names}
            min_code = min(names, key=lambda nm: (vals[nm], names.index(nm)))
            value = vals[min_code]
            values_by_d[d] = value
            min_code_by_d[d] = min_code
            baseline = LOCAL_ROOT ** d
            ratio = value / baseline
            beats = bool(value > baseline)
            if value > 0.0:
                root_d = value ** (1.0 / d)
                root_over_local = root_d / LOCAL_ROOT
                consistent_gt = bool(root_d > LOCAL_ROOT)
                rate_class = ">3/7" if consistent_gt else "<=3/7"
            else:
                root_d = None
                root_over_local = None
                consistent_gt = False
                rate_class = "<=3/7"
            scaling_table.append({
                "margin": margin,
                "d": d,
                "value_min": float(value),
                "min_code": min_code,
                "value_positive": bool(value > 0.0),
                "baseline": float(baseline),
                "ratio_value_over_baseline": float(ratio),
                "beats_baseline": beats,
                "root_d": None if root_d is None else float(root_d),
                "root_over_local_root": None if root_over_local is None else float(root_over_local),
                "rate_class": rate_class,
                "consistent_with_rate_gt_3_7": consistent_gt,
                "values_by_code": {nm: float(v) for nm, v in vals.items()},
            })
        fit = fit_log_linear(values_by_d)
        fit["min_code_by_d"] = {f"d{d}": min_code_by_d[d] for d in DIMS}
        rate_fits[margin] = fit

    beats_all = [m for m in MARGINS
                 if all(row["beats_baseline"] for row in scaling_table
                        if row["margin"] == m and row["d"] in (5, 6, 7))]
    does_not_beat_all = [m for m in MARGINS if m not in beats_all]
    summary = {
        "margins_total": len(MARGINS),
        "strictly_beat_baseline_at_d5_d6_d7": beats_all,
        "do_not_strictly_beat_at_all_of_d5_d6_d7": does_not_beat_all,
        "per_dim_beats": {
            f"d{d}": [m for m in MARGINS
                      if next(row for row in scaling_table if row["margin"] == m and row["d"] == d)["beats_baseline"]]
            for d in DIMS
        },
        "per_dim_nonbeats": {
            f"d{d}": [m for m in MARGINS
                      if not next(row for row in scaling_table if row["margin"] == m and row["d"] == d)["beats_baseline"]]
            for d in DIMS
        },
        "fit_rate_gt_3_7": [m for m in MARGINS if rate_fits[m]["fit_rate_gt_3_7"]],
        "fit_rate_le_3_7": [m for m in MARGINS if not rate_fits[m]["fit_rate_gt_3_7"]],
    }

    out = {
        "agent": "p3-w12",
        "pod": "pod3_globald",
        "subteam": "scaling_analysis",
        "status": "numerical",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "runtime_seconds": None,  # filled below just before serialisation
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "CUDA_VISIBLE_DEVICES": "",
            "log_base": "natural",
            "baseline": "(3/7)^d",
            "heavy_b1_threshold": HEAVY_THRESHOLD,
            "B_0": "{0, +-1, +-2}^d (outside coordinate iff +-3)",
            "dims": list(DIMS),
            "records": ["M108_d4", "M367_d5", "M1109_d6", "M3670_d7", "M3686_d7"],
        },
        "inputs": input_records,
        "definitions": {
            "bohr_linf": "max_{chi!=0} |xhat(chi)|/M",
            "l4np": "sum_{chi!=0} |xhat|^4 / M^4",
            "b1_surplus": "nonprincipal b=1 mass fraction - d*2*5^{d-1}/(7^d-1)",
            "spec_ent": "(log(7^d-1)-H(p))/d, p=|xhat|^2/sum_{chi'!=0}|xhat'|^2, natural logs",
            "clique_balance": "(3^d M^2-7^d M)/(7^d M^2)",
            "sixth_moment": "sum_{chi!=0} |xhat|^6/M^6",
            "heavy_rank_frac": "F7 rank of {chi: b(chi)=1, |xhat|/M>=0.25} divided by d",
            "slab3": "max over coord j and cyclic 3-window of nonprincipal mass fraction in chi_j",
            "size_entropy": "log(7)-log(M)/d (natural logs)",
            "fourier_l1l2": "(sum_{chi!=0}|xhat|/sqrt(sum_{chi!=0}|xhat|^2))^{1/d}",
            "mean_pair_mutual_info": "mean_{i<j} I(X_i;X_j) in nats, X uniform on code",
            "ipr_per_coord": "(sum_{chi!=0} p(chi)^2)^{1/d}",
            "collision": "(1/7^d)*sum_chi |xhat|^4/M^3",
            "s3_eff": "S3/S3_abs, S3=7^{2d}M, S3_abs=sum_{a+b+c=0}|xhat(a)||xhat(b)||xhat(c)| via cyclic convolution",
            "b0_leakage": "nonprincipal mass fraction on B_0^d \\ {0}",
        },
        "per_code": per_code,
        "scaling_table": scaling_table,
        "rate_fits": rate_fits,
        "summary": summary,
    }
    out["runtime_seconds"] = round(time.monotonic() - t0, 6)
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
