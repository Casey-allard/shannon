#!/usr/bin/env python3
"""p3-w19: heavy b=1 non-principal Fourier mass certificate (finite-level numerical).

For every canonical staged record code (d=4 M=108; d=5 M=367; d=6 M=1109;
d=7 M=3670 and M=3686) this script computes, from all 7^d coordinates of the
stored independent set I subset Z_7^d:

    b(chi)      = #{ j : chi_j in {3,4} mod 7 }        (outside-B_0 coordinates;
                                                        B_0 = {0,+-1,+-2}^d)
    heavy(chi)  = ( b(chi) == 1 ) and ( |xhat(chi)| / M >= 0.25 )
    xhat(chi)   = sum_{v in I} exp(-2*pi*i * chi.v / 7)  (unnormalised DFT)
    F_d         = min_{stored record codes at d}
                    [ sum_{heavy} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2 ].

The script also performs an independent exact-arithmetic cross-check of the
numerator: |xhat(chi)|^2 is summed over the heavy modes in the cyclotomic ring
Z[zeta_7] using integer point-dot-product histograms, then evaluated in the
basis 1, zeta_7, ..., zeta_7^5.  The denominator is the exact integer
7^d * M - M^2 (Parseval), cross-checked against the floating FFT sum.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json next to this script and prints a short JSON summary.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POD3 = HERE.parents[1]
sys.path.insert(0, str(POD3 / "lib"))
import seed_io  # noqa: E402  (read-only shared loader)

THRESHOLD = 0.25

# Double-precision independent evaluation of cos(2*pi*k/7), k=0..5.
_COS7 = [math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
_SIN7 = [math.sin(2.0 * math.pi * k / 7.0) for k in range(7)]


def relative_source(record: dict) -> str:
    d = int(record["d"])
    if record["kind"] == "txt":
        path = seed_io.TXT_SEEDS[d]
    else:
        path = seed_io.JSON_SEED_3670
    return os.path.relpath(path, seed_io._REPO)


def exact_heavy_mass(pts: list[tuple[int, ...]], heavy_idx: list[tuple[int, ...]]) -> dict:
    """Exact Z[zeta_7] representation of sum_{heavy} |xhat(chi)|^2.

    For a fixed frequency chi, with h_r = #{v in I : chi.v == r (mod 7)},
        |xhat(chi)|^2 = sum_{r,s} h_r h_s zeta_7^{r-s}
                     = sum_t d_t zeta_7^t,   d_t = sum_r h_r h_{r+t mod 7},
    with all d_t nonnegative integers.  Summing over the heavy frequencies gives
    integer coefficients c_t.  Using sum_{t=0}^6 zeta_7^t = 0, the canonical
    length-6 coordinates in the basis (1, zeta, ..., zeta^5) are c_t - c_6.
    """
    P = np.array(pts, dtype=np.int64)
    coeffs = [0] * 7
    for chi in heavy_idx:
        dots = (P @ np.array(chi, dtype=np.int64)) % 7
        h = np.bincount(dots, minlength=7)
        h = [int(x) for x in h]
        for r in range(7):
            for s in range(7):
                coeffs[(r - s) % 7] += h[r] * h[s]
    c6 = coeffs[6]
    canonical = [coeffs[t] - c6 for t in range(6)]
    value = math.fsum(canonical[t] * _COS7[t] for t in range(6))
    imag = math.fsum(canonical[t] * _SIN7[t] for t in range(6))
    return {
        "raw_coeffs_zeta_powers_0_to_6": coeffs,
        "canonical_coeffs_basis_1_zeta_to_zeta5": canonical,
        "value_real": value,
        "value_imag_should_be_zero": imag,
    }


def analyse_record(record: dict) -> dict:
    d = int(record["d"])
    M_expected = int(record["M"])
    pts = seed_io.load_points(record)
    M = len(pts)
    if M != M_expected:
        raise ValueError(f"{record['name']}: loaded M={M} != declared M={M_expected}")
    if len(set(pts)) != M:
        raise ValueError(f"{record['name']}: duplicate coordinates")
    audit = seed_io.independence_audit(pts, d)
    if not audit["independent"]:
        raise ValueError(f"{record['name']}: seed is not an independent set")

    n = 7 ** d
    x = seed_io.indicator(pts, d)
    xh = seed_io.fourier(x)
    a = np.abs(xh)
    a2 = a * a
    out, _pm1, _inB0 = seed_io.coordinate_grids(d)
    zero = np.zeros((7,) * d, dtype=bool)
    zero[(0,) * d] = True
    nonprincipal_mask = ~zero

    tot2 = float(a2.sum())
    nonprincipal_fft = float(a2[nonprincipal_mask].sum())
    nonprincipal_exact = int(n * M - M * M)
    parseval = tot2 / (n * M)

    b1_mask = out == 1
    ratio = a / float(M)
    heavy_mask = b1_mask & (ratio >= THRESHOLD)
    heavy_idx = [tuple(int(c) for c in row) for row in np.argwhere(heavy_mask)]
    heavy_count = len(heavy_idx)

    heavy_mass_fft = float(a2[heavy_mask].sum())
    exact = exact_heavy_mass(pts, heavy_idx)
    heavy_mass_exact = exact["value_real"]

    b1_ratios = ratio[b1_mask]
    above = b1_ratios[b1_ratios >= THRESHOLD]
    below = b1_ratios[b1_ratios < THRESHOLD]
    gap_above = float(above.min() - THRESHOLD) if above.size else None
    gap_below = float(THRESHOLD - below.max()) if below.size else None
    gaps = [g for g in (gap_above, gap_below) if g is not None]

    fraction = heavy_mass_fft / nonprincipal_fft
    return {
        "name": record["name"],
        "d": d,
        "M": M,
        "n_vertices": n,
        "source_coordinate_file": relative_source(record),
        "independent": bool(audit["independent"]),
        "adjacent_pairs": int(audit["adjacent_pairs"]),
        "parseval_check": parseval,
        "parseval_residual_abs": abs(parseval - 1.0),
        "nonprincipal_mass_sum_fft": nonprincipal_fft,
        "nonprincipal_mass_sum_exact_parseval_nM_minus_M2": nonprincipal_exact,
        "nonprincipal_fft_vs_exact_abs_diff": abs(nonprincipal_fft - nonprincipal_exact),
        "b1_mode_count": int(b1_mask.sum()),
        "heavy_b1_threshold": THRESHOLD,
        "heavy_b1_count": heavy_count,
        "heavy_b1_mass_sum_fft": heavy_mass_fft,
        "heavy_b1_mass_sum_exact_cyclotomic": heavy_mass_exact,
        "heavy_mass_exact_repr": exact,
        "heavy_mass_fft_vs_exact_abs_diff": abs(heavy_mass_fft - heavy_mass_exact),
        "heavy_mass_fft_vs_exact_rel_diff": (
            abs(heavy_mass_fft - heavy_mass_exact) / abs(heavy_mass_exact)
            if heavy_mass_exact
            else None
        ),
        "heavy_b1_nonprincipal_mass_fraction": fraction,
        "heavy_b1_fraction_of_total_parseval_mass": heavy_mass_fft / tot2,
        "threshold_gap_min_above_over_M": gap_above,
        "threshold_gap_max_below_over_M": gap_below,
        "threshold_membership_unambiguous_min_gap": min(gaps) if gaps else None,
        "all_b1_count": int(b1_mask.sum()),
        "all_b1_mass_sum": float(a2[b1_mask].sum()),
        "all_b1_nonprincipal_mass_fraction": float(a2[b1_mask & nonprincipal_mask].sum()) / nonprincipal_fft,
        "max_nonprincipal_abs_xhat_over_M": float(a[nonprincipal_mask].max() / M),
    }


def main() -> int:
    t0 = time.monotonic()
    per_code = [analyse_record(rec) for rec in seed_io.RECORDS]
    by_dim: dict[str, dict] = {}
    for d in (4, 5, 6, 7):
        codes = [c for c in per_code if c["d"] == d]
        if not codes:
            raise ValueError(f"no staged record codes at d={d}")
        fractions = {c["name"]: c["heavy_b1_nonprincipal_mass_fraction"] for c in codes}
        argmin = min(fractions, key=lambda k: fractions[k])
        margin = fractions[argmin]
        baseline = (3.0 / 7.0) ** d
        by_dim[f"d{d}"] = {
            "d": d,
            "margin_min_over_codes": margin,
            "argmin_code": argmin,
            "code_fractions": fractions,
            "n_codes": len(codes),
            "baseline_3_over_7_pow_d": baseline,
            "excess_over_baseline": margin - baseline,
            "ratio_margin_over_baseline": margin / baseline,
            "beats_local_conditioning_baseline": bool(margin > baseline),
        }
    values = {k: v["margin_min_over_codes"] for k, v in by_dim.items()}
    d5_ok = values["d5"] > (3.0 / 7.0) ** 5
    d6_ok = values["d6"] > (3.0 / 7.0) ** 6
    d7_ok = values["d7"] > (3.0 / 7.0) ** 7
    result = {
        "schema": "p3-w19-heavy-b1-mass-v1",
        "agent": "p3-w19",
        "pod": "pod3_globald",
        "status": "numerical (finite-level; not a Theta(C7) bound)",
        "metric_name": "heavy_b1_nonprincipal_mass_fraction",
        "direction": "higher_is_better",
        "definitions": {
            "B0": "{0,+/-1,+/-2}^d inside Z_7^d",
            "b_chi": "number of coordinates chi_j in {3,4} mod 7 (i.e. chi_j = +/-3)",
            "heavy_b1_mode": "b(chi)==1 and |xhat(chi)|/M >= 0.25",
            "xhat_convention": "unnormalised DFT sum_{v in I} exp(-2*pi*i chi.v / 7), numpy.fft.fftn",
            "fraction": "sum_{heavy b=1} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2",
            "per_d_margin": "minimum fraction over all staged record codes at d",
            "threshold": THRESHOLD,
        },
        "input_records": [c["name"] for c in per_code],
        "per_code": per_code,
        "by_dimension": by_dim,
        "species1_gate_values": values,
        "gate_expectation": {
            "required_dims": [4, 5, 6, 7],
            "d5_strictly_beats_baseline": bool(d5_ok),
            "d6_strictly_beats_baseline": bool(d6_ok),
            "d7_strictly_beats_baseline": bool(d7_ok),
            "expected_gate_passed": bool(d5_ok and d6_ok and d7_ok),
        },
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    summary = {
        "values": values,
        "gate_expectation": result["gate_expectation"],
        "runtime_seconds": result["runtime_seconds"],
        "written": str(out_path),
    }
    print(json.dumps(summary, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
