#!/usr/bin/env python3
"""P3-CLIQUE-BALANCE evaluator -- global clique/Fourier balance identity (intended Species-1 kill).

Exact statement for any independent set I of C7^{boxtimes d} with M = |I|:
  x = 1_I on Z_7^d,  xhat(chi) = sum_{a in I} exp(-2*pi*i * chi.a / 7),
  B = {0, +-1}^d,    r(e) = #{(a,b) in I^2 : a-b = e}.
Then r(0) = M and r(e) = 0 for every e in B \\ {0}, hence
  sum_{e in B} r(e) = M.
Fourier inversion r(e) = (1/7^d) sum_chi |xhat(chi)|^2 exp(2*pi*i chi.e/7)
and k(chi) := sum_{e in B} exp(2*pi*i chi.e/7) = prod_j (1 + 2 cos(2*pi*chi_j/7))
give
  (1/7^d) sum_chi |xhat(chi)|^2 k(chi) = M,       k(0) = 3^d,
  sum_{chi != 0} |xhat(chi)|^2 k(chi) = 7^d M - 3^d M^2.
The normalised higher-is-better balance defect margin is
  mu_d(I) = (3^d M^2 - 7^d M) / (7^d M^2)
          = - sum_{chi != 0} |xhat(chi)|^2 k(chi) / (7^d M^2)
          = (3/7)^d - 1/M.
For every finite nonempty I this is STRICTLY BELOW the local-conditioning
baseline (3/7)^d, so the frozen gate must fail at species1.beats_local_decay
for d=5,6,7. This is the intended kill record, not a passing candidate.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Output: one JSON object on stdout.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

AGENT = "p3-w08"
POD = "pod3_globald"
CANDIDATE_ID = "P3-CLIQUE-BALANCE"
METRIC_NAME = "normalized_clique_fourier_balance_defect"

TXT_SEEDS = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
JSON_SEED_3670 = (
    "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)

RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt", "path": TXT_SEEDS[4]},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt", "path": TXT_SEEDS[5]},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt", "path": TXT_SEEDS[6]},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670", "path": JSON_SEED_3670},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt", "path": TXT_SEEDS[7]},
]

# 1D Fourier symbol of {0, +-1}: 1 + 2 cos(2*pi*j/7)
KERNEL_1D = np.array(
    [1.0 + 2.0 * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)],
    dtype=np.float64,
)


def find_repo_root(start: Path) -> Path:
    p = start.resolve()
    for cand in [p] + list(p.parents):
        if (cand / "lakefile.toml").is_file() and (cand / "research").is_dir():
            return cand
    raise RuntimeError(f"cannot locate repository root above {start}")


def load_points(record: dict, root: Path) -> list[tuple[int, ...]]:
    d = int(record["d"])
    kind = record["kind"]
    path = root / record["path"]
    if kind == "txt":
        pts: list[tuple[int, ...]] = []
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if kind == "json3670":
        with path.open("r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown record kind {kind!r}")


def kernel_grid(d: int) -> np.ndarray:
    k = KERNEL_1D
    for _ in range(d - 1):
        k = np.multiply.outer(k, KERNEL_1D)
    return k


def b_offsets(d: int) -> list[tuple[int, ...]]:
    offsets: list[tuple[int, ...]] = [()]
    for _ in range(d):
        offsets = [o + (c,) for o in offsets for c in (0, 1, 6)]
    return offsets


def exact_margin(d: int, M: int) -> dict:
    """Exact rational margin and baseline (strings + floats)."""
    n = 7 ** d
    f = Fraction(3 ** d * M * M - n * M, n * M * M)
    base = Fraction(3 ** d, n)
    excess = f - base
    if excess != Fraction(-1, M):
        raise AssertionError("margin-baseline identity failed")
    return {
        "margin_fraction": f"{f.numerator}/{f.denominator}",
        "baseline_fraction": f"{base.numerator}/{base.denominator}",
        "excess_fraction": f"{excess.numerator}/{excess.denominator}",
        "margin": float(f),
        "baseline": float(base),
        "excess_over_baseline": float(excess),
        "margin_from_closed_form": float(base) - 1.0 / M,
        "beats_local_decay": bool(float(f) > float(base)),
    }


def analyze_record(record: dict, root: Path) -> dict:
    d = int(record["d"])
    M = int(record["M"])
    n = 7 ** d
    pts = load_points(record, root)
    unique = len(set(pts))
    coords_in_range = all(len(p) == d and all(0 <= c <= 6 for c in p) for p in pts)
    if len(pts) != M:
        raise ValueError(f"{record['name']}: loaded {len(pts)} points, expected {M}")
    if unique != M:
        raise ValueError(f"{record['name']}: duplicate points")

    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = xh.real * xh.real + xh.imag * xh.imag
    k = kernel_grid(d)

    # --- identity check A: (1/7^d) sum_chi |xhat|^2 k(chi) = M ---
    weighted_sum = float(np.sum(a2 * k))
    identity_lhs = weighted_sum / n
    identity_residual = identity_lhs - float(M)

    # --- identity check B: non-principal Fourier form ---
    principal_term = float(3 ** d) * float(M * M)
    nonprincipal_weighted = weighted_sum - principal_term
    fourier_rhs = n * M - (3 ** d) * (M * M)
    fourier_residual = nonprincipal_weighted - float(fourier_rhs)

    # --- identity check C: direct autocorrelation on B = {0,+-1}^d ---
    r = np.fft.ifftn(a2).real
    zero = (0,) * d
    r0 = float(r[zero])
    offs = b_offsets(d)
    vals = [float(r[e]) for e in offs]
    sum_B_r = math.fsum(vals)
    max_abs_r_B = max(abs(v) for v in vals)
    max_abs_offdiag_r_B = max(
        (abs(v) for e, v in zip(offs, vals) if any(e)), default=0.0
    )
    max_rounding_residual_B = max(abs(v - round(v)) for v in vals)
    r0_int = int(round(r0))
    offdiag_int_sum = sum(int(round(v)) for e, v in zip(offs, vals) if any(e))
    adjacent_pairs = offdiag_int_sum // 2 if offdiag_int_sum >= 0 else -1
    independent = bool(
        r0_int == M
        and offdiag_int_sum == 0
        and max_rounding_residual_B < 1e-6
        and max_abs_offdiag_r_B < 1e-6
    )

    # --- Parseval ---
    parseval_sum = float(np.sum(a2))
    parseval_residual = parseval_sum - float(n * M)

    # --- margin ---
    ex = exact_margin(d, M)
    margin_fourier = -nonprincipal_weighted / float(n * M * M)
    margin_roundtrip_residual = margin_fourier - ex["margin"]

    return {
        "name": record["name"],
        "d": d,
        "M": M,
        "n": n,
        "source_path": record["path"],
        "kind": record["kind"],
        "loaded_points": len(pts),
        "unique_points": unique,
        "coordinates_in_range": coords_in_range,
        "independent": independent,
        "adjacent_pairs": adjacent_pairs,
        "r0": r0,
        "r0_residual": r0 - float(M),
        "sum_B_r": sum_B_r,
        "sum_B_r_residual": sum_B_r - float(M),
        "max_abs_r_B": max_abs_r_B,
        "max_abs_offdiag_r_B": max_abs_offdiag_r_B,
        "max_rounding_residual_B": max_rounding_residual_B,
        "identity_lhs_fourier": identity_lhs,
        "identity_rhs_M": float(M),
        "identity_residual": identity_residual,
        "identity_residual_over_M": identity_residual / float(M),
        "nonprincipal_weighted_sum": nonprincipal_weighted,
        "fourier_rhs_7dM_minus_3dM2": float(fourier_rhs),
        "fourier_identity_residual": fourier_residual,
        "fourier_identity_residual_over_M": fourier_residual / float(M),
        "fourier_identity_residual_scaled_by_7d": fourier_residual / float(n),
        "fourier_identity_residual_relative": fourier_residual
        / max(1.0, abs(float(fourier_rhs))),
        "parseval_sum": parseval_sum,
        "parseval_residual": parseval_residual,
        "margin": ex["margin"],
        "margin_fraction": ex["margin_fraction"],
        "baseline": ex["baseline"],
        "baseline_fraction": ex["baseline_fraction"],
        "excess_over_baseline": ex["excess_over_baseline"],
        "excess_fraction": ex["excess_fraction"],
        "margin_from_closed_form": ex["margin_from_closed_form"],
        "margin_from_fourier": margin_fourier,
        "margin_roundtrip_residual": margin_roundtrip_residual,
        "beats_local_decay": ex["beats_local_decay"],
    }


def main() -> int:
    root = find_repo_root(Path(__file__).resolve().parent)
    records = [analyze_record(rec, root) for rec in RECORDS]

    dims = sorted({r["d"] for r in records})
    values: dict[str, float] = {}
    baselines: dict[str, float] = {}
    conventions: dict[str, str] = {}
    for d in dims:
        margins = [r["margin"] for r in records if r["d"] == d]
        names = [r["name"] for r in records if r["d"] == d]
        values[f"d{d}"] = min(margins)
        baselines[f"d{d}"] = float(Fraction(3 ** d, 7 ** d))
        conventions[f"d{d}"] = (
            f"minimum over staged record codes at d={d}: {names} (Pod-3 definitions section 4)"
        )
    beats = {k: bool(values[k] > baselines[k]) for k in values}
    failed_checks_expected = [
        f"species1.beats_local_decay.d{d}"
        for d in (5, 6, 7)
        if values[f"d{d}"] <= baselines[f"d{d}"]
    ]
    advisories = [
        {
            "id": "advisory.d4_above_local_decay",
            "observed": {"margin": values["d4"], "baseline_(3/7)^4": baselines["d4"]},
            "note": "d=4 is advisory only; lower-is-worse kill, margin below baseline",
        }
    ]

    max_identity = max(abs(r["identity_residual"]) for r in records)
    max_fourier = max(abs(r["fourier_identity_residual"]) for r in records)
    max_fourier_scaled = max(
        abs(r["fourier_identity_residual_scaled_by_7d"]) for r in records
    )
    max_fourier_relative = max(
        abs(r["fourier_identity_residual_relative"]) for r in records
    )
    max_offdiag = max(r["max_abs_offdiag_r_B"] for r in records)
    max_round = max(r["max_rounding_residual_B"] for r in records)
    max_sumB = max(abs(r["sum_B_r_residual"]) for r in records)
    max_margin_rt = max(abs(r["margin_roundtrip_residual"]) for r in records)

    out = {
        "agent": AGENT,
        "pod": POD,
        "candidate_id": CANDIDATE_ID,
        "species": "species1",
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "status": "killed",
        "claim": (
            "Exact global clique/Fourier balance identity (1/7^d) sum_chi |xhat(chi)|^2 "
            "k(chi) = M holds on all five staged record codes to numerical residual "
            f"<= {max_identity:.3e}; the normalised balance defect margin "
            "mu_d = (3/7)^d - 1/M is strictly below the local-conditioning baseline "
            "(3/7)^d for every finite nonempty independent set, hence at d=5,6,7 on "
            "the record codes and the Species-1 gate fails (intended kill record)."
        ),
        "exact_identity": {
            "B": "{0,+-1}^d",
            "r(e)": "#{(a,b) in I^2 : a-b=e}",
            "autocorrelation_identity": "sum_{e in B} r(e) = M",
            "kernel": "k(chi) = prod_j (1 + 2 cos(2*pi*chi_j/7)), k(0)=3^d",
            "fourier_identity": "(1/7^d) sum_chi |xhat(chi)|^2 k(chi) = M",
            "fourier_nonprincipal_form": "sum_{chi!=0} |xhat(chi)|^2 k(chi) = 7^d M - 3^d M^2",
            "margin": "mu_d(I) = (3^d M^2 - 7^d M)/(7^d M^2) = -sum_{chi!=0}|xhat|^2 k(chi)/(7^d M^2) = (3/7)^d - 1/M",
            "baseline": "(3/7)^d",
            "kernel_1d_values_j0_to_j6": [float(v) for v in KERNEL_1D],
        },
        "values": values,
        "baselines": baselines,
        "value_convention": conventions,
        "beats_local_decay": beats,
        "failed_checks_expected": failed_checks_expected,
        "advisory": advisories,
        "records": records,
        "summary": {
            "all_records_independent": bool(all(r["independent"] for r in records)),
            "all_adjacent_pairs_zero": bool(all(r["adjacent_pairs"] == 0 for r in records)),
            "max_abs_identity_residual": max_identity,
            "max_abs_fourier_identity_residual": max_fourier,
            "max_abs_fourier_identity_residual_scaled_by_7d": max_fourier_scaled,
            "max_abs_fourier_identity_residual_relative": max_fourier_relative,
            "max_abs_sum_B_r_residual": max_sumB,
            "max_abs_offdiag_r_B": max_offdiag,
            "max_rounding_residual_B": max_round,
            "max_abs_margin_roundtrip_residual": max_margin_rt,
            "identity_residual_within_1e-9": bool(max_identity <= 1e-9),
            "finite_level_only": True,
            "theta_bound_claimed": False,
        },
        "prior_art": {
            "method": (
                "scripts/archive_search.py raises FileNotFoundError on this macOS checkout "
                "(hard-coded /home/callard/shannon/.agents/state); queried "
                "memory/ARCHIVE_INDEX.sqlite directly in read-only mode via FTS5 chunks_fts."
            ),
            "queries": PRIOR_ART_QUERIES,
            "closest_buckets": [12, 19, 26],
            "closest_bucket_hits": [
                "Bucket 12: L4 Cauchy-Schwarz additive-energy lower bound sum |xhat|^4 >= (3/7)^d (vacuous)",
                "Bucket 19: 2^d-cube hole packing/parity defect, asymptotically (2*vartheta/7)^d horizon",
                "Bucket 26: degree-4 frame superoperator / 2-point subcube-alpha cuts",
                "Bucket 18: exp111/exp113 heavy b=1 modes drop 63.4% -> 24.2% (context only)",
                "upper_attack_v6/gen1/fourier: exact active-mode parseval conservation law "
                "sum_{omega in A_d\\{0}} gamma_1^n1 gamma_2^n2 p_S(omega) = (1-rho_d)(vartheta/7)^d "
                "(different weighted convex-combination identity, not the clique autocorrelation identity)",
            ],
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


PRIOR_ART_QUERIES = [
    '"clique" "autocorrelation"',
    '"autocorrelation" "independent"',
    '"autocorrelation" "C7"',
    '"Parseval" "clique"',
    '"balance" "Fourier" "independent"',
    '"clique" "coupling"',
    '"clique" "fiber"',
    '"difference set" "C7"',
    '"2^d" "hole"',
    '"2^d-cube"',
    '"hole-counting"',
    '"local conditioning"',
    '"local-conditioning"',
    '"M^2" "3^d"',
    '"3^d" "M^2"',
    '"sum" "r(e)" "B"',
    '"exact identity" "Parseval" "autocorrelation"',
    '"balanced ternary" "uncertainty"',
    '"Bohr" "full-rank"',
    '"normalized" "balance" "defect"',
]


if __name__ == "__main__":
    raise SystemExit(main())
