#!/usr/bin/env python3
"""T-4 / p3-w08 -- all-d clique-Fourier balance theorem and its precise impossibility.

THEOREM (proved, written proof; every d >= 1 and every finite independent set
I of C7^{boxtimes d}, with M = |I| > 0).

Let x = 1_I on Z_7^d, B = {0, +-1}^d, and
    r(e) = #{(a,b) in I^2 : a - b = e},        e in Z_7^d.
Then r(0) = M and r(e) = 0 for every e in B \\ {0} (independence), hence
    sum_{e in B} r(e) = M.                                          (1)
With xhat(chi) = sum_{a in I} exp(-2*pi*i * chi.a / 7), Fourier inversion gives
    r(e) = (1/7^d) sum_chi |xhat(chi)|^2 exp(2*pi*i * chi.e / 7).
Summing over e in B and using
    k(chi) := sum_{e in B} exp(2*pi*i * chi.e / 7)
            = prod_{j=1}^d (1 + 2 cos(2*pi*chi_j/7)),      k(0) = 3^d,
we get
    (1/7^d) sum_chi |xhat(chi)|^2 k(chi) = M,                       (2)
    sum_{chi != 0} |xhat(chi)|^2 k(chi) = 7^d M - 3^d M^2.          (3)
The normalized higher-is-better balance defect margin is
    mu_d(I) := (3^d M^2 - 7^d M)/(7^d M^2)
             = - sum_{chi != 0} |xhat(chi)|^2 k(chi) / (7^d M^2)
             = (3/7)^d - 1/M.                                     (4)
Since M is finite and positive, 1/M > 0, so for EVERY d >= 1 and EVERY finite
nonempty independent set I:
    mu_d(I) = (3/7)^d - 1/M < (3/7)^d.                              (5)
Absolute gap to the local-conditioning baseline (3/7)^d:
    Delta_d(I) := (3/7)^d - mu_d(I) = 1/M > 0,
relative gap:
    Delta_d(I)/(3/7)^d = (7/3)^d / M >= 1/3^d > 0   (using M <= 7^d).
Hence the exact clique-coupled Fourier balance identity can NEVER beat the
local-conditioning baseline (3/7)^d, at any finite d or any size M. The
leading normalized term of (2) is 3^d M^2/(7^d M^2) = (3/7)^d, the same rate
as local vertex conditioning; the remaining -1/M correction is strictly
negative. This is an all-d impossibility for this route/metric, not a
Theta(C7) bound.

NUMERICAL VERIFICATION (finite-level only): all five corrected canonical record
codes, d4 M=108, d5 M=367, d6 M=1118 (SYNC_01 E3 corrected benchmark), d7
M=3670 and d7 M=3686, loaded from their stored coordinate files; full 7^d FFT
checks of (1)-(4) and exact rational margins/gaps.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Output: one JSON object on stdout.
"""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

AGENT = "p3-w08"
POD = "pod3_globald"
WORKSTREAM = "t4_globald"
ROUND = 2
TREE = "c5f2cc0dd3e255de"
ORDER = "ORD-8"

TXT_SEEDS = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
D6_M1118_TXT = (
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
    "runs/round1/pod4_witness/data/d6_stage25_1118.txt"
)
D6_M1109_OLD = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"
JSON_SEED_3670 = (
    "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)

# Corrected canonical benchmark: d=6 M=1118 replaces Round-1 M=1109 (SYNC_01 E3).
CANONICAL_RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt", "path": TXT_SEEDS[4]},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt", "path": TXT_SEEDS[5]},
    {"name": "M1118_d6", "d": 6, "M": 1118, "kind": "txt_comment", "path": D6_M1118_TXT},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670", "path": JSON_SEED_3670},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt", "path": TXT_SEEDS[7]},
]

SUPERSEDED_RECORDS = [
    {"name": "M1109_d6_round1_superseded", "d": 6, "M": 1109, "kind": "txt", "path": D6_M1109_OLD},
]

KERNEL_1D = np.array(
    [1.0 + 2.0 * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)],
    dtype=np.float64,
)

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


def find_repo_root(start: Path) -> Path:
    p = start.resolve()
    for cand in [p] + list(p.parents):
        if (cand / "lakefile.toml").is_file() and (cand / "research").is_dir():
            return cand
    raise RuntimeError(f"cannot locate repository root above {start}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_points(record: dict, root: Path) -> tuple[list[tuple[int, ...]], int]:
    d = int(record["d"])
    kind = record["kind"]
    path = root / record["path"]
    comment_lines = 0
    if kind in ("txt", "txt_comment"):
        pts: list[tuple[int, ...]] = []
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                stripped = line.strip()
                if not stripped:
                    continue
                if stripped.startswith("#"):
                    if kind != "txt_comment":
                        raise ValueError(f"unexpected comment line in {path}: {line!r}")
                    comment_lines += 1
                    continue
                toks = stripped.split()
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
        if kind == "txt_comment" and comment_lines != 1:
            raise ValueError(f"expected exactly one comment header line in {path}")
        return pts, comment_lines
    if kind == "json3670":
        with path.open("r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]], 0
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


def exact_margin_parts(d: int, M: int) -> dict:
    n = 7 ** d
    margin = Fraction(3 ** d * M * M - n * M, n * M * M)
    baseline = Fraction(3 ** d, n)
    closed = baseline - Fraction(1, M)
    if margin != closed:
        raise AssertionError("margin closed-form mismatch")
    gap = baseline - margin
    if gap != Fraction(1, M):
        raise AssertionError("gap != 1/M")
    rel_gap = gap / baseline
    return {
        "baseline_fraction": f"{baseline.numerator}/{baseline.denominator}",
        "margin_fraction": f"{margin.numerator}/{margin.denominator}",
        "gap_fraction": f"{gap.numerator}/{gap.denominator}",
        "relative_gap_fraction": f"{rel_gap.numerator}/{rel_gap.denominator}",
        "baseline": float(baseline),
        "margin": float(margin),
        "gap": float(gap),
        "relative_gap": float(rel_gap),
        "margin_closed_form_float": float(baseline) - 1.0 / M,
        "beats_baseline": bool(margin > baseline),
    }


def analyze_record(record: dict, root: Path) -> dict:
    d = int(record["d"])
    M_expected = int(record["M"])
    n = 7 ** d
    path = root / record["path"]
    pts, comment_lines = load_points(record, root)
    M = len(pts)
    unique = len(set(pts))
    coords_in_range = all(len(p) == d and all(0 <= c <= 6 for c in p) for p in pts)
    if M != M_expected:
        raise ValueError(f"{record['name']}: loaded {M} points, expected {M_expected}")
    if unique != M:
        raise ValueError(f"{record['name']}: duplicate points")
    if not coords_in_range:
        raise ValueError(f"{record['name']}: coordinates out of range")

    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = xh.real * xh.real + xh.imag * xh.imag
    k = kernel_grid(d)

    # (a) normalized identity (1/7^d) sum_chi |xhat|^2 k(chi) = M
    weighted_sum = float(np.sum(a2 * k))
    identity_lhs = weighted_sum / n
    identity_residual = identity_lhs - float(M)

    # (b) non-principal Fourier form sum_{chi != 0} |xhat|^2 k(chi) = 7^d M - 3^d M^2
    principal_term = float(3 ** d) * float(M * M)
    nonprincipal_weighted = weighted_sum - principal_term
    fourier_rhs = n * M - (3 ** d) * (M * M)
    fourier_residual = nonprincipal_weighted - float(fourier_rhs)

    # (c) direct autocorrelation check sum_{e in B} r(e) = M, r(0)=M, r(e)=0 on B\{0}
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

    parseval_sum = float(np.sum(a2))
    parseval_residual = parseval_sum - float(n * M)

    ex = exact_margin_parts(d, M)
    margin_from_fourier = -nonprincipal_weighted / float(n * M * M)
    margin_roundtrip_residual = margin_from_fourier - ex["margin"]

    return {
        "name": record["name"],
        "d": d,
        "M": M,
        "M_expected": M_expected,
        "n": n,
        "source_path": record["path"],
        "source_sha256": sha256_file(path),
        "kind": record["kind"],
        "comment_lines_skipped": comment_lines,
        "loaded_points": M,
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
        "fourier_identity_residual_scaled_by_7d": fourier_residual / float(n),
        "fourier_identity_residual_relative": fourier_residual
        / max(1.0, abs(float(fourier_rhs))),
        "parseval_sum": parseval_sum,
        "parseval_residual": parseval_residual,
        "margin": ex["margin"],
        "margin_fraction": ex["margin_fraction"],
        "baseline": ex["baseline"],
        "baseline_fraction": ex["baseline_fraction"],
        "gap": ex["gap"],
        "gap_fraction": ex["gap_fraction"],
        "relative_gap": ex["relative_gap"],
        "relative_gap_fraction": ex["relative_gap_fraction"],
        "excess_over_baseline": ex["margin"] - ex["baseline"],
        "margin_from_closed_form": ex["margin_closed_form_float"],
        "margin_from_fourier": margin_from_fourier,
        "margin_roundtrip_residual": margin_roundtrip_residual,
        "beats_baseline": ex["beats_baseline"],
    }


def main() -> int:
    root = find_repo_root(Path(__file__).resolve().parent)
    records = [analyze_record(rec, root) for rec in CANONICAL_RECORDS]
    superseded = [analyze_record(rec, root) for rec in SUPERSEDED_RECORDS]

    dims = sorted({r["d"] for r in records})
    values: dict[str, float] = {}
    baselines: dict[str, float] = {}
    gaps: dict[str, float] = {}
    exact_by_dim: dict[str, dict] = {}
    conventions: dict[str, str] = {}
    for d in dims:
        rs = [r for r in records if r["d"] == d]
        best = min(rs, key=lambda r: r["margin"])
        values[f"d{d}"] = best["margin"]
        baselines[f"d{d}"] = best["baseline"]
        gaps[f"d{d}"] = best["gap"]
        exact_by_dim[f"d{d}"] = {
            "record": best["name"],
            "margin_fraction": best["margin_fraction"],
            "baseline_fraction": best["baseline_fraction"],
            "gap_fraction": best["gap_fraction"],
            "relative_gap_fraction": best["relative_gap_fraction"],
        }
        conventions[f"d{d}"] = (
            "minimum over corrected canonical record codes at this dimension: "
            + ", ".join(r["name"] for r in rs)
        )
    beats = {k: bool(values[k] > baselines[k]) for k in values}
    failed_checks_expected = [
        f"species1.beats_local_decay.d{d}"
        for d in (5, 6, 7)
        if values[f"d{d}"] <= baselines[f"d{d}"]
    ]

    max_identity = max(abs(r["identity_residual"]) for r in records)
    max_fourier_scaled = max(
        abs(r["fourier_identity_residual_scaled_by_7d"]) for r in records
    )
    max_fourier_relative = max(
        abs(r["fourier_identity_residual_relative"]) for r in records
    )
    max_fourier_abs = max(abs(r["fourier_identity_residual"]) for r in records)
    max_sumB = max(abs(r["sum_B_r_residual"]) for r in records)
    max_offdiag = max(r["max_abs_offdiag_r_B"] for r in records)
    max_round = max(r["max_rounding_residual_B"] for r in records)
    max_margin_rt = max(abs(r["margin_roundtrip_residual"]) for r in records)
    max_margin_closed_form = max(
        abs(r["margin"] - r["margin_from_closed_form"]) for r in records
    )

    out = {
        "agent": AGENT,
        "pod": POD,
        "workstream": WORKSTREAM,
        "round": ROUND,
        "tree": TREE,
        "order": ORDER,
        "status": "proved (written proof)",
        "is_candidate": False,
        "gate_passed": False,
        "all_d_proof_status": {
            "identity": "proved (written proof): eq. (1)-(3) hold for every d>=1 and every finite independent set I of C7^{boxtimes d}",
            "impossibility": "proved (written proof): mu_d(I)=(3/7)^d-1/M < (3/7)^d for every d>=1 and every finite nonempty independent set I",
            "finite_verification": "numerical (float64 full-7^d FFT; exact rational margin/gap) on the corrected canonical record codes d4 108, d5 367, d6 1118, d7 3670/3686",
            "theta_bound_claimed": False,
            "finite_level_only_for_record_values": True,
        },
        "claim": (
            "For every d>=1 and every finite nonempty independent set I of C7^{boxtimes d} "
            "with M=|I|, r(e)=#{(a,b) in I^2:a-b=e} satisfies r(0)=M, r(e)=0 for "
            "e in B\\{0} (B={0,+-1}^d), sum_{e in B}r(e)=M, and the Fourier identity "
            "(1/7^d)sum_chi |xhat(chi)|^2 k(chi)=M, sum_{chi!=0}|xhat(chi)|^2 k(chi)=7^d M-3^d M^2 "
            "with k(chi)=prod_j(1+2cos(2pi chi_j/7)); the normalized balance margin is "
            "mu_d=(3^d M^2-7^d M)/(7^d M^2)=(3/7)^d-1/M, which is strictly below the "
            "local-conditioning baseline (3/7)^d for every finite M>0, with absolute gap 1/M "
            "and relative gap (7/3)^d/M >= 1/3^d. Hence this all-d route can never beat the "
            "baseline. The identity and margins are verified on the corrected codes."
        ),
        "theorem": {
            "B": "{0,+-1}^d",
            "r(e)": "#{(a,b) in I^2 : a-b=e}",
            "autocorrelation_identity": "sum_{e in B} r(e) = M",
            "kernel": "k(chi) = prod_j (1 + 2 cos(2*pi*chi_j/7)), k(0)=3^d",
            "fourier_identity": "(1/7^d) sum_chi |xhat(chi)|^2 k(chi) = M",
            "fourier_nonprincipal_form": "sum_{chi!=0} |xhat(chi)|^2 k(chi) = 7^d M - 3^d M^2",
            "margin": "mu_d(I) = (3^d M^2 - 7^d M)/(7^d M^2) = (3/7)^d - 1/M",
            "baseline": "(3/7)^d",
            "gap": "Delta_d(I) = (3/7)^d - mu_d(I) = 1/M > 0",
            "relative_gap": "Delta_d(I)/(3/7)^d = (7/3)^d / M >= 1/3^d > 0 (since M <= 7^d)",
            "impossibility": "mu_d(I) < (3/7)^d for every d>=1 and every finite M>0; never beats local decay",
            "kernel_1d_values_j0_to_j6": [float(v) for v in KERNEL_1D],
        },
        "proof_steps": [
            "1. Identify V(C7^{boxtimes d}) with Z_7^d; distinct a,b are adjacent iff a-b in B\\{0}, B={0,+-1}^d.",
            "2. r(e)=#{(a,b) in I^2:a-b=e} is a nonnegative integer. Independence gives r(e)=0 for e in B\\{0}; the diagonal gives r(0)=M; hence sum_{e in B} r(e)=M.",
            "3. x=1_I on Z_7^d, xhat(chi)=sum_{a in I} exp(-2*pi*i*chi.a/7). Then |xhat(chi)|^2=sum_e r(e) exp(-2*pi*i*chi.e/7).",
            "4. Character orthogonality on Z_7^d: r(e)=(1/7^d) sum_chi |xhat(chi)|^2 exp(2*pi*i*chi.e/7).",
            "5. Sum over e in B: sum_{e in B} r(e)=(1/7^d) sum_chi |xhat(chi)|^2 k(chi), with k(chi)=prod_j sum_{e_j in {0,+-1}} exp(2*pi*i*chi_j*e_j/7)=prod_j(1+2cos(2*pi*chi_j/7)), k(0)=3^d.",
            "6. By step 2 the left side is M, giving (1/7^d)[3^d M^2 + sum_{chi!=0}|xhat(chi)|^2 k(chi)]=M, i.e. sum_{chi!=0}|xhat(chi)|^2 k(chi)=7^d M - 3^d M^2.",
            "7. Divide (3^d M^2 - 7^d M) by 7^d M^2: mu_d(I)=(3/7)^d - 1/M = -sum_{chi!=0}|xhat(chi)|^2 k(chi)/(7^d M^2).",
            "8. M is a positive integer, so 1/M>0 and mu_d(I)<(3/7)^d for every d>=1 and every finite nonempty independent set I. Absolute gap = 1/M > 0; relative gap = (7/3)^d/M >= 1/3^d > 0.",
        ],
        "correction": {
            "authority": "SYNC_01.md section 3 E3 / MASTER_OBSTRUCTION_MAP_APPEND_01.md",
            "old_d6_M": 1109,
            "corrected_d6_M": 1118,
            "corrected_d6_path": D6_M1118_TXT,
            "note": "d=4 M=108, d=5 M=367, d=7 M=3670/3686 unchanged; old M=1109 kept only as superseded reference.",
        },
        "records": records,
        "superseded_reference_records": superseded,
        "values_by_dimension": values,
        "baselines_by_dimension": baselines,
        "gaps_by_dimension": gaps,
        "exact_by_dimension": exact_by_dim,
        "value_convention": conventions,
        "beats_local_decay": beats,
        "expected_failed_species1_checks": failed_checks_expected,
        "summary": {
            "all_canonical_records_independent": bool(all(r["independent"] for r in records)),
            "all_canonical_adjacent_pairs_zero": bool(all(r["adjacent_pairs"] == 0 for r in records)),
            "max_abs_identity_residual": max_identity,
            "max_abs_fourier_identity_residual": max_fourier_abs,
            "max_abs_fourier_identity_residual_scaled_by_7d": max_fourier_scaled,
            "max_abs_fourier_identity_residual_relative": max_fourier_relative,
            "max_abs_sum_B_r_residual": max_sumB,
            "max_abs_offdiag_r_B": max_offdiag,
            "max_rounding_residual_B": max_round,
            "max_abs_margin_roundtrip_residual": max_margin_rt,
            "max_abs_margin_closed_form_float_residual": max_margin_closed_form,
            "identity_residual_within_1e-9": bool(max_identity <= 1e-9),
            "margin_closed_form_and_gap_exact_rational": True,
            "theta_bound_claimed": False,
        },
        "prior_art": {
            "method": (
                "Round-1 read-only FTS5 queries on memory/ARCHIVE_INDEX.sqlite "
                "(scripts/archive_search.py errors on this macOS checkout due to hard-coded "
                "/home/callard/shannon/.agents/state); same 20 queries recorded here. "
                "Round-2 teammates' T-4 outputs were read: p3-w01 corrected benchmark, "
                "p3-w02 corrected Fourier diagnostics, p3-w12 corrected scaling audit "
                "(its clique_balance matches this formula), p3-w20/p3-w23."
            ),
            "queries": PRIOR_ART_QUERIES,
            "closest_buckets": [12, 19, 26, 18],
            "closest_bucket_hits": [
                "Bucket 12: L4 Cauchy-Schwarz additive-energy lower bound sum |xhat|^4 >= (3/7)^d (vacuous)",
                "Bucket 19: 2^d-cube hole packing/parity defect, asymptotically (2*vartheta/7)^d horizon",
                "Bucket 26: degree-4 frame superoperator / 2-point subcube-alpha cuts",
                "Bucket 18: exp111 heavy b=1 record diagnostics (context only)",
                "Round-1 P3-CLIQUE-BALANCE (same identity, killed at finite d=4..7) is now proved as an all-d impossibility; file paths runs/round1/pod3_globald/candidates_lead/P3-CLIQUE-BALANCE/ and workers_lead/p3-w08/ are frozen read-only.",
            ],
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
