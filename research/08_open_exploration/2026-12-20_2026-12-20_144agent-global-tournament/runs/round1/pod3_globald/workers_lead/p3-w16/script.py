#!/usr/bin/env python3
"""Species-1 evaluator for candidate P3-B0-LEAK (worker p3-w16, Pod 3).

Computes, from the stored coordinate files and over all 7^d Fourier
coordinates, the non-principal B_0-leakage fraction of each staged record
code (M=108 at d=4; M=367 at d=5; M=1109 at d=6; M=3670 and M=3686 at d=7),
and reports the per-dimension MINIMUM over the staged record codes at that d.

Conventions (matching exp111 / MASTER_OBSTRUCTION_MAP and lib/seed_io.py):
  Z_7 = {0,...,6}; B_0 = {0, +-1, +-2}^d = {0,1,2,5,6}^d; complement per
  coordinate is {3,4} = {+-3}.
  x(v) = 1_{v in I} is the indicator of an independent set I of C_7^{\\boxtimes d}.
  xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7)   (unnormalised numpy FFT).
  leakage_d(I) = sum_{chi in B_0, chi != 0} |xhat(chi)|^2
                 / sum_{chi != 0} |xhat(chi)|^2.
  The denominator is computed exactly as 7^d * M - M^2 by Parseval, and is
  cross-checked against the FFT sum.

This is a finite-level Fourier diagnostic only.  It is not a new obstruction
and must not be quoted as a Theta(C_7) bound.

Prints ONLY one Species-1 JSON object on stdout.  Any failure raises.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

TXT_SEEDS = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
JSON_SEED_3670 = (
    "research/04_specialized_attacks/stage25_theta_c7/primal/"
    "d7_seed_3670_chiral.json"
)

# Canonical staged record-code table (same as pod3 lib/seed_io.RECORDS).
RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt"},
]


def find_repo_root() -> Path:
    here = Path(__file__).resolve().parent
    for cand in (here, *here.parents):
        if (cand / "research" / "02_discovery_stages").is_dir() and (
            cand / "ShannonC7"
        ).is_dir():
            return cand
    raise RuntimeError("cannot locate repository root from " + str(here))


def load_points(repo: Path, rec: dict) -> list[tuple[int, ...]]:
    d = int(rec["d"])
    kind = rec["kind"]
    if kind == "txt":
        path = repo / TXT_SEEDS[d]
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        if len(pts) != int(rec["M"]):
            raise ValueError(f"{rec['name']}: expected M={rec['M']}, got {len(pts)}")
        return pts
    if kind == "json3670":
        path = repo / JSON_SEED_3670
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        if int(obj["size"]) != int(rec["M"]):
            raise ValueError(f"{rec['name']}: JSON size != M")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown record kind {kind!r}")


def b0_mask(d: int, shape: tuple[int, ...]) -> np.ndarray:
    """True exactly on B_0 = {0,+-1,+-2}^d = {0,1,2,5,6}^d."""
    mask = np.ones(shape, dtype=bool)
    keep = np.array([c not in (3, 4) for c in range(7)], dtype=bool)
    for axis in range(d):
        dims = [1] * d
        dims[axis] = 7
        mask &= keep.reshape(dims)
    return mask


def analyse(repo: Path, rec: dict) -> dict:
    d = int(rec["d"])
    M = int(rec["M"])
    n = 7 ** d
    pts = load_points(repo, rec)
    if len(set(pts)) != M:
        raise ValueError(f"{rec['name']}: duplicate points")
    shape = (7,) * d
    x = np.zeros(shape, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = xh.real * xh.real + xh.imag * xh.imag

    # ---- Parseval cross-check and exact non-principal denominator ----
    tot2 = float(a2.sum())
    principal2 = float(a2[(0,) * d])
    np2_exact = float(n * M - M * M)  # 7^d * M - M^2, exact integer in float64 for d<=7
    if np2_exact <= 0.0:
        raise ValueError(f"{rec['name']}: non-positive non-principal mass")
    tot2_rel = abs(tot2 - n * M) / float(n * M)
    np2_rel = abs((tot2 - principal2) - np2_exact) / np2_exact
    if tot2_rel > 1e-9 or np2_rel > 1e-9:
        raise ValueError(
            f"{rec['name']}: Parseval residual too large tot={tot2_rel} np={np2_rel}"
        )

    # ---- Numerator: non-principal B_0 leakage mass ----
    mask = b0_mask(d, shape)
    mask[(0,) * d] = False
    num = float(a2[mask].sum())

    # ---- Exact-integer independence audit via autocorrelation ----
    # r(e) = #{(a,b) in I^2 : b - a = e} = ifft(|xhat|^2)(e).
    r = np.fft.ifftn(a2).real
    idx = np.array([0, 1, 6])
    sub = r[np.ix_(*([idx] * d))]
    rounded = np.rint(sub)
    max_dev = float(np.abs(sub - rounded).max())
    if max_dev > 1e-6:
        raise ValueError(f"{rec['name']}: non-integer autocorrelation ({max_dev})")
    adj_total = int(rounded.sum()) - M  # e=0 diagonal contributes M
    if adj_total != 0:
        raise ValueError(f"{rec['name']}: code is not independent (adj={adj_total})")

    # ---- Independent second computation of the numerator ----
    # sum_{chi in B_0} |xhat(chi)|^2 = sum_e r(e) * prod_j K(e_j),
    # where K(t) = sum_{c in {0,1,2,5,6}} exp(2*pi*i*c*t/7) is real.
    k1 = np.array(
        [
            1.0 + 2.0 * math.cos(2.0 * math.pi * t / 7.0)
            + 2.0 * math.cos(4.0 * math.pi * t / 7.0)
            for t in range(7)
        ],
        dtype=np.float64,
    )
    kern = np.ones(shape, dtype=np.float64)
    for axis in range(d):
        dims = [1] * d
        dims[axis] = 7
        kern *= k1.reshape(dims)
    num_cross = float((r * kern).sum()) - principal2
    cross_rel = abs(num_cross - num) / max(num, 1e-300)
    if cross_rel > 1e-7:
        raise ValueError(f"{rec['name']}: cross-check mismatch rel={cross_rel}")

    leakage = num / np2_exact
    base = (3.0 / 7.0) ** d
    return {
        "name": rec["name"],
        "d": d,
        "M": M,
        "n": n,
        "independent_adjacent_pairs": adj_total // 2,
        "leakage_fraction": leakage,
        "baseline_3_over_7_pow_d": base,
        "excess_over_baseline": leakage - base,
        "ratio_to_baseline": leakage / base,
        "heuristic_5_over_7_pow_d": (5.0 / 7.0) ** d,
        "principal_mass_fraction": principal2 / tot2,
        "numerator_mass": num,
        "denominator_mass_exact": np2_exact,
        "parseval_total_rel_residual": tot2_rel,
        "nonprincipal_mass_rel_residual": np2_rel,
        "numerator_crosscheck_rel_residual": cross_rel,
        "autocorrelation_rounding_max_dev": max_dev,
    }


def compute_margins() -> dict:
    repo = find_repo_root()
    records = [analyse(repo, rec) for rec in RECORDS]
    values: dict[str, float] = {}
    selected: dict[str, str] = {}
    for d in (4, 5, 6, 7):
        at_d = [r for r in records if r["d"] == d]
        if not at_d:
            raise ValueError(f"no staged record code at d={d}")
        best = min(at_d, key=lambda r: r["leakage_fraction"])
        values[f"d{d}"] = float(best["leakage_fraction"])
        selected[f"d{d}"] = str(best["name"])
    return {
        "species": "species1",
        "candidate_id": "P3-B0-LEAK",
        "metric_name": "nonprincipal_b0_leakage_fraction",
        "direction": "higher_is_better",
        "values": values,
        "min_selection": selected,
        "records": records,
        "caveat": (
            "Finite-level nonprincipal B_0-leakage diagnostic on the staged "
            "record codes; adjacent to Bucket 22's B_0-leakage observation, "
            "not a new obstruction and not a Theta(C_7) bound."
        ),
    }


def main() -> int:
    out = compute_margins()
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
