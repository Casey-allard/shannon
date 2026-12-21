#!/usr/bin/env python3
"""P3-COLLISION: global additive-energy collision margin on staged record codes.

Standalone Species-1 evaluator.  For each dimension d = 4,5,6,7 it loads the
staged C_7^{\\boxtimes d} record codes, computes over all 7^d Fourier
coordinates

    E_add(I) = #{(a,b,c,d) in I^4 : a+b = c+d}
             = sum_{s in Z_7^d} r(s)^2,   r(s) = #{(a,b) in I^2 : a-b = s}
             = (1/7^d) sum_{chi in Z_7^d} |xhat(chi)|^4,

and emits the MINIMUM over staged records at d of the dimensionless normalized
additive collision energy  E_add(I) / M^3.  On d=4 the identity is additionally
checked by exact integer pairwise-difference counting (no floating point in
the energy itself).

This is a finite-level numerical diagnostic margin only.  It is NOT a proof or
a bound on Theta(C_7).  Run with CUDA_VISIBLE_DEVICES="" and
PYTHONDONTWRITEBYTECODE=1; prints exactly one JSON object on stdout.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-COLLISION"
METRIC_NAME = "normalized_additive_collision_energy"
DIMS = (4, 5, 6, 7)

# --- staged record codes (same canonical paths as pod3 lib/seed_io.py) -------
RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt"},
]

TXT_REL = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
JSON3670_REL = (
    "research/04_specialized_attacks/stage25_theta_c7/primal/"
    "d7_seed_3670_chiral.json"
)


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "lakefile.toml").is_file() and (parent / "research").is_dir():
            return parent
    raise RuntimeError("cannot locate repository root from " + str(here))


def load_points(record: dict, repo: Path) -> list[tuple[int, ...]]:
    d = int(record["d"])
    if record["kind"] == "txt":
        path = repo / TXT_REL[d]
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if record["kind"] == "json3670":
        path = repo / JSON3670_REL
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown record kind {record['kind']!r}")


def cube_mask(d: int) -> list[tuple[int, ...]]:
    """All e in {0, +1, -1}^d (encoded as 0,1,6 mod 7)."""
    out: list[tuple[int, ...]] = []
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        out.append(tuple(e))
    return out


def analyse_record(record: dict, repo: Path) -> dict:
    d = int(record["d"])
    pts = load_points(record, repo)
    M = len(pts)
    if M != int(record["M"]):
        raise ValueError(f"{record['name']}: expected M={record['M']}, loaded {M}")
    if len(set(pts)) != M:
        raise ValueError(f"{record['name']}: duplicate points")
    n = 7 ** d

    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0

    # Unnormalised DFT: xhat(chi) = sum_{v in I} exp(-2*pi*i chi.v / 7).
    xh = np.fft.fftn(x)
    a = np.abs(xh)
    a2 = a * a
    sum_a2 = float(a2.sum())
    sum_a4 = float((a2 * a2).sum())
    parseval_ratio = sum_a2 / (n * M)
    if abs(parseval_ratio - 1.0) > 1e-9:
        raise ValueError(f"{record['name']}: Parseval ratio {parseval_ratio}")

    # Integer autocorrelation r(s) = #{(a,b) in I^2 : a-b=s} via inverse FFT.
    r = np.fft.ifftn(a2).real
    r_int = np.rint(r).astype(np.int64)
    max_round_resid = float(np.max(np.abs(r - r_int)))
    if max_round_resid > 1e-5:
        raise ValueError(f"{record['name']}: non-integer autocorrelation residual {max_round_resid}")
    if int(r_int.min()) < 0:
        raise ValueError(f"{record['name']}: negative autocorrelation")
    if int(r_int.sum()) != M * M:
        raise ValueError(f"{record['name']}: autocorrelation sum != M^2")

    # Independence audit: sum of r(e) over e in {0,+-1}^d equals M iff no
    # distinct pair differs by a vector in {0,+-1}^d.
    cube_sum = 0
    for e in cube_mask(d):
        cube_sum += int(r_int[e])
    adjacent_pairs = cube_sum - M
    if adjacent_pairs != 0:
        raise ValueError(f"{record['name']}: adjacent_pairs={adjacent_pairs}, not independent")

    E_fourier = sum_a4 / n
    E_autocorr = int(np.sum(r_int * r_int))
    fourier_minus_auto = E_fourier - E_autocorr

    out = {
        "name": record["name"],
        "d": d,
        "M": M,
        "n": n,
        "input_kind": record["kind"],
        "parseval_sum_abs_xhat_sq_over_nM": parseval_ratio,
        "independent": True,
        "adjacent_pairs": adjacent_pairs,
        "max_abs_xhat_over_M": float(a.max() / M),
        "autocorrelation_rounding_max_residual": max_round_resid,
        "fourier_sum_abs_xhat4": sum_a4,
        "additive_energy_fourier": E_fourier,
        "additive_energy_autocorr_exact": E_autocorr,
        "fourier_minus_autocorr": fourier_minus_auto,
        "E_add_over_M4": sum_a4 / (M ** 4),
        "E_add_over_M3": E_fourier / (M ** 3),
        "E_add_over_M3_from_autocorr": E_autocorr / (M ** 3),
    }

    # Exact integer convolution identity check at d=4: enumerate all ordered
    # pairs and count difference vectors in Z_7^4, E_add = sum_s r(s)^2.
    if d == 4:
        coords = np.array(pts, dtype=np.int64)
        idx = np.zeros((M, M), dtype=np.int64)
        for j in range(d):
            diff = (coords[:, None, j] - coords[None, :, j]) % 7
            idx += diff * (7 ** j)
        counts = np.bincount(idx.ravel(), minlength=n).astype(np.int64)
        E_exact = int(np.sum(counts * counts))
        out["d4_exact_pair_count_E_add"] = E_exact
        out["d4_exact_counts_sum"] = int(counts.sum())
        out["d4_exact_vs_autocorr_equal"] = bool(E_exact == E_autocorr)
        out["d4_fourier_minus_exact"] = float(E_fourier - E_exact)
        out["d4_abs_fourier_minus_exact_over_exact"] = float(abs(E_fourier - E_exact) / E_exact)
        if E_exact != E_autocorr:
            raise ValueError(f"{record['name']}: exact d=4 E_add != autocorr E_add")
        if abs(E_fourier - E_exact) > 1e-6 * max(1, E_exact):
            raise ValueError(f"{record['name']}: Fourier E_add deviates from exact E_add")
    return out


def main() -> None:
    repo = find_repo_root()
    per_code = [analyse_record(r, repo) for r in RECORDS]

    values: dict[str, float] = {}
    selected: dict[str, str] = {}
    for d in DIMS:
        rows = [row for row in per_code if row["d"] == d]
        if not rows:
            raise RuntimeError(f"no record for d={d}")
        best = min(rows, key=lambda row: row["E_add_over_M3"])
        values[f"d{d}"] = float(best["E_add_over_M3"])
        selected[f"d{d}"] = best["name"]

    baselines = {f"d{d}": (3.0 / 7.0) ** d for d in DIMS}
    excess = {k: values[k] - baselines[k] for k in values}
    ratio = {k: values[k] / baselines[k] for k in values}

    d4row = next(row for row in per_code if row["d"] == 4)
    identity_check = {
        "d": 4,
        "record": d4row["name"],
        "M": d4row["M"],
        "exact_pair_count_E_add": d4row["d4_exact_pair_count_E_add"],
        "autocorr_E_add": d4row["additive_energy_autocorr_exact"],
        "fourier_E_add": d4row["additive_energy_fourier"],
        "exact_vs_autocorr_equal": d4row["d4_exact_vs_autocorr_equal"],
        "fourier_minus_exact": d4row["d4_fourier_minus_exact"],
        "abs_fourier_minus_exact_over_exact": d4row["d4_abs_fourier_minus_exact_over_exact"],
        "statement": (
            "E_add = #{(a,b,c,d) in I^4 : a+b=c+d} = sum_s r(s)^2 = "
            "(1/7^d) sum_chi |xhat(chi)|^4, verified by exact integer "
            "pairwise-difference counting at d=4."
        ),
    }

    result = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
        "selected_record_by_d": selected,
        "baseline_(3/7)^d": baselines,
        "excess_over_(3/7)^d": excess,
        "ratio_over_(3/7)^d": ratio,
        "identity_check_d4": identity_check,
        "per_code": per_code,
        "claim_scope": (
            "Finite-level numerical diagnostic margin on the staged d=4..7 "
            "record codes; NOT a proof of any Theta(C7) bound."
        ),
    }
    print(json.dumps(result, indent=2, sort_keys=False))


if __name__ == "__main__":
    main()
