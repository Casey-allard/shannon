#!/usr/bin/env python3
"""Worker p3-w10: per-code heavy b=1 mode counts, exact F_7 ranks, and rank/d.

Standalone script (does not import lib/ or the candidate evaluator).
Reads the five staged record codes from their repository files, scans the
full 7^d frequency grid, and reports for every code:
  - heavy_b1_count: #{chi : b(chi)=1 and |xhat(chi)|/M >= 0.25}
  - heavy_b1_f7_rank: exact rank over F_7 of those integer frequency vectors
  - rank_over_d: heavy_b1_f7_rank / d
Also reports the per-dimension minima that define the Species-1 metric
heavy_b1_mode_f7_rank_fraction, plus independence and Parseval audits.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-BOHR-RANK"
METRIC_NAME = "heavy_b1_mode_f7_rank_fraction"
THRESHOLD = 0.25
NEAR_THRESHOLD_WINDOW = 2e-3
FIELD = 7
DIMS = (4, 5, 6, 7)

RECORDS = (
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "format": "txt",
        "file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "format": "txt",
        "file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1109_d6",
        "d": 6,
        "M": 1109,
        "format": "txt",
        "file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "format": "json3670",
        "file": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "format": "txt",
        "file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
)


def repo_root() -> Path:
    for parent in Path(__file__).resolve().parents:
        if (parent / "lakefile.toml").is_file() and (parent / "research").is_dir():
            return parent
    raise RuntimeError("repository root (lakefile.toml + research/) not found above script")


def load_points(record: dict, root: Path) -> list[tuple[int, ...]]:
    d = int(record["d"])
    path = root / record["file"]
    if record["format"] == "txt":
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if not toks:
                    continue
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {path}: {line!r}")
                pts.append(tuple(int(t) % FIELD for t in toks))
    elif record["format"] == "json3670":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError(f"JSON seed header mismatch in {path}")
        pts = [tuple(int(q) % FIELD for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(f"unknown format {record['format']!r}")
    if len(pts) != int(record["M"]):
        raise ValueError(f"{record['name']}: expected M={record['M']}, loaded {len(pts)}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"{record['name']}: duplicate points")
    return pts


def indicator(pts: list[tuple[int, ...]], d: int) -> np.ndarray:
    x = np.zeros((FIELD,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    return x


def outside_B0_count(d: int) -> np.ndarray:
    b = np.zeros((FIELD,) * d, dtype=np.int16)
    for j in range(d):
        shape = [1] * d
        shape[j] = FIELD
        axis = np.arange(FIELD, dtype=np.int8).reshape(shape)
        b = b + ((axis == 3) | (axis == 4)).astype(np.int16)
    return b


def exact_heavy_b1_decision(
    pts: list[tuple[int, ...]], chi: tuple[int, ...], M: int
) -> bool:
    """Exact cyclotomic comparison deciding |xhat(chi)|/M >= 1/4.

    |xhat(chi)|^2 = sum_m c_m zeta^m is reduced to A + B*u1 + C*u1^2 in
    Q(u1), u1 = 2*cos(2*pi/7), the unique root of x^3+x^2-2x-1 in (1,2);
    the sign of 16*|xhat|^2 - M^2 is evaluated exactly over integers on a
    certified rational isolating interval for u1.
    """
    n = [0] * FIELD
    for v in pts:
        k = 0
        for c, x in zip(chi, v):
            k += c * x
        n[k % FIELD] += 1
    c = [sum(n[k] * n[(k + m) % FIELD] for k in range(FIELD)) for m in range(FIELD)]
    dk = [c[k] - c[FIELD - 1] for k in range(FIELD - 1)]
    d0, d1, d2, d3 = dk[0], dk[1], dk[2], dk[3]
    A = d0 - 2 * d2 + d3
    B = d1 - d3
    C = d2 - d3
    scale = 10 ** 15
    anchor = int(1.246979603717467 * scale)
    lo = anchor - 3
    hi = anchor + 4
    p_lo = lo ** 3 + lo ** 2 * scale - 2 * lo * scale ** 2 - scale ** 3
    p_hi = hi ** 3 + hi ** 2 * scale - 2 * hi * scale ** 2 - scale ** 3
    if not (p_lo < 0 < p_hi):
        raise RuntimeError("rational enclosure of 2*cos(2*pi/7) failed")

    def q_num(x: int) -> int:
        return A * scale * scale + B * x * scale + C * x * x

    target = M * M * scale * scale
    n_lo = 16 * q_num(lo) - target
    n_hi = 16 * q_num(hi) - target
    if n_lo > 0 and n_hi > 0:
        return True
    if n_lo < 0 and n_hi < 0:
        return False
    raise RuntimeError(f"exact threshold comparison ambiguous at chi={chi}")


def independence_audit(pts: list[tuple[int, ...]], d: int, xh: np.ndarray) -> dict:
    """Exact adjacent-pair count from the autocorrelation r = ifftn(|xh|^2)."""
    M = len(pts)
    n = FIELD ** d
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    total = 0
    worst_frac = 0.0
    for e in itertools.product((0, 1, FIELD - 1), repeat=d):
        val = float(r[e])
        rv = round(val)
        frac = abs(val - rv)
        if frac > worst_frac:
            worst_frac = frac
        if frac > 1e-6:
            raise ValueError(f"non-integer autocorrelation {val} at {e}")
        total += int(rv)
    bad = total - M  # remove e=0 diagonal
    if bad < 0 or bad % 2:
        raise ValueError("adjacent pair count invalid")
    parseval_residual = abs(float((np.abs(xh) ** 2).sum()) / float(n * M) - 1.0)
    return {
        "independent": bad == 0,
        "adjacent_pairs": bad // 2,
        "autocorrelation_worst_rounding_fraction": worst_frac,
        "parseval_relative_residual": parseval_residual,
    }


def f7_rank(vectors: list[tuple[int, ...]], d: int) -> int:
    """Exact rank over F_7 of integer frequency vectors via Gaussian elimination."""
    mat = [[int(v) % FIELD for v in row] for row in vectors]
    rank = 0
    col = 0
    while mat and col < d:
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % FIELD != 0:
                piv = i
                break
        if piv is None:
            col += 1
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col] % FIELD, -1, FIELD)
        mat[rank] = [(v * inv) % FIELD for v in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] % FIELD != 0:
                factor = mat[i][col] % FIELD
                mat[i] = [
                    (mat[i][j] - factor * mat[rank][j]) % FIELD for j in range(d)
                ]
        rank += 1
        col += 1
    return rank


def analyze(record: dict, root: Path) -> dict:
    d = int(record["d"])
    pts = load_points(record, root)
    M = len(pts)
    x = indicator(pts, d)
    xh = np.fft.fftn(x)
    mag = np.abs(xh)
    b = outside_B0_count(d)
    audit = independence_audit(pts, d, xh)

    b1_total = int((b == 1).sum())
    b1_coords = np.argwhere(b == 1)
    ratios = mag[b == 1] / float(M)
    float_decisions = ratios >= THRESHOLD
    heavy_mask = float_decisions.copy()
    near = np.abs(ratios - THRESHOLD) < NEAR_THRESHOLD_WINDOW
    near_classifications = []
    for i in np.where(near)[0]:
        chi = tuple(int(v) for v in b1_coords[i])
        exact = exact_heavy_b1_decision(pts, chi, M)
        near_classifications.append(
            {
                "chi": list(chi),
                "float_abs_xhat_over_M": float(ratios[i]),
                "float_decision": bool(float_decisions[i]),
                "exact_cyclotomic_decision": bool(exact),
                "agree": bool(exact) == bool(float_decisions[i]),
            }
        )
        heavy_mask[i] = exact
    heavy_ratios = ratios[heavy_mask]
    nonheavy_ratios = ratios[~heavy_mask]

    heavy_coords = b1_coords[heavy_mask]
    vectors = [tuple(int(v) for v in row) for row in heavy_coords]
    rank = f7_rank(vectors, d)

    closest_below = float(nonheavy_ratios.max()) if nonheavy_ratios.size else 0.0
    closest_above = float(heavy_ratios.min()) if heavy_ratios.size else float("nan")
    return {
        "name": record["name"],
        "d": d,
        "M": M,
        "source_file": record["file"],
        "loaded_points": len(pts),
        "unique_points": len(set(pts)),
        "independent": audit["independent"],
        "adjacent_pairs": audit["adjacent_pairs"],
        "autocorrelation_worst_rounding_fraction": audit["autocorrelation_worst_rounding_fraction"],
        "parseval_relative_residual": audit["parseval_relative_residual"],
        "b1_mode_count": b1_total,
        "heavy_b1_count": int(heavy_mask.sum()),
        "heavy_b1_f7_rank": int(rank),
        "rank_over_d": float(rank) / d,
        "max_nonheavy_b1_abs_xhat_over_M": closest_below,
        "min_heavy_b1_abs_xhat_over_M": closest_above,
        "float_threshold_margin_min": float(
            min(THRESHOLD - closest_below, closest_above - THRESHOLD)
        ),
        "near_threshold_b1_count": int(near.sum()),
        "near_threshold_classifications": near_classifications,
        "near_threshold_exact_agree": all(x["agree"] for x in near_classifications),
        "heavy_b1_vectors": [list(v) for v in vectors],
        "heavy_b1_abs_xhat_over_M": [float(v) for v in heavy_ratios],
    }


def main() -> dict:
    root = repo_root()
    records = [analyze(rec, root) for rec in RECORDS]
    per_dim: dict[str, dict] = {}
    values: dict[str, float] = {}
    for d in DIMS:
        rows = [r for r in records if r["d"] == d]
        ratios = [r["rank_over_d"] for r in rows]
        per_dim[str(d)] = {
            "codes": [r["name"] for r in rows],
            "heavy_b1_counts": [r["heavy_b1_count"] for r in rows],
            "heavy_b1_f7_ranks": [r["heavy_b1_f7_rank"] for r in rows],
            "rank_over_d_values": ratios,
            "minimum_rank_over_d": float(min(ratios)),
        }
        values[f"d{d}"] = float(min(ratios))
    checks = {
        "all_independent": all(r["independent"] for r in records),
        "all_adjacent_pairs_zero": all(r["adjacent_pairs"] == 0 for r in records),
        "all_parseval_residuals_below_1e-9": all(
            r["parseval_relative_residual"] < 1e-9 for r in records
        ),
        "all_full_rank": all(r["heavy_b1_f7_rank"] == r["d"] for r in records),
        "all_rank_over_d_equal_1": all(r["rank_over_d"] == 1.0 for r in records),
        "all_near_threshold_classifications_exact_agree": all(
            r["near_threshold_exact_agree"] for r in records
        ),
        "min_float_threshold_margin_above_float64_noise": all(
            r["float_threshold_margin_min"] > 1e-9 for r in records
        ),
    }
    return {
        "candidate_id": CANDIDATE_ID,
        "agent": "p3-w10",
        "pod": "pod3_globald",
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "params": {
            "threshold_abs_xhat_over_M": THRESHOLD,
            "field": FIELD,
            "dims": list(DIMS),
            "B0": "{0, +-1, +-2}^d",
            "outside_B0_coordinates": [3, 4],
            "heavy_definition": "b(chi)=1 and |xhat(chi)|/M >= 0.25, b(chi)=#{j: chi_j in {3,4}}",
            "heavy_classification": "float64 FFT magnitude when more than 2e-3 from threshold; exact cyclotomic integer comparison of 16*|xhat|^2 - M^2 for any b=1 mode within 2e-3 of 0.25",
            "rank_definition": "exact rank over F_7 of the heavy integer frequency vectors by Gaussian elimination",
            "margin_definition": "min over staged record codes at d of rank_{F_7}(heavy b=1 modes)/d",
            "xhat_convention": "unnormalised DFT xhat(chi)=sum_{v in I} exp(-2*pi*i*chi.v/7)",
        },
        "records": records,
        "per_dimension": per_dim,
        "values": values,
        "checks": checks,
        "status": "numerical",
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
