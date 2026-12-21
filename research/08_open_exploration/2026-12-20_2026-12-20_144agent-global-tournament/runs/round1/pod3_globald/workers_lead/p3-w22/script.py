#!/usr/bin/env python3
"""p3-w22 worker ledger: global additive-collision energy on staged records.

Self-contained recomputation on the five canonical staged record codes.
For every record it reports E_add from (i) the full 7^d Fourier sum
(1/7^d) sum_chi |xhat(chi)|^4 and (ii) the integer autocorrelation
sum_s r(s)^2 obtained by inverse FFT and rounding, with the rounding residual
checked.  At d=4 it adds an exact integer pairwise-difference count (no FFT)
and verifies E_exact == E_autocorr and Fourier == exact.

The Species-1 margin is the minimum over records at each d of E_add/M^3.
Finite-level numerical diagnostic only; no Theta(C7) bound is claimed.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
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
PRIOR_ART_QUERIES = [
    '"additive energy"',
    '"additive collision"',
    '"additive energy" AND "record codes"',
    '"additive energy" AND "autocorrelation"',
    '"E_add" AND "Cauchy"',
    '"normalized additive"',
    '"additive energy" AND "C7" AND "d=4"',
]


def find_repo_root() -> Path:
    for parent in Path(__file__).resolve().parents:
        if (parent / "lakefile.toml").is_file() and (parent / "research").is_dir():
            return parent
    raise RuntimeError("cannot locate repository root")


def load_points(record: dict, repo: Path) -> tuple[list[tuple[int, ...]], str]:
    d = int(record["d"])
    if record["kind"] == "txt":
        rel = TXT_REL[d]
        pts: list[tuple[int, ...]] = []
        with open(repo / rel, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad line in {rel}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts, rel
    if record["kind"] == "json3670":
        with open(repo / JSON3670_REL, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON header mismatch")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
        return pts, JSON3670_REL
    raise ValueError(record["kind"])


def analyse(record: dict, repo: Path) -> dict:
    d = int(record["d"])
    pts, rel = load_points(record, repo)
    M = len(pts)
    if M != int(record["M"]) or len(set(pts)) != M:
        raise ValueError(f"{record['name']}: size/uniqueness failure")
    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = (xh.real * xh.real + xh.imag * xh.imag)
    sum_a2 = float(a2.sum())
    sum_a4 = float((a2 * a2).sum())
    E_fourier = sum_a4 / n

    r = np.fft.ifftn(a2).real
    r_int = np.rint(r).astype(np.int64)
    max_resid = float(np.max(np.abs(r - r_int)))
    if max_resid > 1e-5:
        raise ValueError(f"{record['name']}: autocorrelation residual {max_resid}")
    # independence: sum over e in {0,+-1}^d of r(e) must equal M
    cube_sum = 0
    for code in range(3 ** d):
        e = []
        t = code
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        cube_sum += int(r_int[tuple(e)])
    adjacent_pairs = cube_sum - M
    E_autocorr = int(np.sum(r_int * r_int))

    out = {
        "name": record["name"],
        "d": d,
        "M": M,
        "n": n,
        "input_file": rel,
        "input_kind": record["kind"],
        "theta_C7": THETA,
        "M_root": float(M ** (1.0 / d)),
        "M_over_theta_d": float(M / (THETA ** d)),
        "parseval_sum_abs_xhat_sq_over_nM": sum_a2 / (n * M),
        "independent": bool(adjacent_pairs == 0),
        "adjacent_pairs": adjacent_pairs,
        "max_abs_xhat_over_M": float(np.sqrt(np.max(a2)) / M),
        "autocorrelation_rounding_max_residual": max_resid,
        "fourier_sum_abs_xhat4": sum_a4,
        "E_add_fourier": E_fourier,
        "E_add_autocorr_integer": E_autocorr,
        "E_add_fourier_minus_autocorr": E_fourier - E_autocorr,
        "E_add_over_M3": E_fourier / (M ** 3),
        "E_add_over_M3_from_autocorr": E_autocorr / (M ** 3),
        "E_add_over_M4": E_fourier / (M ** 4),
        "baseline_(3/7)^d": (3.0 / 7.0) ** d,
        "ratio_over_baseline": (E_fourier / (M ** 3)) / ((3.0 / 7.0) ** d),
    }
    if d == 4:
        coords = np.array(pts, dtype=np.int64)
        idx = np.zeros((M, M), dtype=np.int64)
        for j in range(d):
            diff = (coords[:, None, j] - coords[None, :, j]) % 7
            idx += diff * (7 ** j)
        counts = np.bincount(idx.ravel(), minlength=n).astype(np.int64)
        E_exact = int(np.sum(counts * counts))
        out.update(
            {
                "d4_exact_pair_count_E_add": E_exact,
                "d4_exact_counts_sum": int(counts.sum()),
                "d4_exact_eq_autocorr": bool(E_exact == E_autocorr),
                "d4_exact_eq_fourier_rounded": bool(E_exact == int(round(E_fourier))),
                "d4_fourier_minus_exact": E_fourier - E_exact,
                "d4_abs_fourier_minus_exact": abs(E_fourier - E_exact),
                "d4_abs_fourier_minus_exact_over_exact": abs(E_fourier - E_exact) / E_exact,
            }
        )
        if E_exact != E_autocorr:
            raise ValueError("d=4 exact E_add != autocorrelation E_add")
    return out


def main() -> None:
    repo = find_repo_root()
    rows = [analyse(rec, repo) for rec in RECORDS]
    values = {}
    selected = {}
    for d in (4, 5, 6, 7):
        rs = [r for r in rows if r["d"] == d]
        best = min(rs, key=lambda r: r["E_add_over_M3"])
        values[f"d{d}"] = best["E_add_over_M3"]
        selected[f"d{d}"] = best["name"]
    baselines = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    d4 = next(r for r in rows if r["d"] == 4)
    result = {
        "agent": "p3-w22",
        "pod": "pod3_globald",
        "candidate_id": "P3-COLLISION",
        "metric_name": "normalized_additive_collision_energy",
        "status": "numerical",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "formula": "E_add(I)/M^3 = (1/7^d) sum_{chi in Z_7^d} |xhat(chi)|^4 / M^3 = #{(a,b,c,d) in I^4 : a+b=c+d}/M^3",
        "values_min_over_staged_records_at_d": values,
        "selected_record_by_d": selected,
        "baselines_(3/7)^d": baselines,
        "excess_over_(3/7)^d": {k: values[k] - baselines[k] for k in values},
        "ratio_over_(3/7)^d": {k: values[k] / baselines[k] for k in values},
        "identity_check_d4": {
            "record": d4["name"],
            "M": d4["M"],
            "n": d4["n"],
            "E_add_exact_pair_count": d4["d4_exact_pair_count_E_add"],
            "E_add_autocorr_integer": d4["E_add_autocorr_integer"],
            "E_add_fourier": d4["E_add_fourier"],
            "exact_eq_autocorr": d4["d4_exact_eq_autocorr"],
            "exact_eq_fourier_rounded": d4["d4_exact_eq_fourier_rounded"],
            "fourier_minus_exact": d4["d4_fourier_minus_exact"],
            "abs_fourier_minus_exact_over_exact": d4["d4_abs_fourier_minus_exact_over_exact"],
            "autocorrelation_rounding_max_residual": d4["autocorrelation_rounding_max_residual"],
        },
        "identity_check_all_records": {
            r["name"]: {
                "fourier_minus_autocorr": r["E_add_fourier_minus_autocorr"],
                "autocorrelation_max_residual": r["autocorrelation_rounding_max_residual"],
                "parseval_ratio": r["parseval_sum_abs_xhat_sq_over_nM"],
            }
            for r in rows
        },
        "per_code": rows,
        "prior_art_queries": PRIOR_ART_QUERIES,
        "prior_art_note": (
            "Queries executed 2026-12-20 against memory/ARCHIVE_INDEX.sqlite "
            "chunks_fts (read-only FTS5). Closest prior work: Bucket 12 "
            "(exp100/exp101 additive energy, Cauchy-Schwarz lower bound), "
            "Bucket 18 (exp111 record-code Fourier diagnostics), and stage36 "
            "records reporting E(C)/M^3 as a diagnostic on other saved codes."
        ),
        "falsifier": (
            "Recompute E_add on the same record; the claim that "
            "E_add(I)/M^3 > (3/7)^d for the stated codes at d=5,6,7 is refuted "
            "if any recomputation gives a value <= (3/7)^d for its record."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
