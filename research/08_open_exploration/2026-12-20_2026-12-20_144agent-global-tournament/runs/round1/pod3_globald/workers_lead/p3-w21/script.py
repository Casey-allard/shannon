#!/usr/bin/env python3
"""p3-w21 detailed diagnostic: per-code non-principal Fourier IPR and roots.

Computes, for every staged record code (d=4 M=108; d=5 M=367; d=6 M=1109;
d=7 M=3670 and M=3686):
  * non-principal spectral inverse participation ratio
        IPR = sum_{chi != 0} p(chi)^2,
        p(chi) = |xhat(chi)|^2 / sum_{chi' != 0} |xhat(chi')|^2,
  * per-coordinate geometric root  m_d = IPR^(1/d),
  * the local-conditioning baseline (3/7)^d and ratio m_d / (3/7)^d,
  * an exact rational representation of IPR from the integer autocorrelation
    r(e) = #{(a,b) in I^2 : b-a=e}:
        IPR = [7^d sum_e r(e)^2 - |I|^4] / [7^d |I| - |I|^2]^2,
    with the strict comparison m_d > (3/7)^d checked as an exact integer
    inequality IPR_num * 7^(d^2) > IPR_den * 3^(d^2).

Finite-level numerical diagnostic only; not a Theta(C7) bound.  Prints one
JSON object on stdout.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

RECORDS = (
    ("M108_d4", 4, 108, "txt"),
    ("M367_d5", 5, 367, "txt"),
    ("M1109_d6", 6, 1109, "txt"),
    ("M3670_d7", 7, 3670, "json3670"),
    ("M3686_d7", 7, 3686, "txt"),
)


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for anc in (here, *here.parents):
        probe = anc / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
        if probe.is_file():
            return anc
    raise RuntimeError("could not locate repository root")


ROOT = find_repo_root()
TXT_SEEDS = {
    d: ROOT / f"research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d{d}_{m}.txt"
    for d, m in ((4, 108), (5, 367), (6, 1109), (7, 3686))
}
JSON_SEED_3670 = (
    ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)


def load_points(name: str, d: int, m: int, kind: str):
    if kind == "txt":
        path = TXT_SEEDS[d]
        pts = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad line in {path}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        rel = str(path.relative_to(ROOT))
    elif kind == "json3670":
        with open(JSON_SEED_3670, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or int(obj["size"]) != m or len(obj["vertices"]) != m:
            raise ValueError("M3670 JSON header mismatch")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
        rel = str(JSON_SEED_3670.relative_to(ROOT))
    else:
        raise ValueError(f"unknown kind {kind!r}")
    if len(pts) != m or len(set(pts)) != m:
        raise ValueError(f"{name}: unexpected duplicate/missing points")
    return pts, rel


def analyze(record):
    name, d, m, kind = record
    n = 7 ** d
    pts, rel = load_points(name, d, m, kind)
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = np.abs(xh) ** 2
    total = float(a2.sum())
    expected = float(n * m)
    parseval_rel = abs(total - expected) / expected
    if parseval_rel > 1e-9:
        raise ValueError("Parseval check failed")

    # Integer autocorrelation r(e) by inverse FFT of |xhat|^2.
    r_float = np.fft.ifftn(a2).real
    r = np.rint(r_float)
    resid = float(np.max(np.abs(r_float - r)))
    if resid >= 1e-4:
        raise ValueError(f"rounding residual too large: {resid}")
    ri = r.astype(np.int64)
    if int(ri[(0,) * d]) != m or int(ri.sum()) != m * m:
        raise ValueError("autocorrelation invariants failed")
    # Independence audit: all adjacent autocorrelations except e=0 vanish.
    adj = 0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        adj += int(ri[tuple(e)])
    adj -= m
    if adj != 0:
        raise ValueError(f"{name}: code is not independent (adjacent pairs {adj // 2})")

    nonprincipal = n * m - m * m
    sum_r2 = sum(int(v) * int(v) for v in ri.reshape(-1))
    num = n * sum_r2 - m ** 4
    den = nonprincipal ** 2
    ipr_exact = num / den  # correctly rounded Python float of the rational
    # Independent float-Fourier IPR.
    a2_flat = a2.reshape(-1).copy()
    a2_flat[0] = 0.0
    prob = a2_flat / float(a2_flat.sum())
    ipr_fft = float(np.dot(prob, prob))
    rel_err = abs(ipr_fft - ipr_exact) / ipr_exact
    if rel_err > 1e-9:
        raise ValueError("exact and FFT IPR disagree")

    baseline = (3.0 / 7.0) ** d
    root = ipr_exact ** (1.0 / d)
    # exact strict comparison root > (3/7)^d  <=>  num/den > (3/7)^(d^2)
    exact_above = num * (7 ** (d * d)) > den * (3 ** (d * d))
    if exact_above != (root > baseline):
        raise ValueError("exact baseline comparison inconsistent with float root")
    return {
        "name": name,
        "d": d,
        "M": m,
        "n": n,
        "source_path": rel,
        "coordinates_mod": 7,
        "independent": True,
        "adjacent_pairs": adj // 2,
        "ipr": ipr_exact,
        "ipr_float_fourier": ipr_fft,
        "ipr_float_rel_diff": rel_err,
        "ipr_exact_num": str(num),
        "ipr_exact_den": str(den),
        "root": root,
        "baseline_local_decay": baseline,
        "root_over_baseline": root / baseline,
        "strictly_above_baseline": bool(exact_above),
        "strict_baseline_exact_integer_inequality": bool(exact_above),
        "parseval_rel_error": parseval_rel,
        "autocorr_rounding_residual": resid,
        "autocorr_zero": int(ri[(0,) * d]),
        "autocorr_sum": int(ri.sum()),
    }


def main():
    records = [analyze(rec) for rec in RECORDS]
    by_dim = []
    for d in (4, 5, 6, 7):
        entries = [r for r in records if r["d"] == d]
        winner = min(entries, key=lambda r: r["root"])
        baseline = (3.0 / 7.0) ** d
        # Exact comparison for the minimum record: inherit its integer check.
        exact_above = bool(winner["strict_baseline_exact_integer_inequality"])
        by_dim.append(
            {
                "d": d,
                "record_names": [r["name"] for r in entries],
                "min_root": winner["root"],
                "argmin": winner["name"],
                "min_ipr": winner["ipr"],
                "baseline_(3/7)^d": baseline,
                "min_root_over_baseline": winner["root"] / baseline,
                "strictly_above_baseline": exact_above,
            }
        )
    gate_margins = {f"d{row['d']}": row["min_root"] for row in by_dim}
    out = {
        "agent": "p3-w21",
        "pod": "pod3_globald",
        "assignment": "Species-1 spectral IPR per-coordinate margin on staged record codes",
        "metric_name": "spectral_ipr_per_coord",
        "direction": "higher_is_better",
        "status": "numerical",
        "definitions": {
            "xhat": "unnormalised DFT xhat(chi) = sum_{v in I} exp(-2*pi*i*chi.v/7) on Z_7^d",
            "p": "p(chi) = |xhat(chi)|^2 / sum_{chi' != 0} |xhat(chi')|^2 for chi != 0",
            "IPR": "sum_{chi != 0} p(chi)^2, dimensionless, global over all 7^d frequency modes",
            "margin": "m_d = IPR^(1/d); candidate M_d = minimum m_d over staged record codes at d",
        },
        "records": records,
        "by_dimension": by_dim,
        "gate_margins": gate_margins,
        "prior_art_queries": [
            "inverse participation ratio spectral",
            "IPR Fourier record codes",
            "participation ratio independent set Fourier",
            "spectral sparsity C7 record codes",
            "inverse participation ratio",
            "IPR spectral",
            "participation ratio Fourier",
            "spectral sparsity Fourier",
            "inverse participation",
            "Fourier support sparsity record",
        ],
        "prior_art_note": (
            "Ran read-only SQLite FTS5 MATCH queries on memory/ARCHIVE_INDEX.sqlite "
            "(same index as scripts/archive_search.py, which hardcodes /home/callard/shannon "
            "and could not run here). Prior IPR uses exist in Stage 22 cycle2 wedge_d, "
            "charter_p1 anatomy_c7_ladder, cycle33 option1_markov_hypercontractivity, "
            "Stage 41 M2 spectral primal, and Stage 29 BEAT2; none computes this "
            "non-principal IPR per-coordinate margin on the staged d=4..7 record codes."
        ),
        "caveat": (
            "Finite-level numerical diagnostic only. Values are computed from stored "
            "seed coordinates; they establish no all-d obstruction and no Theta(C7) bound."
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
