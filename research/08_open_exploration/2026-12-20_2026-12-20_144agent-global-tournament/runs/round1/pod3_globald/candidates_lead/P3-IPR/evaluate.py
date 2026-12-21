#!/usr/bin/env python3
"""P3-IPR standalone Species-1 evaluator: non-principal Fourier IPR per coordinate.

For each staged record code I (independent set of C7^{\\boxtimes d}) define
    xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7),   chi in Z_7^d,
    p(chi)    = |xhat(chi)|^2 / sum_{chi' != 0} |xhat(chi')|^2,   chi != 0,
    IPR(I)    = sum_{chi != 0} p(chi)^2,
    m_d(I)    = IPR(I)^(1/d).
For each d in {4,5,6,7} the reported value is
    M_d = min_{I in staged records at d} m_d(I).

The IPR is also computed exactly as a rational number from the integer
autocorrelation r(e) = #{(a,b) in I^2 : b-a=e}:
    sum_{chi != 0} |xhat(chi)|^2 = 7^d |I| - |I|^2,
    sum_{chi != 0} |xhat(chi)|^4 = 7^d sum_e r(e)^2 - |I|^4,
    IPR = [7^d sum_e r(e)^2 - |I|^4] / [7^d |I| - |I|^2]^2.
r(e) is obtained by inverse FFT of |xhat|^2 and rounded to integers after
checking that the maximum rounding residual is below 1e-4.

This is a finite-level numerical spectral-sparsity diagnostic, not a proof of
an all-d obstruction and not a bound on Theta(C7).  Prints exactly one JSON
object on stdout.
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
    raise RuntimeError("could not locate repository root from evaluate.py")


ROOT = find_repo_root()
TXT_SEEDS = {
    d: ROOT / f"research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d{d}_{m}.txt"
    for d, m in ((4, 108), (5, 367), (6, 1109), (7, 3686))
}
JSON_SEED_3670 = (
    ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)


def load_points(name: str, d: int, m: int, kind: str) -> list[tuple[int, ...]]:
    if kind == "txt":
        path = TXT_SEEDS[d]
        pts = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}")
                    pts.append(tuple(int(t) % 7 for t in toks))
    elif kind == "json3670":
        import json as _json

        with open(JSON_SEED_3670, "r", encoding="utf-8") as fh:
            obj = _json.load(fh)
        if int(obj["d"]) != d or int(obj["size"]) != m or len(obj["vertices"]) != m:
            raise ValueError("M3670 JSON seed header mismatch")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(f"unknown record kind {kind!r}")
    if len(pts) != m or len(set(pts)) != m:
        raise ValueError(f"record {name}: expected {m} distinct points, got {len(set(pts))}")
    return pts


def ipr_exact(pts: list[tuple[int, ...]], d: int) -> dict:
    """Return exact rational IPR and consistency diagnostics for one code."""
    n = 7 ** d
    m = len(pts)
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = np.abs(xh) ** 2
    total = float(a2.sum())
    expected = float(n * m)
    if not abs(total - expected) <= 1e-9 * expected:
        raise ValueError("Parseval failure")
    # integer autocorrelation via inverse FFT of |xhat|^2
    r_float = np.fft.ifftn(a2).real
    r = np.rint(r_float)
    resid = float(np.max(np.abs(r_float - r)))
    if resid >= 1e-4:
        raise ValueError(f"autocorrelation rounding residual too large: {resid}")
    ri = r.astype(np.int64)
    if int(ri[(0,) * d]) != m:
        raise ValueError("autocorrelation at zero is not |I|")
    if int(ri.sum()) != m * m:
        raise ValueError("autocorrelation does not sum to |I|^2")
    # non-principal Fourier energy, exact
    nonprincipal = n * m - m * m
    if nonprincipal <= 0:
        raise ValueError("no non-principal mass")
    sum_r2 = int(sum(int(v) * int(v) for v in ri.reshape(-1)))
    num = n * sum_r2 - m ** 4
    den = nonprincipal ** 2
    if num <= 0 or den <= 0:
        raise ValueError("invalid IPR numerator/denominator")
    ipr = float(num / den)
    # float-Fourier cross-check
    a2_flat = a2.reshape(-1).copy()
    a2_flat[0] = 0.0
    p = a2_flat / float(a2_flat.sum())
    ipr_fft = float(np.dot(p, p))
    if abs(ipr_fft - ipr) > 1e-9 * max(1.0, abs(ipr)):
        raise ValueError("exact and FFT IPR disagree")
    return {
        "ipr": ipr,
        "ipr_exact_num": num,
        "ipr_exact_den": den,
        "root": ipr ** (1.0 / d),
        "parseval_rel_error": abs(total - expected) / expected,
        "autocorr_rounding_residual": resid,
        "autocorr_zero": int(ri[(0,) * d]),
        "autocorr_sum": int(ri.sum()),
        "ipr_fft": ipr_fft,
    }


def main() -> None:
    by_dim: dict[int, list[dict]] = {4: [], 5: [], 6: [], 7: []}
    for name, d, m, kind in RECORDS:
        pts = load_points(name, d, m, kind)
        info = ipr_exact(pts, d)
        by_dim[d].append(
            {
                "name": name,
                "d": d,
                "M": m,
                "ipr": info["ipr"],
                "root": info["root"],
                "parseval_rel_error": info["parseval_rel_error"],
                "autocorr_rounding_residual": info["autocorr_rounding_residual"],
            }
        )
    values = {}
    for d in (4, 5, 6, 7):
        values[f"d{d}"] = min(entry["root"] for entry in by_dim[d])
    out = {
        "candidate_id": "P3-IPR",
        "species": "species1",
        "metric_name": "spectral_ipr_per_coord",
        "direction": "higher_is_better",
        "status": "numerical",
        "values": values,
        "baseline_local_decay": {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)},
        "per_code": [entry for d in (4, 5, 6, 7) for entry in by_dim[d]],
        "note": (
            "Finite-level numerical spectral-sparsity diagnostic on staged record codes; "
            "not an all-d proof and not a Theta(C7) bound."
        ),
    }
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
