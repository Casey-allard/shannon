#!/usr/bin/env python3
"""Standalone Species-1 evaluator for candidate P3-L4-ENERGY.

For each d = 4, 5, 6, 7, load the staged record codes at that dimension from
their stored coordinate files, verify directly that each is an independent set
of C7^{\\boxtimes d} (no two distinct points differ by a vector in {0, +-1}^d),
and compute the full-grid non-principal L4 additive-energy ratio

    R(I) = sum_{chi != 0 in Z_7^d} |xhat(chi)|^4 / M^4
         = (sum_{chi in Z_7^d} |xhat(chi)|^4) / M^4 - 1,

where x = 1_I is the indicator of the code and
xhat(chi) = sum_{v in I} exp(-2*pi*i * <chi, v> / 7) is the unnormalised DFT
on the full grid Z_7^d.  The principal term is |xhat(0)|^4 = M^4.

The reported value at dimension d is the MINIMUM of R(I) over the staged
record codes at that dimension:
    d=4: M=108;  d=5: M=367;  d=6: M=1109;  d=7: M=3670 and M=3686.

Higher-is-better finite-level numerical diagnostic only; no Theta(C7) bound.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

METRIC_NAME = "nonprincipal_l4_additive_energy_ratio"

# (name, d, M, kind, path relative to the repository root)
RECORDS = [
    ("M108_d4", 4, 108, "txt",
     "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"),
    ("M367_d5", 5, 367, "txt",
     "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"),
    ("M1109_d6", 6, 1109, "txt",
     "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"),
    ("M3670_d7", 7, 3670, "json",
     "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"),
    ("M3686_d7", 7, 3686, "txt",
     "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"),
]


def find_repo_root(start: Path) -> Path:
    """Walk up from the evaluator location until lakefile.toml is found."""
    cur = start.resolve()
    for candidate in (cur, *cur.parents):
        if (candidate / "lakefile.toml").is_file():
            return candidate
    raise FileNotFoundError("lakefile.toml not found in any ancestor directory")


def load_points(record, root: Path) -> list[tuple[int, ...]]:
    name, d, M, kind, rel = record
    path = root / rel
    if not path.is_file():
        raise FileNotFoundError(f"seed file not found for {name}: {path}")
    if kind == "txt":
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if not toks:
                    continue
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {name}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
    elif kind == "json":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError(f"JSON seed header mismatch for {name}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
        for v in pts:
            if len(v) != d:
                raise ValueError(f"bad vertex length in {name}")
    else:
        raise ValueError(f"unknown seed kind {kind!r}")
    if len(pts) != M:
        raise ValueError(f"{name}: expected M={M} points, got {len(pts)}")
    if len(set(pts)) != M:
        raise ValueError(f"{name}: duplicate points in code")
    return pts


def _offsets(d: int):
    """All differences in {0, 1, 6}^d (equivalently {0, +-1}^d)."""
    offs = [()]
    for _ in range(d):
        offs = [o + (v,) for o in offs for v in (0, 1, 6)]
    return offs


def spectrum_and_independence(pts: list[tuple[int, ...]], d: int, M: int) -> tuple[float, dict]:
    """Return non-principal L4 ratio and an exact independence audit.

    The autocorrelation r(e) = #{(a,b) in I^2 : b - a = e} is recovered from
    |xhat|^2 by an inverse FFT, rounded to integers (requiring residual < 1e-6),
    and summed over e in {0, +-1}^d.  Independence means this sum is exactly M
    (only the e=0 diagonal contributes).
    """
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)  # unnormalised DFT, xhat(chi) = sum_v x(v) e^{-2pi i chi.v/7}
    a2 = xh.real * xh.real + xh.imag * xh.imag  # |xhat|^2
    n = 7 ** d

    # Parseval / principal-value sanity checks.
    parseval = float(np.sum(a2, dtype=np.longdouble) / (n * M))
    if abs(parseval - 1.0) > 1e-9:
        raise ValueError(f"Parseval check failed: {parseval}")
    p0 = complex(xh.flat[0])
    if abs(p0 - M) > 1e-6 * M:
        raise ValueError(f"principal Fourier value is not M: {xh.flat[0]}")

    # Exact independence audit via rounded autocorrelation over {0, +-1}^d.
    r = np.fft.ifftn(a2).real
    adj_sum = 0
    for e in _offsets(d):
        val = float(r[e])
        rv = round(val)
        if abs(val - rv) > 1e-6:
            raise ValueError(f"non-integer autocorrelation {val} at offset {e}")
        adj_sum += int(rv)
    bad = adj_sum - M  # e=0 contributes exactly M
    if bad < 0 or bad % 2 != 0 or bad != 0:
        raise ValueError(
            f"code of size {M} is not independent: adjacent ordered pairs = {bad}"
        )

    # Non-principal L4 ratio: sum_{chi != 0} |xhat(chi)|^4 / M^4.
    a4 = a2 * a2
    total_l4 = float(np.sum(a4.ravel()[1:], dtype=np.longdouble))
    ratio = total_l4 / float(M) ** 4
    audit = {
        "size": M,
        "unique": len(set(pts)),
        "adjacent_pairs": bad // 2,
        "independent": bad == 0,
        "parseval": parseval,
        "principal_abs_xhat": float(np.abs(xh.flat[0])),
    }
    return ratio, audit


def main() -> int:
    here = Path(__file__).resolve().parent
    root = find_repo_root(here)
    per_dim: dict[int, list[float]] = {4: [], 5: [], 6: [], 7: []}
    for record in RECORDS:
        name, d, M, _kind, _rel = record
        pts = load_points(record, root)
        ratio, audit = spectrum_and_independence(pts, d, M)
        if not audit["independent"]:
            raise ValueError(f"{name}: independence audit failed")
        if not (math.isfinite(ratio) and ratio >= 0.0):
            raise ValueError(f"{name}: non-finite ratio {ratio}")
        per_dim[d].append(ratio)
    values = {f"d{d}": min(per_dim[d]) for d in (4, 5, 6, 7)}
    out = {
        "species": "species1",
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
    }
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
