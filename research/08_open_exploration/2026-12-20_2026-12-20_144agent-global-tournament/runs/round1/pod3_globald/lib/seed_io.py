#!/usr/bin/env python3
"""Pod 3 shared, read-only seed/code loader and exact diagnostics.

All record codes are loaded from their actual stored coordinate files and
verified to be independent sets of C7^{\\boxtimes d} (no two distinct points
differ by a vector in {0, +-1}^d).

Canonical frequency convention (matches exp111 / MASTER_OBSTRUCTION_MAP):
  B_0 = {0, +-1, +-2}^d ; a coordinate is "outside" B_0 iff it is +-3.
  b(chi) = number of coordinates of chi in {+3,-3} (= {3,4} mod 7).
  xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7)  (numpy fftn, unnormalised).
  Non-principal mass fractions are normalised by sum_{chi != 0} |xhat|^2.

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error ...
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

_REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *([os.pardir] * 7)))
TXT_SEEDS = {
    4: os.path.join(_REPO, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"),
    5: os.path.join(_REPO, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"),
    6: os.path.join(_REPO, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"),
    7: os.path.join(_REPO, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"),
}
JSON_SEED_3670 = os.path.join(
    _REPO, "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)

# Canonical record-code table used by every Pod-3 evaluator.
RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt"},
]


def load_points(record: dict) -> list[tuple[int, ...]]:
    d = int(record["d"])
    kind = record["kind"]
    if kind == "txt":
        path = TXT_SEEDS[d]
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if kind == "json3670":
        with open(JSON_SEED_3670, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown record kind {kind!r}")


def independence_audit(pts: list[tuple[int, ...]], d: int) -> dict:
    """Exact count of unordered adjacent pairs inside the code.

    Uses the exact integer autocorrelation r(e) = #{(a,b) in I^2 : b-a=e}
    obtained from the unnormalised DFT (|xhat|^2 / 7^d, inverse transformed),
    then sums r(e) over e in {0,1,6}^d.  For independent sets this sum is
    exactly M (only e=0).  The floating transform is rounded and the
    Parseval/rounding residual is checked to be < 1e-6.
    """
    s = set(pts)
    if len(s) != len(pts):
        raise ValueError("duplicate points in code")
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    bad = 0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            v = (0, 1, 6)[t % 3]
            t //= 3
            e.append(v)
        val = float(r[tuple(e)])
        if abs(val - round(val)) > 1e-6:
            raise ValueError(f"non-integer autocorrelation {val} at {tuple(e)}")
        bad += int(round(val))
    bad -= len(pts)  # remove e=0 diagonal
    if bad < 0 or bad % 2:
        raise ValueError("adjacent pair count invalid")
    return {"size": len(pts), "unique": len(s), "adjacent_pairs": bad // 2,
            "independent": bad == 0}


def indicator(pts: list[tuple[int, ...]], d: int) -> np.ndarray:
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    return x


def fourier(x: np.ndarray) -> np.ndarray:
    """Unnormalised DFT xhat(chi) = sum_v x(v) exp(-2*pi*i chi.v/7)."""
    return np.fft.fftn(x)


def coordinate_grids(d: int):
    """Return (outside_count, pm1_count, in_B0_mask) arrays over Z_7^d."""
    g = np.indices((7,) * d)
    out = np.zeros((7,) * d, dtype=np.int16)
    pm1 = np.zeros((7,) * d, dtype=np.int16)
    for j in range(d):
        isout = (g[j] == 3) | (g[j] == 4)
        out += isout.astype(np.int16)
        pm1 += ((g[j] == 1) | (g[j] == 6)).astype(np.int16)
    return out, pm1, out == 0


def canonical_stats(record: dict) -> dict:
    d = int(record["d"])
    pts = load_points(record)
    audit = independence_audit(pts, d)
    x = indicator(pts, d)
    M = len(pts)
    n = 7 ** d
    xh = fourier(x)
    a = np.abs(xh)
    a2 = a * a
    tot2 = float(a2.sum())
    principal2 = float(a2[(0,) * d])
    np2 = tot2 - principal2
    out, pm1, inB0 = coordinate_grids(d)
    zero = np.zeros((7,) * d, dtype=bool)
    zero[(0,) * d] = True

    # heavy b=1 modes: exactly one coordinate outside B_0
    b = out
    mass_b1 = float(a2[b == 1].sum())
    mass_b0_nonprin = float(a2[inB0 & ~zero].sum())
    max_nonprin = float(a[~zero].max())
    # rank over F_7 of the set of "heavy" b=1 modes with |xhat|/M >= 0.25
    heavy = np.argwhere((b == 1) & (a / M >= 0.25))
    rank = _f7_rank([tuple(int(c) for c in row) for row in heavy], d)
    stats = {
        "name": record["name"], "d": d, "M": M, "n": n,
        "independent": audit["independent"], "adjacent_pairs": audit["adjacent_pairs"],
        "M_root": float(M ** (1.0 / d)),
        "M_over_theta_d": float(M / (THETA ** d)),
        "parseval_check": float(tot2 / (n * M)),  # must be 1
        "principal_mass_fraction": float(principal2 / tot2),
        "nonprincipal_mass_fraction": float(np2 / tot2),
        "max_nonprincipal_abs_xhat_over_M": float(max_nonprin / M),
        "b1_mass_fraction_total": float(mass_b1 / tot2),
        "b1_mass_fraction_nonprincipal": float(mass_b1 / np2),
        "b0_nonprincipal_mass_fraction": float(mass_b0_nonprin / tot2),
        "l4_energy_over_M4": float((a2 * a2).sum() / (M ** 4)),  # = E_add / M^4
        "additive_energy_random_ratio": float((a2 * a2).sum() / (M ** 4)),
        "heavy_b1_count": int(len(heavy)),
        "heavy_b1_default_threshold": 0.25,
        "heavy_b1_f7_rank": int(rank),
        "max_nonprincipal_freq": None,
    }
    idx = np.unravel_index(int(np.argmax(np.where(zero, -1.0, a))), a.shape)
    stats["max_nonprincipal_freq"] = [int(q) for q in idx]
    return stats


def _f7_rank(rows: list[tuple[int, ...]], d: int) -> int:
    """Rank over F_7 of a list of length-d integer vectors."""
    mat = [list(r) for r in rows]
    rank = 0
    col = 0
    while mat and col < d:
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            col += 1
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(int(mat[rank][col]) % 7, -1, 7)
        mat[rank] = [(v * inv) % 7 for v in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] % 7 != 0:
                f = int(mat[i][col]) % 7
                mat[i] = [(mat[i][j] - f * mat[rank][j]) % 7 for j in range(d)]
        rank += 1
        col += 1
    return rank


def all_canonical_stats() -> list[dict]:
    return [canonical_stats(r) for r in RECORDS]


if __name__ == "__main__":
    print(json.dumps(all_canonical_stats(), indent=2))
