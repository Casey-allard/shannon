#!/usr/bin/env python3
"""Standalone Species-1 evaluator for candidate P3-BOHR-RANK.

For each d in {4,5,6,7}, compute over every staged record code at that d:
    m(code) = rank_{F_7}( H(code) ) / d
where H(code) is the set of b=1 frequency vectors chi in Z_7^d satisfying
    b(chi) = #{j : chi_j in {3,4}} = 1        (one coordinate outside B_0)
    |xhat(chi)| / M >= 0.25                   (threshold fixed a priori)
with xhat the unnormalised DFT of the 0/1 indicator of the code.
The reported value at d is the minimum of m(code) over staged codes at d.

The rank is exact over F_7 via Gaussian elimination on the integer frequency
vectors.  This is a finite-level numerical diagnostic of the stored record
codes, not a Theta(C_7) bound and not an all-d proof.

Heavy-mode membership is decided from the float64 FFT magnitude when it is
more than NEAR_THRESHOLD_WINDOW away from 0.25, and otherwise by an exact
cyclotomic integer comparison of |xhat(chi)|^2 against M^2/16 in the totally
real cubic field Q(2*cos(2*pi/7)).  Thus no b=1 mode in the staged codes is
within float64 noise of the threshold.
"""
from __future__ import annotations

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
    """Locate the repository root by walking up to lakefile.toml + research/."""
    for parent in Path(__file__).resolve().parents:
        if (parent / "lakefile.toml").is_file() and (parent / "research").is_dir():
            return parent
    raise RuntimeError("repository root (lakefile.toml + research/) not found above evaluator")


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
    """b(chi) = number of coordinates of chi in {3,4} (outside B_0)."""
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
    """Decide exactly whether |xhat(chi)|/M >= 1/4.

    With n_k = #{v in I : chi.v = k mod 7} and c_m = sum_k n_{k+m} n_k,
    |xhat(chi)|^2 = sum_m c_m zeta^m lies in Q(u1), u1 = 2*cos(2*pi/7),
    the root of x^3 + x^2 - 2x - 1 in (1,2).  We reduce the cyclotomic
    integer to A + B*u1 + C*u1^2 and bound its sign with exact integer
    evaluations at rational endpoints of a certified isolating interval.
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
    # |xhat|^2 = d0 + d1*u1 + d2*u2 + d3*u3 with u1+u2+u3 = -1 and u2 = u1^2-2.
    A = d0 - 2 * d2 + d3
    B = d1 - d3
    C = d2 - d3
    # Certified rational enclosure [lo/S, hi/S] of u1: p(lo/S) < 0 < p(hi/S),
    # and p'(x) = 3x^2 + 2x - 2 > 0 on (1,2), so the root in (1,2) is unique.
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

    # 16*Q(u1) - M^2 has the sign of 16*q_num(x) - M^2*scale^2.
    target = M * M * scale * scale
    n_lo = 16 * q_num(lo) - target
    n_hi = 16 * q_num(hi) - target
    if n_lo > 0 and n_hi > 0:
        return True
    if n_lo < 0 and n_hi < 0:
        return False
    raise RuntimeError(f"exact threshold comparison ambiguous at chi={chi}")


def heavy_b1_vectors(pts: list[tuple[int, ...]], d: int) -> list[tuple[int, ...]]:
    """Return integer frequency vectors chi with b(chi)=1 and |xhat|/M >= THRESHOLD."""
    x = indicator(pts, d)
    xh = np.fft.fftn(x)
    mag = np.abs(xh)
    M = len(pts)
    b = outside_B0_count(d)
    b1_rows = np.argwhere(b == 1)
    ratios = mag[b == 1] / float(M)
    decisions = ratios >= THRESHOLD
    near = np.abs(ratios - THRESHOLD) < NEAR_THRESHOLD_WINDOW
    for i in np.where(near)[0]:
        chi = tuple(int(v) for v in b1_rows[i])
        decisions[i] = exact_heavy_b1_decision(pts, chi, M)
    return [
        tuple(int(v) for v in b1_rows[i])
        for i in range(len(b1_rows))
        if decisions[i]
    ]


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


def evaluate() -> dict:
    root = repo_root()
    per_dim: dict[int, list[float]] = {d: [] for d in DIMS}
    for rec in RECORDS:
        d = int(rec["d"])
        pts = load_points(rec, root)
        vectors = heavy_b1_vectors(pts, d)
        rank = f7_rank(vectors, d)
        per_dim[d].append(float(rank) / d)
    values = {f"d{d}": float(min(per_dim[d])) for d in DIMS}
    return {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
    }


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2))
