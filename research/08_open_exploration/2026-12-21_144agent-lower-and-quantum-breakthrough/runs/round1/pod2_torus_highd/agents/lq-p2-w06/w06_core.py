#!/usr/bin/env python3
"""lq-p2-w06 exact product / block engine for continuous-torus packings d=11..14.

Everything certified here uses only integer and fractions.Fraction arithmetic.
The seed discrete point sets are exact integer coordinates in Z_7^d; the
embedding x -> x/2 into (R/(7/2)Z)^d preserves the packing condition because
for two integer coordinates a,b in {0..6}:

    cyc_{7/2}(a/2, b/2) = (1/2) * min(|a-b|, 7-|a-b|) = cyc_7(a,b)/2.

Hence "some coordinate has cyc_7 >= 2" (discrete zero-conflict) implies
"some coordinate has cyc_{7/2} >= 1" (continuous torus packing).

Direct product theorem (exact):
If P_j is a packing in (R/(7/2)Z)^{d_j} with min cyclic L_inf >= 1 and M_j
points, then the Cartesian concatenation product has M = prod M_j points in
dimension d = sum d_j and min cyclic L_inf >= 1: for two distinct tuples some
factor j differs, giving a coordinate in block j at cyclic distance >= 1.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
POD2_DIR = HERE.parents[1]
TOOLS_DIR = POD2_DIR / "tools"
CAMPAIGN_DIR = HERE.parents[4]

sys.path.insert(0, str(TOOLS_DIR))
import pod2_exact as pe  # noqa: E402  (shared read-only lead-owned tool)

TORUS_PERIOD = Fraction(7, 2)
BASELINE = Fraction("3.2588407547461085")

SEED_SPECS = {
    4: {"file": "seeds/d4_M108.txt", "M": 108, "sha256_prefix": "fe438f33338f2401"},
    5: {"file": "seeds/d5_M367.txt", "M": 367, "sha256_prefix": "d10f43a2b03eb020"},
    6: {"file": "seeds/d6_M1118.txt", "M": 1118, "sha256_prefix": "44dc88356a469f9d"},
    7: {"file": "seeds/d7_M3686.txt", "M": 3686, "sha256_prefix": "a03c223141d149a9"},
    8: {"file": "seeds/d8_M12143.txt", "M": 12143, "sha256_prefix": "79e5decb5fe82755"},
}


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def frac_str(f: Fraction) -> str:
    f = Fraction(f)
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


def seed_path(dim: int) -> Path:
    return CAMPAIGN_DIR / SEED_SPECS[dim]["file"]


def load_seed_points(dim: int):
    """Integer coordinates of a seed independent set in Z_7^dim."""
    pts = pe.load_points_txt(seed_path(dim), d=dim)
    return pts


def verify_seed_discrete(dim: int):
    pts = load_seed_points(dim)
    spec = SEED_SPECS[dim]
    sha = sha256_file(seed_path(dim))
    # exact methods: kdtree always; pair only for n <= 6000; bitset for d <= 8
    methods = ["kdtree"]
    if len(pts) <= 6000:
        methods.append("pair")
    if dim <= 8:
        methods.append("bitset")
    v = pe.verify_discrete(pts, dim, methods=tuple(methods))
    return {
        "dim": dim,
        "path": spec["file"],
        "sha256": sha,
        "sha256_prefix_ok": sha.startswith(spec["sha256_prefix"]),
        "M": len(pts),
        "M_expected": spec["M"],
        "methods": methods,
        "verification": v,
    }


def d2_lattice_M10_points():
    """Explicit 10-point lattice packing in (R/(7/2)Z)^2.

    R = <(1,3)> <= (Z/10)^2, i.e. r_j = (j, 3j mod 10); center = 7 r / (2*10).
    Exact r_min: for all j=1..9, max(cyc_10(j), cyc_10(3j)) >= 3 and
    7*3 = 21 >= 2*10 = 20.
    """
    pts = []
    for j in range(10):
        r = (j, (3 * j) % 10)
        pts.append(tuple(Fraction(7 * x, 2 * 10) for x in r))
    return pts


def d1_lattice_M3_points():
    pts = [tuple([Fraction(7 * r, 2 * 3)]) for r in range(3)]
    return pts


def load_harvested_block(name: str):
    """Load a block witness copied/harvested into work/blocks/<name>.json."""
    p = HERE / "work" / "blocks" / f"{name}.json"
    obj = json.loads(p.read_text())
    pts = [tuple(Fraction(x) for x in row) for row in obj["points"]]
    return {"path": str(p), "sha256": sha256_file(p), "d": int(obj["d"]),
            "M": int(obj["claimed_M"]), "points": pts}


def verify_torus_exact(points, d):
    """Exact verification through the shared tool (Fraction only)."""
    return pe.verify_torus(points, d)


def catmull_dp(best_M_by_dim, max_d):
    """Unbounded integer-dimension knapsack on log product / exact big ints.

    best_M_by_dim: dict dim -> (M, label). Returns best[d] = (M, [dims]).
    Maximises the integer product exactly; ties broken by fewer factors and
    then lexicographically smaller dimension list.
    """
    best = {0: (1, [])}
    for d in range(1, max_d + 1):
        cand = None
        for L in sorted(best_M_by_dim):
            if L > d:
                continue
            prev = best[d - L]
            M = prev[0] * best_M_by_dim[L][0]
            dims = prev[1] + [L]
            key = (M, -len(dims), [-x for x in dims])
            if cand is None or key > cand[0]:
                cand = (key, M, dims)
        best[d] = (cand[1], cand[2])
    return best


def expand_product_points(factor_point_lists, limit=None):
    """Deterministic Cartesian expansion.

    factor_point_lists: list of lists; each element is a tuple of Fraction
    coordinates (torus coordinates already in [0,7/2)) or integer coordinates
    of a discrete seed that must be embedded via x -> x/2.

    Returns list of tuples of strings (exact rational tokens). If limit is
    given and M > limit, raises ValueError (prevents accidental huge output).
    """
    lists = []
    for pts in factor_point_lists:
        lists.append(pts)
    M = 1
    for pts in lists:
        M *= len(pts)
    if limit is not None and M > limit:
        raise ValueError(f"product M={M} exceeds limit {limit}")
    def _token(x):
        if isinstance(x, bool):
            raise TypeError("bool coordinate")
        if isinstance(x, Fraction):
            return frac_str(x)
        if isinstance(x, int):
            # raw discrete Z_7 coordinate -> embed x -> x/2 in the torus
            return frac_str(Fraction(x, 2))
        raise TypeError(f"unsupported coordinate {x!r}")

    out = []
    for combo in itertools.product(*lists):
        row = []
        for val in combo:
            if isinstance(val, (tuple, list)):
                # a factor point (tuple of Fractions for continuous torus
                # points, or list/tuple of integers for discrete seed points)
                for c in val:
                    row.append(_token(c))
            else:
                # a factor given as scalar coordinate list (not expected)
                row.append(_token(val))
        out.append(row)
    return out


def torus_exact_min_sep_integer(points, d):
    """Exact integer arithmetic min cyclic L_inf of Fraction points.

    Returns (ok, min_sep_as_Fraction, first_conflict_pair_or_None).
    Uses LCM scaling and Python/numpy int64 when safe; no float arithmetic.
    """
    n = len(points)
    if n == 0:
        return False, None, None
    D = 1
    for p in points:
        for c in p:
            D = math.lcm(D, c.denominator)
    # period 7/2 = P/D with P = 7D/2 ; scale by 2 so all integers:
    # use coordinates 2*D*x in [0, 7D), cyclic distance >= 2D.
    P = 7 * D
    need = 2 * D
    big = P.bit_length() > 60 or D.bit_length() > 60
    X = [[int(2 * D * c) for c in p] for p in points]
    min_sep = None
    if not big:
        import numpy as np
        A = np.array(X, dtype=np.int64)
        for i in range(n - 1):
            diff = np.abs(A[i + 1:] - A[i])
            cyc = np.minimum(diff, P - diff)
            rowmin = cyc.max(axis=1)
            bad = np.nonzero(rowmin < need)[0]
            if bad.size:
                return False, None, (i, i + 1 + int(bad[0]))
            v = int(rowmin.min())
            if min_sep is None or v < min_sep:
                min_sep = v
    else:
        for i in range(n):
            Xi = X[i]
            for j in range(i + 1, n):
                Xj = X[j]
                best = 0
                for k in range(d):
                    diff = abs(Xi[k] - Xj[k])
                    cd = diff if diff <= P - diff else P - diff
                    if cd > best:
                        best = cd
                if best < need:
                    return False, None, (i, j)
                if min_sep is None or best < min_sep:
                    min_sep = best
    return True, Fraction(min_sep, 2 * D), None


def exact_bound_block(M, d):
    """Exact rational comparison against the certified baseline and threshold."""
    M = int(M)
    d = int(d)
    above = Fraction(M) > BASELINE ** d
    thr = pe.THRESHOLDS.get(d)
    return {
        "M": M,
        "d": d,
        "baseline_pow_d_float": float(BASELINE ** d),
        "threshold": thr,
        "beats_certified_baseline": bool(above),
        "meets_threshold": (M >= thr) if thr is not None else None,
        "threshold_minus_M": (thr - M) if thr is not None else None,
        "threshold_gap_ratio": (float(Fraction(M, thr)) if thr else None),
        "root_float": float(M) ** (1.0 / d),
        "fill_fraction_of_volume": float(Fraction(M) / (Fraction(7, 2) ** d)),
    }
