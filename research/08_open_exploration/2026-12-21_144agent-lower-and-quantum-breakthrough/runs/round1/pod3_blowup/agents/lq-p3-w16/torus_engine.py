#!/usr/bin/env python3
"""Continuous-torus lattice/box-packing engine (lq-p3-w16).

Torus: (R / (7/2) Z)^d, pairwise cyclic L_infinity distance >= 1.

Primary lattice family (denominator 2):
  L' subset Z^d is a full-rank lattice with 7 Z^d subset L' and no nonzero
  v in L' has all coordinates in {0, +-1} (mod 7).  Then the finite group
  L' / 7Z^d has size M = [L' : 7Z^d] = 7^d / det(L'), and the centers
        { v/2  mod 7/2 : v in L' }
  form a packing: for distinct v,w the difference delta=v-w in L' has some
  coordinate delta_i not in {0,+-1} mod 7, so in that coordinate the cyclic
  distance of delta_i/2 on the torus of circumference 7/2 is at least 1.

Equivalently, writing C = L'/7Z^d <= F_7^d, C is an F_7-linear code with
  C intersect {0,+-1}^d = {0}      ("forbidden box" code).
With H an r x d parity-check matrix of C (columns h_1,...,h_d in F_7^r):
  C = ker H and the condition is equivalent to the columns being dissociated:
  all 2^d subset sums of the columns are pairwise distinct (a nonzero signed
  relation among columns is exactly a nonzero x in {0,+-1}^d with Hx=0).
Then k = d - rank(H), M = 7^k, and the lattice L' = {v in Z^d : H v = 0 mod 7}
is recovered with a full-rank HNF basis.

Discrete lift: floor(2 x_i) recovers the codeword v in Z_7^d; the discrete
point set C is an independent set in C_7^{boxtimes d} (cyclic L_inf >= 2).

Everything in this file is exact: integers and fractions.Fraction only.
Numpy is used (if present) only as an exact-int64 accelerator for the
pairwise torus check; no float arithmetic enters any certificate.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED_DIR = CAMPAIGN / "seeds"

AGENT = "lq-p3-w16"
POD = "pod3_blowup"

BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10**16
BASELINE_STR = "32588407547461085/10000000000000000"
HALF = Fraction(7, 2)
ONE = Fraction(1)
F7 = 7

# ---------------------------------------------------------------------------
# Dissociated column sets found by search_dissociated.py (deterministic
# randomized greedy search with documented seeds; re-verified exactly here).
# Each entry maps dimension d -> (r, columns), columns are h_i in F_7^r and
# H = [h_1 ... h_d] is the r x d parity check matrix.
# ---------------------------------------------------------------------------
FOUND_COLUMNS = {
    4: (2, [(0, 2), (1, 2), (2, 3), (5, 5)]),
    5: (2, [(0, 2), (1, 2), (2, 3), (5, 5), (2, 6)]),
    6: (3, [(6, 6, 1), (1, 0, 0), (1, 0, 3), (5, 2, 3), (0, 4, 4), (5, 1, 2)]),
    7: (3, [(6, 6, 1), (1, 0, 0), (1, 0, 3), (5, 2, 3), (0, 4, 4), (5, 1, 2),
            (1, 4, 3)]),
    8: (4, [(4, 2, 4, 3), (1, 6, 6, 6), (2, 3, 6, 3), (2, 6, 4, 0),
            (6, 0, 3, 6), (6, 5, 0, 2), (2, 3, 2, 0), (6, 2, 6, 0)]),
    9: (4, [(4, 2, 4, 3), (1, 6, 6, 6), (2, 3, 6, 3), (2, 6, 4, 0),
            (6, 0, 3, 6), (6, 5, 0, 2), (2, 3, 2, 0), (6, 2, 6, 0),
            (1, 2, 1, 3)]),
    10: (4, [(3, 4, 4, 6), (1, 3, 4, 2), (3, 0, 6, 5), (3, 0, 5, 0),
             (2, 0, 1, 6), (6, 1, 6, 0), (3, 6, 3, 1), (1, 5, 3, 3),
             (4, 5, 0, 6), (2, 5, 5, 0)]),
}


# ---------------------------------------------------------------------------
# Exact baseline arithmetic
# ---------------------------------------------------------------------------
def beats_baseline(M: int, d: int) -> bool:
    """Exact integer test M * 10^(16d) > 32588407547461085^d."""
    return M * (BASELINE_DEN ** d) > (BASELINE_NUM ** d)


def minimal_M_to_beat(d: int) -> int:
    """Least integer M with M > baseline^d (exact ints)."""
    return (BASELINE_NUM ** d) // (BASELINE_DEN ** d) + 1


def root_float(M: int, d: int):
    """Display-only float root; never used in a verdict."""
    return f"{math.exp(math.log(M) / d):.15g}"


def bound_certificate(M: int, d: int) -> dict:
    return {
        "M": M,
        "d": d,
        "exact_inequality": f"{M} * 10^(16*{d}) > 32588407547461085^{d}",
        "beats_baseline": bool(beats_baseline(M, d)),
        "minimal_M_to_beat": minimal_M_to_beat(d),
        "root_float_display_only": root_float(M, d),
    }


def frac_str(x: Fraction) -> str:
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# F_7 linear algebra
# ---------------------------------------------------------------------------
def rref(mat, p=F7):
    """RREF of a matrix (list of lists) over F_p; returns (R, pivot_cols)."""
    A = [[x % p for x in row] for row in mat]
    m = len(A)
    n = len(A[0]) if m else 0
    piv = []
    r = 0
    for c in range(n):
        pivrow = None
        for i in range(r, m):
            if A[i][c] % p:
                pivrow = i
                break
        if pivrow is None:
            continue
        A[r], A[pivrow] = A[pivrow], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p:
                f = A[i][c]
                A[i] = [(a - f * b) % p for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    return A, piv


def matrix_rank(mat, p=F7):
    if not mat:
        return 0
    return len(rref(mat, p)[1])


def kernel_basis_from_rref(R, pivots, d, p=F7):
    """Basis of ker(R) over F_p, R already RREF with given pivot columns."""
    free = [j for j in range(d) if j not in pivots]
    basis = []
    for j in free:
        v = [0] * d
        v[j] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-R[i][j]) % p
        basis.append(v)
    return basis


def enumerate_kernel(H, r, d, p=F7):
    """All x in F_p^d with H x = 0; returns list of integer tuples."""
    R, pivots = rref(H, p)
    rank = len(pivots)
    free = [j for j in range(d) if j not in pivots]
    if len(free) + rank != d:
        raise RuntimeError("bad RREF")
    # For each free assignment solve pivot coordinates: x_pc = -sum R[i][j] x_j.
    out = []
    for vals in itertools.product(range(p), repeat=len(free)):
        x = [0] * d
        for j, v in zip(free, vals):
            x[j] = v
        for i, pc in enumerate(pivots):
            s = 0
            for j, v in zip(free, vals):
                s += R[i][j] * v
            x[pc] = (-s) % p
        out.append(tuple(x))
    return out, rank, free, pivots, R


def dissociated_subset_sums(cols, r):
    """Return dict with uniqueness/flags for all 2^d subset sums of cols."""
    d = len(cols)
    sums = {}
    seen = set()
    collisions = []
    for mask in range(1 << d):
        v = [0] * r
        for i in range(d):
            if (mask >> i) & 1:
                c = cols[i]
                for t in range(r):
                    v[t] += c[t]
        tup = tuple(x % F7 for x in v)
        if tup in seen:
            collisions.append((mask, sums[tup]))
        else:
            seen.add(tup)
            sums[tup] = mask
    return {
        "num_subsets": 1 << d,
        "num_distinct_sums": len(seen),
        "all_distinct": len(seen) == (1 << d) and not collisions,
        "collisions": collisions[:5],
    }


def all_nonzero_codewords_avoid_box(code, d):
    """Exact check: no nonzero codeword has all coordinates in {0,1,6}."""
    bad = []
    for x in code:
        if any(x):
            if all(v in (0, 1, 6) for v in x):
                bad.append(x)
                break
    return {"num_codewords": len(code), "all_nonzero_avoid_box": not bad,
            "first_bad": list(bad[0]) if bad else None}


# ---------------------------------------------------------------------------
# Integer HNF of L' = {v in Z^d : H v = 0 mod 7}
# ---------------------------------------------------------------------------
def row_hnf(A):
    """Row Hermite-style normal form over Z (unimodular row operations).

    Returns an upper-echelon integer matrix with the same row lattice as A.
    Reduction is done only below the current pivot while it is being settled,
    then rows above are reduced modulo the pivot; this terminates because each
    pass strictly decreases the chosen pivot magnitude.
    """
    A = [list(map(int, row)) for row in A]
    m = len(A)
    n = len(A[0])
    r = 0
    for c in range(n):
        if r >= m:
            break
        while True:
            nz = [i for i in range(r, m) if A[i][c] != 0]
            if not nz:
                break
            p = min(nz, key=lambda i: abs(A[i][c]))
            A[r], A[p] = A[p], A[r]
            if A[r][c] < 0:
                A[r] = [-x for x in A[r]]
            for i in range(r + 1, m):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    if q:
                        A[i] = [a - q * b for a, b in zip(A[i], A[r])]
            if all(A[i][c] == 0 for i in range(r + 1, m)):
                break
        if r < m and A[r][c] != 0:
            for i in range(r):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    if q:
                        A[i] = [a - q * b for a, b in zip(A[i], A[r])]
            r += 1
    return A


def lattice_basis_from_H(H, r, d):
    """Full-rank basis of L' = {v in Z^d : H v == 0 mod 7}, plus HNF.

    From RREF of H, free coordinates j: basis vector b_j with b_j[j]=1 and
    b_j[pivot_i] = (-R[i][j]) mod 7; plus rows 7 e_{pivot_i}.  This is a
    full-rank integer basis of determinant 7^r = index [Z^d : L'].
    """
    R, pivots = rref(H)
    rank = len(pivots)
    if rank != r:
        raise RuntimeError(f"H rank {rank} != r {r}")
    free = [j for j in range(d) if j not in pivots]
    basis = []
    for j in free:
        v = [0] * d
        v[j] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-R[i][j]) % F7
        basis.append(v)
    for pc in pivots:
        v = [0] * d
        v[pc] = F7
        basis.append(v)
    assert len(basis) == d
    HNF = row_hnf(basis)
    return basis, HNF


def det_int(M):
    """Exact integer determinant via fraction-free Bareiss."""
    A = [[int(x) for x in row] for row in M]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
        for i in range(k + 1, n):
            A[i][k] = 0
    return sign * A[n - 1][n - 1]


# ---------------------------------------------------------------------------
# Exact torus / discrete verification
# ---------------------------------------------------------------------------
def parse_torus_points(rows, d):
    return [tuple(Fraction(s) for s in row) for row in rows]


def torus_pairwise_fraction(points, d):
    """Exact Fraction pairwise cyclic L_inf check (pure Python)."""
    M = len(points)
    for i in range(M - 1):
        a = points[i]
        for j in range(i + 1, M):
            b = points[j]
            ok = False
            for k in range(d):
                dx = abs(a[k] - b[k])
                cyc = dx if dx <= HALF - dx else HALF - dx
                if cyc >= ONE:
                    ok = True
                    break
            if not ok:
                return {"conflict": True, "pair": [i, j]}
    return {"conflict": False, "pairs_checked": M * (M - 1) // 2}


def torus_pairwise_integer(points, d, max_M=20000):
    """Exact integer LCM-scaled pairwise check with numpy int64 (or Python).

    For D = lcm(2, coordinate denominators) even, P = 7D/2.  Each coordinate
    x=a/D with 0<=a<P.  Cyclic distance >=1 iff |a-b|>=D for some coordinate
    (after min(|a-b|, P-|a-b|) >= D).  Exact integers only.
    """
    M = len(points)
    if M > max_M:
        return {"skipped": True, "reason": f"M={M} > max_M={max_M}"}
    D = 2
    for pt in points:
        for x in pt:
            D = math.lcm(D, x.denominator)
    P = 7 * D // 2
    A = [[int(x * D) for x in pt] for pt in points]
    try:
        import numpy as np
        arr = np.array(A, dtype=np.int64)
        for i in range(M - 1):
            diff = arr[i + 1:] - arr[i]
            np.abs(diff, out=diff)
            alt = P - diff
            np.minimum(diff, alt, out=diff)
            bad = np.all(diff < D, axis=1)
            if bool(bad.any()):
                j = i + 1 + int(np.argmax(bad))
                return {"conflict": True, "pair": [i, j], "D": D, "P": P}
        return {"conflict": False, "pairs_checked": M * (M - 1) // 2,
                "D": D, "P": P, "accelerator": "numpy_int64_exact"}
    except ImportError:
        for i in range(M - 1):
            a = A[i]
            for j in range(i + 1, M):
                b = A[j]
                ok = False
                for k in range(d):
                    dx = abs(a[k] - b[k])
                    if min(dx, P - dx) >= D:
                        ok = True
                        break
                if not ok:
                    return {"conflict": True, "pair": [i, j], "D": D, "P": P}
        return {"conflict": False, "pairs_checked": M * (M - 1) // 2,
                "D": D, "P": P, "accelerator": "python_int"}


def torus_fraction_sample(points, d, n_i=17, n_j=11):
    """Deterministic sample of pairs checked with exact Fractions."""
    M = len(points)
    checked = 0
    for i in range(0, max(1, M - 1), max(1, M // n_i)):
        for j in range(i + 1, M, max(1, M // n_j)):
            a = points[i]
            b = points[j]
            ok = False
            for k in range(d):
                dx = abs(a[k] - b[k])
                cyc = dx if dx <= HALF - dx else HALF - dx
                if cyc >= ONE:
                    ok = True
                    break
            checked += 1
            if not ok:
                return {"conflict": True, "pair": [i, j], "checked": checked}
    return {"conflict": False, "checked": checked}


def discrete_pairwise_bigint(points, d):
    """Method A (shared-verifier style): big-int coordinate value bitsets."""
    M = len(points)
    if M <= 1:
        return {"conflict": False}
    nbytes = (M + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, pt in enumerate(points):
        bi = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][pt[i]][bi] |= bit
    masks = [[int.from_bytes(row[v], "little") for v in range(7)] for row in bufs]
    for j, pt in enumerate(points):
        cand = None
        for i in range(d):
            v = pt[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            return {"conflict": True, "pair": [j, k]}
    return {"conflict": False}


def discrete_pairwise_direct(points, d, max_M=30000):
    """Method B: independent direct cyclic-coordinate Chebyshev loop (numpy
    exact int64 if available, else pure Python)."""
    M = len(points)
    if M <= 1:
        return {"conflict": False}
    if M > max_M:
        return {"skipped": True, "reason": f"M={M} > max_M={max_M}"}
    try:
        import numpy as np
        arr = np.array(points, dtype=np.int64)
        for i in range(M - 1):
            diff = arr[i + 1:] - arr[i]
            np.abs(diff, out=diff)
            alt = 7 - diff
            np.minimum(diff, alt, out=diff)
            bad = np.all(diff <= 1, axis=1)
            if bool(bad.any()):
                j = i + 1 + int(np.argmax(bad))
                return {"conflict": True, "pair": [i, j], "accelerator": "numpy_int64_exact"}
        return {"conflict": False, "accelerator": "numpy_int64_exact"}
    except ImportError:
        for i in range(M - 1):
            a = points[i]
            for j in range(i + 1, M):
                b = points[j]
                near = True
                for k in range(d):
                    dx = abs(a[k] - b[k])
                    if min(dx, 7 - dx) > 1:
                        near = False
                        break
                if near:
                    return {"conflict": True, "pair": [i, j], "accelerator": "python_int"}
        return {"conflict": False, "accelerator": "python_int"}


# ---------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------
def load_seed(d):
    names = {4: "d4_M108.txt", 5: "d5_M367.txt", 6: "d6_M1118.txt",
             7: "d7_M3686.txt", 8: "d8_M12143.txt"}
    path = SEED_DIR / names[d]
    pts = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        vals = [int(x) for x in s.split()]
        if len(vals) != d:
            raise ValueError(f"seed {path} has bad row {s!r}")
        pts.append(tuple(vals))
    expected = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}[d]
    assert len(pts) == expected, (d, len(pts), expected)
    assert len(set(pts)) == len(pts)
    return pts, path


def seed_points_to_torus_centers(pts):
    """Map Z_7 points to exact rational torus centers x -> x/2."""
    return [tuple(Fraction(v, 2) for v in pt) for pt in pts]


def torus_points_to_strings(points):
    return [[frac_str(x) for x in pt] for pt in points]


# ---------------------------------------------------------------------------
# Lattice code construction from parity-check columns
# ---------------------------------------------------------------------------
def build_lattice_code(d):
    r, cols = FOUND_COLUMNS[d]
    d_eff = len(cols)
    assert d_eff == d
    # H is r x d with columns cols
    H = [[cols[j][i] % F7 for j in range(d)] for i in range(r)]
    diss = dissociated_subset_sums(cols, r)
    rank = matrix_rank(H)
    if rank != r:
        raise RuntimeError(f"rank H={rank} != r={r} for d={d}")
    for c in cols:
        # re-check columns are tuples of length r
        assert len(c) == r
    code, rank2, free, pivots, R = enumerate_kernel(H, r, d)
    k = d - r
    M = 7 ** k
    assert len(code) == M, (len(code), M)
    assert len(set(code)) == M
    assert (0,) * d in code
    box = all_nonzero_codewords_avoid_box(code, d)
    basis, HNF = lattice_basis_from_H(H, r, d)
    det = det_int(HNF)
    assert abs(det) == 7 ** r, (det, 7 ** r)
    # every HNF row reduces mod 7 into C, and rows are independent/span
    for row in HNF:
        mod = tuple(x % 7 for x in row)
        # verify H * mod == 0
        for i in range(r):
            assert sum(H[i][j] * mod[j] for j in range(d)) % 7 == 0
    # every codeword is in the integer row span of HNF? Check Hermite basis
    # membership by solving over Z: HNF triangular so use determinant/index
    # count: |Z^d / rowspan(HNF)| = |det(HNF)| = 7^r.
    return {
        "d": d,
        "r": r,
        "k": k,
        "M": M,
        "rank_H": rank,
        "columns": [list(c) for c in cols],
        "H": H,
        "dissociated": diss,
        "box_check": box,
        "lattice_basis_initial": basis,
        "lattice_HNF_basis": HNF,
        "det_HNF": abs(det),
        "index_Lprime_in_Zd": abs(det),
        "index_Lprime_7Zd": M,
        "code": code,
        "rref": R,
        "pivots": pivots,
        "free": free,
    }


# ---------------------------------------------------------------------------
# Torus isometries for seed-derived varied witnesses
# ---------------------------------------------------------------------------
def translate_torus(points, shift):
    out = []
    for pt in points:
        new = []
        for x, t in zip(pt, shift):
            y = x + t
            # reduce modulo 7/2 into [0, 7/2)
            q = y // HALF
            y = y - q * HALF
            if y < 0:
                y += HALF
            if y >= HALF:
                y -= HALF
            new.append(y)
        out.append(tuple(new))
    return out


def isometry_transform_torus(points, d, perm, signs, shift):
    out = []
    for pt in points:
        new = []
        for k in range(d):
            x = pt[perm[k]]
            if signs[k] == -1:
                x = (-x) % HALF
            y = x + shift[k]
            q = y // HALF
            y = y - q * HALF
            if y < 0:
                y += HALF
            if y >= HALF:
                y -= HALF
            new.append(y)
        out.append(tuple(new))
    return out


# ---------------------------------------------------------------------------
# Witness JSON writers
# ---------------------------------------------------------------------------
def write_json(path: Path, obj) -> dict:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(obj, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    path.write_bytes(data)
    return {"path": str(path), "sha256": hashlib.sha256(data).hexdigest(),
            "bytes": len(data)}


def make_discrete_witness(wid, d, points, method, notes):
    return {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(points),
        "points": [list(p) for p in points],
        "source": {"pod": POD, "agent": AGENT, "method": method},
        "notes": notes,
    }


def make_torus_witness(wid, d, point_strings, method, notes):
    return {
        "witness_id": wid,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(point_strings),
        "points": point_strings,
        "source": {"pod": POD, "agent": AGENT, "method": method},
        "notes": notes,
    }


# ---------------------------------------------------------------------------
# Convenience: integer codeword -> discrete/torus coordinate rows
# ---------------------------------------------------------------------------
def codeword_to_torus_strings(cw):
    return [frac_str(Fraction(v, 2)) for v in cw]


def main():
    import sys
    outdir = HERE
    log = {"agent": AGENT, "pod": POD, "method": "m=1 lattice-code / exact rational torus engine"}
    # --- seeds quick exact check (independent double method) ---
    seed_info = {}
    for d in range(4, 9):
        pts, path = load_seed(d)
        rA = discrete_pairwise_bigint(pts, d)
        rB = discrete_pairwise_direct(pts, d, max_M=20000)
        seed_info[str(d)] = {
            "seed_file": str(path.relative_to(CAMPAIGN)),
            "M": len(pts), "d": d,
            "bigint_conflict": rA.get("conflict"),
            "direct_conflict": rB.get("conflict"),
            "bound": bound_certificate(len(pts), d),
        }
        print(f"seed d={d} M={len(pts)} bigint_conflict={rA.get('conflict')} direct_conflict={rB.get('conflict')}", flush=True)
    log["seed_verification"] = seed_info
    # --- lattice codes d=4..10 ---
    lattice_info = {}
    for d in range(4, 11):
        info = build_lattice_code(d)
        M = info["M"]
        code = info["code"]
        print(f"lattice d={d}: r={info['r']} k={info['k']} M={M} dissociated={info['dissociated']['all_distinct']} box_ok={info['box_check']['all_nonzero_avoid_box']} det_HNF={info['det_HNF']}", flush=True)
        rec = {
            "d": d, "r": info["r"], "k": info["k"], "M": M,
            "columns": info["columns"],
            "dissociated_all_distinct": info["dissociated"]["all_distinct"],
            "num_distinct_subset_sums": info["dissociated"]["num_distinct_sums"],
            "all_nonzero_codewords_avoid_box": info["box_check"]["all_nonzero_avoid_box"],
            "lattice_basis_initial": info["lattice_basis_initial"],
            "lattice_HNF_basis": info["lattice_HNF_basis"],
            "det_HNF": info["det_HNF"],
            "index_Lprime_in_Zd": info["index_Lprime_in_Zd"],
            "index_Lprime_7Zd": info["index_Lprime_7Zd"],
            "bound": bound_certificate(M, d),
        }
        # discrete witness
        dw = make_discrete_witness(
            f"{AGENT}-lattice-discrete-d{d}-M{M}-v1", d, code,
            "HNF lattice code: ker(F_7 parity check H) with dissociated columns; centers v/2",
            "Exact F_7-linear code C=ker(H) with columns dissociated -> no nonzero codeword in {0,+-1}^d; "
            "therefore C is an independent set in C_7^{boxtimes d}.")
        dw_path = outdir / f"{AGENT}-discrete_z7-d{d}-M{M}-v1.json"
        dw_written = write_json(dw_path, dw)
        # torus witness
        torus_rows = [[frac_str(Fraction(v, 2)) for v in cw] for cw in code]
        tw = make_torus_witness(
            f"{AGENT}-lattice-torus-d{d}-M{M}-v1", d, torus_rows,
            "HNF lattice L'={v in Z^d: Hv=0 mod 7}; centers = L'/2 mod 7/2",
            "Exact rational centers v/2 for v in ker(H); cyclic L_inf >= 1 iff some coordinate of v-w is not in {0,+-1} mod 7, "
            "which holds for every nonzero codeword of C.")
        tw_path = outdir / f"{AGENT}-continuous_torus-d{d}-M{M}-v1.json"
        tw_written = write_json(tw_path, tw)
        rec["discrete_witness"] = {"witness_id": dw["witness_id"], **dw_written}
        rec["torus_witness"] = {"witness_id": tw["witness_id"], **tw_written}
        # exact verification on the materialised objects
        pts_discrete = [tuple(p) for p in dw["points"]]
        if M <= 30000:
            vA = discrete_pairwise_bigint(pts_discrete, d)
            vB = discrete_pairwise_direct(pts_discrete, d, max_M=30000)
            rec["discrete_check_bigint"] = vA
            rec["discrete_check_direct"] = vB
        else:
            rec["discrete_check_bigint_skipped"] = f"M={M} > 30000; algebraic certificate used"
            rec["discrete_check_direct_skipped"] = f"M={M} > 30000; algebraic certificate used"
            rec["discrete_algebraic_certificate"] = {
                "all_nonzero_codewords_avoid_box_checked": info["box_check"]["all_nonzero_avoid_box"],
                "num_codewords_checked": M,
                "dissociated_columns_all_distinct": info["dissociated"]["all_distinct"],
            }
        pts_torus = parse_torus_points(tw["points"], d)
        assert len(pts_torus) == M and len(set(pts_torus)) == M
        assert all(0 <= x < HALF for p in pts_torus for x in p)
        # floor(2x) recovers the code
        rec["floor_2x_equals_code"] = all(
            tuple(int(2 * x) for x in pt) == cw for pt, cw in zip(pts_torus, code))
        pairs = M * (M - 1) // 2
        if pairs <= 3_000_000:
            rec["torus_check_fraction"] = torus_pairwise_fraction(pts_torus, d)
        else:
            rec["torus_check_fraction_skipped"] = f"pairs={pairs} > 3,000,000; exact integer/algebraic checks used"
        if M <= 20000:
            rec["torus_check_integer_lcm"] = torus_pairwise_integer(pts_torus, d)
        else:
            rec["torus_check_integer_lcm_skipped"] = f"M={M} > 20000; algebraic theorem + samples"
            rec["torus_fraction_sample"] = torus_fraction_sample(pts_torus, d)
        rec["torus_algebraic_certificate"] = {
            "equivalent_to": "every nonzero codeword v in C has some coordinate in {2,3,4,5} mod 7",
            "all_nonzero_codewords_avoid_box_checked": info["box_check"]["all_nonzero_avoid_box"],
            "num_codewords_checked": M,
            "argument": "cyclic distance of (v_i-w_i)/2 mod 7/2 is (1/2)*min(d,7-d) >= 1 iff d_cyc7(v_i-w_i)>=2 iff v_i-w_i mod 7 not in {0,1,6}",
        }
        lattice_info[str(d)] = rec
        print(f"  wrote discrete {dw_path.name} sha={dw_written['sha256'][:16]} and torus {tw_path.name} sha={tw_written['sha256'][:16]}", flush=True)
        sys.stdout.flush()
    log["lattice_codes"] = lattice_info

    # --- seed-derived exact torus witnesses ---
    seed_torus = {}
    for d in range(4, 9):
        pts, path = load_seed(d)
        base = seed_points_to_torus_centers(pts)
        M = len(base)
        variants = []
        # v1: base x/2
        variants.append(("v1", "seed x/2 (no shift)", base))
        # v2: common rational translation t_i=(i+1)/4 (all in [1/4,2] < 7/2)
        t1 = tuple(Fraction(i + 1, 4) for i in range(d))
        variants.append(("v2", "translation by ((i+1)/4)_i", translate_torus(base, t1)))
        # v3: coordinate reversal, sign flips on odd positions, translation (i+2)/5
        perm = list(reversed(range(d)))
        signs = [(-1 if (k % 2 == 1) else 1) for k in range(d)]
        t2 = tuple(Fraction(i + 2, 5) for i in range(d))
        variants.append(("v3", "isometry: reverse coords, sign flips at odd coords, translate by ((i+2)/5)_i",
                         isometry_transform_torus(base, d, perm, signs, t2)))
        vrecs = []
        for tag, desc, vpts in variants:
            assert len(vpts) == M and len(set(vpts)) == M
            assert all(0 <= x < HALF for p in vpts for x in p)
            rows = torus_points_to_strings(vpts)
            wid = f"{AGENT}-seed-d{d}-M{M}-{tag}"
            tw = make_torus_witness(
                wid, d, rows,
                f"seed {path.name} mapped x->x/2 then exact torus isometry: {desc}",
                "Exact rational centers obtained from the verified seed by x->x/2 (cyclic L_inf >= 1) and a torus isometry "
                "(translation and/or coordinate permutation/sign flip), all of which preserve cyclic L_inf distance.")
            p = outdir / f"{AGENT}-continuous_torus-d{d}-M{M}-{tag}.json"
            wr = write_json(p, tw)
            # verification: integer exact pairwise for all variants; M<=12143
            check = torus_pairwise_integer(vpts, d, max_M=20000)
            frac_check = None
            if M * (M - 1) // 2 <= 500_000:
                frac_check = torus_pairwise_fraction(vpts, d)
            rec = {"witness_id": wid, "tag": tag, "description": desc,
                   "witness": wr, "M": M, "d": d,
                   "bound": bound_certificate(M, d),
                   "torus_check_integer_lcm": check}
            if frac_check is not None:
                rec["torus_check_fraction"] = frac_check
            vrecs.append(rec)
            print(f"  seed-torus d={d} {tag} M={M} conflict={check.get('conflict')} sha={wr['sha256'][:16]}", flush=True)
            sys.stdout.flush()
        seed_torus[str(d)] = vrecs
    log["seed_derived_torus"] = seed_torus

    # --- baseline table / best exact per d ---
    best = {}
    for d in range(4, 11):
        candidates = []
        if d <= 8:
            for rec in seed_torus[str(d)]:
                candidates.append({"source": "seed-derived torus", "witness_id": rec["witness_id"],
                                   "M": rec["M"], "kind": "continuous_torus",
                                   "beats_baseline": beats_baseline(rec["M"], d)})
        lrec = lattice_info[str(d)]
        for kind in ("discrete_witness", "torus_witness"):
            candidates.append({"source": "lattice code", "witness_id": lrec[kind]["witness_id"],
                               "M": lrec["M"], "kind": "discrete_z7" if kind == "discrete_witness" else "continuous_torus",
                               "beats_baseline": beats_baseline(lrec["M"], d)})
        bestM = max(c["M"] for c in candidates)
        best[str(d)] = {
            "d": d,
            "best_M_this_agent": bestM,
            "minimal_M_to_beat_baseline": minimal_M_to_beat(d),
            "beats_baseline": beats_baseline(bestM, d),
            "best_root_float_display_only": root_float(bestM, d),
            "lattice_code_M": lrec["M"],
            "lattice_code_beats_baseline": beats_baseline(lrec["M"], d),
            "seed_torus_M": len(load_seed(d)[0]) if d <= 8 else None,
            "candidates": candidates,
        }
    log["best_exact_per_d"] = best
    log["summary"] = {
        "lattice_max_M_per_d": {str(d): lattice_info[str(d)]["M"] for d in range(4, 11)},
        "lattice_rate_best_below_baseline": all(
            not lattice_info[str(d)]["bound"]["beats_baseline"] for d in range(4, 11)),
        "any_witness_beats_baseline": any(best[str(d)]["beats_baseline"] for d in range(4, 11)),
        "note": "m=1 denominator-2 lattice codes have M=7^k and never exceed the seed records in d=4..8; "
                "in d=9,10 they are the best exact packings produced here but stay below the baseline. "
                "No certified baseline improvement was found.",
    }
    print("SUMMARY", json.dumps(log["summary"], indent=2), flush=True)
    outp = outdir / "results.json"
    outp.write_text(json.dumps(log, indent=1))
    print("wrote", outp, "sha256", sha256_file(outp), flush=True)


if __name__ == "__main__":
    main()
