"""Shared utilities for lq-p1-w11 (d=7 Lovasz-field variance / void analysis).

All coordinates are integer points in Z_7^d.  The weighted 1-D kernel is
K_1(0)=1, K_1(+/-1)=c1=1/(2*cos(pi/7)), K_1(other)=0, so that the d-fold
convolution Phi_I(x) = (1_I * K_1^{otimes d})(x) equals
    Phi_I(x) = sum_{y in I} c1^{HammingWeight_cyclic(x-y)}
with weight only when every coordinate difference lies in {-1,0,1} mod 7
(the closed Chebyshev radius-1 neighbourhood).
The unweighted indicator convolution m(x) = |I cap (x+{-1,0,1}^d)| is the
local occupancy; insertable points are exactly those with m(x)=0.
"""
import itertools
import math

import numpy as np

D = 7
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
NGRID = 7 ** 7


def pow7():
    return (7 ** np.arange(D)).astype(np.int64)


def read_seed(path, d=D):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for ln, line in enumerate(f, 1):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.split()]
            if len(vals) != d:
                raise ValueError(f"line {ln}: expected {d} coords, got {len(vals)}")
            if any(v < 0 or v > 6 for v in vals):
                raise ValueError(f"line {ln}: coordinate outside 0..6")
            pts.append(vals)
    arr = np.asarray(pts, dtype=np.int64)
    if len(set(map(tuple, pts))) != len(pts):
        raise ValueError("duplicate seed points")
    return arr


def flat_encode(points):
    """Encode (N,7) integer points as flat indices in [0,7^7)."""
    return (np.asarray(points, dtype=np.int64) * pow7()).sum(axis=1)


def decode_flat(idx):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.empty((idx.shape[0], D), dtype=np.int64)
    for j in range(D):
        out[:, j] = (idx // (7 ** j)) % 7
    return out


def offsets_by_weight():
    """Return list of length 8: offs[d] (n_d,7) in {-1,0,1}^7 with weight d."""
    bins = [[] for _ in range(D + 1)]
    for v in itertools.product((-1, 0, 1), repeat=D):
        w = sum(1 for t in v if t != 0)
        bins[w].append(v)
    return [np.asarray(b, dtype=np.int64).reshape(-1, D) for b in bins]


OFFS = offsets_by_weight()
WEIGHTS = np.array([C1 ** k for k in range(D + 1)], dtype=np.float64)


def shell_counts(points, chunk_elems=1500000, dtype=np.uint16):
    """Return C (8,7^7) uint16: C[k,x]=# y in points with flat(x-y) offset
    in {-1,0,1}^7 of Hamming weight k.  Direct shifted-copy counting over
    all 3^7=2187 offsets (no FFT)."""
    pts = np.asarray(points, dtype=np.int64)
    n = len(pts)
    counts = np.zeros((D + 1, NGRID), dtype=np.int64)
    p7 = pow7()
    for k in range(D + 1):
        offs = OFFS[k]
        if len(offs) == 0:
            continue
        step = max(1, chunk_elems // max(1, n * 7))
        for s in range(0, len(offs), step):
            ov = offs[s:s + step]
            # (n, m, 7) -> flat indices
            x = (pts[:, None, :] + ov[None, :, :]) % 7
            idx = (x * p7[None, None, :]).sum(axis=2).ravel()
            counts[k] += np.bincount(idx, minlength=NGRID)
    assert counts.max() < np.iinfo(dtype).max, "uint16 overflow"
    return counts.astype(dtype)


def phi_from_counts(counts, c1=C1):
    w = np.array([float(c1) ** k for k in range(D + 1)], dtype=np.float64)
    # float64 dot over the leading axis of uint16 -> float64
    phi = np.zeros(NGRID, dtype=np.float64)
    for k in range(D + 1):
        phi += counts[k].astype(np.float64) * w[k]
    return phi


def reconstruct(points):
    C = shell_counts(points)
    m = C.sum(axis=0, dtype=np.int64).astype(np.uint16)
    phi = phi_from_counts(C)
    return C, m, phi


# ---------------- independent exact verification (two methods) -----------
def verify_direct(points, d=D):
    """Method A: pairwise direct cyclic-coordinate / Chebyshev test (numpy,
    int64 arithmetic only; exact).  Returns dict."""
    pts = np.asarray(points, dtype=np.int64)
    n = len(pts)
    if pts.ndim != 2 or pts.shape[1] != d:
        return {"ok": False, "reason": "bad shape"}
    if pts.min() < 0 or pts.max() > 6:
        return {"ok": False, "reason": "coord range"}
    if len(set(map(tuple, pts.tolist()))) != n:
        return {"ok": False, "reason": "duplicate points"}
    conflicts = 0
    min_conflict_pairs = []
    block = 512
    for i0 in range(0, n, block):
        a = pts[i0:i0 + block]
        close = np.ones((len(a), n), dtype=bool)
        for j in range(d):
            diff = np.abs(a[:, None, j] - pts[None, :, j])
            cd = np.minimum(diff, 7 - diff)
            close &= (cd <= 1)
        # exclude diagonal entries
        rows = np.arange(i0, i0 + len(a))
        close[np.arange(len(a)), rows] = False
        c = int(close.sum())
        conflicts += c
        if c and not min_conflict_pairs:
            ii, jj = np.nonzero(close)
            min_conflict_pairs = [(int(i0 + ii[t]), int(jj[t])) for t in range(min(3, len(ii)))]
    return {"ok": conflicts == 0, "conflicts": conflicts, "M": n,
            "first_conflict_pairs": min_conflict_pairs}


def verify_bitmask(points, d=D):
    """Method B: exact Python big-integer bitmask.  Encode the point set as
    B=sum(1<<flat_index).  For each point x, build the bitmask of its closed
    Chebyshev radius-1 box x+{-1,0,1}^d and require popcount(B & boxmask)==1
    (only x itself).  Also checks M distinct points."""
    pts = np.asarray(points, dtype=np.int64)
    n = len(pts)
    if pts.ndim != 2 or pts.shape[1] != d or n == 0:
        return {"ok": False, "reason": "bad shape"}
    if pts.min() < 0 or pts.max() > 6:
        return {"ok": False, "reason": "coord range"}
    p7 = [7 ** j for j in range(d)]
    flats = []
    for row in pts.tolist():
        flats.append(sum(int(row[j]) * p7[j] for j in range(d)))
    if len(set(flats)) != n:
        return {"ok": False, "reason": "duplicate points"}
    B = 0
    for fl in flats:
        B |= (1 << fl)
    nbytes = (7 ** d + 7) // 8
    offs = np.asarray(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    p7a = np.asarray(p7, dtype=np.int64)
    bad = 0
    for row in pts:
        fls = (((row[None, :] + offs) % 7) * p7a[None, :]).sum(axis=1)
        ba = bytearray(nbytes)
        for fl in fls.tolist():
            ba[fl >> 3] |= (1 << (fl & 7))
        mask = int.from_bytes(ba, "little")
        if (B & mask).bit_count() != 1:
            bad += 1
    return {"ok": bad == 0, "points_failing_box_uniqueness": bad, "M": n}


def popcount_self_exclusion_check(points, d=D):
    """Extra integer cross-check using convolution occupancy: for every x in I
    the box count m(x) must equal exactly 1."""
    C = shell_counts(points)
    m = C.sum(axis=0, dtype=np.int64)
    fl = flat_encode(points)
    vals = m[fl]
    return {"ok": bool(np.all(vals == 1)), "min_m_on_I": int(vals.min()),
            "max_m_on_I": int(vals.max()), "M": len(points)}
