"""Shared exact utilities for lq-p1-w14 (d=7 fiber-release / local-release search).

Everything here is exact integer arithmetic; no floating point is used in any
verification or conflict decision.  Coordinates are tuples of ints in [0,6]^d.
"""
import hashlib
import json
import os

D = 7
BASE = 7
NVERT = 7 ** 7  # 823543
POW7 = [7 ** i for i in range(8)]

# 3^7 closed-neighbourhood offsets in {-1,0,1}^7 (exact ints).
def _offsets(d=D):
    out = [()]
    for _ in range(d):
        out = [o + (e,) for o in out for e in (-1, 0, 1)]
    return out

OFFSETS = _offsets()
assert len(OFFSETS) == 3 ** 7


def load_points(path, d=D):
    pts = []
    with open(path, "r") as f:
        for lineno, line in enumerate(f, 1):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) != d:
                raise ValueError("bad line %d in %s: %r" % (lineno, path, s))
            p = tuple(int(x) for x in parts)
            for x in p:
                if not (0 <= x <= 6):
                    raise ValueError("coordinate out of range: %r" % (p,))
            pts.append(p)
    return pts


def point_index(p):
    idx = 0
    for i in range(len(p)):
        idx += p[i] * POW7[i]
    return idx


def index_to_point(idx, d=D):
    p = []
    for _ in range(d):
        p.append(idx % 7)
        idx //= 7
    return tuple(p)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_points(pts):
    """Stable hash of the canonical coordinate list (independent of JSON key order)."""
    data = "\n".join(" ".join(str(x) for x in p) for p in pts).encode("ascii")
    return hashlib.sha256(data).hexdigest()


def conflict_direct(a, b, d=D):
    """True iff for EVERY coordinate the cyclic distance mod 7 is <= 1."""
    for i in range(d):
        diff = (a[i] - b[i]) % 7
        if diff > 3:
            diff = 7 - diff
        if diff > 1:
            return False
    return True


def verify_direct_all_pairs(pts, d=D):
    """Method (ii): direct cyclic-coordinate / Chebyshev conflict test, O(M^2 d)."""
    n = len(pts)
    if len(set(pts)) != n:
        return False, "duplicate points"
    for i in range(n):
        for j in range(i + 1, n):
            if conflict_direct(pts[i], pts[j], d):
                return False, "conflict pair %d,%d" % (i, j)
    return True, "ok"


def verify_numpy_cyclic(pts, d=D):
    """Independent vectorised exact cyclic-distance test using int arrays only."""
    import numpy as np

    P = np.asarray(pts, dtype=np.int64)
    if P.ndim != 2 or P.shape[1] != d:
        return False, "bad shape"
    if P.min() < 0 or P.max() > 6:
        return False, "coordinate range"
    if len(np.unique(P, axis=0)) != len(P):
        return False, "duplicate points"
    n = len(P)
    bad = np.ones((n, n), dtype=bool)
    for k in range(d):
        diff = np.abs(P[:, k][:, None] - P[:, k][None, :])
        diff = np.minimum(diff, 7 - diff)
        bad &= (diff <= 1)
    np.fill_diagonal(bad, False)
    if bad.any():
        return False, int(bad.sum())
    return True, "ok"


def neighbourhood_indices(p, include_self=True):
    """Flat indices of the closed 3^d conflict neighbourhood (cyclic)."""
    out = []
    coords = []
    for o in OFFSETS:
        if not include_self and all(e == 0 for e in o):
            continue
        idx = 0
        for i in range(len(p)):
            idx += ((p[i] + o[i]) % 7) * POW7[i]
        out.append(idx)
    return out


def verify_bitmask(pts, d=D):
    """Method (i): exact big-integer bitmask verification (split-bitset form).

    Split the d coordinates into a low half L and high half H.  For each low
    value l we store the set of high values h with (l,h) in I as one Python
    big-integer bitset rows[l].  For every point p=(l,h) we form the exact
    high-coordinate closed-neighbourhood bitmask maskH(p) (3^|H| bits) and
    count, over all l' in the low closed neighbourhood of l (3^|L| values),
    the points of I in rows[l'] & maskH(p).  Zero conflicts + distinctness
    holds iff this count equals exactly 1 for every p (namely p itself).
    All operations are exact integer bit operations.
    """
    if len(set(pts)) != len(pts):
        return False, "duplicate points"
    nlow = d // 2
    nhigh = d - nlow
    lowsize = 7 ** nlow
    rows = [0] * lowsize
    PL = POW7[:nlow]
    PH = POW7[:nhigh]
    lowval = {}
    highval = {}
    for p in pts:
        lv = sum(p[i] * PL[i] for i in range(nlow))
        hv = sum(p[nlow + i] * PH[i] for i in range(nhigh))
        lowval[p] = lv
        highval[p] = hv
        rows[lv] |= 1 << hv
    off_lo = _offsets(nlow)
    off_hi = _offsets(nhigh)
    for p in pts:
        maskH = 0
        for oh in off_hi:
            hv = 0
            for i in range(nhigh):
                hv += ((p[nlow + i] + oh[i]) % 7) * PH[i]
            maskH |= 1 << hv
        cnt = 0
        for ol in off_lo:
            lv = 0
            for i in range(nlow):
                lv += ((p[i] + ol[i]) % 7) * PL[i]
            cnt += (rows[lv] & maskH).bit_count()
        if cnt != 1:
            return False, "conflict/duplicate multiplicity %d at %r" % (cnt, p)
    return True, "ok"


def verify_both_fast(pts, d=D):
    """Two independent exact methods (split-bitset big-int + numpy cyclic distance)."""
    ok1, msg1 = verify_bitmask(pts, d)
    ok2, msg2 = verify_numpy_cyclic(pts, d)
    return {
        "bitmask": {"ok": ok1, "msg": msg1},
        "numpy_cyclic": {"ok": ok2, "msg": msg2},
        "all_ok": bool(ok1 and ok2),
        "M": len(pts),
    }


def verify_both(pts, d=D):
    ok1, msg1 = verify_bitmask(pts, d)
    ok2, msg2 = verify_numpy_cyclic(pts, d)
    ok3, msg3 = verify_direct_all_pairs(pts, d)
    return {
        "bitmask": {"ok": ok1, "msg": msg1},
        "numpy_cyclic": {"ok": ok2, "msg": msg2},
        "direct_all_pairs": {"ok": ok3, "msg": msg3},
        "all_ok": bool(ok1 and ok2 and ok3),
        "M": len(pts),
    }


def write_witness(path, pts, witness_id, d=D, source=None, notes=""):
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": source
        or {
            "pod": "pod1_lower_records",
            "agent": "lq-p1-w14",
            "method": "d=7 fiber-release / local-release exact search",
        },
        "notes": notes,
    }
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, separators=(",", ":"))
        f.write("\n")
    return sha256_file(path)
