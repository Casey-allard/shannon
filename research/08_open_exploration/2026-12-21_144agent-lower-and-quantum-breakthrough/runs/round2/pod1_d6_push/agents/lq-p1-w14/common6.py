"""Shared exact utilities for lq-p1-w14 Round 2 (d=6 fiber-release search).

Exact integer arithmetic only for every decision/verification.  d=6, vertices
[0,6]^6, flat index sum x_i * 7^i (0..117648).
"""
import hashlib
import json
import os

D = 6
BASE = 7
NVERT = 7 ** 6  # 117649
POW7 = [7 ** i for i in range(8)]


def _offsets(d):
    out = [()]
    for _ in range(d):
        out = [o + (e,) for o in out for e in (-1, 0, 1)]
    return out


OFFSETS6 = _offsets(6)  # 729


def load_points_txt(path, d=D):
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


def load_witness_json(path):
    with open(path, "r") as f:
        obj = json.load(f)
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    return obj, pts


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
    data = "\n".join(" ".join(str(x) for x in p) for p in pts).encode("ascii")
    return hashlib.sha256(data).hexdigest()


def conflict_direct(a, b, d=D):
    for i in range(d):
        diff = (a[i] - b[i]) % 7
        if diff > 3:
            diff = 7 - diff
        if diff > 1:
            return False
    return True


def verify_direct_all_pairs(pts, d=D):
    n = len(pts)
    if len(set(pts)) != n:
        return False, "duplicate points"
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            if conflict_direct(pi, pts[j], d):
                return False, "conflict pair %d,%d" % (i, j)
    return True, "ok"


def verify_numpy_cyclic(pts, d=D):
    """Exact vectorised cyclic-distance test using integer arrays only."""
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
    conflict_pairs = int(bad.sum()) // 2
    if conflict_pairs:
        return False, int(conflict_pairs)
    return True, "ok"


def verify_bitmask(pts, d=D):
    """Exact big-integer split-bitset check (low 3 coords -> rows index, high 3
    coords -> 343-bit integer bitset).  Count of I-points in each point's
    closed 3^d neighbourhood must be exactly 1 (itself)."""
    if len(set(pts)) != len(pts):
        return False, "duplicate points"
    nlow = 3
    nhigh = d - nlow
    lowsize = 7 ** nlow
    rows = [0] * lowsize
    PL = [7 ** i for i in range(nlow)]
    PH = [7 ** i for i in range(nhigh)]
    for p in pts:
        lv = p[0] + 7 * p[1] + 49 * p[2]
        hv = sum(p[nlow + i] * PH[i] for i in range(nhigh))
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


def verify_all(pts, d=D, direct=True):
    out = {}
    ok1, m1 = verify_bitmask(pts, d)
    out["bitmask"] = {"ok": ok1, "msg": m1}
    ok2, m2 = verify_numpy_cyclic(pts, d)
    out["numpy_cyclic"] = {"ok": ok2, "msg": m2}
    all_ok = bool(ok1 and ok2)
    if direct:
        ok3, m3 = verify_direct_all_pairs(pts, d)
        out["direct_all_pairs"] = {"ok": ok3, "msg": m3}
        all_ok = all_ok and bool(ok3)
    out["all_ok"] = all_ok
    out["M"] = len(pts)
    out["distinct"] = len(set(pts)) == len(pts)
    return out


def write_witness(path, pts, witness_id, d=D, source=None, notes="", extra=None):
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": source
        or {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w14",
            "method": "d=6 exact fiber/base-cell release-and-repack from START M=1120",
        },
        "notes": notes,
    }
    if extra:
        obj.update(extra)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, separators=(",", ":"))
        f.write("\n")
    return sha256_file(path)
