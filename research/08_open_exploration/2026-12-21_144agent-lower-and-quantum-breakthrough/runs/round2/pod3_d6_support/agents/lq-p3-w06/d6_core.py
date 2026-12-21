"""Exact d=6 Z7^6 core: encoding, neighbor counts, two-method verification.

Pinned environment:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""
from __future__ import annotations
import itertools, json, hashlib
from pathlib import Path
import numpy as np

D = 6
N = 7 ** D
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)  # 729 x 6
W7 = (7 ** np.arange(D, dtype=np.int64))
HERE = Path(__file__).resolve().parent
BASE_WITNESS = HERE.parents[1] / "common" / "base" / "witness_d6_M1120.json"
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16


def load_points(path=None):
    p = Path(path) if path else BASE_WITNESS
    with open(p) as f:
        w = json.load(f)
    pts = np.array(w["points"], dtype=np.int64)
    return pts, w


def encode(pts):
    pts = np.asarray(pts, dtype=np.int64)
    return (pts * W7).sum(axis=1)


def decode(idxs):
    idxs = np.asarray(idxs, dtype=np.int64)
    out = np.empty((len(idxs), D), dtype=np.int64)
    x = idxs.copy()
    for k in range(D):
        out[:, k] = x % 7
        x //= 7
    return out


def nbr_indices(p):
    """All 729 closed-neighborhood vertex indices of a single point p (len 6 array)."""
    arr = (p[None, :] + OFFS) % 7
    return (arr * W7[None, :]).sum(axis=1)


def nbr_count_add(count, pts, sign=1):
    """count[v] += sign * #selected points whose closed neighborhood contains v."""
    pts = np.asarray(pts, dtype=np.int64)
    if len(pts) == 0:
        return count
    allpos = (pts[:, None, :] + OFFS[None, :, :]) % 7
    flat = (allpos * W7[None, None, :]).sum(axis=2).reshape(-1)
    np.add.at(count, flat, np.int16(sign))
    return count


def conflict_edges(idxarr, block=False):
    """Exact pairwise conflict edges (i<j) among vertex indices idxarr."""
    pts = decode(idxarr).astype(np.int16)
    n = len(pts)
    ii = []
    jj = []
    for i in range(n - 1):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, 7 - d)
        js = np.nonzero(np.all(d <= 1, axis=1))[0] + (i + 1)
        if len(js):
            ii.extend([i] * len(js))
            jj.extend(js.tolist())
    return np.array(ii, dtype=np.int64), np.array(jj, dtype=np.int64)


def verify_two_methods(pts):
    """(a) exact integer closed-neighborhood count (max count == 1 / centers cnt 1)
    (b) direct cyclic-coordinate pairwise Chebyshev check."""
    pts = np.asarray(pts, dtype=np.int64)
    ok_range = bool(pts.ndim == 2 and pts.shape[1] == D and ((pts >= 0) & (pts <= 6)).all())
    distinct = len({tuple(r) for r in pts.tolist()}) == len(pts)
    cnt = np.zeros(N, dtype=np.int16)
    nbr_count_add(cnt, pts, 1)
    idx = encode(pts)
    box_ok = bool((cnt[idx] == 1).all() and len(pts) > 0)
    # direct cyclic pairwise (chunked rows)
    direct_ok = True
    bad = None
    n = len(pts)
    for i in range(n - 1):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, 7 - d)
        conf = np.all(d <= 1, axis=1)
        if conf.any():
            direct_ok = False
            j = i + 1 + int(np.flatnonzero(conf)[0])
            bad = (i, j, pts[i].tolist(), pts[j].tolist())
            break
    return {
        "M": int(len(pts)),
        "d": D,
        "in_range": ok_range,
        "distinct": bool(distinct),
        "method_box_neighborhood": box_ok,
        "method_direct_chebyshev": bool(direct_ok),
        "conflict": bad,
        "both_ok": bool(ok_range and distinct and box_ok and direct_ok),
        "sha256_points": sha256_points(pts),
    }


def sha256_points(pts):
    h = hashlib.sha256()
    for r in np.asarray(pts, dtype=np.int64).tolist():
        h.update((",".join(map(str, r)) + "\n").encode())
    return h.hexdigest()


def exact_baseline_beats(M, d=D):
    return M * (BASELINE_DEN ** (16 * d - 16)) > (BASELINE_NUM ** d)  # M*10^(16d) > NUM^d


def baseline_relation(M, d=D):
    lhs = M * (BASELINE_DEN ** (16 * d - 16)) * 1  # 10^(16d) = 10^16 * (10^16)^(d-1)
    lhs = M * (10 ** (16 * d))
    rhs = BASELINE_NUM ** d
    return {"M": M, "d": d, "lhs": lhs, "rhs": rhs, "beats_baseline": lhs > rhs,
            "lhs_minus_rhs": lhs - rhs, "threshold_d6": 1198}


def write_witness(points, path, witness_id, notes):
    pts = np.asarray(points, dtype=np.int64).tolist()
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w06",
                   "method": "restricted block/band MILP-LNS from d6 M1120"},
        "notes": notes,
    }
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
        f.write("\n")
    return obj
