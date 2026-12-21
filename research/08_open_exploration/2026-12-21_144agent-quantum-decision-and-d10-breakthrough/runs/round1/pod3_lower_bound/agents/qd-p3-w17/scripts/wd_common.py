#!/usr/bin/env python3
"""Exact integer bitset / box tools for Z_7^d codes (qd-p3-w17).

All operations are exact integer / boolean arithmetic on the torus Z_7^d.
No floating point is used for any independence / conflict decision.

Conventions
-----------
* A point is a length-d vector of integers in {0,...,6}.
* encode(P) maps a point to its base-7 index in [0, 7**d), coordinate 0 is
  the most significant digit (decode is the inverse).
* The closed cyclic L_infinity box B = {-1,0,1}^d (mod 7) is the
  confusability box: two distinct points conflict iff their difference lies
  in B.
* A set S is independent iff for every s in S, |S cap (s+B)| == 1.
"""
import numpy as np

BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10**16
THRESHOLDS = {4: 113, 5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455,
              10: 135093, 11: 440246, 12: 1434689}


def load_txt(path, d):
    pts = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != d:
                raise ValueError("bad line %r" % line)
            pts.append([int(x) for x in parts])
    P = np.array(pts, dtype=np.int64)
    return P


def load_json_witness(path):
    import json
    with open(path, "r") as f:
        doc = json.load(f)
    P = np.array(doc["points"], dtype=np.int64)
    return doc, P


def encode(P):
    """base-7 index, coordinate 0 most significant."""
    P = np.asarray(P, dtype=np.int64)
    idx = np.zeros(P.shape[:-1], dtype=np.int64)
    for k in range(P.shape[-1]):
        idx = idx * 7 + P[..., k]
    return idx


def decode(idx, d):
    idx = np.array(idx, dtype=np.int64, copy=True)
    out = np.zeros(idx.shape + (d,), dtype=np.int64)
    for k in range(d - 1, -1, -1):
        out[..., k] = idx % 7
        idx //= 7
    return out


def dense_mask(P, d, dtype=bool):
    """Return dense array shape (7,)*d; True/1 at occupied vertices."""
    idx = encode(P)
    n = 7 ** d
    if np.unique(idx).size != idx.size:
        raise ValueError("duplicate points")
    flat = np.zeros(n, dtype=dtype)
    flat[idx] = 1
    return flat.reshape((7,) * d)


def boxsum(A):
    """Exact integer cyclic 3^d box sum of array A (shape (7,)*d)."""
    C = A.astype(np.int32)
    for axis in range(C.ndim):
        C = C + np.roll(C, 1, axis) + np.roll(C, -1, axis)
    return C


def dilate_box(A):
    """Closed box dilation (OR over all shifts in {-1,0,1}^d)."""
    C = A.copy()
    for axis in range(C.ndim):
        C = C | np.roll(C, 1, axis) | np.roll(C, -1, axis)
    return C


def is_independent_exact(P, d, verbose=False):
    """Exact integer criterion: every occupied vertex sees itself only."""
    P = np.asarray(P, dtype=np.int64)
    if P.size == 0:
        return True, {"empty": True}
    if P.ndim != 2 or P.shape[1] != d:
        raise ValueError("bad shape")
    if P.min() < 0 or P.max() > 6:
        raise ValueError("coordinate out of range")
    D = dense_mask(P, d, dtype=np.int32)
    C = boxsum(D)
    mx = int(C[D.astype(bool)].max())
    tot = int(C.sum())
    ok = (mx == 1) and (tot == P.shape[0] * (3 ** d))
    info = {"M": int(P.shape[0]), "max_box_count_at_point": mx,
            "boxsum_total": tot, "expected_total": int(P.shape[0] * 3 ** d),
            "independent": bool(ok)}
    if verbose:
        print(info)
    return bool(ok), info


def neighbor_index_dtype(d):
    return np.int32 if 7 ** d < 2 ** 31 else np.int64


def offsets_box(d):
    """Array of all 3^d offsets in {-1,0,1}^d as int8."""
    g = np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int64)] * d), indexing="ij")
    return np.stack([x.reshape(-1) for x in g], axis=1)


def neighbor_indices_of_point(p, offs, d):
    """Indices (base-7) of p + offs mod 7."""
    Q = (p[None, :] + offs) % 7
    return encode(Q)


def blocked_mask(P, d):
    """Flat bool array of length 7^d, True at vertices conflicting with some
    point of P or in P itself (closed neighborhood N[P])."""
    flat = np.zeros(7 ** d, dtype=bool)
    P = np.asarray(P, dtype=np.int64)
    if len(P):
        D = np.zeros((7,) * d, dtype=bool)
        D.reshape(-1)[encode(P)] = True
        N = dilate_box(D)
        flat[:] = N.reshape(-1)
    return flat


def addable_points(P, d):
    """Points q not in N[P] (single-point addable to P)."""
    flat = np.zeros(7 ** d, dtype=bool)
    P = np.asarray(P, dtype=np.int64)
    if len(P):
        D = np.zeros((7,) * d, dtype=bool)
        D.reshape(-1)[encode(P)] = True
        N = dilate_box(D)
        flat[:] = ~N.reshape(-1)
    else:
        flat[:] = True
    return decode(np.flatnonzero(flat), d)


def difference_hist(P, d):
    """Exact ordered-difference multiplicities D[delta] over Z_7^d:
    D[delta] = #{(c,c') in P x P : c - c' = delta mod 7}."""
    P = np.asarray(P, dtype=np.int64)
    n = P.shape[0]
    hist = np.zeros(7 ** d, dtype=np.int64)
    B = 512
    for s in range(0, n, B):
        blk = P[s:s + B]
        diff = (blk[:, None, :] - P[None, :, :]) % 7
        idx = encode(diff)
        hist += np.bincount(idx.reshape(-1), minlength=7 ** d)
    return hist


def conflict_counts_from_hist(hist, d):
    """conflict[delta] = #{(c,c') : c - c' in delta + B}."""
    A = hist.reshape((7,) * d)
    return boxsum(A).reshape(-1)


def beats_baseline(M, d):
    return int(M) * (10 ** (16 * d)) > BASELINE_NUM ** d


def explain_M(M, d):
    lhs = int(M) * (10 ** (16 * d))
    rhs = BASELINE_NUM ** d
    return {"M": int(M), "d": int(d), "beats": bool(lhs > rhs),
            "threshold": THRESHOLDS.get(d)}


def write_witness_json(path, witness_id, d, points, method, notes=None,
                       pod="pod3_lower_bound", agent="qd-p3-w17"):
    import json
    pts = np.asarray(points, dtype=np.int64).tolist()
    doc = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": int(d),
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": pod, "agent": agent, "method": method},
    }
    if notes is not None:
        doc["notes"] = notes
    with open(path, "w") as f:
        json.dump(doc, f, separators=(",", ":"))
    return doc
