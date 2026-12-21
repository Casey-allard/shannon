"""Shared utilities for lq-p1-w11 Round 2: d=6 Z_7^6 Lovasz-field analysis,
exact verification, relocation/LNS support.  All arithmetic for record
verification is exact integer arithmetic (numpy int64 / Python big ints)."""
import itertools
import math

import numpy as np

D = 6
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
NGRID = 7 ** 6  # 117649
THETA7 = 7.0 / (1.0 + 2.0 * C1)


def pow7(d=D):
    return (7 ** np.arange(d)).astype(np.int64)


def read_witness(path, d=D, kind="discrete_z7"):
    import json
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    if obj.get("kind") != kind:
        raise ValueError("bad kind")
    if int(obj.get("d")) != d:
        raise ValueError("bad d")
    pts = obj["points"]
    if len(pts) != int(obj.get("claimed_M")):
        raise ValueError("claimed_M mismatch")
    arr = np.asarray(pts, dtype=np.int64)
    if arr.ndim != 2 or arr.shape[1] != d:
        raise ValueError("bad point shape")
    if arr.min() < 0 or arr.max() > 6:
        raise ValueError("coord outside 0..6")
    if len(set(map(tuple, arr.tolist()))) != len(arr):
        raise ValueError("duplicate points")
    return arr, obj


def write_witness(path, points, witness_id, d=D, pod="pod1_d6_push",
                  agent="lq-p1-w11", method="Lovasz-field variance + deep-void LNS",
                  notes="", extra_source=None):
    import json
    pts = [[int(v) for v in row] for row in np.asarray(points).tolist()]
    src = {"pod": pod, "agent": agent, "method": method}
    if extra_source:
        src.update(extra_source)
    obj = {"witness_id": witness_id, "kind": "discrete_z7", "d": d,
           "claimed_M": len(pts), "points": pts, "source": src, "notes": notes}
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"))
    return obj


def flat_encode(points, d=D):
    return (np.asarray(points, dtype=np.int64) * pow7(d)).sum(axis=1)


def decode_flat(idx, d=D):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.empty((idx.shape[0], d), dtype=np.int64)
    for j in range(d):
        out[:, j] = (idx // (7 ** j)) % 7
    return out


def offsets_by_weight(d=D):
    bins = [[] for _ in range(d + 1)]
    for v in itertools.product((-1, 0, 1), repeat=d):
        w = sum(1 for t in v if t != 0)
        bins[w].append(v)
    return [np.asarray(b, dtype=np.int64).reshape(-1, d) for b in bins]


OFFS = offsets_by_weight()
ALL_OFFS = np.concatenate(OFFS, axis=0)
ALL_KW = np.concatenate([np.full(len(OFFS[w]), C1 ** w) for w in range(D + 1)])


def shell_counts(points, d=D):
    pts = np.asarray(points, dtype=np.int64)
    ngrid = 7 ** d
    p7 = pow7(d)
    counts = np.zeros((d + 1, ngrid), dtype=np.int64)
    for k in range(d + 1):
        offs = OFFS[k]
        if len(offs) == 0:
            continue
        x = (pts[:, None, :] + offs[None, :, :]) % 7
        idx = (x * p7[None, None, :]).sum(axis=2).ravel()
        counts[k] += np.bincount(idx, minlength=ngrid)
    assert counts.max() < 65536
    return counts.astype(np.uint16)


def phi_from_counts(counts, c1=C1, d=D):
    w = np.array([float(c1) ** k for k in range(d + 1)], dtype=np.float64)
    phi = np.zeros(counts.shape[1], dtype=np.float64)
    for k in range(d + 1):
        phi += counts[k].astype(np.float64) * w[k]
    return phi


def reconstruct(points, d=D):
    C = shell_counts(points, d)
    m = C.sum(axis=0, dtype=np.int64).astype(np.uint16)
    phi = phi_from_counts(C, d=d)
    return C, m, phi


def apply_kernel(arr, kernel, d=D, axes_shape=None):
    """Cyclic tensor convolution of arr (flat length 7^d) with 1-D kernel
    dict delta->weight, applied along all d axes."""
    a = arr.reshape((7,) * d).astype(np.float64)
    out = np.zeros_like(a)
    for delta, w in kernel.items():
        if delta == 0:
            out += w * a
        else:
            out += w * np.roll(a, delta, axis=0)
    # apply remaining axes: roll along each axis separately is cleaner
    # (re-do fully axis by axis below)
    res = a.copy()
    for ax in range(d):
        tmp = np.zeros_like(res)
        for delta, w in kernel.items():
            if delta == 0:
                tmp += w * res
            else:
                tmp += w * np.roll(res, delta, axis=ax)
        res = tmp
    return res.ravel()


def G_field_from_occ(occ, c1=C1, d=D):
    """G = W * 1_I = (K*K) * occupancy, W_1(0)=1+2c1^2, W_1(±1)=2c1,
    W_1(±2)=c1^2."""
    w1 = 2.0 * c1
    w2 = c1 * c1
    w0 = 1.0 + 2.0 * w2
    kernel = {0: w0, 1: w1, -1: w1, 2: w2, -2: w2}
    return apply_kernel(np.asarray(occ, dtype=np.float64), kernel, d=d)


def G_field_from_phi(phi, d=D):
    """G = K * Phi (same as W * occupancy)."""
    kernel = {0: 1.0, 1: C1, -1: C1}
    return apply_kernel(np.asarray(phi, dtype=np.float64), kernel, d=d)


# ---------------- independent exact verification (two methods) -----------
def verify_direct(points, d=D):
    pts = np.asarray(points, dtype=np.int64)
    n = len(pts)
    if pts.ndim != 2 or pts.shape[1] != d:
        return {"ok": False, "reason": "bad shape"}
    if pts.min() < 0 or pts.max() > 6:
        return {"ok": False, "reason": "coord range"}
    if len(set(map(tuple, pts.tolist()))) != n:
        return {"ok": False, "reason": "duplicate points"}
    conflicts = 0
    first = []
    block = 256
    for i0 in range(0, n, block):
        a = pts[i0:i0 + block]
        close = np.ones((len(a), n), dtype=bool)
        for j in range(d):
            diff = np.abs(a[:, None, j] - pts[None, :, j])
            cd = np.minimum(diff, 7 - diff)
            close &= (cd <= 1)
        rows = np.arange(i0, i0 + len(a))
        close[np.arange(len(a)), rows] = False
        c = int(close.sum())
        conflicts += c
        if c and not first:
            ii, jj = np.nonzero(close)
            first = [(int(i0 + ii[t]), int(jj[t])) for t in range(min(3, len(ii)))]
    return {"ok": conflicts == 0, "conflicts": conflicts, "M": n,
            "first_conflict_pairs": first}


def verify_bitmask(points, d=D):
    pts = np.asarray(points, dtype=np.int64)
    n = len(pts)
    if pts.ndim != 2 or pts.shape[1] != d or n == 0:
        return {"ok": False, "reason": "bad shape"}
    if pts.min() < 0 or pts.max() > 6:
        return {"ok": False, "reason": "coord range"}
    p7 = [7 ** j for j in range(d)]
    flats = [sum(int(row[j]) * p7[j] for j in range(d)) for row in pts.tolist()]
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
