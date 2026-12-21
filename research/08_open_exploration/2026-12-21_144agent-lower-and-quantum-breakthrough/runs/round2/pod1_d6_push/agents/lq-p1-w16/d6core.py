"""Shared exact utilities for Round-2 d=6 M=1120 push (grid Z_7^6, 117,649 sites)."""
import json
import math
import hashlib
import numpy as np

D = 6
N = 7
SIZE = N ** D
POW_DESC = (N ** np.arange(D - 1, -1, -1, dtype=np.int64))
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def enc(points):
    return (np.asarray(points, dtype=np.int64) * POW_DESC).sum(axis=1)


def dec(idx):
    idx = np.asarray(idx, dtype=np.int64).copy()
    out = np.zeros((idx.shape[0], D), dtype=np.int64)
    for j in range(D - 1, -1, -1):
        out[:, j] = idx % N
        idx //= N
    return out


def load_witness(path):
    with open(path) as f:
        obj = json.load(f)
    return np.array(obj["points"], dtype=np.int64), obj


def offsets():
    return np.array(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int64)] * D),
                                indexing="ij")).reshape(D, -1).T


def sparse_counts(points, offs=None, B=512):
    if offs is None:
        offs = offsets()
    counts = np.zeros(SIZE, dtype=np.int64)
    for s in range(0, len(points), B):
        chunk = points[s:s + B]
        nb = (chunk[:, None, :] + offs[None, :, :]) % N
        idx = (nb * POW_DESC[None, None, :]).sum(axis=2).ravel()
        counts += np.bincount(idx, minlength=SIZE).astype(np.int64)
    return counts


def direct_conflicts(points):
    M = len(points)
    conflicts = 0
    first = None
    for s in range(0, M, 256):
        chunk = points[s:s + 256]
        diff = np.abs(chunk[:, None, :] - points[None, :, :])
        diff = np.minimum(diff, N - diff)
        bad = (diff <= 1).all(axis=2)
        rows = np.arange(len(chunk))
        bad[rows, s + rows] = False
        c = int(bad.sum())
        conflicts += c
        if c and first is None:
            ii, jj = np.nonzero(bad)
            first = [int(s + ii[0]), int(jj[0])]
    return conflicts, first


def build_csr(points, counts=None, offs=None):
    """Return (counts, starts, ids): ids[starts[x]:starts[x+1]] = seed ids conflicting x."""
    M = len(points)
    if counts is None:
        counts = sparse_counts(points, offs)
    if offs is None:
        offs = offsets()
    K = len(offs)
    idx_all = np.empty((M, K), dtype=np.int64)
    for s in range(0, M, 256):
        chunk = points[s:s + 256]
        nb = (chunk[:, None, :] + offs[None, :, :]) % N
        idx_all[s:s + len(chunk)] = (nb * POW_DESC[None, None, :]).sum(axis=2)
    p_ids = np.repeat(np.arange(M, dtype=np.int32), K)
    x_flat = idx_all.ravel()
    order = np.argsort(x_flat, kind="stable")
    xs = x_flat[order]
    ids = p_ids[order]
    starts = np.zeros(SIZE + 1, dtype=np.int64)
    np.cumsum(counts, out=starts[1:])
    assert np.array_equal(xs, np.repeat(np.arange(SIZE, dtype=np.int64), counts))
    return counts, starts, ids


def key_of_site(x, starts, ids):
    return tuple(int(v) for v in ids[starts[x]:starts[x + 1]])


def compatible_sites(a, b):
    """a, b are flat site indices; True iff not conflicting."""
    if a == b:
        return False
    ca, cb = dec(np.array([a, b]))
    diff = np.abs(ca - cb)
    diff = np.minimum(diff, N - diff)
    return not bool((diff <= 1).all())


def conflict_matrix(sites):
    coords = dec(np.asarray(sites, dtype=np.int64))
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    diff = np.minimum(diff, N - diff)
    bad = (diff <= 1).all(axis=2)
    np.fill_diagonal(bad, False)
    return bad


def mis_exact(sites, want_solution=True):
    """Exact maximum independent set on the conflict graph induced by `sites`.

    Returns (size, selected_site_list).  Branch-and-bound with bitsets.
    """
    n = len(sites)
    if n == 0:
        return 0, []
    bad = conflict_matrix(sites)
    adj = [0] * n
    for i in range(n):
        m = 0
        row = bad[i]
        for j in np.nonzero(row)[0]:
            m |= (1 << int(j))
        adj[i] = m
    best = [0, 0]

    def expand(P, chosen, cnt):
        if cnt + P.bit_count() <= best[0]:
            return
        if P == 0:
            if cnt > best[0]:
                best[0] = cnt
                best[1] = chosen
            return
        # pick vertex of max degree within P
        pp = P
        v = -1
        bd = -1
        while pp:
            lsb = pp & -pp
            u = lsb.bit_length() - 1
            deg = (adj[u] & P).bit_count()
            if deg > bd:
                bd = deg
                v = u
            pp ^= lsb
        # include v
        expand(P & ~adj[v] & ~(1 << v), chosen | (1 << v), cnt + 1)
        # exclude v
        expand(P & ~(1 << v), chosen, cnt)

    expand((1 << n) - 1, 0, 0)
    sel = []
    m = best[1]
    i = 0
    while m:
        if m & 1:
            sel.append(int(sites[i]))
        m >>= 1
        i += 1
    return int(best[0]), sel


def verify_independent(points):
    """Exact two-method check for point array (M,D). Returns dict."""
    M = len(points)
    pts = np.asarray(points, dtype=np.int64)
    assert pts.ndim == 2 and pts.shape[1] == D
    assert pts.min() >= 0 and pts.max() <= N - 1
    assert len(np.unique(pts, axis=0)) == M
    counts = sparse_counts(pts)
    codes = enc(pts)
    at = counts[codes]
    conflictsA = int((at - 1).sum())
    confB, firstB = direct_conflicts(pts)
    return {
        "valid": bool(conflictsA == 0 and confB == 0),
        "M": int(M),
        "conflicts_method_A_sparse_counts": conflictsA,
        "conflicts_method_B_direct_chebyshev": confB,
        "first_conflicting_pair": firstB,
        "min_count_at_points": int(at.min()),
        "max_count_at_points": int(at.max()),
    }


def save_witness(points, M, method, notes, version="v1", extra_source=None):
    pts = np.asarray(points, dtype=np.int64)
    assert len(pts) == M
    src = {"pod": "pod1_d6_push", "agent": "lq-p1-w16", "method": method}
    if extra_source:
        src.update(extra_source)
    obj = {
        "witness_id": "pod1-lq-p1-w16-d6-M%d-%s" % (M, version),
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": int(M),
        "points": [[int(v) for v in row] for row in pts],
        "source": src,
        "notes": notes,
    }
    path = "witness_d6_M%d_%s.json" % (M, version)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
    with open(path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    with open(path + ".sha256", "w") as f:
        f.write("%s  %s\n" % (sha, path))
    return path, sha, obj
