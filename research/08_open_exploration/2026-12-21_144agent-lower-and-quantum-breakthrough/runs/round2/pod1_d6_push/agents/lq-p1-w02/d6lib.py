"""Exact d=6 (Z_7^6) utilities for independent-set / king-packing LNS.

Grid size N = 7^6 = 117649; closed Chebyshev ball size 3^6 = 729.
No external packages besides numpy are used. All certification logic lives in
verify_witness.py (independent two-method exact checker) and the shared Pod-6
verifier.
"""
import hashlib
import itertools
import json
import os

import numpy as np

D = 6
BASE = 7
N = BASE ** D  # 117649
BALL = 3 ** D  # 729
POW7 = [BASE ** (D - 1 - j) for j in range(D)]


def encode(coords):
    v = 0
    for c in coords:
        v = v * BASE + c
    return v


def decode(idx):
    cs = [0] * D
    for j in range(D - 1, -1, -1):
        cs[j] = idx % BASE
        idx //= BASE
    return tuple(cs)


def decode_many(ids):
    out = np.empty((len(ids), D), dtype=np.int8)
    t = np.array(ids, dtype=np.int64)
    for j in range(D - 1, -1, -1):
        out[:, j] = t % BASE
        t //= BASE
    return out


def load_witness_points(path):
    """Accepts WITNESS_FORMAT discrete_z7 JSON or whitespace coordinate txt."""
    with open(path, "rb") as f:
        raw = f.read()
    if path.lower().endswith(".json"):
        obj = json.loads(raw.decode("utf-8"))
        pts = obj["points"]
        return pts, obj, hashlib.sha256(raw).hexdigest()
    pts = []
    for line in raw.decode("utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append([int(x) for x in s.split()])
    return pts, None, hashlib.sha256(raw).hexdigest()


def save_witness(path, pts, witness_id, method, notes, claimed_M=None):
    pts = sorted(tuple(int(c) for c in p) for p in pts)
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": len(pts) if claimed_M is None else claimed_M,
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w02",
            "method": method,
        },
        "notes": notes,
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, sort_keys=False)
        f.write("\n")
    return obj


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def digit_table():
    dt = np.empty((N, D), dtype=np.int8)
    t = np.arange(N, dtype=np.int64)
    for j in range(D - 1, -1, -1):
        dt[:, j] = t % BASE
        t //= BASE
    return dt


def delta_table():
    return np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int8)


_DT = None
_DELTAS = None


def get_dt():
    global _DT, _DELTAS
    if _DT is None:
        _DT = digit_table()
        _DELTAS = delta_table()
    return _DT, _DELTAS


def ball_indices(pt_digits):
    """All 729 grid indices in the closed Chebyshev ball of point digits."""
    dt, deltas = get_dt()
    shifted = (pt_digits[None, :].astype(np.int16) + deltas) % BASE
    enc = shifted.astype(np.int64) @ np.array(POW7, dtype=np.int64)
    return enc.astype(np.int32)


def ball_indices_id(v):
    dt, _ = get_dt()
    return ball_indices(dt[v])


def build_covers(ids):
    """covers[v] = M-bit bitmask (nw uint64 words) of selected local indices
    whose closed ball contains v."""
    M = len(ids)
    nw = (M + 63) // 64
    dt, _ = get_dt()
    covers = np.zeros((N, nw), dtype=np.uint64)
    for i, p in enumerate(ids):
        b = ball_indices(dt[int(p)])
        covers[b, i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return covers


def cover_counts(covers):
    cnt = np.zeros(N, dtype=np.int16)
    nw = covers.shape[1]
    for w in range(nw):
        c = np.zeros(N, dtype=np.uint16)
        x = covers[:, w]
        # popcount via 16-bit chunks
        v = x.copy()
        v = v - ((v >> np.uint64(1)) & np.uint64(0x5555555555555555))
        v = (v & np.uint64(0x3333333333333333)) + ((v >> np.uint64(2)) & np.uint64(0x3333333333333333))
        v = (v + (v >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
        v = (v * np.uint64(0x0101010101010101)) >> np.uint64(56)
        c += v.astype(np.uint16)
        cnt += c.astype(np.int16)
    return cnt


def group_covers(covers):
    """Return dict Rint -> count of vertices with exact cover Rint, and
    optionally per-R vertex lists are not stored (recompute when needed)."""
    nw = covers.shape[1]
    # structured view for fast unique
    void_dt = np.dtype((np.void, covers.dtype.itemsize * nw))
    arr = covers.view(void_dt).ravel()
    uniq, counts = np.unique(arr, return_counts=True)
    u = uniq.view(np.uint64).reshape(-1, nw)
    d = {}
    for i in range(len(uniq)):
        key = 0
        row = u[i]
        for w in range(nw):
            key |= int(row[w]) << (64 * w)
        d[key] = int(counts[i])
    return d


def freed_mask(covers, Rint, nw):
    rw = np.frombuffer(int(Rint).to_bytes(8 * nw, "little"), dtype=np.uint64)
    ok = np.ones(N, dtype=bool)
    for w in range(nw):
        ok &= (covers[:, w] & ~rw[w]) == 0
    return np.flatnonzero(ok).astype(np.int32)


_BALLS = None


def get_balls():
    """Cached full ball table (N x 729 int32), built by build_balls.py."""
    global _BALLS
    if _BALLS is None:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs", "balls_d6_int32.npy")
        if os.path.exists(path):
            _BALLS = np.load(path, mmap_mode="r")
        else:
            _BALLS = False
    return _BALLS


def freed_structure(F, balls_cache=None):
    """Local index lookup and conflict bitmasks for freed pool F (global ids).
    Each vertex's closed ball intersection with F gives its conflict mask."""
    balls = get_balls() if balls_cache is None else balls_cache
    dt, _ = get_dt()
    n = len(F)
    loc = np.full(N, -1, dtype=np.int32)
    loc[np.asarray(F, dtype=np.int64)] = np.arange(n, dtype=np.int32)
    conflict = [0] * n
    for i, v in enumerate(F):
        b = ball_indices(dt[int(v)]) if not isinstance(balls, np.ndarray) else balls[int(v)]
        mapped = loc[b]
        idx = np.flatnonzero(mapped >= 0)
        m = 0
        for j in mapped[idx]:
            jj = int(j)
            if jj != i:
                m |= 1 << jj
        conflict[i] = m
    return loc, conflict


def max_indep(conflict, n, node_limit=None):
    """Exact maximum independent set via bitset branch-and-bound on complement.
    Returns (size, chosen_mask, nodes, aborted)."""
    full = (1 << n) - 1
    adj = [full & ~conflict[i] & ~(1 << i) for i in range(n)]
    best = [0, 0]
    nodes = [0]
    aborted = [False]

    def color_sort(P):
        order = []
        colour = 0
        rem = P
        while rem:
            colour += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail &= ~lsb
                avail &= ~adj[v]
                rem &= ~lsb
                order.append((v, colour))
        return order

    def expand(P, size, cur):
        if aborted[0]:
            return
        nodes[0] += 1
        if node_limit is not None and nodes[0] > node_limit:
            aborted[0] = True
            return
        order = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            v, colour = order[idx]
            if size + colour <= best[0]:
                return
            bit = 1 << v
            newP = P & adj[v]
            if newP:
                expand(newP, size + 1, cur | bit)
            else:
                if size + 1 > best[0]:
                    best[0] = size + 1
                    best[1] = cur | bit
            P &= ~bit
            if aborted[0]:
                return

    if n == 0:
        return 0, 0, 0, False
    expand(full, 0, 0)
    return best[0], best[1], nodes[0], aborted[0]


def enum_max_indep(conflict, n, target, limit=100000):
    full = (1 << n) - 1
    adj = [full & ~conflict[i] & ~(1 << i) for i in range(n)]
    results = []

    def color_sort(P):
        order = []
        colour = 0
        rem = P
        while rem:
            colour += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail &= ~lsb
                avail &= ~adj[v]
                rem &= ~lsb
                order.append((v, colour))
        return order

    def expand(P, size, cur):
        if len(results) >= limit:
            return
        order = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            v, colour = order[idx]
            if size + colour < target:
                return
            bit = 1 << v
            ns = size + 1
            if ns == target:
                results.append(cur | bit)
            else:
                newP = P & adj[v]
                if newP:
                    expand(newP, ns, cur | bit)
            P &= ~bit
            if len(results) >= limit:
                return

    if target == 0:
        return [0]
    expand(full, 0, 0)
    return results
