"""Fast exact state tools for 367-point independent sets in Z_7^5.

Covers are stored as big-int bitmasks over the M selected points (M=367 -> 6
uint64 words).  This lets us compute F_R = {v : cover(v) subset R} for any
destroy set R with a handful of vectorised operations.
"""
import itertools

import numpy as np

import d5lib as L


def build_covers(ids, balls):
    """covers[v] is a bitmask (nw uint64 words) of selected local indices
    whose ball contains v."""
    M = len(ids)
    nw = (M + 63) // 64
    covers = np.zeros((L.N, nw), dtype=np.uint64)
    for i, p in enumerate(ids):
        covers[balls[p], i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return covers


def group_covers(covers):
    """dict Rint -> list of vertices whose exact cover set is Rint (M-bit int)."""
    nw = covers.shape[1]
    d = {}
    for v in range(L.N):
        row = covers[v]
        key = 0
        for w in range(nw):
            key |= int(row[w]) << (64 * w)
        d.setdefault(key, []).append(v)
    return d


def covers_to_ints(covers):
    nw = covers.shape[1]
    out = np.zeros(L.N, dtype=object)
    # not used for performance-critical paths
    return out


def freed_mask(covers, Rint, nw):
    rw = np.frombuffer(int(Rint).to_bytes(8 * nw, "little"), dtype=np.uint64)
    ok = np.ones(L.N, dtype=bool)
    for w in range(nw):
        ok &= (covers[:, w] & ~rw[w]) == 0
    return np.flatnonzero(ok).astype(np.int32)


def freed_structure(F, balls):
    """Return local-index lookup array and conflict bitmasks for F."""
    n = len(F)
    loc = np.full(L.N, -1, dtype=np.int32)
    loc[F] = np.arange(n, dtype=np.int32)
    mapped = loc[balls[F]]  # (n, 243)
    conflict = [0] * n
    for i in range(n):
        row = mapped[i]
        m = 0
        for j in row:
            jj = int(j)
            if jj >= 0 and jj != i:
                m |= 1 << jj
        conflict[i] = m
    return loc, conflict


def max_indep(conflict, n, node_limit=None):
    """Exact maximum independent set (max clique on complement) with bitsets."""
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
    """Enumerate all independent sets of size target. Returns list of bitmasks."""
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


def mask_to_indices(mask, n):
    return [i for i in range(n) if mask >> i & 1]
