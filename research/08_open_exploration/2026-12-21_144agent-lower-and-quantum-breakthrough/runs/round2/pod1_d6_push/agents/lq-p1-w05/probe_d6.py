"""Shared d=6 release-repack utilities (Round 2, lq-p1-w05)."""
import itertools
import json
import os
import sys
import time


def load_points(path):
    with open(path) as f:
        j = json.load(f)
    return [tuple(int(x) for x in p) for p in j["points"]]


def cdist(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def conflicts(p, q):
    return all(cdist(a, b) <= 1 for a, b in zip(p, q))


def vid_to_pt(idx, d=6):
    out = []
    for _ in range(d):
        out.append(idx % 7)
        idx //= 7
    return tuple(reversed(out))


def pt_to_vid(p, d=6):
    idx = 0
    for a in p:
        idx = idx * 7 + a
    return idx


def build_cov(points, d=6):
    """Return cov[v] = list of seed indices conflicting with vertex v (base-7 id)."""
    V = 7 ** d
    cov = [[] for _ in range(V)]
    offsets = list(itertools.product((-1, 0, 1), repeat=d))
    # precompute per-coordinate lookup tables for speed
    for i, p in enumerate(points):
        # iterate offset tuples
        for off in offsets:
            q = tuple((p[k] + off[k]) % 7 for k in range(d))
            cov[pt_to_vid(q, d)].append(i)
    return cov


def make_mis_solver(coords, time_limit=60.0, node_limit=None):
    """Exact maximum independent set in conflict graph on coords via
    branch-and-bound (max clique on compatibility graph).
    Returns (best_size, best_coords, timed_out)."""
    m = len(coords)
    adj = [0] * m
    for a in range(m):
        pa = coords[a]
        for b in range(a + 1, m):
            if not conflicts(pa, coords[b]):
                adj[a] |= 1 << b
                adj[b] |= 1 << a
    best = [0]
    best_set = [0]
    t0 = time.time()
    timed = [False]
    nodes = [0]

    def color_sort(P):
        order = []
        colors = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored &= ~b
                avail &= ~b
                avail &= ~adj[v]
        return order, colors

    sys.setrecursionlimit(100000)

    def expand(P, size, chosen):
        if timed[0]:
            return
        nodes[0] += 1
        if (nodes[0] & 1023) == 0:
            if time.time() - t0 > time_limit:
                timed[0] = True
                return
            if node_limit is not None and nodes[0] > node_limit:
                timed[0] = True
                return
        if not P:
            if size > best[0]:
                best[0] = size
                best_set[0] = chosen
            return
        order, colors = color_sort(P)
        for k in range(len(order) - 1, -1, -1):
            if size + colors[k] <= best[0]:
                return
            v = order[k]
            b = 1 << v
            newP = P & adj[v] & ~b
            if newP:
                expand(newP, size + 1, chosen | b)
            else:
                if size + 1 > best[0]:
                    best[0] = size + 1
                    best_set[0] = chosen | b
            P &= ~b
            if timed[0]:
                return

    expand((1 << m) - 1, 0, 0)
    chosen = [coords[i] for i in range(m) if (best_set[0] >> i) & 1]
    return best[0], chosen, timed[0]


def greedy_bounds(coords):
    """greedy independent lower bound and greedy clique-cover upper bound."""
    m = len(coords)
    if m == 0:
        return 0, 0
    compat = [0] * m
    conflict = [0] * m
    for a in range(m):
        for b in range(a + 1, m):
            if conflicts(coords[a], coords[b]):
                conflict[a] |= 1 << b
                conflict[b] |= 1 << a
            else:
                compat[a] |= 1 << b
                compat[b] |= 1 << a
    # greedy independent set in conflict graph: pick vertex, remove conflict neighbors
    P = (1 << m) - 1
    lb = 0
    while P:
        b = P & -P
        v = b.bit_length() - 1
        lb += 1
        P &= ~(b | conflict[v])
    # greedy clique cover of conflict graph = greedy coloring of compat graph
    uncolored = (1 << m) - 1
    colors = 0
    while uncolored:
        colors += 1
        avail = uncolored
        while avail:
            b = avail & -avail
            v = b.bit_length() - 1
            uncolored &= ~b
            avail &= ~b
            avail &= ~compat[v]
    return lb, colors


def build_nbrs_np(points, d=6):
    """Return (nbrs, cov): nbrs[i] = int32 array of 3^d vertex ids conflicting
    with point i; cov[v] = list of seed indices conflicting with vertex v."""
    import numpy as np, itertools
    P = np.array(points, dtype=np.int16)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
    W = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)
    nbrs = np.empty((len(points), 3 ** d), dtype=np.int32)
    for i in range(len(points)):
        q = (P[i][None, :] + offs) % 7
        nbrs[i] = q.astype(np.int32) @ W
    V = 7 ** d
    cov = [[] for _ in range(V)]
    for i in range(len(points)):
        for vid in nbrs[i].tolist():
            cov[vid].append(i)
    return nbrs, cov


def covmask_from_cov(cov):
    masks = []
    for c in cov:
        m = 0
        for i in c:
            m |= 1 << i
        masks.append(m)
    return masks
