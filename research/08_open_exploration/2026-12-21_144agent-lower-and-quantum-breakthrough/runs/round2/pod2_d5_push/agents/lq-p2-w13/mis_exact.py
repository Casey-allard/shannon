#!/usr/bin/env python3
"""Exact maximum-independent-set branch-and-bound engine for C7^5 and induced
exchange pools, using Python big-int bitsets and greedy clique-cover bounds.

Graph: vertices Z_7^5 = 0..16806; two distinct vertices are adjacent
(confusable) iff every coordinate differs by -1, 0 or +1 mod 7.  Independent
set <=> discrete zero-conflict code in C7^5.

Algorithm: maximum independent set branch-and-bound on the original sparse
graph.  The upper bound at each node is a greedy clique cover of the induced
candidate set (equivalently a greedy coloring of the complement graph), with
vertices ordered by the color classes and branched in reverse color order
(Tomita-style).  All set operations are Python int bitmasks (16807 bits max).

Also provides exchange-pool construction around the d5 seed, exact verification
(bitmask + direct pairwise), and a compact seed-exchange branch-and-bound.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

D = 5
N = 7 ** D
OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))
OFFSETS5 = OFFSETS


def encode(p):
    idx = 0
    for x in p:
        idx = idx * 7 + int(x)
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def cyc_dist(a, b):
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflicting(u, v):
    return all(cyc_dist(a, b) <= 1 for a, b in zip(u, v))


def load_points_txt(path, d=D):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = tuple(int(t) for t in s.replace(",", " ").split())
            if len(vals) != d:
                raise ValueError(f"bad line: {s[:80]}")
            pts.append(vals)
    return pts


def verify_independent(pts, d=D):
    """Two independent exact checks: big-int closed-neighborhood bitmask and
    direct pairwise cyclic Chebyshev test."""
    n = len(pts)
    res = {"n": n, "ok": False, "bitmask_ok": False, "pair_ok": False}
    if len(set(pts)) != n:
        res["reason"] = "duplicate points"
        return res
    for p in pts:
        if len(p) != d or any((not isinstance(x, int)) or x < 0 or x > 6 for x in p):
            res["reason"] = "bad coordinate"
            return res
    encs = [encode(p) for p in pts]
    mask = 0
    for e in encs:
        mask |= 1 << e
    ok = True
    for p, e in zip(pts, encs):
        nm = 0
        for off in OFFSETS5:
            q = tuple((p[k] + off[k]) % 7 for k in range(5))
            nm |= 1 << encode(q)
        if (nm & mask) != (1 << e):
            res["reason"] = f"bitmask conflict at {p}"
            ok = False
            break
    res["bitmask_ok"] = ok
    if not ok:
        return res
    # direct pairwise (numpy vectorized if available)
    try:
        import numpy as np
        A = np.array(pts, dtype=np.int16)
        for i in range(n - 1):
            diff = np.abs(A[i + 1:] - A[i])
            cyc = np.minimum(diff, 7 - diff)
            bad = (cyc <= 1).all(axis=1)
            if bad.any():
                j = i + 1 + int(np.nonzero(bad)[0][0])
                res["reason"] = f"pair conflict {i},{j}"
                return res
        res["pair_ok"] = True
    except Exception:  # pragma: no cover
        for i in range(n):
            for j in range(i + 1, n):
                if conflicting(pts[i], pts[j]):
                    res["reason"] = f"pair conflict {i},{j}"
                    return res
        res["pair_ok"] = True
    res["ok"] = bool(res["bitmask_ok"] and res["pair_ok"])
    res["reason"] = "ok" if res["ok"] else "failed"
    return res


def closed_masks_from_coords(verts):
    """Adjacency bitmasks (open neighbours, excluding self) for an arbitrary
    vertex subset of Z7^5 (local indices)."""
    pos = {encode(p): i for i, p in enumerate(verts)}
    adj = [0] * len(verts)
    for i, p in enumerate(verts):
        m = 0
        for off in OFFSETS5:
            q = ((p[0] + off[0]) % 7, (p[1] + off[1]) % 7,
                 (p[2] + off[2]) % 7, (p[3] + off[3]) % 7,
                 (p[4] + off[4]) % 7)
            j = pos.get(encode(q))
            if j is not None and j != i:
                m |= 1 << j
        adj[i] = m
    return adj


def full_adjacency():
    """Open adjacency bitmasks for all 16807 vertices of C7^5 (indices =
    encode(coords)).  ~35 MB; build time ~2-4 s."""
    adj = [0] * N
    for i in range(N):
        p = decode(i)
        m = 0
        for off in OFFSETS5:
            q = ((p[0] + off[0]) % 7, (p[1] + off[1]) % 7,
                 (p[2] + off[2]) % 7, (p[3] + off[3]) % 7,
                 (p[4] + off[4]) % 7)
            m |= 1 << encode(q)
        adj[i] = m & ~(1 << i)
    return adj


def build_exchange_pool(seed_pts, K):
    """Pool = seed vertices + all outside vertices having <= K conflicts with
    the seed.  Returns vertices (seed first), conflict sets of outside vertices
    (indices into seed), adjacency bitmasks (open, local indices), seed_mask."""
    seed_enc = [encode(p) for p in seed_pts]
    seed_set = set(seed_enc)
    conflict_map = {}
    for si, p in enumerate(seed_pts):
        for off in OFFSETS5:
            q = ((p[0] + off[0]) % 7, (p[1] + off[1]) % 7,
                 (p[2] + off[2]) % 7, (p[3] + off[3]) % 7,
                 (p[4] + off[4]) % 7)
            qi = encode(q)
            if qi in seed_set:
                continue
            lst = conflict_map.get(qi)
            if lst is None:
                conflict_map[qi] = [si]
            else:
                lst.append(si)
    outside = sorted(qi for qi, lst in conflict_map.items() if len(lst) <= K)
    verts = list(seed_pts) + [decode(qi) for qi in outside]
    conf = [conflict_map[qi] for qi in outside]
    adj = closed_masks_from_coords(verts)
    return {"verts": verts, "outside_enc": outside, "conflict_sets": conf,
            "adj": adj, "n": len(verts), "n_seed": len(seed_pts),
            "seed_mask": (1 << len(seed_pts)) - 1, "K": K}


def relabel_by_degree(verts, adj, descending=True):
    deg = [a.bit_count() for a in adj]
    perm = sorted(range(len(verts)), key=lambda i: (-deg[i], i) if descending else (deg[i], i))
    inv = [0] * len(verts)
    for new, old in enumerate(perm):
        inv[old] = new
    new_verts = [verts[old] for old in perm]
    new_adj = [0] * len(verts)
    for new, old in enumerate(perm):
        m = adj[old]
        nm = 0
        while m:
            b = m & -m
            o = b.bit_length() - 1
            m ^= b
            nm |= 1 << inv[o]
        new_adj[new] = nm
    return new_verts, new_adj, perm, inv


def greedy_clique_cover(P, adj):
    """Greedy clique cover of G[P] (vertices = bits set in P).

    Returns (order, bounds): order is the vertex sequence in color-class order;
    bounds[i] is the number of cliques (colors) covering order[0..i], hence a
    valid upper bound on any independent subset of that prefix.
    """
    order = []
    bounds = []
    U = P
    color = 0
    while U:
        color += 1
        Q = U
        while Q:
            b = Q & -Q
            v = b.bit_length() - 1
            Q ^= b
            U ^= b
            order.append(v)
            bounds.append(color)
            Q &= adj[v]
    return order, bounds


class ExactMIS:
    """Tomita-style exact MIS branch-and-bound with greedy clique-cover bounds."""

    def __init__(self, n, adj, time_limit=None, node_limit=None,
                 initial=None, verbose=False):
        self.n = n
        self.adj = adj
        self.time_limit = time_limit
        self.node_limit = node_limit
        self.best_size = 0
        self.best_set = []
        self.nodes = 0
        self.start = time.time()
        self.deadline = None if time_limit is None else self.start + time_limit
        self.timed_out = False
        self.node_limited = False
        self.verbose = verbose
        self.root_bound = None
        self.incumbent_source = "none"
        if initial is not None:
            self.best_set = list(initial)
            self.best_size = len(self.best_set)
            self.incumbent_source = "given"
        self._tick = 0

    def _check_abort(self):
        if self.deadline is not None and time.time() > self.deadline:
            self.timed_out = True
            return True
        if self.node_limit is not None and self.nodes >= self.node_limit:
            self.node_limited = True
            return True
        return False

    def solve(self, candidate_mask=None):
        """Return (best_size, best_set, report).  If aborted by time/node limit
        the incumbent is valid but optimality is NOT proved."""
        adj = self.adj
        if candidate_mask is None:
            P = (1 << self.n) - 1
        else:
            P = candidate_mask
        # greedy initial incumbent if none given: greedy MIS from low-degree
        if self.best_size == 0 and P:
            self.best_set = self._greedy_mis(P)
            self.best_size = len(self.best_set)
            self.incumbent_source = "greedy"
        order, bounds = greedy_clique_cover(P, adj)
        self.root_bound = bounds[-1] if bounds else 0
        if self.best_size >= self.root_bound:
            return self.best_size, list(self.best_set), self.report()
        self._cur = []
        self._expand(P, 0)
        return self.best_size, list(self.best_set), self.report()

    def _greedy_mis(self, P):
        adj = self.adj
        res = []
        while P:
            # choose min-degree vertex in P (approximated by lowest bit for speed)
            b = P & -P
            v = b.bit_length() - 1
            res.append(v)
            P &= ~(adj[v] | b)
        return res

    def _expand(self, P, size):
        self.nodes += 1
        self._tick += 1
        if (self._tick & 1023) == 0 and self._check_abort():
            return
        if not P:
            if size > self.best_size:
                self.best_size = size
                self.best_set = list(self._cur)
            return
        if size + P.bit_count() <= self.best_size:
            return
        order, bounds = greedy_clique_cover(P, self.adj)
        adj = self.adj
        cur = self._cur
        for i in range(len(order) - 1, -1, -1):
            if self.timed_out or self.node_limited:
                return
            if size + bounds[i] <= self.best_size:
                return
            if (self._tick & 255) == 0 and self._check_abort():
                return
            v = order[i]
            bit = 1 << v
            if not (P & bit):
                continue
            cur.append(v)
            np = P & ~(adj[v] | bit)
            self._expand(np, size + 1)
            cur.pop()
            if self.timed_out or self.node_limited:
                return
            P &= ~bit
            if size + P.bit_count() <= self.best_size:
                return

    def report(self):
        return {"nodes": self.nodes, "best_size": self.best_size,
                "root_upper_bound": self.root_bound,
                "complete": not (self.timed_out or self.node_limited),
                "timed_out": self.timed_out,
                "node_limited": self.node_limited,
                "elapsed_s": round(time.time() - self.start, 3),
                "time_limit": self.time_limit,
                "node_limit": self.node_limit,
                "incumbent_source": self.incumbent_source}


def solve_pool_report(verts, adj, initial_vertices=None, time_limit=None,
                      node_limit=None, relabel=True):
    """Convenience wrapper: optionally relabel by descending degree, solve, map
    best local indices back to original vertex indices and coordinates."""
    n = len(verts)
    orig_verts = list(verts)
    orig_adj = list(adj)
    init_orig = None
    if initial_vertices is not None:
        init_orig = list(initial_vertices)
    if relabel:
        Rverts, Radj, perm, inv = relabel_by_degree(orig_verts, orig_adj, True)
        init_local = [inv[i] for i in init_orig] if init_orig is not None else None
        solver = ExactMIS(n, Radj, time_limit=time_limit, node_limit=node_limit,
                          initial=init_local)
        best_size, best_local, rep = solver.solve()
        best_orig = sorted(perm[i] for i in best_local)
        rep["relabeled"] = True
    else:
        solver = ExactMIS(n, orig_adj, time_limit=time_limit,
                          node_limit=node_limit, initial=init_orig)
        best_size, best_orig, rep = solver.solve()
        rep["relabeled"] = False
    rep["best_size"] = best_size
    rep["best_vertices"] = best_orig
    rep["best_coords"] = [list(orig_verts[i]) for i in best_orig]
    return rep


if __name__ == "__main__":
    # tiny self-check / CLI
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", default=None)
    ap.add_argument("--K", type=int, default=3)
    ap.add_argument("--time", type=float, default=10.0)
    args = ap.parse_args()
    if args.seed:
        pts = load_points_txt(args.seed)
        pool = build_exchange_pool(pts, args.K)
        print("pool", {k: pool[k] for k in ("n", "n_seed", "K")})
        rep = solve_pool_report(pool["verts"], pool["adj"],
                                initial_vertices=list(range(pool["n_seed"])),
                                time_limit=args.time)
        print({k: rep[k] for k in rep if k not in ("best_coords",)})
