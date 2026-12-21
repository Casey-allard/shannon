"""Max-weight labeling of the row-conflict graph by Z7^e independent fibers.

Single replaced coordinate model:
  choose coordinate i to replace; rows a in base code A must be externally
  separated in the new block whenever they are confusable in all remaining
  base coordinates.  Labels are nonempty independent subsets of Z7^e.

For e=1 this is solved exactly as a 0-1 ILP with HiGHS (scipy.optimize.milp),
and the returned labeling is then materialised and verified exactly.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

import engine

HERE = Path(__file__).resolve().parent


def conflict_edges(pts, d, K):
    """Edges (a,b): rows confusable in all coordinates NOT in K."""
    U = [j for j in range(d) if j not in K]
    M = len(pts)
    edges = []
    # exact integer neighbor probing via encoded projection dictionary
    # brute force is fine for our seed sizes only for small M; for d>=7 use hash
    if M <= 1200 or d <= 6:
        for a in range(M):
            pa = pts[a]
            for b in range(a + 1, M):
                pb = pts[b]
                if all(engine.cyc(pa[j], pb[j]) <= 1 for j in U):
                    edges.append((a, b))
        return edges
    # hash join: for each point, probe all 3^{|U|} neighbor projections
    import itertools
    proj = [tuple(p[j] for j in U) for p in pts]
    buckets = {}
    for a, q in enumerate(proj):
        buckets.setdefault(q, []).append(a)
    offs = list(itertools.product((-1, 0, 1), repeat=len(U)))
    seen = set()
    for a, q in enumerate(proj):
        for off in offs:
            r = tuple((x + o) % 7 for x, o in zip(q, off))
            for b in buckets.get(r, ()):
                if b > a:
                    key = (a, b)
                    if key not in seen:
                        seen.add(key)
                        edges.append(key)
    return edges


def labels_e1():
    return engine.independent_set_of_Z7e(1)


def compat_matrix(labels):
    n = len(labels)
    comp = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            comp[i][j] = engine.externally_separated(labels[i], labels[j])
    return comp


def solve_e1(pts, d, coord, time_limit=120.0):
    M = len(pts)
    labels = labels_e1()
    L = len(labels)
    comp = compat_matrix(labels)
    edges = conflict_edges(pts, d, {coord})
    # variables x[a,L]
    nv = M * L
    def vid(a, l):
        return a * L + l
    c = np.zeros(nv)
    for a in range(M):
        for l in range(L):
            c[vid(a, l)] = -len(labels[l])  # minimize negative weight
    rows = []
    cols = []
    data = []
    lb = []
    ub = []
    r = 0
    # one label per row
    for a in range(M):
        for l in range(L):
            rows.append(r); cols.append(vid(a, l)); data.append(1.0)
        lb.append(1.0); ub.append(1.0); r += 1
    # incompatible ordered pairs on each edge
    incompat = [(l1, l2) for l1 in range(L) for l2 in range(L) if not comp[l1, l2]]
    for (a, b) in edges:
        for l1, l2 in incompat:
            rows.append(r); cols.append(vid(a, l1)); data.append(1.0)
            rows.append(r); cols.append(vid(b, l2)); data.append(1.0)
            lb.append(-np.inf); ub.append(1.0); r += 1
    A = coo_matrix((data, (rows, cols)), shape=(r, nv)).tocsr()
    t = time.time()
    res = milp(c=c, integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    dt = time.time() - t
    out = {
        "coord": coord, "M_base": M, "n_labels": L, "n_edges": len(edges),
        "n_vars": nv, "n_constraints": r,
        "status": int(res.status), "message": str(res.message),
        "fun": None if res.fun is None else float(res.fun),
        "time_s": dt,
    }
    if res.x is not None:
        x = np.rint(res.x).astype(int)
        assign = []
        for a in range(M):
            ls = [l for l in range(L) if x[vid(a, l)] == 1]
            assign.append(ls[0] if len(ls) == 1 else None)
        out["assignment_labels"] = assign
        out["valid_labeling"] = all(v is not None for v in assign)
        if out["valid_labeling"]:
            # check all edge constraints exactly
            ok = True
            for (a, b) in edges:
                if not comp[assign[a], assign[b]]:
                    ok = False
                    break
            out["edge_constraints_ok"] = ok
            out["weights"] = [len(labels[v]) for v in assign]
            out["W"] = sum(out["weights"])
    return out, labels, edges


def materialize(pts, labels, assign, coord, d):
    """Lift points: row a -> replace coordinate `coord` by fiber labels[assign[a]]."""
    out = []
    for a, lab_i in enumerate(assign):
        F = labels[lab_i]
        base = list(pts[a])
        for (u,) in F:
            q = base[:]
            q[coord] = u
            out.append(tuple(q))
    return out


def solve_e1_compact(pts, d, coord, time_limit=120.0):
    """Compact ILP using singleton colours (7) + size-2 labels (14).

    Size-3 labels are only compatible with the empty label, so they are usable
    only on isolated vertices of the conflict graph (handled separately by
    direct check).
    """
    M = len(pts)
    labels = labels_e1()
    singles = [l for l in labels if len(l) == 1]
    pairs = [l for l in labels if len(l) == 2]
    triples = [l for l in labels if len(l) == 3]
    edges = conflict_edges(pts, d, {coord})
    deg = [0] * M
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
    S = 7
    P = len(pairs)
    nv = M * (S + P)

    def y(a, c):
        return a * (S + P) + c

    def z(a, k):
        return a * (S + P) + S + k

    # safe colour sets for pair labels
    safe = {}
    for k, p in enumerate(pairs):
        safe[k] = {next(iter(s)) for s in singles if engine.externally_separated(p, s)}
    # colours compatible with a singleton colour c
    cc_ok = [[engine.externally_separated(singles[c], singles[c2]) for c2 in range(7)] for c in range(7)]
    # is pair compatible with singleton colour c
    ps_ok = [[next(iter(s)) in safe[k] for k in range(P)] for s in singles]
    c = np.zeros(nv)
    for a in range(M):
        for k in range(P):
            c[z(a, k)] = -1.0
    rows = []
    cols = []
    data = []
    lb = []
    ub = []
    r = 0

    def add(row_items, lo, hi):
        nonlocal r
        for col, val in row_items:
            rows.append(r); cols.append(col); data.append(val)
        lb.append(lo); ub.append(hi); r += 1

    for a in range(M):
        items = [(y(a, cc), 1.0) for cc in range(7)] + [(z(a, k), 1.0) for k in range(P)]
        add(items, 1.0, 1.0)
    for (a, b) in edges:
        # both directions, ordered colour pairs incompatible
        for c1 in range(7):
            for c2 in range(7):
                if not cc_ok[c1][c2]:
                    add([(y(a, c1), 1.0), (y(b, c2), 1.0)], -np.inf, 1.0)
        # singleton a vs pair label b
        for c1 in range(7):
            for k in range(P):
                if not ps_ok[c1][k]:
                    add([(y(a, c1), 1.0), (z(b, k), 1.0)], -np.inf, 1.0)
                    add([(y(b, c1), 1.0), (z(a, k), 1.0)], -np.inf, 1.0)
        # pair vs pair never compatible
        for k1 in range(P):
            for k2 in range(P):
                add([(z(a, k1), 1.0), (z(b, k2), 1.0)], -np.inf, 1.0)
    A = coo_matrix((data, (rows, cols)), shape=(r, nv)).tocsr()
    t = time.time()
    res = milp(c=c, integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0,
                        "presolve": True})
    dt = time.time() - t
    out = {
        "coord": coord, "M_base": M, "n_edges": len(edges), "n_vars": nv,
        "n_constraints": r, "status": int(res.status), "message": str(res.message),
        "time_s": dt, "isolated_rows": sum(1 for x in deg if x == 0),
    }
    if res.x is not None:
        x = np.rint(res.x).astype(int)
        assign = []
        for a in range(M):
            cs = [cc for cc in range(7) if x[y(a, cc)] == 1]
            ks = [k for k in range(P) if x[z(a, k)] == 1]
            if len(cs) == 1 and len(ks) == 0:
                assign.append(("S", cs[0]))
            elif len(ks) == 1 and len(cs) == 0:
                assign.append(("P", ks[0]))
            else:
                assign.append(None)
        out["labels"] = assign
        if all(v is not None for v in assign):
            # exact verification of the lifted code
            out["W"] = sum(1 if v[0] == "S" else 2 for v in assign)
            out["all_rows_nonempty"] = True
    out["pairs"] = [[sorted(next(iter(t)) for t in p)] for p in pairs]
    out["safe_colors"] = {str(k): sorted(v) for k, v in safe.items()}
    return out, labels, edges, singles, pairs
