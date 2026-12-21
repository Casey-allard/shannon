#!/usr/bin/env python3
"""P2-W02 / poset_closure: finite Vrana-poset LP in log-values F(G,u_G).

Builds the minimal poset {K2,P6,C5,C7,Cbar7,C9,Pet} (plus complements needed
for complement duality), closes it under strong product and disjoint union up
to 13 vertices (311 isomorphism classes, 19 vertex-transitive), computes exact
small-graph invariants (alpha, fractional clique cover, hom/co-hom relations,
Lovasz theta), and solves finite linear feasibility / optimisation systems in
x_G = F(G,u_G) = log_2 phi(G).

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
It writes output.json in the script directory.  Everything is deterministic.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

L2 = math.log(2.0)
def log2(x: float) -> float:
    return math.log(x) / L2
def h2(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THB7 = 1.0 + 1.0 / math.cos(math.pi / 7.0)
TH9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
THB9 = 9.0 / TH9
SQRT5 = math.sqrt(5.0)
N_CUTOFF = 13

# ---------------------------------------------------------------------------
# Graph utilities: adjacency = tuple of int bitmasks (n <= 13 in the closure)
# ---------------------------------------------------------------------------
def from_edges(n, edges):
    m = [0] * n
    for a, b in edges:
        if a == b:
            continue
        m[a] |= 1 << b
        m[b] |= 1 << a
    return tuple(m)

def cycle(n):
    return from_edges(n, [(i, (i + 1) % n) for i in range(n)])

def path(n):
    return from_edges(n, [(i, i + 1) for i in range(n - 1)])

def complement(A):
    n = len(A)
    full = (1 << n) - 1
    return tuple(full ^ A[i] ^ (1 << i) for i in range(n))

def empty(n):
    return (0,) * n

def strong_product(A, B):
    n, m = len(A), len(B)
    out = [0] * (n * m)
    for i in range(n):
        for j in range(m):
            v = i * m + j
            row = 0
            rowA = A[i] | (1 << i)
            cand_i = rowA
            while cand_i:
                bi = cand_i & -cand_i
                i2 = bi.bit_length() - 1
                cand_i &= ~bi
                rowB = B[j] if i2 == i else (B[j] | (1 << j))
                base = i2 * m
                bb = rowB
                while bb:
                    bj = bb & -bb
                    j2 = bj.bit_length() - 1
                    bb &= ~bj
                    row |= 1 << (base + j2)
            out[v] = row
    return tuple(out)

def disjoint_union(A, B):
    n = len(A)
    return tuple(list(A) + [(B[j] << n) for j in range(len(B))])

def wl_cert(A):
    n = len(A)
    cols = [A[i].bit_count() for i in range(n)]
    def compress(vals):
        uniq = {v: i for i, v in enumerate(sorted(set(vals)))}
        return [uniq[v] for v in vals]
    cols = compress(cols)
    while True:
        sig = [(cols[v], tuple(sorted(cols[u] for u in range(n) if (A[v] >> u) & 1))) for v in range(n)]
        new = compress(sig)
        if new == cols:
            break
        cols = new
    return tuple(sorted(cols))

def invariants(A):
    n = len(A)
    return (n, sum(x.bit_count() for x in A) // 2, tuple(sorted(x.bit_count() for x in A)))

def iso(A, B):
    """Backtracking isomorphism test with joint WL colour classes."""
    if invariants(A) != invariants(B):
        return False
    n = len(A)
    if A == B:
        return True
    AB = tuple(list(A) + [B[i] << n for i in range(n)])
    m = 2 * n
    def colours(C):
        cols = [C[i].bit_count() for i in range(m)]
        def compress(vals):
            uniq = {v: i for i, v in enumerate(sorted(set(vals)))}
            return [uniq[v] for v in vals]
        cols = compress(cols)
        while True:
            sig = [(cols[v], tuple(sorted(cols[u] for u in range(m) if (C[v] >> u) & 1))) for v in range(m)]
            new = compress(sig)
            if new == cols:
                break
            cols = new
        return cols
    cab = colours(AB)
    left = defaultdict(list)
    right = defaultdict(list)
    for i in range(n):
        left[cab[i]].append(i)
        right[cab[n + i]].append(i)
    if set(left) != set(right):
        return False
    adjA = [{u for u in range(n) if (A[i] >> u) & 1} for i in range(n)]
    adjB = [{u for u in range(n) if (B[i] >> u) & 1} for i in range(n)]
    order = []
    for c in sorted(left, key=lambda c: len(left[c])):
        order.extend(left[c])
    mapping = {}
    used = set()
    def bt(k):
        if k == n:
            return True
        v = order[k]
        c = cab[v]
        for w in right[c]:
            if w in used:
                continue
            ok = True
            for u, wu in mapping.items():
                if (u in adjA[v]) != (wu in adjB[w]):
                    ok = False
                    break
            if ok:
                mapping[v] = w
                used.add(w)
                if bt(k + 1):
                    return True
                del mapping[v]
                used.remove(w)
        return False
    return bt(0)

def build_closure(N):
    K1 = empty(1)
    K2 = from_edges(2, [(0, 1)])
    P6 = path(6)
    C5, C7, C9 = cycle(5), cycle(7), cycle(9)
    Pet = from_edges(10, [(i, (i + 1) % 5) for i in range(5)] +
                     [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                     [(i, 5 + i) for i in range(5)])
    seeds = {
        "K1": K1, "K2": K2, "P6": P6, "Pbar6": complement(P6), "C5": C5,
        "C7": C7, "Cbar7": complement(C7), "C9": C9, "Cbar9": complement(C9),
        "Pet": Pet, "Petbar": complement(Pet),
    }
    graphs, names, vtflags, aliases = [], [], [], []
    buckets = defaultdict(list)
    vtflags = []
    aliases = []
    def add(A, name, vt):
        cert = wl_cert(A)
        for idx in buckets[cert]:
            if iso(graphs[idx], A):
                if vt:
                    vtflags[idx] = True
                aliases[idx].add(name)
                return idx
        idx = len(graphs)
        graphs.append(A)
        names.append(name)
        vtflags.append(vt)
        aliases.append({name})
        buckets[cert].append(idx)
        return idx
    for nm, A in seeds.items():
        add(A, nm, nm not in ("P6", "Pbar6"))
    changed = True
    while changed:
        changed = False
        size = len(graphs)
        pairs = []
        for i in range(len(graphs)):
            for j in range(i, len(graphs)):
                ni, nj = len(graphs[i]), len(graphs[j])
                if ni * nj <= N:
                    pairs.append((i, j, "prod"))
                if ni + nj <= N:
                    pairs.append((i, j, "union"))
        for i, j, kind in pairs:
            A, B = graphs[i], graphs[j]
            if kind == "prod":
                idx = add(strong_product(A, B), f"({names[i]} boxtimes {names[j]})", vtflags[i] and vtflags[j])
            else:
                idx = add(disjoint_union(A, B), f"({names[i]} sqcup {names[j]})", vtflags[i] and vtflags[j] and iso(A, B))
            if idx == len(graphs) - 1 and len(graphs) > size:
                changed = True
                size = len(graphs)
    return graphs, names, vtflags, aliases

# ---------------------------------------------------------------------------
# Exact / numerical small-graph invariants
# ---------------------------------------------------------------------------
def alpha_exact(A):
    n = len(A)
    best = 0
    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        b = cand & -cand
        v = b.bit_length() - 1
        rec(cand & ~A[v] & ~b, size + 1)
        rec(cand & ~b, size)
    rec((1 << n) - 1, 0)
    return best

def maximal_cliques(A):
    n = len(A)
    out = []
    def bk(R, P, X):
        if P == 0 and X == 0:
            out.append(R)
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            u &= ~b
            c = (P & A[v]).bit_count()
            if c > best_cnt:
                best_cnt, best_u = c, v
        cand = P & ~A[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            cand &= ~b
            bk(R | b, P & A[v], X & A[v])
            P &= ~b
            X |= b
    bk(0, (1 << n) - 1, 0)
    return out

def frac_clique_cover(A):
    n = len(A)
    cls = maximal_cliques(A)
    M = np.zeros((n, len(cls)))
    for k, C in enumerate(cls):
        m = C
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m &= ~b
            M[v, k] = 1.0
    res = linprog(np.ones(len(cls)), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError("chi_bar_f LP failed: " + res.message)
    return float(res.fun)

def is_bipartite(A):
    n = len(A)
    col = [-1] * n
    for s in range(n):
        if col[s] >= 0:
            continue
        col[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            m = A[v]
            while m:
                b = m & -m
                u = b.bit_length() - 1
                m &= ~b
                if col[u] < 0:
                    col[u] = 1 - col[v]
                    stack.append(u)
                elif col[u] == col[v]:
                    return False
    return True

def hom_exists(A, B):
    """Graph homomorphism A -> B (backtracking with domain propagation)."""
    n, m = len(A), len(B)
    if n == 0:
        return True
    if m == 0:
        return False
    if A == B:
        return True
    if max(x.bit_count() for x in A) > max(x.bit_count() for x in B):
        return False
    full = (1 << m) - 1
    dom = [full] * n
    img = [-1] * n
    def bt(assigned_mask, remaining):
        if remaining == 0:
            return True
        best_v, best_dom, best_cnt = -1, 0, m + 1
        for v in range(n):
            if img[v] >= 0:
                continue
            c = dom[v].bit_count()
            if c < best_cnt:
                best_cnt, best_v, best_dom = c, v, dom[v]
                if c == 0:
                    return False
        v = best_v
        d = best_dom
        while d:
            b = d & -d
            w = b.bit_length() - 1
            d &= ~b
            img[v] = w
            changed = []
            ok = True
            for u in range(n):
                if img[u] >= 0:
                    continue
                if (A[v] >> u) & 1:
                    nd = dom[u] & B[w]
                    if nd != dom[u]:
                        if nd == 0:
                            ok = False
                            break
                        changed.append((u, dom[u]))
                        dom[u] = nd
            if ok:
                if bt(assigned_mask | (1 << v), remaining - 1):
                    return True
            for u, old in reversed(changed):
                dom[u] = old
            img[v] = -1
        return False
    return bt(0, n)

def theta_sdp(A):
    import cvxpy as cp
    m = len(A)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    ri, ci = [], []
    for a in range(m):
        for b in range(a + 1, m):
            if (A[a] >> b) & 1:
                ri.append(a)
                ci.append(b)
    if ri:
        cons.append(X[ri, ci] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("theta SDP status " + str(prob.status))
    return float(prob.value)

# ---------------------------------------------------------------------------
# LP model helpers
# ---------------------------------------------------------------------------
def make_row(n, pairs):
    r = [0.0] * n
    for k, v in pairs:
        r[k] += v
    return r

def build_lp_model(N):
    t0 = time.time()
    graphs, names, vt, aliases = build_closure(N)
    n = len(graphs)
    alphas = [alpha_exact(g) for g in graphs]
    chib = []
    for i, g in enumerate(graphs):
        chib.append(frac_clique_cover(g))
    bip = [is_bipartite(g) for g in graphs]
    bip_comp = [is_bipartite(complement(g)) for g in graphs]
    buckets = defaultdict(list)
    for i, g in enumerate(graphs):
        buckets[wl_cert(g)].append(i)
    compidx = [None] * n
    for i, g in enumerate(graphs):
        cg = complement(g)
        for j in buckets[wl_cert(cg)]:
            if iso(cg, graphs[j]):
                compidx[i] = j
                break
    name_to_idx = {}
    for i, al in enumerate(aliases):
        for nm in al:
            name_to_idx.setdefault(nm, i)
    # closure lookup tables for products / unions
    prod_idx = {}
    union_idx = {}
    for i in range(n):
        ni = len(graphs[i])
        for j in range(i, n):
            nj = len(graphs[j])
            if ni * nj <= N:
                C = strong_product(graphs[i], graphs[j])
                for k in buckets[wl_cert(C)]:
                    if iso(C, graphs[k]):
                        prod_idx[(i, j)] = k
                        prod_idx[(j, i)] = k
                        break
                if (i, j) not in prod_idx:
                    raise RuntimeError("product not closed")
            if ni + nj <= N:
                C = disjoint_union(graphs[i], graphs[j])
                for k in buckets[wl_cert(C)]:
                    if iso(C, graphs[k]):
                        union_idx[(i, j)] = k
                        union_idx[(j, i)] = k
                        break
                if (i, j) not in union_idx:
                    raise RuntimeError("union not closed")
    # co-homomorphism relations: for each vertex-transitive target j, list i with
    # hom(complement(G_i) -> complement(G_j)).
    vtidx = [i for i in range(n) if vt[i]]
    rel_vt = {}
    for j in vtidx:
        Bj = complement(graphs[j])
        out = []
        for i in range(n):
            if i == j:
                continue
            if alphas[i] > alphas[j]:
                continue
            if (not bip_comp[i]) and bip_comp[j]:
                continue
            if hom_exists(complement(graphs[i]), Bj):
                out.append(i)
        rel_vt[j] = out

    eq_rows, eq_b, eq_tags = [], [], []
    ub_rows, ub_b, ub_tags = [], [], []
    def add_eq(pairs, b, tag):
        eq_rows.append(make_row(n, pairs))
        eq_b.append(float(b))
        eq_tags.append(tag)
    def add_le(pairs, b, tag):
        ub_rows.append(make_row(n, pairs))
        ub_b.append(float(b))
        ub_tags.append(tag)

    for i in range(n):
        if vt[i]:
            add_le([(i, -1.0)], -log2(alphas[i]), f"validity {i}")
    for (i, j), k in prod_idx.items():
        if i <= j:
            add_eq([(k, 1.0), (i, -1.0), (j, -1.0)], 0.0, f"P2 {i}*{j}->{k}")
    for (i, j), k in union_idx.items():
        if i <= j:
            ni, nj = len(graphs[i]), len(graphs[j])
            p = ni / (ni + nj)
            add_eq([(k, 1.0), (i, -p), (j, -(1.0 - p))], h2(p), f"P3 {i}+{j}->{k}")
    for j in rel_vt:
        for i in rel_vt[j]:
            add_le([(i, 1.0), (j, -1.0)], 0.0, f"P4 {i}<={j}")
    for i, j in enumerate(compidx):
        if j is not None and i <= j:
            add_le([(i, -1.0), (j, -1.0)], -log2(len(graphs[i])), f"duality {i}~{j}")
    # P1 concavity on uniform-on-subset decompositions of the base poset graphs
    vt_buckets = defaultdict(list)
    for i in range(n):
        if vt[i]:
            vt_buckets[wl_cert(graphs[i])].append(i)
    def vt_lookup(C):
        if len(C) > N:
            return None
        for j in vt_buckets[wl_cert(C)]:
            if iso(C, graphs[j]):
                return j
        return None
    for gi in vtidx:
        g = graphs[gi]
        gn = len(g)
        if gn > 10:
            continue
        for mask in range(1, 1 << gn):
            if mask == (1 << gn) - 1:
                continue
            S = [v for v in range(gn) if (mask >> v) & 1]
            if len(S) == gn:
                continue
            idxmap = {v: t for t, v in enumerate(S)}
            rows = []
            for v in S:
                row = 0
                m = g[v] & mask
                while m:
                    b = m & -m
                    u = b.bit_length() - 1
                    m &= ~b
                    row |= 1 << idxmap[u]
                rows.append(row)
            H = tuple(rows)
            hj = vt_lookup(H)
            if hj is not None and hj != gi:
                lam = len(S) / gn
                add_le([(gi, -1.0), (hj, lam)], 0.0,
                       f"P1concavity {gi}>={lam}*{hj}")
    iK1 = name_to_idx["K1"]
    iK2 = name_to_idx["K2"]
    iP6 = name_to_idx["P6"]
    iPbar6 = name_to_idx["Pbar6"]
    iC5 = name_to_idx["C5"]
    iC7 = name_to_idx["C7"]
    iCb7 = name_to_idx["Cbar7"]
    iC9 = name_to_idx["C9"]
    iCb9 = name_to_idx["Cbar9"]
    iPet = name_to_idx["Pet"]
    iPetb = name_to_idx["Petbar"]
    # perfect-graph boundary values for P6 and Pbar6
    add_eq([(iP6, 1.0)], log2(3.0), "pin P6")
    add_eq([(iPbar6, 1.0)], 1.0, "pin Pbar6")
    # power / record / certified lower anchors (validity of high strong powers)
    add_le([(iC5, -2.0)], -log2(5.0), "alpha C5^2=5")
    add_le([(iC7, -2.0)], -log2(10.0), "alpha C7^2=10")
    add_le([(iC7, -3.0)], -log2(33.0), "alpha C7^3=33")
    add_le([(iC7, -4.0)], -log2(108.0), "alpha C7^4=108")
    add_le([(iC7, -7.0)], -log2(3686.0), "record C7^7>=3686")
    # theta of vertex-transitive closure graphs (exact values where known)
    theta = {}
    theta_known = {
        iK1: 1.0, iK2: 1.0, iP6: 3.0, iPbar6: 2.0, iC5: SQRT5,
        iC7: TH7, iCb7: THB7, iC9: TH9, iCb9: THB9, iPet: 4.0, iPetb: 2.5,
    }
    for i in range(n):
        if not vt[i]:
            continue
        if i in theta_known:
            theta[i] = theta_known[i]
            continue
        g = graphs[i]
        nn = len(g)
        if sum(x.bit_count() for x in g) == nn * (nn - 1):
            theta[i] = 1.0
        elif sum(x.bit_count() for x in g) == 0:
            theta[i] = float(nn)
        else:
            theta[i] = theta_sdp(g)
    model = {
        "N": N, "n": n, "graphs": graphs, "names": names, "vt": vt,
        "aliases": aliases, "alphas": alphas, "chib": chib,
        "compidx": compidx, "rel_vt": rel_vt, "name_to_idx": name_to_idx,
        "iK1": iK1, "iK2": iK2, "iP6": iP6, "iPbar6": iPbar6, "iC5": iC5,
        "iC7": iC7, "iCb7": iCb7, "iC9": iC9, "iCb9": iCb9, "iPet": iPet,
        "iPetb": iPetb, "theta": theta,
        "eq_rows": eq_rows, "eq_b": eq_b, "eq_tags": eq_tags,
        "ub_rows": ub_rows, "ub_b": ub_b, "ub_tags": ub_tags,
        "bounds": [(0.0, log2(chib[i])) for i in range(n)],
    }
    return model, time.time() - t0

def solve_lp(model, c, extra_eq=None, extra_ub=None, drop_prefix=(), drop_tags=(),
             bounds_override=None):
    n = model["n"]
    eq_r, eq_b, ub_r, ub_b = [], [], [], []
    for r, b, t in zip(model["eq_rows"], model["eq_b"], model["eq_tags"]):
        if t in drop_tags or any(t.startswith(p) for p in drop_prefix):
            continue
        eq_r.append(r)
        eq_b.append(b)
    for r, b, t in zip(model["ub_rows"], model["ub_b"], model["ub_tags"]):
        if t in drop_tags or any(t.startswith(p) for p in drop_prefix):
            continue
        ub_r.append(r)
        ub_b.append(b)
    for r, b in (extra_eq or []):
        eq_r.append(r)
        eq_b.append(b)
    for r, b in (extra_ub or []):
        ub_r.append(r)
        ub_b.append(b)
    res = linprog(
        np.asarray(c, dtype=float),
        A_ub=csr_matrix(np.asarray(ub_r)) if ub_r else None,
        b_ub=np.asarray(ub_b) if ub_r else None,
        A_eq=csr_matrix(np.asarray(eq_r)) if eq_r else None,
        b_eq=np.asarray(eq_b) if eq_b else None,
        bounds=bounds_override if bounds_override is not None else model["bounds"],
        method="highs",
    )
    return res

def extend_model(model, extra_eq=None, extra_ub=None):
    m = dict(model)
    for key in ("eq_rows", "eq_b", "eq_tags", "ub_rows", "ub_b", "ub_tags"):
        m[key] = list(model[key])
    for r, b, t in (extra_eq or []):
        m["eq_rows"].append(r); m["eq_b"].append(float(b)); m["eq_tags"].append(t)
    for r, b, t in (extra_ub or []):
        m["ub_rows"].append(r); m["ub_b"].append(float(b)); m["ub_tags"].append(t)
    return m

def tag_for(model, prefix, inds):
    for r, b, t in zip(model["ub_rows"], model["ub_b"], model["ub_tags"]):
        if t.startswith(prefix):
            nz = {j for j in range(model["n"]) if abs(r[j]) > 1e-12}
            if prefix == "duality":
                if nz == set(inds):
                    return t
            elif t == f"P4 {inds[0]}<={inds[1]}":
                return t
    return None

def intervals(model, keys, drop_prefix=(), drop_tags=(), bounds_override=None, extra_ub=None, extra_eq=None):
    n = model["n"]
    out = {}
    for nm, i in keys.items():
        c = np.zeros(n); c[i] = 1.0
        r1 = solve_lp(model, c, extra_ub=extra_ub, extra_eq=extra_eq, drop_prefix=drop_prefix,
                      drop_tags=drop_tags, bounds_override=bounds_override)
        c = np.zeros(n); c[i] = -1.0
        r2 = solve_lp(model, c, extra_ub=extra_ub, extra_eq=extra_eq, drop_prefix=drop_prefix,
                      drop_tags=drop_tags, bounds_override=bounds_override)
        out[nm] = {
            "min": (2.0 ** float(r1.fun) if r1.success else None),
            "max": (2.0 ** float(-r2.fun) if r2.success else None),
            "xmin": (float(r1.fun) if r1.success else None),
            "xmax": (float(-r2.fun) if r2.success else None),
            "min_status": int(r1.status),
            "max_status": int(r2.status),
        }
    return out

def main():
    t_start = time.time()
    model, build_seconds = build_lp_model(N_CUTOFF)
    n = model["n"]
    iC7, iCb7, iC5, iC9, iCb9, iPet, iPetb = (model["iC7"], model["iCb7"],
        model["iC5"], model["iC9"], model["iCb9"], model["iPet"], model["iPetb"])
    keys = {"C7": iC7, "Cbar7": iCb7, "C5": iC5, "C9": iC9,
            "Cbar9": iCb9, "Pet": iPet, "Petbar": iPetb}
    name_to_idx = model["name_to_idx"]
    row = lambda d: make_row(n, list(d.items()))
    eps = 1e-4
    target_ub = [(row({iC7: 1.0}), log2(TH7 - eps)),
                 (row({iCb7: -1.0}), -log2(THB7 + eps))]
    target_ub_closed = [(row({iC7: 1.0}), log2(TH7)),
                        (row({iCb7: -1.0}), -log2(THB7))]

    out = {
        "agent": "p2-w02",
        "pod": "pod2_vrana",
        "subteam": "poset_closure",
        "gate_version": "2026-12-20-v6",
        "setup": {
            "minimal_poset": ["K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet"],
            "closure_operations": ["strong_product", "disjoint_union",
                                   "co_homomorphism_relations_via_complement_homomorphisms"],
            "closure_cutoff_vertices": N_CUTOFF,
            "closure_isomorphism_classes": n,
            "closure_vertex_transitive_classes": int(sum(model["vt"])),
            "closure_by_size": {str(k): int(v) for k, v in sorted(Counter(len(g) for g in model["graphs"]).items())},
            "complement_pairs_in_closure": [[int(i), int(j)] for i, j in enumerate(model["compidx"]) if j is not None and i <= j],
            "lp_variables": "x_G = F(G,u_G) = log_2 phi(G), one per isomorphism class",
            "lower_anchors": ["validity x_G >= log2 alpha(G) for vertex-transitive G",
                              "P1 concavity on induced vertex-transitive subsets",
                              "alpha(C5^2)=5, alpha(C7^2)=10, alpha(C7^3)=33, alpha(C7^4)=108, record alpha(C7^7)>=3686"],
            "universal_upper_anchor": "x_G <= log2 chi_bar_f(G) (all spectral points satisfy f(G) <= chi_bar_f(G); chi_bar_f(G)=chi_f(complement G))",
            "theta_caveat": "theta is a spectral point and an upper bound on Theta(G), not a universal upper bound on every spectral point (chi_bar_f(C7)=7/2 > theta(C7)); the theta-anchored systems are extra relaxations, reported separately.",
        },
    }
    # graph table for the minimal poset plus complements
    table = {}
    for nm, i in sorted(name_to_idx.items()):
        if nm in ("K2", "K1", "P6", "Pbar6", "C5", "C7", "Cbar7", "C9", "Cbar9", "Pet", "Petbar"):
            table[nm] = {
                "n": len(model["graphs"][i]),
                "edges": sum(x.bit_count() for x in model["graphs"][i]) // 2,
                "alpha": int(model["alphas"][i]),
                "chi_bar_f": float(model["chib"][i]),
                "theta": (float(model["theta"][i]) if i in model["theta"] else None),
                "vertex_transitive": bool(model["vt"][i]),
                "alpha_overline": (int(model["alphas"][model["compidx"][i]]) if model["compidx"][i] is not None else None),
            }
    out["graph_table"] = table
    # explicit co-homomorphism relations on the 7 minimal-poset graphs
    base_names = ["K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet"]
    base_graphs = {nm: model["graphs"][name_to_idx[nm]] for nm in base_names}
    base_vt = {nm: bool(model["vt"][name_to_idx[nm]]) for nm in base_names}
    rels = []
    for H in base_names:
        for G in base_names:
            if H == G:
                continue
            if hom_exists(complement(base_graphs[H]), complement(base_graphs[G])):
                rels.append([H, G, base_vt[G]])
    out["minimal_poset_cohom_relations"] = sorted(rels)
    out["minimal_poset_relation_convention"] = "H <= G iff hom(complement(H) -> complement(G)); P4 gives x_H <= x_G when G is vertex-transitive (third field)."

    # ---- system 1: minimal-poset axioms + universal chi_bar_f upper anchor ----
    s_axioms = {
        "description": "P2 strong product, P3 disjoint union, P4 co-homomorphism, complement duality, P1 concavity on subsets, validity lower bounds, universal chi_bar_f upper bounds; theta treated only through the target boundary inequalities.",
        "intervals": intervals(model, keys),
    }
    r = solve_lp(model, np.zeros(n), extra_ub=target_ub)
    s_axioms["target_window"] = {"feasible_eps1e-4": bool(r.success), "status": int(r.status)}
    if r.success:
        rmin = solve_lp(model, np.eye(n)[iC7], extra_ub=target_ub)
        rmax = solve_lp(model, -np.eye(n)[iCb7], extra_ub=target_ub)
        s_axioms["target_window"]["min_phi_C7"] = float(2.0 ** rmin.fun)
        s_axioms["target_window"]["max_phi_Cbar7"] = float(2.0 ** (-rmax.fun))
    rclosed = solve_lp(model, -np.eye(n)[iC7], extra_ub=target_ub_closed)
    s_axioms["target_closed_endpoints"] = {
        "max_phi_C7_at_closed_target": float(2.0 ** (-rclosed.fun)) if rclosed.success else None,
        "theta_C7": TH7, "theta_Cbar7": THB7,
    }
    # projection vertices of the exact (C7,Cbar7) polygon
    L_rec = 2.0 ** (log2(3686.0) / 7.0)
    proj_vertices = {
        "A_L_record_y_7_over_L": (log2(3686.0) / 7.0, log2(7.0 / L_rec)),
        "B_L_record_y_7_over_3": (log2(3686.0) / 7.0, log2(7.0 / 3.0)),
        "C_3p5_y_7_over_3": (log2(3.5), log2(7.0 / 3.0)),
        "D_3p5_y_2": (log2(3.5), log2(2.0)),
    }
    pv = {}
    for nm, (vx, vy) in proj_vertices.items():
        st = solve_lp(model, np.zeros(n), extra_eq=[(row({iC7: 1.0}), vx), (row({iCb7: 1.0}), vy)])
        pv[nm] = {"phi_C7": float(2.0 ** vx), "phi_Cbar7": float(2.0 ** vy), "feasible": bool(st.success)}
    s_axioms["projection_vertices_C7_Cbar7"] = pv
    s_axioms["projection_description"] = "{L <= phi(C7) <= 7/2, 2 <= phi(Cbar7) <= 7/3, phi(C7)*phi(Cbar7) >= 7, phi(Cbar7)<=phi(C5)<=phi(C7)} projected to (C7,Cbar7) gives the quadrilateral with vertices A,B,C,D (product bound is the edge A-D)."
    out["systems"] = {"axioms_with_universal_chibar_f_anchor": s_axioms}

    # ---- certified Theta(C7) lower anchors ----
    cert_ub = [
        (row({iC7: -1.0}), -log2(3.258840066218353), "certified lower lean"),
        (row({iC7: -1.0}), -log2(3.2588407547461085), "certified lower audited"),
    ]
    model_cert = extend_model(model, extra_ub=cert_ub)
    s_cert = {"description": "as axioms_with_universal_chibar_f_anchor plus certified lower x_C7 >= log2(3.258840066218353) and audited x_C7 >= log2(3.2588407547461085).",
              "intervals": intervals(model_cert, {"C7": iC7, "Cbar7": iCb7})}
    rc = solve_lp(model_cert, np.zeros(n), extra_ub=target_ub)
    s_cert["target_window"] = {"feasible_eps1e-4": bool(rc.success)}
    if rc.success:
        rmin = solve_lp(model_cert, np.eye(n)[iC7], extra_ub=target_ub)
        s_cert["target_window"]["min_phi_C7"] = float(2.0 ** rmin.fun)
    out["systems"]["axioms_plus_certified_theta_lower"] = s_cert

    # ---- no analytic upper anchor (only x_G >= 0 bounds) ----
    bounds_lo = [(0.0, None)] * n
    s_noup = {"description": "minimal-poset axioms (P2,P3,P4,duality,P1,validity,power/record lower anchors) with NO analytic upper bounds (x_G >= 0 only). P2/P3/P4 themselves bound all listed values through the truncated closure.",
              "intervals": intervals(model, keys, bounds_override=bounds_lo)}
    rnp = solve_lp(model, np.zeros(n), extra_ub=target_ub, bounds_override=bounds_lo)
    s_noup["target_window"] = {"feasible_eps1e-4": bool(rnp.success)}
    out["systems"]["axioms_without_analytic_upper_anchors"] = s_noup

    # ---- theta upper anchors on all vertex-transitive closure graphs ----
    theta_ub_rows = []
    for i, th in sorted(model["theta"].items()):
        theta_ub_rows.append((row({i: 1.0}), log2(th), f"theta upper {i}"))
    model_th = extend_model(model, extra_ub=theta_ub_rows)
    s_th = {"description": "theta-anchored relaxation: base system plus x_G <= log2 theta(G) for all 19 vertex-transitive closure graphs (theta computed by SDP for 5 generated classes). This is an EXTRA restriction, not a consequence of P1-P4 for arbitrary spectral points.",
            "intervals": intervals(model_th, keys),
            "theta_anchors": {model["names"][i]: float(th) for i, th in sorted(model["theta"].items())}}
    rt = solve_lp(model_th, np.zeros(n), extra_ub=target_ub)
    s_th["target_window"] = {"feasible_eps1e-4": bool(rt.success)}
    out["systems"]["theta_upper_anchors"] = s_th

    # ---- theta fixed on all vt closure graphs except C7, Cbar7 ----
    theta_fix_eq = []
    for i, th in sorted(model["theta"].items()):
        if i in (iC7, iCb7):
            continue
        theta_fix_eq.append((row({i: 1.0}), log2(th), f"theta fix {i}"))
    model_fix = extend_model(model, extra_eq=theta_fix_eq)
    s_fix = {"description": "theta anchors fixed (equality) on all vertex-transitive closure graphs except C7 and Cbar7.",
             "intervals": intervals(model_fix, keys)}
    rf = solve_lp(model_fix, np.zeros(n), extra_ub=target_ub)
    s_fix["target_window"] = {"feasible_eps1e-4": bool(rf.success)}
    if rf.success:
        rmin = solve_lp(model_fix, np.eye(n)[iC7], extra_ub=target_ub)
        rmax = solve_lp(model_fix, -np.eye(n)[iCb7], extra_ub=target_ub)
        s_fix["target_window"]["min_phi_C7"] = float(2.0 ** rmin.fun)
        s_fix["target_window"]["max_phi_Cbar7"] = float(2.0 ** (-rmax.fun))
    out["systems"]["theta_fixed_except_C7_Cbar7"] = s_fix

    # ---- axiom ablation on the base (chi_bar_f anchored) system ----
    abl = {}
    for g in ["P2", "P3", "P4", "duality", "P1concavity"]:
        rr = solve_lp(model, np.zeros(n), extra_ub=target_ub, drop_prefix=(g,))
        entry = {"target_feasible_eps1e-4": bool(rr.success),
                 "intervals": intervals(model, {"C7": iC7, "Cbar7": iCb7, "C5": iC5, "Petbar": iPetb},
                                        drop_prefix=(g,))}
        abl["drop_" + g] = entry
    out["axiom_ablation"] = abl

    # ---- minimal killed / infeasible systems with witnesses ----
    dC9 = tag_for(model, "duality", [iC9, iCb9])
    dC7 = tag_for(model, "duality", [iC7, iCb7])
    p4_cb9_c5 = tag_for(model, "P4", [iCb9, iC5])
    p4_cb9_cb7 = tag_for(model, "P4", [iCb9, iCb7])
    p4_cb7_c5 = tag_for(model, "P4", [iCb7, iC5])
    pinK1 = [(row({iC5: 1.0}), log2(SQRT5)), (row({iC9: 1.0}), log2(4.0))]
    pinK2 = [(row({iCb7: 1.0}), log2(70.0 / 33.0)), (row({iC9: 1.0}), log2(4.0))]
    killed = {}
    # K1
    st = solve_lp(model, np.zeros(n), extra_eq=pinK1)
    kills_K1 = {}
    st_chain = solve_lp(model, np.zeros(n), extra_eq=pinK1,
                        drop_tags=(p4_cb9_cb7, p4_cb9_c5, p4_cb7_c5, dC9))
    # standalone-subset feasibility checks (only the small constraint set, not background)
    def standalone_feasible(rows_eq, rows_ub):
        nvar = 3
        # variables: [x_Cbar9, x_Cbar7, x_C5] or [x_Cbar9,x_Cbar7,x_C9] depending
        return None
    killed["K1_pin_C5_eq_sqrt5_and_C9_eq_4"] = {
        "infeasible": not st.success,
        "status": int(st.status),
        "algebraic_conflict": "Cbar9 <= Cbar7 <= C5 = sqrt(5) and C9*Cbar9 >= 9 with C9=4 force Cbar9 >= 9/4 > sqrt(5).",
        "numeric_witness": {"9_over_4": 2.25, "sqrt5": SQRT5, "gap": 2.25 - SQRT5},
        "rows_used": ["pin x_C5=log2(sqrt5)", "pin x_C9=log2(4)", dC9, p4_cb9_cb7, p4_cb7_c5],
    }
    # K2
    st2 = solve_lp(model, np.zeros(n), extra_eq=pinK2)
    killed["K2_pin_Cbar7_eq_70over33_and_C9_eq_4"] = {
        "infeasible": not st2.success,
        "status": int(st2.status),
        "algebraic_conflict": "Cbar9 <= Cbar7 = 70/33 and C9*Cbar9 >= 9 with C9=4 force Cbar9 >= 9/4 > 70/33.",
        "numeric_witness": {"9_over_4": 2.25, "70_over_33": 70.0 / 33.0, "gap": 2.25 - 70.0 / 33.0},
        "rows_used": ["pin x_Cbar7=log2(70/33)", "pin x_C9=log2(4)", dC9, p4_cb9_cb7],
    }
    # theta-anchored MUS M1: t1 + theta_upper(Cbar7) + duality(C7)
    tagCb = f"theta upper {iCb7}"
    tagC7 = f"theta upper {iC7}"
    t1 = (row({iC7: 1.0}), log2(TH7 - eps))
    t2 = (row({iCb7: -1.0}), -log2(THB7 + eps))
    def feas_th(extra_ub, drop_tags=()):
        return bool(solve_lp(model_th, np.zeros(n), extra_ub=extra_ub, drop_tags=drop_tags).success)
    mus = {}
    mus["M1_C7_target_vs_theta_Cbar7_anchor_and_duality"] = {
        "constraints": ["x_C7 <= log2(vartheta(C7)-1e-4)", "x_Cbar7 <= log2(vartheta(Cbar7))", "x_C7 + x_Cbar7 >= log2(7)"],
        "infeasible_full": not feas_th([t1]),
        "drop_t1_feasible": feas_th([]),
        "drop_theta_anchor_Cbar7_feasible": feas_th([t1], (tagCb,)),
        "drop_duality_C7_feasible": feas_th([t1], (dC7,)),
        "why": "duality gives x_C7 >= log2(7)-x_Cbar7 >= log2(7)-log2(theta(Cbar7)) = log2(theta(C7)), contradicting x_C7 < log2(theta(C7)).",
    }
    mus["M2_Cbar7_target_vs_theta_Cbar7_anchor"] = {
        "constraints": ["x_Cbar7 >= log2(vartheta(Cbar7)+1e-4)", "x_Cbar7 <= log2(vartheta(Cbar7))"],
        "infeasible_full": not feas_th([t2]),
        "drop_anchor_Cbar7_feasible": feas_th([t2], (tagCb,)),
        "drop_target_feasible": feas_th([]),
        "why": "the strict target lower bound directly contradicts the theta upper anchor on Cbar7.",
    }
    mus["theta_upper_without_target_feasible"] = feas_th([])
    mus["C7_target_only_without_duality_feasible"] = feas_th([t1], (dC7,))
    killed["theta_anchored_MUS"] = mus

    # theta_upper drop-axiom target feasibility
    th_abl = {}
    for g in ["duality", "P2", "P3", "P4"]:
        rr = solve_lp(model_th, np.zeros(n), extra_ub=target_ub, drop_prefix=(g,))
        th_abl["drop_" + g] = {"target_feasible_eps1e-4": bool(rr.success)}
    out["theta_upper_axiom_ablation"] = th_abl
    out["killed_systems"] = killed

    # ---- candidate feasibility check ----
    cand_pins = {
        iC5: log2(9.0 / 4.0), iC7: log2(33.0 / 10.0), iCb7: log2(9.0 / 4.0),
        iC9: log2(4.0), iCb9: log2(9.0 / 4.0), iPet: log2(4.0), iPetb: log2(5.0 / 2.0),
    }
    cand_eq = [(row({i: 1.0}), v) for i, v in sorted(cand_pins.items())]
    rcan = solve_lp(model, np.zeros(n), extra_eq=cand_eq)
    cand_summary = {"feasible": bool(rcan.success), "status": int(rcan.status)}
    if rcan.success:
        xc = rcan.x
        eqv = max(abs(np.dot(r, xc) - b) for r, b in zip(model["eq_rows"], model["eq_b"]))
        ubv = max(np.dot(r, xc) - b for r, b in zip(model["ub_rows"], model["ub_b"]))
        cand_summary["max_equality_residual"] = float(eqv)
        cand_summary["max_inequality_violation"] = float(ubv)
        cand_summary["candidate_values"] = {
            "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
            "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
            "C5": 9.0 / 4.0, "C7": 33.0 / 10.0, "Cbar7": 9.0 / 4.0,
            "C5_sq": (9.0 / 4.0) ** 2, "C7_sq": (33.0 / 10.0) ** 2,
            "C7_x_Cbar7": (33.0 / 10.0) * (9.0 / 4.0),
        }
        # save the full finite assignment table in output
        cand_summary["finite_assignment_x"] = {str(i): float(xc[i]) for i in range(n)}
    out["candidate"] = {
        "candidate_id": "P2-W02-POSET-CLOSURE-01",
        "requires_perfect_graph_extension": {"P3": 2.0, "C4": 2.0},
        "feasibility_on_closure": cand_summary,
    }

    # ---- exact closed formulas / notes ----
    out["exact_identities"] = {
        "vartheta_C7": TH7,
        "vartheta_Cbar7": THB7,
        "vartheta_C9": TH9,
        "vartheta_Cbar9": THB9,
        "L_record_d7": L_rec,
        "L_certified_audited": 3.2588407547461085,
        "no_upper_anchor_C5_max_formula": "2^((7/5)*(2-h2(2/7))) = 2^(16/5)*5/7^(7/5)",
        "no_upper_anchor_C5_max": 2.0 ** ((7.0 / 5.0) * (2.0 - h2(2.0 / 7.0))),
        "no_upper_anchor_Pet_max": 2.0 * 2.0 ** ((7.0 / 5.0) * (2.0 - h2(2.0 / 7.0))),
        "candidate_C7_margin_vartheta": TH7 - 3.3,
        "candidate_Cbar7_margin": 2.25 - THB7,
        "candidate_C5_margin_sqrt5": 2.25 - SQRT5,
    }
    out["deterministic"] = True
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=False)
    print("wrote", out_path, "in", round(time.time() - t_start, 3), "s")

if __name__ == "__main__":
    main()
