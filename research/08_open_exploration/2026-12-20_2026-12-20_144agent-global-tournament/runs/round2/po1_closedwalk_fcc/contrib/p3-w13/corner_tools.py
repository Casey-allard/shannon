#!/usr/bin/env python3
"""Exact/float tools for the P2-W04 closed-walk corner C(G).

Object (Round-1 manifest P2-W04-CLOSEDWALK-FCC):
    N(G)=I+A_G,  c_j(v,G)=((N(G))^j)_{vv},  w_v(G)=c4(v,G)^3 * c5(v,G)^(-2.23)
    QSTAB(G) = {x>=0 : sum_{v in C} x_v <= 1 for every clique C of G}
    QSTAB(G)^circ = downward closure of conv{1_C : C clique}
                  = {q>=0 : q.x <= 1 for all x in QSTAB(G)}
    STAB(G)^circ = {b>=0 : sum_{v in I} b_v <= 1 for every independent set I}
    C(G) = D_{w(G)} QSTAB(G)^circ  cap  STAB(G)^circ.

This module enumerates:
  * all unlabeled graphs on n <= 5 vertices (canonical under S_n),
  * exact rational vertices of the fractional stable-set polytope QSTAB(G),
  * float vertices of the polytope C(G),
  * maximal independent sets of strong products (for closure tests).
It is used only for finite numerical counterexample search; finite checks are
not proofs.
"""
from __future__ import annotations

import itertools
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection


# --------------------------------------------------------------------------- graphs
def empty_adj(n: int) -> tuple[int, ...]:
    return tuple(0 for _ in range(n))


def complete_adj(n: int) -> tuple[int, ...]:
    full = (1 << n) - 1
    return tuple(full ^ (1 << i) for i in range(n))


def adj_from_edges(n: int, edges) -> tuple[int, ...]:
    a = [0] * n
    for u, v in edges:
        if u == v:
            continue
        a[u] |= 1 << v
        a[v] |= 1 << u
    return tuple(a)


def complement(adj: tuple[int, ...], n: int) -> tuple[int, ...]:
    full = (1 << n) - 1
    return tuple((full ^ (1 << i)) & ~adj[i] for i in range(n))


def degrees(adj: tuple[int, ...], n: int) -> list[int]:
    return [adj[i].bit_count() for i in range(n)]


def canonical_key(adj: tuple[int, ...], n: int) -> tuple[int, ...]:
    """Canonical adjacency among all vertex permutations (min bitmask tuple)."""
    best = None
    for perm in itertools.permutations(range(n)):
        inv = [0] * n
        for i, p in enumerate(perm):
            inv[p] = i
        out = []
        for i in range(n):
            m = 0
            ai = adj[perm[i]]
            for j in range(n):
                if (ai >> perm[j]) & 1:
                    m |= 1 << j
            out.append(m)
        key = tuple(out)
        if best is None or key < best:
            best = key
    return best  # type: ignore[return-value]


def graphs_up_to(nmax: int, nmin: int = 1):
    """Return list of (n, canonical_adj) for all unlabeled graphs nmin..nmax."""
    seen = set()
    out = []
    for n in range(nmin, nmax + 1):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for mask in range(1 << len(pairs)):
            edges = [pairs[b] for b in range(len(pairs)) if (mask >> b) & 1]
            adj = adj_from_edges(n, edges)
            key = canonical_key(adj, n)
            if (n, key) not in seen:
                seen.add((n, key))
                out.append((n, key))
    return out


def graph_name(n: int, adj: tuple[int, ...]) -> str:
    """Short descriptive name for common graphs, else canonical edge list."""
    deg = degrees(adj, n)
    full = (1 << n) - 1
    if all(d == 0 for d in deg):
        return f"E{n}"
    if all(d == n - 1 for d in deg):
        return f"K{n}"
    # cycle
    if n >= 3 and all(d == 2 for d in deg):
        # connected 2-regular is a cycle (all n<=5 connected unless n=... )
        start = 0
        prev = -1
        cur = 0
        ok = True
        visited = set()
        for _ in range(n):
            visited.add(cur)
            nxts = [j for j in range(n) if (adj[cur] >> j) & 1 and j != prev]
            if not nxts:
                ok = False
                break
            nxt = nxts[0]
            prev, cur = cur, nxt
        if ok and cur == start and len(visited) == n:
            return f"C{n}"
    if all(d == deg[0] for d in deg):
        return f"reg{n}_d{deg[0]}"
    es = [(i, j) for i in range(n) for j in range(i + 1, n) if (adj[i] >> j) & 1]
    return f"n{n}_m{len(es)}_" + "_".join(f"{u}{v}" for u, v in es)


# ----------------------------------------------------------------------- cliques
def maximal_cliques(adj: tuple[int, ...], n: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []

    def bk(r: int, p: int, x: int) -> None:
        if not p and not x:
            out.append(tuple(i for i in range(n) if (r >> i) & 1))
            return
        ux = p | x
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (p & adj[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = p & ~adj[best_u] if best_u >= 0 else p
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(r | b, p & adj[v], x & adj[v])
            p &= ~b
            x |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def maximal_independent_sets(adj: tuple[int, ...], n: int) -> list[tuple[int, ...]]:
    return maximal_cliques(complement(adj, n), n)


def strong_product(adj_a: tuple[int, ...], na: int,
                   adj_b: tuple[int, ...], nb: int) -> tuple[int, ...]:
    """Strong product G boxtimes H; vertex (i,j) indexed i*nb+j."""
    out = []
    for i in range(na):
        for j in range(nb):
            m = 0
            for k in range(na):
                for l in range(nb):
                    if k == i and l == j:
                        continue
                    ak = k == i or ((adj_a[i] >> k) & 1)
                    bl = l == j or ((adj_b[j] >> l) & 1)
                    if ak and bl:
                        m |= 1 << (k * nb + l)
            out.append(m)
    return tuple(out)


# ------------------------------------------------------------ exact rational LP
def solve_fraction(mat: list[list[Fraction]], rhs: list[Fraction]):
    """Solve square linear system exactly; return solution or None if singular."""
    n = len(rhs)
    a = [list(mat[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        a[col] = [v / pv for v in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [a[r][j] - f * a[col][j] for j in range(n + 1)]
    return [a[i][n] for i in range(n)]


def qstab_vertices(adj: tuple[int, ...], n: int):
    """Exact rational vertices of QSTAB(G) = {x>=0: sum_{v in C} x_v<=1 for cliques C}."""
    cliques = [c for c in maximal_cliques(adj, n) if c]
    constraints: list[tuple[list[Fraction], Fraction, bool]] = []
    # (coeffs, rhs, is_le).  nonnegativity: -x_i <= 0
    for i in range(n):
        row = [Fraction(0)] * n
        row[i] = Fraction(-1)
        constraints.append((row, Fraction(0), True))
    for c in cliques:
        row = [Fraction(0)] * n
        for v in c:
            row[v] = Fraction(1)
        constraints.append((row, Fraction(1), True))
    verts = []
    seen = set()
    m = len(constraints)
    for comb in itertools.combinations(range(m), n):
        mat = [constraints[k][0] for k in comb]
        rhs = [constraints[k][1] for k in comb]
        sol = solve_fraction(mat, rhs)
        if sol is None:
            continue
        ok = True
        for row, b, _ in constraints:
            val = sum(row[i] * sol[i] for i in range(n))
            if val > b:
                ok = False
                break
        if ok:
            key = tuple(sol)
            if key not in seen:
                seen.add(key)
                verts.append(tuple(sol))
    return verts


# ------------------------------------------------------------- weights and corner
def closed_walk_diagonals(adj: tuple[int, ...], n: int, jmax: int = 5):
    """Exact integer diag ((I+A)^j) for j=0..jmax."""
    N = [[1 if (i == k or ((adj[i] >> k) & 1)) else 0 for k in range(n)] for i in range(n)]
    cur = [[1 if i == k else 0 for k in range(n)] for i in range(n)]
    diags = {}
    for j in range(1, jmax + 1):
        cur = [[sum(cur[i][t] * N[t][k] for t in range(n)) for k in range(n)] for i in range(n)]
        diags[j] = [cur[i][i] for i in range(n)]
    return diags


def weights_decimal(adj: tuple[int, ...], n: int, prec: int = 90) -> list[Decimal]:
    diags = closed_walk_diagonals(adj, n, 5)
    c4, c5 = diags[4], diags[5]
    with localcontext() as ctx:
        ctx.prec = prec
        expo = Decimal("2.23")
        out = []
        for a, b in zip(c4, c5):
            w = (Decimal(a) ** 3) / ((Decimal(b).ln() * expo).exp())
            out.append(+w)
    return out


def corner_constraints_float(adj, n, w, qverts=None):
    """H-rep of C(G): list of (row, rhs) meaning row.b <= rhs."""
    if qverts is None:
        qverts = qstab_vertices(adj, n)
    mis = [c for c in maximal_independent_sets(adj, n) if c]
    cons = []
    for i in range(n):
        row = np.zeros(n)
        row[i] = -1.0
        cons.append((row, 0.0))
    for x in qverts:
        row = np.array([float(x[i]) / float(w[i]) for i in range(n)], dtype=float)
        if np.all(row == 0):
            continue
        cons.append((row, 1.0))
    for I in mis:
        row = np.zeros(n)
        for v in I:
            row[v] = 1.0
        cons.append((row, 1.0))
    return cons


def polytope_vertices(cons, n, tol=1e-7):
    """Enumerate vertices of {b: row.b <= rhs} by solving n active constraints."""
    verts = []
    seen = set()
    m = len(cons)
    rows = [c[0] for c in cons]
    rhs = [c[1] for c in cons]
    for comb in itertools.combinations(range(m), n):
        A = np.array([rows[k] for k in comb], dtype=float)
        b = np.array([rhs[k] for k in comb], dtype=float)
        if abs(np.linalg.det(A)) < 1e-12:
            continue
        try:
            sol = np.linalg.solve(A, b)
        except np.linalg.LinAlgError:
            continue
        ok = True
        for r, s in zip(rows, rhs):
            if float(r @ sol) > s + 1e-7:
                ok = False
                break
        if ok:
            key = tuple(np.round(sol, 8))
            if key not in seen:
                seen.add(key)
                verts.append(sol)
    return verts


def polytope_vertices_hs(cons, n):
    """Enumerate all vertices of a bounded full-dimensional H-polytope via Qhull."""
    if n == 1:
        lo, hi = 0.0, float("inf")
        for row, rhs in cons:
            a, r = float(row[0]), float(rhs)
            if abs(a) < 1e-15:
                if r < -1e-12:
                    raise ValueError("infeasible 1-D polytope")
            elif a > 0:
                hi = min(hi, r / a)
            else:
                lo = max(lo, r / a)
        return [np.array([lo]), np.array([hi])]
    hs = []
    A = []
    b = []
    for row, rhs in cons:
        r = np.asarray(row, dtype=float)
        if np.max(np.abs(r)) < 1e-14:
            if rhs < -1e-12:
                raise ValueError("infeasible polytope")
            continue
        A.append(r)
        b.append(float(rhs))
        hs.append(np.append(r, -float(rhs)))
    A = np.array(A)
    b = np.array(b)
    norms = np.sqrt((A * A).sum(axis=1))
    # Chebyshev centre: max r with A x + ||a_i|| r <= b
    res = linprog(np.r_[np.zeros(n), -1.0],
                  A_ub=np.column_stack([A, norms]), b_ub=b,
                  bounds=[(None, None)] * n + [(0, None)], method="highs")
    if res.success and res.x[-1] > 1e-12:
        x0 = res.x[:n]
    else:
        x0 = np.full(n, 1e-5)
        for _ in range(80):
            if np.all(A @ x0 < b - 1e-11):
                break
            x0 *= 0.5
    hi = HalfspaceIntersection(np.array(hs, dtype=float), x0)
    out = []
    seen = set()
    for v in hi.intersections:
        if float(v.min()) < -1e-6:
            continue
        key = tuple(np.round(v, 7))
        if key not in seen:
            seen.add(key)
            out.append(v)
    return out


def corner_vertices(adj, n, prec: int = 90, tol: float = 1e-7):
    """Vertex list of C(G) (float64; use weights_decimal for high precision checks)."""
    if n == 1:
        return [np.array([0.0]), np.array([1.0])]
    w = weights_decimal(adj, n, prec)
    qv = qstab_vertices(adj, n)
    cons = corner_constraints_float(adj, n, w, qv)
    return polytope_vertices_hs(cons, n)


# -------------------------------------------------------- max weight independent
def max_weight_independent_set(adj: tuple[int, ...], n: int, weights):
    """Exact max-weight independent set by branch and bound (positive weights)."""
    # order vertices by weight descending for fast incumbent? Exact BnB over include/exclude.
    # Simple recursion with bitmask candidates; n small (<= 25).
    best = [0.0]
    best_mask = [0]
    # precompute order
    order = sorted(range(n), key=lambda i: -weights[i])
    # branch on candidates as bitmask in original indexing
    import sys
    sys.setrecursionlimit(10000)

    def rec(mask: int, allowed: int, cur: float, curmask: int) -> None:
        if cur > best[0] + 1e-15:
            best[0] = cur
            best_mask[0] = curmask
        # upper bound: cur + sum weights of all allowed
        ub = cur
        a = allowed
        while a:
            b = a & -a
            i = b.bit_length() - 1
            ub += weights[i]
            a &= ~b
        if ub <= best[0] + 1e-15 or not allowed:
            return
        # pick highest weight allowed vertex
        v = -1
        a = allowed
        bestw = -1.0
        while a:
            b = a & -a
            i = b.bit_length() - 1
            if weights[i] > bestw:
                bestw = weights[i]
                v = i
            a &= ~b
        vb = 1 << v
        # include v: remove v and its neighbors from allowed
        rec(mask | vb, allowed & ~vb & ~adj[v], cur + weights[v], curmask | vb)
        # exclude v
        rec(mask, allowed & ~vb, cur, curmask)

    rec(0, (1 << n) - 1, 0.0, 0)
    return best[0], best_mask[0]
