"""Exact good-box / skeleton / expansion machinery for arXiv:2402.10025 (Zhu)
and its direct C7 analogue.

Only the Python standard library is used here.  Every relation/check is exact
integer arithmetic; the MILP helpers in the driver use SciPy/HiGHS.
"""
from __future__ import annotations

import itertools
import hashlib
import json

# ---------------------------------------------------------------------------
# Paper definitions (Zhu, arXiv:2402.10025, Section 2)
#
# B(n_1,...,n_k) = [2n_1] x ... x [2n_k]
# partial B = {x in B : some x_i in {1, 2n_i}}
# x ~ y  iff  x = y or |x_i - y_i| = 1 for some i.
# Box is good iff some S subseteq partial B with |S| = 2^k has x ~ y for
# all distinct x,y in S (a "skeleton").
#
# (a;b,c)-expansion: injective psi: B(a) x {1,2} -> B(b,c), maps
# partial B(a) x {1,2} into partial B(b,c), and
#   x ~ y in B(a)  =>  psi(x,i) ~ psi(y,j) for all i,j in {1,2}.
#
# For the complement Cbar_{2n+1} on Z/(2n+1) with coordinates in [2n],
# x ~ y is exactly "x,y are non-adjacent in Cbar_{2n+1} in at least one
# coordinate" (Cbar adjacency = cyclic distance >= 2; non-edge = distance 0
# or 1).  For n=3 this is Cbar_7, a 4-regular graph on 7 vertices, and
# B(3^k) good => S union {0} is independent in Cbar_7^{boxtimes k}.
#
# Direct C7 analogue used below: a genuine C7 box needs 2n_i <= 6 so that
# B(n_i) embeds in Z_7; a boundary skeleton is a subset S of partial B
# pairwise NON-CONFUSABLE in C7^{boxtimes k}, i.e. for distinct x,y there
# is a coordinate with cyclic distance >= 2 (equal coordinates are also
# non-confusable, but distinct points in a genuine box may share one).
# The paper's relation ~ on C7 would be "equal or adjacent in C7 in some
# coordinate" (the complement's non-adjacency); replacing adjacency by the
# independent-pair relation is the natural lift relation for C7 itself.
# ---------------------------------------------------------------------------


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def digest_json(obj) -> str:
    s = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(s).hexdigest()


def cyc7(a: int, b: int) -> int:
    """Cyclic distance on Z/7."""
    d = abs((a - b) % 7)
    return min(d, 7 - d)


# ---------------------------------------------------------------------------
# boxes / boundaries / relations
# ---------------------------------------------------------------------------

def box_points(ns):
    return list(itertools.product(*[range(1, 2 * n + 1) for n in ns]))


def boundary_indices(ns):
    k = len(ns)
    return [i for i in range(k)]


def is_boundary(x, ns):
    return any(x[i] == 1 or x[i] == 2 * ns[i] for i in range(len(ns)))


def boundary_points(ns):
    return [x for x in box_points(ns) if is_boundary(x, ns)]


def comp_related(x, y) -> bool:
    """Paper relation x ~ y on integer boxes (complement non-adjacency)."""
    if x == y:
        return True
    return any(abs(x[i] - y[i]) == 1 for i in range(len(x)))


def c7_indep_pair_int(x, y) -> bool:
    """Non-confusable pair in C7 (coordinates may be arbitrary integers)."""
    if x == y:
        return True
    return any(cyc7(x[i], y[i]) >= 2 for i in range(len(x)))


# ---------------------------------------------------------------------------
# exact maximum clique (Tomita-style bitset branch and bound + greedy colouring)
# ---------------------------------------------------------------------------

def max_clique(adj, n):
    """adj list of int bitmasks, simple undirected graph.
    Returns (omega, one maximum clique as original vertex ids)."""
    best = [0, 0]
    order = sorted(range(n), key=lambda v: -adj[v].bit_count())
    pos = {v: i for i, v in enumerate(order)}
    A = [0] * n
    for i, v in enumerate(order):
        m = adj[v]
        out = 0
        while m:
            b = m & -m
            w = b.bit_length() - 1
            m ^= b
            out |= 1 << pos[w]
        A[i] = out

    def expand(R_mask, R_size, P):
        if P == 0:
            if R_size > best[0]:
                best[0] = R_size
                best[1] = R_mask
            return
        if R_size + P.bit_count() <= best[0]:
            return
        verts = []
        colors = []
        U = P
        color = 0
        while U:
            color += 1
            Q = U
            while Q:
                b = Q & -Q
                v = b.bit_length() - 1
                verts.append(v)
                colors.append(color)
                U ^= b
                Q &= ~(b | A[v])
        for idx in range(len(verts) - 1, -1, -1):
            v = verts[idx]
            if colors[idx] + R_size <= best[0]:
                return
            bit = 1 << v
            if P & bit:
                expand(R_mask | bit, R_size + 1, P & A[v])
                P &= ~bit

    expand(0, 0, (1 << n) - 1)
    clique = [order[i] for i in range(n) if (best[1] >> i) & 1]
    return best[0], clique


def complement_max_skeleton(ns):
    """Exact maximum |S|, S subset boundary, pairwise x~y (paper relation)."""
    pts = boundary_points(ns)
    n = len(pts)
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if comp_related(pts[i], pts[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    omega, cl = max_clique(adj, n)
    return omega, [list(pts[i]) for i in cl], n


def c7_max_boundary_independent(ns, mod7=True):
    """Exact maximum boundary subset pairwise non-confusable in C7^k.

    For n_i <= 3 the box B(n_i) injects into Z_7.  For n_i=4 we keep the
    formal mod-7 image (distinct box points can collide); this is reported
    only as a degenerate sanity check, never used as a C7 witness.
    """
    pts = boundary_points(ns)
    if mod7:
        pts = sorted(set(tuple(v % 7 for v in p) for p in pts))
    else:
        pts = sorted(pts)
    n = len(pts)
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if c7_indep_pair_int(pts[i], pts[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    r, cl = max_clique(adj, n)
    return r, [list(pts[i]) for i in cl], n


# ---------------------------------------------------------------------------
# expansions: paper formulas and exact verifiers
# ---------------------------------------------------------------------------

def bh_expansion(n):
    """Bohman-Holzman (n;n+1,n+1) expansion from Remark 4.2 of Zhu."""
    psi = {}
    for x in range(1, 2 * n + 1):
        for i in (1, 2):
            if x <= n and i == 1:
                y = (x, n + 1)
            elif x > n and i == 1:
                y = (n + 1, x + 2)
            elif x <= n and i == 2:
                y = (2 * n + 3 - x, n + 2)
            else:
                y = (n + 2, 2 * n + 1 - x)
            psi[(x, i)] = y
    return psi


def zhu_expansion(n):
    """Zhu Proposition 2.6 (n;n+1,2n) expansion."""
    psi = {}
    for x in range(1, 2 * n + 1):
        psi[(x, 1)] = (x, 2 * x)
        psi[(x, 2)] = (x + 2, 2 * x - 1)
    return psi


def verify_expansion_comp(psi, a, b, c):
    """Exact exhaustive verification of an (a;b,c)-expansion (paper)."""
    dom = [(x, i) for x in range(1, 2 * a + 1) for i in (1, 2)]
    if set(psi.keys()) != set(dom):
        return {"ok": False, "reason": "domain_mismatch"}
    imgs = [tuple(psi[d]) for d in dom]
    if len(set(imgs)) != len(imgs):
        return {"ok": False, "reason": "not_injective"}
    for x, i in dom:
        y = psi[(x, i)]
        if not (1 <= y[0] <= 2 * b and 1 <= y[1] <= 2 * c):
            return {"ok": False, "reason": "out_of_box", "at": [x, i]}
        if x in (1, 2 * a) and not is_boundary(y, (b, c)):
            return {"ok": False, "reason": "boundary_failure", "at": [x, i], "image": list(y)}
    checked = 0
    pairs = [(x, y) for x in range(1, 2 * a + 1) for y in range(1, 2 * a + 1)
             if comp_related((x,), (y,))]
    for x, y in pairs:
        for i in (1, 2):
            for j in (1, 2):
                checked += 1
                if not comp_related(psi[(x, i)], psi[(y, j)]):
                    return {"ok": False, "reason": "relation_failure",
                            "at": [x, i, y, j], "images": [list(psi[(x, i)]), list(psi[(y, j)])]}
    return {"ok": True, "domain_size": len(dom), "pairs_checked": checked,
            "domain_relation_pairs": len(pairs)}


def verify_expansion_c7(psi, a, b, c, mod7=True):
    """Exact verification of the C7-analogue (a;b,c)-expansion.

    Relation on B(a): non-confusable in C7, x=y or cyclic distance >= 2.
    Target relation in B(b,c): non-confusable in C7^2 (exists coordinate with
    equal values or cyclic distance >= 2).
    """
    dom = [(x, i) for x in range(1, 2 * a + 1) for i in (1, 2)]
    if set(psi.keys()) != set(dom):
        return {"ok": False, "reason": "domain_mismatch"}
    imgs = []
    for d in dom:
        y = tuple(psi[d])
        imgs.append(y)
        if not (1 <= y[0] <= 2 * b and 1 <= y[1] <= 2 * c):
            return {"ok": False, "reason": "out_of_box", "at": list(d), "image": list(y)}
    if len(set(imgs)) != len(imgs):
        return {"ok": False, "reason": "not_injective"}
    for x in range(1, 2 * a + 1):
        for i in (1, 2):
            y = tuple(psi[(x, i)])
            if x in (1, 2 * a) and not is_boundary(y, (b, c)):
                return {"ok": False, "reason": "boundary_failure", "at": [x, i], "image": list(y)}
    pairs = [(x, y) for x in range(1, 2 * a + 1) for y in range(1, 2 * a + 1)
             if c7_indep_pair_int((x % 7,), (y % 7,))]
    checked = 0
    for x, y in pairs:
        for i in (1, 2):
            for j in (1, 2):
                checked += 1
                if not c7_indep_pair_int(psi[(x, i)], psi[(y, j)]):
                    return {"ok": False, "reason": "relation_failure",
                            "at": [x, i, y, j], "images": [list(psi[(x, i)]), list(psi[(y, j)])]}
    return {"ok": True, "domain_size": len(dom), "pairs_checked": checked,
            "domain_relation_pairs": len(pairs)}


def apply_expansion_to_skeleton(S, ns, coord, psi, b, c):
    """Prop 2.5: replace coordinate `coord` (dimension a) by (b,c)."""
    a = ns[coord]
    out = []
    for x in S:
        assert 1 <= x[coord] <= 2 * a
        for i in (1, 2):
            y = list(x[:coord]) + list(psi[(x[coord], i)]) + list(x[coord + 1:])
            out.append(tuple(y))
    new_ns = list(ns[:coord]) + [b, c] + list(ns[coord + 1:])
    return out, tuple(new_ns)


def verify_skeleton_comp(S, ns):
    k = len(ns)
    errs = []
    if len(set(S)) != len(S):
        errs.append("not_distinct")
    if len(S) != 2 ** k:
        errs.append("size_ne_2^k")
    for x in S:
        if not (len(x) == k and all(1 <= x[i] <= 2 * ns[i] for i in range(k))):
            errs.append("out_of_box")
            break
        if not is_boundary(x, ns):
            errs.append("not_boundary")
            break
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if not comp_related(S[i], S[j]):
                errs.append("relation_failure")
                errs.append([list(S[i]), list(S[j])])
                return {"ok": False, "errors": errs[:2]}
    return {"ok": not errs, "errors": errs}


def verify_skeleton_c7(S, ns):
    k = len(ns)
    errs = []
    if len(set(S)) != len(S):
        errs.append("not_distinct")
    for x in S:
        if not (len(x) == k and all(1 <= x[i] <= 2 * ns[i] for i in range(k))):
            errs.append("out_of_box")
            break
        if not is_boundary(x, ns):
            errs.append("not_boundary")
            break
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            if not c7_indep_pair_int(S[i], S[j]):
                errs.append("conflict")
                errs.append([list(S[i]), list(S[j])])
                return {"ok": False, "errors": errs[:2]}
    return {"ok": not errs, "errors": errs}


def down_map_skeleton(S, ns, coord):
    """Prop 2.2 map phi for n_1>1: x -> x if x<=2(n-1), else x-2."""
    n = ns[coord]
    assert n > 1
    out = []
    for x in S:
        y = list(x)
        if y[coord] > 2 * (n - 1):
            y[coord] -= 2
        out.append(tuple(y))
    new_ns = list(ns)
    new_ns[coord] = n - 1
    return out, tuple(new_ns)


# ---------------------------------------------------------------------------
# independent-set checks for witnesses (two exact methods for C7^d)
# ---------------------------------------------------------------------------

def verify_c7_independent_direct(points, d):
    pts = [tuple(p) for p in points]
    if len(set(pts)) != len(pts):
        return {"ok": False, "reason": "duplicate_points"}
    for p in pts:
        if len(p) != d or any(not (0 <= v < 7) for v in p):
            return {"ok": False, "reason": "bad_point"}
    worst = 7
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            # independent in C7^d iff some coordinate is non-adjacent in C7,
            # i.e. cyclic distance != 1
            if not any(cyc7(pts[i][c], pts[j][c]) != 1 for c in range(d)):
                return {"ok": False, "reason": "conflict", "pair": [list(pts[i]), list(pts[j])]}
            worst = min(worst, max(cyc7(pts[i][c], pts[j][c]) for c in range(d)))
    return {"ok": True, "M": len(pts), "d": d, "pairs_checked": len(pts) * (len(pts) - 1) // 2,
            "min_chebyshev_cyclic_distance": worst}


def verify_c7_independent_bitmask(points, d):
    """Method (ii): mark each 3^d closed neighbourhood in a big integer."""
    pts = [tuple(p) for p in points]
    occ = 0
    shifts = [1]
    for _ in range(d):
        shifts.append(shifts[-1] * 7)
    for p in pts:
        idxp = sum(p[c] * shifts[c] for c in range(d))
        # A point p is adjacent-or-equal to an earlier point q iff p lies in
        # the closed neighbourhood of q.  (Common neighbours of two
        # non-adjacent points are allowed; only centre coverage is a conflict.)
        if (occ >> idxp) & 1:
            return {"ok": False, "reason": "centre_covered_by_previous_closed_neighbourhood",
                    "point": list(p)}
        # closed neighbourhood in C7^d: offsets per coordinate in {-1,0,1}
        for delta in itertools.product((-1, 0, 1), repeat=d):
            q = [(p[c] + delta[c]) % 7 for c in range(d)]
            idx = 0
            for c in range(d):
                idx += q[c] * shifts[c]
            occ |= 1 << idx
    return {"ok": True, "M": len(pts), "d": d, "closed_neighbourhood_union_bits": occ.bit_count(),
            "sum_closed_neighbourhood_sizes": len(pts) * (3 ** d)}


def verify_cbar7_independent_direct(points, d):
    """Independent set in Cbar_7^{boxtimes d}: for every pair some coordinate
    has cyclic distance 0 or 1 (non-edge of Cbar_7)."""
    pts = [tuple(p) for p in points]
    if len(set(pts)) != len(pts):
        return {"ok": False, "reason": "duplicate_points"}
    for p in pts:
        if len(p) != d or any(not (0 <= v < 7) for v in p):
            return {"ok": False, "reason": "bad_point"}
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if not any(cyc7(pts[i][c], pts[j][c]) <= 1 for c in range(d)):
                return {"ok": False, "reason": "conflict", "pair": [list(pts[i]), list(pts[j])]}
    return {"ok": True, "M": len(pts), "d": d, "pairs_checked": len(pts) * (len(pts) - 1) // 2}


def verify_cbar7_independent_bitmask(points, d):
    """Closed-neighbourhood bitmask for Cbar_7^d (neighbours have cyclic
    distance >= 2 in a coordinate; closed ball size 5^d)."""
    pts = [tuple(p) for p in points]
    occ = 0
    shifts = [1]
    for _ in range(d):
        shifts.append(shifts[-1] * 7)
    for p in pts:
        idxp = sum(p[c] * shifts[c] for c in range(d))
        if (occ >> idxp) & 1:
            return {"ok": False, "reason": "centre_covered_by_previous_closed_neighbourhood",
                    "point": list(p)}
        # closed neighbourhood in Cbar_7^d: in each coordinate the 5 values
        # at cyclic distance 0 or >=2 from p[c].
        for delta in itertools.product((0, 2, 3, 4, 5), repeat=d):
            q = [(p[c] + delta[c]) % 7 for c in range(d)]
            idx = 0
            for c in range(d):
                idx += q[c] * shifts[c]
            occ |= 1 << idx
    return {"ok": True, "M": len(pts), "d": d, "closed_neighbourhood_union_bits": occ.bit_count(),
            "sum_closed_neighbourhood_sizes": len(pts) * (5 ** d)}


def pullback_along_hom(points, perm):
    """perm: homomorphism C7 -> Cbar7, given as list f(0..6).  Pull back a
    Cbar independent set via f^{-1}; only valid when perm is a permutation."""
    inv = [None] * 7
    for i, v in enumerate(perm):
        inv[v] = i
    if any(v is None for v in inv):
        return None
    return [tuple(inv[v] for v in p) for p in points]


# ---------------------------------------------------------------------------
# homomorphisms of C7 / Cbar7 (exact backtracking over 7^7 maps)
# ---------------------------------------------------------------------------

def edges_c7():
    return [(i, (i + 1) % 7) for i in range(7)]


def edges_cbar7():
    return [(i, j) for i in range(7) for j in range(i + 1, 7)
            if cyc7(i, j) >= 2]


def enumerate_homomorphisms(dom_edges, cod_edges):
    """All f: {0..6}->{0..6} mapping every dom edge to a cod edge."""
    dom_nb = [set() for _ in range(7)]
    for u, v in dom_edges:
        dom_nb[u].add(v)
        dom_nb[v].add(u)
    cod_nb = [set() for _ in range(7)]
    for u, v in cod_edges:
        cod_nb[u].add(v)
        cod_nb[v].add(u)
    out = []
    f = [-1] * 7
    # order vertices 0..6 along the domain path
    order = [0]
    seen = {0}
    while len(order) < 7:
        for w in dom_nb[order[-1]]:
            if w not in seen:
                seen.add(w)
                order.append(w)
                break
    pos = {v: i for i, v in enumerate(order)}

    def rec(depth):
        if depth == 7:
            out.append(tuple(f))
            return
        v = order[depth]
        for c in range(7):
            ok = True
            for u in dom_nb[v]:
                if pos[u] < depth and f[u] not in cod_nb[c]:
                    ok = False
                    break
            if ok:
                f[v] = c
                rec(depth + 1)
        f[v] = -1

    rec(0)
    return out
