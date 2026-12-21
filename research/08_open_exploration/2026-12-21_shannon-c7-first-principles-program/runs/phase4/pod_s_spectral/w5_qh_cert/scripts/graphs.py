"""Self-contained exact graph constructors and integer-only graph routines.

All adjacency structures are lists of Python sets of integer neighbours, with
vertices 0..n-1.  No external package is imported.
"""
from __future__ import annotations

from itertools import combinations


def cycle_adj(n: int):
    """Adjacency list of the n-cycle C_n."""
    adj = [set() for _ in range(n)]
    for i in range(n):
        adj[i].add((i + 1) % n)
        adj[i].add((i - 1) % n)
    return adj


def complement_adj(adj):
    n = len(adj)
    return [set(j for j in range(n) if j != i and j not in adj[i]) for i in range(n)]


def strong_product_adj(adjA, adjB):
    """Adjacency list of the strong graph product G ⊠ H."""
    nA, nB = len(adjA), len(adjB)
    closedA = [adjA[i] | {i} for i in range(nA)]
    closedB = [adjB[j] | {j} for j in range(nB)]
    n = nA * nB
    adj = [set() for _ in range(n)]
    for i in range(nA):
        for j in range(nB):
            u = i * nB + j
            for i2 in closedA[i]:
                for j2 in closedB[j]:
                    v = i2 * nB + j2
                    if v != u:
                        adj[u].add(v)
    return adj


def strong_power_adj(adj, k: int):
    assert k >= 1
    out = [set(s) for s in adj]
    for _ in range(k - 1):
        out = strong_product_adj(out, adj)
    return out


def adj_from_matrix(M):
    n = len(M)
    return [set(j for j in range(n) if j != i and M[i][j]) for i in range(n)]


def adj_to_matrix(adj):
    n = len(adj)
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in adj[i]:
            M[i][j] = 1
    return M


def verify_simple_adj(adj):
    n = len(adj)
    for i in range(n):
        assert i not in adj[i], f"self loop at {i}"
        for j in adj[i]:
            assert 0 <= j < n and i in adj[j], f"asymmetric edge {i},{j}"
    return True


def edge_list(adj):
    return sorted((i, j) for i in range(len(adj)) for j in adj[i] if i < j)


def is_independent(adj, vertices):
    vs = list(vertices)
    for a, b in combinations(vs, 2):
        if b in adj[a]:
            return False
    return True


def conflict_count(adj, vertices):
    vs = list(vertices)
    return sum(1 for a, b in combinations(vs, 2) if b in adj[a])


def max_independent_exact_bnb(adj, node_cap=None):
    """Exact maximum independent set by branch-and-bound on the complement graph.

    Integer-only.  The bound is a greedy colouring of the candidate clique graph
    in the complement (a standard exact MIS bound).  Returns
    {value, witness, nodes}.  If node_cap is exceeded, raises RuntimeError.
    """
    n = len(adj)
    full = (1 << n) - 1
    # H = compatibility graph: edge means the two vertices may coexist in an independent set
    H = [full ^ (1 << v) ^ sum(1 << u for u in adj[v]) for v in range(n)]

    # initial greedy independent set
    P = full
    cl = []
    while P:
        q = P
        bv, bd = None, -1
        while q:
            l = q & -q
            v = l.bit_length() - 1
            q ^= l
            d = (H[v] & P).bit_count()
            if d > bd:
                bd, bv = d, v
        cl.append(bv)
        P &= H[bv]
    best = [len(cl), list(cl)]
    nodes = [0]

    def colour_bound(P):
        # greedy colouring of H[P]: upper bound on clique size (= independent set size)
        colours = []
        q = P
        while q:
            l = q & -q
            v = l.bit_length() - 1
            q ^= l
            nb = H[v] & P
            c = 0
            while True:
                if c == len(colours):
                    colours.append(0)
                if not (colours[c] & nb):
                    colours[c] |= 1 << v
                    break
                c += 1
        return len(colours)

    def expand(P, cur):
        nodes[0] += 1
        if node_cap is not None and nodes[0] > node_cap:
            raise RuntimeError("node cap exceeded")
        if not P:
            if len(cur) > best[0]:
                best[0] = len(cur)
                best[1] = list(cur)
            return
        if len(cur) + P.bit_count() <= best[0]:
            return
        if len(cur) + colour_bound(P) <= best[0]:
            return
        # branch on a maximum-degree vertex of H[P]
        q = P
        bv, bd = None, -1
        while q:
            l = q & -q
            v = l.bit_length() - 1
            q ^= l
            d = (H[v] & P).bit_count()
            if d > bd:
                bd, bv = d, v
        expand(P & H[bv], cur + [bv])
        expand(P & ~(1 << bv), cur)

    expand(full, [])
    assert is_independent(adj, best[1])
    assert len(best[1]) == best[0]
    return {"value": best[0], "witness": sorted(best[1]), "nodes": nodes[0]}


def alpha_by_exhaustion(adj):
    """Exact alpha for tiny graphs by descending-subset exhaustion. Returns (alpha, witness)."""
    n = len(adj)
    for size in range(n, 0, -1):
        for comb in combinations(range(n), size):
            if is_independent(adj, comb):
                return size, list(comb)
    return 0, []


def build_g27():
    """The 27-line intersection graph G27 = SRG(27,10,1,5) = complement of Schlafli.

    Vertices: a_i (i=0..5), b_i (i=0..5), c_{ij} (0<=i<j<=5), exactly as
    scripts/calibration_suite.py:build_g27.  Two vertices are adjacent iff the
    corresponding lines on a smooth cubic surface intersect.
    """
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27
    n = 27
    adj = [set() for _ in range(n)]

    def meets(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    for i in range(n):
        for j in range(n):
            if i != j and meets(verts[i], verts[j]):
                adj[i].add(j)
                adj[j].add(i)
    verify_simple_adj(adj)
    return verts, adj


def verify_srg(adj, k, lam, mu):
    """Exact integer verification that adj is a simple SRG(n,k,lam,mu)."""
    n = len(adj)
    verify_simple_adj(adj)
    A = adj_to_matrix(adj)
    for i in range(n):
        if len(adj[i]) != k:
            return False, f"degree at {i} is {len(adj[i])} != {k}"
    # A^2 = k I + lam A + mu (J - I - A)
    for i in range(n):
        for j in range(n):
            s = sum(A[i][t] * A[t][j] for t in range(n))
            expected = (k if i == j else 0) + lam * A[i][j] + mu * (1 - (1 if i == j else 0) - A[i][j])
            if s != expected:
                return False, f"A^2 mismatch at {i},{j}: {s} != {expected}"
    return True, "SRG verified exactly"
