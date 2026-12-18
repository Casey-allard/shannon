"""Graph constructions for Seat A (round 6). Plain numpy adjacency matrices."""
import itertools
import numpy as np


def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def complement(A):
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=int)).astype(int)


def strong(A, B):
    """Strong product adjacency: (A+I)x(B+I) - I."""
    na, nb = A.shape[0], B.shape[0]
    M = np.kron(A + np.eye(na, dtype=int), B + np.eye(nb, dtype=int)) - np.eye(na * nb, dtype=int)
    return M.astype(int)


def g27_meeting():
    """27 lines on a cubic surface; adjacent iff the lines meet. srg(27,10,1,5) = Haemers' G27."""
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + \
            [("c", p) for p in itertools.combinations(range(6), 2)]

    def meet(u, v):
        tu, xu = u
        tv, xv = v
        if u == v:
            return False
        if tu == tv and tu in "ab":
            return False
        if {tu, tv} == {"a", "b"}:
            return xu != xv
        if tu == "c" and tv == "c":
            return len(set(xu) & set(xv)) == 0
        # one of a/b and one c
        if tu == "c":
            xu, xv = xv, xu
        return xu in xv

    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(n):
            if meet(verts[i], verts[j]):
                A[i, j] = 1
    return A


def johnson_intersect(n, k, t):
    """k-subsets of [n], adjacent iff |A cap B| == t."""
    verts = list(itertools.combinations(range(n), k))
    N = len(verts)
    S = [set(v) for v in verts]
    A = np.zeros((N, N), dtype=int)
    for i in range(N):
        for j in range(i + 1, N):
            if len(S[i] & S[j]) == t:
                A[i, j] = A[j, i] = 1
    return A, verts


def check_srg(A):
    n = A.shape[0]
    deg = A.sum(1)
    A2 = A @ A
    lam = {int(A2[i, j]) for i in range(n) for j in range(n) if i != j and A[i, j]}
    mu = {int(A2[i, j]) for i in range(n) for j in range(n) if i != j and not A[i, j]}
    return set(deg.tolist()), lam, mu
