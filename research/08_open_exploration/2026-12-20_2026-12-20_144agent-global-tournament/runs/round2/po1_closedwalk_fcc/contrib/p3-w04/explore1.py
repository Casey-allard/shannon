#!/usr/bin/env python3
"""Exploration: structure of the P2-W04 closed-walk weighted corner C(G)."""
from __future__ import annotations
import itertools, json, math, os
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection

np.set_printoptions(precision=6, suppress=True, linewidth=200)
A4, A5 = 3.0, -2.23

def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i+1) % n] = True; A[i, (i-1) % n] = True
    return A

def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n-1):
        A[i, i+1] = A[i+1, i] = True
    return A

def complete(n):
    A = np.ones((n, n), dtype=bool); np.fill_diagonal(A, False); return A

def complement(A):
    C = ~A.copy(); np.fill_diagonal(C, False); return C

def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M

def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0]*n
    for i in range(n):
        for j in range(n):
            if A[i, j]: nbr[i] |= 1 << j
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1)); return
        ux = P | X
        u = ux
        best_u, best_cnt = -1, -1
        while u:
            b = u & -u; v = b.bit_length()-1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt: best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand; v = b.bit_length()-1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b; X |= b; cand &= ~b
    bk(0, (1 << n)-1, 0)
    return out

def exact_c4_c5(A):
    n = A.shape[0]
    N = np.zeros((n, n), dtype=object)
    Aint = A.astype(int)
    for i in range(n):
        for j in range(n):
            N[i, j] = int(Aint[i, j]) + (1 if i == j else 0)
    def matpow(M, e):
        R = np.zeros((n, n), dtype=object)
        for i in range(n): R[i, i] = 1
        B = M.copy()
        while e:
            if e & 1:
                R = np.array([[sum(R[i,k]*B[k,j] for k in range(n)) for j in range(n)] for i in range(n)], dtype=object)
            B = np.array([[sum(B[i,k]*B[k,j] for k in range(n)) for j in range(n)] for i in range(n)], dtype=object)
            e >>= 1
        return R
    P4m = matpow(N, 4); P5m = matpow(N, 5)
    c4 = np.array([int(P4m[i, i]) for i in range(n)], dtype=object)
    c5 = np.array([int(P5m[i, i]) for i in range(n)], dtype=object)
    return c4, c5

def weights(A):
    c4, c5 = exact_c4_c5(A)
    w = np.array([float(c4[i])**A4 * float(c5[i])**A5 for i in range(A.shape[0])], dtype=float)
    return c4, c5, w

def qstab_vertices(A):
    """Vertices of QSTAB(G) = {x>=0: x(C)<=1 for maximal cliques C}."""
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    rows = []
    for C in cliques:
        r = np.zeros(n); r[list(C)] = 1.0; rows.append(r)
    cons = np.array(rows)
    rhs = np.ones(len(rows))
    # brute force active sets of size n
    all_rows = []
    all_rhs = []
    for r, v in zip(cons, rhs):
        all_rows.append(r); all_rhs.append(v)
    for i in range(n):
        r = np.zeros(n); r[i] = -1.0
        all_rows.append(r); all_rhs.append(0.0)
    all_rows = np.array(all_rows); all_rhs = np.array(all_rhs)
    verts = []
    m = len(all_rows)
    for comb in itertools.combinations(range(m), n):
        M = all_rows[list(comb)]
        if abs(np.linalg.det(M)) < 1e-10: continue
        x = np.linalg.solve(M, all_rhs[list(comb)])
        if np.all(all_rows @ x <= all_rhs + 1e-8) and np.all(x >= -1e-9):
            # dedupe
            if not any(np.max(np.abs(x - v)) < 1e-8 for v in verts):
                verts.append(x)
    return np.array(verts), cliques

def c_vertices(A):
    """H-rep and vertices with scipy HalfspaceIntersection."""
    n = A.shape[0]
    c4, c5, w = weights(A)
    VQ, cliques = qstab_vertices(A)
    stable_sets = [c for c in maximal_cliques(complement(A)) if c]
    # halfspaces: a.x + b <= 0
    hs = []
    for x in VQ:
        a = x / w
        hs.append(np.append(a, -1.0))  # a.b <= 1
    for S in stable_sets:
        a = np.zeros(n); a[list(S)] = 1.0
        hs.append(np.append(a, -1.0))
    for i in range(n):
        a = np.zeros(n); a[i] = -1.0
        hs.append(np.append(a, 0.0))
    hs = np.array(hs)
    # interior point: uniform small t
    t = 1e-4
    best = None
    for s in [0.01, 0.05, 0.1, 0.2, 0.3]:
        a = np.ones(n) * (s / max(w))
        slack = hs @ np.append(a, 1.0)
        if np.all(slack < 0):
            best = a; break
    if best is None:
        raise RuntimeError('no interior point for '+str(A.shape))
    hi = HalfspaceIntersection(hs, best)
    verts = []
    for v in hi.intersections:
        if np.all(v > -1e-8) and not any(np.max(np.abs(v - u)) < 1e-7 for u in verts):
            verts.append(v)
    return hs, np.array(verts), VQ, stable_sets, c4, c5, w

def phi_from_hrep(A):
    n = A.shape[0]
    c4, c5, w = weights(A)
    VQ, cliques = qstab_vertices(A)
    stable_sets = [c for c in maximal_cliques(complement(A)) if c]
    # variables: b_0..b_{n-1}, t ; maximize t ; b_i >= t ; constraints
    # b_i - t >= 0 -> -b_i + t <= 0
    rows = []; rhs = []
    for x in VQ:
        row = np.zeros(n+1); row[:n] = x / w
        rows.append(row); rhs.append(1.0)
    for S in stable_sets:
        row = np.zeros(n+1); row[list(S)] = 1.0
        rows.append(row); rhs.append(1.0)
    for i in range(n):
        row = np.zeros(n+1); row[i] = -1.0; row[n] = 1.0
        rows.append(row); rhs.append(0.0)
    c = np.zeros(n+1); c[n] = -1.0
    res = linprog(c, A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(0, None)]*n + [(None, None)], method='highs')
    if not res.success: raise RuntimeError(res.message)
    return float(res.x[n]), res.x[:n]

if __name__ == '__main__':
    graphs = {
        'K1': np.zeros((1,1), dtype=bool),
        'K2': complete(2), 'K3': complete(3),
        'Kbar2': np.zeros((2,2), dtype=bool),
        'P3': path(3), 'P4': path(4), 'P5': path(5), 'P6': path(6),
        'C5': cycle(5), 'C7': cycle(7), 'Cbar7': complement(cycle(7)),
    }
    for name, A in graphs.items():
        c4, c5, w = weights(A)
        VQ, cliques = qstab_vertices(A)
        t, b = phi_from_hrep(A)
        try:
            hs, Vc, VQ2, MIS, c4b, c5b, wb = c_vertices(A)
            ok = True; nvc = len(Vc)
        except Exception as e:
            ok = False; nvc = -1
            print('  C vertex enum failed:', e)
        print(f'{name:6s} n={A.shape[0]:2d} w={w} c4={[int(v) for v in c4]} c5={[int(v) for v in c5]} |VQ|={len(VQ)} #cliques={len(cliques)} #MIS={len(maximal_cliques(complement(A)))} phi={1/t:.10f} |V(C)|={nvc}')
        print('    argmax_min_b =', b)
