#!/usr/bin/env python3
"""Scratch: exact/numeric vertex enumeration of C(G) for small unlabeled graphs and
tensor-closure test on pairs via max-weight independent sets of G boxtimes H."""
from __future__ import annotations
import itertools, math, sys, time, json
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

A4, A5 = 3.0, -2.23


def perms(n):
    return list(itertools.permutations(range(n)))


def adj_from_mask(n, mask):
    A = np.zeros((n, n), dtype=bool)
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (mask >> k) & 1:
                A[i, j] = A[j, i] = True
            k += 1
    return A


def canonical(n, A, P):
    best = None
    for p in P:
        val = 0
        for i in range(n):
            for j in range(i + 1, n):
                val = (val << 1) | int(bool(A[p[i], p[j]]))
        if best is None or val < best:
            best = val
    return best


def all_unlabeled(maxn=4):
    out = []
    for n in range(1, maxn + 1):
        m = n * (n - 1) // 2
        P = perms(n)
        seen = {}
        for mask in range(1 << m):
            A = adj_from_mask(n, mask)
            c = canonical(n, A, P)
            if c not in seen:
                seen[c] = A
        for c, A in sorted(seen.items()):
            out.append((n, A))
    return out


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def weights(A):
    n = A.shape[0]
    N = A.astype(float) + np.eye(n)
    c4 = np.round(np.diag(np.linalg.matrix_power(N, 4)), 9)
    c5 = np.round(np.diag(np.linalg.matrix_power(N, 5)), 9)
    return (c4 ** A4) * (c5 ** A5)


def alpha_milp(A):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    cons = []
    if edges:
        rows = np.zeros((len(edges), n))
        for r, (i, j) in enumerate(edges):
            rows[r, i] = rows[r, j] = 1
        cons = [LinearConstraint(rows, -np.inf, 1)]
    res = milp(c=-np.ones(n), constraints=cons, integrality=np.ones(n), bounds=Bounds(0, 1))
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(-res.fun))


def mwis(A, w):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    cons = []
    if edges:
        rows = np.zeros((len(edges), n))
        for r, (i, j) in enumerate(edges):
            rows[r, i] = rows[r, j] = 1
        cons = [LinearConstraint(rows, -np.inf, 1)]
    res = milp(c=-np.asarray(w, float), constraints=cons, integrality=np.ones(n), bounds=Bounds(0, 1))
    if not res.success:
        raise RuntimeError(res.message)
    x = np.round(res.x).astype(int)
    return float(np.dot(w, x)), [i for i in range(n) if x[i]]


def enumerate_polytope_vertices(A_ub, b_ub, tol=1e-8):
    """Brute force all basic feasible vertices of {x: A_ub x <= b_ub}; assumes bounded."""
    A_ub = np.asarray(A_ub, float)
    b_ub = np.asarray(b_ub, float)
    r, n = A_ub.shape
    verts = []
    for comb in itertools.combinations(range(r), n):
        M = A_ub[list(comb)]
        try:
            x = np.linalg.solve(M, b_ub[list(comb)])
        except np.linalg.LinAlgError:
            continue
        if np.any(A_ub @ x > b_ub + 1e-7):
            continue
        if np.any(x < -1e-7):
            continue
        x = np.maximum(x, 0.0)
        dup = False
        for v in verts:
            if np.allclose(v, x, atol=1e-6):
                dup = True
                break
        if not dup:
            verts.append(x)
    return verts


def qstab_vertices(A, tol=1e-8):
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    rows = []
    rhs = []
    for C in cliques:
        r = np.zeros(n)
        for v in C:
            r[v] = 1
        rows.append(r)
        rhs.append(1.0)
    for v in range(n):
        r = np.zeros(n)
        r[v] = -1
        rows.append(r)
        rhs.append(0.0)
    verts = enumerate_polytope_vertices(np.array(rows), np.array(rhs), tol)
    return cliques, verts


def corner_hrep(A):
    n = A.shape[0]
    w = weights(A)
    cliques, qv = qstab_vertices(A)
    # drop zero vertex
    qv = [x for x in qv if np.linalg.norm(x) > 1e-9]
    mis = maximal_cliques(complement(A))
    rows = []
    rhs = []
    # nonnegativity
    for v in range(n):
        r = np.zeros(n)
        r[v] = -1
        rows.append(r)
        rhs.append(0.0)
    # QSTAB° facets: sum_v (x_v/w_v) b_v <= 1
    for x in qv:
        rows.append(np.asarray(x, float) / w)
        rhs.append(1.0)
    # STAB° facets on maximal independent sets: sum_{v in I} b_v <= 1
    for I in mis:
        r = np.zeros(n)
        for v in I:
            r[v] = 1
        rows.append(r)
        rhs.append(1.0)
    return np.array(rows), np.array(rhs), w, cliques, qv, mis


def main():
    maxn = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    graphs = all_unlabeled(maxn)
    print("unlabeled graphs n<=%d: %d (time %.2fs)" % (maxn, len(graphs), time.time() - t0), flush=True)
    data = []
    for idx, (n, A) in enumerate(graphs):
        rows, rhs, w, cliques, qv, mis = corner_hrep(A)
        verts = enumerate_polytope_vertices(rows, rhs)
        # verify each vertex and compute max min
        mm = max(min(v) for v in verts) if verts else 0.0
        phi = 1.0 / mm if mm > 0 else float("inf")
        data.append({"idx": idx, "n": n, "A": A, "w": w, "verts": verts, "phi": phi,
                     "alpha": alpha_milp(A), "qverts": len(qv), "ncons": len(rhs)})
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
        print("idx %2d n%d edges%s |Qv|=%d |V(C)|=%d phi=%.6f alpha=%d cons=%d" %
              (idx, n, edges, len(qv), len(verts), phi, data[-1]["alpha"], len(rhs)), flush=True)
    print("vertex enum time %.2fs" % (time.time() - t0), flush=True)
    # test pairs with nG+nH <= maxn? or all pairs n<=maxn
    bad = []
    maxprod = int(sys.argv[2]) if len(sys.argv) > 2 else 2 * maxn
    tested = 0
    for a in range(len(data)):
        for b in range(a, len(data)):
            x, y = data[a], data[b]
            if x["n"] + y["n"] > maxprod:
                continue
            Aprod = strong_product(x["A"], y["A"])
            nprod = Aprod.shape[0]
            for bi, bv in enumerate(x["verts"]):
                for ci, cv in enumerate(y["verts"]):
                    wprod = np.outer(bv, cv).reshape(-1)
                    # quick upper bound: sum of largest? skip; run MILP
                    val, S = mwis(Aprod, wprod)
                    tested += 1
                    if val > 1.0 + 1e-7:
                        bad.append({"mass": val, "G": x["idx"], "H": y["idx"], "nG": x["n"], "nH": y["n"],
                                    "bi": bi, "ci": ci, "S": S, "val": val})
                        print("VIOLATION mass=%.9f G idx%d H idx%d" % (val, x["idx"], y["idx"]), flush=True)
    print("pairs tested:", tested, "violations:", len(bad), "time %.2fs" % (time.time() - t0), flush=True)
    with open("scratch_vertices_%d_out.json" % maxn, "w") as f:
        json.dump({"maxn": maxn, "bad": bad}, f, indent=2)
    if bad:
        bad.sort(key=lambda z: -z["mass"])
        for z in bad[:5]:
            G, H = data[z["G"]], data[z["H"]]
            print("TOP", z["mass"], "G edges", [(i, j) for i in range(G["n"]) for j in range(i + 1, G["n"]) if G["A"][i, j]],
                  "H edges", [(i, j) for i in range(H["n"]) for j in range(i + 1, H["n"]) if H["A"][i, j]])
            print("b", G["verts"][z["bi"]], "c", H["verts"][z["ci"]], "S", z["S"])


if __name__ == "__main__":
    main()
