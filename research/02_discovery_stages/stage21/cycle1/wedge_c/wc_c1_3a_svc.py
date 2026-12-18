#!/usr/bin/env python3
"""Stage 21 C1 Wedge C, Strike 3A: numerical + exact-verified strict vector colourings.

svc(H) = least k with nonzero v_x in R^k, <v_x,v_y> < 0 on every edge xy of H.
Search: L-BFGS on unit vectors, loss = sum_edges relu(cos + margin)^2, random restarts.
A found colouring is rounded to integers (scaled) and verified EXACTLY (integer arithmetic).
Lower bound printed: omega(H) - 1 (pairwise strictly obtuse vectors in R^k number <= k+1).

Usage: wc_c1_3a_svc.py GRAPH k [restarts] [seed]
GRAPH examples: C7^2, C7c^2, C5^2, C5xC7c, C7xC7c, K13^2, C7c^3, C5xC7, C7^3
Writes witnesses to wc_c1_3a_svc_witness_<GRAPH>_k<k>.json when an exact colouring is found.
"""
import itertools, json, sys, os
import numpy as np
from scipy.optimize import minimize


def cyc(n, comp=False):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            if i != j:
                d = (i - j) % n
                e = d in (1, n - 1)
                A[i, j] = (not e) if comp else e
    return A


def star(k):
    A = np.zeros((k + 1, k + 1), dtype=bool)
    A[0, 1:] = A[1:, 0] = True
    return A


def strong(A, B):
    n, m = len(A), len(B)
    IA = A | np.eye(n, dtype=bool)
    IB = B | np.eye(m, dtype=bool)
    C = np.kron(IA, IB).astype(bool)
    np.fill_diagonal(C, False)
    return C


def parse(g):
    base = {"C5": cyc(5), "C7": cyc(7), "C7c": cyc(7, True), "C9": cyc(9), "K2": ~np.eye(2, dtype=bool),
            "K13": star(3), "K14": star(4), "K3": ~np.eye(3, dtype=bool)}
    parts = g.split("x")
    M = None
    for prt in parts:
        if "^" in prt:
            b, e = prt.split("^")
            e = int(e)
        else:
            b, e = prt, 1
        for _ in range(e):
            M = base[b] if M is None else strong(M, base[b])
    return M


def omega_lb(A):
    # greedy-ish clique via networkx max clique (small graphs)
    n = len(A)
    N = [set(np.nonzero(A[i])[0].tolist()) for i in range(n)]
    best = [0]

    def bk(R, P, X):
        if not P and not X:
            best[0] = max(best[0], len(R))
            return
        if len(R) + len(P) <= best[0]:
            return
        u = max(P | X, key=lambda v: len(P & N[v]))
        for v in list(P - N[u]):
            bk(R | {v}, P & N[v], X & N[v])
            P = P - {v}
            X = X | {v}

    bk(set(), set(range(n)), set())
    return best[0]


def search(A, k, restarts=20, seed=0, margin=0.02, iters=3000):
    n = len(A)
    E = np.array([(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]])
    rng = np.random.default_rng(seed)
    best = None

    def f(xflat):
        X = xflat.reshape(n, k)
        nr = np.linalg.norm(X, axis=1) + 1e-12
        U = X / nr[:, None]
        c = np.einsum("ij,ij->i", U[E[:, 0]], U[E[:, 1]])
        h = np.maximum(c + margin, 0.0)
        val = np.sum(h ** 2)
        # grad wrt U
        gc = 2 * h
        GU = np.zeros_like(U)
        np.add.at(GU, E[:, 0], gc[:, None] * U[E[:, 1]])
        np.add.at(GU, E[:, 1], gc[:, None] * U[E[:, 0]])
        # grad wrt X through normalisation
        GX = (GU - np.einsum("ij,ij->i", GU, U)[:, None] * U) / nr[:, None]
        return val, GX.ravel()

    for r in range(restarts):
        x0 = rng.standard_normal(n * k)
        res = minimize(f, x0, jac=True, method="L-BFGS-B", options={"maxiter": iters, "gtol": 1e-12, "ftol": 1e-15})
        X = res.x.reshape(n, k)
        U = X / np.linalg.norm(X, axis=1)[:, None]
        mx = max(U[i] @ U[j] for i, j in E)
        if best is None or mx < best[0]:
            best = (mx, U)
        if mx < -1e-6:
            break
    return best, E


def exact_verify(U, E, scale=10 ** 6):
    Z = np.rint(U * scale).astype(object)
    if any(all(v == 0 for v in Z[i]) for i in range(len(Z))):
        return None
    worst = max(sum(int(a) * int(b) for a, b in zip(Z[i], Z[j])) for i, j in E)
    return Z if worst < 0 else None


def main():
    g = sys.argv[1]
    k = int(sys.argv[2])
    restarts = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    A = parse(g)
    w = omega_lb(A)
    (mx, U), E = search(A, k, restarts, seed)
    Z = exact_verify(U, E) if mx < 0 else None
    print(f"{g}: n={len(A)} |E|={len(E)} omega={w} (svc>={w-1}) k={k}: best max-cos={mx:.6f} exact={'YES' if Z is not None else 'no'}")
    if Z is not None:
        out = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"wc_c1_3a_svc_witness_{g.replace('^','p')}_k{k}.json")
        json.dump({"graph": g, "k": k, "vectors_int": [[int(t) for t in row] for row in Z],
                   "max_edge_inner_product_int": int(max(sum(int(a) * int(b) for a, b in zip(Z[i], Z[j])) for i, j in E))},
                  open(out, "w"))


if __name__ == "__main__":
    main()
