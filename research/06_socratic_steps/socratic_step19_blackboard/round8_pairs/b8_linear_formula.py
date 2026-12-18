"""Seat beta b8.  Theorem beta-3 (linear formula for the excess face), numerical evaluation.
Let N_x = ker(Z_G(x)Z_H + Z_G(x)J + J(x)Z_H) (kernel of the product dual slack).  If G x H has an optimal X*
with range N_x (strict complementarity for the product dual), then the direction space of its optimal face is
   L = { D 1 : D in Sym(N_x), D_uv = 0 on edges uv of G x H, tr D = 0 }.
This script evaluates dim L by exact linear algebra on numerically computed kernels (no SDP on the product),
and prints the kernel bound of Lemma beta-1 for comparison.  b7 measures the same dimension by SDP sampling."""
import itertools, math, sys, time
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob, strong


def factor(A):
    n = A.shape[0]
    th, Y, st = th_prob(A)
    X = Y[1:, 1:]
    ev, U = np.linalg.eigh(X); r = int((ev > 1e-6).sum())
    R = U[:, -r:]
    return dict(n=n, th=th, y=np.diag(Y)[1:], r=r, R=R, Pperp=np.eye(n) - R @ R.T)


def null(M, tol=1e-7):
    u, s, vt = np.linalg.svd(M)
    return vt[(s > tol * max(1.0, s[0])).sum():].T, s


def excess_dim(AG, AH):
    g, h = factor(AG), factor(AH)
    n, m = g["n"], h["n"]; N = n * m
    Jn, Jm = np.ones((n, n)), np.ones((m, m))
    Q = np.kron(g["Pperp"], h["Pperp"]) + np.kron(g["Pperp"], Jm) + np.kron(Jn, h["Pperp"])
    ev, U = np.linalg.eigh(Q)
    d = int((ev < 1e-7).sum())
    B = U[:, :d]                                   # orthonormal basis of N_x
    A2 = strong(AG, AH)
    edges = [(u, v) for u in range(N) for v in range(u + 1, N) if A2[u, v]]
    idx = [(a, b) for a in range(d) for b in range(a, d)]
    # constraint matrix: rows = edges + trace, columns = S_ab (a<=b)
    C = np.zeros((len(edges) + 1, len(idx)))
    for c, (a, b) in enumerate(idx):
        if a == b:
            col = B[:, a][:, None] * B[:, a][None, :]
        else:
            col = B[:, a][:, None] * B[:, b][None, :] + B[:, b][:, None] * B[:, a][None, :]
        C[: len(edges), c] = [col[u, v] for (u, v) in edges]
        C[len(edges), c] = 1.0 if a == b else 0.0
    NS, s = null(C)
    # image of the null space under S -> B S B^T 1
    b1 = B.T @ np.ones(N)
    img = np.zeros((N, NS.shape[1]))
    for k in range(NS.shape[1]):
        S = np.zeros((d, d))
        for c, (a, b) in enumerate(idx):
            S[a, b] = S[b, a] = NS[c, k]
        img[:, k] = B @ (S @ b1)
    sv = np.linalg.svd(img, compute_uv=False) if NS.shape[1] else np.array([])
    dimL = int((sv > 1e-7).sum())
    a1, a2 = g["r"] - 1, h["r"] - 1
    bound = a1 * (m - 1) + (n - 1) * a2 - a1 * a2
    return dict(d=d, nullS=NS.shape[1], dimL=dimL, bound=bound, edges=len(edges), rG=g["r"], rH=h["r"],
                gap=(sv[dimL - 1] if dimL else 0, sv[dimL] if dimL < len(sv) else 0))


def cyc(n):
    C = np.zeros((n, n), int)
    for i in range(n):
        C[i, (i + 1) % n] = C[(i + 1) % n, i] = 1
    return C


def from_edges(n, E):
    A = np.zeros((n, n), int)
    for i, j in E:
        A[i, j] = A[j, i] = 1
    return A


def main():
    C5, C7, C9 = cyc(5), cyc(7), cyc(9)
    TH = from_edges(7, [(0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 6), (4, 6), (5, 6)])
    THc = from_edges(7, [(0, 1), (0, 3), (0, 6), (1, 4), (1, 5), (2, 4), (2, 5), (2, 6), (3, 5)])
    W5 = from_edges(6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 0), (5, 2)])
    cases = [("C5", C5, "C5", C5), ("C7", C7, "C7", C7), ("C7", C7, "C5", C5), ("C9", C9, "C9", C9),
             ("C9", C9, "C7", C7), ("Theta332", TH, "Theta332", TH), ("Theta332+chord", THc, "Theta332+chord", THc),
             ("Theta332", TH, "C5", C5), ("Theta332", TH, "C7", C7), ("C5+v~{0,2}", W5, "C5+v~{0,2}", W5),
             ("C5+v~{0,2}", W5, "C5", C5)]
    for (a, A, b, Bm) in cases:
        t0 = time.time()
        o = excess_dim(A, Bm)
        print(f"{a} x {b}: rankX={o['rG']},{o['rH']} dim N_x={o['d']} edges={o['edges']} | kernel bound={o['bound']}  "
              f"linear formula dim L={o['dimL']}  (sv gap {o['gap'][0]:.1e}|{o['gap'][1]:.1e})  [{time.time()-t0:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
