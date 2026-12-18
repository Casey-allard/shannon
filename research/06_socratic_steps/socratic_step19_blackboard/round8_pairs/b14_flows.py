"""Seat beta b14.  Theorem beta-5 (dual excess = edge flows), numerical evaluation by linear algebra.
For a graph G with max-rank optimal primal X (X 1 = y > 0), N0 = range(X) cap 1perp = ker K_G, U = N0^perp:
   Sym_E(U) = { S symmetric, supported on E(G) u diagonal, S N0 = 0 }      (contains every optimal dual K)
   Alt_E(U) = { A antisymmetric, supported on E(G), A N0 = 0 }             ("edge flows")
   s_G = span{ S y } mod R1 ,   a_G = span{ A y }.
Lemma (dual linear formula): directions of the dual face W_G lie in s_G (equality under strict complementarity).
Theorem beta-5: if ker K_{GxH} = ker(K_G (x) K_H), then
   directions of W_{GxH}  subset  (R1 + s_G) (x) (R1 + s_H)  +  a_G (x) a_H     (mod R 1(x)1).
So a product of gadgets with s = 0 and a = 0 ("flow-free") has the trivial dual face {1/theta}.
Checks: positive control G1 = C7 u C7bar + matching (dual face is a segment: dim s must be 1);
direct evaluation of the product formula for G9 x G9 and C7 x C7 (must give 0)."""
import itertools, json, math, sys, time
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob, strong
from b8_linear_formula import from_edges, cyc


def null(M, tol=1e-8):
    if M.shape[1] == 0:
        return np.zeros((0, 0))
    u, s, vt = np.linalg.svd(M)
    rk = int((s > tol * max(1.0, s[0])).sum())
    return vt[rk:].T


def base(A):
    n = A.shape[0]
    th, Y, st = th_prob(A)
    X = Y[1:, 1:]; y = np.diag(Y)[1:]
    ev, Uv = np.linalg.eigh(X); r = int((ev > 1e-6).sum()); R = Uv[:, -r:]
    M = np.vstack([np.eye(n) - R @ R.T, np.ones((1, n))]); u, s, vt = np.linalg.svd(M)
    N0 = vt[(s > 1e-6).sum():].T
    return th, y, r, N0


def spaces(A, y, N0):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    a = N0.shape[1]
    # symmetric: params diag (n) + edges
    ps = [(i, i) for i in range(n)] + edges
    Cs = np.zeros((n * a, len(ps)))
    for c, (i, j) in enumerate(ps):
        for k in range(a):
            Cs[k * n + i, c] += N0[j, k]
            if i != j:
                Cs[k * n + j, c] += N0[i, k]
    NSs = null(Cs) if a else np.eye(len(ps))
    Sy = []
    for k in range(NSs.shape[1]):
        S = np.zeros((n, n))
        for c, (i, j) in enumerate(ps):
            S[i, j] = S[j, i] = NSs[c, k]
        Sy.append(S @ y)
    Sy = np.array(Sy).T if Sy else np.zeros((n, 0))
    P1 = np.eye(n) - np.ones((n, n)) / n
    svs = np.linalg.svd(P1 @ Sy, compute_uv=False) if Sy.shape[1] else np.array([])
    ds = int((svs > 1e-4).sum())
    Ca = np.zeros((n * a, len(edges)))
    for c, (i, j) in enumerate(edges):
        for k in range(a):
            Ca[k * n + i, c] += N0[j, k]
            Ca[k * n + j, c] -= N0[i, k]
    NSa = null(Ca) if (a and edges) else np.eye(len(edges))
    Ay = []
    for k in range(NSa.shape[1]):
        Am = np.zeros((n, n))
        for c, (i, j) in enumerate(edges):
            Am[i, j] = NSa[c, k]; Am[j, i] = -NSa[c, k]
        Ay.append(Am @ y)
    Ay = np.array(Ay).T if Ay else np.zeros((n, 0))
    sva = np.linalg.svd(Ay, compute_uv=False) if Ay.shape[1] else np.array([])
    da = int((sva > 1e-4).sum())
    return dict(edges=len(edges), dimSym=NSs.shape[1], dim_s=ds, dimAlt=NSa.shape[1], dim_a=da, svs=svs, sva=sva)


def report(name, A):
    th, y, r, N0 = base(A)
    o = spaces(A, y, N0)
    print(f"{name}: n={A.shape[0]} |E|={o['edges']} theta={th:.6f} rank X={r} dim N0={N0.shape[1]} min y={y.min():.3f} | "
          f"dim Sym_E(U)={o['dimSym']} dim s={o['dim_s']} | dim Alt_E(U)={o['dimAlt']} dim a={o['dim_a']}  [sv(Sy mod 1)={np.array2string(o['svs'][:4], precision=1)} sv(Ay)={np.array2string(o['sva'][:3], precision=1)}]", flush=True)
    return th, y, r, N0


def product_direct(name, A):
    th, y, r, N0 = base(A)
    n = A.shape[0]
    A2 = strong(A, A)
    N0p = np.hstack([np.kron(N0, np.eye(n)), np.kron(np.eye(n), N0)])
    u, s, vt = np.linalg.svd(N0p, full_matrices=False); N0p = u[:, : (s > 1e-9).sum()]
    o = spaces(A2, np.kron(y, y), N0p)
    print(f"   direct product formula for {name} x {name}: dim ker(K(x)K)={N0p.shape[1]} dim Sym_E(U_P)={o['dimSym']} dim s_P={o['dim_s']} "
          f"dim Alt_E(U_P)={o['dimAlt']} dim a_P={o['dim_a']}   => dual face directions of the product: {o['dim_s']}  [sv={np.array2string(o['svs'][:10], precision=1)}]", flush=True)


def bic(Sa, Sb, T):
    A = np.zeros((14, 14), int)
    for i in range(7):
        for j in range(7):
            if (j - i) % 7 in Sa and i != j:
                A[i, j] = A[j, i] = 1
            if (j - i) % 7 in Sb and i != j:
                A[7 + i, 7 + j] = A[7 + j, 7 + i] = 1
            if (j - i) % 7 in T:
                A[i, 7 + j] = A[7 + j, i] = 1
    return A


def main():
    C7, C5 = cyc(7), cyc(5)
    G9 = from_edges(9, [(i, (i + 1) % 7) for i in range(7)] + [(7, 0), (8, 1), (8, 6), (7, 8)])
    TH = from_edges(7, [(0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 6), (4, 6), (5, 6)])
    S49 = strong(C7, C7)
    D = [7 * i + (i + d) % 7 for d in range(6) for i in range(7)]
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r6_branchA/core_C7xC7_s1.json") as fh:
        core = json.load(fh)["core"]
    report("C5", C5)
    report("C7", C7)
    report("C7bar", 1 - C7 - np.eye(7, dtype=int))
    report("C7 x C7", S49)
    report("Theta332", TH)
    report("G9", G9)
    report("Gmix", bic({1, 6}, {2, 5}, {0}))
    report("G1 (split control)", bic({1, 6}, {1, 6, 3, 4}, {0}))
    report("D_0..5 (42 vertices)", S49[np.ix_(D, D)])
    report("42-core s1", S49[np.ix_(core, core)])
    product_direct("C7", C7)
    product_direct("G9", G9)
    product_direct("Theta332", TH)


if __name__ == "__main__":
    main()
