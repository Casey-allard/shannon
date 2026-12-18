"""Seat beta b11.  Supplementary checks.
(a) single-graph linear formula: L_G = {D 1 : D in Sym(range X_G), D = 0 on edges, tr D = 0}; must be 0 for
    C7 (Stage 26: one letter is rigid) and for Theta(3,3,2) (single-point face used in b10).
(b) dual face of C7 x C7 (Delta-C1 in its literal form): W = {w in TH(complement) : <x,w> = 1 on the face}.
    The uniform law is in the relative interior of the face, and W_{C7} is the single point 1/theta.  Literal
    Delta-C1 predicts W_{C7^2} = one point; the kernel calculus predicts directions chi_s, s in {+-1,+-2}^2 (16).
    Measured by SDP sampling with the Fourier constraint w_hat(t) = 0 on Z*_2 (<=> <x,w> = 1 on the whole face)."""
import itertools, math, sys, warnings
import numpy as np, cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob, strong
from b8_linear_formula import from_edges, cyc

T7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def single(A):
    n = A.shape[0]
    th, Y, st = th_prob(A); X = Y[1:, 1:]
    ev, U = np.linalg.eigh(X); r = int((ev > 1e-6).sum()); B = U[:, -r:]
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v]]
    idx = [(a, b) for a in range(r) for b in range(a, r)]
    C = np.zeros((len(edges) + 1, len(idx)))
    for c, (a, b) in enumerate(idx):
        col = np.outer(B[:, a], B[:, b]); col = col + col.T if a != b else col
        C[: len(edges), c] = [col[u, v] for (u, v) in edges]
        C[len(edges), c] = 1.0 if a == b else 0.0
    u, s, vt = np.linalg.svd(C); NS = vt[(s > 1e-8 * s[0]).sum():].T
    img = []
    for k in range(NS.shape[1]):
        S = np.zeros((r, r))
        for c, (a, b) in enumerate(idx):
            S[a, b] = S[b, a] = NS[c, k]
        img.append(B @ (S @ (B.T @ np.ones(n))))
    d = int((np.linalg.svd(np.array(img), compute_uv=False) > 1e-7).sum()) if img else 0
    return r, NS.shape[1], d


def dual_face_c7sq():
    C7 = cyc(7); A2 = strong(C7, C7); N = 49
    Ac = 1 - A2 - np.eye(N, dtype=int)
    I, Jm = np.meshgrid(range(7), range(7), indexing="ij")
    rows = []
    for k1 in range(7):
        for k2 in range(7):
            if k1 != 0 and k2 != 0 and (k1 in (3, 4) or k2 in (3, 4)):      # Z*_2
                ph = 2 * np.pi * (k1 * I + k2 * Jm) / 7
                rows.append(np.cos(ph).ravel()); rows.append(np.sin(ph).ravel())
    Fz = np.array(rows)
    rng = np.random.default_rng(3)
    pts = []
    for _ in range(30):
        f = rng.normal(size=N)
        val, Y, st = th_prob(Ac, extra=lambda w: [cp.sum(w) >= 49 / T7 ** 2 - 1e-9, Fz @ w == 0], obj=lambda w: f @ w)
        pts.append(np.diag(Y)[1:])
    d = np.array(pts) - 1 / T7 ** 2
    sv = np.linalg.svd(d, compute_uv=False)
    print("(b) dual face of C7^2: singular values:", np.array2string(sv[:20], precision=3))
    print(f"    affine dimension (sv > 1e-2): {(sv > 1e-2).sum()}  [literal Delta-C1: 0; kernel calculus: <= 16]")
    # which frequencies carry the dual face
    V = np.linalg.svd(d, full_matrices=False)[2][: int((sv > 1e-2).sum())]
    supp = set()
    for k1 in range(7):
        for k2 in range(7):
            ph = 2 * np.pi * (k1 * I + k2 * Jm) / 7
            amp = np.abs(V @ np.exp(1j * ph).ravel()).max()
            if amp > 1e-3:
                supp.add((min(k1, 7 - k1), min(k2, 7 - k2)))
    print("    frequency classes (|k1|,|k2|) present:", sorted(supp))


if __name__ == "__main__":
    for name, A in (("C7", cyc(7)), ("C5", cyc(5)),
                    ("Theta332", from_edges(7, [(0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 6), (4, 6), (5, 6)]))):
        r, ns, d = single(A)
        print(f"(a) {name}: rank X = {r}, dim of admissible D = {ns}, dim L_G = {d}")
    # part (b) (SDP sampling of the dual face of C7^2) made CLARABEL fail on the equality-constrained problem;
    # it is superseded by b14 (linear formula: dual face of C7^2 is the single point 1/theta^2).
