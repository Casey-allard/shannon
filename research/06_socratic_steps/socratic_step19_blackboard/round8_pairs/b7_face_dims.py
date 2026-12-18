"""Seat beta b7.  Idea tested: is the kernel bound of Lemma beta-1 attained (Conjecture beta-C)?
For several small graphs G (and pairs G,H) with strictly complementary theta-SDPs, compare
   dim Lpred = dim( N0_G (x) 1perp + 1perp (x) N0_H )      [upper bound, Lemma beta-1]
with the measured affine dimension of the optimal face of G x H (SVD of many extreme points of the
delta-face, delta = 1e-9; a singular value gap of >= 2 orders of magnitude is required to call a dimension).
Also reports dim L_G (face of the factor itself), which enters as L_G (x) x_H."""
import itertools, math, sys, time, warnings
import numpy as np
import cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob, strong


def data(A):
    n = A.shape[0]
    th, Y, st = th_prob(A)
    y = np.diag(Y)[1:]; X = Y[1:, 1:]
    ev, U = np.linalg.eigh(X); r = int((ev > 1e-6).sum())
    R = U[:, -r:]
    M = np.vstack([np.eye(n) - R @ R.T, np.ones((1, n))]); u, s, vt = np.linalg.svd(M)
    N0 = vt[(s > 1e-6).sum():].T
    return dict(n=n, th=th, y=y, r=r, N0=N0, gap=(ev[-r], ev[-r - 1] if r < n else 0))


def face_dim(A, th, center, ndir, rng, proj=None):
    N = A.shape[0]
    pts = []
    for _ in range(ndir):
        f = rng.normal(size=N)
        if proj is not None:
            f = proj @ f
        val, Y, st = th_prob(A, extra=lambda x: [cp.sum(x) >= th - 1e-9], obj=lambda x: f @ x)
        pts.append(np.diag(Y)[1:])
    d = np.array(pts) - center
    sv = np.linalg.svd(d, compute_uv=False)
    big = sv[sv > 30 * 1e-4]            # delta-face noise is ~ sqrt(1e-9)*O(10) ~ 3e-4
    return len(big), sv


def pair(nameG, AG, nameH, AH, rng):
    dG, dH = data(AG), data(AH)
    n, m = dG["n"], dH["n"]
    P1n = np.eye(n) - np.ones((n, n)) / n; P1m = np.eye(m) - np.ones((m, m)) / m
    Bn = np.linalg.svd(P1n)[0][:, : n - 1]; Bm = np.linalg.svd(P1m)[0][:, : m - 1]
    gens = np.hstack([np.kron(dG["N0"], Bm), np.kron(Bn, dH["N0"])]) if dG["N0"].shape[1] + dH["N0"].shape[1] else np.zeros((n * m, 0))
    pred = int((np.linalg.svd(gens, compute_uv=False) > 1e-9).sum()) if gens.shape[1] else 0
    A2 = strong(AG, AH)
    k, sv = face_dim(A2, dG["th"] * dH["th"], np.kron(dG["y"], dH["y"]), max(pred + 12, 20), rng, proj=np.kron(P1n, P1m))
    gapstr = f"{sv[k-1]:.2e}|{sv[k]:.2e}" if 0 < k < len(sv) else "-"
    print(f"{nameG} x {nameH}: n={n},{m} rankX={dG['r']},{dH['r']} dimN0={dG['N0'].shape[1]},{dH['N0'].shape[1]} "
          f"| Lpred={pred}  measured face dim={k}  (sv gap {gapstr})", flush=True)


def cyc(n):
    C = np.zeros((n, n), int)
    for i in range(n):
        C[i, (i + 1) % n] = C[(i + 1) % n, i] = 1
    return C


def main():
    rng = np.random.default_rng(5)
    t0 = time.time()
    C5, C7 = cyc(5), cyc(7)
    pair("C5", C5, "C5", C5, rng)
    pair("C7", C7, "C5", C5, rng)
    # Theta(3,3,2) graph (seed 100 of b3) and Theta + chord (seed 2)
    def from_edges(n, E):
        A = np.zeros((n, n), int)
        for i, j in E:
            A[i, j] = A[j, i] = 1
        return A
    TH = from_edges(7, [(0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 6), (4, 6), (5, 6)])
    THc = from_edges(7, [(0, 1), (0, 3), (0, 6), (1, 4), (1, 5), (2, 4), (2, 5), (2, 6), (3, 5)])
    pair("Theta332", TH, "Theta332", TH, rng)
    pair("Theta332+chord", THc, "Theta332+chord", THc, rng)
    pair("Theta332", TH, "C5", C5, rng)
    # C5 with a pendant path / other small non-vertex-transitive graphs with theta > alpha
    W5 = from_edges(6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (5, 0), (5, 2)])   # C5 + vertex ~ {0,2}
    pair("C5+v~{0,2}", W5, "C5+v~{0,2}", W5, rng)
    pair("C5+v~{0,2}", W5, "C5", C5, rng)
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
