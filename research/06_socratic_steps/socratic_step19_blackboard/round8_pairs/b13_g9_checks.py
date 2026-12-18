"""Seat beta b13.  Checks behind the G9 claim (b12):  G9 = C7 + v (twin of vertex 0) + u ~ {0, v}.
(a) the optimal face of G9 is a single point (delta-face spans ~ sqrt(delta); single-graph linear formula = 0);
(b) dimension of the dual face W_{G9} (Galois gap gamma > 0 needs W small);
(c) the optimal face of G9 x G9 has affine dimension equal to the linear-formula value 20 used for sigma(L)
    in b12 (if it were smaller, b12's z-set would be too large and its defect could be an artefact);
(d) automorphism group, orbits and invariant primal rank of G9."""
import itertools, math, sys, time, warnings
import numpy as np, cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob, strong, span
from b8_linear_formula import from_edges, excess_dim
from b11_checks import single

n = 9
E = [(i, (i + 1) % 7) for i in range(7)] + [(7, 0), (8, 1), (8, 6), (7, 8)]
A = from_edges(n, E)
rng = np.random.default_rng(21)
t0 = time.time()
th, Y, st = th_prob(A); y = np.diag(Y)[1:]; X = Y[1:, 1:]
print("theta(G9) =", th, " y =", np.round(y, 8))
auts = [p for p in itertools.permutations(range(n)) if all(A[p[i], p[j]] == A[i, j] for i in range(n) for j in range(i + 1, n))]
P = np.zeros((n, n))
for p in auts:
    M = np.zeros((n, n)); M[list(p), range(n)] = 1; P += M
P /= len(auts)
orb = sorted({tuple(sorted({p[v] for p in auts})) for v in range(n)})
print("(d) |Aut| =", len(auts), "orbits", orb, " invariant rank of X =", int((np.linalg.eigvalsh(P @ X @ P) > 1e-7).sum()),
      " rank X =", int((np.linalg.eigvalsh(X) > 1e-7).sum()))
for delta in (1e-6, 1e-8, 1e-10):
    sp = [span(A, th, rng.normal(size=n), delta)[0] for _ in range(3)]
    print(f"(a) delta={delta:.0e}: random-functional spans of the delta-face of G9: {['%.2e' % s for s in sp]}")
print("(a) single-graph linear formula (rank X, dim admissible D, dim L_G):", single(A))
Ac = 1 - A - np.eye(n, dtype=int)
pts = []
for _ in range(14):
    f = rng.normal(size=n)
    val, Yw, st = th_prob(Ac, extra=lambda w: [y @ w >= 1 - 1e-10], obj=lambda w: f @ w)
    pts.append(np.diag(Yw)[1:])
sv = np.linalg.svd(np.array(pts) - 1 / th, compute_uv=False)
print("(b) dual face W_{G9}: singular values of (w - 1/theta):", np.array2string(sv, precision=3))
o = excess_dim(A, A)
print(f"(c) linear formula for G9 x G9: dim N_x = {o['d']}, kernel bound = {o['bound']}, dim L = {o['dimL']}")
A2 = strong(A, A); N = n * n
P1 = np.eye(n) - np.ones((n, n)) / n
pts = []
for k in range(30):
    f = np.kron(P1, P1) @ rng.normal(size=N)
    val, Y2, st = th_prob(A2, extra=lambda x: [cp.sum(x) >= th * th - 1e-9], obj=lambda x: f @ x)
    pts.append(np.diag(Y2)[1:])
d = np.array(pts) - np.kron(y, y)
sv = np.linalg.svd(d, compute_uv=False)
print("(c) SDP-sampled face of G9 x G9, singular values:", np.array2string(sv[:26], precision=3))
print(f"    affine dimension (sv > 3e-3): {(sv > 3e-3).sum()}")
ev = np.linalg.eigvalsh(Y2[1:, 1:])
print("    eigenvalues > 1e-6 of one near-extreme optimal X of the product:", int((ev > 1e-6).sum()))
print(f"elapsed {time.time()-t0:.1f}s")
