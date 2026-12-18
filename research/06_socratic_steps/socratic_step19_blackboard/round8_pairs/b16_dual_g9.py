"""Seat beta b16.  Independent checks of Theorem beta-6 (Delta-C1: aff W_{GxH} = aff W_G (x) aff W_H) on G9 x G9.
(i)  SDP sampling of the dual face W_{G9 x G9} = {w in TH(complement) : <pbar, w> = 1}, pbar a relative-interior
     point of the optimal face (average of sampled face points).  Theorem: affine dimension = (1+2)^2 - 1 = 8.
(ii) J'(G9) from the exact conjugate data (sigma: theta7 -> r2): Z' = {z >= 0 : z - sigma(y) perp sigma(d_G)},
     d_G = {diag S : S symmetric, supported on edges+diagonal, S ker K = 0};  Galois gap gamma = J - J'."""
import itertools, math, sys, time, warnings
import numpy as np, cvxpy as cp, mpmath as mp
sys.argv = [sys.argv[0], "g9"]
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
import b12_defect_general as b12
from b3_excess_formula import th_prob, strong

n, A = b12.n, b12.A
t0 = time.time()
# ---------- (ii) exact conjugate data
X, Z, th, res = b12.polish()
rel = mp.pslq([th ** k for k in range(4)], maxcoeff=10**6, maxsteps=10**6)
roots = sorted(np.roots([float(c) for c in rel[::-1]]).real)
thc = mp.findroot(lambda x: sum(rel[k] * x ** k for k in range(4)), roots[1])     # 1 + r2 = 2.2741...
Xs = np.zeros((n, n)); Xn = np.array(X.tolist(), dtype=float)
for i in range(n):
    for j in range(i, n):
        c = b12.in_field(X[i, j], th)[0]
        Xs[i, j] = Xs[j, i] = float(c[0] + c[1] * thc + c[2] * thc * thc)
y = float(th) * np.diag(Xn); ys = float(thc) * np.diag(Xs)


def dspace(Xm):
    ev, U = np.linalg.eigh(Xm); order = np.argsort(-np.abs(ev)); R = U[:, order[:3]]
    M = np.vstack([np.eye(n) - R @ R.T, np.ones((1, n))]); u, s, vt = np.linalg.svd(M)
    N0 = vt[(s > 1e-9).sum():].T
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    ps = [(i, i) for i in range(n)] + edges
    C = np.zeros((n * N0.shape[1], len(ps)))
    for c, (i, j) in enumerate(ps):
        for k in range(N0.shape[1]):
            C[k * n + i, c] += N0[j, k]
            if i != j:
                C[k * n + j, c] += N0[i, k]
    u, s, vt = np.linalg.svd(C); NS = vt[(s > 1e-9 * s[0]).sum():].T
    Dg = NS[:n, :]                                   # diagonals of the admissible S
    u, s, vt = np.linalg.svd(Dg, full_matrices=False)
    return u[:, : (s > 1e-9).sum()]


d_id, d_sig = dspace(Xn), dspace(Xs)
print(f"dim d_G = {d_id.shape[1]} (identity), {d_sig.shape[1]} (sigma);  1 in d_G: {np.linalg.norm(np.ones(n) - d_id @ (d_id.T @ np.ones(n))):.1e}")
z = cp.Variable(n)
pr = cp.Problem(cp.Minimize(cp.sum(cp.rel_entr(y, z))), [z >= 0, d_sig.T @ (z - ys) == 0])
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    pr.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
J = float(np.sum(y * np.log(y / ys)))
gal = float(th) * math.log(float(th) / float(thc))
print(f"J(G9) = {J:.9f}   J'(G9) = {pr.value:.9f}   Galois value = {gal:.9f}   Galois gap gamma = {J - pr.value:.9f}  [{pr.status}]")
print("   optimal z =", np.round(z.value, 8))
# ---------- (i) SDP sampling of the dual face of the product
th_f = float(th)
A2 = strong(A, A); N = n * n
rng = np.random.default_rng(4)
P1 = np.eye(n) - np.ones((n, n)) / n
pts = []
for k in range(8):
    f = np.kron(P1, P1) @ rng.normal(size=N)
    val, Y2, st = th_prob(A2, extra=lambda x: [cp.sum(x) >= th_f * th_f - 1e-9], obj=lambda x: f @ x)
    pts.append(np.diag(Y2)[1:])
pbar = np.mean(np.array(pts), axis=0)
print(f"pbar: min {pbar.min():.4f}, sum - theta^2 = {pbar.sum() - th_f**2:.1e}   ({time.time()-t0:.0f}s)", flush=True)
Ac = 1 - A2 - np.eye(N, dtype=int)
wpts = []
fails = 0
for k in range(16):
    f = rng.normal(size=N)
    try:
        val, Yw, st = th_prob(Ac, extra=lambda w: [pbar @ w >= 1 - 1e-7], obj=lambda w: f @ w)
        wpts.append(np.diag(Yw)[1:])
    except Exception as e:
        fails += 1
wpts = np.array(wpts)
sv = np.linalg.svd(wpts - 1 / th_f ** 2, compute_uv=False)
print(f"dual face of G9 x G9 ({len(wpts)} samples, {fails} solver failures): singular values")
print("   ", np.array2string(sv, precision=3))
print(f"   affine dimension (sv > 1e-2 * sv_max): {(sv > 1e-2 * sv[0]).sum()}   [Theorem beta-6: 8]")
# containment in the product span
W1 = np.hstack([np.ones((n, 1)) / np.sqrt(n), d_id]); q, _ = np.linalg.qr(W1); WW = np.kron(q, q)
resid = (wpts - 1 / th_f ** 2) - ((wpts - 1 / th_f ** 2) @ WW) @ WW.T
print(f"   max distance of sampled dual-face points from span(d_G (x) d_G): {np.abs(resid).max():.2e}")
print(f"elapsed {time.time()-t0:.0f}s")
