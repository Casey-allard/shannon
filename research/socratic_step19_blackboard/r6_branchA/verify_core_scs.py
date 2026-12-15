"""Independent check (SCS, different formulation: min lambda_max dual + primal) that the
42-vertex induced subgraph of C7^2 found by core_search.py (seed 1) has theta = theta(C7)^2."""
import json, math, warnings
import numpy as np, cvxpy as cp
from graphs import cycle, strong

th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
A = strong(cycle(7), cycle(7))
with open("core_C7xC7_s1.json") as fh:
    core = json.load(fh)["core"]
H = A[np.ix_(core, core)]
N = H.shape[0]
# dual: min t s.t. t I - J - Y >= 0, Y supported on edges of H
iu, ju = np.nonzero(np.triu(H, 1))
y = cp.Variable(len(iu))
Y = 0
E = np.zeros((len(iu), N, N))
Ymat = cp.Variable((N, N), symmetric=True)
cons = []
mask = np.zeros((N, N), dtype=bool); mask[iu, ju] = True; mask[ju, iu] = True
cons += [Ymat[i, j] == 0 for i in range(N) for j in range(i, N) if not mask[i, j]]
t = cp.Variable()
cons += [t * np.eye(N) - np.ones((N, N)) - Ymat >> 0]
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    pd = cp.Problem(cp.Minimize(t), cons); pd.solve(solver="SCS", eps=1e-10, max_iters=400000)
# rigorous-ish: certify upper bound by exact eigenvalue of the returned dual (any Y on edges gives theta <= lambda_max(J+Y))
Yv = np.array(Ymat.value); Yv = (Yv + Yv.T) / 2; Yv[~mask] = 0
ub = np.linalg.eigvalsh(np.ones((N, N)) + Yv)[-1]
# primal lower bound: any feasible B gives <J,B>; project SCS primal onto feasibility
B = cp.Variable((N, N), symmetric=True)
cb = [B >> 0, cp.trace(B) == 1] + [B[i, j] == 0 for i, j in zip(iu, ju)]
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    pp = cp.Problem(cp.Maximize(cp.sum(B)), cb); pp.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12, max_iter=500)
Bv = np.array(B.value); Bv = (Bv + Bv.T) / 2; Bv[mask] = 0
w, U = np.linalg.eigh(Bv); w = np.clip(w, 0, None); Bp = (U * w) @ U.T; Bp[mask] = 0
# after zeroing edges again Bp may lose PSD slightly; shift by min eig and renormalise
lm = min(0.0, np.linalg.eigvalsh(Bp)[0]); Bp = Bp - lm * np.eye(N); Bp /= np.trace(Bp)
lb = Bp.sum()
print(f"|H| = {N}; theta(C7)^2 = {th7**2:.12f}")
print(f"SCS dual value {pd.value:.10f}; certified upper bound lambda_max(J+Y) = {ub:.10f}")
print(f"certified lower bound <J,B> (projected feasible B) = {lb:.10f}")
print(f"gap to theta^2: lb - theta^2 = {lb - th7**2:.3e}; ub - theta^2 = {ub - th7**2:.3e}")
