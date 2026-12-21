#!/usr/bin/env python3
"""Lovasz-theta orthogonal representation seed for C7^2, padded to 11 dims.

Solve the tiny C7 theta SDP  max <J,X> s.t. Tr X=1, X>=0, X_ij=0 for cycle
edges, factor X = V V^* (7 vectors in C^3), tensor to the 49 vectors
v_a (x) v_b in C^9 (zero on confusable pairs of C7^2), pad two zero
coordinates to C^11, and multiply each vertex row by a Z7^2 clock phase
chi_i(a,b)=exp(2*pi*i*(p_i a+q_i b)/7) so all 11 message frames share the
same rho.  The seed has exact zero cross-residual on distinct confusable
pairs; only the u=v diagonal residual is nonzero.
"""
import json, sys, warnings
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
import cvxpy as cp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d11lib as d11

out = HERE.parent / "outputs/arrays"
out.mkdir(parents=True, exist_ok=True)
n = 7
X = cp.Variable((n, n), hermitian=True)
cons = [X >> 0, cp.real(cp.trace(X)) == 1]
for a in range(n):
    cons.append(cp.real(X[a, a]) >= 0)
    for b in ((a + 1) % n,):
        cons.append(cp.real(X[a, b]) == 0)
        cons.append(cp.imag(X[a, b]) == 0)
prob = cp.Problem(cp.Maximize(cp.real(cp.sum(X))), cons)
prob.solve(solver=cp.CLARABEL, verbose=False)
Xv = np.asarray(X.value, dtype=np.complex128)
Xv = 0.5 * (Xv + Xv.conj().T)
w, U = np.linalg.eigh(Xv)
w = np.clip(w, 0.0, None)
keep = w > 1e-9
V7 = U[:, keep] * np.sqrt(w[keep])[None, :]     # 7 x rank
r7 = V7.shape[1]
# tensor to 49 vectors in C^{r7^2}
V49 = np.zeros((49, r7 * r7), dtype=np.complex128)
for a in range(7):
    for b in range(7):
        V49[a * 7 + b] = np.kron(V7[a], V7[b])
# pad to 11 dims
V11 = np.zeros((49, 11), dtype=np.complex128)
V11[:, :V49.shape[1]] = V49
# check orthogonality on confusable distinct pairs
maxedge = 0.0
for u in range(49):
    for v in range(49):
        if u != v and d11.M[u, v] > 0:
            maxedge = max(maxedge, float(abs(np.vdot(V11[u], V11[v]))))
meta = {"theta_C7_sdp_value": float(prob.value),
        "theta_C7_analytic": 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7)),
        "rank_C7_theta": int(r7), "theta_C7sq_expected": float(prob.value ** 2),
        "max_nonconfusable_overlap_abs": maxedge,
        "max_abs_Gram_trace": float(np.max(np.abs(V11.conj().T @ V11)))}
np.savez(out / "theta_seed_vectors.npz", V11=V11, V7=V7)
with open(HERE.parent / "outputs/summaries/theta_seed_meta.json", "w") as f:
    json.dump(meta, f, indent=2)
print(json.dumps(meta, indent=2))

# Build seed frames W_i (49 x 11) with Z7^2 clock phases for 11 messages
rng = np.random.default_rng(11)
phases = rng.integers(0, 7, size=(11, 2))
Q = np.zeros((11, 49, 1, 11), dtype=np.complex128)
for i in range(11):
    p, q = phases[i]
    for u, (a, b) in enumerate(d11.c7sq.VERT):
        phase = np.exp(2j * np.pi * ((p * a + q * b) % 7) / 7.0)
        Q[i, u, 0, :] = phase * V11[u]
# polar-normalise columns per message exactly (they should already be orthonormal
# up to the common Gram X^T whose eigenvalues are 1/49 * theta? normalise anyway)
Q = d11.polar_columns(Q)
th = np.zeros(11)
lam = np.sqrt(d11.softmax(th))
rho, T = d11.betas_from_Q(Q, lam)
v = d11.c7sq.verify_ensemble(rho, T)
print("theta seed verify:", {k: v[k] for k in (
    "cross_product_fro_max", "sum_residual", "min_eig_beta", "min_eig_rho")})
print("Fo", d11.objective_only(Q, th, objective="Fo"),
      "F2", d11.objective_only(Q, th, objective="F2"),
      "lam_min", lam.min(), "lam_max", lam.max())
