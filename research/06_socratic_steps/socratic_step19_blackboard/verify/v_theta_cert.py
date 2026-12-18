"""Lead-side independent check of Track M theta certificate for G710.
Rebuilds the graph from the raw vertex list, checks the certificate's edge set,
UB = 32 + lambda_max(J + Z) (Z supported on edges), LB from a repaired primal X."""
import sys, numpy as np
vfile, cfile = sys.argv[1], sys.argv[2]
with open(vfile) as f:
    V = np.array([[int(t) for t in l.replace(',', ' ').split()] for l in f if l.strip()], dtype=np.int64) % 7
n = len(V)
D = np.abs(V[:, None, :] - V[None, :, :]); D = np.minimum(D, 7 - D)
A = (D <= 1).all(axis=2); np.fill_diagonal(A, False)
deg = A.sum(1); iso = int((deg == 0).sum())
c = np.load(cfile)
idx = c["idx_0"]; E = c["edges_0"]; z = c["z_0"]; X = c["X_0"]
sub = A[np.ix_(idx, idx)]
mine = {(i, j) for i, j in zip(*np.nonzero(np.triu(sub)))}
theirs = {(min(a, b), max(a, b)) for a, b in E}
print("n", n, "isolated", iso, "comp", len(idx), "edges mine", len(mine), "match", mine == theirs)
assert mine == theirs and iso + len(idx) == n
m = len(idx)
M = np.ones((m, m))
for (a, b), w in zip(E, z):
    M[a, b] += w / np.sqrt(2.0); M[b, a] += w / np.sqrt(2.0)  # solver stores z_e scaled by sqrt2
ub = np.linalg.eigvalsh(M)[-1] + 1e-8 * m
L = np.linalg.cholesky(ub * np.eye(m) - M)  # PSD confirmation of the UB
Xs = (X + X.T) / 2
for a, b in E: Xs[a, b] = Xs[b, a] = 0.0
lam = np.linalg.eigvalsh(Xs)[0]; t = max(0.0, -lam) + 1e-12
tr = np.trace(Xs); S = Xs.sum()
lb = (S + m * t) / (tr + m * t)
print("theta(G678) in [%.9f, %.9f]" % (lb, ub))
print("theta(G710) in [%.6f, %.6f]  (+%d isolated)" % (iso + lb, iso + ub + 1e-6, iso))
