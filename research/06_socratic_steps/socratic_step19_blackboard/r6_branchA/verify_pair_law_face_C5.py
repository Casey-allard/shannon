# C5 calibration variant of verify_pair_law_face.py (theta(C5)^2 = 5).
"""Method (ii) for the pair-law ranges: exact face of optimal B for theta(C7 x C7) from the
symmetrised dual (top eigenspace W, edge constraints, null space), then a small SDP over M.
Class-c mass of q = x/theta^2 with x = B 1 (B trace one, optimal)."""
import itertools, math, warnings
import numpy as np, scipy.linalg as sl, cvxpy as cp

th7 = math.sqrt(5)
z = np.arange(5)
V = [np.ones((5, 1)) / np.sqrt(5)] + [np.array([np.cos(2*np.pi*a*z/5), np.sin(2*np.pi*a*z/5)]).T * np.sqrt(2/5) for a in (1, 2)]
# tight set of the symmetrised dual (computed in face_scheme.py; re-derived here by rule: (0,0) or some coord = 3)
tight = [(0, 0)] + [e for e in itertools.product(range(3), repeat=2) if 2 in e]
W = np.hstack([np.kron(V[a], V[b]) for a, b in tight])
d = W.shape[1]
dist = lambda a, b: min((a - b) % 5, (b - a) % 5)
verts = list(itertools.product(range(5), repeat=2))
edges = [(u, v) for u in range(25) for v in range(u + 1, 25)
         if dist(verts[u][0], verts[v][0]) <= 1 and dist(verts[u][1], verts[v][1]) <= 1]
iu = np.triu_indices(d)
L = []
for u, v in edges:
    o = np.outer(W[u], W[v]); r = o + o.T; r[np.diag_indices(d)] /= 2; L.append(r[iu])
L = np.array(L)
Ns = sl.null_space(L, rcond=1e-10)
print("d =", d, "edge constraints", len(edges), "null dim", Ns.shape[1])
cvar = cp.Variable(Ns.shape[1]); M = cp.Variable((d, d), symmetric=True)
cons = [M[iu] == Ns @ cvar, M >> 0, cp.trace(M) == 1]
x = W @ M @ (W.T @ np.ones(25))
# sanity: <J,B> = theta^2 on the face
pp = cp.Problem(cp.Maximize(cp.sum(x)), cons)
with warnings.catch_warnings():
    warnings.simplefilter("ignore"); pp.solve(solver="CLARABEL")
print("sum x on face (should be theta^2):", pp.value, th7 ** 2)
cls = np.array([dist(a, b) for a, b in verts])
for c in range(3):
    vals = []
    for s in (1, -1):
        p = cp.Problem(cp.Maximize(s * cp.sum(x[np.where(cls == c)[0]])), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); p.solve(solver="CLARABEL")
        vals.append(s * p.value / th7 ** 2)
    print(f"class {c}: P range [{vals[1]:.7f}, {vals[0]:.7f}]")
