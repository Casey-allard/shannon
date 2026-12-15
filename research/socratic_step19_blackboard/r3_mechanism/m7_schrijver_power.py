"""r3 m7: certified upper bound on alpha_w(C5^m) via weighted Schrijver theta' (valid for alpha, not Theta),
reduced by the full symmetry group (coordinate permutations x weight-preserving dihedral maps of C5).
Symmetrisation: an optimal B can be averaged over the group -> B constant on orbits of vertex PAIRS, so we
optimise over orbit-pair variables.  Certification is done in v_r3_schrijver.py (independent)."""
import sys, itertools, json, numpy as np, cvxpy as cp
w = [int(t) for t in sys.argv[1].split(",")]; m = int(sys.argv[2])
def adj1(a, b): return (a - b) % 5 in (1, 4)
V = list(itertools.product(range(5), repeat=m)); n = len(V); idx = {v: i for i, v in enumerate(V)}
dih = [lambda x, s=s, r=r: (s * x + r) % 5 for s in (1, 4) for r in range(5)]
G1 = [g for g in dih if all(w[g(i)] == w[i] for i in range(5))]
group = []
for perm in itertools.permutations(range(m)):
    for gs in itertools.product(G1, repeat=m):
        group.append([idx[tuple(gs[k](v[perm[k]]) for k in range(m))] for v in V])
print("group order", len(group), flush=True)
lab = -np.ones((n, n), dtype=np.int64); nl = 0
G = np.array(group)
for i in range(n):
    for j in range(i, n):
        if lab[i, j] >= 0: continue
        ii, jj = G[:, i], G[:, j]
        lab[ii, jj] = nl; lab[jj, ii] = nl; nl += 1
print("pair orbits", nl, flush=True)
s = np.sqrt([np.prod([w[c] for c in v]) for v in V])
edge = np.array([[i != j and all(p == q or adj1(p, q) for p, q in zip(V[i], V[j])) for j in range(n)] for i in range(n)])
y = cp.Variable(nl)
import scipy.sparse as sp
rows, cols = np.nonzero(np.ones((n, n), bool)); L = lab[rows, cols]
P = sp.csr_matrix((np.ones(len(L)), (rows * n + cols, L)), shape=(n * n, nl))
B = cp.reshape(P @ y, (n, n), order="C")
edge_orbits = np.unique(lab[edge]); diag_orbits = np.unique(lab[np.arange(n), np.arange(n)])
cnt = np.bincount(L, minlength=nl).astype(float)
Wsum = np.bincount(L, weights=np.outer(s, s)[rows, cols], minlength=nl)
diagcnt = np.bincount(lab[np.arange(n), np.arange(n)], minlength=nl).astype(float)
cons = [B >> 0, y >= 0, diagcnt @ y == 1] + ([y[edge_orbits] == 0] if len(edge_orbits) else [])
prob = cp.Problem(cp.Maximize(Wsum @ y), cons); prob.solve(solver="SCS", eps=1e-8, max_iters=100000)
print(f"w={w} m={m} schrijver_theta' (SCS) = {prob.value:.6f}", flush=True)
np.save(f"m7_B_{'_'.join(map(str,w))}_m{m}.npy", np.asarray(B.value))
