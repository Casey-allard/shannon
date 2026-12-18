"""r3 m2: per-port theta excess on G_678 (core S1 u S2 + subsets of the 8 ports).
Own adjacency from g710_verts.txt (C_7^5 strong-product adjacency). Partition S1/S2/ports read as DATA from
track_h/h1_partition.json and re-verified here (S1,S2 independent; core bipartite).
Theta via CVXPY/SCS, then certified independently of solver accuracy:
  LB: zero the edge entries of the returned X, shift by -lambda_min, renormalise -> feasible -> <J,X>/trX.
  UB: theta <= lambda_max(J + Z) for edge multipliers Z taken from SCS duals.
Usage: m2_port_excess.py <portspec>  where portspec = 'none' | 'all' | comma list of port positions 0..7
"""
import sys, json, itertools, numpy as np, cvxpy as cp
BASE = "/home/callard/shannon/research"
V = [tuple(map(int, l.split())) for l in open(f"{BASE}/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt") if l.strip()]
part = json.load(open(f"{BASE}/socratic_step19_blackboard/track_h/h1_partition.json"))
core = part["core"]; S1 = part["S1"]; S2 = part["S2"]; ports = part["ports"]  # indices into core
def adj(a, b):
    return a != b and all((x - y) % 7 in (0, 1, 6) for x, y in zip(a, b))
CV = [V[i] for i in core]
for S in (S1, S2):
    assert not any(adj(CV[a], CV[b]) for a, b in itertools.combinations(S, 2))
assert len(set(S1) | set(S2) | set(ports)) == 678
spec = sys.argv[1]
sel = [] if spec == "none" else (list(range(8)) if spec == "all" else [int(t) for t in spec.split(",")])
verts = S1 + S2 + [ports[k] for k in sel]
X = [CV[i] for i in verts]; n = len(X)
E = np.array([(i, j) for i, j in itertools.combinations(range(n), 2) if adj(X[i], X[j])])
B = cp.Variable((n, n), symmetric=True)
edge_cons = B[E[:, 0], E[:, 1]] == 0
prob = cp.Problem(cp.Maximize(cp.sum(B)), [B >> 0, cp.trace(B) == 1, edge_cons])
prob.solve(solver="SCS", eps=1e-7, max_iters=200000)
Xv = B.value.copy(); Xv[E[:, 0], E[:, 1]] = 0; Xv[E[:, 1], E[:, 0]] = 0
lmin = np.linalg.eigvalsh(Xv)[0]; Xv += max(0.0, -lmin) * np.eye(n)
lb = Xv.sum() / np.trace(Xv) - 1e-9 * n
z = np.asarray(edge_cons.dual_value).ravel()
best_ub = np.inf
for sgn in (1.0, -1.0):  # sign convention of the dual is solver-dependent; take the better certified one
    M = np.ones((n, n)); M[E[:, 0], E[:, 1]] += sgn * z / 2; M[E[:, 1], E[:, 0]] += sgn * z / 2
    best_ub = min(best_ub, np.linalg.eigvalsh(M)[-1] + 1e-9 * n)
res = {"ports": sel, "n": n, "edges": len(E), "scs": prob.value, "theta_lb": lb, "theta_ub": best_ub}
print(json.dumps(res), flush=True)
with open(f"{BASE}/socratic_step19_blackboard/r3_mechanism/m2_out_{spec.replace(',', '_')}.json", "w") as fh:
    json.dump(res, fh)
