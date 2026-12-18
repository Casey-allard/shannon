"""rt11: independent re-derivation of Track H facts on G710 (own code).
Adjacency: distinct words, every coordinate cyclic distance <= 1 in Z_7."""
import itertools, json, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
P = '/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt'
with open(P) as f:
    W = [tuple(int(t) for t in L.split()) for L in f if L.strip()]
N = len(W); assert len(set(W)) == N
adj = [set() for _ in range(N)]
for i, j in itertools.combinations(range(N), 2):
    if all((a - b) % 7 in (0, 1, 6) for a, b in zip(W[i], W[j])):
        adj[i].add(j); adj[j].add(i)
iso = [v for v in range(N) if not adj[v]]; core = [v for v in range(N) if adj[v]]
print(f"|V|={N}, isolated={len(iso)}, core={len(core)}, edges={sum(map(len, adj))//2}")
tri = sum(1 for u in range(N) for v in adj[u] if v > u for x in adj[u] & adj[v] if x > v)
print("triangles:", tri)
def alpha(vs):
    vs = list(vs); ix = {v: k for k, v in enumerate(vs)}
    E = [(ix[u], ix[v]) for u in vs for v in adj[u] if v in ix and ix[u] < ix[v]]
    if not E: return len(vs)
    r = [t for t in range(len(E)) for _ in (0, 1)]; c = [x for e in E for x in e]
    M = coo_matrix((np.ones(len(c)), (r, c)), shape=(len(E), len(vs))).tocsr()
    res = milp(-np.ones(len(vs)), constraints=LinearConstraint(M, -np.inf, 1), integrality=np.ones(len(vs)),
               bounds=Bounds(0, 1), options={"mip_rel_gap": 0.0})
    sel = [vs[k] for k in range(len(vs)) if res.x[k] > 0.5]
    assert all(b not in adj[a] for a, b in itertools.combinations(sel, 2))
    return len(sel)
print("alpha(G710) =", alpha(range(N)), " alpha(G678) =", alpha(core))
# verify Track H partition data (data check only)
with open('/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_h/h1_partition.json') as f:
    D = json.load(f)
assert D['core'] == core  # partition indices refer to positions in the core list
S1, S2, Pt = {core[i] for i in D['S1']}, {core[i] for i in D['S2']}, [core[i] for i in D['ports']]
assert S1 | S2 | set(Pt) == set(core) and not (S1 & S2)
ind = lambda S: all(not (adj[v] & S) for v in S)
print("S1,S2 independent:", ind(S1), ind(S2), "ports pairwise nonadjacent:", ind(set(Pt)))
ok_anchor = True
for p in Pt:
    n1, n2 = adj[p] & S1, adj[p] & S2
    if len(n1) == 1: a = next(iter(n1)); side = 'S1'
    elif len(n2) == 1: a = next(iter(n2)); side = 'S2'
    else: ok_anchor = False; print("port", p, "not anchored", len(n1), len(n2)); continue
    common = adj[p] & adj[a]
    print(f"port {p}: |N∩S1|={len(n1)} |N∩S2|={len(n2)} anchor {a} in {side}, |N(p)∩N(a)|={len(common)}")
print("H1 hypotheses hold:", ok_anchor)
# theta of balls around ports (two SDP solvers)
import cvxpy as cp
def theta(vs, solver):
    vs = list(vs); ix = {v: k for k, v in enumerate(vs)}; k = len(vs)
    X = cp.Variable((k, k), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[ix[u], ix[v]] == 0 for u in vs for v in adj[u] if v in ix and ix[u] < ix[v]]
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons); pr.solve(solver=solver); return pr.value
def ball(p, r):
    B = {p}; fr = {p}
    for _ in range(r):
        fr = set().union(*(adj[v] for v in fr)) - B; B |= fr
    return B
for r in (2, 3):
    for p in Pt:
        Bl = ball(p, r); a = alpha(Bl)
        t1 = theta(Bl, "CLARABEL"); t2 = theta(Bl, "SCS")
        print(f"r={r} port {p}: |ball|={len(Bl)} alpha={a} theta CLARABEL={t1:.6f} SCS={t2:.5f} excess={t1-a:.2e}", flush=True)
