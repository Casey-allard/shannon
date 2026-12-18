"""d7: dual machinery on Track M's G712 (= G710 + two bridges) and its 27-atom quotient.
 (a) rebuild the atom quotient from raw vertices (atoms independent; quotient edge iff some G712 edge) so that
     G712 is a spanning subgraph of Quot[w]  =>  every spectral point phi(G712) >= phi(Quot[w]);
 (b) fractional Haemers lower bound on Quot[w] (hence on G712, every field) from the subspace-intersection
     lemma, restricted to the constraint families  t >= q_b + q_a + alpha_w(G - N[a] - N[b]) - x_ab  (edge ab,
     I cap N(b) = {a})  and  sum_{u in K} x_ua <= q_a  (independent K in N(a)).  Dropping constraints of a
     minimisation keeps it a valid lower bound.
 (c) chi-bar_f(G712) (fractional clique cover; upper bound for H_f) by LP over maximal cliques.
 (d) pentagon images: maps atoms -> C5 classes (or 'deleted') that are graph homomorphisms on kept atoms;
     merged class weights q give C5[q] <= Quot[w] <= G712 - K32 part.  Max vartheta_w over all such maps.
"""
import itertools, json, sys, time
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

with open('/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m/m3/atomq_g712_m2.json') as fh:
    D = json.load(fh)
with open('/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m/frames/U_closure_k2.txt') as fh:
    V = [tuple(map(int, l.split())) for l in fh if l.strip()]
conf = lambda a, b: a != b and all((x - y) % 7 in (0, 1, 6) for x, y in zip(a, b))
A = D['atoms']; k = len(A)
assert sorted(i for a in A for i in a) == list(range(len(V))) and len(V) == 712
for a in A:
    assert not any(conf(V[u], V[v]) for u, v in itertools.combinations(a, 2))
adj = [[i != j and any(conf(V[u], V[v]) for u in A[i] for v in A[j]) for j in range(k)] for i in range(k)]
q = [len(a) for a in A]
nb = [sum(1 << j for j in range(k) if adj[i][j]) for i in range(k)]
print(f"(a) quotient: {k} atoms, weights {q}, {sum(map(sum, adj))//2} edges")

memo = {}
def mwis(mask):  # max weight independent set inside vertex mask (bitmask recursion)
    if mask == 0:
        return 0
    if mask in memo:
        return memo[mask]
    v = (mask & -mask).bit_length() - 1
    if not (nb[v] & mask):
        r = q[v] + mwis(mask & ~(1 << v))
    else:
        r = max(mwis(mask & ~(1 << v)), q[v] + mwis(mask & ~(1 << v) & ~nb[v]))
    memo[mask] = r
    return r

full = (1 << k) - 1
alpha = mwis(full)
print(f"    alpha_w(Quot) = {alpha}")
# (b) reduced lemma LP
E = [(i, j) for i in range(k) for j in range(i + 1, k) if adj[i][j]]
eid = {frozenset(e): n + 1 for n, e in enumerate(E)}
rows, rhs = [], []
for (a, b) in E:
    for (u, w) in ((a, b), (b, a)):   # vertex u outside, w = unique neighbour of u in I
        rest = full & ~(1 << u) & ~(1 << w) & ~nb[u] & ~nb[w]
        val = q[u] + q[w] + mwis(rest)
        r = np.zeros(len(E) + 1); r[0] = -1; r[eid[frozenset((u, w))]] = -1
        rows.append(r); rhs.append(-val)
for a in range(k):
    N = [u for u in range(k) if adj[a][u]]
    for rr in range(1, len(N) + 1):
        for K in itertools.combinations(N, rr):
            if any(adj[x][y] for x, y in itertools.combinations(K, 2)):
                continue
            r = np.zeros(len(E) + 1)
            for u in K:
                r[eid[frozenset((u, a))]] = 1
            rows.append(r); rhs.append(q[a])
c = np.zeros(len(E) + 1); c[0] = 1
res = linprog(c, A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(alpha, None)] + [(0, None)] * len(E), method='highs')
LB = res.fun
print(f"(b) H_f^F(Quot[w]) >= {LB:.6f}  =>  H_f^F(G712) >= {LB:.6f} for every field")
# (c) chi-bar_f(G712) via maximal cliques of the vertex graph
n = len(V)
vadj = [set() for _ in range(n)]
for i, j in itertools.combinations(range(n), 2):
    if conf(V[i], V[j]):
        vadj[i].add(j); vadj[j].add(i)
cliques = set()
for i in range(n):
    for j in vadj[i]:
        if j > i:
            com = vadj[i] & vadj[j]
            if not com:
                cliques.add((i, j))
            for x in com:
                assert not (vadj[i] & vadj[j] & vadj[x]), "K4 present"
                cliques.add(tuple(sorted((i, j, x))))
iso = [i for i in range(n) if not vadj[i]]
Am = np.zeros((len(cliques), n))
for r, cl in enumerate(cliques):
    Am[r, list(cl)] = 1
res2 = linprog(-np.ones(n), A_ub=Am, b_ub=np.ones(len(cliques)), bounds=[(0, 1)] * n, method='highs')
print(f"(c) chi-bar_f(G712) = {-res2.fun:.6f}  ({len(iso)} isolated, {len(cliques)} maximal cliques of size 2-3)")
# (d) pentagon images
PENT = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
def theta(w):
    s = np.sqrt(np.array(w, float)); X = cp.Variable((5, 5), symmetric=True)
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), X))), [X >> 0, cp.trace(X) == 1] + [X[a, b] == 0 for a, b in PENT])
    pr.solve(solver=cp.CLARABEL); return pr.value
from ortools.sat.python import cp_model
# pentagon images: atom 0 -> class 0 (B).  For each placement of the heavy atoms {1,3,4,5}, maximise a linear
# surrogate sum_c g_c * (weight of class c) over all homomorphic placements (class or 'deleted') of the rest,
# where g = finite-difference gradient of vartheta_w; iterate to a fixed point.  Every vector found is a valid image.
def best_image(fixed, g):
    md = cp_model.CpModel()
    y = {(i, c): md.NewBoolVar("") for i in range(k) for c in range(6) if i != 2}
    for i in range(k):
        if i == 2:
            continue
        md.AddExactlyOne(y[i, c] for c in range(6))
        if i in fixed:
            md.Add(y[i, fixed[i]] == 1)
    for a, b in E:
        for ca in range(5):
            for cb in range(5):
                if (ca - cb) % 5 not in (1, 4):
                    md.AddBoolOr([y[a, ca].Not(), y[b, cb].Not()])
    md.Maximize(sum(int(round(1e6 * g[c])) * q[i] * y[i, c] for i in range(k) if i != 2 for c in range(5)))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 60
    assert s.Solve(md) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    w = [0] * 5
    for i in range(k):
        if i != 2:
            for c in range(5):
                if s.Value(y[i, c]):
                    w[c] += q[i]
    return w
def grad(w):
    t0 = theta(w); return [(theta([w[j] + (1 if j == c else 0) for j in range(5)]) - t0) for c in range(5)]
t0 = time.time(); canon = set()
for c1 in (1,):                    # reflection symmetry: atom 1 (pendant-like, 288) in class A
    for c3 in (1, 4):
        for c4 in (1, 4):
            for c5 in range(6):
                fixed = {0: 0, 1: c1, 3: c3, 4: c4, 5: c5}
                try:
                    w = best_image(fixed, [1, 1, 1, 1, 1])
                except AssertionError:
                    continue
                for _ in range(4):
                    w2 = best_image(fixed, grad(w))
                    if w2 == w:
                        break
                    w = w2
                canon.add(tuple(w))
print(f"(d) {len(canon)} locally optimal pentagon images [{time.time()-t0:.0f}s]")
best = sorted(((theta(list(w)), w) for w in canon), reverse=True)[:5]
for th, w in best:
    print(f"    C5{list(w)}: vartheta = {th:.7f};  32 + vartheta = {32 + th:.7f}  (threshold 367.549380)")
with open('d7_g712.json', 'w') as fh:
    json.dump({"LB_Hf": LB, "chibar_f": -res2.fun, "alpha_quot": alpha, "best_pentagons": [[th, list(w)] for th, w in best]}, fh, indent=1)
