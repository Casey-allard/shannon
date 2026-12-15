"""rt5: adversarial search for One-Step-Lemma failures
OSL(G): alpha_w(G x H) = alpha_w(G x Q) + n*alpha_w(G)   (x = strong product)
in the B-dominant regime. Own generic weighted strong-product MILP (pairwise edge rows, HiGHS),
failures re-solved with CP-SAT. Usage: rt5 <seed> <mode> <count>
 mode 'base'  : q = baseR5 (37,19,8,8,26), n = 322, random weighted G (3..10 vertices)
 mode 'bdom'  : random strictly-B-heaviest q, n >= q_B, random weighted G
 mode 'class' : G in {Q,H} for the m=2 PP failure instances found by rt4"""
import sys, itertools, math, random
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

def prod_graph(G1, G2):
    (k1, A1, w1), (k2, A2, w2) = G1, G2
    V = [(a, b) for a in range(k1) for b in range(k2)]
    E = []
    for i, j in itertools.combinations(range(len(V)), 2):
        (a, b), (c, d) = V[i], V[j]
        if (a == c or A1[a][c]) and (b == d or A2[b][d]):
            E.append((i, j))
    return len(V), E, [w1[a] * w2[b] for a, b in V]

def mwis(nv, E, w):
    if not E:
        return sum(w)
    r = [t for t, e in enumerate(E) for _ in (0, 1)]; c = [v for e in E for v in e]
    M = coo_matrix((np.ones(len(c)), (r, c)), shape=(len(E), nv)).tocsr()
    res = milp(-np.array(w, float), constraints=LinearConstraint(M, -np.inf, 1),
               integrality=np.ones(nv), bounds=Bounds(0, 1), options={"mip_rel_gap": 0.0})
    sel = [i for i in range(nv) if res.x[i] > 0.5]
    Es = set(E)
    assert all((i, j) not in Es for i, j in itertools.combinations(sel, 2))
    return sum(w[i] for i in sel)

def mwis_cpsat(nv, E, w):
    from ortools.sat.python import cp_model
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in range(nv)]
    for i, j in E: md.AddBoolOr([x[i].Not(), x[j].Not()])
    md.Maximize(sum(w[i] * x[i] for i in range(nv)))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 120
    st = s.Solve(md); return int(s.ObjectiveValue()), s.StatusName(st)

def adj(k, E):
    A = [[False] * k for _ in range(k)]
    for a, b in E: A[a][b] = A[b][a] = True
    return A
QE = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]; HE = QE + [(0, 5)]
def QH(q, n):
    return (5, adj(5, QE), list(q)), (6, adj(6, HE), [q[0] + n] + list(q[1:]) + [n])
def osl(G, q, n):
    Qg, Hg = QH(q, n)
    lhs = mwis(*prod_graph(G, Hg)); aQ = mwis(*prod_graph(G, Qg))
    k, A, w = G; aG = mwis(k, [(i, j) for i in range(k) for j in range(i + 1, k) if A[i][j]], w)
    return lhs, aQ + n * aG
def randG(rng):
    k = rng.randint(3, 10); p = rng.uniform(0.2, 0.7)
    A = [[False] * k for _ in range(k)]
    for i, j in itertools.combinations(range(k), 2):
        if rng.random() < p: A[i][j] = A[j][i] = True
    return (k, A, [rng.randint(1, 30) for _ in range(k)])
seed, mode, cnt = (int(sys.argv[1]), sys.argv[2], int(sys.argv[3])) if __name__ == "__main__" else (0, "none", 0)
rng = random.Random(seed); fails = 0
if mode == 'class':
    for q, n in [([20, 17, 14, 18, 17], 124), ([34, 29, 9, 11, 17], 196), ([17, 15, 16, 12, 16], 100)]:
        Qg, Hg = QH(q, n)
        for name, G in (("Q", Qg), ("H", Hg)):
            l, r = osl(G, q, n); print(f"q={q} n={n} OSL({name}): lhs={l} rhs={r} {'FAIL' if l != r else 'ok'}")
    sys.exit()
for t in range(cnt):
    if mode == 'base':
        q, n = [37, 19, 8, 8, 26], 322
    else:
        qb = rng.randint(2, 40); q = [qb] + [rng.randint(1, qb - 1) for _ in range(4)]; n = rng.randint(qb, 10 * qb)
    G = randG(rng); l, r = osl(G, q, n)
    if l != r:
        fails += 1
        nv, E, w = prod_graph(G, QH(q, n)[1]); cs = mwis_cpsat(nv, E, w)
        print(f"FAIL q={q} n={n} G=(k={G[0]}, w={G[2]}, edges={[(i,j) for i in range(G[0]) for j in range(i+1,G[0]) if G[1][i][j]]}) lhs={l} (CP-SAT {cs}) rhs={r} deficit={r-l}", flush=True)
if __name__ == "__main__":
    print(f"mode={mode} seed={seed}: {cnt} instances, {fails} OSL failures")
