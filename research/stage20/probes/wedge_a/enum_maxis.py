"""Enumerate maximum independent sets of strong powers G^d (G in C7, C7c) up to translation
(0 in I forced), via CP-SAT, then reduce to orbits under Aut = (D_n wr S_d) x translations.
Writes JSON with orbit representatives.  Usage: enum_maxis.py GRAPH d [timelimit]"""
import sys, json, itertools, time, os
import numpy as np
from ortools.sat.python import cp_model
sys.path.insert(0, os.path.dirname(__file__))
from wa_common import graph_data

name, d = sys.argv[1], int(sys.argv[2])
tl = float(sys.argv[3]) if len(sys.argv) > 3 else 50.0
G = graph_data(name)
n = G['n']
V = list(itertools.product(range(n), repeat=d))
idx = {v: i for i, v in enumerate(V)}
near = [0] + sorted(G['adj1'])
edges = set()
for v in V:
    for dl in itertools.product(near, repeat=d):
        if any(dl):
            w = tuple((v[i] + dl[i]) % n for i in range(d))
            a, b = idx[v], idx[w]
            if a < b:
                edges.add((a, b))


# maximal cliques of G (1-D) -> product cliques in G^d (strong power)
cl1 = [[0, 1]] if name in ('C7', 'C5') else [[0, 2, 4]]
cliques = []
for v in V:
    cliques.append([idx[tuple((v[i] + c[i]) % n for i in range(d))]
                    for c in itertools.product(cl1[0], repeat=d)])


def add_struct(m, x):
    for a, b in edges:
        m.AddBoolOr([x[a].Not(), x[b].Not()])
    for c in cliques:
        m.Add(sum(x[i] for i in c) <= 1)


def solve_alpha():
    m = cp_model.CpModel()
    x = [m.NewBoolVar('') for _ in V]
    add_struct(m, x)
    m.Add(x[0] == 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tl * 0.4
    s.parameters.num_workers = 16
    st = s.Solve(m)
    return int(s.ObjectiveValue()), int(s.BestObjectiveBound()), s.StatusName(st)


t0 = time.time()
if len(sys.argv) > 4:
    alpha, bound, st = int(sys.argv[4]), None, 'given'
else:
    alpha, bound, st = solve_alpha()
print('alpha', alpha, 'bound', bound, st, flush=True)

m = cp_model.CpModel()
x = [m.NewBoolVar('') for _ in V]
add_struct(m, x)
m.Add(x[0] == 1)
m.Add(sum(x) == alpha)


class CB(cp_model.CpSolverSolutionCallback):
    def __init__(self):
        super().__init__()
        self.sols = []

    def on_solution_callback(self):
        self.sols.append([i for i in range(len(V)) if self.Value(x[i])])


s = cp_model.CpSolver()
s.parameters.enumerate_all_solutions = True
s.parameters.max_time_in_seconds = max(1.0, tl - (time.time() - t0))
cb = CB()
st2 = s.Solve(m, cb)
complete = s.StatusName(st2) in ('OPTIMAL', 'FEASIBLE') and s.WallTime() < s.parameters.max_time_in_seconds - 0.5
print('enumerated', len(cb.sols), 'status', s.StatusName(st2), 'complete', complete, flush=True)

sampled = 0
if not complete:
    rng = np.random.default_rng(int(os.environ.get('WA_SEED', '1')))
    t1 = time.time()
    while time.time() - t1 < float(os.environ.get('WA_SAMPLE_SEC', '30')):
        m2 = cp_model.CpModel()
        x2 = [m2.NewBoolVar('') for _ in V]
        add_struct(m2, x2)
        m2.Add(x2[0] == 1)
        m2.Add(sum(x2) == alpha)
        w = rng.integers(0, 1000, len(V))
        m2.Maximize(sum(int(w[i]) * x2[i] for i in range(len(V))))
        s2 = cp_model.CpSolver()
        s2.parameters.max_time_in_seconds = 3.0
        s2.parameters.num_workers = 8
        s2.parameters.random_seed = int(rng.integers(1 << 30))
        st3 = s2.Solve(m2)
        if s2.StatusName(st3) in ('OPTIMAL', 'FEASIBLE'):
            cb.sols.append([i for i in range(len(V)) if s2.Value(x2[i])])
            sampled += 1
    print('sampled', sampled, flush=True)

# orbit canonicalisation
perms = list(itertools.permutations(range(d)))
signs = list(itertools.product([1, -1], repeat=d))


def canon(S):
    best = None
    arr0 = np.array([V[i] for i in S])
    for p in perms:
        arrp = arr0[:, p]
        for sg in signs:
            arr = (arrp * np.array(sg)) % n
            for t in arr:  # translate so some point is origin
                A = (arr - t) % n
                key = tuple(sorted(map(tuple, A.tolist())))
                if best is None or key < best:
                    best = key
    return best


orbits = {}
for S in cb.sols:
    k = canon(S)
    orbits[k] = orbits.get(k, 0) + 1
print('orbits', len(orbits), 'time', round(time.time() - t0, 1))
out = dict(graph=name, d=d, alpha=alpha, alpha_bound=bound, n_solutions_with_0=len(cb.sols),
           enumeration_complete=bool(complete), n_sampled=sampled, n_orbits=len(orbits),
           orbits=[dict(points=list(map(list, k)), count=c) for k, c in orbits.items()])
od = os.path.join(os.path.dirname(__file__), 'out')
os.makedirs(od, exist_ok=True)
with open(os.path.join(od, f'maxis_{name}_d{d}' + os.environ.get('WA_TAG', '') + '.json'), 'w') as f:
    json.dump(out, f)
