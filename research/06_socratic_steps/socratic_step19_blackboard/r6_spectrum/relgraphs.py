"""Seat S, round 6. Builder side: graphs, relation specs, CP-SAT cohomomorphism solver.

Convention (repo / Zuiddam): G <= H iff exists f: V(G)->V(H) with
  u != v non-adjacent in G  =>  f(u) != f(v) and f(u), f(v) non-adjacent in H.
Relations are between disjoint unions of strong products of base graphs.
A spec is {"left": [term...], "right": [term...]}, term = {"mult": m, "factors": [name,...]}.
An empty factor list is K1 (so mult m with no factors is the edgeless graph on m vertices).
"""
import itertools, json, math, sys, time

BASE = {
    "C5": (5, {1}),        # circulant (n, distances): C5
    "C7": (7, {1}),        # C7
    "C7bar": (7, {2, 3}),  # complement of C7
    "K2": (2, {1}),
    "K3": (3, {1}),
}


def base_adj(name):
    n, D = BASE[name]
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            d = min((i - j) % n, (j - i) % n)
            if i != j and d in D:
                A[i][j] = True
    return n, A


def term_vertices(term):
    sizes = [BASE[f][0] for f in term["factors"]]
    tuples = list(itertools.product(*[range(s) for s in sizes]))
    return [(c, t) for c in range(term["mult"]) for t in tuples]


def side_vertices(side):
    return [(ti, c, t) for ti, term in enumerate(side) for (c, t) in term_vertices(term)]


def adj_in_side(side, adjs, u, v):
    """u, v distinct vertices (ti, c, tuple) of a disjoint union of strong products."""
    if u[0] != v[0] or u[1] != v[1]:
        return False
    A = adjs[u[0]]
    return all(a == b or A[k][a][b] for k, (a, b) in enumerate(zip(u[2], v[2])))


def side_adjs(side):
    return [[base_adj(f)[1] for f in term["factors"]] for term in side]


def solve_cpsat(spec, workers=14, time_limit=None, hint=None, fix0=None, log=False, seed=0):
    from ortools.sat.python import cp_model
    L, R = spec["left"], spec["right"]
    LV = side_vertices(L)
    LA = side_adjs(L)
    # components of right side
    comps = [(ti, c) for ti, term in enumerate(R) for c in range(term["mult"])]
    m = cp_model.CpModel()
    nL = len(LV)
    z = [[m.NewBoolVar(f"z{u}_{k}") for k in range(len(comps))] for u in range(nL)]
    # coordinate one-hots per (u, term, factor position), shared across copies of a term
    coord = []
    for u in range(nL):
        cu = {}
        for ti, term in enumerate(R):
            for j, f in enumerate(term["factors"]):
                n = BASE[f][0]
                vs = [m.NewBoolVar(f"y{u}_{ti}_{j}_{a}") for a in range(n)]
                m.AddExactlyOne(vs)
                cu[(ti, j)] = vs
        coord.append(cu)
        m.AddExactlyOne(z[u])
    RA = side_adjs(R)
    # closed-neighbourhood lists per base factor
    npairs = 0
    for u in range(nL):
        for v in range(u + 1, nL):
            if adj_in_side(L, LA, LV[u], LV[v]):
                continue
            npairs += 1
            for ti, term in enumerate(R):
                ks = [k for k, (t2, c) in enumerate(comps) if t2 == ti]
                if not term["factors"]:
                    for k in ks:
                        m.AddBoolOr([z[u][k].Not(), z[v][k].Not()])
                    continue
                closes = []
                for j, f in enumerate(term["factors"]):
                    A = RA[ti][j]
                    n = len(A)
                    cl = m.NewBoolVar("")
                    yu, yv = coord[u][(ti, j)], coord[v][(ti, j)]
                    for a in range(n):
                        nb = [yv[b] for b in range(n) if b == a or A[a][b]]
                        # yu[a] and any yv in closed nbhd -> cl
                        m.Add(yu[a] + sum(nb) <= 1 + cl)
                    closes.append(cl)
                for k in ks:
                    m.AddBoolOr([z[u][k].Not(), z[v][k].Not()] + [c.Not() for c in closes])
    if fix0 is not None:
        k, coords0 = fix0
        m.Add(z[0][k] == 1)
        ti = comps[k][0]
        for j, a in enumerate(coords0):
            m.Add(coord[0][(ti, j)][a] == 1)
    s = cp_model.CpSolver()
    s.parameters.num_workers = workers
    s.parameters.random_seed = seed
    if time_limit:
        s.parameters.max_time_in_seconds = time_limit
    s.parameters.log_search_progress = log
    t0 = time.time()
    st = s.Solve(m)
    res = {"status": s.StatusName(st), "seconds": time.time() - t0, "nonadj_pairs": npairs,
           "nL": nL}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        wit = []
        for u in range(nL):
            k = [k for k in range(len(comps)) if s.Value(z[u][k])][0]
            ti, c = comps[k]
            tup = tuple(next(a for a, var in enumerate(coord[u][(ti, j)]) if s.Value(var))
                        for j in range(len(R[ti]["factors"])))
            wit.append([list(LV[u][:2]) + [list(LV[u][2])], [ti, c, list(tup)]])
        res["witness"] = wit
    return res


def value(side, vals):
    return sum(t["mult"] * math.prod(vals[f] for f in t["factors"]) for t in side)


TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
VALS = {
    "theta": {"C5": math.sqrt(5), "C7": TH7, "C7bar": 7 / TH7, "K2": 1, "K3": 1},
    "chif": {"C5": 2.5, "C7": 3.5, "C7bar": 7 / 3, "K2": 1, "K3": 1},
}


def screen(spec):
    return {k: (value(spec["left"], v), value(spec["right"], v)) for k, v in VALS.items()}
