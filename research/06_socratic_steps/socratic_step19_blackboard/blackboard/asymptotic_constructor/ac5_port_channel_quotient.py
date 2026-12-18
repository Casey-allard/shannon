#!/usr/bin/env python3
"""AC5: the baseR5 'port channel' as a small weighted graph, and the types identity.

baseR5 is the union of 7 letter sets (tB5,tS5,tPH5,tPV5,tX05,tXH5,tXV5) in C_7^5.
Atoms = nonempty Venn cells of these 7 sets.  Each atom is an independent set; atoms
c,c' are *separated* iff no vertex of c is equal/adjacent to a vertex of c'.  With
H = atom graph (edge iff not separated, incl. nothing on the diagonal) and w = |atom|,
every independent set of the weighted power H^m lifts to an independent set of
C_7^{5m} of the same weight, so alpha(C_7^{5m}) >= alpha_w(H^m).

Types identity (Shannon 1956): the 32 isolated vertices of G_710 form one atom K that is
separated from every atom; hence  Theta_w(H) = 32 + Theta_w(H')  with H' = H - K, and
     Theta(C_7)^5 >= 32 + alpha_w(H'^m)^{1/m}      for every m,
which is strictly better than alpha_w(H^m)^{1/m} for m >= 2 whenever alpha_w(H'^m)>335^m.

Computes: atoms, H', alpha_w(H'^m) (CP-SAT, clique formulation over letter cells),
weighted theta of H' (CLARABEL + SCS cross-check), and the rate comparison.
"""
import itertools
import json
import math
import sys
import time

import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

ROOT = "/home/callard/shannon"
B5 = f"{ROOT}/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"
KEYS = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
X0 = 3.2588407547461085


def dec(i):
    return tuple((i // 7 ** j) % 7 for j in range(5))


def conf(u, v):  # equal or adjacent in C_7^5
    return all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))


def alpha_w_power(adjm, w, m, time_limit, hint_words=None):
    """max weight independent set in the strong power H^m (adjm includes no loops;
    two words conflict iff in every coordinate the letters are equal or adjacent)."""
    k = len(w)
    words = list(itertools.product(range(k), repeat=m))
    closed = [[a == b or adjm[a][b] for b in range(k)] for a in range(k)]
    mdl = cp_model.CpModel()
    x = {u: mdl.NewBoolVar("x" + "_".join(map(str, u))) for u in words}
    # clique cover: maximal cliques of the closed-neighbourhood graph of H, take products
    cl = maximal_cliques(closed)
    for combo in itertools.product(cl, repeat=m):
        mem = [u for u in itertools.product(*combo)]
        if len(mem) > 1:
            mdl.AddAtMostOne([x[u] for u in mem])
    # pairwise (in case cliques miss some conflict pair: products of cliques cover all
    # conflicting pairs because every edge of H lies in some maximal clique)
    weight = {u: math.prod(w[a] for a in u) for u in words}
    mdl.Maximize(sum(weight[u] * x[u] for u in words))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = 8
    st = s.Solve(mdl)
    sol = [u for u in words if s.Value(x[u])]
    return int(round(s.ObjectiveValue())), int(round(s.BestObjectiveBound())), s.StatusName(st), sol


def maximal_cliques(closed):
    k = len(closed)
    res = []

    def bk(R, P, X):
        if not P and not X:
            res.append(tuple(sorted(R)))
            return
        for v in list(P):
            bk(R | {v}, {u for u in P if closed[v][u] and u != v}, {u for u in X if closed[v][u] and u != v})
            P = P - {v}
            X = X | {v}
    bk(set(), set(range(k)), set())
    return res


def check_words(sol, adjm):
    for a, b in itertools.combinations(sol, 2):
        if all(p == q or adjm[p][q] for p, q in zip(a, b)):
            return False
    return True


def theta_w(adjm, w, solver):
    k = len(w)
    X = cp.Variable((k, k), symmetric=True)
    sw = np.sqrt(np.array(w, dtype=float))
    cons = [X >> 0, cp.trace(X) == 1]
    for a in range(k):
        for b in range(a + 1, k):
            if adjm[a][b]:
                cons.append(X[a, b] == 0)
    prob = cp.Problem(cp.Maximize(sw @ X @ sw), cons)
    prob.solve(solver=solver)
    return prob.value


def main():
    with open(B5) as fh:
        b5 = json.load(fh)
    sets = {k: {dec(int(i)) for i in b5[k]} for k in KEYS}
    allv = sorted(set().union(*sets.values()))
    print("|union| =", len(allv))
    atoms = {}
    for v in allv:
        sig = tuple(k for k in KEYS if v in sets[k])
        atoms.setdefault(sig, []).append(v)
    names = sorted(atoms, key=lambda s: -len(atoms[s]))
    k = len(names)
    for a in names:
        vs = atoms[a]
        assert not any(conf(u, v) for u, v in itertools.combinations(vs, 2)), "atom not independent"
    adjm = [[False] * k for _ in range(k)]
    for a, b in itertools.combinations(range(k), 2):
        if any(conf(u, v) for u in atoms[names[a]] for v in atoms[names[b]]):
            adjm[a][b] = adjm[b][a] = True
    w = [len(atoms[n]) for n in names]
    iso = [a for a in range(k) if not any(adjm[a])]
    for a in range(k):
        print(f" atom {a}: {'+'.join(names[a])} |{w[a]}| nbrs={[b for b in range(k) if adjm[a][b]]}")
    print("separated-from-all atoms:", iso, [w[a] for a in iso])
    keep = [a for a in range(k) if a not in iso]
    adj2 = [[adjm[a][b] for b in keep] for a in keep]
    w2 = [w[a] for a in keep]
    Kiso = sum(w[a] for a in iso)
    print(f"H' has {len(keep)} atoms, weights {w2}, isolated weight K={Kiso}")
    for solver in (cp.CLARABEL, cp.SCS):
        print(f"theta_w(H') [{solver}] = {theta_w(adj2, w2, solver):.6f};  theta_w(H) = {theta_w(adjm, w, solver):.6f}")
    target = X0 ** 5 - Kiso
    print(f"target Theta_w(H') > {target:.6f}")
    res = {}
    for m, tl in [(1, 30), (2, 60), (3, 300), (4, 900)]:
        t0 = time.time()
        val, ub, st, sol = alpha_w_power(adj2, w2, m, tl)
        ok = check_words(sol, adj2)
        lb_types = Kiso + val ** (1 / m)
        valH, ubH, stH, solH = alpha_w_power(adjm, w, m, tl) if m <= 3 else (None, None, None, None)
        line = (f"m={m}: alpha_w(H'^m)={val} (ub {ub}, {st}, words ok={ok}) -> 32+.^(1/m)={lb_types:.6f} "
                f"rate {lb_types ** 0.2:.9f}")
        if valH is not None:
            line += f" | direct alpha_w(H^m)={valH} ({stH}) -> {valH ** (1 / m):.6f} rate {valH ** (0.2 / m):.9f}"
        print(line, f"[{time.time() - t0:.1f}s]")
        sys.stdout.flush()
        res[m] = {"alpha_w_Hp": val, "ub": ub, "status": st, "types_lb": lb_types}
    print(json.dumps(res))


if __name__ == "__main__":
    sys.exit(main())
