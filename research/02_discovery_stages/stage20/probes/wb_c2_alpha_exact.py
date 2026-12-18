#!/usr/bin/env python3
"""Wedge B / Cycle 2 / B-New2: exact independence numbers of small strong products involving C_7^c, C_5.
Clique formulation over products of maximal cliques, vertex-transitive symmetry break x[0]=1.
Usage: wb_c2_alpha_exact.py <spec> [timeout] [workers] [target]
  spec: comma list of factors among C5, C7, C7c   e.g. "C7c,C7c,C7c"  or "C5,C7c,C7c,C7c"
  If target given: feasibility of |I| >= target, else maximise.
"""
import sys, json, time
from itertools import product
from ortools.sat.python import cp_model


def factor(name):
    if name == 'C5':
        n, adj = 5, lambda i, j: (i - j) % 5 in (1, 4)
    elif name == 'C7':
        n, adj = 7, lambda i, j: (i - j) % 7 in (1, 6)
    elif name == 'C7c':
        n, adj = 7, lambda i, j: (i - j) % 7 in (2, 3, 4, 5)
    else:
        raise ValueError(name)
    # maximal cliques by brute force
    from itertools import combinations
    cl = []
    for r in range(n, 0, -1):
        for S in combinations(range(n), r):
            if all(adj(a, b) for a, b in combinations(S, 2)):
                if not any(set(S) <= set(T) for T in cl):
                    cl.append(S)
    return n, cl


def main():
    spec = sys.argv[1].split(',')
    timeout = float(sys.argv[2]) if len(sys.argv) > 2 else 600
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    target = int(sys.argv[4]) if len(sys.argv) > 4 else None
    facs = [factor(f) for f in spec]
    dims = [f[0] for f in facs]
    verts = list(product(*[range(d) for d in dims]))
    idx = {v: i for i, v in enumerate(verts)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(verts))]
    ncl = 0
    for combo in product(*[f[1] for f in facs]):
        vs = [idx[v] for v in product(*combo)]
        m.AddAtMostOne([x[i] for i in vs])
        ncl += 1
    m.Add(x[0] == 1)  # vertex-transitive (all factors are Cayley graphs)
    # clique-product x residual cuts with exactly known residual alpha (computed earlier, OPTIMAL)
    KNOWN = {('C7c',): 2, ('C7c', 'C7c'): 4, ('C7c', 'C7c', 'C7c'): 8, ('C5',): 2, ('C5', 'C7c'): 4,
             ('C5', 'C7c', 'C7c'): 9, ('C7',): 3, ('C7', 'C7'): 10, ('C7', 'C7', 'C7'): 33}
    ncut = 0
    from itertools import combinations as _comb
    k = len(spec)
    for rsize in range(1, k):
        for F in _comb(range(k), k - rsize):
            rest = tuple(sorted(spec[i] for i in range(k) if i not in F))
            if rest not in KNOWN:
                continue
            rhs = KNOWN[rest]
            for cls in product(*[facs[i][1] for i in F]):
                ranges = []
                ci = 0
                for i in range(k):
                    if i in F:
                        ranges.append(cls[ci]); ci += 1
                    else:
                        ranges.append(range(dims[i]))
                vs = [idx[v] for v in product(*ranges)]
                m.Add(sum(x[i] for i in vs) <= rhs)
                ncut += 1
    if target is None:
        m.Maximize(sum(x))
    else:
        m.Add(sum(x) >= target)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = timeout; s.parameters.num_workers = workers
    t0 = time.time(); st = s.Solve(m)
    out = {"spec": spec, "n": len(verts), "max_cliques": ncl, "cuts": ncut, "target": target, "status": s.StatusName(st),
           "secs": round(time.time() - t0, 1)}
    if target is None:
        out["obj"] = s.ObjectiveValue(); out["bound"] = s.BestObjectiveBound()
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        out["witness"] = [list(verts[i]) for i in range(len(verts)) if s.Value(x[i])]
    print(json.dumps(out), flush=True)


if __name__ == '__main__':
    main()
