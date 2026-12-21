#!/usr/bin/env python3
"""Row-fibre maximal-clique ILP for alpha(Q^2), and support enumeration.

Builds Q=Q_(1,2,3) on Z7^2, enumerates all maximal cliques, solves
  max sum_x m_x  s.t. sum_{x in C} m_x <= 4 for every maximal clique C
  (m_x integer >=0; the row-fibre relaxation of alpha(Q^2)<=23).
Enumerates several optimal supports (no-good cuts, random objectives).
Outputs: outputs/rowfibre.json
"""
import itertools, json, os, random, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
HERE = os.path.dirname(os.path.abspath(__file__))
B = (1, 2, 3)

def red(x):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)

def main():
    outdir = os.path.join(HERE, "..", "outputs")
    S = {red(x) for x in itertools.product((6, 0, 1), repeat=3) if any(v != 0 for v in x)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    adj = [0] * 49
    for i, v in enumerate(verts):
        mask = 0
        for s in S:
            w = ((v[0] + s[0]) % 7, (v[1] + s[1]) % 7)
            j = idx[w]
            if j != i:
                mask |= 1 << j
        adj[i] = mask
    # Bron-Kerbosch maximal cliques
    cliques = []
    def bk(R, P, X):
        if P == 0 and X == 0:
            cliques.append(R)
            return
        ux = P | X
        # pivot maximizing |P & adj[u]|
        best_u = -1; best_c = -1
        t = ux
        while t:
            low = t & -t; u = low.bit_length() - 1
            c = (P & adj[u]).bit_count()
            if c > best_c:
                best_c = c; best_u = u
            t ^= low
        cand = P & ~adj[best_u] if best_u >= 0 else P
        while cand:
            low = cand & -cand; v = low.bit_length() - 1
            bk(R | low, P & adj[v], X & adj[v])
            P &= ~low; X |= low
            cand ^= low
    bk(0, (1 << 49) - 1, 0)
    sizes = {}
    for R in cliques:
        sz = R.bit_count()
        sizes[sz] = sizes.get(sz, 0) + 1
    print("maximal cliques", len(cliques), "sizes", sizes, flush=True)
    report = {"maximal_cliques": len(cliques), "size_dist": {str(k): v for k, v in sizes.items()}}
    # ILP variables m_x integer 0..4
    rows = len(cliques)
    A = lil_matrix((rows, 49))
    for r, R in enumerate(cliques):
        t = R
        while t:
            low = t & -t; v = low.bit_length() - 1
            A[r, v] = 1
            t ^= low
    A = A.tocsr()
    def solve(obj, extra_rows=None, extra_ub=None, timelimit=20):
        c = -np.asarray(obj, dtype=float)
        cons = [LinearConstraint(A, -np.inf * np.ones(rows), 4.0 * np.ones(rows))]
        if extra_rows is not None and len(extra_rows):
            cons.append(LinearConstraint(extra_rows, -np.inf * np.ones(len(extra_rows)),
                                         np.asarray(extra_ub, dtype=float)))
        res = milp(c=c, integrality=np.ones(49), bounds=Bounds(np.zeros(49), 4.0 * np.ones(49)),
                   constraints=cons,
                   options={"time_limit": timelimit, "mip_rel_gap": 0.0, "disp": False})
        return res
    rng = random.Random(20261223)
    supports = []
    # first pure all-ones objective
    res = solve(np.ones(49))
    print("row-fibre ILP obj", None if res.fun is None else -res.fun,
          "status", res.message, flush=True)
    m0 = None
    if res.x is not None:
        m0 = [int(round(v)) for v in res.x]
        supports.append(sorted([i for i, v in enumerate(m0) if v > 0]))
        report["m_first"] = m0
        report["m_first_sum"] = sum(m0)
    # random objective directions to collect alternative optima/supports
    for trial in range(8):
        obj = np.ones(49) + np.array([rng.uniform(-0.4, 0.4) for _ in range(49)])
        # no-good constraints: forbid previous supports fully (sum over S <= |S|-1)
        extra_rows = []
        extra_ub = []
        for sp in supports:
            row = np.zeros(49)
            for i in sp:
                row[i] = 1.0
            extra_rows.append(row)
            extra_ub.append(len(sp) - 1)  # forces different integer support if binary
        res = solve(obj, extra_rows=extra_rows, extra_ub=extra_ub, timelimit=5)
        if res.x is None:
            continue
        m = [int(round(v)) for v in res.x]
        val = sum(m)
        sp = tuple(sorted([i for i, v in enumerate(m) if v > 0]))
        if val == 23 and sp not in [tuple(x) for x in supports]:
            supports.append(list(sp))
            print("new support", len(supports), sp, flush=True)
        if val < 23:
            # no-good cut removed all optima? record and break
            pass
    report["supports"] = supports
    report["num_supports"] = len(supports)
    with open(os.path.join(outdir, "rowfibre.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote rowfibre.json num supports", len(supports), flush=True)

if __name__ == "__main__":
    main()
