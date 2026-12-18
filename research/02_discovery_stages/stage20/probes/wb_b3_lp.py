#!/usr/bin/env python3
"""Wedge B / B3: LP relaxation value of the anchored / Case-III models (HiGHS via scipy.linprog).
Usage: wb_b3_lp.py anchor <oid> | case3 | free
"""
import sys, json, time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix
sys.path.insert(0, '/home/callard/shannon/research/02_discovery_stages/stage20/probes')
from wb_b3_cpsat import vid, load_orbits


def rows():
    R = []  # (vertex list, rhs)
    for a, b, c, d in product(range(7), repeat=4):
        R.append(([vid((a + i) % 7, (b + j) % 7, (c + k) % 7, (d + l) % 7)
                   for i in (0, 1) for j in (0, 1) for k in (0, 1) for l in (0, 1)], 1))

    def cs(fixed):
        return [vid(*p) for p in product(range(7), repeat=4) if all(p[ax] in v for ax, v in fixed.items())]
    for ax in range(4):
        for t in range(7):
            R.append((cs({ax: {t, (t + 1) % 7}}), 33))
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            for s in range(7):
                for t in range(7):
                    R.append((cs({a1: {s, (s + 1) % 7}, a2: {t, (t + 1) % 7}}), 10))
    for free in range(4):
        o = [ax for ax in range(4) if ax != free]
        for s, t, u in product(range(7), repeat=3):
            R.append((cs({o[0]: {s, (s + 1) % 7}, o[1]: {t, (t + 1) % 7}, o[2]: {u, (u + 1) % 7}}), 3))
    return R, cs


def main():
    mode = sys.argv[1]
    R, cs = rows()
    A = lil_matrix((len(R), 2401))
    b = np.zeros(len(R))
    for i, (vs, rhs) in enumerate(R):
        for v in vs:
            A[i, v] = 1
        b[i] = rhs
    lb = np.zeros(2401); ub = np.ones(2401)
    Aeq_rows, beq = [], []
    if mode == 'anchor':
        oid = int(sys.argv[2])
        Rset = set(load_orbits()[oid])
        for p in product(range(7), repeat=3):
            v0, v1 = vid(0, *p), vid(1, *p)
            if p in Rset:
                row = np.zeros(2401); row[v0] = row[v1] = 1
                Aeq_rows.append(row); beq.append(1)
            else:
                ub[v0] = ub[v1] = 0
    elif mode == 'case3':
        for ax in range(4):
            for t in range(7):
                row = np.zeros(2401); row[cs({ax: {t}})] = 1
                Aeq_rows.append(row); beq.append(16)
    t0 = time.time()
    res = linprog(-np.ones(2401), A_ub=csr_matrix(A), b_ub=b,
                  A_eq=np.array(Aeq_rows) if Aeq_rows else None, b_eq=np.array(beq) if beq else None,
                  bounds=list(zip(lb, ub)), method='highs')
    print(json.dumps({"mode": mode, "args": sys.argv[2:], "status": res.status, "lp": -res.fun if res.status == 0 else None,
                      "secs": round(time.time() - t0, 1)}))


if __name__ == '__main__':
    main()
