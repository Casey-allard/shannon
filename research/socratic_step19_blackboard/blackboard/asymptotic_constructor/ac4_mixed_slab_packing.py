#!/usr/bin/env python3
"""AC4: Mixed-dimensional Slab Packing (MSP) -- a self-similar all-n family.

A *piece* of C_7^d is (D, c) with D a proper subset of [d] and c in Z_7^{[d]\\D}:
    piece = { v in Z_7^d : v_i = c_i for i notin D }  (an induced copy of C_7^{|D|}).
Two pieces conflict (share a vertex or an edge) iff c_i ~= c'_i for all i notin D u D'
(~= : equal or adjacent in C_7).  Equivalently each piece occupies the torus cells
z in Z_7^d with z_i in {c_i, c_i+1} (i notin D) and z_i arbitrary (i in D); pieces conflict
iff they share a cell.  A conflict-free family W is an induced disjoint union of copies of
C_7^{|D|}; by the method of types (Shannon; stage26 atlas) Theta(W) >= sum_D x^{|D|} with
x = Theta(C_7), and Theta(W) <= Theta(C_7^d) = x^d.  Hence
        x^d >= m_0 + m_1 x + ... + m_{d-1} x^{d-1},     m_j = #pieces of dimension j,
and x >= the unique positive root r of that polynomial.  Recursively this is an explicit
all-n code family (alpha(C_7^n) >= sum_j m_j alpha(C_7^{n-d+j})), not a fixed-bank
substitution: its factor bank contains the full problem C_7^j.

We maximise  sum_pieces w(piece)  with w = x0^{|D|} (x0 = audited C23 rate) by CP-SAT
using one clique constraint per cell, and report whether the optimum beats x0^d.
"""
import itertools
import math
import sys
import time

from ortools.sat.python import cp_model

X0 = 3.2588407547461085
SCALE = 10 ** 6


def pieces(d, max_dim):
    out = []
    for k in range(0, max_dim + 1):
        for D in itertools.combinations(range(d), k):
            free = [i for i in range(d) if i not in D]
            for c in itertools.product(range(7), repeat=len(free)):
                out.append((D, dict(zip(free, c))))
    return out


def cells_of(piece, d):
    D, c = piece
    axes = []
    for i in range(d):
        axes.append(range(7) if i in D else (c[i], (c[i] + 1) % 7))
    return itertools.product(*axes)


def solve(d, max_dim, dirs_only=None, time_limit=600.0, workers=8, hint=None):
    P = pieces(d, max_dim)
    if dirs_only is not None:
        P = [p for p in P if all(i in dirs_only for i in p[0])]
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"y{k}") for k in range(len(P))]
    cell_members = {}
    for k, p in enumerate(P):
        for z in cells_of(p, d):
            cell_members.setdefault(z, []).append(k)
    for z, mem in cell_members.items():
        if len(mem) > 1:
            m.AddAtMostOne([y[k] for k in mem])
    w = [int(round(SCALE * X0 ** len(p[0]))) for p in P]
    m.Maximize(sum(wk * yk for wk, yk in zip(w, y)))
    if hint is not None:
        for k, p in enumerate(P):
            m.AddHint(y[k], 1 if (len(p[0]) == 0 and tuple(p[1][i] for i in range(d)) in hint) else 0)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = workers
    t0 = time.time()
    st = s.Solve(m)
    sol = [P[k] for k in range(len(P)) if s.Value(y[k])]
    counts = [sum(1 for p in sol if len(p[0]) == j) for j in range(d)]
    return {"d": d, "max_dim": max_dim, "status": s.StatusName(st), "obj": s.ObjectiveValue() / SCALE,
            "bound": s.BestObjectiveBound() / SCALE, "target": X0 ** d, "counts": counts,
            "secs": round(time.time() - t0, 1), "sol": sol}


def root(counts, d):
    # unique positive root of x^d - sum_j m_j x^j
    lo, hi = 1.0, 7.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid ** d - sum(cj * mid ** j for j, cj in enumerate(counts)) < 0:
            lo = mid
        else:
            hi = mid
    return lo


def verify(sol, d):
    """Independent check: expand pieces to vertices, check no two vertices from different
    pieces are equal/adjacent and that each piece is an induced C_7^{|D|} (trivially true)."""
    verts = []
    for pi, (D, c) in enumerate(sol):
        for v in itertools.product(*[range(7) if i in D else (c[i],) for i in range(d)]):
            verts.append((v, pi))
    seen = {}
    for v, pi in verts:
        assert v not in seen, "overlap"
        seen[v] = pi
    for v, pi in verts:
        for dv in itertools.product((-1, 0, 1), repeat=d):
            if any(dv):
                w = tuple((a + b) % 7 for a, b in zip(v, dv))
                if w in seen and seen[w] != pi:
                    return False
    return True


def main():
    jobs = [(3, 2, None, 120.0), (4, 3, None, 600.0)]
    if len(sys.argv) > 1 and sys.argv[1] == "d5":
        jobs = [(5, 4, None, float(sys.argv[2]) if len(sys.argv) > 2 else 600.0)]
    for d, md, dirs, tl in jobs:
        r = solve(d, md, dirs, tl)
        ok = verify(r["sol"], d)
        rt = root(r["counts"], d)
        print(f"d={d} pieces<= dim {md}: status={r['status']} obj={r['obj']:.6f} bound={r['bound']:.6f} "
              f"target x0^d={r['target']:.6f} counts(m_0..m_{d-1})={r['counts']} "
              f"root={rt:.9f} (x0={X0}) beats={rt > X0} verified={ok} t={r['secs']}s")
        sys.stdout.flush()


if __name__ == "__main__":
    sys.exit(main())
