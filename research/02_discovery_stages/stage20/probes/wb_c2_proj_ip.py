#!/usr/bin/env python3
"""Wedge B / Cycle 2: projected integer relaxation of alpha(C_7^4) along one axis.

T(a,b,c) = |Q ∩ {(a,b,c,*)}| in {0..3}.  Valid constraints (from exact alpha of induced subgraphs):
  * 2x2x2 boxes of lines:            alpha(K_2^3 ⊠ C_7)       = 3
  * 2x2x7 slabs (any orientation):    alpha(K_2^2 ⊠ C_7^2)     = 10
  * 2x7x7 slabs (any orientation):    alpha(K_2 ⊠ C_7^3)       = 33
Optional anchor: axis-0 band (0,1) sum == 33.  Case III: all 3D slices along the 3 visible axes == 16.
Usage: wb_c2_proj_ip.py max|anchor|case3 [target] [timeout] [workers]
"""
import sys, json, time
from itertools import product
from ortools.sat.python import cp_model


def build(mode, target):
    m = cp_model.CpModel()
    T = {p: m.NewIntVar(0, 3, f"T{p}") for p in product(range(7), repeat=3)}
    P2 = lambda s: [s, (s + 1) % 7]
    ALL = list(range(7))
    for a, b, c in product(range(7), repeat=3):
        m.Add(sum(T[(x, y, z)] for x in P2(a) for y in P2(b) for z in P2(c)) <= 3)
    for ax in range(3):
        for s, t in product(range(7), repeat=2):
            ranges = [None, None, None]
            o = [k for k in range(3) if k != ax]
            ranges[o[0]] = P2(s); ranges[o[1]] = P2(t); ranges[ax] = ALL
            m.Add(sum(T[(x, y, z)] for x in ranges[0] for y in ranges[1] for z in ranges[2]) <= 10)
        for s in range(7):
            ranges = [ALL, ALL, ALL]; ranges[ax] = P2(s)
            m.Add(sum(T[(x, y, z)] for x in ranges[0] for y in ranges[1] for z in ranges[2]) <= 33)
    tot = sum(T.values())
    if mode == 'max':
        m.Maximize(tot)
    else:
        m.Add(tot >= target)
    if mode == 'anchor':
        m.Add(sum(T[(x, y, z)] for x in (0, 1) for y in ALL for z in ALL) == 33)
    if mode == 'case3':
        for ax in range(3):
            for s in range(7):
                ranges = [ALL, ALL, ALL]; ranges[ax] = [s]
                m.Add(sum(T[(x, y, z)] for x in ranges[0] for y in ranges[1] for z in ranges[2]) == 16)
    return m, T, tot


if __name__ == '__main__':
    mode = sys.argv[1]
    target = int(sys.argv[2]) if len(sys.argv) > 2 else 112
    timeout = float(sys.argv[3]) if len(sys.argv) > 3 else 300
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    m, T, tot = build(mode, target)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = timeout; s.parameters.num_workers = workers
    t0 = time.time(); st = s.Solve(m)
    out = {"mode": mode, "target": target, "status": s.StatusName(st), "secs": round(time.time() - t0, 1)}
    if mode == 'max':
        out["obj"] = s.ObjectiveValue(); out["bound"] = s.BestObjectiveBound()
    print(json.dumps(out), flush=True)
