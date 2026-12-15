"""Poisson-limit MIP over order-invariant pattern codes for P_K (K -> infinity).
Block of Poisson length T: weight(level l pattern) = T^l/l!.  Tail: one V-only word (bg B)
per support for every level > Lmax (automatically compatible).  c(T) = log F(T) / T.
"""
import sys, pickle, math
import numpy as np
from ortools.sat.python import cp_model


def solve(data, T, tlimit=60, workers=8, hint=None):
    Q, confl, Lmax = data["Q"], data["confl"], data["Lmax"]
    m = cp_model.CpModel()
    var = {}
    for l in range(Lmax + 1):
        for i in range(len(Q[l])):
            var[(l, i)] = m.NewBoolVar(f"y{l}_{i}")
    for (l1, l2), arr in confl.items():
        for a, b in arr:
            m.AddBoolOr([var[(l1, int(a))].Not(), var[(l2, int(b))].Not()])
    SCALE = 10 ** 7
    m.Maximize(sum(int(round(SCALE * T ** l / math.factorial(l))) * var[(l, i)] for (l, i) in var))
    if hint:
        for k in var:
            m.AddHint(var[k], 1 if k in hint else 0)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlimit
    s.parameters.num_workers = workers
    st = s.Solve(m)
    chosen = [k for k in var if s.Value(var[k])]
    low = sum(T ** l / math.factorial(l) for (l, i) in chosen)
    tail = math.exp(T) - sum(T ** l / math.factorial(l) for l in range(Lmax + 1))
    F = low + tail
    bound = s.BestObjectiveBound() / SCALE + tail
    return s.StatusName(st), F, bound, chosen


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as fh:
        data = pickle.load(fh)
    Ts = [float(x) for x in sys.argv[2].split(",")]
    tl = float(sys.argv[3]) if len(sys.argv) > 3 else 60
    for T in Ts:
        st, F, bd, ch = solve(data, T, tl)
        cnt = {}
        for l, i in ch:
            cnt[l] = cnt.get(l, 0) + 1
        print(f"T={T:.3f} {st} F={F:.6f} c(T)={math.log(F)/T:.6f} bound c<={math.log(bd)/T:.6f} n_l={dict(sorted(cnt.items()))}", flush=True)
