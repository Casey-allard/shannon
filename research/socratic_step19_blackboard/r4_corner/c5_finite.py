"""Finite (weights, m) optimisation over order-invariant pattern codes.
Exact weight of pattern (lam, g) at length m:  prod w(lam_i) * h_{m-l}(w(g_0..g_l))
(complete homogeneous symmetric polynomial = sum over all supports).
Tail: for every level l > Lmax one V-only pattern with all-B gaps (automatically compatible;
valid because a V at a position outside a lower word's support beats any heavy letter).
Prints alpha lower bound (exact integer), rate, excess over alpha_w(P).
"""
import sys, pickle, math, functools
from ortools.sat.python import cp_model


def hpoly(vals, n):
    # complete homogeneous symmetric polynomial h_n(vals), exact ints
    dp = [1] + [0] * n
    for v in vals:
        for k in range(1, n + 1):
            dp[k] += v * dp[k - 1]
    return dp[n]


def pat_weight(p, l, w, m):
    if l > m:
        return 0
    lam, g = p[:l], p[l:]
    pw = 1
    for x in lam:
        pw *= w[x]
    return pw * hpoly([w[x] for x in g], m - l)


def tail_weight(w, m, Lmax):
    return sum(math.comb(m, l) * w[2] ** l * w[0] ** (m - l) for l in range(Lmax + 1, m + 1))


def best(data, w, m, tlimit=120, workers=8, extra=None):
    Q, confl, Lmax = data["Q"], data["confl"], data["Lmax"]
    W = {(l, i): pat_weight(Q[l][i], l, w, m) for l in range(Lmax + 1) for i in range(len(Q[l]))}
    top = max(W.values())
    md = cp_model.CpModel()
    x = {k: md.NewBoolVar(str(k)) for k in W}
    for (l1, l2), arr in confl.items():
        for a, b in arr:
            md.AddBoolOr([x[(l1, int(a))].Not(), x[(l2, int(b))].Not()])
    md.Maximize(sum(int(W[k] * 10 ** 12 // top) * x[k] for k in W))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlimit
    s.parameters.num_workers = workers
    st = s.Solve(md)
    ch = [k for k in W if s.Value(x[k])]
    tot = sum(W[k] for k in ch) + tail_weight(w, m, Lmax)
    return s.StatusName(st), tot, ch


def alpha1(w):
    ind = [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]
    return max(w[i] + w[j] for i, j in ind)


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as fh:
        data = pickle.load(fh)
    w = [int(v) for v in sys.argv[2].split(",")]
    ms = [int(v) for v in sys.argv[3].split(",")]
    for m in ms:
        st, tot, ch = best(data, w, m)
        rate = math.exp(math.log(tot) / m)
        cnt = {}
        for l, i in ch:
            cnt[l] = cnt.get(l, 0) + 1
        print(f"w={w} m={m} {st} alpha>={tot} rate={rate:.9f} excess={rate - alpha1(w):.6f} n={dict(sorted(cnt.items()))}", flush=True)
