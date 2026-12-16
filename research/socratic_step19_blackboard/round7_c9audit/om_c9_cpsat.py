"""Seat Omega, round 7: EXHAUSTIVE per-target fill test for C9 targets, exact integer model.

Claim checked: no nontrivial theta-tight fill of a C9^{(2)} target exists once the corrected
part floors are imposed (all supports, all source powers), while the old floors admit the
section-18 fill (model calibration).

Exact reformulation (Gauss): with t = th/9, t is a root of the primitive polynomial
p(t) = 3t^3 + 9t^2 - 3t - 1 (from m9(9t)/243).  The fill equation sum_k N_k t^k = th^j = 9^j t^j
holds iff  sum_k N_k t^k - 9^j t^j = p(t) q(t)  with q in Z[t] (Gauss's lemma: p primitive).
So N_k = 9^j [k=j] + 3 q_{k-3} + 9 q_{k-2} - 3 q_{k-1} - q_k, all small integers -> CP-SAT exact.

Power bound (rigorous): budget sum_e w_e lam^e <= 1, sum w_e = 1, e >= -j, so for an active power
k >= 2 (share > 2/th^j since every part has theta > 2):
   lam^e < lam^{-j} + (th^j/2)(1 - lam^{-j}).
"""
import math
import functools
import mpmath as mp
from fractions import Fraction as Fr
from ortools.sat.python import cp_model

print = functools.partial(print, flush=True)
mp.mp.dps = 40
th = mp.mpf(9) * mp.cos(mp.pi / 9) / (1 + mp.cos(mp.pi / 9))
lam = mp.mpf("4.5") / th
t = th / 9
assert abs(3 * t**3 + 9 * t**2 - 3 * t - 1) < mp.mpf(10) ** -35

TK = {k: float(t**k) for k in range(80)}
def single_ok(n, k):
    if k == 0:
        return n == 1
    if k == 1:
        return n == 9
    if n > 9 ** k:
        return False
    a = max(2, -(-n * 4**k // 9**k))
    v = n * TK[k]
    assert abs(v - a) > 1e-9  # theta(part) is irrational; float comparison is safe
    return v > a

def kmax_for(j):
    rhs = lam ** (-j) + (th**j / 2) * (1 - lam ** (-j))
    return j + int(mp.floor(mp.log(rhs) / mp.log(lam)))

def aggregate_domain(k, U, floors_mode):
    """allowed aggregate values N_k in [0,U]"""
    if floors_mode == "old":
        f = 1 if k == 0 else int(mp.ceil((9 / th) ** k))
        return [(0, 0), (f, U)] if f <= U else [(0, 0)]
    if k == 0:
        return [(0, U)]
    if k == 1:
        return None  # handled as 9*c
    sizes = [n for n in range(1, min(U, 9 ** k) + 1) if single_ok(n, k)]
    if not sizes:
        return [(0, 0)]
    # semigroup closure up to U (DP); sizes are dense above the floor so this is cheap
    reach = bytearray(U + 1)
    reach[0] = 1
    for v in range(1, U + 1):
        for s in sizes:
            if s > v:
                break
            if reach[v - s]:
                reach[v] = 1
                break
    iv, start = [], None
    for v in range(U + 1):
        if reach[v] and start is None:
            start = v
        if (not reach[v]) and start is not None:
            iv.append((start, v - 1)); start = None
    if start is not None:
        iv.append((start, U))
    return iv

def solve(j, floors_mode, objective="min_total", forbid=None, time_limit=60, kcap=None):
    K = kmax_for(j) if kcap is None else min(kcap, kmax_for(j))
    B = Fr(9, 2) ** j
    m = cp_model.CpModel()
    U = {k: int(B * 2 ** k) for k in range(K + 1)}
    N = {}
    for k in range(K + 1):
        if k == 1 and floors_mode == "new":
            c = m.NewIntVar(0, U[1] // 9, "c1")
            N[1] = m.NewIntVar(0, U[1], "N1")
            m.Add(N[1] == 9 * c)
        else:
            dom = aggregate_domain(k, U[k], floors_mode)
            N[k] = m.NewIntVarFromDomain(cp_model.Domain.FromIntervals([list(x) for x in dom]), f"N{k}")
    # q bounds by forward recursion q_k = 9^j[k=j] + 3q_{k-3} + 9q_{k-2} - 3q_{k-1} - N_k
    qb = []
    for k in range(K - 2):
        prev = sum(c * (qb[k - d] if k - d >= 0 else 0) for c, d in ((3, 3), (9, 2), (3, 1)))
        qb.append(prev + U[k] + 9 ** j)
    q = [m.NewIntVar(-qb[i], qb[i], f"q{i}") for i in range(K - 2)]
    def qq(i):
        return q[i] if 0 <= i < len(q) else 0
    for k in range(K + 1):
        m.Add(N[k] == (9 ** j if k == j else 0) + 3 * qq(k - 3) + 9 * qq(k - 2) - 3 * qq(k - 1) - qq(k))
    m.Add(sum(N[k] * 2 ** (K - k) for k in range(K + 1)) <= int(B * 2 ** K))
    z = {}
    for k in range(K + 1):
        if k != j:
            z[k] = m.NewBoolVar(f"z{k}")
            m.Add(N[k] >= 1).OnlyEnforceIf(z[k])
            m.Add(N[k] == 0).OnlyEnforceIf(z[k].Not())
    m.AddBoolOr(list(z.values()))  # nontrivial
    if forbid:
        for sol in forbid:  # exclude previous solutions
            bs = []
            for k, v in sol.items():
                b = m.NewBoolVar("")
                m.Add(N[k] != v).OnlyEnforceIf(b)
                m.Add(N[k] == v).OnlyEnforceIf(b.Not())
                bs.append(b)
            m.AddBoolOr(bs)
    m.Minimize(sum(N.values()))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = 4
    st = s.Solve(m)
    name = s.StatusName(st)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = {k: s.Value(N[k]) for k in range(K + 1) if s.Value(N[k])}
        # exact re-verification, independent of the model
        lhs = sum(v * t**k for k, v in sol.items())
        cost = sum(Fr(v, 2**k) for k, v in sol.items())
        assert abs(lhs - th**j) < mp.mpf(10) ** -25 and cost <= B
        return name, K, sol, float(cost), float(B)
    return name, K, None, None, float(B)

for j in (1, 2, 3, 4):
    print(f"j={j}: rigorous kmax = {kmax_for(j)}")
for j in (1, 2):
    for mode in ("old", "new"):
        r = solve(j, mode)
        print(f"j={j} floors={mode} kmax={r[1]}: {r[0]} {r[2]} budget {r[3]}/{r[4]}")
for j in (3,):
    r = solve(j, "new", time_limit=60, kcap=14)
    print(f"j={j} floors=new (NON-exhaustive, k<={r[1]}): {r[0]} {r[2]} budget {r[3]}/{r[4]}")
