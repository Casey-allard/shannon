"""Seat Omega, round 7: EXHAUSTIVE test that a C9^{(2)} target admits no nontrivial
theta-tight fill under the corrected part floors (and that the old floors admit fills).

Rigorous reduction (all steps re-derived in the report):
  shares w_k = N_k t^k / th^2 (t = th/9), sum w = 1; chi_f budget sum w lam^{k-2} <= 1, lam = 4.5/th.
  => sum_k w_k (lam^{k-2} - lam^{-2}) <= 1 - lam^{-2}, every term >= 0.
  An active power k>=2 has N_k >= m_k (min single valid part), k=1 is a multiple of 9.
  => only active sets A whose minimal costs fit the budget can occur; k=0 must be active
     (rho2-conjugate: e=-2 is the only even e<=-2), and some even k>=4 must be active
     (rho1-conjugate).  For each such A: exact integer lattice enumeration.
"""
import itertools
import math
import functools
import mpmath as mp
from fractions import Fraction as Fr

print = functools.partial(print, flush=True)
mp.mp.dps = 40
th = mp.mpf(9) * mp.cos(mp.pi / 9) / (1 + mp.cos(mp.pi / 9))
t = th / 9
lam = mp.mpf("4.5") / th
J = 2
TK = {k: float(t**k) for k in range(40)}

def red(k):
    v = [1, 0, 0]
    for _ in range(k):
        c0, c1, c2 = v
        v = [243 * c2, c0 + 81 * c2, c1 - 27 * c2]
    return v

def single_ok(n, k, mode):
    if mode == "old":
        if k == 0:
            return n >= 1
        return n >= int(mp.ceil((9 / th) ** k))
    if k == 0:
        return n == 1
    if k == 1:
        return n == 9
    if n > 9 ** k:
        return False
    a = max(2, -(-n * 4**k // 9**k))
    v = n * TK[k]
    assert abs(v - a) > 1e-9
    return v > a

def run(mode):
    KMAX = 15  # rigorous bound for j=2 (see om_c9_cpsat.py kmax_for)
    slack = float(1 - lam ** (-J))
    share = {k: float(t**k / th**J) for k in range(KMAX + 1)}
    unitcost = {k: share[k] * float(lam ** (k - J) - lam ** (-J)) for k in range(KMAX + 1)}
    # minimal aggregate per active power
    mins = {}
    for k in range(KMAX + 1):
        if k == 0:
            mins[k] = 1
        elif k == 1:
            mins[k] = 9 if mode == "new" else int(mp.ceil(9 / th))
        else:
            n = 1
            while not single_ok(n, k, mode):
                n += 1
            mins[k] = n
    mincost = {k: mins[k] * unitcost[k] for k in range(KMAX + 1)}
    K = KMAX
    cols = {k: [x * 9 ** (K - k) for x in red(k)] for k in range(K + 1)}
    rhs = [x * 9 ** K for x in red(J)]
    B = Fr(9, 2) ** J
    # valid aggregate sets (semigroup of single sizes) for small k, computed lazily
    agg_cache = {}
    def agg_ok(n, k):
        if mode == "old" or k == 0:
            return n >= mins[k]
        if k == 1:
            return n % 9 == 0 and n > 0
        key = (k, n)
        if key in agg_cache:
            return agg_cache[key]
        reach = [False] * (n + 1)
        reach[0] = True
        sizes = [s for s in range(mins[k], n + 1) if single_ok(s, k, mode)]
        for v in range(1, n + 1):
            reach[v] = any(reach[v - s] for s in sizes if s <= v)
        agg_cache[key] = reach[n]
        return reach[n]
    others = [k for k in range(1, KMAX + 1)]
    active_sets = []
    def rec(i, chosen, cost):
        if i == len(others):
            A = [0] + chosen
            if any(k >= 4 and k % 2 == 0 for k in chosen) and any(k != J for k in A):
                active_sets.append(A)
            return
        k = others[i]
        rec(i + 1, chosen, cost)
        c = cost + mincost[k]
        if c <= slack + 1e-12:
            rec(i + 1, chosen + [k], c)
    rec(0, [], mincost[0])
    print(f"[{mode}] mins={mins}")
    print(f"[{mode}] budget-feasible active sets (k=0 and an even k>=4 forced): {len(active_sets)}; max size {max(map(len, active_sets))}")
    fills = []
    skipped = []
    n_cand = 0
    for A in active_sets:
        if len(A) < 3:
            continue
        def ub(k):
            rest = sum(mincost[x] for x in A if x != k)
            if unitcost[k] <= 0:
                return int(float(B) * 2 ** k)  # k=0 (and k=j... unitcost(j)>0); budget bound
            return int((slack - rest) / unitcost[k] + 1e-9) if (slack - rest) >= 0 else -1
        ranges = {k: (mins[k], min(ub(k), int(float(B) * 2 ** k))) for k in A}
        if any(lo > hi for lo, hi in ranges.values()):
            continue
        # enumerate the |A|-3 coordinates with the smallest ranges, solve 3 exactly
        order = sorted(A, key=lambda k: ranges[k][1] - ranges[k][0])
        enum, solve_for = order[: len(A) - 3], order[len(A) - 3:]
        M = [[cols[k][r] for k in solve_for] for r in range(3)]
        D = (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
             + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
        if D == 0:
            continue
        # adjugate
        adj = [[0] * 3 for _ in range(3)]
        for r in range(3):
            for c in range(3):
                minor = [[M[a][b] for b in range(3) if b != c] for a in range(3) if a != r]
                adj[c][r] = (-1) ** (r + c) * (minor[0][0] * minor[1][1] - minor[0][1] * minor[1][0])
        size = 1
        for k in enum:
            size *= max(0, (ranges[k][1] - ranges[k][0]) // (9 if (k == 1 and mode == "new") else 1) + 1)
        if size > 3_000_000:
            skipped.append((A, size))
            continue
        iters = [range(ranges[k][0], ranges[k][1] + 1, 9 if (k == 1 and mode == "new") else 1) for k in enum]
        for vals in itertools.product(*iters):
            n_cand += 1
            b = [rhs[r] - sum(v * cols[k][r] for v, k in zip(vals, enum)) for r in range(3)]
            sol = []
            ok = True
            for c in range(3):
                num = adj[c][0] * b[0] + adj[c][1] * b[1] + adj[c][2] * b[2]
                if num % D:
                    ok = False
                    break
                sol.append(num // D)
            if not ok:
                continue
            N = dict(zip(enum, vals))
            N.update(dict(zip(solve_for, sol)))
            if any(v < mins[k] for k, v in N.items()):
                continue
            cost = sum(Fr(v, 2**k) for k, v in N.items())
            if cost > B:
                continue
            if not all(agg_ok(v, k) for k, v in N.items()):
                continue
            lhs = sum(v * t**k for k, v in N.items())
            assert abs(lhs - th**J) < mp.mpf(10) ** -25
            fills.append((sum(N.values()), float(cost), tuple(sorted(N.items()))))
    fills.sort()
    print(f"[{mode}] candidates examined {n_cand}; valid fills {len(fills)}; skipped (too large) {len(skipped)} {skipped[:5]}")
    if mode == "new":
        assert not skipped
    for f in fills[:6]:
        print("   ", f)
    return fills

old = run("old")
new = run("new")
assert any(dict(f[2]) == {0: 6, 1: 9, 3: 63, 4: 27} for f in old), "calibration: section-18 fill must be found under old floors"
print("RESULT: corrected floors ->", "NO FILL of a C9^2 target exists" if not new else f"{len(new)} fills")
