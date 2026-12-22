#!/usr/bin/env python3
"""Phase 89 w1: fast float exact order DP over all 9! coordinate orders.

Decomposition (validated in Phase 88 w1/w5, adapted unchanged):
  R_phi(pi) = -target + sum_{k=0}^{8} step(S_k, pi_{k+1}),
where S_k is the set of the first k coordinates of pi and step(S, j) is the
conditional phi contribution when coordinate j is appended to S.  Costs depend
only on (S, j), so a Boolean-lattice DP over 2^9 subsets gives the exact global
minimum over all 362,880 orders for a fixed signed-kernel D multiset.
"""
from __future__ import annotations
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import n9_lib89 as L
import fast9 as F

N = 9
FULL = (1 << N) - 1
_ORDER = sorted(range(1 << N), key=lambda s: s.bit_count())


def _phi_scalar(C):
    if C <= 1.0 / 7.0 + 1e-15:
        return F.LN7
    if C >= 1.0 - 1e-15:
        return 0.0
    m = 7
    for mm in range(2, 8):
        if C >= 1.0 / mm - 1e-15:
            m = mm
            break
    mf = float(m)
    V = max(mf * C - 1.0, 0.0)
    d = math.sqrt(V / (mf - 1.0))
    a = (1.0 - (mf - 1.0) * d) / mf
    a = 0.0 if a < 0.0 else (1.0 if a > 1.0 else a)
    b = a + d
    b = 0.0 if b < 0.0 else (1.0 if b > 1.0 else b)
    ent = 0.0
    if b > 0.0:
        ent -= (mf - 1.0) * b * math.log(max(b, 1e-300))
    if a > 0.0:
        ent -= a * math.log(max(a, 1e-300))
    return ent


def order_dp_float(K, want_all_optima=False):
    """Return exact float order-DP minimum and an optimal coordinate order."""
    key, piv = L.rref_key(K)
    if key is None:
        return None
    D, wt = F.build_D_rref(key, 9)
    m = len(D)
    u1 = F.u
    W = [u1 ** int(w) for w in wt]
    Zf = sum(W)
    Wf = [w / Zf for w in W]
    # canonical codes for every subset S (coordinates of S in ascending index)
    codes = [None] * (1 << N)
    codes[0] = [0] * m
    for S in range(1, 1 << N):
        lsb = S & -S
        c = lsb.bit_length() - 1
        prev = codes[S ^ lsb]
        col = D[:, c]
        codes[S] = [prev[r] * 3 + (int(col[r]) + 1) for r in range(m)]
    dig = [[int(D[r, c]) for c in range(N)] for r in range(m)]
    phi_cache = {}

    def phi(C):
        v = phi_cache.get(C)
        if v is None:
            v = _phi_scalar(C)
            phi_cache[C] = v
        return v

    def step(S, j):
        cs = codes[S]
        groups = {}
        for r in range(m):
            pc = cs[r]
            g = groups.get(pc)
            if g is None:
                g = [0.0, 0.0, 0.0]
                groups[pc] = g
            g[dig[r][j] + 1] += Wf[r]
        tot = 0.0
        for g in groups.values():
            mp = g[0] + g[1] + g[2]
            if mp <= 0.0:
                continue
            C = 0.0
            for x in g:
                if x > 0.0:
                    q = x / mp
                    C += q * q
            if C < 1.0 / 7.0:
                C = 1.0 / 7.0
            if C > 1.0:
                C = 1.0
            tot += mp * phi(C)
        return tot

    dp = [float("inf")] * (1 << N)
    dp[0] = 0.0
    par = [None] * (1 << N)
    step_cache = {}
    for S in _ORDER:
        base = dp[S]
        if base == float("inf"):
            continue
        for j in range(N):
            if (S >> j) & 1:
                continue
            T = S | (1 << j)
            st = step(S, j)
            step_cache[(S, j)] = st
            v = base + st
            if v < dp[T]:
                dp[T] = v
                par[T] = (S, j)
    target = sum(Wf[r] * int(wt[r]) for r in range(m)) * F.LN1U
    # backtrack one optimal order
    order = []
    T = FULL
    while T:
        S, j = par[T]
        order.append(j)
        T = S
    order.reverse()
    # identity-order value via the same DP costs (for consistency check)
    S = 0
    id_tot = 0.0
    for j in range(N):
        id_tot += step_cache.get((S, j), step(S, j))
        S |= (1 << j)
    out = {
        "min_float": float(dp[FULL] - target),
        "optimal_order": order,
        "identity_float": float(id_tot - target),
        "D": int(m),
        "optimal_count_approx": None,
    }
    if want_all_optima:
        # count optimal paths (within 1e-12) via DP counts
        cnt = [0] * (1 << N)
        cnt[0] = 1
        for S in _ORDER:
            if cnt[S] == 0:
                continue
            for j in range(N):
                if (S >> j) & 1:
                    continue
                T = S | (1 << j)
                if abs(dp[T] - (dp[S] + step_cache[(S, j)])) <= 1e-12 * max(1.0, abs(dp[T])):
                    cnt[T] += cnt[S]
        out["optimal_count_approx"] = int(cnt[FULL])
    return out


def order_dp_matches_stats(K, stats=None):
    """Check the identity-order DP float value against fast9 stats."""
    od = order_dp_float(K)
    if stats is None:
        stats = F.FastEval().eval_key(K)
    return abs(od["identity_float"] - stats["R_phi"]) < 1e-12, od
