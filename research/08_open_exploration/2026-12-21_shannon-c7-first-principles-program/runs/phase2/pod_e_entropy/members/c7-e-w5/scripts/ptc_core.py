#!/usr/bin/env python3
"""c7-e-w5 phase-1 PTC core: exact rational KKT solver, entropy/overlap features,
rigorous Fraction interval arithmetic and rational log/sqrt bounds.

All definitions follow runs/phase1/pod_e_entropy/PHASE1_BRIEF.md:
  C7 on Z7; W_s = I + s A(C7) (entries 1 on equal, s on C7-adjacent, 0 else);
  W_s^{otimes n}(x,y) = s^{a(x,y)} if every coordinate is equal or adjacent,
  else 0, where a(x,y) = #{i : x_i ~ y_i} (adjacent only; equal gives 0).
  m_n(s)=min_{p in Delta} p^T W p;
  q(x,y)=p_x p_y W(x,y)/m_n(s);
  Delta_n=(H(p)+ln m_n(s))/n; Lambda_n=E_q[a]/n;
  I_q(X;Y)=2H(p)-H(q).
Exact rational arithmetic uses fractions.Fraction; logarithms are float only in
the reporting layer. Rigorous bounds for n=1 interval certificates use exact
Fraction interval arithmetic with atanh-series rational log bounds.
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction as F

N = 7
# C7 adjacency: ±1 mod 7
ADJ = {(i, (i + 1) % N) for i in range(N)} | {(i, (i - 1) % N) for i in range(N)}


def state_tuples(n: int):
    return list(itertools.product(range(N), repeat=n))


def a_of(x, y) -> int | None:
    """Overlap count a(x,y), or None if some coordinate is neither equal nor adjacent."""
    a = 0
    for u, v in zip(x, y):
        if u == v:
            continue
        d = (u - v) % N
        if d in (1, 6):
            a += 1
        else:
            return None
    return a


def build_neighbors(n: int):
    """NBR[x_idx] = list of (y_idx, a(x,y)) for all y with W_xy nonzero (including x)."""
    states = state_tuples(n)
    idx = {s: i for i, s in enumerate(states)}
    nbr = [[] for _ in states]
    for i, x in enumerate(states):
        # generate all y with each coordinate in {x_k, x_k-1, x_k+1} mod 7
        choices = []
        for c in x:
            choices.append((c, (c + 1) % N, (c - 1) % N))
        for y in itertools.product(*choices):
            a = a_of(x, y)
            assert a is not None
            nbr[i].append((idx[y], a))
    return states, idx, nbr


# precompute for n = 1,2,3 (343*27 entries max)
STATES = {}
INDEX = {}
NBR = {}
for _n in (1, 2, 3):
    STATES[_n], INDEX[_n], NBR[_n] = build_neighbors(_n)


def W_weight(a: int, s: F) -> F:
    return s ** a


def kkt_matrix_exact(n: int, S, s: F):
    """Return (M,b) for the exact KKT linear system on support S:
    sum_{j in S} W_ij p_j - m = 0 (i in S), sum p = 1."""
    pos = {v: t for t, v in enumerate(S)}
    k = len(S)
    M = [[F(0)] * (k + 1) for _ in range(k + 1)]
    b = [F(0)] * (k + 1)
    for t, i in enumerate(S):
        for j, a in NBR[n][i]:
            if j in pos:
                M[t][pos[j]] += s ** a
        M[t][k] = F(-1)
        b[t] = F(0)
    for u in range(k):
        M[k][u] = F(1)
    M[k][k] = F(0)
    b[k] = F(1)
    return M, b


def solve_linear_exact(M, b):
    """Gaussian elimination over Q; returns None if singular."""
    n = len(M)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if A[r][c] != 0:
                piv = r
                break
        if piv is None:
            return None
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                fac = A[r][c] / pv
                for kk in range(c, n + 1):
                    A[r][kk] -= fac * A[c][kk]
    if any(A[i][i] == 0 for i in range(n)):
        return None
    return [A[i][n] / A[i][i] for i in range(n)]


def kkt_exact(n: int, S, s: F):
    """Solve exact KKT on support S; return dict weights and m, or None if singular."""
    M, b = kkt_matrix_exact(n, S, s)
    sol = solve_linear_exact(M, b)
    if sol is None:
        return None
    p = {S[t]: sol[t] for t in range(len(S))}
    m = sol[-1]
    return p, m


def kkt_slacks_exact(n: int, S, s: F, p, m):
    """Return (min_off_support_slack, all_positive, min_weight) exactly."""
    Sset = set(S)
    all_pos = all(v > 0 for v in p.values())
    min_w = min(p.values())
    min_slack = None
    # compute (W p)_j for all j; only j not in support matter (for j in support = m)
    for j in range(len(STATES[n])):
        if j in Sset:
            continue
        val = F(0)
        for i, a in NBR[n][j]:
            if i in p:
                val += p[i] * (s ** a)
        slack = val - m
        if min_slack is None or slack < min_slack:
            min_slack = slack
    return min_slack, all_pos, min_w


def enumerate_kkt_exact(n: int, s: F, require_feasible: bool = True):
    """Enumerate all nonempty supports, solve exact KKT, optionally filter p>0 and slacks>=0.
    Returns list of dicts: support, p, m, min_slack, min_weight."""
    V = 7 ** n
    out = []
    for mask in range(1, 1 << V):
        S = [i for i in range(V) if (mask >> i) & 1]
        if len(S) > 26:  # n=1 only; n>=2 enumeration not used
            raise ValueError("support enumeration only for n=1 here")
        r = kkt_exact(n, S, s)
        if r is None:
            continue
        p, m = r
        slack, allpos, minw = kkt_slacks_exact(n, S, s, p, m)
        if require_feasible:
            if not allpos or (slack is not None and slack < 0):
                continue
        out.append({"support": S, "p": p, "m": m, "min_slack": slack, "min_weight": minw})
    return out


def solve_kkt_float(n: int, S, s: float):
    """Float KKT solve on support S (for fine-grid scans; not a certificate)."""
    import numpy as np

    pos = {v: t for t, v in enumerate(S)}
    k = len(S)
    M = np.zeros((k + 1, k + 1))
    b = np.zeros(k + 1)
    for t, i in enumerate(S):
        for j, a in NBR[n][i]:
            if j in pos:
                M[t, pos[j]] += s ** a
        M[t, k] = -1.0
    M[k, :k] = 1.0
    b[k] = 1.0
    try:
        sol = np.linalg.solve(M, b)
    except np.linalg.LinAlgError:
        return None
    p = {S[t]: float(sol[t]) for t in range(k)}
    m = float(sol[-1])
    return p, m


def kkt_slacks_float(n: int, S, s: float, p, m):
    Sset = set(S)
    min_success = min(p.values())
    min_slack = float("inf")
    V = 7 ** n
    for j in range(V):
        if j in Sset:
            continue
        val = 0.0
        for i, a in NBR[n][j]:
            if i in p:
                val += p[i] * (s ** a)
        sl = val - m
        if sl < min_slack:
            min_slack = sl
    return min_slack, min_success


def features(n: int, s, p, m=None, exact_m=None):
    """Compute entropy / overlap features from a distribution p on support (dict idx->weight).
    s may be Fraction or float. Uses float arithmetic for logs (laboratory precision).
    Returns dict with H, Delta, Lambda, E, Iq, qx, eta, Vh, Vara, Varr, Theta, C1, Hq, m.
    """
    sf = float(s)
    p_list = [(i, float(v)) for i, v in p.items() if float(v) != 0.0]
    if m is None:
        mf = 0.0
        pd = {i: float(v) for i, v in p.items()}
        for i, _ in p_list:
            for j, a in NBR[n][i]:
                if j in pd:
                    mf += pd[i] * pd[j] * (sf ** a)
    else:
        mf = float(m)
    Hp = -sum(pv * math.log(pv) for _, pv in p_list)
    q = {}
    E = 0.0
    E2 = 0.0
    for i, pi in p_list:
        for j, a in NBR[n][i]:
            if j in p:
                pj = float(p[j])
                if pj == 0.0:
                    continue
                val = pi * pj * (sf ** a) / mf
                if val > 0.0:
                    q[(i, j)] = val
                    E += val * a
                    E2 += val * a * a
    Hq = -sum(val * math.log(val) for val in q.values() if val > 0.0)
    Delta = (Hp + math.log(mf)) / n
    Lambda = E / n
    Iq = 2 * Hp - Hq
    # h(x)=E_q[a|X=x]
    h = {}
    for i, pi in p_list:
        ssum = 0.0
        for j, a in NBR[n][i]:
            if j in p:
                pj = float(p[j])
                if pj == 0.0:
                    continue
                val = pi * pj * (sf ** a) / mf
                if val > 0.0:
                    ssum += val * a
        h[i] = ssum / pi if pi > 0 else 0.0
    Eh = sum(float(p[i]) * h[i] for i, _ in p_list)
    Vh = sum(float(p[i]) * (h[i] - Eh) ** 2 for i, _ in p_list)
    Vara = E2 - E * E
    Varr = 0.0
    for (i, j), val in q.items():
        r = None
        # need a(i,j): find in NBR[n][i]
        aij = next(a for jj, a in NBR[n][i] if jj == j)
        r = aij - h[i] - h[j] + Eh
        Varr += val * r * r
    Theta = 2.0 * Vh - (Vara - E)
    C1 = 2.0 * Vh + E - Varr
    qx = sum(q[(i, i)] for i, _ in p_list if (i, i) in q)
    return {
        "m": mf,
        "H": Hp,
        "Hq": Hq,
        "Delta": Delta,
        "Lambda": Lambda,
        "E": E,
        "Iq": Iq,
        "qx": qx,
        "eta": 1.0 - qx,
        "Vh": Vh,
        "Vara": Vara,
        "Varr": Varr,
        "Theta": Theta,
        "C1": C1,
    }


def ratio_trmi(feat, n):
    """Delta_n / (I_q/n) = n*Delta_n/Iq."""
    return n * feat["Delta"] / feat["Iq"]


def ratio_eoh(feat):
    return feat["Delta"] / math.sqrt(feat["Lambda"]) if feat["Lambda"] > 0 else float("nan")


# ---------------------------------------------------------------------------
# n = 1 exact branch formulas
# ---------------------------------------------------------------------------
def branch_A(s):
    """Exact Branch A p and m (s rational or float).  Returns (dict index->F, m)."""
    if isinstance(s, F):
        one, two, five = F(1), F(2), F(5)
        D = five - s - s * s
        a = one / D
        b = (one - s) / D
        c = (one + s - s * s) / D
        return {0: a, 1: b, 2: b, 3: a, 5: c}, c
    D = 5 - s - s * s
    a = 1 / D
    b = (1 - s) / D
    c = (1 + s - s * s) / D
    return {0: a, 1: b, 2: b, 3: a, 5: c}, c


def branch_B(s):
    """Exact Branch B p and m."""
    if isinstance(s, F):
        one, two = F(1), F(2)
        den = two * (two + s)
        a = one / den
        b = (one + s) / den
        return {0: a, 1: a, 3: b, 5: b}, b
    den = 2 * (2 + s)
    a = 1 / den
    b = (1 + s) / den
    return {0: a, 1: a, 3: b, 5: b}, b


# ---------------------------------------------------------------------------
# rigorous Fraction interval arithmetic
# ---------------------------------------------------------------------------
class Iv:
    __slots__ = ("lo", "hi")
    ROUND_DIGITS = 18  # outward rounding keeps Fractions small; still rigorous

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        lo = F(lo)
        hi = F(hi)
        if lo > hi:
            raise ValueError("empty interval")
        self.lo = lo
        self.hi = hi

    def round_out(self, digits=None):
        digits = self.ROUND_DIGITS if digits is None else digits
        if digits is None:
            return self
        scale = 10 ** digits
        lo_num = (self.lo.numerator * scale) // self.lo.denominator
        hi_num = -((-self.hi.numerator * scale) // self.hi.denominator)
        return Iv(F(lo_num, scale), F(hi_num, scale))

    @staticmethod
    def _coerce(x):
        return x if isinstance(x, Iv) else Iv(x)

    def __add__(self, other):
        o = Iv._coerce(other)
        return Iv(self.lo + o.lo, self.hi + o.hi).round_out()

    def __radd__(self, other):
        return Iv._coerce(other) + self

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-Iv._coerce(other))

    def __rsub__(self, other):
        return Iv._coerce(other) - self

    def __mul__(self, other):
        o = Iv._coerce(other)
        vals = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return Iv(min(vals), max(vals)).round_out()

    def __rmul__(self, other):
        return Iv._coerce(other) * self

    def __truediv__(self, other):
        o = Iv._coerce(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval division by interval containing 0")
        inv = Iv(F(1) / o.hi, F(1) / o.lo).round_out()
        return (self * inv).round_out()

    def __rtruediv__(self, other):
        return Iv._coerce(other) / self

    def sqr(self):
        if self.lo >= 0:
            return Iv(self.lo * self.lo, self.hi * self.hi).round_out()
        if self.hi <= 0:
            return Iv(self.hi * self.hi, self.lo * self.lo).round_out()
        return Iv(F(0), max(self.lo * self.lo, self.hi * self.hi)).round_out()

    def __repr__(self):
        return f"Iv({float(self.lo):.12g},{float(self.hi):.12g})"


# rational log bounds via atanh series with power-of-two reduction
_TERMS = 8


def _ln2_bounds():
    # ln 2 = 2 atanh(1/3) = 2 sum_{k>=0} (1/3)^(2k+1)/(2k+1)
    z = F(1, 3)
    z2 = z * z
    term = z
    ssum = F(0)
    for k in range(_TERMS):
        ssum += term / (2 * k + 1)
        term *= z2
    lo = 2 * ssum
    hi = 2 * (ssum + term / (2 * _TERMS + 1))
    return lo, hi


LN2_LO, LN2_HI = _ln2_bounds()


def ln_bounds(x):
    """Rigorous rational (lo,hi) for natural log of positive Fraction x."""
    x = F(x)
    if x <= 0:
        raise ValueError("ln of nonpositive")
    if x == 1:
        return F(0), F(0)
    # write x = 2^m * y with 1 <= y < 2
    # find m = floor(log2 x) exactly
    num, den = x.numerator, x.denominator
    m = num.bit_length() - den.bit_length()
    # adjust so that 2^m <= x < 2^(m+1)
    def pow2(e):
        if e >= 0:
            return F(1 << e)
        return F(1, 1 << (-e))

    while x < pow2(m):
        m -= 1
    while x >= pow2(m + 1):
        m += 1
    y = x / pow2(m)
    assert F(1) <= y < F(2)
    z = (y - 1) / (y + 1)
    z2 = z * z
    term = z
    ssum = F(0)
    for k in range(_TERMS):
        ssum += term / (2 * k + 1)
        term *= z2
    lny_lo = 2 * ssum
    lny_hi = 2 * (ssum + term / (2 * _TERMS + 1))
    if m >= 0:
        mlo = m * LN2_LO
        mhi = m * LN2_HI
    else:
        # m<0: m*ln2 with ln2 in [LO,HI] is in [m*HI, m*LO]
        k = -m
        mlo, mhi = -k * LN2_HI, -k * LN2_LO
    return mlo + lny_lo, mhi + lny_hi


def iv_log(x: Iv):
    """Rigorous interval for ln(x) for x>0; monotone."""
    if x.lo <= 0:
        raise ValueError("log interval crosses 0")
    lo, _ = ln_bounds(x.lo)
    _, hi = ln_bounds(x.hi)
    return Iv(lo, hi)


_SQRT_SCALE_DIGITS = 18
_SQRT_SCALE = 10 ** _SQRT_SCALE_DIGITS


def sqrt_bounds(x):
    """Rigorous rational (lo,hi) for sqrt(x), x>0."""
    x = F(x)
    if x <= 0:
        raise ValueError("sqrt nonpositive")
    # lower: floor(sqrt(floor(x*S^2)))
    scaled = (x.numerator * _SQRT_SCALE * _SQRT_SCALE) // x.denominator
    n = math.isqrt(scaled)
    lo = F(n, _SQRT_SCALE)
    # ensure lo^2 <= x
    while lo * lo > x:
        lo -= F(1, _SQRT_SCALE)
    hi = F(n + 1, _SQRT_SCALE)
    while hi * hi < x:
        hi += F(1, _SQRT_SCALE)
    return lo, hi


def iv_sqrt(x: Iv):
    if x.lo <= 0:
        raise ValueError("sqrt interval crosses 0")
    lo, _ = sqrt_bounds(x.lo)
    _, hi = sqrt_bounds(x.hi)
    return Iv(lo, hi)


# ---------------------------------------------------------------------------
# Branch-A n=1 interval functions
# ---------------------------------------------------------------------------
def branchA_intervals(s_iv: Iv):
    """Return interval p, m, q entries, H(p), H(q), Delta, Lambda, I_q on Branch A."""
    one, five = Iv(F(1)), Iv(F(5))
    s = s_iv
    D = five - s - s.sqr()
    a = one / D
    b = (one - s) / D
    c = (one + s - s.sqr()) / D
    p = {0: a, 1: b, 2: b, 3: a, 5: c}
    m = c
    Hp = Iv(F(0))
    for idx in (0, 1, 2, 3, 5):
        pv = p[idx]
        # p * (-ln p)
        neglog = -iv_log(pv)
        Hp = Hp + pv * neglog
    # q nonzero entries on Branch A: diag x=x for x in {0,1,2,3,5}; offdiag edges
    # internal edges (0,1),(1,2),(2,3), ordered both ways
    q = {}
    for idx in (0, 1, 2, 3, 5):
        q[(idx, idx)] = (p[idx] * p[idx]) / m
    for u, v in ((0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2)):
        q[(u, v)] = (p[u] * p[v] * s) / m
    Hq = Iv(F(0))
    for val in q.values():
        neglog = -iv_log(val)
        Hq = Hq + val * neglog
    lnm = iv_log(m)
    Delta = Hp + lnm
    Lambda = Iv(F(0))
    for (u, v), val in q.items():
        if u != v:
            Lambda = Lambda + val
    Iq = Iv(2) * Hp - Hq
    return {"p": p, "m": m, "q": q, "Hp": Hp, "Hq": Hq, "lnm": lnm,
            "Delta": Delta, "Lambda": Lambda, "Iq": Iq}


def branchA_interval_certificate(r0: F, r1: F, ncells: int, beta: F, c_eoh: F):
    """Certify TRMI(beta) and EOH(c_eoh,1/2) along Branch A over [r0,r1]."""
    assert r0 < r1 and ncells >= 1
    G_lo_all = None
    G_hi_all = None
    Rtrmi_lo_all = None
    Rtrmi_hi_all = None
    Reoh_lo_all = None
    Reoh_hi_all = None
    Delta_lo_all = None
    Iq_lo_all = None
    cells = []
    for k in range(ncells):
        a = r0 + (r1 - r0) * F(k, ncells)
        b = r0 + (r1 - r0) * F(k + 1, ncells)
        iv = Iv(a, b)
        data = branchA_intervals(iv)
        # G=Delta-beta*Iq
        G = data["Delta"] - Iv(beta) * data["Iq"]
        # ratio TRMI = Delta/Iq
        Rtrmi = data["Delta"] / data["Iq"]
        # ratio EOH = Delta/sqrt(Lambda)
        sqL = iv_sqrt(data["Lambda"])
        Reoh = data["Delta"] / sqL
        cells.append({
            "lo": str(a), "hi": str(b),
            "G_lo_float": float(G.lo), "G_hi_float": float(G.hi),
            "Rtrmi_lo_float": float(Rtrmi.lo), "Rtrmi_hi_float": float(Rtrmi.hi),
            "Reoh_lo_float": float(Reoh.lo), "Reoh_hi_float": float(Reoh.hi),
        })
        G_lo_all = G.lo if G_lo_all is None else min(G_lo_all, G.lo)
        G_hi_all = G.hi if G_hi_all is None else max(G_hi_all, G.hi)
        Rtrmi_lo_all = Rtrmi.lo if Rtrmi_lo_all is None else min(Rtrmi_lo_all, Rtrmi.lo)
        Rtrmi_hi_all = Rtrmi.hi if Rtrmi_hi_all is None else max(Rtrmi_hi_all, Rtrmi.hi)
        Reoh_lo_all = Reoh.lo if Reoh_lo_all is None else min(Reoh_lo_all, Reoh.lo)
        Reoh_hi_all = Reoh.hi if Reoh_hi_all is None else max(Reoh_hi_all, Reoh.hi)
        Delta_lo_all = data["Delta"].lo if Delta_lo_all is None else min(Delta_lo_all, data["Delta"].lo)
        Iq_lo_all = data["Iq"].lo if Iq_lo_all is None else min(Iq_lo_all, data["Iq"].lo)
    return {
        "r0": str(r0), "r1": str(r1), "ncells": ncells,
        "beta": str(beta), "c_eoh": str(c_eoh),
        "G_lo_float": float(G_lo_all), "G_hi_float": float(G_hi_all),
        "Rtrmi_lo": float(Rtrmi_lo_all), "Rtrmi_hi": float(Rtrmi_hi_all),
        "Reoh_lo": float(Reoh_lo_all), "Reoh_hi": float(Reoh_hi_all),
        "Delta_min_lo": float(Delta_lo_all), "Iq_min_lo": float(Iq_lo_all),
        "all_G_lower_positive": bool(G_lo_all > 0),
        "cells_sample": cells[:2] + cells[-2:],
    }
