#!/usr/bin/env python3
"""Exact rational + rational-interval certifier utilities for the Phase-10
entropy-gap / weak-TRMI verification.

All logs are natural. Exact rational arithmetic via fractions.Fraction.
ln(x) for rational x>0 is enclosed by rigorous atanh-series partial sums:
  ln(a/b)=2 atanh(z), z=(a-b)/(a+b); if z>=0 use positive series
  2*(z+z^3/3+...+z^{2N-1}/(2N-1)) with tail <= 2*z^{2N+1}/((2N+1)(1-z^2));
  if z<0 use ln(a/b)=-ln(b/a).  No floating point in enclosures.
"""
from fractions import Fraction as F
import itertools, math

U1_FLOAT = 1.0/(2.0*math.cos(math.pi/7.0))
THETA_FLOAT = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
# rational brackets around u1 and 3/5:
U1_LO = F(55495813208737, 10**14)   # 0.55495813208737 < u1
U1_HI = F(554958132087372, 10**15)   # u1 < 0.554958132087372
THREE_FIFTHS = F(3,5)


def ln_frac_interval(x, N=60):
    """Rigorous interval [lo,hi] (Fractions) containing ln(x), x>0 rational."""
    x = F(x)
    if x <= 0:
        raise ValueError('log of nonpositive')
    if x == 1:
        return F(0), F(0)
    if x < 1:
        lo, hi = ln_frac_interval(1/x, N)
        return -hi, -lo
    # x>1: z=(x-1)/(x+1) in (0,1)
    z = (x-1)/(x+1)
    z2 = z*z
    s = F(0); term = z
    for k in range(N):
        s += term/(2*k+1)
        term *= z2
    # next term is z^{2N+1}; tail <= 2*z^{2N+1}/((2N+1)(1-z^2))
    tail = 2*term/((2*N+1)*(1-z2))
    return 2*s, 2*s + tail


def ln_interval_enclose(lo, hi, N=60):
    """If 0<lo<=x<=hi, return interval containing ln(x) for any x in [lo,hi]."""
    a, _ = ln_frac_interval(lo, N)
    _, b = ln_frac_interval(hi, N)
    return min(a, b), max(a, b)


class IV:
    """Simple rational interval arithmetic (closed intervals)."""
    def __init__(self, lo, hi=None):
        self.lo = F(lo); self.hi = F(lo if hi is None else hi)
        if self.lo > self.hi: raise ValueError('bad interval')
    def __add__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(self.lo+o.lo, self.hi+o.hi)
    __radd__ = __add__
    def __neg__(self): return IV(-self.hi, -self.lo)
    def __sub__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(self.lo-o.hi, self.hi-o.lo)
    def __rsub__(self, o): return IV(o) - self
    def __mul__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        vals = [self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi]
        return IV(min(vals), max(vals))
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        if o.lo <= 0 <= o.hi: raise ZeroDivisionError('interval contains 0')
        inv = IV(F(1)/o.hi, F(1)/o.lo)
        return self*inv
    def square(self): return self*self
    def __pow__(self, k):
        # integer power
        if k < 0: return IV(1)/ (self**(-k))
        r = IV(1)
        for _ in range(k): r = r*self
        return r
    def __repr__(self): return f'[{float(self.lo):.12g},{float(self.hi):.12g}]'


def W1_frac(s):
    s = F(s)
    W = [[F(0)]*7 for _ in range(7)]
    for i in range(7):
        W[i][i] = F(1); W[i][(i+1)%7] = s; W[i][(i-1)%7] = s
    return W


def solve_frac(A, b):
    """Exact Gaussian elimination for square rational system; None if singular."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = None
        for r in range(c, n):
            if M[r][c] != 0: p = r; break
        if p is None: return None
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x/piv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [M[r][j]-f*M[c][j] for j in range(n+1)]
    return [M[i][n] for i in range(n)]


def branch_A(s):
    s = F(s)
    den = 5 - s - s*s
    p = [F(0)]*7
    p[0] = 1/den; p[1] = (1-s)/den; p[2] = (1-s)/den; p[3] = 1/den
    p[5] = (1+s-s*s)/den
    return p, (1+s-s*s)/den


def branch_A_iv(s_iv):
    """Interval version of Branch A over s in s_iv (assumes denominators positive)."""
    s = s_iv
    den = IV(5) - s - s*s
    p = [IV(0)]*7
    p[0] = IV(1)/den; p[1] = (IV(1)-s)/den; p[2] = p[1]; p[3] = IV(1)/den
    p[5] = (IV(1)+s-s*s)/den
    m = (IV(1)+s-s*s)/den
    return p, m


def n1_exact_at(s):
    """Exact rational-point n=1 certifier: enumerate all supports, solve KKT over Q.
    Returns dict with all valid KKT candidates sorted by m and branch-A check."""
    s = F(s)
    W = W1_frac(s)
    cands = []
    for r in range(1,8):
        for S in itertools.combinations(range(7), r):
            k = len(S)
            A = [[W[i][j] for j in S] + [F(-1)] for i in S] + [[F(1)]*k + [F(0)]]
            sol = solve_frac(A, [F(0)]*k + [F(1)])
            if sol is None: continue
            p = {S[i]: sol[i] for i in range(k)}; m = sol[k]
            if any(v <= 0 for v in p.values()): continue
            Wp = [sum((W[i][j]*p.get(j,F(0)) for j in S), F(0)) for i in range(7)]
            if any(Wp[i] < m for i in range(7) if i not in S): continue
            cands.append((m, S, p))
    cands.sort(key=lambda t: t[0])
    mmin = cands[0][0]
    globals_ = [c for c in cands if c[0] == mmin]
    pA, mA = branch_A(s)
    # Branch A KKT exact: Wp=m on support {0,1,2,3,5}; off-support >=m
    okA = (mA == mmin)
    if okA:
        for i in range(7):
            Wp_i = sum(W[i][j]*pA[j] for j in range(7))
            if i in (0,1,2,3,5):
                if Wp_i != mA: okA = False; break
            else:
                if Wp_i < mA: okA = False; break
    return {'s': s, 'm_min': mmin, 'n_global_candidates': len(globals_),
            'global_supports': [g[1] for g in globals_],
            'all_candidates_m': [str(c[0]) for c in cands],
            'branchA_matches': bool(okA), 'branchA_p': [str(x) for x in pA],
            'branchA_m': str(mA)}


def n1_stats_exact(s):
    """At rational s in window, use exact KKT classification then rigorous
    rational/log interval enclosures for H, L, Delta, qx, I_q etc.
    Returns interval dict and floats."""
    s = F(s)
    cert = n1_exact_at(s)
    pA, mA = branch_A(s)
    # H = -sum p_i ln p_i exact interval
    Hlo = F(0); Hhi = F(0)
    for pi in pA:
        if pi == 0: continue
        lo, hi = ln_frac_interval(pi)
        # -p ln p; ln p negative, so multiply by -p
        Hlo += -pi * hi; Hhi += -pi * lo
    # L=-ln m interval
    lmlo, lmhi = ln_frac_interval(mA)
    Llo, Lhi = -lmhi, -lmlo
    Dlo, Dhi = Hlo - Lhi, Hhi - Llo   # H-L
    qx = sum(x*x for x in pA)/mA
    norm2 = sum(x*x for x in pA)
    # H2=-ln norm2 = L+ln(1/qx) both upper/lower
    nl2lo, nl2hi = ln_frac_interval(norm2)
    H2lo, H2hi = -nl2hi, -nl2lo
    # E[a] exact for n=1: q_xy=p_xp_y W_xy/m; sum adjacent
    E = F(0)
    for i in range(7):
        for j in range(7):
            if (i-j)%7 in (1,6):
                E += pA[i]*pA[j]*s / mA
    # I_q=L - E ln(1/s) = L + E ln(s) (since ln s<0; interval)
    sllo, slhi = ln_frac_interval(s)
    Eqlo, Eqhi = E*sllo, E*slhi
    Iqlo, Iqhi = Llo+Eqlo, Lhi+Eqhi
    Ratlo = Dlo/Iqhi; Rathhi = Dhi/Iqlo
    c = Dlo/F(1), Dhi/F(1)  # n=1
    return {'s': s, 'm': mA, 'L_interval': [Llo, Lhi], 'H_interval': [Hlo, Hhi],
            'Delta_interval': [Dlo, Dhi], 'c_interval': [Dlo, Dhi],
            'qx': qx, 'norm2': norm2, 'H2_interval': [H2lo, H2hi],
            'E_a': E, 'Iq_interval': [Iqlo, Iqhi], 'TRMI_ratio_interval': [Ratlo, Rathhi],
            'branchA_global': cert['branchA_matches'],
            'floors': {'H_minus_17_16L_interval': [Hlo-F(17,16)*Lhi, Hhi-F(17,16)*Llo],
                       'H2_minus_17_16L_interval': [H2lo-F(17,16)*Lhi, H2hi-F(17,16)*Llo],
                       'H_minus_2_3ln7_interval': [Hlo-ln_frac_interval(F(7))[1]*F(2,3), Hhi-ln_frac_interval(F(7))[0]*F(2,3)],
                       'H2_minus_2_3ln7_interval': [H2lo-ln_frac_interval(F(7))[1]*F(2,3), H2hi-ln_frac_interval(F(7))[0]*F(2,3)]},
            'passes': {'H_17_16': bool(Hlo >= F(17,16)*Lhi), 'H2_17_16': bool(H2lo >= F(17,16)*Lhi),
                       'H_23ln7': bool(Hlo >= F(2,3)*ln_frac_interval(F(7))[1]),
                       'H2_23ln7': bool(H2lo >= F(2,3)*ln_frac_interval(F(7))[1])}}


def interval_branch_A_window():
    """Rational interval enclosures over s in [U1_LO, 3/5] for Branch A:
    positivity, entropy/floors/ratio.  Input interval slightly extends below
    u1, so positivity of all margins also covers the true [u1,3/5]."""
    s = IV(U1_LO, THREE_FIFTHS)
    p, m = branch_A_iv(s)
    pos = all(pi.lo > 0 for pi in p) and m.lo > 0
    # H=-sum p ln p: g(p)=-p ln p is concave; minimum at an endpoint of p-interval,
    # maximum <=1 (safe: max of -p ln p is 1/e<1), but use tighter endpoints max.
    Hlo = F(0); Hhi = F(0)
    for pi in p:
        if pi.hi == 0:
            continue
        a, _ = ln_frac_interval(pi.lo)   # pi.lo>0
        _, b = ln_frac_interval(pi.hi)
        g_lo = min(-pi.lo*b, -pi.hi*a)
        g_hi = max(-pi.lo*a, -pi.hi*b, F(1))  # 1 is safe (true max 1/e)
        Hlo += g_lo; Hhi += g_hi
    lmlo, lmhi = ln_frac_interval(m.lo)
    _, lmhi2 = ln_frac_interval(m.hi)
    Llo, Lhi = -lmhi2, -lmlo
    n2 = IV(0)
    for pi in p: n2 = n2 + pi.square()
    qx = n2 / m
    Esum = IV(0)
    for i in range(7):
        for j in ((i+1)%7,(i-1)%7):
            Esum = Esum + p[i]*p[j]
    E = s*Esum/m
    lslo, lshi = ln_interval_enclose(s.lo, s.hi)  # ln s in [lslo,lshi], negative
    Eln = E*IV(lslo, lshi)
    Iqlo = Llo + Eln.lo; Iqhi = Lhi + Eln.hi
    Dlo, Dhi = Hlo-Lhi, Hhi-Llo
    la, _ = ln_frac_interval(n2.lo); _, lb = ln_frac_interval(n2.hi)
    H2lo, H2hi = -lb, -la
    ln7lo, ln7hi = ln_frac_interval(F(7))
    out = {
        's_interval': [str(s.lo), str(s.hi)], 'positive_support_all_s': bool(pos),
        'p0_interval': [float(p[0].lo), float(p[0].hi)],
        'p1_interval': [float(p[1].lo), float(p[1].hi)],
        'p5_interval': [float(p[5].lo), float(p[5].hi)],
        'm_interval': [float(m.lo), float(m.hi)],
        'H_interval': [float(Hlo), float(Hhi)], 'H_lo_float': float(Hlo), 'H_hi_float': float(Hhi),
        'L_interval': [float(Llo), float(Lhi)], 'L_lo_float': float(Llo), 'L_hi_float': float(Lhi),
        'Delta_interval': [float(Dlo), float(Dhi)], 'Delta_lo_float': float(Dlo), 'Delta_hi_float': float(Dhi),
        'c_interval': [float(Dlo), float(Dhi)],
        'qx_interval': [float(qx.lo), float(qx.hi)], 'qx_lo_float': float(qx.lo), 'qx_hi_float': float(qx.hi),
        'norm2_interval': [float(n2.lo), float(n2.hi)],
        'H2_interval': [float(H2lo), float(H2hi)], 'H2_lo_float': float(H2lo), 'H2_hi_float': float(H2hi),
        'E_interval': [float(E.lo), float(E.hi)], 'Iq_interval': [float(Iqlo), float(Iqhi)],
        'TRMI_ratio_interval': [float(Dlo/Iqhi), float(Dhi/Iqlo)],
        'H_minus_17_16L_interval': [float(Hlo-F(17,16)*Lhi), float(Hhi-F(17,16)*Llo)],
        'H2_minus_17_16L_interval': [float(H2lo-F(17,16)*Lhi), float(H2hi-F(17,16)*Llo)],
        'H_minus_2_3ln7_interval': [float(Hlo-F(2,3)*ln7hi), float(Hhi-F(2,3)*ln7lo)],
        'H2_minus_2_3ln7_interval': [float(H2lo-F(2,3)*ln7hi), float(H2hi-F(2,3)*ln7lo)],
    }
    out['passes'] = {
        'H_ge_17_16L_all_s': bool(out['H_minus_17_16L_interval'][0] > 0),
        'H2_ge_17_16L_all_s': bool(out['H2_minus_17_16L_interval'][0] > 0),
        'H_ge_2_3ln7_all_s': bool(out['H_minus_2_3ln7_interval'][0] > 0),
        'H2_ge_2_3ln7_all_s': bool(out['H2_minus_2_3ln7_interval'][0] > 0),
    }
    return out


if __name__ == '__main__':
    print('ln2', [float(x) for x in ln_frac_interval(F(2))])
    print('n1 at u1 bracket', n1_exact_at(F(554958132087371,10**15)))
    print('window interval', interval_branch_A_window()['passes'])
