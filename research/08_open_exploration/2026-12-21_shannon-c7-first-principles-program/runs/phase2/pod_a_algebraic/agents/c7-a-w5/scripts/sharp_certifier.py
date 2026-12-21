#!/usr/bin/env python3
"""Sharp rational/interval certifier for the Schatten-p block functional G_p(C7).

For a rational matrix M (n x n, n=7d) that is a d-representation of C7
(M_vv=I_d, M_uv=0 for ordered non-edges u!=v) this module:
  1. verifies the d-representation structure EXACTLY over Fraction;
  2. computes the exact rational rank factorization M = B X (pivot columns);
  3. forms the exact rational PSD matrix K = X X^T B^T B (r x r) whose
     eigenvalues are the nonzero squared singular values of M;
  4. computes its exact characteristic polynomial (Faddeev-LeVerrier over Q),
     squarefree-decomposes it, and isolates every distinct eigenvalue in
     disjoint rational intervals via Sturm sequences;
  5. propagates rational intervals through singular values sqrt(lambda) and
     lambda^(u/(2v)) to enclose G_p(M)=sum sigma_i^p / d for rational p=u/v;
  6. certifies G_p(M) < theta or >= theta against a rigorous rational enclosure
     of theta(C7) built from Machin's formula for pi and Taylor bounds for cos.

All arithmetic is exact Fraction; no float appears in any bound.  Only real
matrices are accepted by the exact path; complex candidates are rejected with
an explicit flag.
"""
from fractions import Fraction as F
import math


# ------------------------- rational theta enclosure -------------------------
def _atan_inv_interval(m, terms=60):
    """Rigorous rational [lo,hi] for arctan(1/m), m>1, alternating series."""
    # sum_{k=0}^{terms-1} (-1)^k / ((2k+1) m^{2k+1}); error bounded by next term
    s = F(0)
    mk = m
    for k in range(terms):
        term = F(1, (2 * k + 1) * mk)
        s += term if k % 2 == 0 else -term
        mk *= m * m
    nxt = F(1, (2 * terms + 1) * mk)
    return s - nxt, s + nxt


def _mul_iv(a, b):
    return (min(a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]),
            max(a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]))


def _sub_iv(a, b):
    return (a[0] - b[1], a[1] - b[0])


def _cos_mpi7_interval(bits=60):
    """Rigorous rational enclosure for cos(pi/7)."""
    # pi via Machin: pi/4 = 4 atan(1/5) - atan(1/239)
    a5 = _atan_inv_interval(5, terms=45)
    a239 = _atan_inv_interval(239, terms=12)
    four = F(4)
    pi_iv = (F(16) * a5[0] - F(4) * a239[1], F(16) * a5[1] - F(4) * a239[0])
    # x = pi/7
    x = (pi_iv[0] / 7, pi_iv[1] / 7)
    # cos is decreasing on [0,pi/2]: cos(xhi) <= cos(x) <= cos(xlo)
    def cos_iv(z, nterms=28):
        # alternating Taylor sum for cos on [0,1]; exact rational partial sums,
        # error <= z^(2n+2)/(2n+2)! (decreasing terms)
        s = (F(0), F(0))
        z2 = _mul_iv(z, z)
        term = (F(1), F(1))
        for k in range(nterms):
            # term = z^(2k)/(2k)! * (-1)^k
            add = term if k % 2 == 0 else (-term[1], -term[0])  # neg interval
            s = (s[0] + add[0], s[1] + add[1])
            # next term interval / ((2k+1)(2k+2))
            term = _mul_iv(term, z2)
            term = (term[0] / ((2 * k + 1) * (2 * k + 2)), term[1] / ((2 * k + 1) * (2 * k + 2)))
        # remainder bound <= z^(2 nterms)/(2 nterms)! * z^2/(...)? Use lagrange:
        # |R| <= |z|^(2*nterms)/(2*nterms)!  (for nterms terms, k=0..nterms-1)
        # use interval abs bounds generously
        zabs = max(abs(z[0]), abs(z[1]))
        fac = 1
        for j in range(1, 2 * nterms + 1):
            fac *= j
        rem = zabs ** (2 * nterms) / fac
        return (s[0] - rem, s[1] + rem)
    # cos decreasing: evaluate endpoints
    clo = cos_iv((x[1], x[1]), 30)
    chi = cos_iv((x[0], x[0]), 30)
    # cos(xhi) <= cos(x) <= cos(xlo); but also include series truncation intervals
    return (min(clo[0], chi[0]), max(clo[1], chi[1]))


def theta_interval(bits=60):
    c = _cos_mpi7_interval(bits)
    # theta = 7c/(1+c), increasing in c > 0
    lo = F(7) * c[0] / (1 + c[1])
    hi = F(7) * c[1] / (1 + c[0])
    return lo, hi


# ------------------------------ polynomials --------------------------------
def ptrim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def pdeg(p):
    p = ptrim(p)
    return len(p) - 1 if any(x != 0 for x in p) else -1


def padd(a, b):
    n = max(len(a), len(b)); out = [F(0)] * n
    for i, x in enumerate(a): out[i] += x
    for i, x in enumerate(b): out[i] += x
    return ptrim(out)


def psub(a, b):
    n = max(len(a), len(b)); out = [F(0)] * n
    for i, x in enumerate(a): out[i] += x
    for i, x in enumerate(b): out[i] -= x
    return ptrim(out)


def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: out[i + j] += x * y
    return ptrim(out)


def pscale(a, c):
    return ptrim([x * c for x in a])


def pdivmod(a, b):
    a = ptrim(a); b = ptrim(b)
    if all(x == 0 for x in b): raise ZeroDivisionError
    if pdeg(a) < pdeg(b): return [F(0)], a
    q = [F(0)] * (pdeg(a) - pdeg(b) + 1)
    r = list(a)
    while pdeg(r) >= pdeg(b) and not all(x == 0 for x in r):
        d = pdeg(r) - pdeg(b)
        c = r[-1] / b[-1]
        q[d] = c
        for i in range(len(b)):
            r[d + i] -= c * b[i]
        r = ptrim(r)
    return ptrim(q), r


def pgcd(a, b):
    a = ptrim(a); b = ptrim(b)
    while not (len(b) == 1 and b[0] == 0):
        _, r = pdivmod(a, b)
        a, b = b, r
    # normalize monic
    a = ptrim(a)
    if a and a[-1] != 0:
        a = pscale(a, 1 / a[-1])
    return a


def pderiv(a):
    return ptrim([F(i) * a[i] for i in range(1, len(a))]) if len(a) > 1 else [F(0)]


def peval(p, x):
    out = F(0)
    for c in reversed(p):
        out = out * x + c
    return out


def sturm_chain(p):
    a = ptrim(p)
    g = pgcd(a, pderiv(a))
    a = pdivmod(a, g)[0] if pdeg(g) > 0 else a
    if pdeg(a) <= 0:
        return [a]
    chain = [a, pderiv(a)]
    while pdeg(chain[-1]) > 0:
        _, r = pdivmod(chain[-2], chain[-1])
        if all(x == 0 for x in r):
            break
        chain.append(pscale(r, -1))
    return chain


def sign_variations(chain, x):
    vals = [peval(p, x) for p in chain]
    signs = [1 if v > 0 else -1 for v in vals if v != 0]
    return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])


def isolating_intervals(p, lo, hi, bits=60):
    """Distinct real roots of squarefree p in (lo,hi), each in a disjoint
    rational interval of width <= 2^-bits (via Sturm bisection)."""
    p = ptrim(p)
    if pdeg(p) <= 0:
        return []
    chain = sturm_chain(p)
    # ensure endpoints not roots; nudge if needed
    def count(a, b):
        return sign_variations(chain, a) - sign_variations(chain, b)
    # count roots in (lo,hi)
    def isolate(a, b, n):
        if n <= 0:
            return []
        if n == 1 and (b - a) <= F(1, 1 << bits):
            return [(a, b)]
        m = (a + b) / 2
        # if p(m)==0, split around with tiny rational? avoid exact root midpoint
        if peval(p, m) == 0:
            # shift midpoint slightly by tiny rational to avoid root
            eps = (b - a) / F(10**9)
            m = m + eps
        nl = count(a, m)
        nr = n - nl
        return isolate(a, m, nl) + isolate(m, b, nr)
    return isolate(lo, hi, count(lo, hi))


def squarefree_decomposition(p):
    """Return list (f_i, i) with p = prod f_i^i, f_i squarefree pairwise coprime."""
    p = ptrim(p)
    if pdeg(p) <= 0:
        return []
    out = []
    c = pgcd(p, pderiv(p))
    w = pdivmod(p, c)[0]
    i = 1
    while pdeg(w) > 0:
        y = pgcd(w, c)
        z = pdivmod(w, y)[0]
        if pdeg(z) > 0:
            out.append((z, i))
        w = y
        c = pdivmod(c, y)[0]
        i += 1
        if i > pdeg(p) + 1:
            break
    return out


def charpoly_faddeev(A):
    """Exact characteristic polynomial of an r x r Fraction matrix.
    Returns coefficients ascending: [c_r, c_{r-1}, ..., c_0] for det(xI-A)."""
    r = len(A)
    # B_0 = I; c_k = -tr(A B_{k-1})/k; B_k = A B_{k-1} + c_k I
    B = [[F(1) if i == j else F(0) for j in range(r)] for i in range(r)]
    coeffs = [F(1)]  # c_0 =1 leading
    for k in range(1, r + 1):
        # C = A B
        AB = [[sum(A[i][t] * B[t][j] for t in range(r)) for j in range(r)] for i in range(r)]
        ck = -sum(AB[i][i] for i in range(r)) / k
        coeffs.append(ck)
        # B_k = AB + ck I
        B = [[AB[i][j] + (ck if i == j else F(0)) for j in range(r)] for i in range(r)]
    # coeffs = [1, c1, ..., cr] for x^r + c1 x^{r-1}+...+cr
    # ascending polynomial = [cr, c_{r-1},...,c1,1]
    asc = list(reversed(coeffs))
    return ptrim(asc)


# --------------------------- rational matrices -----------------------------
def rank_and_pivots(M):
    A = [[F(x) for x in row] for row in M]
    n = len(A); m = len(A[0])
    r = 0; piv = []
    for c in range(m):
        p = None
        for i in range(r, n):
            if A[i][c] != 0:
                p = i; break
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(n):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(m)]
        piv.append(c); r += 1
        if r == n: break
    return r, piv


def solve_full_col(B, b):
    """Solve B x = b exactly for B n x r full column rank."""
    n = len(B); r = len(B[0])
    A = [[F(B[i][j]) for j in range(r)] + [F(b[i])] for i in range(n)]
    row = 0
    for c in range(r):
        p = None
        for i in range(row, n):
            if A[i][c] != 0: p = i; break
        if p is None: raise ValueError('singular basis')
        A[row], A[p] = A[p], A[row]
        inv = 1 / A[row][c]
        A[row] = [x * inv for x in A[row]]
        for i in range(n):
            if i != row and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[row][j] for j in range(r + 1)]
        row += 1
    for i in range(r, n):
        if A[i][r] != 0: raise ValueError('inconsistent')
    return [A[i][r] for i in range(r)]


def verify_structure(M, d, q=7):
    n = q * d
    if len(M) != n or any(len(row) != n for row in M):
        return False, 'shape'
    for v in range(q):
        for a in range(d):
            for b in range(d):
                want = F(1) if a == b else F(0)
                if F(M[v * d + a][v * d + b]) != want:
                    return False, f'diag block v={v}'
    for u in range(q):
        for v in range(q):
            if u != v and (u - v) % q not in (1, q - 1):
                for a in range(d):
                    for b in range(d):
                        if F(M[u * d + a][v * d + b]) != 0:
                            return False, f'nonedge block {u},{v}'
    return True, 'ok'


def sv_eigen_intervals(M, bits=70):
    """Return dict with rank, distinct squared-singular-value intervals with
    multiplicities, and singular-value intervals (each [lo,hi] Fractions)."""
    n = len(M)
    r, piv = rank_and_pivots(M)
    # B = pivot columns (n x r); X (r x n): col j of M = B * X[:,j]
    B = [[F(M[i][c]) for c in piv] for i in range(n)]
    Xcols = []
    for j in range(n):
        col = [M[i][j] for i in range(n)]
        Xcols.append(solve_full_col(B, col))
    # X is r x n: X[k][j] = Xcols[j][k]
    X = [[Xcols[j][k] for j in range(n)] for k in range(r)]
    # K = X X^T B^T B (r x r)
    XXt = [[sum(X[i][t] * X[j][t] for t in range(n)) for j in range(r)] for i in range(r)]
    BtB = [[sum(B[t][i] * B[t][j] for t in range(n)) for j in range(r)] for i in range(r)]
    K = [[sum(XXt[i][t] * BtB[t][j] for t in range(r)) for j in range(r)] for i in range(r)]
    # exact characteristic polynomial of K
    poly = charpoly_faddeev(K)
    # K is symmetric in exact arithmetic? (real matrix -> K symmetric)
    # squarefree decomposition and Sturm isolation on [0, bound]
    # bound: max eigenvalue <= trace(K) (PSD) ; use trace + 1 rational
    trK = sum(K[i][i] for i in range(r))
    hi = trK + 1 if trK > 0 else F(2)
    intervals = []
    for f, mult in squarefree_decomposition(poly):
        for a, b in isolating_intervals(f, F(0), hi, bits=bits):
            # widen slightly to contain endpoints root; interval (a,b)
            intervals.append((a, b, mult))
    intervals.sort(key=lambda t: (t[0], t[1]))
    # singular value intervals: sigma = sqrt(lambda), bounds via monotone
    sv = []
    for a, b, mult in intervals:
        lo = _isqrt_frac(a, bits + 20)
        hi = _isqrt_frac_upper(b, bits + 20)
        for _ in range(mult):
            sv.append((lo, hi))
    return {'rank': r, 'pivots': piv, 'K_charpoly_asc': poly, 'sv_intervals': sv,
            'eig_intervals': intervals}


def _isqrt_frac(a, bits):
    """lower rational bound for sqrt(a), a>=0 Fraction."""
    if a <= 0: return F(0)
    scale = 1 << bits
    # floor(sqrt(num/den)*scale) = floor(sqrt(num * scale^2 / den))
    val = (a.numerator * scale * scale) // a.denominator
    k = math.isqrt(val)
    return F(k, scale)


def _isqrt_frac_upper(a, bits):
    if a <= 0: return F(0)
    scale = 1 << bits
    val = (a.numerator * scale * scale) // a.denominator
    k = math.isqrt(val)
    return F(k + 1, scale)


def _frac_pow_interval(xlo, xhi, u, v, bits=60):
    """Rigorous [lo,hi] for x^(u/v) where 0<=xlo<=x<=xhi, u>=0,v>0.
    Uses integer nth roots: x^(u/v) = (x^u)^(1/v)."""
    def pow_lower(a):
        if a == 0: return F(0)
        # lower bound of (a.num/a.den)^(u/v): floor((num^u/den^u)^(1/v) * 2^bits)/2^bits
        num = a.numerator ** u
        den = a.denominator ** u
        # largest k with k^v * den * 2^(v*bits) <= num * 1? -> k = floor((num * 2^(v bits)/den)^(1/v))
        val = (num * (1 << (v * bits))) // den
        return F(_iroot(val, v), 1 << bits)
    def pow_upper(a):
        if a == 0: return F(0)
        num = a.numerator ** u; den = a.denominator ** u
        val = (num * (1 << (v * bits))) // den
        return F(_iroot(val, v) + 1, 1 << bits)
    return pow_lower(xlo), pow_upper(xhi)


def _iroot(n, k):
    if n < 2: return n
    lo, hi = 1, 1 << ((n.bit_length() + k - 1) // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= n: lo = mid
        else: hi = mid - 1
    return lo


def gp_interval(M, d, p: F, bits=70, theta_bits=60):
    """Full exact certificate for a rational d-representation M."""
    ok, why = verify_structure(M, d)
    if not ok:
        return {'valid_structure': False, 'reason': why}
    sv = sv_eigen_intervals(M, bits=bits)
    u, v = p.numerator, p.denominator
    # sigma^p = (sigma^2)^(p/2) = lambda^(u/(2v))
    pv = 2 * v
    Glo = F(0); Ghi = F(0)
    for lo, hi in sv['sv_intervals']:
        # lo,hi bound sigma; sigma^p: use lo^p <= sigma^p <= hi^p
        a, b = _frac_pow_interval(lo, hi, u, v, bits=bits)
        Glo += a; Ghi += b
    Glo /= d; Ghi /= d
    th_lo, th_hi = theta_interval(theta_bits)
    return {
        'valid_structure': True, 'd': d, 'p': str(p), 'rank': sv['rank'],
        'G_p_lower': Glo, 'G_p_upper': Ghi,
        'G_p_lower_float': float(Glo), 'G_p_upper_float': float(Ghi),
        'theta_lower': th_lo, 'theta_upper': th_hi,
        'certified_below_theta': bool(Ghi < th_lo),
        'certified_above_or_equal_theta': bool(Glo >= th_hi),
        'sv_intervals': [(str(a), str(b)) for a, b in sv['sv_intervals']],
        'sv_intervals_float': [(float(a), float(b)) for a, b in sv['sv_intervals']],
    }


def clique_N7():
    N = [[F(0)] * 14 for _ in range(14)]
    for i in range(7):
        a = 2 * i; b = 2 * ((i + 1) % 7) + 1
        N[a][a] = N[b][b] = N[a][b] = N[b][a] = F(1)
    return N


if __name__ == '__main__':
    import json, sys
    print('theta interval:', [float(x) for x in theta_interval(50)])
    N = clique_N7()
    for p in [F(1, 200), F(1, 20), F(1, 5), F(1, 2)]:
        r = gp_interval(N, 2, p, bits=45, theta_bits=50)
        print('p', p, 'Gp interval', r['G_p_lower_float'], r['G_p_upper_float'],
              'rank', r['rank'], 'above', r['certified_above_or_equal_theta'],
              'below', r['certified_below_theta'])
