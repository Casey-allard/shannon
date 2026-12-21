#!/usr/bin/env python3
"""Rigorous rational interval certification of the proposed two-replica inequality
    TRMI(beta):  Delta_n(s) >= beta * I_q(X;Y)/n      (equivalently n*Delta >= beta I_q)

1. n=1: on the explicit exact branch A (the exact global-minimiser branch on (u1, s_A]) we
   certify  G(s) = Delta_1(s) - beta I_q(s) > 0  on [r0, 3/5] by adaptive rational interval
   arithmetic, where r0 = 554958/1000000 < u1 and 3/5 < s_A = (sqrt5-1)/2.
   Logs are bounded rigorously by the atanh series with explicit geometric remainder.
2. Exact rational check at n=2 (rational s on the exact KKT support) and at n=3, s=3/5 (p*).
3. Exact obstructions at s=1 (uniform maximum-independent-set minimisers) for n=1,2,3.
"""
import sys, os, math, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import sys as _sys
_sys.set_int_max_str_digits(200000)
from entropy_lib import (U1, THETA, OUT, REPO, pstar_exact, states, W1_float,
                         CODE10_2D, code33_3d, index_of)

# ---------------- rigorous log bounds ----------------
_LN_CACHE = {}

def atanh_series_bounds(z, N=32):
    """bounds for sum_{k>=0} z^(2k+1)/(2k+1), |z|<=1/3."""
    z2 = z * z
    zp = z
    s = F(0)
    for k in range(N):
        s += zp / (2 * k + 1)
        zp *= z2
    mag = abs(z) ** (2 * N + 1) / ((2 * N + 1) * (1 - z2))
    if z >= 0:
        return s, s + mag
    else:
        return s - mag, s

def ln2_bounds(N=32):
    lo, hi = atanh_series_bounds(F(1, 3), N)
    return 2 * lo, 2 * hi

def ln_bounds_frac(r, N=32):
    """Rigorous rational lower/upper bounds for ln(r), r>0 rational."""
    r = F(r)
    assert r > 0
    key = (r, N)
    if key in _LN_CACHE:
        return _LN_CACHE[key]
    u = r; m = 0
    while u > 1:
        u /= 2; m -= 1
    while u < F(1, 2):
        u *= 2; m += 1
    z = (u - 1) / (u + 1)
    alo, ahi = atanh_series_bounds(z, N)
    lulo, luhi = 2 * alo, 2 * ahi              # ln u
    l2lo, l2hi = ln2_bounds(N)                 # ln 2
    if m >= 0:
        lo = lulo - m * l2hi
        hi = luhi - m * l2lo
    else:
        lo = lulo + (-m) * l2lo
        hi = luhi + (-m) * l2hi
    _LN_CACHE[key] = (lo, hi)
    return lo, hi

# ---------------- interval arithmetic on Fractions ----------------
def I(x): x = F(x); return (x, x)
def iadd(a, b): return (a[0] + b[0], a[1] + b[1])
def isub(a, b): return (a[0] - b[1], a[1] - b[0])
def ineg(a): return (-a[1], -a[0])
def imul(a, b):
    ps = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return (min(ps), max(ps))
def idiv(a, b):
    assert b[0] > 0
    return imul(a, (1 / b[1], 1 / b[0]))
def isqr(a): return imul(a, a)
def iln(a):
    assert a[0] > 0
    lo, _ = ln_bounds_frac(a[0])
    _, hi = ln_bounds_frac(a[1])
    return (lo, hi)

# ---------------- n=1 Branch A interval expression ----------------
def branchA_G_interval(a, b, beta):
    """Interval enclosure of G(s)=Delta_1(s)-beta*I_q(s) on s in [a,b] (Branch A)."""
    S = (F(a), F(b))
    one = I(1)
    s2 = isqr(S)
    den = isub(isub(I(5), S), s2)                     # 5-s-s^2
    numc = iadd(one, isub(S, s2))                     # 1+s-s^2
    c = idiv(numc, den)
    Awt = idiv(one, den)                              # a=1/den
    Bwt = idiv(isub(one, S), den)                     # b=(1-s)/den
    # Lambda = 2 s (1-s)(3-s)/(den*numc)
    Lam = idiv(imul(imul(I(2), S), imul(isub(one, S), isub(I(3), S))), imul(den, numc))
    lnA = iln(Awt); lnB = iln(Bwt); lnC = iln(c); lnS = iln(S)
    Delta = iadd(iadd(imul(I(-2), imul(Awt, lnA)), imul(I(-2), imul(Bwt, lnB))),
                 imul(isub(one, c), lnC))
    Iq = isub(imul(Lam, lnS), lnC)
    return isub(Delta, imul(I(beta), Iq)), Delta, Iq

def certify_n1(beta, a=F(277479, 500000), b=F(3, 5), initial_cells=100, max_split=30):
    """Uniform initial partition + adaptive bisection; returns certified cells and min lower bound."""
    stack = []
    for k in range(initial_cells):
        l = a + (b - a) * k / initial_cells
        r = a + (b - a) * (k + 1) / initial_cells
        stack.append((l, r))
    certified = []; uncertified = []; splits = 0; min_lo = None
    while stack:
        l, r = stack.pop()
        G, D, Q = branchA_G_interval(l, r, beta)
        if G[0] > 0:
            certified.append((l, r, G[0]))
            min_lo = G[0] if min_lo is None else min(min_lo, G[0])
        elif splits < max_split and r - l > F(1, 10 ** 12):
            m = (l + r) / 2
            stack.append((l, m)); stack.append((m, r)); splits += 1
        else:
            uncertified.append((l, r, G[0], G[1]))
    return dict(beta=str(beta), a=str(a), b=str(b),
                n_initial_cells=initial_cells, n_adaptive_splits=splits,
                n_certified_cells=len(certified), n_uncertified_cells=len(uncertified),
                certified=bool(len(uncertified) == 0 and len(certified) > 0),
                min_lower_bound_float=(float(min_lo) if min_lo is not None else None),
                uncertified=[(str(l), str(r), float(gl), float(gh)) for l, r, gl, gh in uncertified])

# ---------------- exact rational expression evaluations ----------------
def log_linear_sign(coeffs, beta_note=''):
    """Given list (coeff Fraction, rational r>0), return bounds of sum coeff*ln(r)."""
    lo = F(0); hi = F(0)
    for c, r in coeffs:
        if c == 0: continue
        l, u = ln_bounds_frac(F(r))
        if c > 0:
            lo += c * l; hi += c * u
        else:
            lo += c * u; hi += c * l
    return lo, hi

def exact_GM_check_from_p(n, sfrac, p_ex, m_ex, beta):
    """Compute G = H(p)+ln m - beta*Iq, with Iq = E ln s - ln m exactly in rational coefficients of logs.
    p_ex: dict idx->Fraction. m_ex Fraction. Returns lower/upper bounds for G."""
    s = F(sfrac)
    # E = E_q[a] = sum_{x,y} p_x p_y s^a a / m
    E_num = F(0)
    p_items = list(p_ex.items())
    # precompute digits
    S = states(n)
    for i, pi in p_items:
        xi = S[i]
        for j, pj in p_items:
            if j < i: continue
            xj = S[j]
            a = 0; ok = True
            for u, v in zip(xi, xj):
                d = (u - v) % 7
                if d in (1, 6): a += 1
                elif d != 0: ok = False; break
            if not ok: continue
            term = pi * pj * (s ** a) * a
            E_num += term * (1 if i == j else 2)
    E = E_num / m_ex
    # H = -sum p ln p
    coeffs = []
    for i, pi in p_ex.items():
        coeffs.append((-pi, pi))
    # H + ln m
    coeffs.append((F(1), m_ex))
    # -beta*Iq = -beta*(E ln s - ln m) = -beta E ln s + beta ln m
    coeffs.append((-beta * E, s))
    coeffs.append((beta, m_ex))
    lo, hi = log_linear_sign(coeffs)
    holds = bool(lo > 0)
    fails = bool(hi < 0)
    return dict(n=n, s=str(s), beta=str(beta), E_float=float(E), E_num_digits=len(str(abs(E.numerator))),
                E_den_digits=len(str(E.denominator)),
                G_lower_float=float(lo), G_upper_float=float(hi),
                G_positive_certified=holds, G_negative_certified=fails, holds=holds)

def main():
    out = {}
    # sanity: log bounds checked against 80-digit Decimal.ln
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 80
        for r in [F(1), F(2), F(1, 10), F(314159, 100000)]:
            lo, hi = ln_bounds_frac(r)
            val = (Decimal(r.numerator) / Decimal(r.denominator)).ln()
            lof = Decimal(lo.numerator) / Decimal(lo.denominator)
            hif = Decimal(hi.numerator) / Decimal(hi.denominator)
            assert lof <= val <= hif
    # certified lower endpoint r0 < u1
    r0 = F(277479, 500000)
    out['r0'] = str(r0); out['r0_float'] = float(r0); out['u1_float'] = U1
    out['r0_lt_u1'] = bool(float(r0) < U1)
    out['s_A'] = (math.sqrt(5) - 1) / 2
    out['three_fifths_lt_s_A'] = bool(0.6 < (math.sqrt(5) - 1) / 2)
    out['interval_certificates'] = []
    for beta in [F(1, 8), F(1, 7)]:
        cert = certify_n1(beta, a=r0, b=F(3, 5), initial_cells=100)
        out['interval_certificates'].append(cert)
        print('n=1 interval cert beta=', beta, 'certified=', cert['certified'], 'cells=', cert['n_certified_cells'],
              'min lower bound=', cert['min_lower_bound_float'], flush=True)
    # Exact rational point checks at rational s
    out['exact_point_checks'] = []
    J2 = json.loads((OUT / 'n2_minimizers.json').read_text())
    beta = F(1, 8)
    for o in J2:
        if 'exact' not in o: continue
        sf = F(o['s_exact'])
        if sf == 1:
            # uniform on 10-code is exact; E=0; handled in obstructions too
            continue
        p_ex = {int(k): F(v[0], v[1]) for k, v in o['exact']['weights_num_den'].items()}
        m_ex = F(o['exact']['m_num'], o['exact']['m_den'])
        chk = exact_GM_check_from_p(2, sf, p_ex, m_ex, beta)
        chk['kind'] = 'n=2 rational KKT minimizer on selected support'
        out['exact_point_checks'].append(chk)
        print('n=2 exact s=', sf, 'G in [', chk['G_lower_float'], ',', chk['G_upper_float'], '] holds=', chk['holds'], flush=True)
    # n=3 p* at s=3/5
    pstar, S87, N87, D = pstar_exact()
    chk = exact_GM_check_from_p(3, F(3, 5), pstar, F(2218112, 77998197), beta)
    chk['kind'] = 'n=3 exact p* at s=3/5'
    out['exact_point_checks'].append(chk)
    print('n=3 exact p* G in [', chk['G_lower_float'], ',', chk['G_upper_float'], '] holds=', chk['holds'], flush=True)
    # exact obstructions at s=1
    out['s1_obstructions'] = []
    for n, alpha in [(1, 3), (2, 10), (3, 33)]:
        # Delta_n(1)=0, Iq=ln(alpha_n) at uniform law on a max independent set
        # G = 0 - beta*ln(alpha) < 0; certified with our rational log upper bound
        lo, hi = ln_bounds_frac(F(alpha))
        G_hi = -beta * lo   # upper bound of -beta*ln(alpha) (using lower bound of ln alpha)
        G_lo = -beta * hi
        rec = dict(n=n, alpha_n=alpha, Delta=0.0, Iq='ln(%d)' % alpha, Iq_float=math.log(alpha),
                   G_lower_float=float(G_lo), G_upper_float=float(G_hi),
                   G_negative_certified=bool(G_hi < 0), holds=False, beta=str(beta),
                   reason='Delta_n(1)=0 attained by the uniform law on a maximum independent set; I_q=ln(alpha_n)>0')
        out['s1_obstructions'].append(rec)
    # Also exact failure at n=1, s=5/8 (branch B exact rational) for the record:
    # Branch B at s=5/8: p=(4/21,4/21,0,13/42,0,13/42,0), m=13/42.
    pB = {0: F(4, 21), 1: F(4, 21), 3: F(13, 42), 5: F(13, 42)}
    chk_fail = exact_GM_check_from_p(1, F(5, 8), pB, F(13, 42), beta)
    chk_fail['kind'] = 'n=1 branch-B KKT minimizer at s=5/8 (outside the SP window; TRMI(1/8) still holds here)'
    out['n1_branchB_s5_8_check'] = chk_fail
    print('n=1 branch B s=5/8 exact bounds=', chk_fail['G_lower_float'], chk_fail['G_upper_float'], 'holds=', chk_fail['holds'])
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'exact_ineq.json').write_text(json.dumps(out, indent=1) + '\n')
    print('wrote', OUT / 'exact_ineq.json')

if __name__ == '__main__':
    main()
