"""w3 rigorous toolkit: exact/certified spectral-point bounds and P3-fitting tensors.

Conventions: tensors are assumed given over Q (integer/rational arrays). All exact
rank, purity and log-interval computations use Fraction arithmetic only; floats are
used exclusively to *search* for rational local GL transforms (which are then
rounded to Fractions and certified). No solver residual is ever used as a proof.
"""
from __future__ import annotations
import sys, math, json, itertools
from fractions import Fraction

sys.dont_write_bytecode = True
import numpy as np

P = 7

# --------------------------------------------------------------------------- #
# graphs, patterns, tensors
# --------------------------------------------------------------------------- #
def closed_adj_C7():
    A = np.zeros((P, P), dtype=bool)
    for i in range(P):
        A[i, i] = True
        A[i, (i + 1) % P] = True
        A[i, (i - 1) % P] = True
    return A


def p3_mask():
    """P3-star support (edges {0,1},{0,2}): T[u,a,b]!=0 allowed iff a,b in N[u] closed."""
    A = closed_adj_C7()
    m = np.zeros((P, P, P), dtype=bool)
    for u in range(P):
        for a in range(P):
            if not A[u, a]:
                continue
            for b in range(P):
                if A[u, b]:
                    m[u, a, b] = True
    return m


def clique_mask():
    """K3 clique support: all three pairs closed-adjacent."""
    A = closed_adj_C7()
    m = np.zeros((P, P, P), dtype=bool)
    for u in range(P):
        for a in range(P):
            for b in range(P):
                m[u, a, b] = bool(A[u, a] and A[u, b] and A[a, b])
    return m


def tensor_from_values(mask, values, diag=Fraction(1)):
    """Build exact Fraction 3-tensor from a dict {(u,a,b): value}; diag nonzeros default `diag`."""
    T = [[[Fraction(0) for _ in range(P)] for _ in range(P)] for _ in range(P)]
    for u in range(P):
        T[u][u][u] = Fraction(diag)
    for (u, a, b), v in values.items():
        if mask[u, a, b]:
            T[u][a][b] = Fraction(v)
    return T


def all_ones_p3():
    m = p3_mask()
    return [[[Fraction(int(m[u][a][b])) for b in range(P)] for a in range(P)] for u in range(P)]


def all_ones_clique():
    m = clique_mask()
    return [[[Fraction(int(m[u][a][b])) for b in range(P)] for a in range(P)] for u in range(P)]


def cover_clique():
    blocks = [(0, 1), (2, 3), (4, 5), (6,)]
    T = [[[Fraction(0) for _ in range(P)] for _ in range(P)] for _ in range(P)]
    for blk in blocks:
        for u in blk:
            for a in blk:
                for b in blk:
                    T[u][a][b] = Fraction(1)
    return T


def T_to_numpy(T):
    return np.array([[[float(T[u][a][b]) for b in range(P)] for a in range(P)] for u in range(P)])


def T_from_numpy(T, denom=1):
    """Convert float array to exact Fractions with denominator denom (round)."""
    out = [[[Fraction(0) for _ in range(P)] for _ in range(P)] for _ in range(P)]
    for u in range(P):
        for a in range(P):
            for b in range(P):
                out[u][a][b] = Fraction(int(round(float(T[u, a, b]) * denom)), denom)
    return out


# --------------------------------------------------------------------------- #
# exact linear algebra
# --------------------------------------------------------------------------- #
def frac_rank(rows, ncols=None):
    """Exact rank over Q of a list of lists of Fractions/ints."""
    M = [[Fraction(x) for x in r] for r in rows]
    if not M:
        return 0
    n = len(M)
    m = len(M[0]) if ncols is None else ncols
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, 1) / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(m)]
        r += 1
        if r == n:
            break
    return r


def flattening_ranks(T, exact=True):
    """Exact ranks of the three mode flattenings (each mode vs the other two)."""
    ranks = []
    for mode in range(3):
        rows = []
        if mode == 0:
            for u in range(P):
                rows.append([T[u][a][b] for a in range(P) for b in range(P)])
        elif mode == 1:
            for a in range(P):
                rows.append([T[u][a][b] for u in range(P) for b in range(P)])
        else:
            for b in range(P):
                rows.append([T[u][a][b] for u in range(P) for a in range(P)])
        ranks.append(frac_rank(rows))
    return ranks


def all_cut_flattening_ranks(T):
    """Ranks across the 6 nontrivial cuts of 3 modes (mode vs other two, and pairs vs one)."""
    r = flattening_ranks(T)
    # flattenings across {0,1}|{2} is transpose of r[2], {0,2}|{1} same r[1], {1,2}|{0} same r[0]
    return r


# --------------------------------------------------------------------------- #
# certified log / entropy intervals (Fraction)
# --------------------------------------------------------------------------- #
def _ln2_bounds_fraction(terms=28):
    # ln 2 = 2 sum_{k>=0} z^{2k+1}/(2k+1), z=1/3; R_{N} <= 2 z^{2N+1}/((2N+1)(1-z^2))
    z = Fraction(1, 3)
    s = Fraction(0)
    zpow = z
    for k in range(terms):
        s += zpow / (2 * k + 1)
        zpow *= z * z
    lo = 2 * s
    # exact upper bound tail
    zN = z ** (2 * terms + 1)
    hi = lo + 2 * zN / ((2 * terms + 1) * (1 - z * z))
    return lo, hi


_LN2_CACHE = {}


def ln_bounds(x, terms=24):
    """Rigorous rational (lo, hi) with lo <= ln(x) <= hi for Fraction x>0."""
    x = Fraction(x)
    if x <= 0:
        raise ValueError("ln of nonpositive")
    if x == 1:
        return Fraction(0), Fraction(0)
    if terms not in _LN2_CACHE:
        _LN2_CACHE[terms] = _ln2_bounds_fraction(terms)
    ln2lo, ln2hi = _LN2_CACHE[terms]
    if x > 1 and x < 2 or x == 2:
        pass
    # x = 2^k * m, 1 <= m < 2 ; find integer k
    n, d = x.numerator, x.denominator
    k = n.bit_length() - d.bit_length()
    # ensure 1 <= x/2^k < 2
    m = x / Fraction(2) ** k
    while m >= 2:
        m /= 2
        k += 1
    while m < 1:
        m *= 2
        k -= 1
    # ln m = 2 atanh(z), z=(m-1)/(m+1) in [0,1/3)
    z = (m - 1) / (m + 1)
    s = Fraction(0)
    zpow = z
    for j in range(terms):
        s += zpow / (2 * j + 1)
        zpow *= z * z
    lo = 2 * s
    # z^{2N+1}/(2N+1) * 2/(1-z^2) >= tail in absolute value (positive)
    zN = z ** (2 * terms + 1)
    hi = lo + 2 * zN / ((2 * terms + 1) * (1 - z * z))
    # ln x = k ln2 + ln m
    if k >= 0:
        return k * ln2lo + lo, k * ln2hi + hi
    else:
        return k * ln2hi + lo, k * ln2lo + hi


def log2_bounds(x, terms=24):
    """Rigorous rational bounds (lo, hi) for log_2(x)."""
    llo, lhi = ln_bounds(x, terms=terms)
    l2lo, l2hi = _LN2_CACHE.setdefault(terms, _ln2_bounds_fraction(terms))
    # divide intervals: lo / l2hi and hi / l2lo
    return llo / l2hi, lhi / l2lo


def exp_upper_of_linear_form(theta, logvals_lo, base=2):
    """Certified upper/lower bounds for prod_i b_i^{theta_i} given rational theta sum=1
    and rational log_b bounds per factor. Returns (lo,hi) Fractions."""
    # value = exp( sum_i theta_i * ln(b_i) ) using natural log and rational exp bounds?
    # We instead certify via rational powers when possible: value = exp(L) with L rational interval.
    pass


def power_product_bounds(bases, thetas):
    """Certified (lo,hi) Fractions for prod_i bases[i]^{thetas[i]}.

    bases: positive integers/Fractions; thetas: Fractions summing to 1.
    Method: clear denominators q = lcm denom(thetas), p_i = theta_i*q.
    X = prod_i bases[i]^{p_i} is rational; value = X^{1/q}.
    Returns integer/Fraction lo<=value<=hi by exact integer root comparisons.
    """
    from math import gcd
    q = 1
    for th in thetas:
        q = q * th.denominator // gcd(q, th.denominator)
    exps = [int(th * q) for th in thetas]
    X = Fraction(1)
    for b, e in zip(bases, exps):
        X *= Fraction(b) ** e
    # value = X^{1/q}; X Fraction; compute floor(qth root of numerator/denominator)
    def iroot_floor(n, q):
        if n <= 1:
            return n
        # binary search
        lo, hi = 1, 1 << ((n.bit_length() + q - 1) // q + 1)
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if mid ** q <= n:
                lo = mid
            else:
                hi = mid - 1
        return lo
    num, den = X.numerator, X.denominator
    if q == 1:
        return Fraction(num, den), Fraction(num, den), X, q
    # high precision rational interval: floor((num/den)^{1/q} * 10^30)
    K = 30
    scale = 10 ** K
    target = (num * (scale ** q)) // den
    f = iroot_floor(target, q)
    # ensure exactness: f^q <= target < (f+1)^q
    while f ** q > target:
        f -= 1
    while (f + 1) ** q <= target:
        f += 1
    lo = Fraction(f, scale)
    hi = Fraction(f + 1, scale)
    return lo, hi, X, q


# --------------------------------------------------------------------------- #
# local GL transforms, reduced density matrices, purity entropy lower bounds
# --------------------------------------------------------------------------- #
def apply_local_GL(T, gs):
    """S = (g1 (x) g2 (x) g3) T, all exact Fractions. gs[j] is 7x7 list of Fractions."""
    g1, g2, g3 = gs
    # S[i,j,k] = sum g1[i,u] g2[j,a] g3[k,b] T[u,a,b]
    # do mode multiplication sequentially
    # mode 0: U[i,a,b] = sum_u g1[i][u] T[u][a][b]
    U = [[[sum((g1[i][u] * T[u][a][b] for u in range(P)), Fraction(0)) for b in range(P)] for a in range(P)] for i in range(P)]
    # mode 1: V[i,j,b] = sum_a g2[j][a] U[i][a][b]
    V = [[[sum((g2[j][a] * U[i][a][b] for a in range(P)), Fraction(0)) for b in range(P)] for j in range(P)] for i in range(P)]
    # mode 2: S[i,j,k] = sum_b g3[k][b] V[i][j][b]
    S = [[[sum((g3[k][b] * V[i][j][b] for b in range(P)), Fraction(0)) for k in range(P)] for j in range(P)] for i in range(P)]
    return S


def purity_bounds_S(S):
    """Exact purity Tr(rho_i^2) for each mode i of exact tensor S.
    rho_i = M M^T / Tr(MM^T). Returns list of Fraction purities (and exact trace)."""
    out = []
    for mode in range(3):
        # rows of M: index mode coordinate
        M = []
        for t in range(P):
            if mode == 0:
                M.append([S[t][a][b] for a in range(P) for b in range(P)])
            elif mode == 1:
                M.append([S[u][t][b] for u in range(P) for b in range(P)])
            else:
                M.append([S[u][a][t] for u in range(P) for a in range(P)])
        rows, cols = P, P * P
        # Gram G = M M^T
        G = [[sum((M[i][c] * M[j][c] for c in range(cols)), Fraction(0)) for j in range(rows)] for i in range(rows)]
        tr = sum((G[i][i] for i in range(rows)), Fraction(0))
        if tr == 0:
            out.append((Fraction(0), Fraction(0)))
            continue
        # purity = Tr(G^2)/tr^2
        trG2 = sum((G[i][j] * G[j][i] for i in range(rows) for j in range(rows)), Fraction(0))
        out.append((trG2 / (tr * tr), tr))
    return out


def certified_F_lower_from_purities(theta, purities):
    """Certified lower bound (lo,hi) for F_theta = 2^{sum theta_i h(rho_i)} using
    h(rho) >= h_2(rho) = -log_2 Tr(rho^2). Returns Fractions (lo,hi) on the VALUE."""
    # sum_i theta_i log_2(1/purity_i) = -sum theta_i log2(purity_i)
    lo_sum = Fraction(0)
    hi_sum = Fraction(0)
    for th, pur in zip(theta, purities):
        if pur == 0:
            continue
        llo, lhi = log2_bounds(pur, terms=24)
        # -theta * log2(pur): interval [-theta*lhi, -theta*llo]
        lo_sum += -th * lhi
        hi_sum += -th * llo
    # value in [2^{lo_sum}, 2^{hi_sum}]
    def pow2_frac_bounds(e):
        # e Fraction; 2^e in (2^{floor e}, 2^{ceil e}) with integer root refinement
        # use rational approximation: find n with n <= e <= n+1 etc. For simplicity
        # return interval via decimal rational: 2^e = exp(e ln2); use floor/ceil integers
        from math import floor, ceil
        fl = e.numerator // e.denominator  # floor
        fr = e - fl
        # 2^e = 2^fl * 2^fr, fr in [0,1); bound 2^fr by rational root/power approx
        # use monotonic: q=2^K grid
        K = 60
        m = int(fr * (1 << K))
        # fr in [m/2^K, (m+1)/2^K]; 2^{m/2^K} = (2^m)^{1/2^K}
        def root_pow2(num):
            # returns lower approx rational of 2^{num/2^K} to ~1e-18
            # compute integer floor of (2^num * 10^{2*prec})... simpler float-free use Fraction powers:
            # We use 2^{m/2^K} = exp(...); instead bound via integer nth root of 2^m with n=2^K (too huge)
            return None
        return fl, fr
    # Simpler certified evaluation: use exact rational bounds via exp with atanh series.
    def exp_bounds(r):
        # r Fraction; exp(r) bounds via series with remainder (r>0 or r<0)
        if r == 0:
            return Fraction(1), Fraction(1)
        if r < 0:
            lo, hi = exp_bounds(-r)
            return Fraction(1) / hi, Fraction(1) / lo
        # r>0; sum_{n=0}^{N} r^n/n!; remainder <= r^{N+1}/(N+1)! * e^r <= ... bound e^r <= 1/(1-r/(N+2)) for small r
        N = 48
        s = Fraction(0)
        term = Fraction(1)
        for n in range(N + 1):
            s += term
            term *= r / (n + 1)
        # next term is r^{N+1}/(N+1)! = term; remainder <= term * (1 + r/(N+2)+...) <= term * 1/(1-r/(N+2)) if r<N+2
        if r >= N + 2:
            # r is tiny in our use (log2*sum ~ <= few), safe
            raise ValueError("exp argument too large")
        rem = term / (1 - r / (N + 2))
        return s, s + rem
    ln2lo, ln2hi = _LN2_CACHE.setdefault(24, _ln2_bounds_fraction(24))
    # e in [lo_sum, hi_sum] (natural? no: lo_sum in log2 units!) multiply by ln2
    elo, ehi = lo_sum * ln2lo, hi_sum * ln2hi
    if lo_sum >= 0:
        a, b = exp_bounds(elo)
        c, d = exp_bounds(ehi)
        return a, d
    else:
        a, b = exp_bounds(elo)
        c, d = exp_bounds(ehi)
        return a, d


def certified_F_upper_from_flattening(theta, ranks):
    return power_product_bounds(ranks, theta)[:2]


def rationalize_matrix(M, denom=1000):
    return [[Fraction(int(round(float(M[i, j]) * denom)), denom) for j in range(M.shape[1])] for i in range(M.shape[0])]


def optimize_F_numeric(T_float, n_restarts=6, seed=0, maxiter=250):
    """Numerical local GL entropy maximization: returns best real exp(avg entropy) and matrices."""
    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    T = np.asarray(T_float, dtype=float)
    n = T.shape[0]

    def entropy_val(gs):
        S = T
        for ax in range(3):
            S = np.moveaxis(np.tensordot(gs[ax], S, axes=([1], [ax])), 0, ax)
        nrm = np.linalg.norm(S)
        if nrm < 1e-300:
            return 0.0, S
        S = S / nrm
        tot = 0.0
        for ax in range(3):
            M = np.moveaxis(S, ax, 0).reshape(n, -1)
            rho = M @ M.T
            ev = np.linalg.eigvalsh(rho)
            ev = np.maximum(ev, 0)
            ev = ev / ev.sum()
            pos = ev[ev > 1e-300]
            tot += float(-np.sum(pos * np.log(pos)))
        return tot / 3.0, S

    def unpack(x):
        return [x[k * n * n:(k + 1) * n * n].reshape(n, n) for k in range(3)]

    def f(x):
        v, _ = entropy_val(unpack(x))
        return -v

    best = -1.0
    bestx = None
    for r in range(n_restarts):
        if r == 0:
            g0 = [np.eye(n) + rng.normal(scale=0.3, size=(n, n)) for _ in range(3)]
        elif r == 1:
            Fm = np.fft.fft(np.eye(n)) / math.sqrt(n)
            g0 = [Fm.real + rng.normal(scale=0.1, size=(n, n)) for _ in range(3)]
        else:
            g0 = [rng.normal(scale=0.6, size=(n, n)) + np.eye(n) for _ in range(3)]
        x0 = np.concatenate([g.ravel() for g in g0])
        res = minimize(f, x0, method="BFGS", options={"maxiter": maxiter, "gtol": 1e-8})
        v = -f(res.x)
        if v > best:
            best = v
            bestx = res.x.copy()
    gs = unpack(bestx)
    return math.exp(best), gs


# --------------------------------------------------------------------------- #
# Strassen upper support functional rho^theta(supp(T)) (convex programme)
# --------------------------------------------------------------------------- #
def support_functional_rho(T, theta=None, shape=None):
    """Numerical max_{P on supp(T)} exp(sum theta_i H(P_i)) (CVXPY/CLARABEL).
    NOTE: This fixed-basis quantity is NOT restriction-monotone; recorded for comparisons."""
    import cvxpy as cp
    T = np.asarray(T)
    if T.dtype == object:
        T = T.astype(float)
    supp = np.abs(T) > 1e-12
    pts = np.argwhere(supp)
    m = len(pts)
    d = T.ndim
    if theta is None:
        theta = np.ones(d) / d
    if m == 0:
        return 0.0, 0
    Prob = cp.Variable(m, nonneg=True)
    cons = [cp.sum(Prob) == 1]
    obj = 0
    for ax in range(d):
        M = np.zeros((T.shape[ax], m))
        for idx, pt in enumerate(pts):
            M[pt[ax], idx] = 1
        obj += theta[ax] * cp.sum(cp.entr(M @ Prob))
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.CLARABEL)
    return math.exp(float(prob.value)), m


def support_lower_rational(T, dist_weights=None):
    """Rigorous lower bound on rho^theta from an explicit rational distribution on supp(T).
    If dist_weights is None use uniform on support. theta=(1/3,1/3,1/3).
    Returns Fraction lower bound for rho^{sym} (via rational log intervals)."""
    supp = [(u, a, b) for u in range(P) for a in range(P) for b in range(P) if T[u][a][b] != 0]
    if dist_weights is None:
        w = {p: Fraction(1, len(supp)) for p in supp}
    else:
        w = dist_weights
    # marginals
    ents = []
    for mode in range(3):
        marg = {}
        for p, val in w.items():
            key = p[mode]
            marg[key] = marg.get(key, Fraction(0)) + val
        # entropy = -sum p log2 p ; lower bound: use h >= h2? For lower bound on H(P)
        # Use exact log2 bounds on each positive marginal: H = sum -p log2 p.
        lo = Fraction(0)
        for pval in marg.values():
            if pval > 0:
                llo, lhi = log2_bounds(pval)
                lo += -pval * lhi  # since -p log p with log in [llo,lhi] -> lower = -p*lhi
        ents.append(lo)
    # average log2 rho = (1/3) sum ents; rho >= 2^{(1/3)sum ents}
    # certify with rational exponent: use exp_bounds via exp of (sum/3)*ln2
    L = sum(ents, Fraction(0)) / 3
    # 2^L via exp; reuse certified evaluator by treating as F lower with pseudo purities
    ln2lo, ln2hi = _LN2_CACHE.setdefault(24, _ln2_bounds_fraction(24))
    r = L * ln2lo

    def exp_bounds(r):
        if r == 0:
            return Fraction(1), Fraction(1)
        if r < 0:
            lo, hi = exp_bounds(-r)
            return Fraction(1) / hi, Fraction(1) / lo
        N = 48
        s = Fraction(0)
        term = Fraction(1)
        for n in range(N + 1):
            s += term
            term *= r / (n + 1)
        rem = term / (1 - r / (N + 2))
        return s, s + rem
    a, b = exp_bounds(r)
    return a, b


# --------------------------------------------------------------------------- #
# exact characteristic polynomial + Sturm isolation: certified von Neumann entropy
# --------------------------------------------------------------------------- #
def _poly_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def _poly_deriv(a):
    a = _poly_trim(a)
    if len(a) <= 1:
        return [Fraction(0)]
    return _poly_trim([a[i] * i for i in range(1, len(a))])


def _poly_divmod(a, b):
    """Polynomial division over Fraction; coefficients low->high."""
    a = [Fraction(x) for x in _poly_trim(a)]
    b = [Fraction(x) for x in _poly_trim(b)]
    if b == [Fraction(0)]:
        raise ZeroDivisionError
    db = len(b) - 1
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    r = a[:]
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        coeff = r[-1] / b[-1]
        shift = len(r) - len(b)
        q[shift] = coeff
        for i in range(len(b)):
            r[shift + i] -= coeff * b[i]
        r = _poly_trim(r)
    return _poly_trim(q), _poly_trim(r)


def _poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    return _poly_trim(res)


def _poly_sub(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(n):
        out[i] = (a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
    return _poly_trim(out)


def _poly_gcd(a, b):
    a = [Fraction(x) for x in _poly_trim(a)]
    b = [Fraction(x) for x in _poly_trim(b)]
    while not (len(b) == 1 and b[0] == 0):
        _, r = _poly_divmod(a, b)
        a, b = b, r
    if a[-1] != 0:
        a = [x / a[-1] for x in a]
    return _poly_trim(a)


def _poly_monic(a):
    a = _poly_trim([Fraction(x) for x in a])
    if a[-1] != 0:
        a = [x / a[-1] for x in a]
    return a


def sqfree_list(f):
    """Square-free decomposition over Q: returns [(factor_with_mult_i, i), ...].
    Uses g_k = gcd(s, f^{(k-1)}) for s = squarefree part of f."""
    f = _poly_monic(f)
    if len(f) <= 1:
        return []
    s = _poly_divmod(f, _poly_gcd(f, _poly_deriv(f)))[0]  # squarefree, contains all distinct roots
    s = _poly_monic(s)
    derivs = [f, _poly_deriv(f)]
    while len(derivs[-1]) - 1 > 0:
        derivs.append(_poly_deriv(derivs[-1]))
    out = []
    k = 1
    while k - 1 < len(derivs):
        gk = _poly_gcd(s, derivs[k - 1])
        if len(gk) - 1 == 0:
            break
        gnext = _poly_gcd(s, derivs[k]) if k < len(derivs) else [Fraction(1)]
        factor, rem = _poly_divmod(gk, gnext)
        assert len(rem) == 1 and rem[0] == 0
        if len(factor) - 1 > 0:
            out.append((_poly_monic(factor), k))
        k += 1
    return out


def charpoly_fraction_matrix(A):
    """Characteristic polynomial det(xI-A), coefficients low->high, exact Fractions."""
    n = len(A)
    # Faddeev-LeVerrier
    c = [Fraction(0)] * (n + 1)
    c[n] = Fraction(1)
    B = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        # AB
        AB = [[sum((A[i][t] * B[t][j] for t in range(n)), Fraction(0)) for j in range(n)] for i in range(n)]
        tr = sum((AB[i][i] for i in range(n)), Fraction(0))
        ck = -tr / k
        c[n - k] = ck
        if k < n:
            B = [[AB[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
    return c


def _sturm_seq(p):
    p = _poly_monic(p)
    seq = [p, _poly_deriv(p)]
    while len(seq[-1]) - 1 > 0:
        _, r = _poly_divmod(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0:
            break
        r = _poly_monic([-x for x in r])
        seq.append(r)
    return seq


def _poly_eval(p, x):
    s = Fraction(0)
    for coeff in reversed(p):
        s = s * x + coeff
    return s


def _sturm_count(seq, a, b):
    """Number of distinct real roots of squarefree p in (a,b], via Sturm variation."""
    def var_at(x):
        vals = []
        for p in seq:
            v = _poly_eval(p, x)
            if v != 0:
                vals.append(1 if v > 0 else -1)
        return sum(1 for i in range(len(vals) - 1) if vals[i] != vals[i + 1])
    return var_at(a) - var_at(b)


def _isolate_roots(p, lo, hi, tol=Fraction(1, 10**14), max_depth=400):
    """Isolate all real roots of monic squarefree p in [lo,hi] into disjoint rational intervals."""
    seq = _sturm_seq(p)
    def var_at(x):
        vals = []
        for q in seq:
            v = _poly_eval(q, x)
            if v != 0:
                vals.append(1 if v > 0 else -1)
        return sum(1 for i in range(len(vals) - 1) if vals[i] != vals[i + 1])
    def count(a, b):
        return var_at(a) - var_at(b)
    # move endpoints so they are not roots while keeping all roots
    a0, b0 = lo, hi
    steps = 1
    while _poly_eval(p, a0) == 0:
        a0 -= Fraction(steps, 10**10)
        steps += 1
    steps = 1
    while _poly_eval(p, b0) == 0:
        b0 += Fraction(steps, 10**10)
        steps += 1
    roots = []
    stack = [(a0, b0, count(a0, b0))]
    it = 0
    while stack:
        it += 1
        if it > 20000:
            raise RuntimeError("root isolation iteration limit")
        a, b, cnt = stack.pop()
        if cnt <= 0:
            continue
        if cnt == 1:
            while b - a > tol:
                m = (a + b) / 2
                vm = _poly_eval(p, m)
                if vm == 0:
                    # exact rational root at m; since interval already has only one root, shrink around m
                    a = m - tol / 4
                    b = m + tol / 4
                    break
                if _poly_eval(p, a) == 0:
                    a = a - tol / 4
                if count(a, m) >= 1:
                    b = m
                else:
                    a = m
            roots.append((a, b))
            continue
        m = (a + b) / 2
        guard = 0
        while _poly_eval(p, m) == 0:
            guard += 1
            m = a + (b - a) * Fraction(guard, guard + 1000) if guard < 500 else (a + m) / 2
            if m <= a or m >= b:
                raise RuntimeError("split failure")
        cl = count(a, m)
        cr = cnt - cl
        if cl > 0:
            stack.append((a, m, cl))
        if cr > 0:
            stack.append((m, b, cr))
    roots.sort()
    return roots


def certified_von_neumann_entropy_bounds(G, tol_exp=44):
    """Certified rational bounds (lo,hi) for H(rho) in nats, where rho = G/Tr(G)
    is an exact rational symmetric PSD matrix G (list of lists of Fractions).
    Uses exact charpoly, Yun squarefree factorization, Sturm root isolation, and
    rigorous rational log bounds."""
    n = len(G)
    tr = sum((Fraction(G[i][i]) for i in range(n)), Fraction(0))
    if tr == 0:
        return Fraction(0), Fraction(0)
    # normalize: rho = G/tr
    rho = [[Fraction(G[i][j]) / tr for j in range(n)] for i in range(n)]
    p = charpoly_fraction_matrix(rho)  # det(xI-rho), low->high
    # strip x^k factor (exact zero eigenvalues)
    k0 = 0
    while k0 < len(p) and p[k0] == 0:
        k0 += 1
    q = p[k0:]  # roots = positive eigenvalues (with multiplicities); q[nonzero]
    if len(q) <= 1:
        return Fraction(0), Fraction(0)
    # all roots of q in (0,1]; isolate via squarefree factors
    loH = Fraction(0)
    hiH = Fraction(0)
    tol = Fraction(1, 2 ** tol_exp)
    for factor, mult in sqfree_list(q):
        # all roots of factor positive; search [0, 2]
        roots = _isolate_roots(factor, Fraction(0), Fraction(2), tol=tol, max_depth=300)
        for a, b in roots:
            # entropy contribution -mult*x ln x on [a,b]; f concave: min on endpoints
            a = max(a, Fraction(0))
            b = min(b, Fraction(1))
            if a > b:
                a, b = b, a
            def f_min(x):
                if x <= 0:
                    return Fraction(0)
                llo, lhi = ln_bounds(x, terms=22)
                # x*ln x in [x*llo, x*lhi]; -x ln x in [-x*lhi, -x*llo]
                return -x * lhi
            def f_max(x):
                if x <= 0:
                    return Fraction(0)
                llo, lhi = ln_bounds(x, terms=22)
                return -x * llo
            # min of concave f on [a,b] at endpoints
            flo = min(f_min(a), f_min(b))
            # max: at stationary x=1/e if inside; use simple bound max(f_max(a),f_max(b),1/e)
            # 1/e approx 0.367879... ; rigorous-ish bound: max of -x ln x <= 1/e; use rational upper 1
            # Better: bound by max(f_max(a),f_max(b), 1/e) but 1/e irrational; use upper bound 0.368:
            # f(x)=-x ln x increases on (0,1/e), decreases on (1/e,1); max at 1/e in [0.367,0.368]
            if b < Fraction(367, 1000) or a > Fraction(368, 1000):
                fhi = max(f_max(a), f_max(b))
            else:
                fhi = Fraction(368, 1000)
            loH += mult * flo
            hiH += mult * fhi
    return loH, hiH


def certified_F_bounds_full(T, theta, local_GL=None):
    """Certified interval [lo,hi] (Fractions) for F_theta(T) on the *value* scale:
    upper from exact flattening ranks; lower from exact von Neumann entropies of
    either T itself (local_GL=None) or (g1,g2,g3)T with exact rational gs.
    Returns dict with all pieces."""
    ranks = flattening_ranks(T)
    up = power_product_bounds(ranks, theta)[:2]
    S = T if local_GL is None else apply_local_GL(T, local_GL)
    ents = []
    for mode in range(3):
        M = []
        for t in range(P):
            if mode == 0:
                M.append([S[t][a][b] for a in range(P) for b in range(P)])
            elif mode == 1:
                M.append([S[u][t][b] for u in range(P) for b in range(P)])
            else:
                M.append([S[u][a][t] for u in range(P) for a in range(P)])
        cols = P * P
        G = [[sum((M[i][c] * M[j][c] for c in range(cols)), Fraction(0)) for j in range(P)] for i in range(P)]
        tr = sum((G[i][i] for i in range(P)), Fraction(0))
        if tr == 0:
            ents.append((Fraction(0), Fraction(0)))
        else:
            ents.append(certified_von_neumann_entropy_bounds(G, tol_exp=40))
    lo_sum = sum((theta[i] * ents[i][0] for i in range(3)), Fraction(0))
    hi_sum = sum((theta[i] * ents[i][1] for i in range(3)), Fraction(0))

    def exp_bounds(r):
        if r == 0:
            return Fraction(1), Fraction(1)
        if r < 0:
            lo, hi = exp_bounds(-r)
            return Fraction(1) / hi, Fraction(1) / lo
        N = 40
        s = Fraction(0)
        term = Fraction(1)
        for nn in range(N + 1):
            s += term
            term *= r / (nn + 1)
        rem = term / (1 - r / (N + 2))
        return s, s + rem

    # entropy values are in NATS; F_theta = exp(sum_i theta_i H_nat(rho_i))
    elo, ehi = lo_sum, hi_sum
    a, b = exp_bounds(elo)
    c, d = exp_bounds(hi_sum)
    return dict(ranks=ranks, F_upper=up, entropy_nats=ents,
                F_lower=(a, d), F_lower_purity=None)


# =========================================================================== #
# Phase-1 additions: 77-support families and D4-restriction tools
# =========================================================================== #
def relation_mask(t):
    """Bitmask of closed-adjacency pairs of a triple t=(u,a,b): 1={01},2={02},4={12}."""
    A = closed_adj_C7()
    r = 0
    if A[t[0], t[1]]:
        r |= 1
    if A[t[0], t[2]]:
        r |= 2
    if A[t[1], t[2]]:
        r |= 4
    return r


FAMILIES_77 = {
    "S357": (3, 5, 7),
    "S367": (3, 6, 7),
    "S567": (5, 6, 7),
}


def mask_77(family_name):
    S = FAMILIES_77[family_name]
    m = np.zeros((P, P, P), dtype=bool)
    for u in range(P):
        for a in range(P):
            for b in range(P):
                r = relation_mask((u, a, b))
                m[u, a, b] = any((r & s) == s for s in S)
    return m


def all_ones_77(family_name):
    m = mask_77(family_name)
    return [[[Fraction(int(m[u][a][b])) for b in range(P)] for a in range(P)] for u in range(P)]


def is_sound_fitting(T, mask):
    return all(T[u][u][u] != 0 for u in range(P)) and all(
        T[u][a][b] == 0 for u in range(P) for a in range(P) for b in range(P) if not mask[u][a][b])


def sparse_tensor(mask, offdiag_positions, weights=None, diag=Fraction(1)):
    T = [[[Fraction(0) for _ in range(P)] for _ in range(P)] for _ in range(P)]
    for u in range(P):
        T[u][u][u] = Fraction(diag)
    for i, (u, a, b) in enumerate(offdiag_positions):
        if not mask[u][a][b]:
            raise ValueError(f"position {(u,a,b)} not in support")
        w = Fraction(1) if weights is None else Fraction(weights[i])
        T[u][a][b] = w
    return T


# --------------------------------------------------------------------------- #
# D4 restriction: (A (x) B (x) C) T = D4, A,B,C in R^{4x7}
# --------------------------------------------------------------------------- #
def apply_ABC(T, A, B, C):
    """Phi[i,j,k] = sum A[i,u] B[j,a] C[k,b] T[u,a,b]; numpy arrays."""
    Tn = np.asarray(T, dtype=float) if not isinstance(T, np.ndarray) else T
    return np.einsum('iu,ja,kb,uab->ijk', A, B, C, Tn)


TARGET_D4 = np.zeros((4, 4, 4))
for _i in range(4):
    TARGET_D4[_i, _i, _i] = 1.0


def residual_vec(x, Tn):
    A = x[:28].reshape(4, 7)
    B = x[28:56].reshape(4, 7)
    C = x[56:].reshape(4, 7)
    return (apply_ABC(Tn, A, B, C) - TARGET_D4).ravel()


def jacobian_d4(x, Tn):
    A = x[:28].reshape(4, 7)
    B = x[28:56].reshape(4, 7)
    C = x[56:].reshape(4, 7)
    J = np.zeros((64, 84))
    BC = np.einsum('ja,kb,uab->ujk', B, C, Tn)
    for i in range(4):
        for u in range(7):
            col = np.zeros((4, 4, 4))
            col[i, :, :] = BC[u]
            J[:, i * 7 + u] = col.ravel()
    AC = np.einsum('iu,kb,uab->iak', A, C, Tn)
    for j in range(4):
        for a in range(7):
            col = np.zeros((4, 4, 4))
            col[:, j, :] = AC[:, a, :]
            J[:, 28 + j * 7 + a] = col.ravel()
    AB = np.einsum('iu,ja,uab->ijb', A, B, Tn)
    for k in range(4):
        for b in range(7):
            col = np.zeros((4, 4, 4))
            col[:, :, k] = AB[:, :, b]
            J[:, 56 + k * 7 + b] = col.ravel()
    return J


def find_D4_numeric(T, restarts=8, seed=0, max_nfev=400):
    """Numerical least-squares search for A,B,C with (A x B x C)T ~= D4."""
    from scipy.optimize import least_squares
    rng = np.random.default_rng(seed)
    Tn = np.asarray(T, dtype=float)
    best = (float('inf'), None)
    for r in range(restarts):
        if r == 0 or r == 1:
            A0 = np.zeros((4, 7))
            for i, (u, v) in enumerate([(0, 1), (2, 3), (4, 5), (6, 6)]):
                A0[i, u] = 1.0
                if v != u:
                    A0[i, v] = 1.0
            if r == 1:
                A0 = A0 + rng.normal(scale=0.05, size=(4, 7))
            x0 = np.concatenate([A0.ravel(), A0.ravel(), A0.ravel()])
        else:
            x0 = rng.normal(scale=0.8, size=84)
        try:
            res = least_squares(lambda x: residual_vec(x, Tn), x0, jac=lambda x: jacobian_d4(x, Tn),
                                method='trf', max_nfev=max_nfev, ftol=1e-15, xtol=1e-15, gtol=1e-15)
        except Exception:
            continue
        rn = float(np.linalg.norm(res.fun) / 4.0)
        if rn < best[0]:
            best = (rn, res.x.copy())
        if rn < 1e-13:
            break
    return best


def convert_maps_to_numpy(As, Bs, Cs):
    return (np.array([[float(x) for x in row] for row in As]),
            np.array([[float(x) for x in row] for row in Bs]),
            np.array([[float(x) for x in row] for row in Cs]))


def apply_ABC_fraction(T, As, Bs, Cs):
    """Exact Phi = (A x B x C)T with T,As,Bs,Cs as Fraction nested lists."""
    Phi = [[[Fraction(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for u in range(P):
        for a in range(P):
            for b in range(P):
                t = T[u][a][b]
                if t == 0:
                    continue
                for i in range(4):
                    if As[i][u] == 0:
                        continue
                    ai = As[i][u] * t
                    for j in range(4):
                        if Bs[j][a] == 0:
                            continue
                        aij = ai * Bs[j][a]
                        for k in range(4):
                            if Cs[k][b] == 0:
                                continue
                            Phi[i][j][k] += aij * Cs[k][b]
    return Phi


def verify_D4_exact(T, As, Bs, Cs):
    Phi = apply_ABC_fraction(T, As, Bs, Cs)
    ok = all(Phi[i][j][k] == (Fraction(1) if i == j == k else Fraction(0))
             for i in range(4) for j in range(4) for k in range(4))
    return ok, Phi


def try_rationalize_maps(x, T, dens=(10**3, 10**4, 10**5, 10**6, 10**7, 10**8)):
    """Round numeric D4 solution to rational maps and verify exactly."""
    if x is None:
        return False, None, None
    for D in dens:
        As = [[Fraction(int(round(float(x[r * 7 + c]) * D)), D) for c in range(7)] for r in range(4)]
        Bs = [[Fraction(int(round(float(x[28 + r * 7 + c]) * D)), D) for c in range(7)] for r in range(4)]
        Cs = [[Fraction(int(round(float(x[56 + r * 7 + c]) * D)), D) for c in range(7)] for r in range(4)]
        ok, _ = verify_D4_exact(T, As, Bs, Cs)
        if ok:
            return True, (As, Bs, Cs), D
    return False, None, None
