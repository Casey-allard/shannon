#!/usr/bin/env python3
"""THEORY x COMPLEX seat library (own code; shares nothing with the SPC blackboard or the lens campaign).

Objects (n coordinates, states x in Z_7^n, index sum_k x_k 7^(n-1-k), so 49 x1 + 7 x2 + x3 for n = 3):
  W_s = (I + sA)^{(x) n},  W_xy = s^a(x,y) if every coordinate of x - y is 0 or +-1, else 0;
  a(x,y) = number of coordinates where x, y are adjacent in C7 (the conflict count).
At a KKT point p (W_SS p_S = m 1, p_S > 0):
  q(x,y) = p_x p_y W_xy / m           (pair law; X-marginal is p)
  G_p(t) = sum_k q(a = k) t^k = p^T W_{ts} p / m   (probability generating function of a under q)
  h(x) = E_q[a | X = x], E = E_q[a], u = h - E, V_h = Var_p(h), K_xy = p_y W_xy / m,
  R = 2 <u, (2I - K) u>_p,  D_o = Var_q(a) - E_q(a),  C1 = R - D_o,  x = <u,Ku>_p / V_h,  y = D_o / (2 V_h).
Roots: G_p(t) = prod_j (1 - u_j + u_j t) with u_j = 1/(1 - t_j);  e_k(u) = E_q[binom(a, k)].
"""
import itertools
from fractions import Fraction as Fr

import numpy as np

# ----------------------------------------------------------------------------------------------- state space


def states(n):
    return list(itertools.product(range(7), repeat=n))


def index_of(x):
    r = 0
    for c in x:
        r = 7 * r + c
    return r


def conflict(x, y):
    """a(x,y) if every coordinate is equal or adjacent, else None."""
    a = 0
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d == 0:
            continue
        if d == 1 or d == 6:
            a += 1
        else:
            return None
    return a


class Space:
    def __init__(self, n):
        self.n = n
        self.st = states(n)
        self.N = len(self.st)
        # neighbour lists: (j, a) for all j with W_ij != 0 (3^n entries including i itself)
        self.nb = []
        for x in self.st:
            row = []
            for dx in itertools.product((0, 1, 6), repeat=n):
                y = tuple((c + d) % 7 for c, d in zip(x, dx))
                row.append((index_of(y), sum(1 for d in dx if d)))
            self.nb.append(row)

    def adj_float(self, s):
        W = np.zeros((self.N, self.N))
        Acnt = np.zeros((self.N, self.N))
        for i, row in enumerate(self.nb):
            for j, a in row:
                W[i, j] = s ** a
                Acnt[i, j] = a
        return W, Acnt


# ----------------------------------------------------------------------------------------------- exact algebra


def bareiss_solve(M, rhs_cols):
    """Fraction-free Gaussian elimination without pivoting on the integer matrix M (list of lists)
    augmented by integer columns rhs_cols (list of lists).  Returns (solutions as Fractions, pivots) or
    (None, pivots) if a zero pivot appears.  pivots[k] is the leading principal minor of order k+1."""
    n = len(M)
    r = len(rhs_cols)
    A = [list(M[i]) + [rhs_cols[c][i] for c in range(r)] for i in range(n)]
    prev = 1
    piv = []
    for k in range(n):
        pk = A[k][k]
        piv.append(pk)
        if pk == 0:
            return None, piv
        rowk = A[k]
        for i in range(k + 1, n):
            rowi = A[i]
            aik = rowi[k]
            for j in range(k + 1, n + r):
                rowi[j] = (rowi[j] * pk - aik * rowk[j]) // prev
            rowi[k] = 0
        prev = pk
    sols = []
    for c in range(r):
        x = [None] * n
        for i in range(n - 1, -1, -1):
            acc = Fr(A[i][n + c])
            rowi = A[i]
            for j in range(i + 1, n):
                if rowi[j]:
                    acc -= rowi[j] * x[j]
            x[i] = acc / rowi[i]
        sols.append(x)
    return sols, piv


class ExactPoint:
    """Exact KKT point of p^T W_s p on a given support S at rational s (n = len of state tuples)."""

    def __init__(self, sp, s, S, label=''):
        self.sp, self.s, self.label = sp, Fr(s), label
        self.S = sorted(set(int(i) for i in S))
        num, den = self.s.numerator, self.s.denominator
        n = sp.n
        self.pw = [den ** (n - a) * num ** a for a in range(n + 1)]      # integer W * den^n by conflict count
        self.spow = [self.s ** a for a in range(n + 1)]
        pos = {x: k for k, x in enumerate(self.S)}
        self.pos = pos
        M = [[0] * len(self.S) for _ in self.S]
        for k, x in enumerate(self.S):
            for j, a in sp.nb[x]:
                if j in pos:
                    M[k][pos[j]] = self.pw[a]
        self.M = M
        sols, piv = bareiss_solve(M, [[den ** n] * len(self.S)])
        self.pivots = piv
        self.W_SS_PD = sols is not None and all(v > 0 for v in piv)
        if sols is None:
            raise ValueError('zero pivot: W_SS singular or not PD in natural order (%s)' % label)
        z = sols[0]                                                   # z = W_SS^{-1} 1
        Z = sum(z)
        self.m = 1 / Z
        self.p = {x: z[k] / Z for k, x in enumerate(self.S)}
        self.weights_positive = all(v > 0 for v in self.p.values())
        # on-support residual (must be exactly zero) and outside slacks (W p)_y - m
        for x in self.S:
            assert sum(self.spow[a] * self.p[j] for j, a in sp.nb[x] if j in pos) == self.m, 'residual'
        slack = {}
        for x in self.S:
            for j, a in sp.nb[x]:
                if j not in pos and j not in slack:
                    slack[j] = sum(self.spow[b] * self.p[k] for k, b in sp.nb[j] if k in pos) - self.m
        self.slacks = slack                                           # only states with a support neighbour
        self.min_slack = min(slack.values()) if slack else None
        self.slacks_positive = all(v > 0 for v in slack.values())    # states with no neighbour have slack -m? see below
        # states with no support neighbour have (Wp)_y = 0 < m: they would violate KKT.  Count them.
        far = [y for y in range(sp.N) if y not in pos and y not in slack]
        self.n_far = len(far)
        self.strict_local_min = self.W_SS_PD and self.weights_positive and self.slacks_positive and not far

    # ------------------------------------------------------------------------------------------ statistics
    def stats(self, want_phi=False):
        sp, p, m, pos = self.sp, self.p, self.m, self.pos
        n = sp.n
        q = [Fr(0)] * (n + 1)
        h = {}
        for x in self.S:
            hx = Fr(0)
            for j, a in sp.nb[x]:
                if j in pos:
                    w = self.spow[a] * p[j]
                    q[a] += p[x] * w
                    hx += a * w
            h[x] = hx / m
        q = [v / m for v in q]
        assert sum(q) == 1
        E = sum(k * q[k] for k in range(n + 1))
        assert E == sum(p[x] * h[x] for x in self.S)
        u = {x: h[x] - E for x in self.S}
        Vh = sum(p[x] * u[x] ** 2 for x in self.S)
        Kuu = Fr(0)
        for x in self.S:
            acc = Fr(0)
            for j, a in sp.nb[x]:
                if j in pos:
                    acc += self.spow[a] * p[j] * u[j]
            Kuu += p[x] * u[x] * acc
        Kuu /= m
        R = 2 * (2 * Vh - Kuu)
        Var = sum(k * k * q[k] for k in range(n + 1)) - E * E
        Do = Var - E
        C1 = R - Do
        # independent formula (golden-convergents convention): C1 = 2Vh + E - E_q[(a - h(X) - h(Y) + E)^2]
        acc = Fr(0)
        for x in self.S:
            for j, a in sp.nb[x]:
                if j in pos:
                    acc += p[x] * p[j] * self.spow[a] * (a - h[x] - h[j] + E) ** 2
        C1b = 2 * Vh + E - acc / m
        assert C1b == C1, 'C1 formulas disagree'
        out = {'m': m, 'q': q, 'E': E, 'Vh': Vh, 'Kuu': Kuu, 'R': R, 'Do': Do, 'C1': C1,
               'x': (Kuu / Vh) if Vh else None, 'y': (Do / (2 * Vh)) if Vh else None,
               'Theta': 2 * Vh - Do, 'h': h}
        if want_phi:
            # Phi = 2 <u, K^{-1} u>_p - D_o = 2 m u^T W_SS^{-1} u - D_o   (K = W_SS diag(p) / m)
            den = self.s.denominator
            # solve W_SS v = u, i.e. M v = den^n u ; u rational -> scale by common denominator
            L = 1
            for x in self.S:
                L = L * u[x].denominator // _gcd(L, u[x].denominator)
            rhs = [int(u[x] * L) * den ** n for x in self.S]
            sols, _ = bareiss_solve(self.M, [rhs])
            v = [val / L for val in sols[0]]
            uWu = sum(u[x] * v[k] for k, x in enumerate(self.S))
            out['Rfull'] = 2 * m * uWu
            out['Phi'] = out['Rfull'] - Do
            out['Dres'] = out['Rfull'] - R
        return out


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def binomial_moments(q):
    """e_k = E_q[binom(a,k)] from the law q[0..n]."""
    n = len(q) - 1
    from math import comb
    return [sum(comb(a, k) * q[a] for a in range(n + 1)) for k in range(n + 1)]


def poly_from_binomial_moments(e):
    """coefficients c_k of sum_k e_k (t-1)^k (low degree first)."""
    from math import comb
    n = len(e) - 1
    c = [Fr(0)] * (n + 1)
    for k in range(n + 1):
        for i in range(k + 1):
            c[i] += e[k] * comb(k, i) * (-1) ** (k - i)
    return c


def cubic_disc(c):
    """discriminant of c3 t^3 + c2 t^2 + c1 t + c0 (c low degree first)."""
    d, cc, b, a = c
    return 18 * a * b * cc * d - 4 * b ** 3 * d + b * b * cc * cc - 4 * a * cc ** 3 - 27 * a * a * d * d


def roots_mp(c, dps=60):
    """high-precision roots of sum c_k t^k (c low degree first, Fractions)."""
    import mpmath as mp
    mp.mp.dps = dps
    coeffs = [mp.mpf(v.numerator) / v.denominator for v in reversed(c)]
    while coeffs and coeffs[0] == 0:
        coeffs = coeffs[1:]
    return mp.polyroots(coeffs, maxsteps=500, extraprec=4 * dps)


# ----------------------------------------------------------------------------------------------- float machinery


def kkt_float(W, S, maxit=800):
    """active-set KKT refinement from a support guess; returns (p_full, m, support) or None."""
    S = set(int(i) for i in S)
    N = W.shape[0]
    for _ in range(maxit):
        idx = np.array(sorted(S))
        z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        ps = z / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - 1 / z.sum()
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, 1 / z.sum(), tuple(idx.tolist())
    return None


def float_stats(p, W, Acnt, n=3):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], Acnt[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    q = np.array([Q[As == k].sum() for k in range(n + 1)])
    h = (Ws * As) @ ps / m
    E = float(ps @ h)
    u = h - E
    Vh = float(ps @ u ** 2)
    K = Ws * ps[None, :] / m
    Kuu = float(ps @ (u * (K @ u)))
    R = 2 * (2 * Vh - Kuu)
    Var = float((np.arange(n + 1) ** 2) @ q) - E * E
    Do = Var - E
    # tangent spectrum (sqrt-p scaled, mean-zero complement) for lambda_min
    sq = np.sqrt(ps)
    Msym = sq[:, None] * Ws * sq[None, :] / m
    return {'m': m, 'q': q, 'E': E, 'Vh': Vh, 'Kuu': Kuu, 'R': R, 'Do': Do, 'C1': R - Do,
            'x': Kuu / Vh if Vh > 0 else np.nan, 'y': Do / (2 * Vh) if Vh > 0 else np.nan, 'S': S}


def root_stats_from_q(q):
    """root statistics of G(t) = sum q_k t^k (float).  Returns dict with u_r, u_c, t_r, t_c, angles etc.
    Assumes degree 3 (q[3] > 0).  If all roots real: 'complex' False and u_c = the pair with largest Im (0)."""
    c = np.array(q[::-1], dtype=float)                  # highest degree first
    t = np.roots(c)
    u = 1 / (1 - t)
    im = np.abs(t.imag)
    out = {}
    if im.max() > 1e-12 * max(1.0, np.abs(t).max()):
        jr = int(np.argmin(im))
        jc = int(np.argmax(t.imag))
        out['complex'] = True
    else:
        order = np.argsort(t.real)
        jr, jc = int(order[0]), int(order[-1])
        out['complex'] = False
    tr, tc = t[jr].real, t[jc]
    ur, uc = (1 / (1 - tr)), 1 / (1 - tc)
    out.update({'t_r': tr, 't_c': complex(tc), 'u_r': ur, 'u_c': complex(uc),
                'rho': abs(uc), 'phi_deg': float(np.degrees(abs(np.angle(uc)))),
                'arg_t_deg': float(np.degrees(abs(np.angle(tc)))), 'abs_t': abs(tc),
                'pair': float(-2 * (uc * uc).real) if out['complex'] else float(-(u[np.argsort(t.real)[1]] ** 2).real - (uc ** 2).real),
                'Do_roots': float(-(u * u).sum().real), 'E_roots': float(u.sum().real)})
    return out
