#!/usr/bin/env python3
"""Independent verifier library for the SPC proof blackboard (adversarial verification pass).

Written from the definitions only (W4_C1N3 section 1 as restated in the founding-lab checker docstring);
it imports nothing from any seat's code.

Setting: C7^n, W = (I + s A(C7))^{tensor n}, states indexed by sum_i x_i 7^(n-1-i) (first coordinate most
significant).  For a KKT point p (W_SS p_S = m 1 on the support S):
  q(x,y) = p_x p_y W_xy / m,  a(x,y) = number of coordinates with x_i ~ y_i (adjacent in C7),
  h(x) = E_q[a | X=x],  E = E_q[a],  V_h = Var_p(h),  u = h - E,  (Ku)(x) = sum_y p_y W_xy u_y / m,
  r = a - h(X) - h(Y) + E,  C1 = 2 V_h + E - E_q[r^2],  D = Var_q(a) - E,  Theta = 2 V_h - D.

Exact linear algebra: own fraction-free (Bareiss) elimination over Python integers.
"""
import itertools
import math
from fractions import Fraction as Fr

import numpy as np

# ----------------------------------------------------------------------------------------------- space


class Space:
    """C7^n with adjacency weight s (a Fraction)."""

    def __init__(self, n, s):
        self.n = n
        self.s = Fr(s)
        self.num, self.den = self.s.numerator, self.s.denominator
        self.N = 7 ** n
        self.states = list(itertools.product(range(7), repeat=n))
        self.offsets = list(itertools.product((-1, 0, 1), repeat=n))
        # nbr[x] = list of (y, a, pattern) for every W-compatible y (27 for n = 3, including y = x)
        self.nbr = []
        for x in self.states:
            row = []
            for d in self.offsets:
                y = tuple((xi + di) % 7 for xi, di in zip(x, d))
                pat = tuple(1 if di else 0 for di in d)
                row.append((self.index(y), sum(pat), pat))
            self.nbr.append(row)
        self.spow = [self.s ** k for k in range(n + 1)]
        self.ipow = [self.num ** k * self.den ** (n - k) for k in range(n + 1)]   # den^n * s^k, integers

    def index(self, x):
        i = 0
        for c in x:
            i = 7 * i + c
        return i

    def w(self, x, y):
        """W_xy and a_xy for indices x, y (W = 0 if incompatible)."""
        a = 0
        for u, v in zip(self.states[x], self.states[y]):
            d = (u - v) % 7
            if d == 0:
                continue
            if d in (1, 6):
                a += 1
            else:
                return Fr(0), None
        return self.spow[a], a


# ----------------------------------------------------------------------------------------------- linear algebra


def bareiss_solve(M, b):
    """Fraction-free elimination without pivoting on integer matrix M (k x k) with rhs b.
    Returns (pivots, x) where pivots are the leading principal minors (all must be nonzero) and x the exact
    rational solution.  Raises ZeroDivisionError-like ValueError on a zero pivot."""
    k = len(M)
    A = [list(M[i]) + [b[i]] for i in range(k)]
    prev = 1
    piv = []
    for i in range(k):
        pv = A[i][i]
        if pv == 0:
            raise ValueError('zero leading principal minor at %d' % i)
        piv.append(pv)
        Ai = A[i]
        for r in range(i + 1, k):
            Ar = A[r]
            f = Ar[i]
            if f == 0:
                for c in range(i + 1, k + 1):
                    Ar[c] = (Ar[c] * pv) // prev
            else:
                for c in range(i + 1, k + 1):
                    Ar[c] = (Ar[c] * pv - f * Ai[c]) // prev
            Ar[i] = 0
        prev = pv
    x = [Fr(0)] * k
    for i in range(k - 1, -1, -1):
        acc = Fr(A[i][k])
        for j in range(i + 1, k):
            if A[i][j]:
                acc -= A[i][j] * x[j]
        x[i] = acc / A[i][i]
    return piv, x


def frac_rank(rows):
    """Rank of a matrix with Fraction entries (Gaussian elimination with pivoting)."""
    A = [list(r) for r in rows]
    nr, nc = len(A), len(A[0]) if A else 0
    rank = 0
    for c in range(nc):
        pr = None
        for r in range(rank, nr):
            if A[r][c] != 0:
                pr = r
                break
        if pr is None:
            continue
        A[rank], A[pr] = A[pr], A[rank]
        pv = A[rank][c]
        for r in range(rank + 1, nr):
            if A[r][c] != 0:
                f = A[r][c] / pv
                for cc in range(c, nc):
                    A[r][cc] -= f * A[rank][cc]
        rank += 1
    return rank


# ----------------------------------------------------------------------------------------------- KKT points


class Point:
    """Exact KKT solve on a support, with exact validity checks."""

    def __init__(self, sp, support, name=''):
        self.sp = sp
        self.name = name
        S = sorted(set(support))
        assert len(S) == len(support), 'duplicate states in support'
        self.S = S
        pos = {x: t for t, x in enumerate(S)}
        self.pos = pos
        k = len(S)
        M = [[0] * k for _ in range(k)]
        for t, x in enumerate(S):
            for y, a, _ in sp.nbr[x]:
                if y in pos:
                    M[t][pos[y]] = sp.ipow[a]
        self.Mint = M
        rhs = [sp.den ** sp.n] * k                      # W_SS z = 1  <=>  M z = den^n 1
        self.pivots, z = bareiss_solve(M, rhs)          # raises if some leading minor vanishes
        self.W_SS_PD = all(v > 0 for v in self.pivots)  # Sylvester: all leading principal minors > 0
        tot = sum(z)
        if tot <= 0:
            raise ValueError('sum of W_SS^{-1} 1 is not positive (no KKT point with m > 0 on this support)')
        self.z = z
        self.m = 1 / tot
        self.p = {x: z[t] / tot for t, x in enumerate(S)}
        self.weights_positive = all(v > 0 for v in self.p.values())
        self.min_p = min(self.p.values())
        # exact (Wp)_x for every state
        D = math.lcm(*[v.denominator for v in z])
        Nz = [int(v * D) for v in z]                    # z = Nz / D
        target = sp.den ** sp.n * D                     # den^n * (W z)_x * D  == target  on the support
        slack_num = {}
        on_ok = True
        for x in range(sp.N):
            G = 0
            for y, a, _ in sp.nbr[x]:
                t = pos.get(y)
                if t is not None:
                    G += sp.ipow[a] * Nz[t]
            if x in pos:
                on_ok &= (G == target)
            else:
                slack_num[x] = G - target              # sign of (Wp)_x - m
        self.on_support_exact = on_ok
        # (Wp)_x - m = m * ((Wz)_x - 1) = m * slack_num / target
        self.slack = {x: self.m * Fr(v, target) for x, v in slack_num.items()}
        self.min_slack = min(self.slack.values()) if self.slack else None
        self.strict_compl = all(v > 0 for v in self.slack.values())
        self.kkt = self.weights_positive and on_ok and all(v >= 0 for v in self.slack.values())
        self.strict_local_min = self.kkt and self.strict_compl and self.W_SS_PD

    # ------------------------------------------------------------------ statistics (exact)
    def stats(self):
        if hasattr(self, '_st'):
            return self._st
        sp, p, m = self.sp, self.p, self.m
        n = sp.n
        S = self.S
        inS = self.pos
        h = {}
        hi = {}
        Ea2_cond = {}
        for x in S:
            hx = Fr(0)
            hix = [Fr(0)] * n
            for y, a, pat in sp.nbr[x]:
                if y in inS and a:
                    wq = p[y] * sp.spow[a] / m          # K_xy = p_y W_xy / m
                    hx += wq * a
                    for i in range(n):
                        if pat[i]:
                            hix[i] += wq
            h[x] = hx
            hi[x] = hix
        E = sum(p[x] * h[x] for x in S)
        u = {x: h[x] - E for x in S}
        Vh = sum(p[x] * u[x] ** 2 for x in S)
        Ku = {}
        for x in S:
            acc = Fr(0)
            for y, a, pat in sp.nbr[x]:
                if y in inS:
                    acc += p[y] * sp.spow[a] * u[y]
            Ku[x] = acc / m
        uKu = sum(p[x] * u[x] * Ku[x] for x in S)
        # pair sums
        Ea2 = Fr(0)
        Er2 = Fr(0)
        dh2 = Fr(0)
        Eij = [[Fr(0)] * n for _ in range(n)]
        Ei = [Fr(0)] * n
        qa = [Fr(0)] * (n + 1)
        qpat = {}
        qdiag = Fr(0)
        d_state = {}
        g_state = {}
        for x in S:
            ca2 = Fr(0)
            gx = Fr(0)
            for y, a, pat in sp.nbr[x]:
                if y not in inS:
                    continue
                q = p[x] * p[y] * sp.spow[a] / m
                qa[a] += q
                qpat[pat] = qpat.get(pat, Fr(0)) + q
                if a == 0:
                    qdiag += q
                Ea2 += q * a * a
                r = a - h[x] - h[y] + E
                Er2 += q * r * r
                dh = h[x] - h[y]
                dh2 += q * dh * dh
                kxy = p[y] * sp.spow[a] / m
                ca2 += kxy * a * a
                gx += kxy * dh * dh
                for i in range(n):
                    if pat[i]:
                        Ei[i] += q
                        for j in range(n):
                            if pat[j]:
                                Eij[i][j] += q
            d_state[x] = (ca2 - h[x] ** 2) - h[x]     # Var_q(a | X=x) - E_q(a | X=x)
            g_state[x] = gx
        VarA = Ea2 - E * E
        D = VarA - E
        C1 = 2 * Vh + E - Er2
        Theta = 2 * Vh - D
        R = 4 * Vh - 2 * uKu
        X = 2 * sum(Eij[i][j] - Ei[i] * Ei[j] for i in range(n) for j in range(i + 1, n))
        # conditional covariance kappa = sum_{i != j} E_p[Cov_q(a_i, a_j | X)]
        kappa = Fr(0)
        for i in range(n):
            for j in range(n):
                if i != j:
                    kappa += Eij[i][j] - sum(p[x] * hi[x][i] * hi[x][j] for x in S)
        varhi = [sum(p[x] * hi[x][i] ** 2 for x in S) - Ei[i] ** 2 for i in range(n)]
        # exact identity checks
        assert sum(qa) == 1, 'q is not a probability'
        assert C1 == Theta + dh2, 'C1 = Theta + E_q[(h(X)-h(Y))^2] fails'
        assert C1 == R - D, 'C1 = R - D fails'
        assert D == X - sum(e * e for e in Ei), 'D = X - sum E_i^2 fails'
        assert Theta == Vh + sum(varhi[i] + Ei[i] ** 2 for i in range(n)) - kappa, 'kappa identity fails'
        if n == 3:
            assert D == 2 * qa[2] + 6 * qa[3] - E * E, 'D = 2q(a=2) + 6q(a=3) - E^2 fails'
        assert D == Vh + sum(p[x] * d_state[x] for x in S), 'D = Vh + E_p[d] fails'
        assert C1 == sum(p[x] * (u[x] ** 2 + g_state[x] - d_state[x]) for x in S), 'C1 = E_p[u^2+g-d] fails'
        trK = sum(p[x] * sp.spow[0] / m for x in S)
        assert trK == 1 / m, 'tr K = 1/m fails'
        st = dict(m=m, E=E, Vh=Vh, uKu=uKu, VarA=VarA, D=D, Var_r=Er2, C1=C1, Theta=Theta, R=R, X=X, Ei=Ei,
                  kappa=kappa, Gamma2=dh2, qa=qa, qpat=qpat, qdiag=qdiag, h=h, u=u, d=d_state, g=g_state,
                  varhi=varhi, Eij=Eij)
        st['x'] = uKu / Vh if Vh else None
        st['y'] = D / (2 * Vh) if Vh else None
        st['pos_part'] = C1 + kappa                     # V_h + sum(Var h_i + e_i^2) + 2 Gamma
        self._st = st
        return st

    # ------------------------------------------------------------------ marginals
    def marginal(self, keep):
        out = {}
        for x, v in self.p.items():
            key = tuple(self.sp.states[x][k] for k in keep)
            out[key] = out.get(key, Fr(0)) + v
        return out

    def marginal_energy(self, keep):
        mu = self.marginal(keep)
        s = self.sp.s
        tot = Fr(0)
        keys = list(mu)
        for a in keys:
            for b in keys:
                w = Fr(1)
                for u, v in zip(a, b):
                    d = (u - v) % 7
                    if d == 0:
                        continue
                    if d in (1, 6):
                        w *= s
                    else:
                        w = Fr(0)
                        break
                if w:
                    tot += mu[a] * mu[b] * w
        return tot

    # ------------------------------------------------------------------ float spectrum of K_T
    def lambda_min_KT(self):
        S = self.S
        k = len(S)
        Wss = np.array([[float(self.Mint[i][j]) for j in range(k)] for i in range(k)]) / float(self.sp.den ** self.sp.n)
        sq = np.sqrt(np.array([float(self.p[x]) for x in S]))
        Msym = sq[:, None] * Wss * sq[None, :] / float(self.m)
        ev, V = np.linalg.eigh(Msym)
        ov = np.abs(V.T @ sq)
        drop = int(np.argmax(ov))
        rest = np.delete(ev, drop)
        return float(rest.min()), float(ev[drop])


def fmt(v, d=10):
    return ('%.' + str(d) + 'g') % float(v)


def sign(v):
    return (v > 0) - (v < 0)


# ----------------------------------------------------------------------------------------------- n = 1 and n = 2 records


def n1_global(s):
    """Exact global minimiser of m_1(s) by exhaustive enumeration of all 127 supports (KKT points), returns
    (p dict, m) of the KKT point with the smallest m.  Uses plain Fractions (7x7)."""
    sp = Space(1, s)
    best = None
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            try:
                P = Point(sp, list(S))
            except ValueError:
                continue
            if P.kkt and (best is None or P.m < best.m):
                best = P
    return best


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
