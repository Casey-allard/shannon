#!/usr/bin/env python3
"""Adversarial verifier library for the TEMPORAL seat (written from the definitions; shares no code with
checks/temporal_*.py).  Contents:
  * polynomials over Q (lists of Fractions, low degree first), interpolation, gcd, division;
  * number fields Q[t]/(f) with f monic irreducible, exact zero test and rigorous sign (rational root enclosure);
  * exact Gaussian elimination over any field type (solve, rank, null space, symmetric inertia);
  * C7^n utilities: states, W entries, adjacency counts a(x,y), fibre runs, king components of 2D slices;
  * float utilities (numpy): W_s^{(x)n}, KKT solve on a support, active-set continuation, replicator descent.
"""
from fractions import Fraction as Fr
import itertools
import math

import numpy as np

# ----------------------------------------------------------------------------------------- polynomials over Q
def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def psub(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def pmul(a, b):
    if not a or not b:
        return []
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    return ptrim(out)


def pscale(a, c):
    return ptrim([c * x for x in a])


def pdivmod(a, b):
    a = [Fr(x) for x in ptrim(a)]
    b = [Fr(x) for x in ptrim(b)]
    if not b:
        raise ZeroDivisionError
    q = [Fr(0)] * max(len(a) - len(b) + 1, 1)
    while len(a) >= len(b) and a:
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        q[k] = c
        for i, y in enumerate(b):
            a[i + k] -= c * y
        a = ptrim(a)
    return ptrim(q), a


def pmonic(a):
    a = ptrim(a)
    return [Fr(x) / a[-1] for x in a]


def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        _, r = pdivmod(a, b)
        a, b = b, r
    return pmonic(a) if a else []


def pderiv(a):
    return ptrim([i * a[i] for i in range(1, len(a))])


def peval(a, x):
    v = 0
    for c in reversed(a):
        v = v * x + c
    return v


def pfrom_roots_int(coeffs_high_first):
    """integer coefficients given high degree first -> list low first"""
    return [Fr(c) for c in reversed(coeffs_high_first)]


def pinterp(xs, ys):
    """Newton interpolation; returns coefficient list (low first) of the unique poly of degree < len(xs)."""
    n = len(xs)
    coef = [Fr(y) for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    poly = [Fr(0)]
    for i in range(n - 1, -1, -1):
        poly = pmul(poly, [Fr(-xs[i]), Fr(1)]) if poly != [Fr(0)] else []
        poly = padd(poly, [coef[i]])
    return ptrim(poly)


def pstr(a, var='s'):
    terms = []
    for i in range(len(a) - 1, -1, -1):
        c = a[i]
        if c == 0:
            continue
        cs = str(c)
        if i == 0:
            terms.append(cs)
        elif i == 1:
            terms.append('%s*%s' % (cs, var))
        else:
            terms.append('%s*%s^%d' % (cs, var, i))
    return ' + '.join(terms) if terms else '0'


def squarefree(a):
    g = pgcd(a, pderiv(a))
    if len(g) <= 1:
        return pmonic(a)
    q, r = pdivmod(a, g)
    assert not r
    return pmonic(q)


def sturm_count(a, lo, hi):
    """number of distinct real roots of a in (lo, hi] (exact rationals, Sturm sequence)."""
    seq = [ptrim(a), pderiv(a)]
    while seq[-1] and len(seq[-1]) > 1:
        _, r = pdivmod(seq[-2], seq[-1])
        seq.append(pscale(r, Fr(-1)))
    seq = [p for p in seq if p]

    def changes(x):
        vals = [peval(p, x) for p in seq]
        vals = [v for v in vals if v != 0]
        return sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))
    return changes(lo) - changes(hi)


def isolate_root(a, lo, hi, bits=200):
    """a has a sign change on [lo, hi] (exact); bisect to width 2^-bits; returns (lo, hi)."""
    flo = peval(a, lo)
    fhi = peval(a, hi)
    assert flo != 0 and fhi != 0 and (flo > 0) != (fhi > 0), (float(lo), float(hi))
    width = Fr(1, 2 ** bits)
    while hi - lo > width:
        mid = (lo + hi) / 2
        fm = peval(a, mid)
        if fm == 0:
            return mid, mid
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return lo, hi


# ------------------------------------------------------------------------------------------ number fields
class NF:
    """Q[t]/(f), f monic (Fractions, low first).  The generator t is a specified real root of f, enclosed in
    a rational interval [lo, hi] with lo > 0 (all our generators are positive)."""

    def __init__(self, f, approx, name):
        self.f = [Fr(x) for x in f]
        assert self.f[-1] == 1
        self.d = len(self.f) - 1
        self.name = name
        eps = Fr(1, 10 ** 6)
        a0 = Fr(approx).limit_denominator(10 ** 12)
        self.lo, self.hi = isolate_root(self.f, a0 - eps, a0 + eps, bits=400)
        assert self.lo > 0
        self.zero = NFE(self, [Fr(0)] * self.d)
        self.one = NFE(self, [Fr(1)] + [Fr(0)] * (self.d - 1))
        self.t = NFE(self, [Fr(0), Fr(1)] + [Fr(0)] * (self.d - 2)) if self.d >= 2 else NFE(self, [-self.f[0]])

    def __call__(self, c):
        return NFE(self, [Fr(c)] + [Fr(0)] * (self.d - 1))

    def reduce(self, poly):
        poly = list(poly)
        d = self.d
        for k in range(len(poly) - 1, d - 1, -1):
            c = poly[k]
            if c:
                for i in range(d):
                    poly[k - d + i] -= c * self.f[i]
            poly[k] = 0
        poly = poly[:d] + [Fr(0)] * (d - len(poly[:d]))
        return poly


class NFE:
    __slots__ = ('K', 'c')

    def __init__(self, K, c):
        self.K = K
        self.c = c

    def _lift(self, o):
        if isinstance(o, NFE):
            return o
        return self.K(o)

    def __add__(self, o):
        o = self._lift(o)
        return NFE(self.K, [x + y for x, y in zip(self.c, o.c)])
    __radd__ = __add__

    def __sub__(self, o):
        o = self._lift(o)
        return NFE(self.K, [x - y for x, y in zip(self.c, o.c)])

    def __rsub__(self, o):
        return self._lift(o) - self

    def __neg__(self):
        return NFE(self.K, [-x for x in self.c])

    def __mul__(self, o):
        if not isinstance(o, NFE):
            o = Fr(o)
            return NFE(self.K, [x * o for x in self.c])
        d = self.K.d
        prod = [Fr(0)] * (2 * d - 1)
        for i, x in enumerate(self.c):
            if x:
                for j, y in enumerate(o.c):
                    if y:
                        prod[i + j] += x * y
        return NFE(self.K, self.K.reduce(prod))
    __rmul__ = __mul__

    def inv(self):
        # extended Euclid: find u with u * c(t) = 1 mod f
        a = ptrim(self.c)
        assert a, 'division by zero in number field'
        r0, r1 = list(self.K.f), a
        s0, s1 = [], [Fr(1)]
        while len(r1) > 1:
            q, r = pdivmod(r0, r1)
            r0, r1 = r1, r
            s0, s1 = s1, psub(s0, pmul(q, s1))
        # r1 is a nonzero constant
        c = r1[0]
        u = [x / c for x in s1]
        u = self.K.reduce(u + [Fr(0)] * max(0, self.K.d - len(u)))
        return NFE(self.K, u)

    def __truediv__(self, o):
        if not isinstance(o, NFE):
            return NFE(self.K, [x / Fr(o) for x in self.c])
        return self * o.inv()

    def __rtruediv__(self, o):
        return self._lift(o) * self.inv()

    def is_zero(self):
        return all(x == 0 for x in self.c)

    def __eq__(self, o):
        o = self._lift(o)
        return all(x == y for x, y in zip(self.c, o.c))

    def __hash__(self):
        return hash(tuple(self.c))

    def interval(self):
        lo, hi = self.K.lo, self.K.hi
        a = b = Fr(0)
        plo, phi = Fr(1), Fr(1)
        for c in self.c:
            u, v = c * plo, c * phi
            a += min(u, v)
            b += max(u, v)
            plo *= lo
            phi *= hi
        return a, b

    def sign(self):
        if self.is_zero():
            return 0
        a, b = self.interval()
        if a > 0:
            return 1
        if b < 0:
            return -1
        raise ArithmeticError('sign not resolved at this enclosure width')

    def __float__(self):
        a, b = self.interval()
        return float((a + b) / 2)

    def __repr__(self):
        return '%s<%.15g>' % (self.K.name, float(self))


# --------------------------------------------------------------------------------- exact linear algebra
def is_zero(x):
    return x.is_zero() if isinstance(x, NFE) else x == 0


def solve_exact(A, b):
    """A: list of lists (field elements), b: list; returns x with A x = b (A nonsingular), Gauss-Jordan."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if not is_zero(M[r][col])), None)
        if piv is None:
            raise ZeroDivisionError('singular matrix')
        M[col], M[piv] = M[piv], M[col]
        inv = 1 / M[col][col] if not isinstance(M[col][col], NFE) else M[col][col].inv()
        rowc = [x * inv for x in M[col]]
        M[col] = rowc
        for r in range(n):
            if r != col and not is_zero(M[r][col]):
                f = M[r][col]
                Mr = M[r]
                for c in range(col, n + 1):
                    if not is_zero(rowc[c]):
                        Mr[c] = Mr[c] - f * rowc[c]
    return [M[i][n] for i in range(n)]


def rank_exact(A):
    M = [list(r) for r in A]
    nr, nc = len(M), len(M[0])
    rank, row = 0, 0
    for col in range(nc):
        piv = next((r for r in range(row, nr) if not is_zero(M[r][col])), None)
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = 1 / M[row][col] if not isinstance(M[row][col], NFE) else M[row][col].inv()
        M[row] = [x * inv for x in M[row]]
        for r in range(row + 1, nr):
            if not is_zero(M[r][col]):
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[row])]
        row += 1
        rank += 1
        if row == nr:
            break
    return rank


def inertia_exact(A):
    """Exact inertia (n_plus, n_minus, n_zero) of a symmetric matrix over an ordered field (Fractions or real
    number field elements with .sign()), by symmetric elimination with diagonal pivoting and 2x2 pivots."""
    def sgn(x):
        return x.sign() if isinstance(x, NFE) else (x > 0) - (x < 0)
    M = [list(r) for r in A]
    idx = list(range(len(M)))
    npos = nneg = 0
    while idx:
        # 1x1 pivot: any nonzero diagonal
        k = next((i for i in idx if not is_zero(M[i][i])), None)
        if k is not None:
            d = M[k][k]
            sg = sgn(d)
            npos += sg > 0
            nneg += sg < 0
            rest = [i for i in idx if i != k]
            dinv = 1 / d if not isinstance(d, NFE) else d.inv()
            rowk = {j: M[k][j] for j in rest if not is_zero(M[k][j])}
            for i in rest:
                if is_zero(M[i][k]):
                    continue
                f = M[i][k] * dinv
                Mi = M[i]
                for j, v in rowk.items():
                    Mi[j] = Mi[j] - f * v
            idx = rest
            continue
        # all diagonals zero: find an off-diagonal nonzero -> 2x2 pivot [[0,b],[b,0]] has inertia (1,1)
        pair = next(((i, j) for i in idx for j in idx if j > i and not is_zero(M[i][j])), None)
        if pair is None:
            break  # remaining block is zero
        i0, j0 = pair
        npos += 1
        nneg += 1
        b = M[i0][j0]
        rest = [i for i in idx if i not in (i0, j0)]
        binv = 1 / b if not isinstance(b, NFE) else b.inv()
        # Schur complement of [[0,b],[b,0]]: inverse is [[0,1/b],[1/b,0]]
        for i in rest:
            ui, vi = M[i][i0], M[i][j0]
            if is_zero(ui) and is_zero(vi):
                continue
            for j in rest:
                uj, vj = M[i0][j], M[j0][j]
                corr = (ui * vj + vi * uj) * binv
                M[i][j] = M[i][j] - corr
        idx = rest
    return npos, nneg, len(A) - npos - nneg


def nullspace_exact(A):
    """basis of {x : A x = 0} (A: list of rows), exact RREF."""
    M = [list(r) for r in A]
    nr, nc = len(M), len(M[0])
    pivcols, row = [], 0
    for col in range(nc):
        piv = next((r for r in range(row, nr) if not is_zero(M[r][col])), None)
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = 1 / M[row][col] if not isinstance(M[row][col], NFE) else M[row][col].inv()
        M[row] = [x * inv for x in M[row]]
        for r in range(nr):
            if r != row and not is_zero(M[r][col]):
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[row])]
        pivcols.append(col)
        row += 1
        if row == nr:
            break
    free = [c for c in range(nc) if c not in pivcols]
    basis = []
    zero = M[0][0] * 0
    for fcol in free:
        v = [zero] * nc
        v[fcol] = zero + 1
        for r, pc in enumerate(pivcols):
            v[pc] = -M[r][fcol]
        basis.append(v)
    nullspace_exact.last_free = free
    return basis


# ------------------------------------------------------------------------------------------- C7^n basics
def states(n):
    return list(itertools.product(range(7), repeat=n))   # index = sum x_i 7^(n-1-i) (first coordinate slowest)


def index_of(x):
    v = 0
    for c in x:
        v = 7 * v + c
    return v


def adj_count(x, y):
    """a(x,y) = number of coordinates with x_i ~ y_i (adjacent mod 7); None if some coordinate differs by >= 2."""
    a = 0
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d == 1 or d == 6:
            a += 1
        elif d != 0:
            return None
    return a


def gram(S, X, spow):
    """exact Gram W_SS: spow[a] = s^a (field elements), S = list of indices into X."""
    zero = spow[0] * 0
    rows = []
    for i in S:
        r = []
        for j in S:
            a = adj_count(X[i], X[j])
            r.append(zero if a is None else spow[a])
        rows.append(r)
    return rows


def runs_by_direction(S, n):
    """histogram {direction: {run length: count}} of maximal cyclic runs in every fibre; full fibres counted as 7."""
    Sx = set(states_of(S, n))
    out = {}
    for i in range(n):
        hist = {}
        fibres = {}
        for x in Sx:
            key = x[:i] + x[i + 1:]
            fibres.setdefault(key, set()).add(x[i])
        for key, vals in fibres.items():
            for L in fibre_runs(vals):
                hist[L] = hist.get(L, 0) + 1
        out[i] = dict(sorted(hist.items()))
    return out


def fibre_runs(vals):
    """lengths of the maximal cyclic runs of a subset of Z7 (a full fibre is reported as one run of length 7)."""
    vals = set(vals)
    if len(vals) == 7:
        return [7]
    out = []
    for v in vals:
        if (v - 1) % 7 not in vals:      # v starts a run
            L, w = 0, v
            while w in vals:
                L += 1
                w = (w + 1) % 7
            out.append(L)
    return out


def states_of(S, n):
    X = states(n)
    return [X[i] for i in S]


def king_components_2d(cells):
    """connected components of a set of cells of the torus Z7^2 under king adjacency."""
    cells = set(cells)
    comps = []
    seen = set()
    for c in sorted(cells):
        if c in seen:
            continue
        comp, stack = [], [c]
        seen.add(c)
        while stack:
            a = stack.pop()
            comp.append(a)
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    b = ((a[0] + da) % 7, (a[1] + db) % 7)
                    if b in cells and b not in seen:
                        seen.add(b)
                        stack.append(b)
        comps.append(sorted(comp))
    return comps


def slices(S, n):
    """2D slices of an n=3 support: (fixed coordinate, value, cells as pairs of the two free coordinates)."""
    X = states(n)
    pts = [X[i] for i in S]
    out = []
    for i in range(n):
        for v in range(7):
            cells = [tuple(x[j] for j in range(n) if j != i) for x in pts if x[i] == v]
            if cells:
                out.append((i, v, cells))
    return out


# ------------------------------------------------------------------------------------------- float tools
A7 = np.zeros((7, 7))
for _i in range(7):
    A7[_i, (_i + 1) % 7] = A7[_i, (_i - 1) % 7] = 1.0


def Wfloat(s, n):
    W1 = np.eye(7) + s * A7
    out = W1
    for _ in range(n - 1):
        out = np.kron(out, W1)
    return out


def dWfloat(s, n):
    """d/ds of W_s^{(x)n} (product rule)."""
    W1 = np.eye(7) + s * A7
    total = np.zeros((7 ** n, 7 ** n))
    for k in range(n):
        out = None
        for j in range(n):
            f = A7 if j == k else W1
            out = f if out is None else np.kron(out, f)
        total += out
    return total


def kkt_float(W, S):
    S = np.array(sorted(S))
    z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
    m = 1.0 / z.sum()
    p = np.zeros(W.shape[0])
    p[S] = z * m
    return p, m


def active_set(W, S, tol_w=1e-13, tol_s=1e-12, maxit=2000):
    """drop the most negative weight / add the most negative slack until KKT; returns (p, m, S) or None."""
    S = set(int(i) for i in S)
    for _ in range(maxit):
        p, m = kkt_float(W, S)
        idx = np.array(sorted(S))
        if p[idx].min() < -tol_w:
            S.discard(int(idx[np.argmin(p[idx])]))
            continue
        sl = W @ p - m
        sl[idx] = np.inf
        if sl.min() < -tol_s:
            S.add(int(np.argmin(sl)))
            continue
        return p, m, tuple(sorted(S))
    return None


def is_pd_float(M):
    try:
        np.linalg.cholesky(M)
        return True
    except np.linalg.LinAlgError:
        return False


def descend_monotone(W, q, rng, tol=1e-13, maxit=5000):
    """Monotone primal active-set method for min p^T W p on the simplex (nonconvex QP), started at a feasible q.
    Working face F = supp(q).  Each step strictly decreases f or changes F:
      * W indefinite on T_F: move along a negative-curvature direction (random combination, sign with g.v <= 0) to the
        boundary and drop the coordinate that hits 0;
      * W PD on T_F, face critical point p_F >= 0: jump to p_F; if some outside slack < 0 add the most negative state;
      * W PD on T_F, p_F has a negative entry: move toward p_F until a coordinate hits 0 and drop it.
    Returns (p, m, support) at a point with W_FF PD on T_F, p_F > 0 and all slacks >= -tol."""
    N = W.shape[0]
    q = q.copy()
    F = set(int(i) for i in np.flatnonzero(q > 0))
    for _ in range(maxit):
        idx = np.array(sorted(F))
        k = len(idx)
        WF = W[np.ix_(idx, idx)]
        qF = q[idx]
        if k == 1:
            lam = 1.0
        else:
            Q1, _ = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))
            H = Q1[:, 1:].T @ WF @ Q1[:, 1:]
            ev, vec = np.linalg.eigh(H)
            lam = ev[0]
        if lam <= 1e-12:
            neg = vec[:, ev < -1e-12] if (ev < -1e-12).any() else vec[:, :1]
            v = Q1[:, 1:] @ (neg @ rng.normal(size=neg.shape[1]))
            g = 2 * WF @ qF
            if g @ v > 0 or (abs(g @ v) < 1e-15 and rng.random() < 0.5):
                v = -v
            with np.errstate(divide='ignore', invalid='ignore'):
                ratio = np.where(v < -1e-15, qF / -v, np.inf)
            j = int(np.argmin(ratio))
            t = ratio[j]
            if not np.isfinite(t):
                return None
            qF = qF + t * v
            qF[j] = 0.0
            q[idx] = np.maximum(qF, 0.0)
            F.discard(int(idx[j]))
            continue
        z = np.linalg.solve(WF, np.ones(k))
        pF = z / z.sum()
        if pF.min() >= -tol:
            q[:] = 0.0
            q[idx] = np.maximum(pF, 0.0)
            m = 1.0 / z.sum()
            sl = W @ q - m
            sl[idx] = np.inf
            y = int(np.argmin(sl))
            if sl[y] < -tol:
                F.add(y)
                # take a small step into y along e_y - q (first-order decrease) so that y has positive weight
                d = -q.copy()
                d[y] += 1.0
                a = (d @ W @ d)
                b = 2 * (d @ (W @ q))
                tstar = min(1.0, -b / (2 * a)) if a > 0 else 1.0
                tstar = max(min(tstar, 1.0), 1e-9)
                q = q + tstar * d
                continue
            return q, m, tuple(sorted(F))
        d = pF - qF
        with np.errstate(divide='ignore', invalid='ignore'):
            ratio = np.where(d < -1e-15, qF / -d, np.inf)
        j = int(np.argmin(ratio))
        t = min(1.0, ratio[j])
        qF = qF + t * d
        qF[j] = 0.0
        q[idx] = np.maximum(qF, 0.0)
        F.discard(int(idx[j]))
    return None


def replicator_min(W, p, iters=200000, tol=1e-15):
    """local minimisation of p^T W p on the simplex by replicator dynamics on B = 2J - W (W entries <= 1)."""
    B = 2.0 - W
    p = p.copy()
    for it in range(iters):
        Bp = B @ p
        val = p @ Bp
        q = p * Bp / val
        if np.abs(q - p).max() < tol:
            p = q
            break
        p = q
    return p


def c1_float(p, W, n, X=None):
    """C1 = 2 Var_p(h) + E - Var_q(r) (definitions of W4_C1N3 section 1), float."""
    X = X if X is not None else states(n)
    S = np.flatnonzero(p > 0)
    ps = p[S]
    WS = W[np.ix_(S, S)]
    m = ps @ WS @ ps
    A = np.zeros((len(S), len(S)))
    for a, i in enumerate(S):
        for b, j in enumerate(S):
            c = adj_count(X[i], X[j])
            A[a, b] = 0 if c is None else c
    q = np.outer(ps, ps) * WS / m
    h = (q * A).sum(axis=1) / ps
    E = (q * A).sum()
    Vh = (ps * (h - E) ** 2).sum()
    r = A - h[:, None] - h[None, :] + E
    Vr = (q * r * r).sum()
    return 2 * Vh + E - Vr


def canon(S, n):
    """canonical form of a support of Z7^n under the full symmetry group (coordinate permutations x dihedral maps
    x -> e*x + c on each coordinate): lexicographically smallest sorted tuple of state tuples."""
    X = states(n)
    pts = [X[i] for i in S]
    best = None
    maps = [(e, c) for e in (1, -1) for c in range(7)]
    for perm in itertools.permutations(range(n)):
        permuted = [tuple(x[j] for j in perm) for x in pts]
        for combo in itertools.product(maps, repeat=n):
            img = tuple(sorted(tuple((e * x[j] + c) % 7 for j, (e, c) in enumerate(combo)) for x in permuted))
            if best is None or img < best:
                best = img
    return best
