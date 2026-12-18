#!/usr/bin/env python3
"""bclib: helpers for the basecases x corner seat. Own code, written from the definitions; it imports nothing
from the parent campaigns.

Problem.  W_s = I + s A(C_N) on Z_N, W = W_s^{tensor n} on Z_N^n (state index = digits base N, first coordinate most
significant), m_n(s) = min over the simplex of p^T W p.

C1 (WAVE4/W4_C1N3 section 1; same as golden-convergents/checks/golden_n3.py):
  q(x,y) = p_x p_y W_xy / m, a(x,y) = number of coordinates i with x_i ~ y_i (adjacent in C_N),
  h(x) = E_q[a | X = x], E = E_q[a], V_h = Var_p(h), r = a - h(X) - h(Y) + E,
  C1 = 2 V_h + E - E_q[r^2],  Theta = 2 V_h - (Var_q(a) - E).
K_T = diag(sqrt p) W_SS diag(sqrt p) / m restricted to the complement of sqrt(p); lambda_min(K_T) is the
"K_T margin".  At a KKT point, inertia(W_SS) = (1,0,0) + inertia(K_T) (lens TMP-6/G-7), so W_SS > 0 iff K_T > 0.

Exact certificates (rational s = a/b).  M1 = b I + a A(C_N) is an integer matrix and M = M1^{tensor n} = b^n W.
On a support S: Bareiss (fraction-free) elimination of [M_SS | 1] without pivoting gives the leading principal
minors of M_SS as pivots, so W_SS > 0 iff all pivots > 0 (Sylvester); back substitution gives z = M_SS^{-1} 1 in
Fractions, p = z / sum z, m = 1 / (b^n sum z).  A point is certified as a strict local minimiser when
p > 0 on S, W_SS > 0 (all pivots > 0) and every outside slack (W p)_y - m > 0 (lens TMP-6/G-7).
"""
import itertools
from fractions import Fraction as Fr

import numpy as np


# ----------------------------------------------------------------------------------------------------------------
# structure of Z_N^n
# ----------------------------------------------------------------------------------------------------------------
class Cyc:
    """C_N^{boxtimes n}: digits, neighbour lists (confusable pairs, self included), adjacency counts."""

    def __init__(self, N, n):
        self.N, self.n, self.D = N, n, N ** n
        self.dig = np.array(np.unravel_index(np.arange(self.D), (N,) * n)).T.astype(np.int64)
        self.pw = N ** np.arange(n - 1, -1, -1)
        A = np.zeros((N, N))
        for i in range(N):
            A[i, (i + 1) % N] = A[i, (i - 1) % N] = 1
        self.A1 = A
        # neighbour offsets in each coordinate: 0 (equal), +1, -1
        offs = list(itertools.product((0, 1, -1), repeat=n))
        self.offs = np.array(offs, dtype=np.int64)                     # 3^n x n
        self.offa = np.abs(self.offs).sum(axis=1)                       # number of adjacent coordinates
        nb = (self.dig[:, None, :] + self.offs[None, :, :]) % N        # D x 3^n x n
        self.nbr = (nb * self.pw).sum(axis=2)                           # D x 3^n neighbour state indices

    def idx(self, digits):
        return int(np.dot(np.asarray(digits) % self.N, self.pw))

    # ---- float ----
    def W1(self, s):
        return np.eye(self.N) + s * self.A1

    def Wp(self, P, s):
        """Apply W = W1^{tensor n} to each row of P (B x D) without forming W."""
        W1 = self.W1(s)
        T = P.reshape((len(P),) + (self.N,) * self.n)
        for ax in range(1, self.n + 1):
            T = np.moveaxis(np.tensordot(T, W1, axes=([ax], [0])), -1, ax)
        return T.reshape(len(P), self.D)

    def block(self, idx, s):
        """W restricted to idx (float)."""
        W1 = self.W1(s)
        d = self.dig[idx]
        out = np.ones((len(idx), len(idx)))
        for k in range(self.n):
            out *= W1[d[:, k][:, None], d[:, k][None, :]]
        return out

    def adjcount(self, idx):
        """a(x,y) = number of adjacent coordinates, on idx x idx (0 where not confusable is irrelevant)."""
        d = self.dig[idx]
        out = np.zeros((len(idx), len(idx)))
        for k in range(self.n):
            dd = (d[:, k][:, None] - d[:, k][None, :]) % self.N
            out += ((dd == 1) | (dd == self.N - 1))
        return out

    def Wfull(self, s):
        W1 = self.W1(s)
        out = W1
        for _ in range(self.n - 1):
            out = np.kron(out, W1)
        return out


# ----------------------------------------------------------------------------------------------------------------
# float KKT machinery
# ----------------------------------------------------------------------------------------------------------------
def proj_simplex(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(G, P, s, iters):
    """FISTA with function-value restart on min p^T W p over the simplex, batched (rows of P)."""
    L = 2 * (1 + 2 * s) ** G.n
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = (G.Wp(x, s) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj_simplex(y - (2 / L) * G.Wp(y, s))
        fn = (G.Wp(xn, s) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x, fx


def kkt_refine(G, s, S0, maxit=4000, Wfull=None):
    """Active-set KKT solve started from support S0: drop the most negative weight, add the most violated slack.
    Returns (p_full, m, support tuple, slacks_full) or None."""
    S = set(int(i) for i in S0)
    for _ in range(maxit):
        if not S:
            return None
        idx = np.array(sorted(S))
        try:
            z = np.linalg.solve(G.block(idx, s), np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        if z.sum() <= 0:
            return None
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -1e-13:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(G.D)
        full[idx] = np.maximum(ps, 0)
        sl = (G.Wp(full[None, :], s)[0] if Wfull is None else Wfull @ full) - m
        sl[idx] = np.inf
        if sl.min() < -1e-12:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist()), sl
    return None


def lam_KT(G, s, p):
    """Smallest eigenvalue of K_T (float), and the full spectrum."""
    S = np.flatnonzero(p > 0)
    if len(S) == 1:
        return np.inf, np.array([])
    sq = np.sqrt(p[S])
    Wss = G.block(S, s)
    M = sq[:, None] * Wss * sq[None, :] / (p[S] @ Wss @ p[S])
    Q = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))[0]
    ev = np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])
    return float(ev[0]), ev


def c1_float(G, s, p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], G.block(S, s), G.adjcount(S)
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    C1 = 2 * Vh + E - (Q * R * R).sum()
    VarA = (Q * As * As).sum() - E * E
    return dict(C1=float(C1), Theta=float(2 * Vh - (VarA - E)), E=float(E), Vh=float(Vh))


# ----------------------------------------------------------------------------------------------------------------
# exact certification
# ----------------------------------------------------------------------------------------------------------------
def int_M1(N, a, b):
    M = [[0] * N for _ in range(N)]
    for i in range(N):
        M[i][i] = b
        M[i][(i + 1) % N] = a
        M[i][(i - 1) % N] = a
    return M


def bareiss_solve(Mi):
    """Mi: square list of python ints, symmetric. Fraction-free elimination of [Mi | 1] without pivoting.
    Returns (pivots, z) where pivots[k] = det of the leading (k+1)x(k+1) minor, z = Mi^{-1} 1 as Fractions
    (None if a zero pivot occurs)."""
    k = len(Mi)
    A = [list(r) + [1] for r in Mi]
    prev = 1
    piv = []
    for c in range(k):
        pc = A[c][c]
        if pc == 0:
            piv.append(0)
            return piv, None
        piv.append(pc)
        Ac = A[c]
        for r in range(c + 1, k):
            Ar = A[r]
            f = Ar[c]
            if f == 0:
                for j in range(c + 1, k + 1):
                    Ar[j] = (Ar[j] * pc) // prev
            else:
                for j in range(c + 1, k + 1):
                    Ar[j] = (Ar[j] * pc - f * Ac[j]) // prev
            Ar[c] = 0
        prev = pc
    z = [Fr(0)] * k
    for r in range(k - 1, -1, -1):
        acc = Fr(A[r][k])
        Ar = A[r]
        for j in range(r + 1, k):
            if Ar[j]:
                acc -= Ar[j] * z[j]
        z[r] = acc / Ar[r]
    return piv, z


def frac_solve(Mi, rhs):
    """Generic exact solve with pivoting (Fractions); returns None if singular."""
    k = len(Mi)
    T = [[Fr(v) for v in row] + [Fr(r)] for row, r in zip(Mi, rhs)]
    for c in range(k):
        pr = next((r for r in range(c, k) if T[r][c] != 0), None)
        if pr is None:
            return None
        T[c], T[pr] = T[pr], T[c]
        inv = 1 / T[c][c]
        T[c] = [v * inv for v in T[c]]
        for r in range(k):
            if r != c and T[r][c] != 0:
                f = T[r][c]
                T[r] = [x - f * y for x, y in zip(T[r], T[c])]
    return [T[i][k] for i in range(k)]


class Exact:
    """Exact arithmetic for C_N^n at s = a/b."""

    def __init__(self, G, s_frac):
        self.G = G
        self.s = Fr(s_frac)
        self.a, self.b = self.s.numerator, self.s.denominator
        self.M1 = int_M1(G.N, self.a, self.b)
        self.bn = self.b ** G.n

    def Mentry(self, x, y):
        dx, dy = self.G.dig[x], self.G.dig[y]
        v = 1
        for k in range(self.G.n):
            v *= self.M1[int(dx[k])][int(dy[k])]
            if v == 0:
                return 0
        return v

    def MSS(self, S):
        return [[self.Mentry(x, y) for y in S] for x in S]

    def solve(self, S):
        S = list(S)
        piv, z = bareiss_solve(self.MSS(S))
        pd = all(v > 0 for v in piv) and len(piv) == len(S)
        if z is None:
            z = frac_solve(self.MSS(S), [1] * len(S))
            if z is None:
                return None
        sig = sum(z)
        p = {x: zi / sig for x, zi in zip(S, z)}
        m = Fr(1) / (sig * self.bn)
        return dict(p=p, m=m, pd=pd, pivots_positive=pd)

    def Wp_at(self, p, y):
        """(W p)_y exactly."""
        tot = Fr(0)
        for x in self.G.nbr[y]:
            x = int(x)
            if x in p:
                tot += self.Mentry(y, x) * p[x]
        return tot / self.bn

    def certify(self, S, need_all_slacks=True):
        """Exact KKT certificate of a strict local minimiser on support S."""
        r = self.solve(S)
        if r is None:
            return dict(ok=False, reason='singular')
        p, m = r['p'], r['m']
        minw = min(p.values())
        on = all(self.Wp_at(p, x) == m for x in p)
        sl_min, sl_arg, nzero = None, None, 0
        if need_all_slacks:
            cand = set()
            for x in p:
                for y in self.G.nbr[x]:
                    y = int(y)
                    if y not in p:
                        cand.add(y)
            # states not confusable with any support state have (Wp)_y = 0 < m: impossible at a minimiser,
            # so they must be absent; check it
            far = self.G.D - len(p) - len(cand)
            for y in cand:
                v = self.Wp_at(p, y) - m
                if v == 0:
                    nzero += 1
                if sl_min is None or v < sl_min:
                    sl_min, sl_arg = v, y
            if far > 0:
                sl_min, sl_arg = -m, -1
        ok = minw > 0 and on and r['pd'] and (sl_min is None or sl_min > 0)
        return dict(ok=ok, p=p, m=m, min_weight=minw, kkt_on_support=on, WSS_pd=r['pd'], min_slack=sl_min,
                    min_slack_state=sl_arg, zero_slacks=nzero, support=len(p))

    def stats(self, p, m):
        """C1, Theta, E, V_h, q(all-adjacent) exactly."""
        G = self.G
        S = list(p)
        h = {}
        for x in S:
            acc = Fr(0)
            for j, y in enumerate(G.nbr[x]):
                y = int(y)
                if y in p:
                    a = int(G.offa[j])
                    if a:
                        acc += p[y] * self.Mentry(x, y) * a
            h[x] = acc / (self.bn * m)
        E = sum(p[x] * h[x] for x in S)
        Vh = sum(p[x] * (h[x] - E) ** 2 for x in S)
        Ea2 = Vr = dh = qall = Fr(0)
        for x in S:
            for j, y in enumerate(G.nbr[x]):
                y = int(y)
                if y in p:
                    a = int(G.offa[j])
                    q = p[x] * p[y] * self.Mentry(x, y) / (self.bn * m)
                    Ea2 += q * a * a
                    r = a - h[x] - h[y] + E
                    Vr += q * r * r
                    dh += q * (h[x] - h[y]) ** 2
                    if a == G.n:
                        qall += q
        VarA = Ea2 - E * E
        C1 = 2 * Vh + E - Vr
        Theta = 2 * Vh - (VarA - E)
        assert C1 == Theta + dh, 'identity C1 = Theta + E_q[(h(X)-h(Y))^2] failed'
        return dict(C1=C1, Theta=Theta, E=E, Vh=Vh, VarA=VarA, q_all=qall)


def full_from_exact(G, p):
    v = np.zeros(G.D)
    for x, w in p.items():
        v[x] = float(w)
    return v


# ----------------------------------------------------------------------------------------------------------------
# symmetry (n = 2): (D_N x D_N) x swap
# ----------------------------------------------------------------------------------------------------------------
def sym_perms_n2(N):
    d = []
    for r in range(N):
        for sg in (1, -1):
            d.append(np.array([(sg * x + r) % N for x in range(N)]))
    perms = []
    for g1 in d:
        for g2 in d:
            for sw in (False, True):
                pm = np.empty(N * N, dtype=np.int64)
                for x1 in range(N):
                    for x2 in range(N):
                        y1, y2 = g1[x1], g2[x2]
                        if sw:
                            y1, y2 = y2, y1
                        pm[N * x1 + x2] = N * y1 + y2
                perms.append(pm)
    return np.array(perms)


def canon(perms, sup):
    arr = np.sort(perms[:, list(sup)], axis=1)
    return min(map(tuple, arr.tolist()))
