"""HUNTER x TIME seat: float64 tools for n = 3 (written for this seat; the search moves are adapted from
../../../2026-12-18_spc-proof-blackboard/checks/hunter/hunt.py and hlib.py, the conventions from
../../../2026-12-18_golden-convergents/checks/golden_n3.py).

States x = (x1, x2, x3) in Z7^3 are indexed 49*x1 + 7*x2 + x3.  W = (I + sA(C7))^{(x)3}; W_xy = s^a(x,y) when every
coordinate differs by 0 or +-1 (a = number of +-1 coordinates), else 0.
KKT point on S: W_SS z = 1, p = z / sum z, m = 1 / sum z, slacks (Wp)_y - m >= 0 off S.
C1 = 2 V_h + E - Var_r with q = p_x p_y W_xy / m, h = E_q[a | X], E = E_q[a], V_h = Var_p(h), r = a - h(X) - h(Y) + E.
R = 4 V_h - 2 <u, K u>_p, D_o = E_q[a(a-1)] - E^2, C1 = R - D_o (theory-1); Theta = 2 V_h - (Var_q(a) - E).
lamT = lambda_min of K_T (K restricted to the p-mean-zero subspace); strict local minimiser iff lamT > 0 and all
outside slacks > 0 (TMP-6 / hunter-6).
"""
import itertools

import numpy as np

N = 343
STATES = list(itertools.product(range(7), repeat=3))
A7 = np.zeros((7, 7))
for _i in range(7):
    A7[_i, (_i + 1) % 7] = A7[_i, (_i - 1) % 7] = 1
ONES7 = np.ones((7, 7))
I7 = np.eye(7)


def idx(x):
    return 49 * x[0] + 7 * x[1] + x[2]


def W1(s):
    return I7 + s * A7


def W3(s):
    w = W1(s)
    return np.kron(np.kron(w, w), w)


# a(x, y) on the W-support (0 elsewhere); per-coordinate adjacency indicators
ADJK = []
for _k in range(3):
    _M = np.ones((1, 1))
    for _j in range(3):
        _M = np.kron(_M, A7 if _j == _k else (A7 + I7))
    ADJK.append(_M)
ADJ = ADJK[0] + ADJK[1] + ADJK[2]
COMPAT = np.kron(np.kron(A7 + I7, A7 + I7), A7 + I7) > 0      # W_xy != 0


def W3_deriv(s):
    """dW/ds (entrywise a s^(a-1))."""
    with np.errstate(divide='ignore', invalid='ignore'):
        D = np.where(COMPAT & (ADJ > 0), ADJ * s ** (ADJ - 1), 0.0)
    return D


def kkt(W, S, maxit=600, tol_neg=1e-13, tol_slack=1e-12):
    """Active-set KKT solve started from support S.  Returns (p, m, support tuple, slack vector) or None."""
    S = set(int(i) for i in S)
    n = len(W)
    for _ in range(maxit):
        if not S:
            return None
        ix = np.array(sorted(S))
        try:
            z = np.linalg.solve(W[np.ix_(ix, ix)], np.ones(len(ix)))
        except np.linalg.LinAlgError:
            return None
        tot = z.sum()
        if not np.isfinite(tot) or tot <= 0:
            return None
        ps = z / tot
        if ps.min() < -tol_neg:
            S.discard(int(ix[np.argmin(ps)]))
            continue
        p = np.zeros(n)
        p[ix] = np.maximum(ps, 0)
        m = 1 / tot
        sl = W @ p - m
        sl[ix] = np.inf
        if sl.min() < -tol_slack:
            S.add(int(np.argmin(sl)))
            continue
        return p, m, tuple(ix.tolist()), sl
    return None


def solve_support(W, S):
    """Exact-support KKT (no active set): returns (p, m, slack) or None if the system is singular / sum z <= 0."""
    ix = np.array(sorted(S))
    try:
        z = np.linalg.solve(W[np.ix_(ix, ix)], np.ones(len(ix)))
    except np.linalg.LinAlgError:
        return None
    tot = z.sum()
    if tot <= 0:
        return None
    p = np.zeros(len(W))
    p[ix] = z / tot
    m = 1 / tot
    sl = W @ p - m
    sl[ix] = np.inf
    return p, m, sl


def lam_T(W, p):
    S = np.flatnonzero(p > 0)
    if len(S) < 2:
        return np.inf
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def stats(W, p, full=True):
    S = np.flatnonzero(p > 0)
    ps, Ws = p[S], W[np.ix_(S, S)]
    a = ADJ[np.ix_(S, S)]
    m = float(ps @ Ws @ ps)
    Q = np.outer(ps, ps) * Ws / m
    E = float((Q * a).sum())
    h = (Ws * a) @ ps / m
    u = h - E
    Vh = float((ps * u * u).sum())
    r = a - h[:, None] - h[None, :] + E
    Vr = float((Q * r * r).sum())
    C1 = 2 * Vh + E - Vr
    out = {'m': m, 'C1': C1, 'E': E, 'Vh': Vh, 'k': int(len(S))}
    if full:
        Kuu = float((ps * u * ((Ws * ps[None, :] / m) @ u)).sum())
        L2 = float((Q * a * (a - 1)).sum())
        out.update({'R': 4 * Vh - 2 * Kuu, 'D_o': L2 - E * E, 'Theta': 2 * Vh - ((Q * a * a).sum() - E * E - E),
                    'q111': float((Q * (a == 3)).sum()), 'lamT': lam_T(W, p)})
        out['y'] = (out['D_o']) / (2 * Vh) if Vh > 0 else float('nan')
    return out


def c1_only(W, p):
    S = np.flatnonzero(p > 0)
    ps, Ws = p[S], W[np.ix_(S, S)]
    a = ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    E = (Q * a).sum()
    h = (Ws * a) @ ps / m
    r = a - h[:, None] - h[None, :] + E
    return float(2 * (ps * (h - E) ** 2).sum() + E - (Q * r * r).sum())


# ------------------------------------------------------------------------------------------------ n = 1, n = 2
def m1_exact_float(s):
    W = W1(s)
    best = (np.inf, None)
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            ix = list(S)
            try:
                z = np.linalg.solve(W[np.ix_(ix, ix)], np.ones(r))
            except np.linalg.LinAlgError:
                continue
            if (z <= 0).any():
                continue
            p = np.zeros(7)
            p[ix] = z / z.sum()
            if (W @ p >= 1 / z.sum() - 1e-14).all() and 1 / z.sum() < best[0]:
                best = (1 / z.sum(), S)
    return best


S20 = (0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45)
S21 = S20 + (48,)


def m2_best(s, extra=(), rng=None, starts=0):
    """Best-known n = 2 value: active set from S20, S21 and extra supports (+ optional FISTA multistart)."""
    W = np.kron(W1(s), W1(s))
    best = (np.inf, None)
    cands = [S20, S21] + list(extra)
    if starts and rng is not None:
        P = rng.dirichlet(np.full(49, 0.3), starts)
        P = fista(W, P, 2500, 2 * (1 + 2 * s) ** 2)
        cands += [tuple(np.flatnonzero(x > 1e-9).tolist()) for x in P]
    seen = set()
    for S in cands:
        r = kkt(W, S)
        if r is None or r[2] in seen:
            continue
        seen.add(r[2])
        if lam_T(W, r[0]) > 1e-10 and r[1] < best[0]:
            best = (r[1], r[2])
    return best


# ------------------------------------------------------------------------------------------------ descent helpers
def proj_simplex_rows(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(W, P, iters, L=None):
    if L is None:
        L = 2 * np.abs(W).sum(1).max()
    x, y, t = P.copy(), P.copy(), np.ones(len(P))
    fx = ((x @ W) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj_simplex_rows(y - (2 / L) * (y @ W))
        fn = ((xn @ W) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x


# ------------------------------------------------------------------------------------------------ time / window tools
def fibre_runs(S):
    """For each coordinate i: list of run lengths (7 = full fibre) over all fibres of S."""
    Sset = set(int(v) for v in S)
    out = []
    for i in range(3):
        runs = []
        others = [j for j in range(3) if j != i]
        for c in itertools.product(range(7), repeat=2):
            fib = []
            for v in range(7):
                x = [0, 0, 0]
                x[i] = v
                x[others[0]], x[others[1]] = c
                if idx(x) in Sset:
                    fib.append(v)
            if not fib:
                continue
            if len(fib) == 7:
                runs.append(7)
                continue
            fs = set(fib)
            start = [v for v in fib if (v - 1) % 7 not in fs]
            for st in start:
                L = 0
                while (st + L) % 7 in fs:
                    L += 1
                runs.append(L)
        out.append(runs)
    return out


def components(S):
    """King components of S (graph x ~ y iff W_xy != 0, x != y)."""
    S = sorted(int(v) for v in S)
    pos = {v: i for i, v in enumerate(S)}
    seen, comps = set(), []
    for v in S:
        if v in seen:
            continue
        stack, comp = [v], []
        seen.add(v)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in np.flatnonzero(COMPAT[x]):
                y = int(y)
                if y in pos and y not in seen:
                    seen.add(y)
                    stack.append(y)
        comps.append(sorted(comp))
    return comps


def lam_min_W(s, C):
    w = W3(s)[np.ix_(C, C)]
    return float(np.linalg.eigvalsh(w)[0])


def pd_threshold(C, lo, hi=1.0, tol=1e-13):
    """Smallest s in (lo, hi] with lambda_min(W_CC(s)) <= 0, by scanning then bisection (None if PD on (lo, hi])."""
    C = list(C)
    if len(C) == 1:
        return None
    grid = np.linspace(lo, hi, 401)
    prev = lo
    for g in grid[1:]:
        if lam_min_W(g, C) <= 0:
            a, b = prev, g
            while b - a > tol:
                c = (a + b) / 2
                if lam_min_W(c, C) <= 0:
                    b = c
                else:
                    a = c
            return (a + b) / 2
        prev = g
    return None


def null_vector(s, C):
    w = W3(s)[np.ix_(C, C)]
    ev, V = np.linalg.eigh(w)
    return ev[0], V[:, 0]
