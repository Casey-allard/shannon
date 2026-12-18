"""Shared float64 numerics for the hunter seat (SPC counterexample hunt, n = 3).

Definitions follow WAVE4/W4_C1N3.md section 1 (as restated in the blackboard brief):
W_s = I + s A(C7), W = W_s^{(x)n}; KKT point p on support S: (Wp)_x = m on S, >= m off S;
q = p_x p_y W_xy / m, a(x,y) = #coords with x_i ~ y_i, h = E_q[a|X], E = E_q[a], V_h = Var_p(h),
r = a - h(X) - h(Y) + E, Var_r = E_q[r^2], C1 = 2 V_h + E - Var_r.
Strict local minimiser: strict complementarity and K_T positive definite; K_T > 0 is equivalent to W_SS > 0 when
1^T W_SS^{-1} 1 = 1/m > 0 (bordered-inertia identity), which the exact verifier checks independently.
"""
import itertools

import numpy as np

A7 = np.zeros((7, 7))
for _i in range(7):
    A7[_i, (_i + 1) % 7] = A7[_i, (_i - 1) % 7] = 1
ONES7 = np.ones((7, 7))


def w1(s):
    return np.eye(7) + s * A7


def wn(s, n):
    out = w1(s)
    for _ in range(n - 1):
        out = np.kron(out, w1(s))
    return out


def adjn(n):
    tot = np.zeros((7 ** n, 7 ** n))
    for k in range(n):
        M = np.ones((1, 1))
        for j in range(n):
            M = np.kron(M, A7 if j == k else ONES7)
        tot += M
    return tot


def kkt(W, S, maxit=400, tol_neg=1e-13, tol_slack=1e-12):
    """Active-set KKT solve started from support S. Returns (p_full, m, support_tuple, slack) or None."""
    S = set(int(i) for i in S)
    N = len(W)
    for _ in range(maxit):
        if not S:
            return None
        idx = np.array(sorted(S))
        try:
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        tot = z.sum()
        if not np.isfinite(tot) or tot <= 0:
            return None
        ps, m = z / tot, 1 / tot
        if ps.min() < -tol_neg:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        full = np.zeros(N)
        full[idx] = np.maximum(ps, 0)
        sl = W @ full - m
        sl[idx] = np.inf
        if sl.min() < -tol_slack:
            S.add(int(np.argmin(sl)))
            continue
        return full, m, tuple(idx.tolist()), sl
    return None


def c1_stats(W, ADJ, p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    Vr = (Q * R * R).sum()
    VarA = (Q * As * As).sum() - E * E
    return {'m': float(m), 'E': float(E), 'Vh': float(Vh), 'Var_r': float(Vr), 'VarA': float(VarA),
            'C1': float(2 * Vh + E - Vr), 'Theta': float(2 * Vh - (VarA - E))}


def c1(W, ADJ, p):
    S = np.flatnonzero(p > 0)
    ps, Ws, As = p[S], W[np.ix_(S, S)], ADJ[np.ix_(S, S)]
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    Vh = (ps * (h - E) ** 2).sum()
    R = As - h[:, None] - h[None, :] + E
    return float(2 * Vh + E - (Q * R * R).sum())


def lam_min(W, p):
    """lambda_min of K_T (K_xy = p_y W_xy / m restricted to E_p v = 0), as in spc_test_s.py."""
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / (p @ W @ p)
    if len(S) == 1:
        return np.inf
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    return float(np.linalg.eigvalsh(Q[:, 1:].T @ M @ Q[:, 1:])[0])


def m1_exact_float(s):
    W = w1(s)
    best, arg = np.inf, None
    for r in range(1, 8):
        for S in itertools.combinations(range(7), r):
            try:
                z = np.linalg.solve(W[np.ix_(S, S)], np.ones(r))
            except np.linalg.LinAlgError:
                continue
            if (z <= 0).any():
                continue
            p = np.zeros(7)
            p[list(S)] = z / z.sum()
            if (W @ p >= 1 / z.sum() - 1e-14).all() and 1 / z.sum() < best:
                best, arg = 1 / z.sum(), S
    return best, arg


def proj_simplex_rows(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista(W, P, iters, L):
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


S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
S21 = S20 + [48]
S62 = (3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140,
       142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278,
       280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337)
S65 = (10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139,
       140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276,
       278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337)
S87 = (9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342)
