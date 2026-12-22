"""Projected-gradient / active-set KKT polishing helpers for p^T W_s^{tensor n} p on the simplex."""
import numpy as np, math
from entropy_lib import tensor_W, W1_float, states

def project_simplex(v):
    v = np.asarray(v, dtype=float)
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    ind = np.arange(1, len(v) + 1)
    cond = u - (css - 1.0) / ind > 0
    rho = ind[cond][-1]
    theta = (css[cond][-1] - 1.0) / rho
    return np.maximum(v - theta, 0.0)

def W_sym(s, n):
    return tensor_W(s, n)

def energy(W, p):
    return float(p @ (W @ p))

def projected_gradient(W, p0, iters=20000, tol=1e-16, step=None):
    """Monotone FISTA (restart when objective increases) for p^T W p on the simplex."""
    n = W.shape[0]
    if step is None:
        # gradient is 2 W p; descent step bound 1/L with L = spectral norm of W
        L = float(np.max(np.abs(np.linalg.eigvalsh(W))))
        step = 1.0 / max(L, 1e-12)
    p = project_simplex(p0)
    y = p.copy()
    t = 1.0
    f = energy(W, p)
    for k in range(iters):
        gy = W @ y
        pn = project_simplex(y - step * gy)
        fn = energy(W, pn)
        if fn > f + 1e-18:
            # restart momentum at current p
            y = p.copy(); t = 1.0
            pn = project_simplex(p - step * (W @ p))
            fn = energy(W, pn)
            if fn > f:
                # fall back to tiny gradient step; stop if no progress
                break
        tn = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t * t))
        y = pn + ((t - 1.0) / tn) * (pn - p)
        y = project_simplex(y)
        t = tn
        if abs(f - fn) <= tol * max(1.0, abs(f)) and k > 50:
            p = pn; f = fn
            break
        p = pn; f = fn
    return p, f

def polish_kkt(W, p, tol=1e-11, max_rounds=100, drop_tol=1e-13):
    """Active-set polish of a numerical point to a KKT point of the simplex QP.
    Returns (support list, p_full, m, on_res, min_off_slack, ok_kkt, log)."""
    N = W.shape[0]
    p = np.asarray(p, float)
    S = set(np.where(p > max(drop_tol, 1e-10))[0].tolist())
    log = []
    for rnd in range(max_rounds):
        Slist = sorted(S)
        if not Slist:
            Slist = [int(np.argmin(np.diag(W)))]
        k = len(Slist)
        Wss = W[np.ix_(Slist, Slist)]
        A = np.zeros((k + 1, k + 1)); b = np.zeros(k + 1)
        A[:k, :k] = Wss; A[:k, k] = -1.0; A[k, :k] = 1.0; b[k] = 1.0
        try:
            sol = np.linalg.solve(A, b)
        except np.linalg.LinAlgError:
            sol = np.linalg.lstsq(A, b, rcond=None)[0]
        pS = sol[:k]; m = float(sol[k])
        # if nonpositive weights, drop the most negative and retry
        if pS.min() <= 0:
            j = int(np.argmin(pS))
            dropped = Slist[j]
            S.discard(dropped)
            log.append(('drop', dropped, float(pS[j])))
            continue
        pfull = np.zeros(N); pfull[Slist] = pS
        Wp = W @ pfull
        on = float(np.max(np.abs(Wp[Slist] - m)))
        outside = [i for i in range(N) if i not in S]
        slacks = Wp[outside] - m if outside else np.array([np.inf])
        min_slack = float(slacks.min()) if outside else float('inf')
        if min_slack < -tol:
            # add most violating state
            j = int(np.argmin(slacks))
            add = outside[j]
            S.add(add)
            log.append(('add', add, min_slack))
            continue
        return Slist, pfull, m, on, min_slack, True, log
    return sorted(S), p, float(p @ W @ p), float('nan'), float('-inf'), False, log

def tangent_hessian_min(W, p, support=None, thresh=1e-12):
    """min eigenvalue of W_SS on {v: sum v=0} and min eigenvalue of K_T."""
    p = np.asarray(p, float)
    if support is None:
        support = np.where(p > thresh)[0]
    k = len(support)
    if k < 2:
        return None, None
    Wss = W[np.ix_(support, support)]
    B = np.zeros((k, k - 1))
    for j in range(k - 1):
        B[:j + 1, j] = 1.0 / math.sqrt((j + 1) * (j + 2))
        B[j + 1, j] = -(j + 1) / math.sqrt((j + 1) * (j + 2))
    lam_W = float(np.linalg.eigvalsh(B.T @ Wss @ B)[0])
    ps = p[support]
    m = float(p @ W @ p)
    Ssym = np.sqrt(ps)[:, None] * Wss * np.sqrt(ps)[None, :] / m
    lam_K = np.linalg.eigvalsh(Ssym)
    return lam_W, float(lam_K[0]), float(lam_K[1]) if k >= 2 else None
