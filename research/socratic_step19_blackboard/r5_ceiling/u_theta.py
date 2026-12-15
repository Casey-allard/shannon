"""Weighted Lovasz theta: solvers + rigorous certificate.

theta_w(G) = max <r r^T, X>  s.t. tr X = 1, X_ij = 0 (ij in E), X psd      (r = sqrt(w))
           = min lambda_max(r r^T - Y)  over symmetric Y supported on E.
Any Y supported on E gives a rigorous upper bound once lambda_max is bounded rigorously
(certify_ub: float Cholesky of tI - M plus Higham/Rump residual bound).
"""
import math, time, os
import numpy as np
import scipy.linalg as sl

U = 2.0 ** -53


def theta_cvx(w, A, solver="CLARABEL", eps=1e-9):
    """primal (on diagonal + non-edges) and dual (Y on edges) solved as two separate SDPs."""
    import cvxpy as cp
    import scipy.sparse as sp
    n = len(w)
    r = np.sqrt(np.asarray(w, float))
    C = np.outer(r, r)
    kw = dict(eps_abs=eps, eps_rel=eps, max_iters=int(os.environ.get("SCS_ITERS", "100000"))) if solver == "SCS" else {}
    # primal
    pairs = [(i, i) for i in range(n)] + [tuple(p) for p in np.argwhere(np.triu(~A, 1))]
    rows, cols, vals = [], [], []
    for k, (i, j) in enumerate(pairs):
        rows.append(i * n + j); cols.append(k); vals.append(1.0)
        if i != j:
            rows.append(j * n + i); cols.append(k); vals.append(1.0)
    Mmap = sp.csr_matrix((vals, (rows, cols)), shape=(n * n, len(pairs)))
    x = cp.Variable(len(pairs))
    X = cp.reshape(Mmap @ x, (n, n), order="C")
    obj = np.array([r[i] * r[j] * (1 if i == j else 2) for i, j in pairs])
    tr = np.array([1.0 if i == j else 0.0 for i, j in pairs])
    p = cp.Problem(cp.Maximize(obj @ x), [tr @ x == 1, X >> 0])
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")      # SCS 'inaccurate' is reported via the certified gap
        p.solve(solver=getattr(cp, solver), **kw)
    Xv = np.asarray(X.value)
    # dual: min t  s.t.  t I - C + Y psd, Y supported on edges
    ed = [tuple(e) for e in np.argwhere(np.triu(A, 1))]
    rows, cols, vals = [], [], []
    for k, (i, j) in enumerate(ed):
        rows += [i * n + j, j * n + i]; cols += [k, k]; vals += [1.0, 1.0]
    Emap = sp.csr_matrix((vals, (rows, cols)), shape=(n * n, max(1, len(ed))))
    y = cp.Variable(max(1, len(ed))); t = cp.Variable()
    Yx = cp.reshape(Emap @ y, (n, n), order="C")
    d = cp.Problem(cp.Minimize(t), [t * np.eye(n) - C + Yx >> 0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d.solve(solver=getattr(cp, solver), **kw)
    Yv = np.asarray(Yx.value)
    return p.value, d.value, Xv, Yv


def theta_admm(w, A, maxit=20000, tol=1e-9, sigma=1.0, X0=None, Y0=None, log=None, every=200,
               tmax=1e9):
    """Boundary-point / ADMM method (Povh-Rendl-Wiegele, Malick et al.) for weighted theta.
    dual variables: y0 (trace), Y (on edges); primal X.  Returns (ub_estimate, X, Y)."""
    n = len(w)
    r = np.sqrt(np.asarray(w, float))
    C = np.outer(r, r)
    E = A.copy()
    X = np.eye(n) / n if X0 is None else X0.copy()
    Z = np.zeros((n, n))
    t0 = time.time()
    best = (math.inf, None)
    for it in range(1, maxit + 1):
        CZ = C + Z
        y0 = (np.trace(CZ) + (np.trace(X) - 1.0) / sigma) / n
        Y = np.where(E, CZ + X / sigma, 0.0)
        Mm = C - Y + X / sigma          # = -(A^T y - C - X/sigma) + y0 I  (shifted)
        Mm = (Mm + Mm.T) / 2
        lam, V = np.linalg.eigh(Mm)
        # A^T y - C - X/sigma = y0 I - Mm ; its psd part = Z, X_new = sigma * (Mm - y0 I)_+
        d = lam - y0
        pos = d > 0
        Vp = V[:, pos]
        Xn = sigma * (Vp * d[pos]) @ Vp.T
        Vn = V[:, ~pos]
        Z = (Vn * (-d[~pos])) @ Vn.T
        # residuals
        pinf = abs(np.trace(Xn) - 1.0) + np.linalg.norm(Xn[E])
        dinf = np.linalg.norm(Xn - X) / sigma
        X = Xn
        if it % 10 == 0:
            if pinf > 5 * dinf:
                sigma /= 1.3
            elif dinf > 5 * pinf:
                sigma *= 1.3
        if it % every == 0 or it == maxit:
            ub = np.linalg.eigvalsh(C - Y)[-1]
            Xs = np.where(E, 0.0, X); Xs = (Xs + Xs.T) / 2
            lm = np.linalg.eigvalsh(Xs)[0]; sh = max(0.0, -lm)
            lb = (np.sum(C * Xs) + sh * np.sum(r * r)) / (np.trace(Xs) + n * sh)
            if ub < best[0]:
                best = (ub, Y.copy())
            if log:
                log(f"  it={it} sigma={sigma:.3g} pinf={pinf:.2e} dinf={dinf:.2e} lb={lb:.12f} ub={ub:.12f} gap={(ub-lb)/ub:.2e} t={time.time()-t0:.0f}s")
            if (ub - lb) / ub < tol or time.time() - t0 > tmax:
                break
    return best[0], X, best[1]


def certify_ub(w, A, Y, slack=1e-12):
    """rigorous upper bound on theta_w (w floats = exact values w_i given as python ints/Fractions
    scaled by caller) from edge-supported symmetric Y.  Returns float ub (already rounded up)."""
    n = len(w)
    Y = np.where(A, (Y + Y.T) / 2, 0.0)
    r = np.sqrt(np.asarray(w, float))
    M = np.outer(r, r) - Y
    lmax = np.linalg.eigvalsh(M)[-1]
    sumw = float(np.sum(np.asarray(w, float)))
    t = lmax * (1 + slack) + slack * sumw + 64 * U * (sumw + abs(lmax))
    S = t * np.eye(n) - M
    L = np.linalg.cholesky(S)          # raises if not PD
    gam = (n + 1) * U / (1 - (n + 1) * U)
    lf2 = float(np.sum(L * L)) * (1 + 4 * n * U)
    # perturbation of M: r_i r_j rounding (relative <= 4u) and sqrt/w rounding (relative <= 3u)
    dM = 8 * U * sumw
    dS = U * (float(np.linalg.norm(S)) * (1 + 4 * n * U))      # rounding when forming S
    margin = gam * lf2 + dM + dS
    ub = (t + margin) * (1 + 4 * U)
    return ub, lmax


def primal_lb(w, A, X):
    n = len(w)
    r = np.sqrt(np.asarray(w, float))
    Xs = np.where(A, 0.0, X); Xs = (Xs + Xs.T) / 2
    lm = np.linalg.eigvalsh(Xs)[0]; sh = max(0.0, -lm) * (1 + 1e-9) + 1e-300
    lb = (np.sum(np.outer(r, r) * Xs) + sh * np.sum(r * r)) / (np.trace(Xs) + n * sh)
    return lb


def theta_smooth(w, A, Y0=None, mus=(1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8), maxiter=3000, log=None):
    """Second, independent solver: minimise the entropic smoothing
         f_mu(Y) = mu * log tr exp((C - Y)/mu)      (>= lambda_max(C - Y), <= lambda_max + mu log n)
    over Y supported on E by L-BFGS with continuation in mu.  Returns (lambda_max, X, Y)."""
    from scipy.optimize import minimize
    n = len(w)
    r = np.sqrt(np.asarray(w, float))
    C = np.outer(r, r)
    I, J = np.nonzero(np.triu(A, 1))
    y = np.zeros(len(I)) if Y0 is None else Y0[I, J].copy()
    scale = float(np.linalg.eigvalsh(C)[-1])
    cache = {}

    def mat(y):
        M = C.copy()
        M[I, J] -= y; M[J, I] -= y
        return M

    def fg(y, mu):
        lam, V = np.linalg.eigh(mat(y))
        z = (lam - lam[-1]) / mu
        e = np.exp(z); s = e.sum()
        f = lam[-1] + mu * math.log(s)
        P = (V * (e / s)) @ V.T
        g = -2.0 * P[I, J]
        cache["P"] = P; cache["lmax"] = lam[-1]
        return f, g

    best = (math.inf, None, None)
    for mu_rel in mus:
        mu = mu_rel * scale
        res = minimize(fg, y, args=(mu,), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, maxcor=30, ftol=1e-16, gtol=1e-14))
        y = res.x
        lmax = float(np.linalg.eigvalsh(mat(y))[-1])
        if lmax < best[0]:
            Ym = np.zeros((n, n)); Ym[I, J] = y; Ym[J, I] = y
            best = (lmax, cache["P"].copy(), Ym)
        if log:
            log(f"  smooth mu={mu_rel:.0e} nit={res.nit} f={res.fun:.13f} lmax={lmax:.13f}")
    return best


def theta_bm(w, A, r=40, rho=10.0, outer=200, inner=3000, tol=1e-10, seed=0, log=None, Lam0=None, V0=None,
             tmax=1e9):
    """Third solver: Burer-Monteiro low-rank augmented Lagrangian (SDPLR-style).
       max <C, V V^T>  s.t. ||V||_F^2 = 1, (V V^T)_ij = 0 (ij in E).
    Multipliers Lam (edge-supported, symmetric) give the dual certificate Y = -Lam:
       theta <= lambda_max(C + Lam).   Returns (lmax, X=VV^T, Y)."""
    from scipy.optimize import minimize
    n = len(w)
    rr = np.sqrt(np.asarray(w, float))
    C = np.outer(rr, rr)
    E = A.astype(float)
    rng = np.random.default_rng(seed)
    V = rng.standard_normal((n, r)) * 0.01 + (rr / np.linalg.norm(rr))[:, None] / math.sqrt(r) if V0 is None else V0.copy()
    V /= np.linalg.norm(V)
    Lam = np.zeros((n, n)) if Lam0 is None else Lam0.copy()   # symmetric, on E; Lagrangian term <Lam, VV^T>
    lam0 = 0.0
    t0 = time.time()
    best = (math.inf, None, None)
    prev_inf = math.inf
    for k in range(outer):
        def fg(v):
            Vm = v.reshape(n, r)
            G = Vm @ Vm.T
            R = G * E                         # edge residuals (symmetric)
            tr = np.sum(Vm * Vm) - 1.0
            # L = -<C,G> - <Lam,G> - lam0*tr + rho/2*(tr^2 + 0.5*||R||_F^2)
            f = -np.sum(C * G) - np.sum(Lam * G) - lam0 * tr + 0.5 * rho * (tr * tr + 0.5 * np.sum(R * R))
            Mg = -C - Lam + rho * R           # d/dG of the G-terms (R term: d(0.5*sum R^2)/dG = R on E)
            g = 2.0 * Mg @ Vm + (2.0 * (-lam0 + rho * tr)) * Vm
            return f, g.ravel()
        res = minimize(fg, V.ravel(), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=inner, maxcor=20, ftol=1e-30, gtol=1e-13))
        V = res.x.reshape(n, r)
        G = V @ V.T
        R = G * E
        tr = np.sum(V * V) - 1.0
        inf = math.sqrt(tr * tr + 0.5 * np.sum(R * R))
        Lam = Lam - 0.5 * rho * R          # Lagrangian uses <Lam,G> = 2 sum_e Lam_e g_e
        lam0 = lam0 - rho * tr
        if inf > 0.5 * prev_inf and rho < 1e7:
            rho *= 1.5
        prev_inf = inf
        if k % 5 == 4 or k == outer - 1:
            lmax = float(np.linalg.eigvalsh(C + Lam)[-1])
            Xs = G * (1 - E); trs = np.trace(Xs)
            lm = float(np.linalg.eigvalsh(Xs)[0]); sh = max(0.0, -lm)
            lb = (np.sum(C * Xs) + sh * np.sum(rr * rr)) / (trs + n * sh)
            if lmax < best[0]:
                best = (lmax, G.copy(), -Lam.copy())
            if log:
                log(f"  bm k={k} rho={rho:.2e} inf={inf:.2e} obj={np.sum(C*G):.13f} lb={lb:.13f} ub={lmax:.13f} gap={(lmax-lb)/lmax:.1e} t={time.time()-t0:.0f}s")
            if (lmax - lb) / lmax < tol or time.time() - t0 > tmax:
                break
    return best


def theta_admm2(w, A, alpha=0.5, maxit=200000, tol=1e-9, sigma=1.0, log=None, every=500, tmax=1e9, state=None):
    """Boundary-point ADMM in the scaled variable Xt = D^-1 X D^-1, D = diag(r^alpha), r = sqrt(w):
       max <Ct, Xt>, <diag(a), Xt> = 1 (a = r^(2 alpha)), Xt_E = 0, Xt psd,  Ct = (r^(1+alpha))(r^(1+alpha))^T.
    Returns (ub, X (unscaled), Y (unscaled dual: theta <= lambda_max(C - Y)), state)."""
    n = len(w)
    r = np.sqrt(np.asarray(w, float))
    a = r ** (2 * alpha)
    q = r ** (1 + alpha)
    Ct = np.outer(q, q)
    C = np.outer(r, r)
    E = A
    sa2 = float(np.sum(a * a))
    if state is None:
        X = np.diag(1.0 / a) / n
        Z = np.zeros((n, n))
    else:
        X, Z, sigma = state
    t0 = time.time()
    best = (math.inf, None, None)
    da = np.diag(a)
    for it in range(1, maxit + 1):
        CZ = Ct + Z
        y0 = (float(a @ np.diag(CZ)) + (float(a @ np.diag(X)) - 1.0) / sigma) / sa2
        Y = np.where(E, CZ + X / sigma, 0.0)
        G = y0 * da + Y - Ct - X / sigma
        G = (G + G.T) / 2
        # only the negative eigenpairs are needed: X_new = sigma*G_-, Z_new = G_+ = G + G_-
        lam, Vn = sl.eigh(G, subset_by_value=(-np.inf, 0.0), driver="evr")
        Gm = (Vn * (-lam)) @ Vn.T if len(lam) else np.zeros((n, n))
        Xn = sigma * Gm
        Zn = G + Gm
        pinf = abs(float(a @ np.diag(Xn)) - 1.0) + np.linalg.norm(Xn[E])
        dinf = np.linalg.norm(Xn - X) / sigma
        X, Z = Xn, Zn
        if it % 10 == 0:
            if pinf > 5 * dinf:
                sigma /= 1.3
            elif dinf > 5 * pinf:
                sigma *= 1.3
        if it % every == 0 or it == maxit:
            s = 1.0 / np.sqrt(a)
            Yu = Y * np.outer(s, s)
            ub = float(np.linalg.eigvalsh(C - Yu)[-1])
            Xu = X * np.outer(r ** alpha, r ** alpha)
            Xs = np.where(E, 0.0, Xu); Xs = (Xs + Xs.T) / 2
            lm = float(np.linalg.eigvalsh(Xs)[0]); sh = max(0.0, -lm)
            lb = (np.sum(C * Xs) + sh * np.sum(r * r)) / (np.trace(Xs) + n * sh)
            if ub < best[0]:
                best = (ub, Xu.copy(), Yu.copy())
            if log:
                log(f"  it={it} sigma={sigma:.3g} pinf={pinf:.2e} dinf={dinf:.2e} lb={lb:.13f} ub={ub:.13f} gap={(ub-lb)/ub:.2e} t={time.time()-t0:.0f}s")
            if (ub - lb) / ub < tol or time.time() - t0 > tmax:
                break
            sf = os.environ.get("STOPFILE")
            if sf and os.path.exists(sf):
                break
    return best[0], best[1], best[2], (X, Z, sigma)
