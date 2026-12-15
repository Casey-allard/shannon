#!/usr/bin/env python3
"""Track M — Lovasz theta via dual ADMM (Wen-Goldfarb-Yin 2010) with certified two-sided bounds.

Problem (P): theta(G) = max <J,X>  s.t. tr X = 1, X_ij = 0 (ij in E), X >= 0.
Written as min <C,X> with C = -J, constraints A(X) = b:
    A_0(X) = tr X (= 1),   A_e(X) = <E_e, X> = sqrt2 * X_ij (= 0),  E_e = (e_i e_j^T + e_j e_i^T)/sqrt2.
AA^* = diag(n, 1, ..., 1).

Certificates (both independent of solver accuracy):
  UB: for ANY edge multipliers z, theta(G) <= lambda_max(J + sum_e z_e E_e)   (Lovasz dual).
  LB: for ANY symmetric X, let Xm = X with edge entries zeroed, s = max(0, -lambda_min(Xm));
      X' = Xm + s I is primal-feasible after trace normalisation, so theta >= <J,X'>/tr X'.
Rounding: eigenvalues are computed in float64; we subtract/add EPS_MARGIN = 1e-9 * n (>> LAPACK backward
error ~ n * 2.2e-16 * ||M||_2 with ||M||_2 <= ~2n) before reporting a certified bound.

Usage as library: theta_admm(n, edges, ...) -> dict.  CLI: python m_theta_admm.py <verts.txt> <out_prefix> [tol] [maxit]
"""
import json
import sys
import time
import warnings

import numpy as np

SQ2 = np.sqrt(2.0)


def eig_margin(n, normest=1.0):
    """Safe bound on float64 symmetric-eigenvalue error: 100 * n * eps * ||M||_2 (LAPACK backward error is
    O(n eps ||M||_2) with small constants; we use 100 x)."""
    return 100.0 * max(n, 1) * 2.23e-16 * max(normest, 1e-300)


def ub_from_z(n, edges, z):
    M = np.ones((n, n))
    v = z / SQ2
    M[edges[:, 0], edges[:, 1]] += v
    M[edges[:, 1], edges[:, 0]] += v
    lam = float(np.linalg.eigvalsh(M)[-1])
    return lam, lam + eig_margin(n, abs(lam) + float(np.abs(v).max(initial=0.0)) * 2)


def _lb_shift(n, edges, Xm, marg):
    """Xm already symmetric with zero edge entries.  Diagonal repair + scalar shift; best over a grid."""
    w, V = np.linalg.eigh(Xm)
    neg = w < 0
    d0 = (V[:, neg] ** 2) @ (-w[neg]) if neg.any() else np.zeros(n)
    tot, tr0 = float(Xm.sum()), float(np.trace(Xm))
    best, bestY = -np.inf, None
    for a in [0.0, 1.0, 4.0, 16.0]:
        Y = Xm + np.diag(a * d0) if a > 0 else Xm
        lmin = float(np.linalg.eigvalsh(Y)[0]) if a > 0 else float(w[0])
        sh = max(0.0, -lmin) + marg
        add = a * float(d0.sum()) + n * sh
        val = (tot + add) / (tr0 + add)
        if val > best:
            best, bestY = val, Y
    return best, bestY


def lb_from_X(n, edges, X, rank_tol=(1e-3, 1e-4, 1e-5), lowrank=(8, 16, 32)):
    """Certified LB from an approximate primal X.  Candidates (all rigorous):
      (a) zero the edge entries of X, repair PSD-ness by diagonal additions (_lb_shift);
      (b) range projection: Q = eigvecs of X with eigenvalue > tol*max; solve min-norm correction
          X' = Q (W + dW) Q^T with X'_e = 0 on edges and tr X' = 1 exactly (m+1 linear eqs), then
          zero edge entries (float residue) and apply (a) to X'.  Returns the best value."""
    Xs = 0.5 * (X + X.T)
    marg = eig_margin(n, float(np.abs(np.linalg.eigvalsh(Xs)).max()))
    Xm = Xs.copy()
    Xm[edges[:, 0], edges[:, 1]] = 0.0
    Xm[edges[:, 1], edges[:, 0]] = 0.0
    best = _lb_shift(n, edges, Xm, marg)
    w, V = np.linalg.eigh(Xs)
    ei, ej = edges[:, 0], edges[:, 1]
    m = len(edges)
    for tol in rank_tol:
        Q = V[:, w > tol * w[-1]]
        r = Q.shape[1]
        if r * (r + 1) // 2 <= m + 1 or m > 5000:
            continue
        G = Q @ Q.T
        # constraint functionals on X' = Q W' Q^T: rows = edges (X'_ij) and trace
        # Gram of the functionals g_e = P E_e P with E_e = e_i e_j^T + e_j e_i^T (unnormalised):
        # <g_e, g_f> = 2 (G_ik G_jl + G_il G_jk)
        Gik = G[np.ix_(ei, ei)]; Gjl = G[np.ix_(ej, ej)]; Gil = G[np.ix_(ei, ej)]; Gjk = G[np.ix_(ej, ei)]
        M = np.zeros((m + 1, m + 1))
        M[:m, :m] = 2.0 * (Gik * Gjl + Gil * Gjk)
        # trace functional = P: <P, g_f> = 2 G_kl ; <P,P> = r
        M[:m, m] = M[m, :m] = 2.0 * G[ei, ej]
        M[m, m] = float(r)
        Xq = Q @ ((Q.T @ Xs) @ Q) @ Q.T
        res = np.concatenate([2.0 * Xq[ei, ej], [np.trace(Xq) - 1.0]])
        try:
            c = np.linalg.solve(M, -res)
        except np.linalg.LinAlgError:
            continue
        D = np.zeros((n, n))
        D[ei, ej] += c[:m]
        D[ej, ei] += c[:m]
        D += c[m] * np.eye(n)
        Xp = Xq + G @ D @ G
        Xp = 0.5 * (Xp + Xp.T)
        Xp[ei, ej] = 0.0
        Xp[ej, ei] = 0.0
        cand = _lb_shift(n, edges, Xp, marg)
        if cand[0] > best[0]:
            best = cand
    for r in lowrank:
        try:
            cand = lb_lowrank_polish(n, edges, w, V, r, marg)
        except Exception:
            continue
        if cand[0] > best[0]:
            best = cand
    return best


def lb_lowrank_polish(n, edges, w, V, r, marg, iters=12):
    """Truncate X to rank r (X ~ W W^T), then Gauss-Newton (min-norm steps) on the constraints
    (W W^T)_ij = 0 (ij in E), tr(W W^T) = 1, until feasible to ~1e-15; X' = W W^T is PSD by construction."""
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    r = min(r, n)
    W = V[:, -r:] * np.sqrt(np.maximum(w[-r:], 0.0))
    ei, ej = edges[:, 0], edges[:, 1]
    m = len(edges)
    if n * r <= m + 1:
        return (-np.inf, None)
    rows = np.repeat(np.arange(m), 2 * r)
    for _ in range(iters):
        c = np.concatenate([np.einsum("ij,ij->i", W[ei], W[ej]), [np.sum(W * W) - 1.0]])
        if np.max(np.abs(c)) < 1e-15:
            break
        # Jacobian wrt vec(W) (row-major: index i*r + k)
        cols = np.concatenate([ei[:, None] * r + np.arange(r)[None, :], ej[:, None] * r + np.arange(r)[None, :]], axis=1).ravel()
        vals = np.concatenate([W[ej], W[ei]], axis=1).ravel()
        Je = sps.csr_matrix((vals, (rows, cols)), shape=(m, n * r))
        Jt = sps.csr_matrix(2.0 * W.reshape(1, -1))
        J = sps.vstack([Je, Jt]).tocsr()
        # min-norm Gauss-Newton step  dW = argmin ||d|| s.t. J d = c  (LSQR; avoids sparse-LU fill-in)
        d = spla.lsqr(J, c, atol=1e-16, btol=1e-16, iter_lim=5000)[0]
        W = W - d.reshape(n, r)
    Xp = W @ W.T
    Xp[ei, ej] = 0.0
    Xp[ej, ei] = 0.0
    return _lb_shift(n, edges, Xp, marg)


def theta_admm(n, edges, tol=1e-7, maxit=20000, mu=None, check_every=200, log=None, time_limit=None, adapt=True,
               partial=None, lob_tol=1e-9, lob_iter=60):
    edges = np.asarray(edges, dtype=np.int64).reshape(-1, 2)
    m = len(edges)
    if m == 0:
        return {"lb": float(n), "ub": float(n), "ub_raw": float(n), "iters": 0}
    C = -np.ones((n, n)) / n          # scaled objective (||C||_F = 1); theta = n * (-opt)
    X = np.eye(n) / n
    S = np.zeros((n, n))
    y0 = 0.0
    if mu is None:
        mu = 100.0 * np.sqrt(n / 678.0)
    ph = 0.0
    if partial is None:
        partial = False  # LOBPCG variant measured 60x slower than dense eigh here (n=678)
    import scipy.sparse.linalg as spla
    rng = np.random.default_rng(12345)
    kblk, Qwarm = 32, None
    best_ub, best_lb, best_z, best_X = np.inf, -np.inf, None, None
    t0 = time.time()
    ei, ej = edges[:, 0], edges[:, 1]
    it = 0
    pinf = dinf = np.nan
    for it in range(1, maxit + 1):
        # y-update
        R = mu * X + (S - C)
        r0 = mu * (np.trace(X) - 1.0) + np.trace(S - C)
        re = mu * SQ2 * X[ei, ej] + SQ2 * (S - C)[ei, ej]
        y0 = -r0 / n
        ye = -re
        Aty = y0 * np.eye(n)
        Aty[ei, ej] += ye / SQ2
        Aty[ej, ei] += ye / SQ2
        V = C - Aty - mu * X
        V = 0.5 * (V + V.T)
        Xold = X
        if not partial:
            w, Q = np.linalg.eigh(V)
            neg = w < 0
        else:
            # only the (few) negative eigenpairs of V are needed: X = -V_-/mu, S = V_+ = V + mu X.
            # LOBPCG warm-started from the previous negative eigenvectors; block grows if all computed
            # eigenvalues are negative.  (Inexact eigenpairs only affect ADMM convergence, never the
            # certificates, which are recomputed with full dense eigensolvers.)
            while True:
                k = min(kblk, n - 1)
                if Qwarm is None or Qwarm.shape[1] != k:
                    Q0 = rng.standard_normal((n, k))
                    if Qwarm is not None:
                        q = min(Qwarm.shape[1], k)
                        Q0[:, :q] = Qwarm[:, :q]
                else:
                    Q0 = Qwarm
                if 5 * k > n:
                    w, Q = np.linalg.eigh(V)
                    kblk = n
                    break
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    w, Q = spla.lobpcg(V, Q0, largest=False, tol=lob_tol, maxiter=lob_iter)
                order = np.argsort(w)
                w, Q = w[order], Q[:, order]
                if w[-1] >= 0 or k >= n - 1:
                    break
                kblk = min(2 * kblk, n - 1)
                Qwarm = Q
            neg = w < 0
            nneg = int(neg.sum())
            if kblk >= n:
                kblk = max(32, 2 * nneg + 16)
                Qwarm = Q[:, :min(kblk, n)]
            else:
                Qwarm = Q
            if nneg + 8 < kblk // 2 and kblk > 16:
                kblk = max(16, kblk // 2)
                Qwarm = Qwarm[:, :kblk]
        Qn = Q[:, neg]
        X = (Qn * (-w[neg])) @ Qn.T / mu
        S = V + mu * X
        if it % 10 == 0:
            pinf = np.sqrt((np.trace(X) - 1.0) ** 2 + 2.0 * np.sum(X[ei, ej] ** 2))
            dinf = mu * np.linalg.norm(X - Xold) / 2.0
            ph = 0.9 * ph + 0.1 * np.log(max(pinf, 1e-300) / max(dinf, 1e-300)) if it > 10 else 0.0
            # gentle penalty balancing on a smoothed log-ratio (every 100 iterations)
            if adapt and it % 100 == 0:
                if ph > np.log(2.0):
                    mu = min(mu * 1.15, 1e5)
                elif ph < -np.log(2.0):
                    mu = max(mu / 1.15, 1e-3)
        if it % check_every == 0 or it == maxit:
            lam, ub = ub_from_z(n, edges, n * ye)
            lb, Ycert = lb_from_X(n, edges, X)
            if ub < best_ub:
                best_ub, best_z = ub, (n * ye).copy()
            if lb > best_lb:
                best_lb, best_X = lb, Ycert.copy()
            if log is not None:
                print(f"    it={it:6d} mu={mu:.2e} pinf={pinf:.2e} dinf={dinf:.2e} -n*y0={-n*y0:.8f} "
                      f"LB={best_lb:.8f} UB={best_ub:.8f} gap={best_ub-best_lb:.2e} t={time.time()-t0:.0f}s",
                      file=log, flush=True)
            if best_ub - best_lb < tol * max(1.0, best_lb):
                break
            if time_limit is not None and time.time() - t0 > time_limit:
                break
    return {"lb": best_lb, "ub": best_ub, "z": best_z, "X": best_X, "iters": it, "secs": time.time() - t0}


def c7_adj_edges(P):
    P = np.asarray(P, dtype=np.int64)
    D = np.abs(P[:, None, :] - P[None, :, :])
    D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2)
    np.fill_diagonal(A, False)
    return np.argwhere(np.triu(A, 1))


def theta_of_vertex_set(P, tol=1e-7, maxit=20000, log=None, time_limit=None):
    """theta of induced subgraph of C_7^5 on rows P; solved per connected component."""
    import scipy.sparse as sp
    import scipy.sparse.csgraph as csg
    n = len(P)
    E = c7_adj_edges(P)
    A = sp.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n))
    ncomp, lab = csg.connected_components(A, directed=False)
    lb = ub = 0.0
    comps = []
    for c in range(ncomp):
        idx = np.where(lab == c)[0]
        if len(idx) == 1:
            lb += 1.0
            ub += 1.0
            continue
        pos = {v: i for i, v in enumerate(idx)}
        mask = (lab[E[:, 0]] == c)
        Ec = np.array([[pos[a], pos[b]] for a, b in E[mask]], dtype=np.int64)
        r = theta_admm(len(idx), Ec, tol=tol, maxit=maxit, log=log, time_limit=time_limit)
        lb += r["lb"]
        ub += r["ub"]
        comps.append({"idx": idx, "edges_local": Ec, **r})
    return {"n": n, "m": len(E), "ncomp": int(ncomp), "lb": lb, "ub": ub, "comps": comps}


def save_cert(prefix, P, res):
    """Save dual multipliers (per global edge) and primal X (float64, per component) for the independent checker."""
    out = {}
    for k, c in enumerate(res["comps"]):
        out[f"idx_{k}"] = c["idx"]
        out[f"edges_{k}"] = c["edges_local"]
        out[f"z_{k}"] = c["z"]
        out[f"X_{k}"] = c["X"]
    np.savez_compressed(prefix + "_cert.npz", P=np.asarray(P, dtype=np.int8), ncomp=len(res["comps"]), **out)


if __name__ == "__main__":
    path, prefix = sys.argv[1], sys.argv[2]
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-7
    maxit = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
    P = np.loadtxt(path, dtype=np.int64)
    t0 = time.time()
    with open(prefix + "_admm.log", "w") as log:
        res = theta_of_vertex_set(P, tol=tol, maxit=maxit, log=log)
    save_cert(prefix, P, res)
    summ = {"file": path, "n": res["n"], "m": res["m"], "ncomp": res["ncomp"], "theta_lb": res["lb"],
            "theta_ub": res["ub"], "rate_ub": res["ub"] ** 0.2, "secs": time.time() - t0,
            "iters": [c["iters"] for c in res["comps"]]}
    with open(prefix + "_theta.json", "w") as f:
        json.dump(summ, f, indent=1)
    print(json.dumps(summ))
