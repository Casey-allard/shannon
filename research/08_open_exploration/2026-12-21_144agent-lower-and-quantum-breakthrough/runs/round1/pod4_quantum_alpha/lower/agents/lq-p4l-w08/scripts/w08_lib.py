#!/usr/bin/env python3
"""Shared library for lq-p4l-w08 (W08, construction-driven POVM designs).

Only definitions / numerical helpers.  No claim is a witness without the
verification in common/c7sq.py + an independent residual recomputation.
"""
from __future__ import annotations

import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
LOWER = os.path.abspath(os.path.join(AGENT, "..", ".."))
COMMON = os.path.join(LOWER, "common")
if COMMON not in sys.path:
    sys.path.insert(0, COMMON)
import c7sq  # noqa: E402

N = 7
NV = 49
VERT = c7sq.VERT
VID = {v: k for k, v in enumerate(VERT)}
M = c7sq.M
EDGES = c7sq.EDGES

# ordered confusable pairs (u,v) with M[u,v]=1: 49*9 = 441
CONF = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
CONF_U = np.array([p[0] for p in CONF])
CONF_V = np.array([p[1] for p in CONF])
assert len(CONF) == 441


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


def orthonormalize(Q):
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def make_W(Q, lam):
    """W_i = Q_i diag(lam), Q_i^* Q_i = I_r."""
    return [q * lam[None, :] for q in Q]


def objective_and_grad(W):
    """Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2 and the correct complex
    descent gradients G_i (df = Re sum_ij Trace(G_i^H dW_i))."""
    m = len(W)
    Fo = 0.0
    G = [np.zeros_like(w) for w in W]
    for i in range(m):
        Wi = W[i]
        for j in range(i + 1, m):
            Wj = W[j]
            K = M * (Wi @ Wj.conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            # d/dW_i = 4 K @ conj(W_j);  d/dW_j = 4 (M o (W_j W_i^H)) @ W_i
            G[i] += 4.0 * (K @ Wj.conj())
            G[j] += 4.0 * (M * (Wj @ Wi.conj().T)) @ Wi
    return Fo, G


def frame_error(W):
    rho = W[0].conj().T @ W[0]
    return max(float(np.max(np.abs(w.conj().T @ w - rho))) for w in W), rho


def stiefel_project(Q, G):
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def grad_Q_lam(Q, lam):
    W = make_W(Q, lam)
    Fo, G = objective_and_grad(W)
    GQ = []
    gl = np.zeros(len(lam))
    for i in range(len(Q)):
        GQ.append(stiefel_project(Q[i], G[i] * lam[None, :]))
        gl += np.real(np.diag(Q[i].conj().T @ G[i]))
    return Fo, GQ, gl


def adam(Q0, lam0, steps=2000, lr=0.02, beta1=0.9, beta2=0.999,
         eps=1e-12, seed=None, tol=0.0, report=None):
    """Adam on (complex Stiefel)^m x (positive sphere) with SVD retraction."""
    rng = np.random.default_rng(seed) if seed is not None else None
    Q = [q.copy() for q in Q0]
    lam = np.asarray(lam0, dtype=float).copy()
    m = len(Q)
    r = len(lam)
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), None, None)
    hist = []
    t = 0
    for t in range(1, steps + 1):
        Fo, GQ, gl = grad_Q_lam(Q, lam)
        hist.append(Fo)
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
            if Fo <= tol:
                break
        for i in range(m):
            mQ[i] = beta1 * mQ[i] + (1 - beta1) * GQ[i]
            vQ[i] = beta2 * vQ[i] + (1 - beta2) * (np.abs(GQ[i]) ** 2)
            Q[i] = orthonormalize(Q[i] - lr * (mQ[i] / (1 - beta1 ** t)) /
                                  (np.sqrt(vQ[i] / (1 - beta2 ** t)) + eps))
        ml = beta1 * ml + (1 - beta1) * gl
        vl = beta2 * vl + (1 - beta2) * (gl ** 2)
        lam = lam - lr * (ml / (1 - beta1 ** t)) / (np.sqrt(vl / (1 - beta2 ** t)) + eps)
        lam = np.maximum(lam, 1e-10)
        lam = lam / np.sqrt(np.sum(lam ** 2))
        if report and (t % report == 0):
            print(f"      t={t} Fo={Fo:.8g} lam={np.round(lam,4)}", flush=True)
    return {"best_Fo": float(best[0]), "best_Q": best[1], "best_lam": best[2],
            "steps_done": t, "hist_first": float(hist[0]),
            "hist_last": float(hist[-1]),
            "hist_best_at": int(np.argmin(hist)) + 1}


def random_Q(m, r, seed, real=False, scale=1.0):
    rng = np.random.default_rng(seed)
    if real:
        Z = [rng.normal(size=(NV, r)) for _ in range(m)]
    else:
        Z = [rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r)) for _ in range(m)]
    return [orthonormalize(z * scale) for z in Z]


def full_residuals(W):
    """Compute the exact common.verify_ensemble residuals for rank-one frames."""
    W = np.asarray(W, dtype=np.complex128)
    rho, betas = c7sq.frame_to_betas(W)
    res = c7sq.verify_ensemble(rho, betas)
    return res


# ---------------------------------------------------------------- availability
def available_subspaces(W):
    """For a fixed 10-message rank-one ensemble W (list m x NV x r), return for
    each site u an orthonormal basis B_u (r x d_u) of
    S_u = (span{ w_i^v : i<=10, v confusable u })^perp."""
    W = np.asarray(W)
    m, nv, r = W.shape
    bases = []
    dims = []
    for u in range(NV):
        vecs = []
        for v in range(NV):
            if M[u, v] > 0:
                for i in range(m):
                    w = W[i, v]
                    if np.linalg.norm(w) > 1e-14:
                        vecs.append(w)
        if vecs:
            A = np.stack(vecs, axis=1)  # r x k
            U, s, Vh = np.linalg.svd(A, full_matrices=True)
            tol = max(A.shape) * (s[0] if len(s) else 0) * 1e-12
            rank = int(np.sum(s > tol))
            B = U[:, rank:]  # r x (r-rank)
        else:
            B = np.eye(r, dtype=complex)
        bases.append(B)
        dims.append(B.shape[1])
    return bases, dims


def sdp_complete_message(W, rho=None):
    """Check whether an additional PSD message (general beta, possibly
    multi-rank per site) can be added to the fixed ensemble W.

    Solves:  find Y_u >= 0 (d_u x d_u) with sum_u B_u Y_u B_u^* = rho.
    Returns dict with feasible flag and (if feasible) the constructed beta_11.
    """
    import warnings
    import cvxpy as cp
    W = np.asarray(W, dtype=np.complex128)
    m, nv, r = W.shape
    if rho is None:
        rho = W[0].conj().T @ W[0]
    bases, dims = available_subspaces(W)
    if sum(dims) == 0:
        return {"status": "infeasible_zero_availability", "dims": dims,
                "total_available_dim": 0}
    Ys = []
    cons = []
    total = 0
    for u in range(NV):
        d = dims[u]
        if d == 0:
            Ys.append(None)
            continue
        Y = cp.Variable((d, d), hermitian=True)
        cons.append(Y >> 0)
        Ys.append(Y)
        total += 1
    expr = 0
    for u in range(NV):
        if Ys[u] is not None:
            expr = expr + bases[u] @ Ys[u] @ bases[u].conj().T
    cons.append(expr == rho)
    terms = [cp.real(cp.trace(Ys[u])) for u in range(NV) if Ys[u] is not None]
    obj = cp.Minimize(sum(terms)) if terms else cp.Minimize(0)
    prob = cp.Problem(obj, cons)
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Initializing a Constant with a nested list")
            prob.solve(solver=cp.CLARABEL, verbose=False)
        st = prob.status
    except Exception as e:  # pragma: no cover
        return {"status": "exception", "error": str(e), "dims": dims}
    out = {"status": st, "dims": dims, "total_available_dim": int(sum(dims))}
    if st in ("optimal", "optimal_inaccurate"):
        beta11 = np.zeros((NV, r, r), dtype=complex)
        maxeig = 0.0
        for u in range(NV):
            if Ys[u] is not None:
                Yu = np.asarray(Ys[u].value, dtype=complex)
                Yu = 0.5 * (Yu + Yu.conj().T)
                maxeig = max(maxeig, float(np.max(np.abs(Yu))))
                beta11[u] = bases[u] @ Yu @ bases[u].conj().T
        out["beta11"] = beta11
        out["max_abs_Y"] = maxeig
        # residual measurements
        s = beta11.sum(axis=0)
        out["sum_residual"] = float(np.max(np.abs(s - rho)))
        # cross test against fixed W: beta_i^v beta11^u
        worst = 0.0
        for v in range(NV):
            if np.linalg.norm(W[0, v]) == 0:
                continue
            for u in range(NV):
                if M[u, v] > 0:
                    for i in range(m):
                        w = W[i, v]
                        if np.linalg.norm(w) > 0:
                            # beta_i^v beta11^u = w w* beta11
                            prod = np.outer(w, w.conj()) @ beta11[u]
                            worst = max(worst, float(np.linalg.norm(prod)))
        out["cross_residual_with_fixed_msgs"] = worst
    return out


def ensemble_from_W_and_beta11(W, beta11):
    """Assemble general beta array for 11 messages: first m rank-one from W,
    last general PSD beta11."""
    W = np.asarray(W, dtype=np.complex128)
    m, nv, r = W.shape
    betas = np.zeros((m + 1, NV, r, r), dtype=complex)
    for i in range(m):
        for u in range(NV):
            w = W[i, u]
            betas[i, u] = np.outer(w, w.conj())
    betas[m] = beta11
    rho = betas[0].sum(axis=0)
    return rho, betas


if __name__ == "__main__":
    # gradient check
    rng = np.random.default_rng(0)
    r = 3
    Q = random_Q(3, r, 1)
    lam = np.array([0.6, 0.5, 0.3])
    Fo, GQ, gl = grad_Q_lam(Q, lam)
    eps = 1e-6
    errs = []
    for trial in range(3):
        dQ = random_Q(3, r, 100 + trial)
        # make dQ small
        dQ = [0.01 * q for q in dQ]
        Qp = [orthonormalize(Q[i] + eps * dQ[i]) for i in range(3)]
        Qm = [orthonormalize(Q[i] - eps * dQ[i]) for i in range(3)]
        Fp, _, _ = grad_Q_lam(Qp, lam)
        Fm, _, _ = grad_Q_lam(Qm, lam)
        fd = (Fp - Fm) / (2 * eps)
        ana = sum(float(np.real(np.vdot(GQ[i], dQ[i]))) for i in range(3))
        errs.append(abs(fd - ana) / max(1.0, abs(fd)))
    print("gradient check rel errs:", errs)
    print("Fo:", Fo)
