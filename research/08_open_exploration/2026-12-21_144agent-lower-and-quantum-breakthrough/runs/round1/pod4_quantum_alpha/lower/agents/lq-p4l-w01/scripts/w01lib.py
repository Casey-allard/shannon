#!/usr/bin/env python3
"""W01 library: frame-exact objective/gradient for the rank-one-per-site POVM
frame ansatz on C7 strong-square, plus manifold optimisers and I/O helpers.

This is a self-contained reimplementation (no import from the 2026-12-20
campaign).  Exact definitions:

  V = Z7 x Z7, |V| = 49.  u ~ v iff both cyclic coordinate differences have
  cyclic distance <= 1 (closed neighbourhood, diagonal included).

  A rank-one-per-site beta-ensemble is beta_i^u = w_i^u (w_i^u)^*,
  W_i (49 x r) with row u = (w_i^u)^*, so

      sum_u beta_i^u = W_i^* W_i = rho       for every message i,
      beta_i^u beta_j^v = 0  <=>  (w_i^u)^* w_j^v = 0
                                 <=>  (W_i W_j^*)_{uv} = 0   for i != j, u ~ v.

  With rho > 0 on C^r, diagonalise rho = U diag(lam^2) U^* and replace
  W_i -> W_i U; then W_i = Q_i diag(lam), Q_i^* Q_i = I_r.  Normalise
  Tr rho = sum_a lam_a^2 = 1.

  M is the 49 x 49 0/1 mask of confusable ordered pairs (49*9 = 441 ones).
  The frame-exact squared constraint residual is

      Fo(Q, lam) = 2 * sum_{i<j} || M o (W_i W_j^*) ||_F^2 ,
      W_i = Q_i diag(lam).

  Fo = 0  <=>  the rank-one-per-site frame ansatz is feasible for m messages.
  IMPORTANT: rank-one-per-site is NOT WLOG for general beta_i^u (the rank-one
  WLOG decomposition produces several rank-one summands at a single site, i.e.
  several rows per (message, vertex), which this ansatz does not represent).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import time

import numpy as np

N = 7
NV = N * N
VERT = [(i, j) for i in range(N) for j in range(N)]


def confusable(a, b):
    """Closed-neighbourhood confusability on C7 strong-product C7."""
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


# 0/1 confusability mask (independent re-build; no import of common needed).
M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)], dtype=np.float64)
assert M.shape == (NV, NV) and (M == M.T).all() and int(M.sum()) == NV * 9
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
assert len(EDGES) == 196

MASKED = M.astype(bool)


# ---------------------------------------------------------------------------
# manifold primitives
# ---------------------------------------------------------------------------

def orthonormalize(Q):
    """Polar retraction onto {Q in C^{49 x r}: Q^* Q = I_r}."""
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_project(Q, G):
    """Orthogonal projection of G onto the horizontal tangent at Q."""
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def classical_independent_set():
    """Deterministic maximum independent set of C7^2 (size 10).

    The 10-vertex code from the classical Hales construction: points
    (x, 2x mod 7) on the torus, x = 0..6, plus 3 more.  We instead use the
    standard known independent set found by a tiny backtracking search so the
    list is explicit and deterministic.
    """
    def ok(v, chosen):
        return all(not confusable(VERT[v], VERT[w]) for w in chosen)

    best = []

    def rec(start, chosen):
        nonlocal best
        if len(chosen) + (NV - start) <= len(best):
            return
        if len(chosen) > len(best):
            best = list(chosen)
        if len(best) == 10:
            return
        for v in range(start, NV):
            if ok(v, chosen):
                chosen.append(v)
                rec(v + 1, chosen)
                chosen.pop()
                if len(best) == 10:
                    return

    rec(0, [])
    assert len(best) == 10, len(best)
    for a in range(10):
        for b in range(a + 1, 10):
            assert not confusable(VERT[best[a]], VERT[best[b]])
    return best


# Two disjoint maximum independent sets of C7^2 (size 10 each), found by the
# deterministic DFS in classical_independent_set(); hard-coded after checking.
INDEP = (0, 2, 11, 14, 16, 25, 29, 34, 38, 47)
INDEP2 = (1, 3, 12, 15, 17, 26, 28, 30, 39, 48)

# Independent set returned by the 2026-12-20 baseline script's HiGHS MILP
# (scipy.optimize.milp on the exact edge constraints), reconstructed here so
# that baseline warm starts use the same 10-code as the original run.  A
# disjoint partner set (size 10) is supplied for ranks 11-12.
MILP_INDEP = (0, 2, 12, 15, 17, 26, 29, 31, 41, 46)
MILP_INDEP2 = (1, 3, 13, 16, 18, 21, 30, 32, 35, 47)


def _check_indep(I):
    assert len(I) == 10 and len(set(I)) == 10
    for a in range(10):
        for b in range(a + 1, 10):
            assert not confusable(VERT[I[a]], VERT[I[b]]), (I[a], I[b])


_check_indep(INDEP)
_check_indep(INDEP2)
_check_indep(MILP_INDEP)
_check_indep(MILP_INDEP2)
assert not (set(INDEP) & set(INDEP2))
assert not (set(MILP_INDEP) & set(MILP_INDEP2))


def classical_Q(r, indep=None, indep2=None):
    """Feasible m=10 orthonormal frames Q_i (49 x r), Q_i^* Q_i = I_r, for
    r = 2..12, built from classical independent sets of C7^2.

    Columns a=0..9 of message i are the standard basis vectors at the ten
    vertices of INDEP, shifted by message index: u = I[(i+a) mod 10].  For
    r>10 the extra columns a=10..r-1 use a disjoint maximum independent set
    INDEP2 with u = I2[(i+a-10) mod 10].  Each column is a single standard
    basis vector e_u; for a fixed message the used vertices are all distinct,
    so Q_i^* Q_i = I_r.  For any fixed column a the ten messages sit on an
    independent set, so every confusable cross product vanishes for every
    diagonal lam.  W_i = Q_i diag(lam) is then feasible for m=10.
    """
    if indep is None:
        indep = INDEP
    if indep2 is None:
        indep2 = INDEP2
    assert len(indep) == 10 and len(indep2) == 10
    assert r <= 10 or len(set(indep) & set(indep2)) == 0
    Q = []
    for i in range(10):
        Qi = np.zeros((NV, r), dtype=np.complex128)
        for a in range(r):
            if a < 10:
                u = indep[(i + a) % 10]
            else:
                u = indep2[(i + a - 10) % 10]
            Qi[u, a] = 1.0
        Q.append(Qi)
    return Q


def classical_W(r, indep=None, lam=None):
    """Feasible m=10 W_i = Q_i diag(lam) for the classical code (lam uniform
    default 1/sqrt(r), rho = I/r)."""
    if lam is None:
        lam = np.ones(r) / math.sqrt(r)
    Q = classical_Q(r, indep)
    return [q * lam[None, :] for q in Q], Q


# ---------------------------------------------------------------------------
# objective and derivatives (exact replication of the baseline formulas)
# ---------------------------------------------------------------------------

def objective_W(W):
    """Fo(W) = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2 (no gradient)."""
    m = len(W)
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
    return Fo


def objective_grad_W(W):
    """Fo and Euclidean Wirtinger gradient G_i = dFo/d conj(W_i)."""
    m = len(W)
    Fo = 0.0
    G = [np.zeros_like(w) for w in W]
    for i in range(m):
        Wi = W[i]
        Gi = G[i]
        for j in range(i + 1, m):
            K = M * (Wi @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            Gi += 2.0 * (K @ W[j])
            G[j] += 2.0 * (K.conj().T @ Wi)
    return Fo, G


def orth_only(W):
    """Alias used by the baseline script: Fo and Wirtinger gradient."""
    return objective_grad_W(W)


def objective(Q, lam):
    W = [Q[i] * lam[None, :] for i in range(len(Q))]
    return objective_W(W)


def obj_grad(Q, lam):
    """Fo, tangent Q-gradient, Euclidean lam-gradient (exactly as baseline)."""
    m = len(Q)
    W = [Q[i] * lam[None, :] for i in range(m)]
    Fo, Gw = objective_grad_W(W)
    GQ = []
    gl = np.zeros(len(lam))
    for i in range(m):
        GQi = stiefel_project(Q[i], Gw[i] * lam[None, :])
        GQ.append(GQi)
        gl += np.real(np.diag(Q[i].conj().T @ Gw[i]))
    return Fo, GQ, 2.0 * gl


def riemann_grad(Q, lam):
    """True Riemannian gradient on Stiefel^m x S^{r-1} w.r.t. the metric
    <(A, a), (B, b)> = sum_i Re Tr(A_i^* B_i) + a.b.

    obj_grad returns GQ = stiefel_project(Q, dFo/d conj(W) * lam), which is
    half of the metric Q-gradient (df = 2 Re sum conj(GQ) dQ), while its lam
    gradient (2 gl) is already the full Euclidean lam-gradient.
    """
    Fo, GQ, gl_e = obj_grad(Q, lam)
    GQ = [2.0 * g for g in GQ]
    glam = gl_e - float(np.dot(lam, gl_e)) * lam
    return Fo, GQ, glam


def tangent_inner(AQ, Alam, BQ, Blam):
    s = 0.0
    for a, b in zip(AQ, BQ):
        s += float(np.real(np.sum(a.conj() * b)))
    s += float(np.dot(Alam, Blam))
    return s


def tangent_norm(AQ, Alam):
    return math.sqrt(max(0.0, tangent_inner(AQ, Alam, AQ, Alam)))


# ---------------------------------------------------------------------------
# baseline Adam (exact replication of 2026-12-20 povm_search.py)
# ---------------------------------------------------------------------------

def init_Q(m, r, seed, complex_init=True):
    rng = np.random.default_rng(seed)
    if complex_init:
        Z = [rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r))
             for _ in range(m)]
    else:
        Z = [rng.normal(size=(NV, r)) for _ in range(m)]
    return [orthonormalize(z) for z in Z]


def adam_stiefel(Q0, lam0, steps=700, lr=0.01, best_track=True):
    """Baseline Adam: update order and best-snapshot semantics copied exactly.

    Iteration t=1..steps: compute Fo,G at (Q,lam); record best; do one Adam
    step with SVD-polar retraction on each Q_i and positive-sphere projection
    on lam.  The point after the final update is not evaluated (matches old
    code).  Returns dict with best_Fo, Fo_recomputed, initial_Fo, final_Fo,
    best Q archive, best_lam etc.
    """
    Q = [q.copy() for q in Q0]
    lam = lam0.copy()
    m = len(Q)
    r = len(lam)
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), None, None)
    initial_Fo = None
    final_Fo = None
    history = []
    diverged = False
    for t in range(1, steps + 1):
        Fo, GQ, gl = obj_grad(Q, lam)
        if not np.isfinite(Fo):
            diverged = True
            break
        if initial_Fo is None:
            initial_Fo = Fo
        final_Fo = Fo
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        history.append(Fo)
        for i in range(m):
            mQ[i] = 0.9 * mQ[i] + 0.1 * GQ[i]
            vQ[i] = 0.999 * vQ[i] + 0.001 * (np.abs(GQ[i]) ** 2)
            Q[i] = orthonormalize(Q[i] - lr * (mQ[i] / (1 - 0.9 ** t)) /
                                  (np.sqrt(vQ[i] / (1 - 0.999 ** t)) + 1e-12))
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    if best[1] is None:
        return {"best_Fo": float("inf"), "diverged": True, "steps_done": 0}
    Fo_check, _, _ = obj_grad(best[1], best[2])
    orth_err = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in best[1])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fo_check),
        "initial_Fo": float(initial_Fo),
        "final_Fo": float(final_Fo),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": float(orth_err),
        "history_first": float(history[0]),
        "history_mid": float(history[len(history) // 2]),
        "history_last": float(history[-1]),
        "steps_done": len(history),
        "diverged": diverged,
        "best_Q": best[1],
    }


# ---------------------------------------------------------------------------
# Riemannian conjugate gradient (Polak-Ribiere+ with vector transport)
# ---------------------------------------------------------------------------

def _sphere_project(v, lam):
    return v - float(np.dot(v, lam)) * lam


def retract(Q, lam, dQ, dlam, alpha):
    Qn = [orthonormalize(Q[i] + alpha * dQ[i]) for i in range(len(Q))]
    ln = lam + alpha * dlam
    n = float(np.linalg.norm(ln))
    if n < 1e-300:
        ln = lam.copy()
        n = 1.0
    return Qn, ln / n


def riemannian_cg(Q0, lam0, max_iter=1500, tol=1e-13, c1=1e-4,
                  alpha_init=1.0, max_backtrack=60, verbose=False):
    """Riemannian nonlinear CG (Polak-Ribiere+, vector transport by projection,
    Armijo backtracking, polar/normalise retraction) on
    Stiefel(C^{49 x r})^m x S^{r-1}.
    """
    Q = [q.copy() for q in Q0]
    lam = lam0.copy() / float(np.linalg.norm(lam0))
    Fo, GQ, glam = riemann_grad(Q, lam)
    m = len(Q)
    r = len(lam)
    best = (Fo, [q.copy() for q in Q], lam.copy())
    gnorm = tangent_norm(GQ, glam)
    dQ = [-g.copy() for g in GQ]
    dlam = -glam.copy()
    alpha = float(alpha_init)
    it_done = 0
    hist = [Fo]
    for k in range(max_iter):
        if gnorm <= tol:
            break
        gd = tangent_inner(GQ, glam, dQ, dlam)
        if gd >= 0:
            dQ = [-g.copy() for g in GQ]
            dlam = -glam.copy()
            gd = -gnorm * gnorm
            alpha = min(alpha, 1.0)
        # Armijo backtracking
        accepted = False
        a = alpha
        for _bt in range(max_backtrack):
            Qn, lamn = retract(Q, lam, dQ, dlam, a)
            Fn = objective(Qn, lamn)
            if np.isfinite(Fn) and Fn <= Fo + c1 * a * gd:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            # fall back to tiny steepest-descent step
            dQ = [-g.copy() for g in GQ]
            dlam = -glam.copy()
            a = 1e-8
            Qn, lamn = retract(Q, lam, dQ, dlam, a)
            Fn = objective(Qn, lamn)
            if not (np.isfinite(Fn) and Fn < Fo):
                break
        Fn, GQn, glamn = riemann_grad(Qn, lamn)
        it_done = k + 1
        # vector transport old gradient and direction to the new point
        GQold_tr = [stiefel_project(Qn[i], GQ[i]) for i in range(m)]
        glam_old_tr = _sphere_project(glam, lamn)
        dQ_tr = [stiefel_project(Qn[i], dQ[i]) for i in range(m)]
        dlam_tr = _sphere_project(dlam, lamn)
        num = (tangent_inner(GQn, glamn, [GQn[i] - GQold_tr[i] for i in range(m)],
                             glamn - glam_old_tr))
        beta = max(0.0, num / max(gnorm * gnorm, 1e-300))
        Q, lam, Fo, GQ, glam = Qn, lamn, Fn, GQn, glamn
        gnorm = tangent_norm(GQ, glam)
        dQ = [-GQ[i] + beta * dQ_tr[i] for i in range(m)]
        dlam = -glam + beta * dlam_tr
        # ensure descent
        gdnew = tangent_inner(GQ, glam, dQ, dlam)
        if gdnew >= 0:
            dQ = [-g.copy() for g in GQ]
            dlam = -glam.copy()
        alpha = min(1.0, 2.0 * a) if a < 0.5 else 1.0
        hist.append(Fo)
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        if verbose and (k % 100 == 0):
            print("    cg it=%d Fo=%.6g |g|=%.3g a=%.3g" % (k, Fo, gnorm, a), flush=True)
    Fo_b, GQb, glamb = riemann_grad(best[1], best[2])
    gnorm_b = tangent_norm(GQb, glamb)
    orth_err = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in best[1])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fo_b),
        "stationarity_grad_norm": float(gnorm_b),
        "iterations": int(it_done),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": float(orth_err),
        "history_first": float(hist[0]),
        "history_last": float(hist[-1]),
        "best_Q": best[1],
    }


# ---------------------------------------------------------------------------
# Riemannian gradient descent with Barzilai-Borwein step (monotone guard)
# ---------------------------------------------------------------------------

def riemannian_gd_bb(Q0, lam0, max_iter=1500, tol=1e-13, c1=1e-4,
                     alpha_max=10.0, verbose=False):
    Q = [q.copy() for q in Q0]
    lam = lam0.copy() / float(np.linalg.norm(lam0))
    Fo, GQ, glam = riemann_grad(Q, lam)
    m = len(Q)
    r = len(lam)
    best = (Fo, [q.copy() for q in Q], lam.copy())
    gnorm = tangent_norm(GQ, glam)
    alpha = 0.5 / max(gnorm, 1.0) if gnorm > 1 else 0.5
    it_done = 0
    hist = [Fo]
    for k in range(max_iter):
        if gnorm <= tol:
            break
        dQ = [-g.copy() for g in GQ]
        dlam = -glam.copy()
        gd = -gnorm * gnorm
        a = min(alpha, alpha_max)
        accepted = False
        for _bt in range(50):
            Qn, lamn = retract(Q, lam, dQ, dlam, a)
            Fn = objective(Qn, lamn)
            if np.isfinite(Fn) and Fn <= Fo + c1 * a * gd:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            break
        Fn, GQn, glamn = riemann_grad(Qn, lamn)
        # transport s and y
        sQ = [stiefel_project(Qn[i], a * dQ[i]) for i in range(m)]
        slam = _sphere_project(a * dlam, lamn)
        GQold_tr = [stiefel_project(Qn[i], GQ[i]) for i in range(m)]
        glam_old_tr = _sphere_project(glam, lamn)
        yQ = [GQn[i] - GQold_tr[i] for i in range(m)]
        ylam = glamn - glam_old_tr
        sy = tangent_inner(sQ, slam, yQ, ylam)
        ss = tangent_inner(sQ, slam, sQ, slam)
        yy = tangent_inner(yQ, ylam, yQ, ylam)
        if sy > 1e-300:
            alpha = ss / sy  # BB1
        elif yy > 1e-300:
            alpha = sy / yy
        else:
            alpha = 1.0
        alpha = min(max(alpha, 1e-12), alpha_max)
        Q, lam, Fo, GQ, glam = Qn, lamn, Fn, GQn, glamn
        gnorm = tangent_norm(GQ, glam)
        it_done = k + 1
        hist.append(Fo)
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        if verbose and (k % 200 == 0):
            print("    gdbb it=%d Fo=%.6g |g|=%.3g a=%.3g" % (k, Fo, gnorm, alpha), flush=True)
    Fo_b, GQb, glamb = riemann_grad(best[1], best[2])
    gnorm_b = tangent_norm(GQb, glamb)
    orth_err = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in best[1])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fo_b),
        "stationarity_grad_norm": float(gnorm_b),
        "iterations": int(it_done),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": float(orth_err),
        "history_first": float(hist[0]),
        "history_last": float(hist[-1]),
        "best_Q": best[1],
    }


# ---------------------------------------------------------------------------
# L-BFGS-B on penalised Euclidean coordinates + polar/normalise projection
# ---------------------------------------------------------------------------

def _pack(Q, lam):
    parts = []
    for q in Q:
        parts.append(np.ascontiguousarray(q.real).ravel())
    for q in Q:
        parts.append(np.ascontiguousarray(q.imag).ravel())
    parts.append(np.ascontiguousarray(lam).ravel())
    return np.concatenate(parts)


def _unpack(x, m, r):
    blk = NV * r
    Q = []
    for i in range(m):
        re = x[i * blk:(i + 1) * blk].reshape(NV, r)
        im = x[(m + i) * blk:(m + i + 1) * blk].reshape(NV, r)
        Q.append(re + 1j * im)
    lam = x[2 * m * blk:2 * m * blk + r].copy()
    return Q, lam


def lbfgsb_penalised(Q0, lam0, maxiter=800, mu_st=10.0, mu_lam=10.0,
                     ftol=1e-16, gtol=1e-11, verbose=False):
    """L-BFGS-B on Euclidean (Re Q, Im Q, lam) with quadratic Stiefel / sphere
    penalties.  The returned best point is polar-projected and normalised and
    its true manifold Fo reported (together with the raw penalised value)."""
    from scipy.optimize import minimize

    m = len(Q0)
    r = len(lam0)
    x0 = _pack([q.copy() for q in Q0], lam0.copy())
    calls = {"n": 0}
    I_r = np.eye(r, dtype=np.complex128)

    def fg(x):
        Q, lam = _unpack(x, m, r)
        W = [Q[i] * lam[None, :] for i in range(m)]
        Fo, Gw = objective_grad_W(W)
        gQc = []
        fpen = Fo
        for i in range(m):
            P = Q[i].conj().T @ Q[i] - I_r
            fpen += mu_st * float(np.real(np.sum(P * P)))
            g = Gw[i] * lam[None, :] + 2.0 * mu_st * (Q[i] @ P)
            gQc.append(g)
        nls = float(np.dot(lam, lam)) - 1.0
        fpen += mu_lam * nls * nls
        glam = np.zeros(r)
        for i in range(m):
            glam += 2.0 * np.real(np.diag(Q[i].conj().T @ Gw[i]))
        glam += 4.0 * mu_lam * nls * lam
        # real-coordinate gradient: d f = 2 Re sum conj(gQc) dQ
        parts = []
        for i in range(m):
            parts.append((2.0 * gQc[i].real).ravel())
        for i in range(m):
            parts.append((2.0 * gQc[i].imag).ravel())
        parts.append(glam)
        calls["n"] += 1
        return float(fpen), np.concatenate(parts)

    res = minimize(fg, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": int(maxiter), "maxfun": 200000,
                            "ftol": ftol, "gtol": gtol, "maxls": 50})
    Qr, lamr = _unpack(res.x, m, r)
    pen = float(res.fun)
    raw_Fo, _, _ = obj_grad([orthonormalize(q) for q in Qr], lamr / max(np.linalg.norm(lamr), 1e-300))
    Qp = [orthonormalize(q) for q in Qr]
    np_ = float(np.linalg.norm(lamr))
    lamp = lamr / np_ if np_ > 1e-300 else lamr
    Fo = objective(Qp, lamp)
    orth_err = max(float(np.max(np.abs(q.conj().T @ q - I_r))) for q in Qp)
    return {
        "best_Fo": float(Fo),
        "Fo_recomputed": float(Fo),
        "raw_penalised_value": pen,
        "raw_Fo_at_projection_denom": float(raw_Fo),
        "lam_norm_raw": np_,
        "pre_projection_orthogonality_error": orth_err,
        "stationarity_grad_norm": None,
        "iterations": int(res.nit),
        "nit": int(res.nit),
        "nfev": int(res.nfev) if hasattr(res, "nfev") else int(calls["n"]),
        "success": bool(res.success),
        "message": str(res.message),
        "best_lam": [float(x) for x in lamp],
        "best_Q": Qp,
        "raw_best_lam": [float(x) for x in lamr],
        "raw_orth_err": orth_err,
    }


# ---------------------------------------------------------------------------
# audit helpers
# ---------------------------------------------------------------------------

def frames_audit(Q, lam):
    """Exact-ish float audit of a (Q,lam) point: Fo, per-pair residuals,
    orthonormality error, rho spectrum, stationarity gradient norm."""
    Q = [np.asarray(q, dtype=np.complex128) for q in Q]
    lam = np.asarray(lam, dtype=np.float64)
    m = len(Q)
    r = len(lam)
    W = [Q[i] * lam[None, :] for i in range(m)]
    Fo = objective_W(W)
    pair_res = {}
    pair_maxabs = {}
    max_fro = 0.0
    max_abs = 0.0
    total = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            fr = float(np.sqrt(np.sum(np.abs(K) ** 2)))
            ma = float(np.max(np.abs(K)))
            pair_res["%d-%d" % (i, j)] = fr
            pair_maxabs["%d-%d" % (i, j)] = ma
            max_fro = max(max_fro, fr)
            max_abs = max(max_abs, ma)
            total += fr
    orth_err = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in Q)
    Fo2, GQ, glam = riemann_grad(Q, lam)
    gn = tangent_norm(GQ, glam)
    rho = np.diag(lam ** 2)
    # frame error: W_i^* W_i should equal rho
    frame_err = max(float(np.max(np.abs(W[i].conj().T @ W[i] - rho))) for i in range(m))
    return {
        "m": m, "r": r,
        "Fo": float(Fo),
        "Fo_recomputed_obj_grad": float(Fo2),
        "max_pair_fro": float(max_fro),
        "max_pair_maxabs": float(max_abs),
        "sum_pair_fro": float(total),
        "orthogonality_error": float(orth_err),
        "frame_error_vs_diag_lam2": float(frame_err),
        "rho_eigs_sorted": [float(x) for x in np.sort(lam ** 2)[::-1]],
        "lam_sorted_abs": [float(x) for x in np.sort(np.abs(lam))[::-1]],
        "stationarity_grad_norm": float(gn),
        "pair_residual_fro": pair_res,
        "pair_residual_maxabs": pair_maxabs,
    }


def save_frames_npz(path, Q, lam, meta=None):
    """Save Q (m,49,r) complex128 and lam (r,) float64 to .npz plus manifest
    with shape/dtype/sha256 for each array."""
    Qa = np.asarray(Q, dtype=np.complex128)
    la = np.asarray(lam, dtype=np.float64)
    np.savez(path, Q=Qa, lam=la)
    man = {
        "npz": os.path.basename(path),
        "Q": {"shape": list(Qa.shape), "dtype": str(Qa.dtype),
              "sha256": hashlib.sha256(np.ascontiguousarray(Qa).tobytes()).hexdigest()},
        "lam": {"shape": list(la.shape), "dtype": str(la.dtype),
                "sha256": hashlib.sha256(np.ascontiguousarray(la).tobytes()).hexdigest()},
        "meta": meta or {},
        "W_note": "W_i = Q_i diag(lam); rho = diag(lam^2); betas_i^u = w_i^u (w_i^u)^* where row u of W_i is (w_i^u)^*.",
    }
    with open(path + ".manifest.json", "w") as fh:
        json.dump(man, fh, indent=2)
    return man


def load_frames_npz(path):
    z = np.load(path)
    return z["Q"], z["lam"]


def json_dump(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=2)
    os.replace(tmp, path)


# ---------------------------------------------------------------------------
# fast batched (numpy-vectorised) implementations for the broad sweep
# ---------------------------------------------------------------------------

M4 = M[None, :, None, :]


def orthonormalize_batch(A):
    """Polar retraction of a stack A (m, 49, r) (batched SVD)."""
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    return U @ Vh


def objective_fast(Q, lam):
    """Vectorised Fo(Q, lam); Q array-like (m,49,r), lam (r,)."""
    Qa = np.asarray(Q, dtype=np.complex128)
    A = Qa * lam[None, None, :]
    m, nv, r = A.shape
    X = A.reshape(m * nv, r)
    G4 = (X @ X.conj().T).reshape(m, nv, m, nv)
    K = G4 * M4
    total = float(np.sum(K.real ** 2 + K.imag ** 2))
    idx = np.arange(m)
    Kd = K[idx, :, idx, :]
    diag = float(np.sum(Kd.real ** 2 + Kd.imag ** 2))
    return total - diag


def objective_grad_W_fast(W):
    """Vectorised Fo and Wirtinger gradient for W array (m,49,r)."""
    W = np.asarray(W, dtype=np.complex128)
    m, nv, r = W.shape
    X = W.reshape(m * nv, r)
    G4 = (X @ X.conj().T).reshape(m, nv, m, nv)
    K = G4 * M4
    total = float(np.sum(K.real ** 2 + K.imag ** 2))
    idx = np.arange(m)
    Kd = K[idx, :, idx, :]
    diag = float(np.sum(Kd.real ** 2 + Kd.imag ** 2))
    Fo = total - diag
    K[idx, :, idx, :] = 0.0
    Gout = 2.0 * (K.reshape(m * nv, m * nv) @ X).reshape(m, nv, r)
    return Fo, Gout


def obj_grad_fast(Q, lam):
    """Vectorised Fo, tangent Q-gradient (old scaling), Euclidean lam-grad."""
    Qa = np.asarray(Q, dtype=np.complex128)
    A = Qa * lam[None, None, :]
    Fo, Gw = objective_grad_W_fast(A)
    H = Gw * lam[None, None, :]
    Ah = Qa.conj().transpose(0, 2, 1) @ H
    Ah = 0.5 * (Ah + Ah.conj().transpose(0, 2, 1))
    GQ = H - Qa @ Ah
    gl = np.real(np.einsum("iua,iua->a", Qa.conj(), Gw))
    return Fo, GQ, 2.0 * gl


def riemann_grad_fast(Q, lam):
    Fo, GQ, gl_e = obj_grad_fast(Q, lam)
    GQ = 2.0 * GQ
    glam = gl_e - float(np.dot(lam, gl_e)) * lam
    return Fo, GQ, glam


def batch_inner(AQ, Alam, BQ, Blam):
    return float(np.real(np.sum(AQ.conj() * BQ)) + np.dot(Alam, Blam))


def batch_norm(AQ, Alam):
    return math.sqrt(max(0.0, batch_inner(AQ, Alam, AQ, Alam)))


def retract_fast(Q, lam, dQ, dlam, alpha):
    Qn = orthonormalize_batch(Q + alpha * dQ)
    ln = lam + alpha * dlam
    n = float(np.linalg.norm(ln))
    if n < 1e-300:
        ln = lam.copy()
        n = 1.0
    return Qn, ln / n


def stiefel_project_batch(Q, A):
    Ah = Q.conj().transpose(0, 2, 1) @ A
    Ah = 0.5 * (Ah + Ah.conj().transpose(0, 2, 1))
    return A - Q @ Ah


def adam_stiefel_fast(Q0, lam0, steps=700, lr=0.01, wd=0.0):
    """Batched Adam identical in update semantics to adam_stiefel."""
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    lam = np.array(lam0, dtype=np.float64, copy=True)
    m, nv, r = Q.shape
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    ml = np.zeros(r)
    vl = np.zeros(r)
    best_Fo = float("inf")
    best_Q = Q.copy()
    best_lam = lam.copy()
    initial_Fo = None
    final_Fo = None
    diverged = False
    for t in range(1, steps + 1):
        Fo, GQ, gl = obj_grad_fast(Q, lam)
        if not np.isfinite(Fo):
            diverged = True
            break
        if initial_Fo is None:
            initial_Fo = Fo
        final_Fo = Fo
        if Fo < best_Fo:
            best_Fo = Fo
            best_Q = Q.copy()
            best_lam = lam.copy()
        mQ = 0.9 * mQ + 0.1 * GQ
        vQ = 0.999 * vQ + 0.001 * (np.abs(GQ) ** 2)
        upd = (mQ / (1 - 0.9 ** t)) / (np.sqrt(vQ / (1 - 0.999 ** t)) + 1e-12)
        Q = orthonormalize_batch(Q - lr * upd)
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    if initial_Fo is None:
        return {"best_Fo": float("inf"), "diverged": True, "steps_done": 0}
    Fo_check, _, _ = obj_grad_fast(best_Q, best_lam)
    orth_err = float(np.max(np.abs(best_Q.conj().transpose(0, 2, 1) @ best_Q - np.eye(r)[None, :, :])))
    return {
        "best_Fo": float(best_Fo),
        "Fo_recomputed": float(Fo_check),
        "initial_Fo": float(initial_Fo),
        "final_Fo": float(final_Fo),
        "best_lam": [float(x) for x in best_lam],
        "orthogonality_error": overall_orth_err(best_Q),
        "steps_done": steps if not diverged else t - 1,
        "diverged": diverged,
        "best_Q": best_Q,
    }


def overall_orth_err(Q):
    Q = np.asarray(Q)
    m, nv, r = Q.shape
    return float(np.max(np.abs(Q.conj().transpose(0, 2, 1) @ Q - np.eye(r)[None, :, :])))


def riemannian_cg_fast(Q0, lam0, max_iter=1500, tol=1e-13, c1=1e-4,
                       alpha_init=1.0, max_backtrack=60, verbose=False):
    """Batched Riemannian CG (PR+, projection transport, Armijo, polar)."""
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    lam = np.array(lam0, dtype=np.float64, copy=True)
    lam = lam / float(np.linalg.norm(lam))
    Fo, GQ, glam = riemann_grad_fast(Q, lam)
    best = (Fo, Q.copy(), lam.copy())
    gnorm = batch_norm(GQ, glam)
    dQ = -GQ.copy()
    dlam = -glam.copy()
    alpha = float(alpha_init)
    it_done = 0
    for k in range(max_iter):
        if gnorm <= tol:
            break
        gd = batch_inner(GQ, glam, dQ, dlam)
        if gd >= 0:
            dQ = -GQ.copy()
            dlam = -glam.copy()
            gd = -gnorm * gnorm
            alpha = min(alpha, 1.0)
        accepted = False
        a = alpha
        for _bt in range(max_backtrack):
            Qn, lamn = retract_fast(Q, lam, dQ, dlam, a)
            Fn = objective_fast(Qn, lamn)
            if np.isfinite(Fn) and Fn <= Fo + c1 * a * gd:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            dQ = -GQ.copy()
            dlam = -glam.copy()
            a = 1e-8
            Qn, lamn = retract_fast(Q, lam, dQ, dlam, a)
            Fn = objective_fast(Qn, lamn)
            if not (np.isfinite(Fn) and Fn < Fo):
                break
        Fn, GQn, glamn = riemann_grad_fast(Qn, lamn)
        it_done = k + 1
        GQold_tr = stiefel_project_batch(Qn, GQ)
        glam_old_tr = _sphere_project(glam, lamn)
        dQ_tr = stiefel_project_batch(Qn, dQ)
        dlam_tr = _sphere_project(dlam, lamn)
        num = batch_inner(GQn, glamn, GQn - GQold_tr, glamn - glam_old_tr)
        beta = max(0.0, num / max(gnorm * gnorm, 1e-300))
        Q, lam, Fo, GQ, glam = Qn, lamn, Fn, GQn, glamn
        gnorm = batch_norm(GQ, glam)
        dQ = -GQ + beta * dQ_tr
        dlam = -glam + beta * dlam_tr
        gdnew = batch_inner(GQ, glam, dQ, dlam)
        if gdnew >= 0:
            dQ = -GQ.copy()
            dlam = -glam.copy()
        alpha = min(1.0, 2.0 * a) if a < 0.5 else 1.0
        if Fo < best[0]:
            best = (Fo, Q.copy(), lam.copy())
        if verbose and (k % 100 == 0):
            print("    cg it=%d Fo=%.6g |g|=%.3g a=%.3g" % (k, Fo, gnorm, a), flush=True)
    Fb, GQb, glamb = riemann_grad_fast(best[1], best[2])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fb),
        "stationarity_grad_norm": float(batch_norm(GQb, glamb)),
        "iterations": int(it_done),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": overall_orth_err(best[1]),
        "history_first": float(Fo),
        "history_last": float(best[0]),
        "best_Q": best[1],
    }


def riemannian_gd_bb_fast(Q0, lam0, max_iter=1500, tol=1e-13, c1=1e-4,
                          alpha_max=10.0, verbose=False):
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    lam = np.array(lam0, dtype=np.float64, copy=True)
    lam = lam / float(np.linalg.norm(lam))
    Fo, GQ, glam = riemann_grad_fast(Q, lam)
    best = (Fo, Q.copy(), lam.copy())
    gnorm = batch_norm(GQ, glam)
    alpha = 0.5 / max(gnorm, 1.0) if gnorm > 1 else 0.5
    it_done = 0
    for k in range(max_iter):
        if gnorm <= tol:
            break
        dQ = -GQ.copy()
        dlam = -glam.copy()
        gd = -gnorm * gnorm
        a = min(alpha, alpha_max)
        accepted = False
        for _bt in range(50):
            Qn, lamn = retract_fast(Q, lam, dQ, dlam, a)
            Fn = objective_fast(Qn, lamn)
            if np.isfinite(Fn) and Fn <= Fo + c1 * a * gd:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            break
        Fn, GQn, glamn = riemann_grad_fast(Qn, lamn)
        sQ = stiefel_project_batch(Qn, a * dQ)
        slam = _sphere_project(a * dlam, lamn)
        GQold_tr = stiefel_project_batch(Qn, GQ)
        glam_old_tr = _sphere_project(glam, lamn)
        yQ = GQn - GQold_tr
        ylam = glamn - glam_old_tr
        sy = batch_inner(sQ, slam, yQ, ylam)
        ss = batch_inner(sQ, slam, sQ, slam)
        yy = batch_inner(yQ, ylam, yQ, ylam)
        if sy > 1e-300:
            alpha = ss / sy
        elif yy > 1e-300:
            alpha = sy / yy
        else:
            alpha = 1.0
        alpha = min(max(alpha, 1e-12), alpha_max)
        Q, lam, Fo, GQ, glam = Qn, lamn, Fn, GQn, glamn
        gnorm = batch_norm(GQ, glam)
        it_done = k + 1
        if Fo < best[0]:
            best = (Fo, Q.copy(), lam.copy())
        if verbose and (k % 200 == 0):
            print("    gdbb it=%d Fo=%.6g |g|=%.3g a=%.3g" % (k, Fo, gnorm, alpha), flush=True)
    Fb, GQb, glamb = riemann_grad_fast(best[1], best[2])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fb),
        "stationarity_grad_norm": float(batch_norm(GQb, glamb)),
        "iterations": int(it_done),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": overall_orth_err(best[1]),
        "history_first": float(Fo),
        "history_last": float(best[0]),
        "best_Q": best[1],
    }


# ---------------------------------------------------------------------------
# v2: pair-batched gradients + Gram-eigh polar retraction (faster on CPU)
# ---------------------------------------------------------------------------

def objective_pairs(Wa):
    """Fo(W) for W array (m,49,r), pair-batched over message distance d."""
    m = Wa.shape[0]
    Fo = 0.0
    for d in range(1, m):
        I = np.arange(0, m - d)
        J = I + d
        A = Wa[I]
        B = Wa[J]
        K = M[None] * (A @ B.conj().transpose(0, 2, 1))
        Fo += 2.0 * float(np.sum(K.real ** 2 + K.imag ** 2))
    return Fo


def objective_grad_pairs_W(Wa):
    """Fo and Wirtinger gradient G_i = dFo/d conj(W_i), pair-batched."""
    m, nv, r = Wa.shape
    G = np.zeros_like(Wa)
    Fo = 0.0
    for d in range(1, m):
        I = np.arange(0, m - d)
        J = I + d
        A = Wa[I]
        B = Wa[J]
        K = M[None] * (A @ B.conj().transpose(0, 2, 1))
        Fo += 2.0 * float(np.sum(K.real ** 2 + K.imag ** 2))
        G[I] += 2.0 * (K @ B)
        G[J] += 2.0 * (K.conj().transpose(0, 2, 1) @ A)
    return Fo, G


def obj_grad_pairs(Q, lam):
    """Fo, tangent Q-gradient (old half scaling), Euclidean lam-gradient."""
    Qa = np.asarray(Q, dtype=np.complex128)
    Wa = Qa * lam[None, None, :]
    Fo, Gw = objective_grad_pairs_W(Wa)
    H = Gw * lam[None, None, :]
    Ah = Qa.conj().transpose(0, 2, 1) @ H
    Ah = 0.5 * (Ah + Ah.conj().transpose(0, 2, 1))
    GQ = H - Qa @ Ah
    gl = np.real(np.einsum("iua,iua->a", Qa.conj(), Gw))
    return Fo, GQ, 2.0 * gl


def riemann_grad_pairs(Q, lam):
    Fo, GQ, gl_e = obj_grad_pairs(Q, lam)
    GQ = 2.0 * GQ
    glam = gl_e - float(np.dot(lam, gl_e)) * lam
    return Fo, GQ, glam


def objective_pairs_q(Q, lam):
    return objective_pairs(np.asarray(Q, dtype=np.complex128) * lam[None, None, :])


def retract_eigh(Q, lam, dQ, dlam, alpha):
    """Polar retraction via Gram eigendecomposition (falls back to SVD)."""
    A = Q + alpha * dQ
    G = A.conj().transpose(0, 2, 1) @ A
    w, V = np.linalg.eigh(G)
    if float(np.min(w)) <= 1e-14:
        return retract_fast(Q, lam, dQ, dlam, alpha)
    Minv = (V * (1.0 / np.sqrt(w))[:, None, :]) @ V.conj().transpose(0, 2, 1)
    Qn = A @ Minv
    ln = lam + alpha * dlam
    n = float(np.linalg.norm(ln))
    if n < 1e-300:
        ln = lam.copy()
        n = 1.0
    return Qn, ln / n


def objective_v2(Q, lam):
    return objective_pairs_q(Q, lam)


def polar_eigh_batch(A):
    """Polar factor of a stack A (m,49,r) via Gram eigendecomposition."""
    G = A.conj().transpose(0, 2, 1) @ A
    w, V = np.linalg.eigh(G)
    if float(np.min(w)) <= 1e-13:
        return orthonormalize_batch(A)
    Minv = (V * (1.0 / np.sqrt(w))[:, None, :]) @ V.conj().transpose(0, 2, 1)
    return A @ Minv


def adam_stiefel_v2(Q0, lam0, steps=700, lr=0.01, wd=0.0):
    """Batched Adam with pair-batched gradient and Gram-eigh polar retraction.
    Same update semantics as the baseline adam_stiefel (positive-sphere lam)."""
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    lam = np.array(lam0, dtype=np.float64, copy=True)
    m, nv, r = Q.shape
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    ml = np.zeros(r)
    vl = np.zeros(r)
    best_Fo = float("inf")
    best_Q = Q.copy()
    best_lam = lam.copy()
    initial_Fo = None
    final_Fo = None
    diverged = False
    for t in range(1, steps + 1):
        Fo, GQ, gl = obj_grad_pairs(Q, lam)
        if not np.isfinite(Fo):
            diverged = True
            break
        if initial_Fo is None:
            initial_Fo = Fo
        final_Fo = Fo
        if Fo < best_Fo:
            best_Fo = Fo
            best_Q = Q.copy()
            best_lam = lam.copy()
        mQ = 0.9 * mQ + 0.1 * GQ
        vQ = 0.999 * vQ + 0.001 * (np.abs(GQ) ** 2)
        upd = (mQ / (1 - 0.9 ** t)) / (np.sqrt(vQ / (1 - 0.999 ** t)) + 1e-12)
        Q = polar_eigh_batch(Q - lr * upd)
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    if initial_Fo is None:
        return {"best_Fo": float("inf"), "diverged": True, "steps_done": 0}
    Fo_check, _, _ = obj_grad_pairs(best_Q, best_lam)
    return {
        "best_Fo": float(best_Fo),
        "Fo_recomputed": float(Fo_check),
        "initial_Fo": float(initial_Fo),
        "final_Fo": float(final_Fo),
        "best_lam": [float(x) for x in best_lam],
        "orthogonality_error": overall_orth_err(best_Q),
        "steps_done": steps if not diverged else t - 1,
        "diverged": diverged,
        "best_Q": best_Q,
    }


def riemannian_cg_v2(Q0, lam0, max_iter=1500, tol=1e-12, c1=1e-4,
                     alpha_init=1.0, max_backtrack=60, verbose=False):
    """Riemannian CG (PR+, projection transport, Armijo, polar-eigh)."""
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    lam = np.array(lam0, dtype=np.float64, copy=True)
    lam = lam / float(np.linalg.norm(lam))
    Fo, GQ, glam = riemann_grad_pairs(Q, lam)
    best = (Fo, Q.copy(), lam.copy())
    gnorm = batch_norm(GQ, glam)
    dQ = -GQ.copy()
    dlam = -glam.copy()
    alpha = float(alpha_init)
    it_done = 0
    for k in range(max_iter):
        if gnorm <= tol:
            break
        gd = batch_inner(GQ, glam, dQ, dlam)
        if gd >= 0:
            dQ = -GQ.copy()
            dlam = -glam.copy()
            gd = -gnorm * gnorm
            alpha = min(alpha, 1.0)
        accepted = False
        a = alpha
        for _bt in range(max_backtrack):
            Qn, lamn = retract_eigh(Q, lam, dQ, dlam, a)
            Fn = objective_pairs_q(Qn, lamn)
            if np.isfinite(Fn) and Fn <= Fo + c1 * a * gd:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            dQ = -GQ.copy()
            dlam = -glam.copy()
            a = 1e-8
            Qn, lamn = retract_eigh(Q, lam, dQ, dlam, a)
            Fn = objective_pairs_q(Qn, lamn)
            if not (np.isfinite(Fn) and Fn < Fo):
                break
        Fn, GQn, glamn = riemann_grad_pairs(Qn, lamn)
        it_done = k + 1
        GQold_tr = stiefel_project_batch(Qn, GQ)
        glam_old_tr = _sphere_project(glam, lamn)
        dQ_tr = stiefel_project_batch(Qn, dQ)
        dlam_tr = _sphere_project(dlam, lamn)
        num = batch_inner(GQn, glamn, GQn - GQold_tr, glamn - glam_old_tr)
        beta = max(0.0, num / max(gnorm * gnorm, 1e-300))
        Q, lam, Fo, GQ, glam = Qn, lamn, Fn, GQn, glamn
        gnorm = batch_norm(GQ, glam)
        dQ = -GQ + beta * dQ_tr
        dlam = -glam + beta * dlam_tr
        gdnew = batch_inner(GQ, glam, dQ, dlam)
        if gdnew >= 0:
            dQ = -GQ.copy()
            dlam = -glam.copy()
        alpha = min(1.0, 2.0 * a) if a < 0.5 else 1.0
        if Fo < best[0]:
            best = (Fo, Q.copy(), lam.copy())
        if verbose and (k % 100 == 0):
            print("    cg2 it=%d Fo=%.6g |g|=%.3g a=%.3g" % (k, Fo, gnorm, a), flush=True)
    Fb, GQb, glamb = riemann_grad_pairs(best[1], best[2])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fb),
        "stationarity_grad_norm": float(batch_norm(GQb, glamb)),
        "iterations": int(it_done),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": overall_orth_err(best[1]),
        "history_first": float(Fo),
        "history_last": float(best[0]),
        "best_Q": best[1],
    }


def riemannian_gd_bb_v2(Q0, lam0, max_iter=1500, tol=1e-12, c1=1e-4,
                        alpha_max=10.0, verbose=False):
    """Riemannian gradient descent with Barzilai-Borwein step + Armijo guard."""
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    lam = np.array(lam0, dtype=np.float64, copy=True)
    lam = lam / float(np.linalg.norm(lam))
    Fo, GQ, glam = riemann_grad_pairs(Q, lam)
    best = (Fo, Q.copy(), lam.copy())
    gnorm = batch_norm(GQ, glam)
    alpha = 0.5 / max(gnorm, 1.0) if gnorm > 1 else 0.5
    it_done = 0
    for k in range(max_iter):
        if gnorm <= tol:
            break
        dQ = -GQ.copy()
        dlam = -glam.copy()
        gd = -gnorm * gnorm
        a = min(alpha, alpha_max)
        accepted = False
        for _bt in range(50):
            Qn, lamn = retract_eigh(Q, lam, dQ, dlam, a)
            Fn = objective_pairs_q(Qn, lamn)
            if np.isfinite(Fn) and Fn <= Fo + c1 * a * gd:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            break
        Fn, GQn, glamn = riemann_grad_pairs(Qn, lamn)
        sQ = stiefel_project_batch(Qn, a * dQ)
        slam = _sphere_project(a * dlam, lamn)
        GQold_tr = stiefel_project_batch(Qn, GQ)
        glam_old_tr = _sphere_project(glam, lamn)
        yQ = GQn - GQold_tr
        ylam = glamn - glam_old_tr
        sy = batch_inner(sQ, slam, yQ, ylam)
        ss = batch_inner(sQ, slam, sQ, slam)
        yy = batch_inner(yQ, ylam, yQ, ylam)
        if sy > 1e-300:
            alpha = ss / sy
        elif yy > 1e-300:
            alpha = sy / yy
        else:
            alpha = 1.0
        alpha = min(max(alpha, 1e-12), alpha_max)
        Q, lam, Fo, GQ, glam = Qn, lamn, Fn, GQn, glamn
        gnorm = batch_norm(GQ, glam)
        it_done = k + 1
        if Fo < best[0]:
            best = (Fo, Q.copy(), lam.copy())
        if verbose and (k % 200 == 0):
            print("    gdbb2 it=%d Fo=%.6g |g|=%.3g a=%.3g" % (k, Fo, gnorm, alpha), flush=True)
    Fb, GQb, glamb = riemann_grad_pairs(best[1], best[2])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fb),
        "stationarity_grad_norm": float(batch_norm(GQb, glamb)),
        "iterations": int(it_done),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": overall_orth_err(best[1]),
        "history_first": float(Fo),
        "history_last": float(best[0]),
        "best_Q": best[1],
    }


def lbfgsb_penalised_v2(Q0, lam0, maxiter=800, mu_st=10.0, mu_lam=10.0,
                        ftol=1e-16, gtol=1e-11, verbose=False):
    """L-BFGS-B on Euclidean (Re Q, Im Q, lam) with quadratic Stiefel/sphere
    penalties, pair-batched objective/gradient.  Result is polar-projected and
    normalised; the true manifold Fo is reported."""
    from scipy.optimize import minimize

    Qa = np.asarray(Q0, dtype=np.complex128)
    lam0 = np.asarray(lam0, dtype=np.float64)
    m, nv, r = Qa.shape
    x0 = _pack([Qa[i].copy() for i in range(m)], lam0.copy())
    I_r = np.eye(r, dtype=np.complex128)
    calls = {"n": 0}

    def fg(x):
        Q, lam = _unpack(x, m, r)
        Qst = np.stack(Q)
        Wa = Qst * lam[None, None, :]
        Fo, Gw = objective_grad_pairs_W(Wa)
        fpen = Fo
        P = Qst.conj().transpose(0, 2, 1) @ Qst - I_r[None, :, :]
        fpen += mu_st * float(np.real(np.sum(P * P)))
        gQc = Gw * lam[None, None, :] + 2.0 * mu_st * (Qst @ P)
        nls = float(np.dot(lam, lam)) - 1.0
        fpen += mu_lam * nls * nls
        gl = np.real(np.einsum("iua,iua->a", Qst.conj(), Gw))
        glam = 2.0 * gl + 4.0 * mu_lam * nls * lam
        parts = []
        for i in range(m):
            parts.append((2.0 * gQc[i].real).ravel())
        for i in range(m):
            parts.append((2.0 * gQc[i].imag).ravel())
        parts.append(glam)
        calls["n"] += 1
        return float(fpen), np.concatenate(parts)

    res = minimize(fg, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": int(maxiter), "maxfun": 200000,
                            "ftol": ftol, "gtol": gtol, "maxls": 50})
    Qr, lamr = _unpack(res.x, m, r)
    Qn = np.stack(Qr)
    Qp = orthonormalize_batch(Qn)
    np_ = float(np.linalg.norm(lamr))
    lamp = lamr / np_ if np_ > 1e-300 else lamr
    Fo = objective_pairs_q(Qp, lamp)
    orth_err = overall_orth_err(Qp)
    return {
        "best_Fo": float(Fo),
        "Fo_recomputed": float(Fo),
        "raw_penalised_value": float(res.fun),
        "lam_norm_raw": np_,
        "iterations": int(res.nit),
        "nit": int(res.nit),
        "nfev": int(getattr(res, "nfev", calls["n"])),
        "success": bool(res.success),
        "message": str(res.message),
        "best_lam": [float(x) for x in lamp],
        "best_Q": Qp,
        "raw_orth_err": float(orth_err),
    }


def audit_v2(Q, lam):
    """Fast audit of a (Q,lam) point: Fo, per-pair residuals, lam spectrum,
    orthonormality, stationarity."""
    Q = np.asarray(Q, dtype=np.complex128)
    lam = np.asarray(lam, dtype=np.float64)
    m, nv, r = Q.shape
    Wa = Q * lam[None, None, :]
    Fo = objective_pairs(Wa)
    pair_fro = {}
    pair_maxabs = {}
    max_fro = 0.0
    max_abs = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (Wa[i] @ Wa[j].conj().T)
            fr = float(np.sqrt(np.sum(K.real ** 2 + K.imag ** 2)))
            ma = float(np.max(np.abs(K)))
            pair_fro["%d-%d" % (i, j)] = fr
            pair_maxabs["%d-%d" % (i, j)] = ma
            max_fro = max(max_fro, fr)
            max_abs = max(max_abs, ma)
    Fo2, GQ, glam = riemann_grad_pairs(Q, lam)
    rho = np.diag(lam ** 2)
    frame_err = 0.0
    for i in range(m):
        frame_err = max(frame_err, float(np.max(np.abs(Wa[i].conj().T @ Wa[i] - rho))))
    return {
        "m": int(m), "r": int(r),
        "Fo": float(Fo),
        "Fo_recomputed_riemann_grad": float(Fo2),
        "max_pair_fro": float(max_fro),
        "max_pair_maxabs": float(max_abs),
        "sum_pair_fro": float(sum(pair_fro.values())),
        "orthogonality_error": overall_orth_err(Q),
        "frame_error_vs_diag_lam2": float(frame_err),
        "rho_eigs_sorted": [float(x) for x in np.sort(lam ** 2)[::-1]],
        "lam_sorted_abs": [float(x) for x in np.sort(np.abs(lam))[::-1]],
        "stationarity_grad_norm": float(batch_norm(GQ, glam)),
        "pair_residual_fro": pair_fro,
        "pair_residual_maxabs": pair_maxabs,
    }


if __name__ == "__main__":
    print("INDEP", INDEP)
    print("mask sum", int(M.sum()), "edges", len(EDGES))
