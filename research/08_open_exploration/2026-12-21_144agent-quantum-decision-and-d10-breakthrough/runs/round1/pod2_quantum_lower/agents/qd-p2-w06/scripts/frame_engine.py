#!/usr/bin/env python3
"""Rank-one-per-site projective-frame search on C7 strong-square C7 (m=11).

Ansatz (genuine restriction of the unrestricted PSD beta ensemble):
    beta_i^u = w_i^u (w_i^u)^H ,  w_i^u in C^r (or R^r),  W_i in C^{49 x r}
    sum_u beta_i^u = rho  for every message i  (equal across messages)
    Fo(W) = 2 sum_{i<j} || M o (W_i W_j^H) ||_F^2 .

Exact frame parametrisation used here (diagonal-rho gauge is WLOG for the
rank-one ansatz because F_i -> F_i U leaves F_i F_j^H invariant):
    W_i = Q_i diag(lam),  Q_i^H Q_i = I_r,  lam > 0,  sum_a lam_a^2 = 1
so sum_u beta_i^u = diag(lam^2) = rho for every i *exactly*, at every
iterate.  Q_i is obtained from an unconstrained A_i via the polar factor
    Q_i = A_i (A_i^H A_i)^{-1/2}
and we differentiate through the polar factor analytically (see
polar_grad).  lam is parametrised by logits t: lam = exp(t)/||exp(t)||.

Conventions match PRIOR/common/c7sq.py exactly (beta = W_i^u conj(W_i^u)).
"""
from __future__ import annotations

import os
import sys
import json
import time
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
_AGENT = os.path.dirname(HERE)

def _find_prior_c7sq():
    env = os.environ.get("QD_PRIOR_C7SQ")
    if env and os.path.exists(env):
        return env
    p = HERE
    for _ in range(14):
        cand = os.path.join(
            p, "research", "08_open_exploration",
            "2026-12-21_144agent-lower-and-quantum-breakthrough",
            "runs", "round2", "pod4_lower_round2", "common", "c7sq.py")
        if os.path.exists(cand):
            return cand
        p2 = os.path.dirname(p)
        if p2 == p:
            break
        p = p2
    raise FileNotFoundError("cannot locate PRIOR common/c7sq.py; set QD_PRIOR_C7SQ")

C7SQ_PATH = _find_prior_c7sq()
sys.path.insert(0, os.path.dirname(C7SQ_PATH))
import c7sq  # noqa: E402

M = c7sq.M.astype(np.float64)
NV = c7sq.NV
MESSAGES = 11
FOUR = M.copy()
assert int(M.sum()) == 441

# ---------------------------------------------------------------------------
# parameter packing
# ---------------------------------------------------------------------------

class FrameParams:
    """Pack/unpack (A, t) for the polar + softmax frame parametrisation."""

    def __init__(self, r, real=False, m=MESSAGES, nv=NV):
        self.r = int(r)
        self.real = bool(real)
        self.m = int(m)
        self.nv = int(nv)
        self.nA = self.m * self.nv * self.r
        self.n = (self.nA if self.real else 2 * self.nA) + self.r

    def pack(self, A, t):
        A = np.asarray(A, dtype=np.float64 if self.real else np.complex128)
        t = np.asarray(t, dtype=np.float64)
        if self.real:
            return np.concatenate([A.reshape(-1), t])
        return np.concatenate([A.real.reshape(-1), A.imag.reshape(-1), t])

    def unpack(self, p):
        p = np.asarray(p, dtype=np.float64)
        nA = self.nA
        if self.real:
            A = p[:nA].reshape(self.m, self.nv, self.r).copy()
            t = p[nA:nA + self.r].copy()
        else:
            Ar = p[:nA].reshape(self.m, self.nv, self.r)
            Ai = p[nA:2 * nA].reshape(self.m, self.nv, self.r)
            A = Ar + 1j * Ai
            t = p[2 * nA:2 * nA + self.r].copy()
        return A, t


def softmax_unit(t):
    """lam = exp(t)/||exp(t)||_2 (positive, sum lam^2 = 1)."""
    t = np.asarray(t, dtype=np.float64)
    z = np.exp(t - np.max(t))
    return z / np.linalg.norm(z)


def lam_grad_from_gl(gl, lam):
    """chain rule: gradient wrt t given g_lam = dFo/dlam (lam free)."""
    return gl * lam - float(np.dot(gl, lam)) * (lam ** 2)


# ---------------------------------------------------------------------------
# polar factor and objective + analytic gradient
# ---------------------------------------------------------------------------

def polar_q(A, real=False):
    """Q_i = A_i (A_i^H A_i)^{-1/2} for a batch (m,NV,r).

    Returns Q, s (m,r eigenvalues of A^H A), V (m,r,r eigenvectors).
    """
    if real:
        S = np.einsum("iuk,iul->ikl", A, A)
    else:
        S = np.einsum("iuk,iul->ikl", A.conj(), A)
    S = 0.5 * (S + np.swapaxes(S.conj(), -1, -2))
    s, V = np.linalg.eigh(S)
    if real:
        s = np.maximum(s, 1e-300)
    else:
        s = np.maximum(s, 1e-300)
    invsqrt = 1.0 / np.sqrt(s)
    # S^{-1/2} = V diag(invsqrt) V^H
    Vinv = V * invsqrt[:, None, :]
    Sinv = Vinv @ np.swapaxes(V.conj(), -1, -2)
    Q = np.einsum("iuk,ikl->iul", A, Sinv)
    return Q, s, V


def frame_obj_grad_W(W, real=False):
    """Fo(W) = 2 sum_{i<j} ||M o (W_i W_j^H)||_F^2 and Euclidean gradient.

    Convention: dFo = 2 Re tr(G_i^H dW_i) (complex) / 2 tr(G_i^T dW_i) (real).
    """
    m = W.shape[0]
    Fo = 0.0
    Gw = np.zeros_like(W)
    for i in range(m):
        Wi = W[i]
        Gi = Gw[i]
        for j in range(i + 1, m):
            Wj = W[j]
            if real:
                K = M * (Wi @ Wj.T)
            else:
                K = M * (Wi @ Wj.conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            Gi += 2.0 * (K @ Wj)
            if real:
                Gw[j] += 2.0 * (K.T @ Wi)
            else:
                Gw[j] += 2.0 * (K.conj().T @ Wi)
    return Fo, Gw


def obj_grad_params(p, params):
    """Fo(p) and real gradient wrt packed p."""
    A, t = params.unpack(p)
    r = params.r
    real = params.real
    Q, s, V = polar_q(A, real)
    lam = softmax_unit(t)
    W = Q * lam[None, None, :]
    Fo, Gw = frame_obj_grad_W(W, real)
    m, nv = params.m, params.nv
    # gradient wrt lam
    # dFo/dlam_a = 2 Re sum_i (Gw_i^H Q_i)_{aa}
    gl = 2.0 * np.real(np.sum(Gw.conj() * Q, axis=(0, 1)))
    gt = lam_grad_from_gl(gl, lam)
    # gradient wrt A through polar factor (per message)
    GQ = Gw * lam[None, None, :]
    GA = np.empty_like(A)
    for i in range(m):
        si = s[i]
        sq = np.sqrt(si)
        invsq = 1.0 / sq
        Vi = V[i]
        Gt = GQ[i] @ Vi              # (NV, r), gradient in eigenbasis
        At = A[i] @ Vi               # (NV, r)
        C = Gt.conj().T @ At         # (r, r)
        D = sq[:, None] * sq[None, :] * (sq[:, None] + sq[None, :])
        Mm = -C.T / D                # M_ab = -C_{ba}/D_{ab}
        GtA = Gt * invsq[None, :] + At @ (Mm.T + np.conj(Mm))
        GA[i] = GtA @ Vi.conj().T
    # our convention dFo = 2 Re tr(GA^H dA): real-param derivative picks
    # up the factor 2 -> dFo/dx = 2 Re(GA) (real) or 2 (Re, Im)(GA) (complex).
    GA = 2.0 * GA
    if real:
        GA = np.real(GA)
        grad = np.concatenate([GA.reshape(-1), gt])
    else:
        grad = np.concatenate([GA.real.reshape(-1), GA.imag.reshape(-1), gt])
    return Fo, grad


def params_from_QA_t(Q, lam):
    """Build packed params whose polar Q equals Q (A=Q) and t=log(lam)."""
    A = np.asarray(Q, dtype=np.complex128 if np.iscomplexobj(Q) else np.float64)
    return A, np.log(np.maximum(np.asarray(lam, dtype=np.float64), 1e-300))


# ---------------------------------------------------------------------------
# decoding / independent verification via c7sq
# ---------------------------------------------------------------------------

def decode(p, params):
    A, t = params.unpack(p)
    Q, s, V = polar_q(A, params.real)
    lam = softmax_unit(t)
    W = Q * lam[None, None, :]
    if params.real:
        W = np.real(W)
    return A, t, Q, lam, W


def verify_W(W, tol=1e-12):
    rho, betas = c7sq.frame_to_betas(W)
    ver = c7sq.verify_ensemble(rho, betas, tol=tol)
    Fo = c7sq.rank_one_objective(W)
    return rho, betas, ver, Fo


def run_lbfgs(A0, lam0, r, real=False, maxiter=400, maxfun=None,
              ftol=1e-16, gtol=1e-12, maxcor=30, maxls=50, pgtol=None):
    """L-BFGS-B on packed polar+softmax parameters."""
    params = FrameParams(r, real=real)
    t0 = np.log(np.maximum(np.asarray(lam0, dtype=np.float64), 1e-12))
    A0 = np.asarray(A0, dtype=np.float64 if real else np.complex128)
    if real:
        A0 = np.real(A0)
    p0 = params.pack(A0, t0)
    t_start = time.time()
    fun = lambda p: obj_grad_params(p, params)
    opts = dict(maxiter=maxiter, ftol=ftol, gtol=gtol, maxcor=maxcor,
                maxls=maxls)
    if maxfun is not None:
        opts["maxfun"] = int(maxfun)
    res = minimize(fun, p0, jac=True, method="L-BFGS-B", options=opts)
    elapsed = time.time() - t_start
    A, t, Q, lam, W = decode(res.x, params)
    Fo_fn, grad = obj_grad_params(res.x, params)
    Fo_r1 = c7sq.rank_one_objective(W)
    rho, betas, ver, Fo_r2 = verify_W(W)
    rec = {
        "r": int(r), "real": bool(real),
        "Fo_fn": float(Fo_fn), "Fo_rank_one_objective": float(Fo_r1),
        "Fo_verify_rank_one_objective": float(Fo_r2),
        "sum_lam2": float(np.sum(lam ** 2)),
        "lam": [float(x) for x in lam],
        "nit": int(res.nit), "nfev": int(res.nfev),
        "status": int(res.status), "message": str(res.message),
        "seconds": float(elapsed),
        "grad_norm_inf": float(np.max(np.abs(grad))),
        "verify": ver,
    }
    return rec, {"A": A, "t": t, "Q": Q, "lam": lam, "W": W,
                 "rho": rho, "betas": betas, "grad": grad}


def adam_polish(Q0, lam0, r, real=False, steps=200, lr=0.01,
                beta1=0.9, beta2=0.999, eps=1e-8, seed=0):
    """Riemannian projected-Adam (Stiefel retraction by polar) on (Q, lam).

    Mirrors the classic rank-one frame search: Euclidean gradient wrt W,
    projected onto the tangent space of the Stiefel manifold, then polar
    retraction; lam updated by the raw gradient and renormalised.
    """
    m = MESSAGES
    Q = np.asarray(Q0, dtype=np.complex128 if not real else np.float64).copy()
    lam = np.asarray(lam0, dtype=np.float64).copy()
    lam = lam / np.linalg.norm(lam)
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    ml = np.zeros_like(lam)
    vl = np.zeros_like(lam)
    rng = np.random.default_rng(seed)
    best = {"Fo": np.inf}
    for step in range(1, steps + 1):
        W = Q * lam[None, None, :]
        Fo, Gw = frame_obj_grad_W(W, real)
        # gradient wrt Q (Euclidean): Gw * lam ; project to Stiefel tangent
        GQ = 2.0 * (Gw * lam[None, None, :])
        # tangent projection: G - Q sym(Q^H G)
        Aq = np.einsum("iua,iub->iab", Q.conj(), GQ)
        Aq = 0.5 * (Aq + np.swapaxes(Aq.conj(), -1, -2))
        Gtan = GQ - np.einsum("iua,iab->iub", Q, Aq)
        # gradient wrt lam direct
        gl = 2.0 * np.real(np.sum(Gw.conj() * Q, axis=(0, 1)))
        # Adam on tangent (real inner product: complex gradient -> treat as 2 real dof)
        mQ = beta1 * mQ + (1 - beta1) * Gtan
        vQ = beta2 * vQ + (1 - beta2) * (np.abs(Gtan) ** 2)
        mQh = mQ / (1 - beta1 ** step)
        vQh = vQ / (1 - beta2 ** step)
        upd = lr * mQh / (np.sqrt(vQh) + eps)
        Q = Q - upd
        # polar retraction
        Q, _, _ = polar_q(Q, real)
        ml = beta1 * ml + (1 - beta1) * gl
        vl = beta2 * vl + (1 - beta2) * (gl ** 2)
        mlh = ml / (1 - beta1 ** step)
        vlh = vl / (1 - beta2 ** step)
        lam = lam - lr * 0.5 * mlh / (np.sqrt(vlh) + eps)
        lam = np.abs(lam)
        lam = lam / max(np.linalg.norm(lam), 1e-300)
        if Fo < best["Fo"]:
            best = {"Fo": float(Fo), "Q": Q.copy(), "lam": lam.copy()}
    W = best["Q"] * best["lam"][None, None, :]
    return best, W


def alternating_polish(Q0, lam0, r, real=False, sweeps=3, inner_maxiter=40):
    """Block-coordinate (message-by-message) L-BFGS-B polish.

    For each message i, hold all other messages fixed and minimise Fo over
    Q_i (polar parametrisation) at fixed lam.  Then jointly re-optimise.
    """
    m = MESSAGES
    Q = np.asarray(Q0, dtype=np.complex128 if not real else np.float64).copy()
    lam = np.asarray(lam0, dtype=np.float64).copy()
    lam = lam / np.linalg.norm(lam)
    params_full = FrameParams(r, real=real)
    for sw in range(sweeps):
        for i in range(m):
            W = Q * lam[None, None, :]
            # fix others; only Q_i varies
            def f_qi(pi):
                Ai = pi[:2 * NV * r] if not real else pi
                if real:
                    Ai = pi.reshape(NV, r)
                else:
                    n = NV * r
                    Ai = (pi[:n] + 1j * pi[n:2 * n]).reshape(NV, r)
                Qi, si, Vi = polar_q(Ai[None], real)
                Wi = Qi[0] * lam[None, :]
                Fo = 0.0
                Gw = np.zeros_like(Wi)
                for j in range(m):
                    if j == i:
                        continue
                    if real:
                        K = M * (Wi @ W[j].T)
                    else:
                        K = M * (Wi @ W[j].conj().T)
                    Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
                    Gw += 2.0 * (K @ W[j])
                # chain polar gradient for single message
                si = si[0]; Vi = Vi[0]; Gw = Gw[None]
                GQ = Gw * lam[None, None, :]
                Gt = GQ[0] @ Vi
                At = Ai @ Vi
                C = Gt.conj().T @ At
                sq = np.sqrt(si)
                D = sq[:, None] * sq[None, :] * (sq[:, None] + sq[None, :])
                Mm = -C.T / D
                GtA = Gt / sq[None, :] + At @ (Mm.T + np.conj(Mm))
                GA = 2.0 * (GtA @ Vi.conj().T)
                if real:
                    return Fo, np.real(GA).reshape(-1)
                return Fo, np.concatenate([GA.real.reshape(-1), GA.imag.reshape(-1)])
            Ai0 = Q[i].copy()
            p0 = (Ai0.real.reshape(-1) if real else
                  np.concatenate([Ai0.real.reshape(-1), Ai0.imag.reshape(-1)]))
            res = minimize(f_qi, p0, jac=True, method="L-BFGS-B",
                           options=dict(maxiter=inner_maxiter, ftol=1e-15,
                                        gtol=1e-10, maxcor=20, maxls=30))
            if real:
                Ai = res.x.reshape(NV, r)
            else:
                n = NV * r
                Ai = (res.x[:n] + 1j * res.x[n:2 * n]).reshape(NV, r)
            Qi, _, _ = polar_q(Ai[None], real)
            Q[i] = Qi[0]
    # final joint L-BFGS-B
    A = Q.copy()
    rec, data = run_lbfgs(A, lam, r, real=real, maxiter=200,
                          ftol=1e-16, gtol=1e-12, maxcor=40, maxls=50)
    return rec, data


def check_gradient(r=2, real=False, seed=0, ncheck=6, eps=1e-6):
    """Finite-difference validation of obj_grad_params."""
    rng = np.random.default_rng(seed)
    params = FrameParams(r, real=real)
    if real:
        A = rng.normal(size=(MESSAGES, NV, r))
    else:
        A = rng.normal(size=(MESSAGES, NV, r)) + 1j * rng.normal(size=(MESSAGES, NV, r))
    t = rng.normal(size=r) * 0.3
    p = params.pack(A, t)
    Fo, g = obj_grad_params(p, params)
    idx = rng.choice(len(p), size=ncheck, replace=False)
    out = []
    for k in idx:
        pp = p.copy(); pp[k] += eps
        pm = p.copy(); pm[k] -= eps
        fp, _ = obj_grad_params(pp, params)
        fm, _ = obj_grad_params(pm, params)
        fd = (fp - fm) / (2 * eps)
        rel = abs(fd - g[k]) / max(1e-12, abs(fd), abs(g[k]))
        out.append({"idx": int(k), "analytic": float(g[k]), "fd": float(fd),
                    "rel_err": float(rel)})
    return {"real": real, "r": r, "checks": out,
            "max_rel_err": float(max(x["rel_err"] for x in out))}
