#!/usr/bin/env python3
"""Core engine for the qd-p2-w11 d=10 local-dimension search.

Ensemble on C7 (strong product) C7:
  m=11 messages, 49 vertices, rho (r x r) PSD trace 1, beta_i^u PSD r x r,
  sum_u beta_i^u = rho for all i, beta_i^u beta_j^v = 0 for i != j, u ~ v.

Block-frame parametrisation (exact sum by construction):
  Q : (m, 49, s, r) complex with Q_i^* Q_i = I_r for every message i
      (flattening the (49,s) row index).
  lam : (r,) positive, ||lam||_2 = 1, rho = diag(lam^2).
  X_i^u = Q_i^u diag(lam)             (s x r)
  T_i^u = X_i^{u*} X_i^u = beta_i^u    (r x r)
  beta_i^u = Y_i^u Y_i^{u*},  Y_i^u = (X_i^u)^*  (r x s)
  W_i = X_i reshaped (49*s, r); MK = M kron ones(s,s)
  Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2
     = sum_i sum_u Tr(T_i^u (A^u - S_i^u))
with S_i^u = sum_v M_uv T_i^v, A^u = sum_j S_j^u.
K=1 is the rank-one-per-site projective frame W_i (49 x r) (beta_i^u rank 1).
s>=r is the complete general PSD beta ensemble at Schmidt rank r.
Real mode keeps Q real and lam real (only used when explicitly requested).

The gradient is analytically derived and finite-difference validated in
validate_lib.py.  Optimisers: AdaBelief-style Adam on product Stiefel x theta
(lam = softmax-like exp(theta)/||exp(theta)||2) and Riemannian L-BFGS with
polar retraction and vector transport.  A separate residual audit reproduces
the metric of prior common/c7sq.py: max(sum_residual, cross_product_fro_max).
"""
from __future__ import annotations

import hashlib
import json
import os

import numpy as np

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)], dtype=np.float64)
assert (M == M.T).all() and int(M.sum()) == NV * 9
SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
SHIDX = np.zeros((len(SHIFTS), NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(SHIFTS):
    for _u, (_a, _b) in enumerate(VERT):
        SHIDX[_si, _u] = VERT.index(((_a + _d1) % 7, (_b + _d2) % 7))
CONF_U, CONF_V = np.nonzero(M > 0)          # 441 ordered confusable pairs
CONF_U = CONF_U.astype(np.int64)
CONF_V = CONF_V.astype(np.int64)

## ---------------------------------------------------------------------------
## parametrisation helpers
## ---------------------------------------------------------------------------


def lam_from_theta(theta):
    """Softmax-like positive unit vector; invariant under theta -> theta + c."""
    theta = np.asarray(theta, dtype=np.float64)
    z = np.exp(theta - np.max(theta))
    return z / np.sqrt(np.sum(z * z))


def theta_from_lam(lam, eps=1e-12):
    """Inverse of lam_from_theta (up to an additive constant)."""
    lam = np.asarray(lam, dtype=np.float64)
    lam = np.maximum(lam, eps)
    return np.log(lam)


def random_Q(m, s, r, seed, real=False, kind="gauss"):
    rng = np.random.default_rng(seed)
    n = NV * s
    if kind == "gauss":
        if real:
            Z = rng.normal(size=(m, n, r))
        else:
            Z = rng.normal(size=(m, n, r)) + 1j * rng.normal(size=(m, n, r))
    elif kind == "sparse":
        Z = (rng.normal(size=(m, n, r)) + 0j) * (rng.random((m, n, r)) < 0.15)
        if not real:
            Z = Z + 1j * (rng.normal(size=(m, n, r))) * (rng.random((m, n, r)) < 0.15)
    else:
        raise ValueError(kind)
    Q = orthonormalize(Z.reshape(m, n, r))
    return Q.reshape(m, NV, s, r)


def orthonormalize(Q, clamp=1e-13):
    """Polar projection of each message to Stiefel, fast via r x r Gram."""
    Q = np.asarray(Q)
    m = Q.shape[0]
    r = Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    G = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Qf)
    G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    w, V = np.linalg.eigh(G)
    w = np.maximum(w, clamp)
    Ginvhalf = np.matmul(V * (w ** -0.5)[..., None, :],
                         np.conj(np.swapaxes(V, -1, -2)))
    return np.matmul(Qf, Ginvhalf).reshape(Q.shape)


## ---------------------------------------------------------------------------
## objective / gradient
## ---------------------------------------------------------------------------


def objective_grad(Q, theta, need_grad=True, real=False, mode="Fo"):
    """Objective and analytic gradients in the exact block-frame chart.

    mode="Fo": Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2
                    = 2 sum_{i<j} sum_{u~v} Tr(T_i^u T_j^v)
    mode="R" : R  = 2 sum_{i<j} sum_{u~v} ||T_i^u T_j^v||_F^2
                    = 2 sum_{i<j} sum_{u~v} Tr((T_i^u)^2 (T_j^v)^2)
               which is the sum of squared verifier cross residuals
               (cross_product_fro_max^2 <= R/2 and R=2 sum residuals^2).

    Conventions: dF = 4 Re <X B_eff, dX> with B_eff = B (Fo) or
    B_C T + T B_C (R); GQ returned is the Euclidean gradient satisfying
    dF = Re sum conj(GQ)*dQ + gtheta.dtheta (validated by finite differences).
    """
    m = Q.shape[0]
    r = Q.shape[-1]
    lam = lam_from_theta(theta)
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    T = np.matmul(Xh, X)                                  # (m,49,r,r)
    S = np.zeros_like(T)
    for si in range(len(SHIFTS)):
        S += T[:, SHIDX[si], :, :]
    A = S.sum(axis=0)
    B = A[None, :, :, :] - S
    if mode == "Fo":
        F = float(np.einsum("iuab,iuba->", T, B).real)
        Beff = B
    elif mode == "R":
        C = np.matmul(T, T)
        SC = np.zeros_like(C)
        for si in range(len(SHIFTS)):
            SC += C[:, SHIDX[si], :, :]
        AC = SC.sum(axis=0)
        BC = AC[None, :, :, :] - SC
        F = float(np.einsum("iuab,iuba->", C, BC).real)
        Beff = np.matmul(BC, T) + np.matmul(T, BC)
    else:
        raise ValueError(mode)
    if not need_grad:
        return F, None, None
    # dF = 4 Re sum_{i,u} <X Beff, dX>_{F}
    XB = np.matmul(X, Beff)                               # (m,49,s,r)
    GQ = 4.0 * XB * lam[None, None, None, :]
    # gradient wrt theta: gl_b = 4 Re sum_{i,u} (Beff L M)_{bb}, M = Q^* Q
    Mgram = np.matmul(np.conj(np.swapaxes(Q, -1, -2)), Q)  # (m,49,r,r)
    Hmat = lam[None, None, :, None] * Mgram                # L M
    BLM = np.matmul(Beff, Hmat)                            # (m,49,r,r)
    gl = 4.0 * np.einsum("iubb->b", BLM).real
    lamgl = float(np.dot(lam, gl))
    # F is homogeneous degree 4 in lam; on ||lam||=1 the chain rule through
    # lam_c = e^{theta_c}/sqrt(sum e^{2 theta}) gives:
    gtheta = lam * (gl - lam * lamgl)
    return F, GQ, gtheta


def tangent_project(Q, G):
    """Orthogonal projection of Euclidean gradient G onto Stiefel tangent."""
    Qf = Q.reshape(Q.shape[0], -1, Q.shape[-1])
    Gf = G.reshape(G.shape[0], -1, G.shape[-1])
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    Gtan = Gf - np.matmul(Qf, Asym)
    return Gtan.reshape(Q.shape)


def Fo_grad_riemann(Q, theta, mode="Fo"):
    Fo, GQ, gtheta = objective_grad(Q, theta, mode=mode)
    Gt = tangent_project(Q, GQ)
    return Fo, Gt, gtheta


## ---------------------------------------------------------------------------
## frame -> ensemble + residual audit
## ---------------------------------------------------------------------------


def frame_to_arrays(Q, theta):
    """Return lam, rho (r,r), betas (m,49,r,r), W (m,49*s,r)."""
    Q = np.asarray(Q, dtype=np.complex128)
    m, nv, s, r = Q.shape
    lam = lam_from_theta(theta)
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    betas = np.matmul(Xh, X)                             # (m,49,r,r)
    betas = 0.5 * (betas + np.conj(np.swapaxes(betas, -1, -2)))
    rho = betas[0].sum(axis=0)
    rho = 0.5 * (rho + rho.conj().T)
    W = X.reshape(m, nv * s, r)
    return lam, rho, betas, W


def dense_Fo(W):
    """Slow reference Fo = 2 sum_{i<j} ||MK o (W_i W_j^*)||_F^2."""
    W = np.asarray(W)
    m = W.shape[0]
    s = W.shape[1] // NV
    MK = np.kron(M, np.ones((s, s)))
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = MK * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
    return Fo


def _min_eig(x):
    h = 0.5 * (x + x.conj().T)
    return float(np.min(np.linalg.eigvalsh(h)))


def verify_arrays(rho, betas, tol=1e-12, check_eigs=True):
    """Residual audit matching prior common/c7sq.py verify_ensemble."""
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    assert nv == NV and r == r2 and rho.shape == (r, r)
    herr_rho = float(np.max(np.abs(rho - rho.conj().T)))
    herr_beta = float(max(np.max(np.abs(betas[i, u] - betas[i, u].conj().T))
                          for i in range(m) for u in range(nv)))
    sum_res = 0.0
    for i in range(m):
        s = betas[i].sum(axis=0)
        sum_res = max(sum_res, float(np.max(np.abs(s - rho))))
    worst_prod = 0.0
    worst_trace = 0.0
    Rsum = 0.0
    n_pairs = m * (m - 1) // 2 * len(CONF_U)
    for i in range(m):
        for j in range(i + 1, m):
            P = np.einsum("uab,vbc->uvac", betas[i], betas[j])
            vals = P[CONF_U, CONF_V]
            nrms = np.linalg.norm(vals.reshape(len(CONF_U), -1), axis=1)
            Rsum += 2.0 * float(np.sum(nrms ** 2))
            mx = float(nrms.max())
            if mx > worst_prod:
                worst_prod = mx
            if mx > 1e-14:
                trs = np.abs(np.trace(vals, axis1=1, axis2=2))
                if float(trs.max()) > worst_trace:
                    worst_trace = float(trs.max())
    out = {
        "m": int(m), "r": int(r), "dim": int(nv),
        "hermiticity_rho": herr_rho,
        "hermiticity_beta_max": herr_beta,
        "sum_residual": float(sum_res),
        "cross_product_fro_max": float(worst_prod),
        "trace_product_abs_max_nontrivial": float(worst_trace),
        "Rsum_cross_sq": float(Rsum),
        "rms_cross_fro": float(np.sqrt(Rsum / max(2.0 * n_pairs, 1.0))),
    }
    rho_norm = float(np.linalg.norm(rho))
    out["rho_fro"] = rho_norm
    out["sum_residual_rel"] = float(sum_res / max(rho_norm, 1e-300))
    out["cross_product_fro_rel"] = float(worst_prod / max(rho_norm ** 2, 1e-300))
    out["residual_metric"] = float(max(sum_res, worst_prod))
    if check_eigs:
        out["min_eig_rho"] = _min_eig(rho)
        out["min_eig_beta"] = float(min(_min_eig(betas[i, u])
                                        for i in range(m) for u in range(nv)))
    else:
        out["min_eig_rho"] = None
        out["min_eig_beta"] = None
    out["feasible_numeric_1e-12"] = bool(
        herr_rho <= tol and herr_beta <= tol and sum_res <= tol
        and worst_prod <= tol
        and (out["min_eig_rho"] is None or out["min_eig_rho"] >= -tol)
        and (out["min_eig_beta"] is None or out["min_eig_beta"] >= -tol))
    return out


def audit_frame(Q, theta, check_eigs=True, dense_check=False):
    lam, rho, betas, W = frame_to_arrays(Q, theta)
    res = verify_arrays(rho, betas, check_eigs=check_eigs)
    Fo = dense_Fo(W) if (dense_check and Q.shape[2] <= 2) else None
    Fo_fast, _, _ = objective_grad(Q, theta, need_grad=False)
    res["Fo_fast"] = float(Fo_fast)
    res["Fo_dense"] = None if Fo is None else float(Fo)
    res["trace_rho_real"] = float(np.trace(rho).real)
    res["lam"] = np.asarray(lam, dtype=np.float64).tolist()
    res["lam_min"] = float(np.min(lam))
    res["theta"] = np.asarray(theta, dtype=np.float64).tolist()
    return res, rho, betas, W


## ---------------------------------------------------------------------------
## optimisers
## ---------------------------------------------------------------------------


def adam_run(Q0, theta0, steps=1000, lr=0.02, lr_decay="cosine",
             min_lr_ratio=0.02, beta1=0.9, beta2=0.999, eps=1e-12,
             log_every=0, callback=None, best_tol=None, mode="Fo"):
    """Adam on product Stiefel x R^r (theta parametrisation of lam)."""
    Q = np.asarray(Q0, dtype=np.complex128).copy()
    theta = np.asarray(theta0, dtype=np.float64).copy()
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q, dtype=np.float64)
    mt = np.zeros_like(theta)
    vt = np.zeros_like(theta)
    best = {"Fo": float("inf"), "Q": Q.copy(), "theta": theta.copy(), "step": 0}
    hist = []
    for t in range(1, steps + 1):
        Fo, Gt, gt = Fo_grad_riemann(Q, theta, mode=mode)
        if Fo < best["Fo"]:
            best = {"Fo": float(Fo), "Q": Q.copy(), "theta": theta.copy(),
                    "step": t}
        hist.append(float(Fo))
        if callback is not None and log_every and (t % log_every == 0):
            callback(t, Fo)
        if lr_decay == "cosine":
            lr_t = lr * (min_lr_ratio + (1.0 - min_lr_ratio) * 0.5 *
                         (1.0 + np.cos(np.pi * (t - 1) / steps)))
        elif lr_decay == "const":
            lr_t = lr
        else:
            lr_t = lr
        mQ = beta1 * mQ + (1 - beta1) * Gt
        vQ = beta2 * vQ + (1 - beta2) * (np.abs(Gt) ** 2)
        mhat = mQ / (1 - beta1 ** t)
        vhat = vQ / (1 - beta2 ** t)
        Q = orthonormalize(Q - lr_t * mhat / (np.sqrt(vhat) + eps))
        mt = beta1 * mt + (1 - beta1) * gt
        vt = beta2 * vt + (1 - beta2) * (gt ** 2)
        mhat_t = mt / (1 - beta1 ** t)
        vhat_t = vt / (1 - beta2 ** t)
        theta = theta - lr_t * mhat_t / (np.sqrt(vhat_t) + eps)
        theta = theta - np.mean(theta)
        # clamp extreme theta shifts (lam components can still become tiny)
        theta = np.clip(theta, -60.0, 60.0)
        theta = theta - np.mean(theta)
    Fo, _, _ = objective_grad(Q, theta, need_grad=False, mode=mode)
    if Fo < best["Fo"]:
        best = {"Fo": float(Fo), "Q": Q.copy(), "theta": theta.copy(),
                "step": steps}
    return {"best_Fo": float(best["Fo"]), "Q": best["Q"],
            "theta": best["theta"], "best_step": int(best["step"]),
            "final_Fo": float(Fo), "final_Q": Q, "final_theta": theta,
            "history": hist}


def _inner(aQ, at, bQ, bt):
    """Riemannian inner product: Re sum conj(a)*b on Q + dot on theta."""
    return float(np.sum((np.conj(aQ) * bQ).real) + np.dot(at, bt))


def riemann_lbfgs(Q0, theta0, max_iter=2000, m_mem=15, c1=1e-4,
                  max_step=10.0, gtol=1e-14, ftol=1e-18, verbose=False,
                  log_every=0, mode="Fo"):
    """Riemannian L-BFGS on Stiefel^m x R^r (theta chart), Armijo backtrack."""
    Q = np.asarray(Q0, dtype=np.complex128).copy()
    theta = np.asarray(theta0, dtype=np.float64).copy()
    Fo, GQ, gt = Fo_grad_riemann(Q, theta, mode=mode)
    hist = [float(Fo)]
    mem = []          # list of dicts sQ,st,yQ,yt
    nfail = 0
    for it in range(1, max_iter + 1):
        gnrm = float(np.sqrt(max(_inner(GQ, gt, GQ, gt), 0.0)))
        if gnrm < gtol:
            break
        # two-loop recursion
        qQ = GQ.copy()
        qt = gt.copy()
        alphas = []
        for d in reversed(mem):
            sy = _inner(d["sQ"], d["st"], d["yQ"], d["yt"])
            if sy <= 1e-300:
                alphas.append(0.0)
                continue
            a = _inner(d["sQ"], d["st"], qQ, qt) / sy
            alphas.append(a)
            qQ = qQ - a * d["yQ"]
            qt = qt - a * d["yt"]
        if mem:
            last = mem[-1]
            yy = _inner(last["yQ"], last["yt"], last["yQ"], last["yt"])
            sy = _inner(last["sQ"], last["st"], last["yQ"], last["yt"])
            gamma = sy / yy if yy > 1e-300 else 1.0
        else:
            gamma = 1.0
        rQ = gamma * qQ
        rt = gamma * qt
        for d, a in zip(mem, reversed(alphas)):
            sy = _inner(d["sQ"], d["st"], d["yQ"], d["yt"])
            if sy <= 1e-300:
                continue
            b = _inner(d["yQ"], d["yt"], rQ, rt) / sy
            rQ = rQ + (a - b) * d["sQ"]
            rt = rt + (a - b) * d["st"]
        pQ = -rQ
        pt = -rt
        gd = _inner(GQ, gt, pQ, pt)
        if gd >= 0.0:                     # not descent -> steepest descent
            pQ = -GQ
            pt = -gt
            gd = -_inner(GQ, gt, GQ, gt)
            mem = []
        # cap step length in parameter norm
        pnrm = float(np.sqrt(max(_inner(pQ, pt, pQ, pt), 0.0)))
        alpha = 1.0
        if pnrm > max_step:
            alpha = max_step / pnrm
        ok = False
        for _ls in range(40):
            Qnew = orthonormalize(Q + alpha * pQ)
            tnew = theta + alpha * pt
            Fnew, GQnew, gtnew = Fo_grad_riemann(Qnew, tnew, mode=mode)
            if np.isfinite(Fnew) and Fnew <= Fo + c1 * alpha * gd:
                ok = True
                break
            alpha *= 0.5
        if not ok:
            nfail += 1
            # try a tiny steepest-descent step once, else stop
            alpha = 1e-8
            Qnew = orthonormalize(Q + alpha * (-GQ))
            tnew = theta + alpha * (-gt)
            Fnew, GQnew, gtnew = Fo_grad_riemann(Qnew, tnew, mode=mode)
            if not (np.isfinite(Fnew) and Fnew <= Fo):
                break
        sQ = alpha * pQ
        st = alpha * pt
        # transport previous gradient and the step to the new tangent space
        syQ = tangent_project(Qnew, GQnew)
        oldG_at_new = tangent_project(Qnew, GQ)
        yQ = syQ - oldG_at_new
        yt = gtnew - gt
        sQ_tr = tangent_project(Qnew, sQ)
        sy = _inner(sQ_tr, st, yQ, yt)
        if sy > 1e-300:
            mem.append({"sQ": sQ_tr, "st": st, "yQ": yQ, "yt": yt})
            if len(mem) > m_mem:
                mem.pop(0)
        Q, theta, Fo, GQ, gt = Qnew, tnew, Fnew, GQnew, gtnew
        hist.append(float(Fo))
        if verbose and log_every and (it % log_every == 0):
            print(f"  it {it:5d} Fo {Fo:.12e} |g| {np.sqrt(max(_inner(GQ,gt,GQ,gt),0)):.2e} alpha {alpha:.2e} mem {len(mem)}", flush=True)
    return {"Fo": float(Fo), "Q": Q, "theta": theta, "iter": it if max_iter else 0,
            "history": hist}


## ---------------------------------------------------------------------------
## misc
## ---------------------------------------------------------------------------


def hash_array(a):
    c = np.ascontiguousarray(np.asarray(a))
    return {"shape": list(c.shape), "dtype": str(c.dtype),
            "sha256": hashlib.sha256(c.tobytes()).hexdigest()}


def save_candidate(outdir, prefix, Q, theta, audit=None, meta=None):
    os.makedirs(outdir, exist_ok=True)
    lam, rho, betas, W = frame_to_arrays(Q, theta)
    if audit is None:
        audit, _, _, _ = audit_frame(Q, theta)
    npz = os.path.join(outdir, prefix + ".npz")
    np.savez(npz, Q=np.asarray(Q, dtype=np.complex128),
             theta=np.asarray(theta, dtype=np.float64),
             lam=np.asarray(lam, dtype=np.float64),
             rho=np.asarray(rho, dtype=np.complex128),
             betas=np.asarray(betas, dtype=np.complex128))
    man = {
        "npz": os.path.basename(npz),
        "Q": hash_array(Q), "theta": hash_array(theta),
        "lam": hash_array(lam), "rho": hash_array(rho),
        "betas": hash_array(betas),
        "audit": audit,
        "meta": meta or {},
    }
    with open(os.path.join(outdir, prefix + ".manifest.json"), "w") as f:
        json.dump(man, f, indent=2)
    return man


def load_frame(npz_path):
    with np.load(npz_path) as z:
        return {k: np.asarray(z[k]) for k in z.files}
