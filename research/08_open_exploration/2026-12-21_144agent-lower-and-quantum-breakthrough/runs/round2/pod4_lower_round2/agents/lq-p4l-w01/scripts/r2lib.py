#!/usr/bin/env python3
"""R2-6 / W01 library: general-K block-frame POVM search on C7 strong-square.

Rows indexed (u,k), u in 0..48, k in 0..K-1, N = 49*K.
Q_i is N x r complex with Q_i^* Q_i = I_r; rho_eig = softmax(theta) > 0,
D = diag(rho_eig), W_i = Q_i diag(sqrt(rho_eig)), rho = diag(rho_eig).
Block effects A_i^u = Q_i^{u*} Q_i^u (r x r), sum_u A_i^u = I_r.
beta_i^u = D A_i^u D (equivalently from W_i = Q_i diag(lam), lam=sqrt(rho_eig),
beta_i^u = w_i^u w_i^{u*} with row (u,k) of W_i = (w_i^{(u,k)})^*).

Objective (same normalisation as W11 / round-1 povm_search):
    Fo = 2 sum_{i<j} sum_{u~v} || W_i^u (W_j^v)^* ||_F^2
       = 2 sum_{i<j} sum_{u~v} Tr(D A_i^u D A_j^v)
       = 2 sum_{i<j} || MK o (W_i W_j^*) ||_F^2,   MK = M kron ones(K,K).
Fo = 0 iff the block-frame state is an exact m=11 ensemble.
K = r is complete for general PSD beta ensembles at Schmidt rank r.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time

import numpy as np

AGENT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(AGENT_DIR, "outputs")
BEST_DIR = os.path.join(OUT, "best_frames")
LOG_DIR = os.path.join(OUT, "logs")
COMMON_DIR = os.path.abspath(os.path.join(AGENT_DIR, "..", "..", "common"))
if COMMON_DIR not in sys.path:
    sys.path.insert(0, COMMON_DIR)
import c7sq  # noqa: E402

M = c7sq.M.astype(np.float64)
NV = c7sq.NV
assert M.shape == (NV, NV) and int(M.sum()) == NV * 9
NEIGH = np.array([[v for v in range(NV) if M[u, v] > 0] for u in range(NV)], dtype=int)
assert NEIGH.shape == (NV, 9)
CONF_U, CONF_V = np.where(M > 0)
INDEP = np.array([0, 2, 12, 15, 17, 26, 29, 31, 41, 46], dtype=int)
INDEP2 = np.array([1, 3, 13, 16, 18, 21, 30, 32, 35, 47], dtype=int)
for _I in (INDEP, INDEP2):
    for _a in range(10):
        for _b in range(_a + 1, 10):
            assert not c7sq.confusable(c7sq.VERT[_I[_a]], c7sq.VERT[_I[_b]])
assert not (set(INDEP) & set(INDEP2))


# ---------------------------------------------------------------------------
# basic helpers
# ---------------------------------------------------------------------------

def softmax(theta):
    th = np.asarray(theta, dtype=np.float64)
    th = th - np.max(th)
    e = np.exp(th)
    return e / e.sum()


def dsoftmax(theta, dlam):
    lam = softmax(theta)
    return lam * (dlam - float(np.dot(lam, dlam)))


def m_contract(T):
    """MT[j,u] = sum_v M[u,v] T[j,v].  T shape (m,NV,r,r) or (NV,r,r)."""
    T = np.asarray(T)
    if T.ndim == 3:
        return T[NEIGH, :, :].sum(axis=1)
    return T[:, NEIGH, :, :].sum(axis=2)


def herm_err(X):
    return float(np.max(np.abs(X - X.conj().T))) if np.size(X) else 0.0


def overall_orth_err(Q):
    """max |Q^*Q - I| over messages. Q shape (m,NV,K,r)."""
    Q = np.asarray(Q)
    m, nv, K, r = Q.shape
    Qf = Q.reshape(m, nv * K, r)
    G = Qf.conj().transpose(0, 2, 1) @ Qf
    return float(np.max(np.abs(G - np.eye(r)[None, :, :])))


def stiefel_project_blocks(Q, G):
    """Project G (m,NV,K,r) onto horizontal tangent of Stiefel^m at Q."""
    m, nv, K, r = Q.shape
    Qf = Q.reshape(m, nv * K, r)
    Gf = G.reshape(m, nv * K, r)
    A = Qf.conj().transpose(0, 2, 1) @ Gf
    Her = 0.5 * (A + A.conj().transpose(0, 2, 1))
    return (Gf - Qf @ Her).reshape(m, nv, K, r)


def polar_blocks(Z):
    """Polar retraction onto Stiefel^m for Z (m,N,K,r) (Gram-eigh, SVD fallback)."""
    Z = np.asarray(Z)
    m, n, K, r = Z.shape
    Zf = Z.reshape(m, n * K, r)
    G = Zf.conj().transpose(0, 2, 1) @ Zf
    w, V = np.linalg.eigh(G)
    if float(np.min(w)) <= 1e-14:
        U, s, Vh = np.linalg.svd(Zf, full_matrices=False)
        return (U @ Vh).reshape(m, n, K, r)
    Minv = (V * (1.0 / np.sqrt(w))[:, None, :]) @ V.conj().transpose(0, 2, 1)
    return (Zf @ Minv).reshape(m, n, K, r)


def herm_sqrt_psd(X):
    w, V = np.linalg.eigh(0.5 * (X + X.conj().T))
    w = np.clip(w, 0.0, None)
    return (V * np.sqrt(w)[None, :]) @ V.conj().T


# ---------------------------------------------------------------------------
# objective and analytic gradient
# ---------------------------------------------------------------------------

def blockframe_grad(Q, theta):
    """Fo, grad_Q (Wirtinger, dFo = 2 Re sum conj(G_Q) dQ), grad_theta, diag.

    Fo = 2 sum_{i<j} sum_{u~v} Tr(D A_i^u D A_j^v), A_i^u = Q_i^{u*} Q_i^u,
    D = diag(softmax(theta)).
    """
    Q = np.asarray(Q, dtype=np.complex128)
    m, nv, K, r = Q.shape
    lam = softmax(theta)
    Qh = Q.conj().transpose(0, 1, 3, 2)          # (m,nv,r,K)
    A = Qh @ Q                                   # (m,nv,r,r)
    C = A * lam[None, None, :, None] * lam[None, None, None, :]
    MT = m_contract(C)                           # (m,nv,r,r)
    Kmat = MT.sum(axis=0, keepdims=True) - MT    # sum_{j!=i} M C_j
    G_A = 2.0 * Kmat
    G_Q = 2.0 * (Q @ G_A)                        # (m,nv,K,r)
    # Fo via prefix
    MA = m_contract(A)                           # (m,nv,r,r)
    pref = np.zeros_like(MA)
    if m > 1:
        pref[1:] = np.cumsum(MA[:-1], axis=0)
    Fo = 2.0 * float(np.real(np.einsum("jvab,jvba->", C, pref)))
    # lambda gradient
    AD = A * lam[None, None, None, :]
    LAD = m_contract(AD)
    prefL = np.zeros_like(LAD)
    if m > 1:
        prefL[1:] = np.cumsum(LAD[:-1], axis=0)
    H = np.einsum("kab,kbc->ac", prefL.reshape(-1, r, r), A.reshape(-1, r, r))
    dlam = 4.0 * np.real(np.diag(H))
    dtheta = dsoftmax(theta, dlam)
    diag = {"Fo": Fo, "lam": lam, "A": A, "C": C, "Kmat": Kmat}
    return Fo, G_Q, dtheta, diag


def objective_only(Q, theta):
    Q = np.asarray(Q, dtype=np.complex128)
    m, nv, K, r = Q.shape
    lam = softmax(theta)
    Qh = Q.conj().transpose(0, 1, 3, 2)
    A = Qh @ Q
    C = A * lam[None, None, :, None] * lam[None, None, None, :]
    MA = m_contract(A)
    pref = np.zeros_like(MA)
    if m > 1:
        pref[1:] = np.cumsum(MA[:-1], axis=0)
    return 2.0 * float(np.real(np.einsum("jvab,jvba->", C, pref)))


def explicit_blocks_Fo(Q, theta):
    """Independent check via W_i W_j^* block Gram matrices (no prefix trick)."""
    Q = np.asarray(Q, dtype=np.complex128)
    m, nv, K, r = Q.shape
    lam_s = np.sqrt(softmax(theta))
    W = Q * lam_s[None, None, None, :]
    # Wf: (m, nv*K, r); block overlaps for confusable (u,v):
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            # Z[u,k,v,l] = sum_a W_i[u,k,a] conj(W_j[v,l,a])
            # compute via (nv,K,r) @ (r,nv*K) -> (nv,K,nv,K)
            Z = np.einsum("uk a, vl a -> uvkl", W[i], W[j].conj(), optimize=True)
            vals = np.abs(Z[CONF_U, CONF_V, :, :]) ** 2
            Fo += 2.0 * float(np.sum(vals))
    return Fo


# ---------------------------------------------------------------------------
# Adam (W11-style, with lr schedule) -- optimised batched version
# ---------------------------------------------------------------------------

def adam_block(Q0, theta0, steps=600, lr=0.01, lr_final=0.0005,
               beta1=0.9, beta2=0.999, eps=1e-12, track_every=None,
               return_history=False):
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    theta = np.array(theta0, dtype=np.float64, copy=True)
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    mth = np.zeros_like(theta)
    vth = np.zeros_like(theta)
    best = (float("inf"), Q.copy(), theta.copy())
    hist = []
    t0 = time.time()
    if track_every is None:
        track_every = max(steps // 5, 1)
    for t in range(1, steps + 1):
        frac = (t - 1) / max(steps - 1, 1)
        cur_lr = lr if lr_final is None else lr * (lr_final / lr) ** frac
        Fo, GQ, gth, diag = blockframe_grad(Q, theta)
        if not np.isfinite(Fo):
            break
        if Fo < best[0]:
            best = (Fo, Q.copy(), theta.copy())
        if return_history and (t == 1 or t % track_every == 0 or t == steps):
            hist.append({"t": int(t), "Fo": float(Fo),
                         "lam": [float(x) for x in diag["lam"]]})
        Gt = stiefel_project_blocks(Q, GQ)
        mQ = beta1 * mQ + (1 - beta1) * Gt
        vQ = beta2 * vQ + (1 - beta2) * (np.abs(Gt) ** 2)
        Qupd = Q - cur_lr * (mQ / (1 - beta1 ** t)) / (
            np.sqrt(vQ / (1 - beta2 ** t)) + eps)
        Q = polar_blocks(Qupd)
        mth = beta1 * mth + (1 - beta1) * gth
        vth = beta2 * vth + (1 - beta2) * (gth ** 2)
        theta = theta - cur_lr * (mth / (1 - beta1 ** t)) / (
            np.sqrt(vth / (1 - beta2 ** t)) + eps)
    Fo_b = objective_only(best[1], best[2])
    return {
        "best_Fo": float(Fo_b),
        "Q": best[1],
        "theta": best[2],
        "lam": softmax(best[2]),
        "initial_Fo": float(hist[0]["Fo"]) if hist else None,
        "history": hist,
        "elapsed_sec": float(time.time() - t0),
        "iterations": int(steps),
    }


# ---------------------------------------------------------------------------
# Riemannian CG on Stiefel^m x R^r (theta Euclidean)
# ---------------------------------------------------------------------------

def _tangent_inner(gQ, gth, dQ, dth):
    return float(np.real(np.sum(gQ.conj() * dQ)) + np.dot(gth, dth))


def rcg_block(Q0, theta0, max_iter=400, tol=1e-11, c1=1e-4,
              alpha_init=1.0, max_backtrack=50, verbose=False):
    Q = np.array(Q0, dtype=np.complex128, copy=True)
    theta = np.array(theta0, dtype=np.float64, copy=True)
    Fo, GQ, gth, diag = blockframe_grad(Q, theta)
    # metric gradient: FD showed dFo = Re<GQ, dQ> + gth.dth
    gQ = stiefel_project_blocks(Q, GQ)
    best = (Fo, Q.copy(), theta.copy())
    gnorm = math.sqrt(max(0.0, _tangent_inner(gQ, gth, gQ, gth)))
    dQ = -gQ.copy()
    dth = -gth.copy()
    alpha = float(alpha_init)
    it_done = 0
    for k in range(max_iter):
        if gnorm <= tol:
            break
        gd = _tangent_inner(gQ, gth, dQ, dth)
        if gd >= 0:
            dQ = -gQ.copy()
            dth = -gth.copy()
            gd = -gnorm * gnorm
            alpha = min(alpha, 1.0)
        accepted = False
        a = alpha
        for _bt in range(max_backtrack):
            Qn = polar_blocks(Q + a * dQ)
            thn = theta + a * dth
            Fn = objective_only(Qn, thn)
            if np.isfinite(Fn) and Fn <= Fo + c1 * a * gd:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            dQ = -gQ.copy()
            dth = -gth.copy()
            a = 1e-8
            Qn = polar_blocks(Q + a * dQ)
            thn = theta + a * dth
            Fn = objective_only(Qn, thn)
            if not (np.isfinite(Fn) and Fn < Fo):
                break
        Fn, GQn, gthn, diagn = blockframe_grad(Qn, thn)
        gQn = stiefel_project_blocks(Qn, GQn)
        it_done = k + 1
        # transport
        gQ_old_tr = stiefel_project_blocks(Qn, gQ)
        dQ_tr = stiefel_project_blocks(Qn, dQ)
        num = _tangent_inner(gQn, gthn, gQn - gQ_old_tr, gthn - gth)
        beta = max(0.0, num / max(gnorm * gnorm, 1e-300))
        Q, theta, Fo, gQ, gth = Qn, thn, Fn, gQn, gthn
        gnorm = math.sqrt(max(0.0, _tangent_inner(gQ, gth, gQ, gth)))
        dQ = -gQ + beta * dQ_tr
        dth = -gth + beta * dth
        gdnew = _tangent_inner(gQ, gth, dQ, dth)
        if gdnew >= 0:
            dQ = -gQ.copy()
            dth = -gth.copy()
        alpha = min(1.0, 2.0 * a) if a < 0.5 else 1.0
        if Fo < best[0]:
            best = (Fo, Q.copy(), theta.copy())
        if verbose and (k % 100 == 0):
            print("    rcg it=%d Fo=%.6g |g|=%.3g a=%.3g" % (k, Fo, gnorm, a), flush=True)
    Fb = objective_only(best[1], best[2])
    F2, GQb, gthb, _ = blockframe_grad(best[1], best[2])
    gQb = stiefel_project_blocks(best[1], GQb)
    return {
        "best_Fo": float(Fb),
        "Fo_grad": float(F2),
        "Q": best[1],
        "theta": best[2],
        "lam": softmax(best[2]),
        "iterations": int(it_done),
        "stationarity_grad_norm": float(math.sqrt(max(0.0, _tangent_inner(gQb, gthb, gQb, gthb)))),
        "elapsed_sec": None,
    }


# ---------------------------------------------------------------------------
# L-BFGS-B on penalised Euclidean coordinates (analytic gradients)
# ---------------------------------------------------------------------------

def _pack_block(Q, theta):
    parts = [np.ascontiguousarray(Q.real).ravel(),
             np.ascontiguousarray(Q.imag).ravel(),
             np.ascontiguousarray(theta).ravel()]
    return np.concatenate(parts)


def _unpack_block(x, shape):
    m, nv, K, r = shape
    blk = m * nv * K * r
    re = x[:blk].reshape(shape)
    im = x[blk:2 * blk].reshape(shape)
    theta = x[2 * blk:2 * blk + r].copy()
    return re + 1j * im, theta


def lbfgsb_block(Q0, theta0, maxiter=400, mu=10.0, ftol=1e-16, gtol=1e-10):
    """min Fo(Q,theta) + mu ||Q^* Q - I||_F^2 over unconstrained (ReQ,ImQ,theta).
    Result polar-projected; true manifold Fo reported."""
    from scipy.optimize import minimize

    Q0 = np.asarray(Q0, dtype=np.complex128)
    shape = Q0.shape
    m, nv, K, r = shape
    x0 = _pack_block(Q0.copy(), np.asarray(theta0, dtype=np.float64).copy())
    I_r = np.eye(r, dtype=np.complex128)

    def fg(x):
        Q, theta = _unpack_block(x, shape)
        Fo, GQ, gth, _ = blockframe_grad(Q, theta)
        Qf = Q.reshape(m, nv * K, r)
        P = Qf.conj().transpose(0, 2, 1) @ Qf - I_r[None, :, :]
        fpen = Fo + mu * float(np.real(np.sum(P * P)))
        Gp = GQ + 4.0 * mu * (Qf @ P).reshape(shape)
        # FD convention: df = Re sum conj(Gp) dQ + gth.dtheta
        grad = np.concatenate([Gp.real.ravel(),
                               Gp.imag.ravel(), gth])
        return float(fpen), grad

    t0 = time.time()
    res = minimize(fg, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": int(maxiter), "maxfun": 100000,
                            "ftol": ftol, "gtol": gtol, "maxls": 40})
    Qr, thr = _unpack_block(res.x, shape)
    Qp = polar_blocks(Qr)
    Fo = objective_only(Qp, thr)
    return {
        "best_Fo": float(Fo),
        "raw_penalised_value": float(res.fun),
        "Q": Qp,
        "theta": thr,
        "lam": softmax(thr),
        "iterations": int(res.nit),
        "nfev": int(getattr(res, "nfev", -1)),
        "success": bool(res.success),
        "message": str(res.message),
        "elapsed_sec": float(time.time() - t0),
    }


# ---------------------------------------------------------------------------
# residuals / metrics for a block-frame state
# ---------------------------------------------------------------------------

def A_from_Q(Q):
    Qh = Q.conj().transpose(0, 1, 3, 2)
    return Qh @ Q


def betas_from_Q(Q, theta):
    """beta_i^u = rho^{1/2} A_i^u rho^{1/2} = sqrt(D) A_i^u sqrt(D),
    D = diag(softmax(theta)) = rho eigenvalues."""
    lam = softmax(theta)
    sd = np.sqrt(lam)
    A = A_from_Q(Q)
    return A * sd[None, None, :, None] * sd[None, None, None, :], A


def fast_metrics(Q, theta):
    """Fo, Q orthogonality error, lam spectrum, sum residual, cross max (fast)."""
    Q = np.asarray(Q, dtype=np.complex128)
    lam = softmax(theta)
    sd = np.sqrt(lam)
    A = A_from_Q(Q)
    # sum_u A_i^u = I_r exactly from Q^*Q=I (up to Q orth err)
    Qo = overall_orth_err(Q)
    Fo = objective_only(Q, theta)
    betas = A * sd[None, None, :, None] * sd[None, None, None, :]
    rho = np.diag(lam.astype(np.complex128))
    sum_res = float(np.max(np.abs(betas.sum(axis=1) - rho[None])))
    # fast cross max: ||beta_i^u beta_j^v||_F over confusable pairs
    cross_max = 0.0
    trace_max = 0.0
    for i in range(11):
        Bi = betas[i][CONF_U]
        for j in range(i + 1, 11):
            Bj = betas[j][CONF_V]
            Z = Bi @ Bj
            nrm = np.sqrt(np.sum(np.abs(Z) ** 2, axis=(1, 2)))
            cross_max = max(cross_max, float(np.max(nrm)))
    return {
        "Fo": float(Fo),
        "Q_orth_err": float(Qo),
        "sum_residual_max_abs": sum_res,
        "cross_product_fro_max": float(cross_max),
        "residual_metric_fast": float(max(sum_res, cross_max, Qo)),
        "lam": [float(x) for x in lam],
        "lam_min": float(np.min(lam)),
        "lam_gap_to_uniform": float(np.max(np.abs(lam - 1.0 / len(lam)))),
    }


def common_verify_block(Q, theta, tol=1e-12):
    """Full common.verify_ensemble audit on betas reconstructed from (Q,theta)."""
    betas, A = betas_from_Q(Q, theta)
    lam = softmax(theta)
    rho = np.diag(lam.astype(np.complex128))
    return c7sq.verify_ensemble(rho, betas, tol=tol)


# ---------------------------------------------------------------------------
# calibration / warm conversions
# ---------------------------------------------------------------------------

def classical_m10_Q_Kblock(r, K, indep=None, indep2=None):
    """Exact feasible m=10 block-frame state Q (10,49,K,r), theta=0.

    K=1 columns: a=0..9 at I0[(i+a)%10], a>=10 at I1[(i+a-10)%10] (I0,I1
    disjoint maximum independent sets), each column a single standard basis
    vector -> Q_i^*Q_i=I_r; per column the 10 message supports form an
    independent set -> Fo=0 for every diagonal rho.  Lifted into block k=0
    for K>1.  Valid for r <= 20.
    """
    if indep is None:
        indep = INDEP
    if indep2 is None:
        indep2 = INDEP2
    assert r <= 20
    Q = np.zeros((10, NV, K, r), dtype=np.complex128)
    for i in range(10):
        for a in range(r):
            if a < 10:
                u = int(indep[(i + a) % 10])
            else:
                u = int(indep2[(i + a - 10) % 10])
            Q[i, u, 0, a] = 1.0
    return Q


def classical_m10_check(r, K):
    Q = classical_m10_Q_Kblock(r, K)
    th = np.zeros(r)
    Fo = objective_only(Q, th)
    return float(Fo), overall_orth_err(Q)


def random_stiefel_blocks(m, K, r, seed):
    rng = np.random.default_rng(int(seed))
    Z = rng.normal(size=(m, NV, K, r)) + 1j * rng.normal(size=(m, NV, K, r))
    return polar_blocks(Z)


def warm_m10_plus_random(r, K, seed):
    Q10 = classical_m10_Q_Kblock(r, K)
    Q11 = random_stiefel_blocks(1, K, r, seed)
    Q = np.concatenate([Q10, Q11], axis=0)
    return Q, np.zeros(r)


def save_best(r, K, Q, theta, meta):
    """Save Q/theta/rho_eig/lam_sqrt npz + manifest with shape/dtype/sha256."""
    os.makedirs(BEST_DIR, exist_ok=True)
    Qa = np.asarray(Q, dtype=np.complex128)
    th = np.asarray(theta, dtype=np.float64)
    rho_eig = softmax(th)
    lam_sqrt = np.sqrt(rho_eig)
    path = os.path.join(BEST_DIR, "r%02d_K%02d_best.npz" % (r, K))
    tmp = path + ".tmp.npz"
    np.savez(tmp, Q=Qa, theta=th, rho_eig=rho_eig, lam_sqrt=lam_sqrt)
    os.replace(tmp, path)
    man = {"npz": os.path.basename(path), "meta": dict(meta), "arrays": {}}
    z = np.load(path)
    for key in z.files:
        a = np.ascontiguousarray(z[key])
        man["arrays"][key] = {
            "shape": list(a.shape), "dtype": str(a.dtype),
            "sha256": hashlib.sha256(a.tobytes()).hexdigest()}
    z.close()
    W_json(path + ".manifest.json", man)
    return man


def W_json(path, obj):
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=2)
    os.replace(tmp, path)
