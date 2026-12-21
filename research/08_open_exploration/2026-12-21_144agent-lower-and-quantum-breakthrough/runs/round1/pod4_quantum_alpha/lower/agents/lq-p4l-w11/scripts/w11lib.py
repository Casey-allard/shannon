#!/usr/bin/env python3
"""W11 shared library: general PSD-effect direct optimization on C7 x C7.

Only reads ../common/c7sq.py (shared definitions); writes nothing itself.

Two equivalent parametrisations of the general ensemble
    A_i^u >= 0,  sum_u A_i^u = I_r,  A_i^u rho A_j^v = 0  (i != j, u ~ v)
    beta_i^u = rho^{1/2} A_i^u rho^{1/2} >= 0,
    sum_u beta_i^u = rho,  beta_i^u beta_j^v = 0.

(1) STIEFEL-EXACT (effects A, exact POVM normalisation):
    For each message i, V_i is a tall (49*r x r) matrix with V_i^* V_i = I_r,
    block rows V_i^u (r x r), and A_i^u = (V_i^u)^* V_i^u.
    Every POVM on C^r is represented (take V_i^u = sqrt(A_i^u)).
    rho = diag(lambda) WLOG (conjugate by a unitary); lambda on the simplex.
    Objective O = sum_{i<j} sum_{u~v} ||A_i^u rho A_j^v||_F^2 >= 0; O=0 iff feasible.

(2) PENALTY-A (unconstrained X_i^u, smooth penalty; matches the mission brief):
    A_i^u = X_i^u X_i^{u*};  rho = Y Y^* / Tr(Y Y^*);
    P = w_sum sum_i ||sum_u A_i^u - I||_F^2
        + w_orth sum_{i<j} sum_{u~v} ||A_i^u rho A_j^v||_F^2.

(3) PENALTY-BETA (general beta ensemble with sum penalty):
    beta_i^u = X_i^u X_i^{u*}; rho = Y Y^*/Tr(Y Y^*);
    P = w_sum sum_i ||sum_u beta_i^u - rho||_F^2
        + w_orth sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2.

Analytic Wirtinger gradients are implemented and validated against finite
differences in calibrate.py.  All arrays are complex128 / float64.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parents[1]
OUT_DIR = AGENT_DIR / "outputs"
ARRAY_DIR = OUT_DIR / "arrays"
LOG_DIR = OUT_DIR / "logs"
COMMON_DIR = Path(__file__).resolve().parents[3] / "common"
if str(COMMON_DIR) not in sys.path:
    sys.path.insert(0, str(COMMON_DIR))
import c7sq  # noqa: E402

M = c7sq.M.astype(np.float64)
NV = c7sq.NV
R = NV  # 49
IDX = np.arange(NV)
# ordered confusable pairs (u,v) with M[u,v] = 1  (49*9 = 441)
CONF_U, CONF_V = np.where(M > 0)
assert len(CONF_U) == NV * 9
# a fixed maximum independent set of C7^2 (verified below)
INDEP = np.array([0, 2, 12, 15, 17, 26, 29, 31, 41, 46], dtype=int)
_VERT = c7sq.VERT
assert len(INDEP) == 10
for _a in range(10):
    for _b in range(_a + 1, 10):
        assert not c7sq.confusable(_VERT[INDEP[_a]], _VERT[INDEP[_b]])


# ----------------------------------------------------------------------------
# basic helpers
# ----------------------------------------------------------------------------
def ensure_dirs():
    ARRAY_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)


def softmax(theta):
    th = np.asarray(theta, dtype=np.float64)
    th = th - np.max(th)
    e = np.exp(th)
    return e / e.sum()


def dsoftmax(theta, dlam):
    """Jacobian transpose: theta-gradient given lambda-gradient."""
    lam = softmax(theta)
    return lam * (dlam - float(np.dot(lam, dlam)))


def herm_err(X):
    return float(np.max(np.abs(X - X.conj().T))) if np.size(X) else 0.0


def min_herm_eig(X):
    H = 0.5 * (X + X.conj().T)
    return float(np.min(np.linalg.eigvalsh(H)))


def max_abs(X):
    return float(np.max(np.abs(X))) if np.size(X) else 0.0


# ----------------------------------------------------------------------------
# graph contractions
# ----------------------------------------------------------------------------
def m_contract(T):
    """MT[j,u,a,b] = sum_v M[u,v] T[j,v,a,b].  T shape (m,NV,r,r)."""
    return np.einsum("uv,jvab->juab", M, T, optimize=True)


def m_contract_last(T):
    """MT[i,v,a,b] = sum_u M[u,v] T[i,u,a,b] (M symmetric, same thing)."""
    return np.einsum("uv,iuab->ivab", M, T, optimize=True)


# ----------------------------------------------------------------------------
# STIEFEL-EXACT A parametrisation
# ----------------------------------------------------------------------------
def stiefel_polar(Z):
    """Polar retraction onto V^* V = I.  Z shape (m, NV*r, r) complex."""
    m = Z.shape[0]
    r = Z.shape[2]
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    return (U @ Vh).reshape(m, NV, r, r)


def stiefel_project(V, G):
    """Riemannian (tangent) projection at V for V^* V = I (blocks (NV,r,r))."""
    m, nv, r, _ = V.shape
    Vf = V.reshape(m, nv * r, r)
    Gf = G.reshape(m, nv * r, r)
    A = np.einsum("mki,mkj->mij", Vf.conj(), Gf)  # V^* G
    Her = 0.5 * (A + A.conj().swapaxes(1, 2))
    Gt = Gf - Vf @ Her
    return Gt.reshape(m, nv, r, r)


def stiefel_random_V(m, r, seed, complex_init=True):
    rng = np.random.default_rng(seed)
    if complex_init:
        Z = rng.normal(size=(m, NV * r, r)) + 1j * rng.normal(size=(m, NV * r, r))
    else:
        Z = rng.normal(size=(m, NV * r, r)) + 0.0j
    return stiefel_polar(Z)


def classical_m10_A(r):
    """Exact feasible m=10 general-effect POVM with diagonal rho (any lambda).

    Message i (0..9) uses vertices INDEP[(i+j)%10], j=0..r-1, with effect
    |e_j><e_j| (rank one).  Sum_u A_i^u = I_r.  For any diagonal rho the
    off-diagonal A_i^u rho A_j^v vanish (different labels at shared vertices;
    distinct vertices of INDEP are non-confusable).  m=10, r<=10.
    """
    assert 1 <= r <= 10
    A = np.zeros((10, NV, r, r), dtype=np.complex128)
    for i in range(10):
        for j in range(r):
            u = INDEP[(i + j) % 10]
            A[i, u, j, j] = 1.0
    return A


def classical_m10_V(r):
    """Square-root choice V_i^u = A_i^u (self-adjoint projector) for the
    classical m=10 code; satisfies V_i^* V_i = I_r."""
    A = classical_m10_A(r)
    return A.copy()


def contract_spin(rho):
    """Return rho^{1/2} (Hermitian PSD square root, eig), handling singular."""
    vals, vecs = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    vals = np.clip(vals, 0.0, None)
    return (vecs * np.sqrt(vals)) @ vecs.conj().T


# ----------------------------------------------------------------------------
# residual evaluation (model independent)
# ----------------------------------------------------------------------------
def eval_A_residuals(A, rho, compute_orth_max=True):
    """Independent residual audit for an A-ensemble (does not use gradients)."""
    A = np.asarray(A, dtype=np.complex128)
    rho = np.asarray(rho, dtype=np.complex128)
    m, nv, r, r2 = A.shape
    assert nv == NV and r == r2 and rho.shape == (r, r)
    I = np.eye(r, dtype=np.complex128)
    herr_A = max(herm_err(A[i, u]) for i in range(m) for u in range(nv))
    mineig_A = min(min_herm_eig(A[i, u]) for i in range(m) for u in range(nv))
    herr_rho = herm_err(rho)
    mineig_rho = min_herm_eig(rho)
    sum_vec = A.sum(axis=1) - I[None]  # (m,r,r)
    sum_res_max = float(np.max(np.abs(sum_vec)))
    sum_res_fro = float(np.max(np.linalg.norm(sum_vec.reshape(m, -1), axis=1)))
    # orthogonality
    C = A @ A
    T = np.einsum("ab,mubc,cd->muad", rho, C, rho, optimize=True)
    O = 0.0
    orth_max = 0.0
    if compute_orth_max:
        for i in range(m):
            for j in range(i + 1, m):
                Bi = A[i] @ rho  # (NV,r,r)
                Z = np.einsum("pac,pcb->pab", Bi[CONF_U], A[j][CONF_V], optimize=True)
                nrm2 = np.sum(np.abs(Z) ** 2, axis=(1, 2))
                O += float(np.sum(nrm2))
                orth_max = max(orth_max, float(np.sqrt(np.max(nrm2))))
    else:
        # O from formula: sum_{i<j} sum M Tr(T_j C_i)
        MC = np.einsum("uv,iuab->ivab", M, C, optimize=True)
        pref = np.zeros_like(MC)
        pref[1:] = np.cumsum(MC[:-1], axis=0)
        O = float(np.real(np.einsum("jvab,jvba->", T, pref)))
    # rho PSD trace
    tr_rho = float(np.real(np.trace(rho)))
    return {
        "m": int(m),
        "r": int(r),
        "herm_A": float(herr_A),
        "herm_rho": float(herr_rho),
        "min_eig_A": float(mineig_A),
        "min_eig_rho": float(mineig_rho),
        "trace_rho": tr_rho,
        "sum_residual_max_abs": sum_res_max,
        "sum_residual_max_fro": sum_res_fro,
        "orth_frob_sq_sum_O": float(O),
        "orth_frob_max": float(orth_max),
        "orth_energy_sqrt": float(np.sqrt(max(O, 0.0))),
        "residual_metric": float(max(sum_res_max, orth_max)),
    }


def A_to_betas(A, rho):
    """beta_i^u = rho^{1/2} A_i^u rho^{1/2}, shape (m,NV,r,r)."""
    rs = contract_spin(rho)
    return np.einsum("ab,mubc,cd->muad", rs, A, rs, optimize=True)


def verify_against_common(A, rho, tol=1e-12):
    """Run common/c7sq.verify_ensemble on the beta representation."""
    rho = np.asarray(rho, dtype=np.complex128)
    rho = 0.5 * (rho + rho.conj().T)
    betas = A_to_betas(A, rho)
    out = c7sq.verify_ensemble(rho, betas, tol=tol)
    out["note"] = "common.verify_ensemble on betas = rho^{1/2} A rho^{1/2}"
    return out


def save_arrays(prefix, rho, A, meta, use_betas=True):
    """Save candidate arrays with manifest (shape/dtype/sha256) and run the
    shared verifier.  Returns manifest dict.  Writes only under outputs/arrays."""
    ensure_dirs()
    rho = np.asarray(rho, dtype=np.complex128)
    rho = 0.5 * (rho + rho.conj().T)
    A = np.asarray(A, dtype=np.complex128)
    betas = A_to_betas(A, rho) if use_betas else None
    npz_path = ARRAY_DIR / (prefix + ".npz")
    if use_betas:
        np.savez(npz_path, rho=rho, A=A, betas=betas)
    else:
        np.savez(npz_path, rho=rho, A=A)
    common_audit = verify_against_common(A, rho)
    man = {
        "prefix": prefix,
        "npz": str(npz_path),
        "arrays": {
            "rho": c7sq.hash_array(rho),
            "A": c7sq.hash_array(A),
        },
        "meta": meta,
        "common_verify_betas": common_audit,
        "residual_A": eval_A_residuals(A, rho, compute_orth_max=True),
    }
    if use_betas:
        man["arrays"]["betas"] = c7sq.hash_array(betas)
    with open(ARRAY_DIR / (prefix + ".manifest.json"), "w") as fh:
        json.dump(man, fh, indent=2)
    return man


# ----------------------------------------------------------------------------
# STIEFEL-EXACT objective / gradient
# ----------------------------------------------------------------------------
def stiefel_obj_grad(V, theta, w_orth=1.0):
    """O = sum_{i<j} sum_{u,v: M_uv=1} Tr(T_j^v C_i^u), rho=diag(lambda),
    C_i=A_i^2, T_i=rho C_i rho.  Returns (O, grad_V, grad_theta, diag)."""
    m, nv, r, _ = V.shape
    lam = softmax(theta)
    # A_i^u = V^T? careful: block rows V[u] (r x r); A = V[u]^* V[u]
    A = np.matmul(V.conj().swapaxes(2, 3), V)  # (m,NV,r,r), A_{bc}=sum_a conj(V_{ab})V_{ac}
    C = np.matmul(A, A)
    T = lam[None, None, :, None] * C * lam[None, None, None, :]
    MT = m_contract(T)  # (m,NV,r,r)
    K = MT.sum(axis=0)[None, :, :, :] - MT  # sum_{j != i} M T_j
    G_A = np.matmul(A, K) + np.matmul(K, A)
    # O via prefix over messages
    MC = m_contract_last(C)  # (m,NV,r,r) = M @ C over vertices
    pref = np.zeros_like(MC)
    pref[1:] = np.cumsum(MC[:-1], axis=0)
    O = float(np.real(np.einsum("jvab,jvba->", T, pref))) * float(w_orth)
    # gradients
    G_V = 2.0 * w_orth * np.matmul(V, G_A)  # V G_A
    # lambda gradient
    D = C * lam[None, None, None, :]  # C_i rho (rho on right)
    LD = m_contract_last(D)  # (m,NV,r,r)
    prefLD = np.zeros_like(LD)
    prefLD[1:] = np.cumsum(LD[:-1], axis=0)
    Hmat = np.einsum("jvab,jvbc->ac", prefLD, C, optimize=True)
    dlam = 2.0 * w_orth * np.real(np.diag(Hmat))
    dtheta = dsoftmax(theta, dlam)
    diag = {
        "O": O,
        "A": A,
        "C": C,
        "K": K,
        "lam": lam,
        "Hmat": Hmat,
        "dlam": dlam,
    }
    return O, G_V, dtheta, diag


def stiefel_adam(
    V0,
    theta0,
    steps=800,
    lr=0.01,
    beta1=0.9,
    beta2=0.999,
    eps=1e-12,
    w_orth=1.0,
    log_every=0,
    track_every=25,
    verbose=False,
    callback=None,
):
    """Adam on (Stiefel)^11 with polar retraction; returns best state/history."""
    V = V0.copy()
    theta = theta0.copy()
    mV = np.zeros_like(V)
    vV = np.zeros_like(V)
    mth = np.zeros_like(theta)
    vth = np.zeros_like(theta)
    best = (float("inf"), V.copy(), theta.copy())
    hist = []
    t0 = time.time()
    for t in range(1, steps + 1):
        O, G_V, gth, diag = stiefel_obj_grad(V, theta, w_orth=w_orth)
        if O < best[0]:
            best = (O, V.copy(), theta.copy())
        if t == 1 or t % track_every == 0 or t == steps:
            hist.append({"t": int(t), "O": float(O), "lam": [float(x) for x in diag["lam"]]})
        if verbose and log_every and (t == 1 or t % log_every == 0 or t == steps):
            print(f"    [stiefel] t={t} O={O:.6e} lam={np.round(diag['lam'],4)}", flush=True)
        Gt = stiefel_project(V, G_V)
        mV = beta1 * mV + (1 - beta1) * Gt
        vV = beta2 * vV + (1 - beta2) * (np.abs(Gt) ** 2)
        mhat = mV / (1 - beta1 ** t)
        vhat = vV / (1 - beta2 ** t)
        Vupd = V - lr * mhat / (np.sqrt(vhat) + eps)
        V = stiefel_polar(Vupd.reshape(V.shape[0], NV * V.shape[2], V.shape[2]))
        mth = beta1 * mth + (1 - beta1) * gth
        vth = beta2 * vth + (1 - beta2) * (gth ** 2)
        theta = theta - lr * (mth / (1 - beta1 ** t)) / (
            np.sqrt(vth / (1 - beta2 ** t)) + eps
        )
        if callback is not None:
            callback(t, V, theta, O)
    # final objective at best
    O_best, _, _, diag_best = stiefel_obj_grad(best[1], best[2], w_orth=w_orth)
    return {
        "best_O": float(O_best),
        "V": best[1],
        "theta": best[2],
        "lam": diag_best["lam"],
        "A": diag_best["A"],
        "history": hist,
        "elapsed_sec": float(time.time() - t0),
        "initial_O": float(hist[0]["O"]) if hist else None,
    }


def stiefel_to_A_rho(V, theta):
    lam = softmax(theta)
    A = np.matmul(V.conj().swapaxes(2, 3), V)
    rho = np.diag(lam.astype(np.complex128))
    return A, rho, lam


# ----------------------------------------------------------------------------
# PENALTY-A objective / gradient (general rho = Y Y^* / Tr)
# ----------------------------------------------------------------------------
def penalty_A_obj_grad(X, Y, w_sum=1.0, w_orth=1.0):
    """P = w_sum sum_i ||sum_u A_i^u - I||_F^2
        + w_orth sum_{i<j} sum_{u~v} ||A_i^u rho A_j^v||_F^2,
    A_i^u = X_i^u X_i^{u*}, rho = Y Y^*/Tr(Y Y^*).
    Returns P, grad_X, grad_Y, diag."""
    m, nv, r, _ = X.shape
    A = np.einsum("muab,mucb->muac", X, X.conj(), optimize=True)  # X X^*
    S = A.sum(axis=1)  # (m,r,r)
    I = np.eye(r, dtype=np.complex128)
    Gsum = S - I[None]  # (m,r,r)
    P_sum_raw = float(np.sum(np.abs(Gsum) ** 2))
    P_sum = w_sum * P_sum_raw

    TYY = float(np.real(np.einsum("ac,ac->", Y, Y.conj())))
    TYY = max(TYY, 1e-300)
    rho = np.einsum("ac,bc->ab", Y, Y.conj(), optimize=True) / TYY

    C = np.matmul(A, A)
    Tmat = np.einsum("ab,mubc,cd->muad", rho, C, rho, optimize=True)
    MT = m_contract(Tmat)
    K = MT.sum(axis=0)[None] - MT
    G_A_orth = np.matmul(A, K) + np.matmul(K, A)

    MC = m_contract_last(C)
    pref = np.zeros_like(MC)
    pref[1:] = np.cumsum(MC[:-1], axis=0)
    O_raw = float(np.real(np.einsum("jvab,jvba->", Tmat, pref)))
    P_orth = w_orth * O_raw
    P = P_sum + P_orth

    # grad wrt X: sum term 4 w_sum Gsum X ; orth term 2 G_A_orth X
    gradX = 4.0 * w_sum * np.matmul(Gsum[:, None, :, :], X)
    gradX += 2.0 * w_orth * np.matmul(G_A_orth, X)

    # grad wrt rho
    D = np.matmul(C, rho)  # C_i rho
    LD = m_contract_last(D)  # (m,NV,r,r)
    prefLD = np.zeros_like(LD)
    prefLD[1:] = np.cumsum(LD[:-1], axis=0)
    H = np.einsum("jvab,jvbc->ac", prefLD, C, optimize=True)
    G_rho = w_orth * (H + H.conj().T)
    trGrho_rho = float(np.real(np.einsum("ab,ba->", G_rho, rho)))
    gradY = (2.0 / TYY) * (G_rho @ Y - trGrho_rho * Y)

    diag = {
        "P": P,
        "P_sum": P_sum,
        "P_sum_raw": P_sum_raw,
        "P_orth": P_orth,
        "O_raw": O_raw,
        "TYY": TYY,
        "rho": rho,
        "A": A,
        "Gsum": Gsum,
    }
    return P, gradX, gradY, diag


# ----------------------------------------------------------------------------
# PENALTY-BETA objective / gradient
# ----------------------------------------------------------------------------
def penalty_beta_obj_grad(X, Y, w_sum=1.0, w_orth=1.0):
    """P = w_sum sum_i ||sum_u beta_i^u - rho||_F^2
        + w_orth sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2,
    beta_i^u = X_i^u X_i^{u*}, rho = Y Y^*/Tr(Y Y^*)."""
    m, nv, r, _ = X.shape
    B = np.einsum("muab,mucb->muac", X, X.conj(), optimize=True)
    TYY = float(np.real(np.einsum("ac,ac->", Y, Y.conj())))
    TYY = max(TYY, 1e-300)
    rho = np.einsum("ac,bc->ab", Y, Y.conj(), optimize=True) / TYY
    S = B.sum(axis=1)  # (m,r,r)
    Gsum = S - rho[None]
    P_sum_raw = float(np.sum(np.abs(Gsum) ** 2))
    C = np.matmul(B, B)
    # orth O = sum_{i<j} sum_{u~v} Tr(B_i^u^2 B_j^v^2)
    # T_i = C_i (rho absent)
    MT = m_contract(C)
    K = MT.sum(axis=0)[None] - MT
    G_B_orth = np.matmul(B, K) + np.matmul(K, B)
    MC = m_contract_last(C)
    pref = np.zeros_like(MC)
    pref[1:] = np.cumsum(MC[:-1], axis=0)
    O_raw = float(np.real(np.einsum("jvab,jvba->", C, pref)))
    P = w_sum * P_sum_raw + w_orth * O_raw
    gradX = 4.0 * w_sum * np.matmul(Gsum[:, None, :, :], X)
    gradX += 2.0 * w_orth * np.matmul(G_B_orth, X)
    # rho gradient from sum term: dP/drho matrix = 2 w_sum sum_i (rho - S_i)
    G_rho = 2.0 * w_sum * np.sum(rho[None] - S, axis=0)
    trGrho_rho = float(np.real(np.einsum("ab,ba->", G_rho, rho)))
    gradY = (2.0 / TYY) * (G_rho @ Y - trGrho_rho * Y)
    diag = {
        "P": P,
        "P_sum": w_sum * P_sum_raw,
        "P_sum_raw": P_sum_raw,
        "P_orth": w_orth * O_raw,
        "O_raw": O_raw,
        "TYY": TYY,
        "rho": rho,
        "beta": B,
        "Gsum": Gsum,
    }
    return P, gradX, gradY, diag


# ----------------------------------------------------------------------------
# Adam for penalty forms (unconstrained complex X,Y)
# ----------------------------------------------------------------------------
def penalty_adam(
    X0,
    Y0,
    mode="A",
    steps=1000,
    lr=0.01,
    lr_final=None,
    beta1=0.9,
    beta2=0.999,
    eps=1e-12,
    w_sum_schedule=None,
    w_sum=None,
    w_orth=1.0,
    log_every=0,
    track_every=25,
    verbose=False,
    renorm_Y=True,
    freeze_Y=False,
    callback=None,
):
    """Adam on unconstrained complex X and Y for penalty-A or penalty-Beta.

    w_sum_schedule: None -> constant 10; or list of (step_fraction, w_sum).
    """
    fn = penalty_A_obj_grad if mode == "A" else penalty_beta_obj_grad
    X = X0.copy()
    Y = Y0.copy()
    if renorm_Y:
        T = np.sqrt(np.real(np.einsum("ac,ac->", Y, Y.conj())))
        if T > 0:
            Y = Y / T
    mX = np.zeros_like(X)
    vX = np.zeros_like(X)
    mY = np.zeros_like(Y)
    vY = np.zeros_like(Y)
    best = (float("inf"), X.copy(), Y.copy(), 1.0)
    hist = []
    t0 = time.time()
    for t in range(1, steps + 1):
        frac = (t - 1) / max(steps - 1, 1)
        cur_lr = lr if lr_final is None else lr * (lr_final / lr) ** frac
        if w_sum_schedule is None:
            cur_w = 10.0 if w_sum is None else float(w_sum)
        else:
            ff = t / steps
            cur_w = w_sum_schedule[-1][1]
            for f, w in w_sum_schedule:
                if ff <= f:
                    cur_w = w
                    break
        P, gX, gY, diag = fn(X, Y, w_sum=cur_w, w_orth=w_orth)
        if P < best[0]:
            best = (P, X.copy(), Y.copy(), cur_w)
        if t == 1 or t % track_every == 0 or t == steps:
            hist.append(
                {
                    "t": int(t),
                    "P": float(P),
                    "P_sum": float(diag["P_sum"]),
                    "P_orth": float(diag["P_orth"]),
                    "eig_rho": [float(x) for x in np.linalg.eigvalsh(0.5*(diag["rho"]+diag["rho"].conj().T))],
                }
            )
        if verbose and log_every and (t == 1 or t % log_every == 0 or t == steps):
            print(
                f"    [penalty-{mode}] t={t} P={P:.6e} sum={diag['P_sum']:.3e} orth={diag['P_orth']:.3e}",
                flush=True,
            )
        mX = beta1 * mX + (1 - beta1) * gX
        vX = beta2 * vX + (1 - beta2) * (np.abs(gX) ** 2)
        X = X - cur_lr * (mX / (1 - beta1 ** t)) / (np.sqrt(vX / (1 - beta2 ** t)) + eps)
        mY = beta1 * mY + (1 - beta1) * gY
        vY = beta2 * vY + (1 - beta2) * (np.abs(gY) ** 2)
        if not freeze_Y:
            Y = Y - cur_lr * (mY / (1 - beta1 ** t)) / (np.sqrt(vY / (1 - beta2 ** t)) + eps)
        if renorm_Y:
            T = np.sqrt(np.real(np.einsum("ac,ac->", Y, Y.conj())))
            if T > 0:
                Y = Y / T
        if callback is not None:
            callback(t, X, Y, P)
    P_best, _, _, diag_best = fn(best[1], best[2], w_sum=best[3], w_orth=w_orth)
    # also diagnostics at final schedule weight
    P_finalw, _, _, diag_finalw = fn(best[1], best[2], w_sum=cur_w, w_orth=w_orth)
    P_end, _, _, diag_end = fn(X, Y, w_sum=cur_w, w_orth=w_orth)
    return {
        "mode": mode,
        "best_P": float(P_best),
        "X": best[1],
        "Y": best[2],
        "X_end": X,
        "Y_end": Y,
        "P_end": float(P_end),
        "w_sum_at_best": float(best[3]),
        "w_sum_final": float(cur_w),
        "diag_best": {k: v for k, v in diag_best.items() if k not in ("A", "beta", "Gsum", "rho")},
        "A_or_beta": diag_finalw["A"] if mode == "A" else diag_finalw["beta"],
        "rho": diag_finalw["rho"],
        "diag_finalw": {k: v for k, v in diag_finalw.items() if k not in ("A", "beta", "Gsum", "rho")},
        "history": hist,
        "elapsed_sec": float(time.time() - t0),
        "initial_P": float(hist[0]["P"]) if hist else None,
    }


def penalty_init(m, r, seed, complex_init=True, rho_kind="uniform"):
    rng = np.random.default_rng(seed)
    if complex_init:
        Z = rng.normal(size=(m, NV, r, r)) + 1j * rng.normal(size=(m, NV, r, r))
    else:
        Z = rng.normal(size=(m, NV, r, r)) + 0.0j
    # E[sum_u X X^*] = I_r if X entries ~ 1/sqrt(NV*r)
    X = Z / np.sqrt(NV * r)
    if rho_kind == "uniform":
        Y = np.eye(r, dtype=np.complex128) / np.sqrt(r)
    elif rho_kind == "diag_random":
        v = rng.normal(size=r)
        lam = softmax(v)
        Y = np.diag(np.sqrt(lam).astype(np.complex128))
    elif rho_kind == "random":
        G = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
        Y = G / np.sqrt(np.real(np.einsum("ac,ac->", G, G.conj())))
    else:
        raise ValueError(rho_kind)
    return X, Y


def penalty_classical_init(r, rho_kind="uniform", seed=0):
    """X,Y realizing the exact classical m=10 code for penalty forms."""
    A = classical_m10_A(r)
    X = A.copy()  # projector square roots
    if rho_kind == "uniform":
        lam = np.ones(r) / r
    else:
        rng = np.random.default_rng(seed)
        lam = softmax(rng.normal(size=r))
    Y = np.diag(np.sqrt(lam).astype(np.complex128))
    return X, Y


# ----------------------------------------------------------------------------
# JSON friendly / logging helpers
# ----------------------------------------------------------------------------
def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return jsonable(x.tolist())
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, (np.complexfloating,)):
        return {"re": float(x.real), "im": float(x.imag)}
    if isinstance(x, complex):
        return {"re": float(x.real), "im": float(x.imag)}
    return x


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(jsonable(obj), fh, indent=2)


# ============================================================================
# GENERAL-K BLOCK-FRAME FORMULATION (lead's insight; K=r is complete)
# ============================================================================
# Rows are indexed (u,k), u in 0..48, k in 0..K-1; Q_i is (49K x r) with
# Q_i^* Q_i = I_r, W_i = Q_i diag(lam), rho = diag(lam^2) = diag(lambda).
# K=1 is the old one-vector-per-site frame ansatz; K=r represents EVERY
# general PSD beta ensemble (decompose beta_i^u into <= r rank-one summands).
#
#   Fo = 2 sum_{i<j} sum_{u,v: M_uv=1} || W_i^u (W_j^v)^* ||_F^2
#      = 2 sum_{i<j} sum_{u,v: M_uv=1} Tr(D A_i^u D A_j^v),
#   D = diag(lambda), A_i^u = (Q_i^u)^* Q_i^u, sum_u A_i^u = I_r.
# Fo = 0 iff the general ensemble is feasible.  The factor 2 matches the old
# baseline `povm_search.py` / `c7sq.rank_one_objective`.

def blockframe_init(m, K, r, seed, complex_init=True):
    """Random Q on the Stiefel manifold: blocks (m, NV, K, r) with Q^*Q=I."""
    rng = np.random.default_rng(seed)
    if complex_init:
        Z = rng.normal(size=(m, NV * K, r)) + 1j * rng.normal(size=(m, NV * K, r))
    else:
        Z = rng.normal(size=(m, NV * K, r)) + 0.0j
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    Q = (U @ Vh).reshape(m, NV, K, r)
    return Q


def blockframe_polar(Z):
    m = Z.shape[0]
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    return U @ Vh


def blockframe_project(Q, G):
    """Tangent projection at Q (blocks (m,NV,K,r))."""
    m, nv, K, r = Q.shape
    Qf = Q.reshape(m, nv * K, r)
    Gf = G.reshape(m, nv * K, r)
    A = np.einsum("mki,mkj->mij", Qf.conj(), Gf)
    Her = 0.5 * (A + A.conj().swapaxes(1, 2))
    return (Gf - Qf @ Her).reshape(m, nv, K, r)


def blockframe_Fo_grad(Q, theta, K=None):
    """Fo, grad_Q, grad_theta for the general-K block-frame formulation."""
    m, nv, KK, r = Q.shape
    lam = softmax(theta)
    # effects A_i^u = Q_i^u^* Q_i^u  (r x r)
    # block Q[u] is K x r; A_ij = sum_k conj(Q[k,i]) Q[k,j]
    A = np.matmul(Q.conj().swapaxes(2, 3), Q)
    D = lam
    AD = A * D[None, None, None, :]  # A_i^u D
    DA = A * D[None, None, :, None]  # D A_i^u
    C = DA * D[None, None, None, :]  # D A_i^u D (entries lam_a A_ab lam_b)
    # C = D A D
    MT = m_contract(C)
    Kmat = MT.sum(axis=0)[None] - MT  # sum_{j != i} M C_j
    # Fo = 2 sum_{i<j} sum M Tr(D A_i D A_j) = sum_{i<j} 2 Tr(C_i A_j)??
    # Tr(D A_i D A_j) = Tr(C_i A_j).  prefix over j:
    CA = np.einsum("uv,iuab->ivab", M, A, optimize=True)  # M @ A_i over vertices
    pref = np.zeros_like(CA)
    pref[1:] = np.cumsum(CA[:-1], axis=0)
    Fo = 2.0 * float(np.real(np.einsum("jvab,jvba->", C, pref)))
    G_A = 2.0 * Kmat  # gradient wrt A_i^u (Hermitian)
    G_Q = 2.0 * np.matmul(Q, G_A)  # chain A = Q^* Q: grad_Q = 2 Q G_A
    # lambda gradient: dFo/dlambda_c = 4 Re sum_{i<j} sum M (A_i D A_j)_{cc}
    ADi = A * D[None, None, None, :]  # A_i D
    LAD = np.einsum("uv,iuab->ivab", M, ADi, optimize=True)  # M @ (A_i D)
    prefL = np.zeros_like(LAD)
    prefL[1:] = np.cumsum(LAD[:-1], axis=0)
    H = np.einsum("jvab,jvbc->ac", prefL, A, optimize=True)
    dlam = 4.0 * np.real(np.diag(H))
    dtheta = dsoftmax(theta, dlam)
    diag = {"Fo": Fo, "lam": lam, "A": A, "C": C, "Kmat": Kmat, "H": H}
    return Fo, G_Q, dtheta, diag


def blockframe_adam(
    Q0,
    theta0,
    steps=800,
    lr=0.01,
    lr_final=None,
    beta1=0.9,
    beta2=0.999,
    eps=1e-12,
    log_every=0,
    track_every=25,
    verbose=False,
    freeze_theta=False,
    weights=None,
):
    Q = Q0.copy()
    theta = theta0.copy()
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    mth = np.zeros_like(theta)
    vth = np.zeros_like(theta)
    best = (float("inf"), Q.copy(), theta.copy())
    hist = []
    t0 = time.time()
    for t in range(1, steps + 1):
        frac = (t - 1) / max(steps - 1, 1)
        cur_lr = lr if lr_final is None else lr * (lr_final / lr) ** frac if lr > 0 and lr_final > 0 else lr * (1 - frac) + (lr_final or 0.0) * frac
        if weights is None:
            Fo, GQ, gth, diag = blockframe_Fo_grad(Q, theta)
        else:
            Fo, GQ, gth, diag = blockframe_partial_Fo_grad(Q, theta, weights)
        if Fo < best[0]:
            best = (Fo, Q.copy(), theta.copy())
        if t == 1 or t % track_every == 0 or t == steps:
            hist.append({"t": int(t), "Fo": float(Fo), "lam": [float(x) for x in diag["lam"]]})
        if verbose and log_every and (t == 1 or t % log_every == 0 or t == steps):
            print(f"    [blockframe] t={t} Fo={Fo:.6e} lam={np.round(diag['lam'],4)}", flush=True)
        Gt = blockframe_project(Q, GQ)
        mQ = beta1 * mQ + (1 - beta1) * Gt
        vQ = beta2 * vQ + (1 - beta2) * (np.abs(Gt) ** 2)
        Qupd = Q - cur_lr * (mQ / (1 - beta1 ** t)) / (np.sqrt(vQ / (1 - beta2 ** t)) + eps)
        m, nv, K, r = Q.shape
        Q = blockframe_polar(Qupd.reshape(m, nv * K, r)).reshape(m, nv, K, r)
        if not freeze_theta:
            mth = beta1 * mth + (1 - beta1) * gth
            vth = beta2 * vth + (1 - beta2) * (gth ** 2)
            theta = theta - cur_lr * (mth / (1 - beta1 ** t)) / (
                np.sqrt(vth / (1 - beta2 ** t)) + eps
            )
    if weights is None:
        Fo_best, _, _, diag_best = blockframe_Fo_grad(best[1], best[2])
    else:
        Fo_best, _, _, diag_best = blockframe_partial_Fo_grad(best[1], best[2], weights)
    return {
        "best_Fo": float(Fo_best),
        "Q": best[1],
        "theta": best[2],
        "lam": diag_best["lam"],
        "A": diag_best["A"],
        "history": hist,
        "elapsed_sec": float(time.time() - t0),
        "initial_Fo": float(hist[0]["Fo"]) if hist else None,
    }


def blockframe_classical_init(r, K=None, seed=777, rho="uniform"):
    """Exact m=10 classical code embedded in the general-K block frame.

    Q_i blocks: for K=1, row vector q_i^u = e_j^T / sqrt(lambda_j) at vertex
    INDEP[(i+j)%10]?  We need A_i^u = Q_i^{u*} Q_i^u to equal |e_j><e_j|.
    For general K, take only row k=0 nonzero: Q_i[u,0,:] = e_j (unit vector);
    Q_i^{u*}Q_i^u = |e_j><e_j|.  Then sum_u A_i^u = I_r.  W_i = Q_i diag(lam)
    then gives beta_i^u = diag(lam) A_i^u diag(lam) (after the transpose
    convention); orthogonality holds for any diagonal rho since labels differ
    at shared vertices.  So Q_i[u,0,:]=e_j works for any K >= 1.
    """
    if K is None:
        K = r
    assert 1 <= r <= 10
    Q = np.zeros((10, NV, K, r), dtype=np.complex128)
    for i in range(10):
        for j in range(r):
            u = INDEP[(i + j) % 10]
            Q[i, u, 0, j] = 1.0
    theta0 = np.zeros(r) if rho == "uniform" else np.random.default_rng(seed).normal(size=r)
    return Q, theta0


def blockframe_classical_baseline_size(steps=None):
    """Sanity: evaluate Fo of the classical m=10 code."""
    out = []
    for r in range(3, 9):
        Q, th = blockframe_classical_init(r, K=r)
        Fo, _, _, diag = blockframe_Fo_grad(Q, th)
        out.append({"r": r, "K": r, "Fo": float(Fo)})
    return out


# ----------------------------------------------------------------------------
# pair-weighted block-frame Fo (for homotopy from m=10 to m=11)
# ----------------------------------------------------------------------------
def blockframe_partial_Fo_grad(Q, theta, weights):
    """Fo_w = 2 sum_{i<j} w_ij sum_{u,v:M=1} Tr(D A_i^u D A_j^v),
    weights: (m,m) symmetric with zero diagonal (or scalar/list broadcast)."""
    m, nv, K, r = Q.shape
    lam = softmax(theta)
    D = lam
    A = np.matmul(Q.conj().swapaxes(2, 3), Q)  # (m,NV,r,r)
    C = A * D[None, None, :, None] * D[None, None, None, :]  # D A D
    W = np.asarray(weights, dtype=np.float64)
    if W.ndim == 0:
        W = np.full((m, m), float(W))
    elif W.ndim == 1:
        W = np.tile(W, (m, 1))
    MT = m_contract(C)  # (m,NV,r,r)
    # K_i^u = sum_{j != i} w_ij (M @ C_j)^u
    Kmat = np.zeros((m, nv, r, r), dtype=np.complex128)
    for i in range(m):
        acc = np.zeros((nv, r, r), dtype=np.complex128)
        for j in range(m):
            if j != i and W[i, j] != 0.0:
                acc += W[i, j] * MT[j]
        Kmat[i] = acc
    G_A = 2.0 * Kmat
    G_Q = 2.0 * np.matmul(Q, G_A)
    # Fo value: 2 sum_{i<j} w_ij sum M Tr(C_i A_j)
    MA = np.einsum("uv,iuab->ivab", M, A, optimize=True)
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            if W[i, j] != 0.0:
                Fo += 2.0 * W[i, j] * float(np.real(np.einsum("vab,vba->", C[i], MA[j])))
    # lambda gradient
    AD = A * D[None, None, None, :]  # A_i D
    LAD = np.einsum("uv,iuab->ivab", M, AD, optimize=True)
    H = np.zeros((r, r), dtype=np.complex128)
    for i in range(m):
        for j in range(i + 1, m):
            if W[i, j] != 0.0:
                H += W[i, j] * np.einsum("vab,vbc->ac", LAD[i], A[j], optimize=True)
    dlam = 4.0 * np.real(np.diag(H))
    dtheta = dsoftmax(theta, dlam)
    diag = {"Fo": float(Fo), "lam": lam, "A": A, "C": C, "Kmat": Kmat}
    return float(Fo), G_Q, dtheta, diag


def blockframe_warm_init(r, K=None, seed=0, theta_kind="uniform"):
    """Feasible m=10 classical code + random 11th frame."""
    if K is None:
        K = r
    Q10, _ = blockframe_classical_init(r, K=K)
    rng = np.random.default_rng(seed)
    Z = rng.normal(size=(1, NV * K, r)) + 1j * rng.normal(size=(1, NV * K, r))
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    Q11 = (U @ Vh).reshape(1, NV, K, r)
    Q = np.concatenate([Q10, Q11], axis=0)
    n = Q.shape[0]
    if theta_kind == "uniform":
        th = np.zeros(r)
    elif theta_kind == "random":
        th = np.random.default_rng(seed + 100000).normal(size=r)
    else:
        th = np.asarray(theta_kind, dtype=np.float64)
    return Q, th


def blockframe_metrics(Q, theta):
    """Independent audit: Fo, sum residual, orth max via A and W."""
    m, nv, K, r = Q.shape
    lam = softmax(theta)
    A = np.matmul(Q.conj().swapaxes(2, 3), Q)
    rho = np.diag(lam.astype(np.complex128))
    res = eval_A_residuals(A, rho, compute_orth_max=True)
    Fo, _, _, diag = blockframe_Fo_grad(Q, theta)
    # lead's W-based Fo and block max
    W = Q * np.sqrt(lam)[None, None, None, :]
    Wf = W.reshape(m, NV * K, r)
    Fo_lead = 0.0
    max_blk = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            # block inner products for confusable (u,v)
            # W_i[u] W_j[v]^* is K x K
            Zi = np.einsum("uk a, v l a -> uv k l", W[i], W[j].conj(), optimize=True) if False else None
            # do it per pair via batched matmul
            Bi = W[i]  # (NV,K,r)
            Bj = W[j].conj()  # (NV,K,r)
            Z = np.einsum("uk a, vl a -> uv k l", Bi, Bj, optimize=True)
            vals = (Z[CONF_U, CONF_V]) ** 2 if False else np.abs(Z[CONF_U, CONF_V]) ** 2
            Fo_lead += 2.0 * float(np.sum(vals))
            max_blk = max(max_blk, float(np.sqrt(np.max(vals))) if np.size(vals) else 0.0)
    return {
        "Fo": float(Fo),
        "Fo_lead": float(Fo_lead),
        "orth_block_max": float(max_blk),
        "res_A": {k: res[k] for k in res if k not in ()},
    }


# ============================================================================
# beta-ensemble metrics (shared comparability across all parametrisations)
# ============================================================================
def beta_metrics(betas, rho, compute_cross=True):
    """Metrics on a general beta ensemble beta_i^u (m,NV,r,r), sum_u beta=rho.

    Fo = 2 sum_{i<j} sum_{u,v:M_uv=1} Tr(beta_i^u beta_j^v)   (scalar, >=0)
    cross_prod_fro_max = max_{i<j,u~v} ||beta_i^u beta_j^v||_F
    cross_trace_max    = max |Tr(beta_i^u beta_j^v)|
    """
    betas = np.asarray(betas, dtype=np.complex128)
    rho = np.asarray(rho, dtype=np.complex128)
    m, nv, r, r2 = betas.shape
    assert r == r2 and nv == NV
    I = np.eye(r, dtype=np.complex128)
    sum_vec = betas.sum(axis=1) - rho[None]
    sum_res_max = float(np.max(np.abs(sum_vec)))
    herr_b = max(herm_err(betas[i, u]) for i in range(m) for u in range(nv))
    mineig_b = min(min_herm_eig(betas[i, u]) for i in range(m) for u in range(nv))
    MT = m_contract(betas)  # MT[j,u]=sum_v M_uv beta_j^v
    Fo = 0.0
    cross_max = 0.0
    trace_max = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            tr = float(np.real(np.einsum("uab,u ba->", betas[i], MT[j])) if False else
                       np.real(np.einsum("uab,uba->", betas[i], MT[j])))
            Fo += 2.0 * tr
            if compute_cross:
                Z = np.einsum("pac,pcb->pab", betas[i][CONF_U], betas[j][CONF_V], optimize=True)
                Zf = np.sqrt(np.sum(np.abs(Z) ** 2, axis=(1, 2)))
                cross_max = max(cross_max, float(np.max(Zf)))
                trace_max = max(trace_max, float(np.max(np.abs(np.trace(Z, axis1=1, axis2=2)))))
    tr_rho = float(np.real(np.trace(rho)))
    return {
        "m": int(m), "r": int(r),
        "trace_rho": tr_rho,
        "herm_beta_max": float(herr_b),
        "min_eig_beta": float(mineig_b),
        "sum_residual_max_abs": sum_res_max,
        "Fo_trace": float(Fo),
        "cross_prod_fro_max": float(cross_max),
        "cross_trace_max": float(trace_max),
        "residual_metric_trace": float(max(sum_res_max, cross_max)),
    }
