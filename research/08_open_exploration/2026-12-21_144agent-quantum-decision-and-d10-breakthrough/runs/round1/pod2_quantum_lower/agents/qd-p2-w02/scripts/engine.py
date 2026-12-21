#!/usr/bin/env python3
"""Manifold parameterization and analytic gradient for the m=11 beta ensemble.

Feasible parameterization (PSD-factor manifold, equal message sums automatic):
  For each message i=0..10:  V_i is a (49r x r) co-isometry, V_i^* V_i = I_r.
  Write its 49 blocks as V_i^u (r x r), u=0..48.
  Let L be a complex r x r matrix with ||L||_F = 1 and rho = L L^dag.
  Then
      C_i^u = V_i^{u*} V_i^u  >= 0,     sum_u C_i^u = I_r
      beta_i^u = L C_i^u L^dag >= 0,    sum_u beta_i^u = L L^dag = rho,
      Tr rho = ||L||_F^2 = 1.
  So every point on the manifold M = (S^{2r^2-1} x St(49r,r)^11) maps to a
  numerically feasible ensemble: PSD and equal-sum hold BY CONSTRUCTION.
  Completeness: any PSD beta ensemble with sum_u beta_i^u = rho > 0 can be
  written in this form with K=r (whiten C = rho^{-1/2} beta rho^{-1/2}, factor
  each PSD C_i^u = V_i^{u*} V_i^u, sum C = I).

Objective (true squared cross-product Frobenius sum):
  F = sum_{i<j} sum_{u,v: M[u,v]=1} ||beta_i^u beta_j^v||_F^2
    = sum_{i<j} sum_{u,v} M[u,v] Tr((beta_i^u)^2 (beta_j^v)^2)
  because beta are Hermitian PSD and ||X Y||_F^2 = Tr(X^2 Y^2) for X,Y>=0.
  NOTE the product beta_i^u beta_j^v is NOT Hermitian in general; we never
  symmetrize it.  Only the squared Frobenius norm (= trace of its Gram) enters.

Analytic gradient: see comments in `obj_grad`.
"""
from __future__ import annotations

import numpy as np

import common_paths as CP

M = CP.M.astype(np.float64)
NV = CP.NV
US = np.array([u for u in range(NV) for v in range(NV) if M[u, v] > 0], dtype=int)
VS = np.array([v for u in range(NV) for v in range(NV) if M[u, v] > 0], dtype=int)
assert len(US) == 441 and len(VS) == 441


def herm(A):
    return 0.5 * (A + A.conj().swapaxes(-1, -2))


def blocks_to_flat(V):
    """V: (49,r,r) -> (49r,r)."""
    return V.reshape(V.shape[0] * V.shape[1], V.shape[2])


def flat_to_blocks(Vf):
    """Vf: (49r,r) -> (49,r,r)."""
    r = Vf.shape[1]
    return Vf.reshape(NV, r, r)


def v_stiefel_residual(Vf):
    S = Vf.conj().T @ Vf
    return float(np.max(np.abs(S - np.eye(Vf.shape[1]))))


def polar_retract(Vf, tol_floor=1e-300):
    """Project (49r x r) matrix to co-isometry V^*V=I via polar factor."""
    S = v_stiefel_residual(Vf)
    if S < 1e-14:
        return Vf
    G = Vf.conj().T @ Vf
    w, U = np.linalg.eigh(0.5 * (G + G.conj().T))
    w = np.clip(w, tol_floor, None)
    Ginv = (U * (1.0 / np.sqrt(w))) @ U.conj().T
    return Vf @ Ginv


def project_v_tangent(Vf, G):
    """Orthogonal projection of ambient (49r x r) gradient onto tangent of
    Stiefel V^*V=I: G - V sym(V^* G)."""
    A = Vf.conj().T @ G
    sym = 0.5 * (A + A.conj().T)
    return G - Vf @ sym


def project_L_tangent(L, G):
    """Tangent to sphere ||L||_F=1: subtract radial component."""
    c = float(np.real(np.vdot(L, G)))   # Re Tr(L^* G)
    return G - c * L


def retract(L, Vs, dL, dVs, alpha):
    """Retraction on (sphere x Stiefel^11).

    L   : (r,r) complex, ||L||_F=1
    Vs  : (11,49r,r) complex
    dL, dVs: tangent directions (same shapes)
    """
    Ln = L + alpha * dL
    nrm = float(np.linalg.norm(Ln))
    Ln = Ln / nrm
    Vsn = []
    for i in range(Vs.shape[0]):
        Vsn.append(polar_retract(Vs[i] + alpha * dVs[i]))
    return Ln, np.stack(Vsn, axis=0)


def unpack_state(L, Vs, want_betas=True):
    """Return (betas, C, sq, F, cross_fro_max) from manifold state."""
    m = Vs.shape[0]
    r = L.shape[0]
    Ldag = L.conj().T
    betas = None
    if want_betas:
        betas = np.empty((m, NV, r, r), dtype=np.complex128)
    C_all = []
    F = 0.0
    sq_all = []
    S_all = []
    for i in range(m):
        Vb = Vs[i].reshape(NV, r, r)
        C = Vb.conj().swapaxes(-1, -2) @ Vb          # (49,r,r)
        B = L @ (C @ Ldag)                           # (49,r,r)
        B = 0.5 * (B + B.conj().swapaxes(-1, -2))
        if want_betas:
            betas[i] = B
        sq = B @ B
        sq = 0.5 * (sq + sq.conj().swapaxes(-1, -2))
        S = np.tensordot(M, sq, axes=([1], [0]))     # (49,r,r)
        sq_all.append(sq)
        S_all.append(S)
        C_all.append(C)
    Stot = sum(S_all)
    F = 0.0
    for i in range(m):
        Q = Stot - S_all[i]
        # sum_u Re Tr(sq_i^u Q_i^u) ; Tr(sq Q)=sum conj(sq)*Q for Hermitian
        F += float(np.real(np.vdot(sq_all[i], Q)))
    F *= 0.5
    # max Frobenius norm of non-Hermitian cross products via T=Tr(sq_i sq_j)
    Tmax = 0.0
    for i in range(m):
        sq_u = sq_all[i][US]
        for j in range(i + 1, m):
            sq_v = sq_all[j][VS]
            # Tr(A B) = sum_{a,b} A[a,b] B[b,a] = sum conj(A)*B for Hermitian
            T = np.einsum("kab,kab->k", np.conj(sq_u), sq_v).real
            t = float(T.max())
            if t > Tmax:
                Tmax = t
    mc = float(np.sqrt(max(Tmax, 0.0)))
    if want_betas:
        return betas, C_all, sq_all, F, mc
    return None, C_all, sq_all, F, mc


def obj_grad(L, Vs, need_mc=True):
    """Return F, cross_fro_max, gL (tangent), gVs (tangent list, array).

    Derivation (real inner product <A,B>=Re Tr(A^dag B), F real):
      F = sum_{i<j} sum_{u,v} M_uv Tr((beta_i^u)^2 (beta_j^v)^2)
      dF/dbeta_i^u (Hermitian, in <G,dbeta>) :
          G_i^u = beta_i^u Q_i^u + Q_i^u beta_i^u,
          Q_i^u = sum_{j!=i} sum_v M_uv (beta_j^v)^2.
      beta_i^u = L C_i^u L^dag , C_i^u = V_i^{u*} V_i^u.
      H_i^u = L^dag G_i^u L.
      ambient gradients:
          G_L   = 2 sum_{i,u} G_i^u L C_i^u
          G_{V_i^u} = 2 V_i^u H_i^u
      then orthogonal projection to tangent of sphere / Stiefel.
    """
    m, nr, r = Vs.shape
    assert nr == NV * r
    Ldag = L.conj().T
    betas = np.empty((m, NV, r, r), dtype=np.complex128)
    Cs = []
    sqs = []
    Ss = []
    for i in range(m):
        Vb = Vs[i].reshape(NV, r, r)
        C = Vb.conj().swapaxes(-1, -2) @ Vb
        B = L @ (C @ Ldag)
        B = 0.5 * (B + B.conj().swapaxes(-1, -2))
        betas[i] = B
        sq = B @ B
        sq = 0.5 * (sq + sq.conj().swapaxes(-1, -2))
        sqs.append(sq)
        Ss.append(np.tensordot(M, sq, axes=([1], [0])))
        Cs.append(C)
    Stot = sum(Ss)
    F = 0.0
    Gs = []
    for i in range(m):
        Q = Stot - Ss[i]
        F += 0.5 * float(np.real(np.vdot(sqs[i], Q)))
        B = betas[i]
        G = B @ Q + Q @ B
        Gs.append(0.5 * (G + G.conj().swapaxes(-1, -2)))
    F = float(F)
    # mc
    mc = float("nan")
    if need_mc:
        Tmax = 0.0
        for i in range(m):
            sq_u = sqs[i][US]
            for j in range(i + 1, m):
                T = np.einsum("kab,kab->k", np.conj(sq_u), sqs[j][VS]).real
                t = float(T.max())
                if t > Tmax:
                    Tmax = t
        mc = float(np.sqrt(max(Tmax, 0.0)))
    # L gradient
    gL_amb = np.zeros_like(L)
    gVs_amb = np.empty_like(Vs)
    for i in range(m):
        Vb = Vs[i].reshape(NV, r, r)
        # gL block: G_i @ L @ C_i, summed over u
        tmp = Gs[i] @ L
        gL_amb += np.sum(tmp @ Cs[i], axis=0)
        # H_i = L^dag G_i L
        H = Ldag @ (Gs[i] @ L)
        gVb = 2.0 * (Vb @ H)
        gVs_amb[i] = gVb.reshape(nr, r)
    gL_amb *= 2.0
    gL = project_L_tangent(L, gL_amb)
    gVs = np.empty_like(Vs)
    for i in range(m):
        gVs[i] = project_v_tangent(Vs[i], gVs_amb[i])
    return F, mc, gL, gVs, betas


def diagnostics_from_betas(betas, rho):
    """Independent-ish diagnostics matching common.verify_ensemble fields."""
    m, nv, r, r2 = betas.shape
    herm_arr = 0.5 * (betas + betas.conj().swapaxes(-1, -2))
    herm = float(np.max(np.abs(betas - betas.conj().swapaxes(-1, -2))))
    ev = np.linalg.eigvalsh(herm_arr)
    min_eig_b = float(ev.min())
    sums = betas.sum(axis=1)
    sum_res = float(np.max(np.abs(sums - rho[None])))
    rho_h = 0.5 * (rho + rho.conj().T)
    min_eig_r = float(np.linalg.eigvalsh(rho_h).min())
    return {
        "min_eig_betas": min_eig_b,
        "max_hermiticity_err_betas": herm,
        "sum_residual_max_abs": sum_res,
        "min_eig_rho": min_eig_r,
        "trace_rho": float(np.trace(rho_h).real),
    }


def rho_of(L):
    return L @ L.conj().T


def build_state_from_betas(betas, iters=60, verbose=False):
    """Clean betas into a feasible manifold state (L, Vs).

    Alternating projections onto {PSD} and {equal sums = rho PSD trace 1}
    followed by whitening and PSD factorization.  Returns (L, Vs, info).
    """
    import polish_ref as PR
    b = np.asarray(betas, dtype=np.complex128).copy()
    b = 0.5 * (b + b.conj().swapaxes(-1, -2))
    rho = None
    for it in range(iters):
        b = PR.psd_proj(b)
        sums = b.sum(axis=1)
        rho_raw = sums.mean(axis=0)
        rho_c = PR.psd_single(0.5 * (rho_raw + rho_raw.conj().T))
        tr = float(np.trace(rho_c).real)
        rho = rho_c / tr
        b = b / tr
        D = rho[None] - b.sum(axis=1)
        b = b + D[:, None] / NV
    # after loop sums equal rho; check PSD
    info = diagnostics_from_betas(b, rho)
    info["projection_iters"] = iters
    # PSD square root of rho
    wr, Ur = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    wr = np.clip(wr, 1e-300, None)
    rho = (Ur * wr) @ Ur.conj().T
    rho = rho / np.trace(rho).real
    L = (Ur * np.sqrt(wr)) @ Ur.conj().T
    L = L / np.linalg.norm(L)
    Linv = (Ur * (1.0 / np.sqrt(wr))) @ Ur.conj().T
    r = rho.shape[0]
    Vs = np.empty((b.shape[0], NV * r, r), dtype=np.complex128)
    max_factor_err = 0.0
    for i in range(b.shape[0]):
        C = Linv @ (b[i] @ Linv.conj().T)
        C = 0.5 * (C + C.conj().swapaxes(-1, -2))
        # factor each Hermitian PSD block
        Vb = np.empty((NV, r, r), dtype=np.complex128)
        for u in range(NV):
            w, U = np.linalg.eigh(C[u])
            w = np.clip(w, 0.0, None)
            # C = U diag(w) U^dag = V^dag V with V = diag(sqrt(w)) U^dag
            Vb[u] = (np.sqrt(w)[:, None]) * U.conj().T
        Vf = Vb.reshape(NV * r, r)
        Vf = polar_retract(Vf)
        Vs[i] = Vf
        Crec = Vb.conj().swapaxes(-1, -2) @ Vb
        max_factor_err = max(max_factor_err, float(np.max(np.abs(Crec - C))))
    Lnew = L / np.linalg.norm(L)
    # gauge-align: ensure L is normalized
    return Lnew, Vs, {"cleaned": info, "max_factor_err": max_factor_err}
