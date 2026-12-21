#!/usr/bin/env python3
"""w02lib.py -- shared utilities for W02 (general-PSD beta ensemble feasibility
on C7 strong-square, m=11).

All conventions match lower/common/c7sq.py (imported read-only).  Exact
unrestricted ensemble:
    rho >= 0, beta_i^u >= 0 (i=0..m-1, u=0..48)
    sum_u beta_i^u = rho                for every message i
    beta_i^u beta_j^v = 0               for i != j, u confusable v.

Block-frame representation with K rows per site (1 <= K <= r)
--------------------------------------------------------------
beta_i^u = sum_{k=1}^K (w_{i,u,k})^* w_{i,u,k} = (B_i^u)^* B_i^u,  B_i^u in C^{K x r}.
K = r is the COMPLETE general-PSD ansatz at rank r (K=1 is the old
rank-one-per-site baseline).  Stacking the blocks of message i gives
W_i in C^{(49 K) x r}, and W_i^* W_i = rho.  For PSD beta the zero-product
condition beta_i^u beta_j^v = 0 is EQUIVALENT to the row-orthogonality
    B_i^u (B_j^v)^* = 0    (a K x K matrix).
Indeed Tr(beta_i^u beta_j^v) = Tr(B_i^u B_j^{v*} B_j^v B_i^{u*})
= ||B_i^u (B_j^v)^*||_F^2.  Diagonalising rho by a common unitary gives
rho = diag(lam^2), W_i = Q_i diag(lam) with Q_i^* Q_i = I_r.
Objective Fo = 2 sum_{i<j} sum_{u~v} ||B_i^u (B_j^v)^*||_F^2 = 0 iff (Z).
"""
from __future__ import annotations

import importlib.util
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_COMMON = os.path.normpath(os.path.join(_HERE, "..", "..", "..", "common"))
_c7sq_path = os.path.join(_COMMON, "c7sq.py")
_spec = importlib.util.spec_from_file_location("c7sq_w02", _c7sq_path)
c7sq = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c7sq)

N = c7sq.N
NV = c7sq.NV
VERT = c7sq.VERT
M = c7sq.M
EDGES = c7sq.EDGES
NBR = np.array([[v for v in range(NV) if M[u, v] > 0] for u in range(NV)], dtype=np.int64)
assert NBR.shape == (NV, 9)
CONF = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
assert len(CONF) == 441

# inverse-neighbour / scatter permutation for the fast objective
INV_NBR = np.zeros((NV, 9), dtype=np.int64)
for _u in range(NV):
    for _k in range(9):
        _v = int(NBR[_u, _k])
        INV_NBR[_u, _k] = int(np.where(NBR[_v] == _u)[0][0])
_PERM = np.zeros(NV * 9, dtype=np.int64)
for _u in range(NV):
    for _k in range(9):
        _PERM[_u * 9 + _k] = int(NBR[_u, _k]) * 9 + int(INV_NBR[_u, _k])
assert len(set(_PERM.tolist())) == NV * 9


def classical_independent_set():
    """Exact maximum independent set of C7 x C7 via HiGHS MILP (deterministic)."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    C = np.zeros((len(EDGES), NV))
    for k, (u, v) in enumerate(EDGES):
        C[k, u] = C[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(C, -np.inf, 1.0))
    if res.status != 0:
        raise RuntimeError("MILP failed: %s" % res.message)
    return [int(i) for i in np.where(np.round(res.x) > 0.5)[0]]


def classical_block_frame(indep, r, K=1, weight=1.0):
    """Classical m=10 Hales code as block frames W_i (NV,K,r) for r<=10.

    At each of the r cyclic vertices one basis direction e_j/weight is placed
    in row 0 of the block; all other rows are zero.  weight=1/sqrt(r) gives
    rho = I_r/r.
    """
    W = [np.zeros((NV, K, r), dtype=np.complex128) for _ in range(10)]
    for i in range(10):
        for j in range(r):
            u = indep[(i + j) % 10]
            W[i][u][0, j] = weight
    lam = np.full(r, weight)
    return W, lam


def W_to_Q(W, lam):
    """W: (m,NV,K,r) block frames -> Q: (m, NV*K, r) Stiefel matrices."""
    W = np.asarray(W)
    lam = np.asarray(lam)
    m, nv, K, r = W.shape
    return (W.reshape(m, nv * K, r) / lam[None, None, :])


def Q_to_W(Q, lam, K):
    Q = np.asarray(Q)
    m, nrows, r = Q.shape
    return (Q * lam[None, None, :]).reshape(m, NV, K, r)


def W_to_betas_rho(W):
    """From blocks W (m,NV,K,r) build betas (m,NV,r,r), rho (r,r)."""
    W = np.asarray(W, dtype=np.complex128)
    m, nv, K, r = W.shape
    betas = np.zeros((m, nv, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(nv):
            Bu = W[i, u]  # K x r
            betas[i, u] = Bu.conj().T @ Bu
    rho = betas[0].sum(axis=0)
    return rho, betas


def residual_report(betas, rho=None, tol=1e-12):
    """Vectorised residual audit of a general beta ensemble (m,NV,r,r)."""
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, _ = betas.shape
    if rho is None:
        rho = betas[0].sum(axis=0)
    rho = np.asarray(rho, dtype=np.complex128)
    herm_b = 0.5 * (betas + betas.conj().transpose(0, 1, 3, 2))
    herm_rho = 0.5 * (rho + rho.conj().T)

    min_eig_rho = float(np.min(np.linalg.eigvalsh(herm_rho)))
    min_eig_beta = float(np.min(np.linalg.eigvalsh(herm_b.reshape(-1, r, r))))
    sums = betas.sum(axis=1)
    sum_res = max(float(np.linalg.norm(sums[i] - herm_rho)) for i in range(m))

    cross_max = 0.0
    cross_sq = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = np.matmul(betas[i][:, None, :, :], betas[j][None, :, :, :])
            K = K * M[:, :, None, None]
            nrm2 = float(np.sum(np.abs(K) ** 2))
            cross_sq += 2.0 * nrm2
            if nrm2 > 0:
                mx = float(np.sqrt(np.max(np.sum(np.abs(K) ** 2, axis=(2, 3)))))
                if mx > cross_max:
                    cross_max = mx
    rho_norm = float(np.linalg.norm(rho))
    herm_rho_err = float(np.max(np.abs(rho - rho.conj().T)))
    herm_b_err = float(np.max(np.abs(betas - betas.conj().transpose(0, 1, 3, 2))))
    out = {
        "m": int(m), "r": int(r), "dim": int(nv),
        "rho_fro": rho_norm,
        "hermiticity_rho": herm_rho_err,
        "hermiticity_beta_max": herm_b_err,
        "min_eig_rho": min_eig_rho,
        "min_eig_beta": min_eig_beta,
        "sum_residual": float(sum_res),
        "sum_residual_rel": float(sum_res / max(rho_norm, 1e-300)),
        "cross_product_fro_max": float(cross_max),
        "cross_product_fro_rel": float(cross_max / max(rho_norm ** 2, 1e-300)),
        "cross_product_sq_sum": float(cross_sq),
    }
    out["residual_metric"] = max(out["sum_residual"], out["cross_product_fro_max"])
    out["feasible_numeric_1e-12"] = bool(
        herm_rho_err <= tol and herm_b_err <= tol and min_eig_rho >= -tol
        and min_eig_beta >= -tol and out["sum_residual"] <= tol
        and out["cross_product_fro_max"] <= tol)
    return out


def objective_from_betas(betas):
    """Fo_beta = 2 sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2."""
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    F = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = np.matmul(betas[i][:, None], betas[j][None, :]) * M[:, :, None, None]
            F += 2.0 * float(np.sum(np.abs(K) ** 2))
    return F


# ---------- block-frame objective and gradient (arbitrary K rows/site) ----------

def block_fo_grad_W_full(W):
    """Reference (dense NV x NV) block Fo/gradient.  W: (m,NV,K,r)."""
    W = np.asarray(W)
    m, nv, Kdim, r = W.shape
    Fo = 0.0
    G = np.zeros_like(W)
    for i in range(m):
        Wi = W[i]
        for j in range(i + 1, m):
            Wj = W[j]
            Wjh = Wj.conj().transpose(0, 2, 1)
            K = np.matmul(Wi[:, None, :, :], Wjh[None, :, :, :]) * M[:, :, None, None]
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            G[i] += 2.0 * np.matmul(K, Wj[None, :, :, :]).sum(axis=1)
            G[j] += 2.0 * np.matmul(K.conj().transpose(0, 1, 3, 2), Wi[:, None, :, :]).sum(axis=0)
    return float(Fo), G


def block_fo_grad_W(W):
    """Neighbour-list block Fo/gradient; W: (m,NV,K,r)."""
    W = np.asarray(W)
    m, nv, Kdim, r = W.shape
    Fo = 0.0
    G = np.zeros_like(W)
    for i in range(m):
        Wi = W[i]
        for j in range(i + 1, m):
            Wj = W[j]
            Wjn = Wj[NBR]                         # (NV,9,K,r)
            Wjnh = Wjn.conj().swapaxes(-1, -2)      # (NV,9,r,K)
            Kmat = np.matmul(Wi[:, None, :, :], Wjnh)  # (NV,9,K,K)
            Fo += 2.0 * float(np.sum(np.abs(Kmat) ** 2))
            G[i] += 2.0 * np.matmul(Kmat, Wjn).sum(axis=1)
            Kt = Kmat.conj().swapaxes(-1, -2)
            T = np.empty_like(Kt)
            T.reshape(-1, Kdim, Kdim)[_PERM] = Kt.reshape(-1, Kdim, Kdim)
            G[j] += 2.0 * np.matmul(T, Wi[NBR]).sum(axis=1)
    return float(Fo), G


def stiefel_project(Q, G):
    """Tangent-space projection at Q (Q^*Q=I) for real inner product Re Tr."""
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def orthonormalize(Q):
    """Polar projection onto complex Stiefel manifold {Q^*Q=I}."""
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def block_obj_grad_Q(Q, lam, K):
    """Fo(Q,lam) and gradients; Q: (m, NV*K, r) Stiefel, lam: length r."""
    Q = np.asarray(Q)
    m, nrows, r = Q.shape
    Wflat = Q * lam[None, None, :]
    W = Wflat.reshape(m, NV, K, r)
    Fo, GW = block_fo_grad_W(W)
    GQ = np.zeros_like(Q)
    gl = np.zeros(r)
    for i in range(m):
        GWflat = GW[i].reshape(nrows, r)
        GQ[i] = stiefel_project(Q[i], GWflat * lam[None, :])
        gl += np.real(np.sum(Q[i].conj() * GWflat, axis=0))
    return float(Fo), GQ, 2.0 * gl


def objective_blocks_stiefel(Q, lam, K):
    m, nrows, r = Q.shape
    W = (Q * lam[None, None, :]).reshape(m, NV, K, r)
    Fo, _ = block_fo_grad_W(W)
    return Fo, W


def random_Q(m, r, seed, K=1, real=False):
    rng = np.random.default_rng(seed)
    nrows = NV * K
    Q = []
    for _ in range(m):
        if real:
            Z = rng.normal(size=(nrows, r))
        else:
            Z = rng.normal(size=(nrows, r)) + 1j * rng.normal(size=(nrows, r))
        Q.append(orthonormalize(Z))
    return np.asarray(Q)


def unit_lam(r, seed=None, kind="uniform"):
    if kind == "uniform" or seed is None:
        return np.ones(r) / np.sqrt(r)
    rng = np.random.default_rng(seed)
    if kind == "dirichlet":
        a = rng.dirichlet(np.ones(r) * 1.5)
        return np.sqrt(a)
    if kind == "near_uniform":
        a = np.ones(r) + 0.05 * rng.normal(size=r)
        a = np.maximum(a, 0.2)
        return np.sqrt(a / np.sum(a))
    raise ValueError(kind)


def save_best(outdir, prefix, rho, betas, meta):
    return c7sq.save_candidate(outdir, rho, betas, meta=meta, prefix=prefix)


def verify_common(rho, betas, tol=1e-12):
    """Call the shared c7sq.verify_ensemble (independent nested-loop audit)."""
    return c7sq.verify_ensemble(rho, betas, tol=tol)


def finite_difference_check(seed=0, r=2, m=3, K=2):
    Q = random_Q(m, r, seed, K=K)
    rng = np.random.default_rng(seed + 99)
    lam = np.ones(r) / np.sqrt(r)
    F0, GQ, gl = block_obj_grad_Q(Q, lam, K)
    eps = 1e-6
    dQ = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
    Qp = Q.copy()
    Qm = Q.copy()
    for i in range(m):
        Z = stiefel_project(Q[i], dQ[i])
        Qp[i] = orthonormalize(Q[i] + eps * Z)
        Qm[i] = orthonormalize(Q[i] - eps * Z)
    Fp, _, _ = block_obj_grad_Q(Qp, lam, K)
    Fm, _, _ = block_obj_grad_Q(Qm, lam, K)
    num = (Fp - Fm) / (2 * eps)
    ana = 2.0 * np.real(np.sum(GQ.conj() * dQ))
    return float(abs(num - ana) / max(1.0, abs(ana)))


if __name__ == "__main__":
    err = finite_difference_check()
    print("finite_difference_rel_err=%.3e" % err)
    assert err < 2e-5, err
    indep = classical_independent_set()
    print("alpha_indep_size", len(indep))
    for K in (1, 2, 4):
        W, lam = classical_block_frame(indep, r=4, K=K)
        rho, bet = W_to_betas_rho(W)
        rep = residual_report(bet, rho)
        print("classical m10 r4 K=%d:" % K,
              {k: rep[k] for k in ("sum_residual", "cross_product_fro_max",
                                    "min_eig_beta", "min_eig_rho")})
        assert rep["sum_residual"] < 1e-12 and rep["cross_product_fro_max"] < 1e-12
        Fo, Wchk = objective_blocks_stiefel(W_to_Q(W, lam), lam, K)
        print("  block Fo classical =", Fo)
        assert Fo < 1e-24
    # K=1 reproduces the old rank-one-per-site parametrisation on random data
    for K in (1, 3):
        Qr = random_Q(11, 3, 123, K=K)
        Fo, _ = objective_blocks_stiefel(Qr, unit_lam(3), K)
        print("random m11 r3 K=%d Fo = %.10f" % (K, Fo))
    # reference vs fast consistency
    rng = np.random.default_rng(5)
    W = rng.normal(size=(4, 49, 3, 2)) + 1j * rng.normal(size=(4, 49, 3, 2))
    F1, G1 = block_fo_grad_W_full(np.asarray(W))
    F2, G2 = block_fo_grad_W(np.asarray(W))
    print("full vs fast: dF=%.2e dG=%.2e" % (abs(F1 - F2), np.max(np.abs(G1 - G2))))
    assert abs(F1 - F2) < 1e-12 and np.max(np.abs(G1 - G2)) < 1e-12


def alignment_metrics(betas):
    """Scale-invariant range-alignment residuals for a general beta ensemble.

    worst_align = max_{i!=j, u~v} ||beta_i^u beta_j^v||_F / (||beta_i^u||_F ||beta_j^v||_F)
                  (0 iff every nonzero confusable pair has orthogonal ranges)
    rms_align   = sqrt( sum ||prod||^2 / sum (||beta_i^u|| ||beta_j^v||)^2 )
    raw_max     = max ||prod||_F ; raw_Fo = 2 sum ||prod||^2.
    Pairs with a zero block are skipped (zero block contributes no constraint).
    """
    B = np.asarray(betas, dtype=np.complex128)
    m, nv, r, _ = B.shape
    nrm = np.linalg.norm(B.reshape(m, nv, -1), axis=-1)  # (m,nv)
    worst = 0.0
    worst_pair = None
    num = 0.0
    den = 0.0
    rawmax = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = np.matmul(B[i][:, None], B[j][NBR])    # (nv,9,r,r)
            pr = np.linalg.norm(K.reshape(nv, 9, -1), axis=-1)
            rm = float(np.max(pr))
            if rm > rawmax:
                rawmax = rm
            num += float(np.sum(pr ** 2))
            denom = nrm[i][:, None] * nrm[j][NBR]
            den += float(np.sum(denom ** 2))
            mask = denom > 1e-30
            if np.any(mask):
                ratio = np.where(mask, pr / np.maximum(denom, 1e-300), 0.0)
                idx = np.unravel_index(int(np.argmax(ratio)), ratio.shape)
                val = float(ratio[idx])
                if val > worst:
                    worst = val
                    worst_pair = [i, j, int(idx[0]), int(NBR[idx[0], idx[1]])]
    return {
        "worst_align": worst,
        "worst_align_pair": worst_pair,
        "rms_align": float(np.sqrt(num / max(den, 1e-300))),
        "raw_cross_max": rawmax,
        "raw_align_den": den,
    }


def betas_to_W(pretend_betas, tol=1e-10):
    """Cholesky/eigen factor of PSD betas -> block-frame W (m,NV,K=r,r).

    beta_i^u = B_i^{u*} B_i^u with B_i^u = diag(sqrt(eig)) U^*.
    Only valid for genuine PSD blocks; clips tiny negative eigenvalues.
    """
    B = np.asarray(pretend_betas, dtype=np.complex128)
    m, nv, r, _ = B.shape
    W = np.zeros((m, nv, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(nv):
            H = 0.5 * (B[i, u] + B[i, u].conj().T)
            w, V = np.linalg.eigh(H)
            w = np.maximum(w, 0.0)
            # B_i^u = diag(sqrt(w)) V^*
            W[i, u] = (np.sqrt(w)[:, None] * V.conj().T)
    return W


def W_to_stiefel_Q_lam(W):
    """From W (m,NV,K,r) with common W_i^* W_i = rho, return Q (m,NV*K,r), lam.

    Diagonalises the mean frame rho = U diag(lam^2) U^*; W_i <- W_i U;
    Q_i = W_i diag(1/lam).
    """
    W = np.asarray(W, dtype=np.complex128)
    m, nv, K, r = W.shape
    frames = []
    for i in range(m):
        Wi = W[i].reshape(nv * K, r)
        frames.append(Wi.conj().T @ Wi)
    rho = np.mean(np.asarray(frames), axis=0)
    rho = 0.5 * (rho + rho.conj().T)
    w, U = np.linalg.eigh(rho)
    w = np.maximum(w, 1e-16)
    lam = np.sqrt(w)
    Q = np.zeros((m, nv * K, r), dtype=np.complex128)
    for i in range(m):
        Wi = W[i].reshape(nv * K, r) @ U
        Q[i] = Wi / lam[None, :]
    # polar re-orthonormalise to kill any frame mismatch of W_i^*W_i vs rho
    for i in range(m):
        Q[i] = orthonormalize(Q[i])
    return Q, lam
