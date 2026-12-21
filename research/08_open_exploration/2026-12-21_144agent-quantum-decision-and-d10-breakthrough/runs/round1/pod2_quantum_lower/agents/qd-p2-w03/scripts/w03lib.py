#!/usr/bin/env python3
"""qd-p2-w03 library: C7 strong-square m=11 quantum lower-bound polishing.

Read-only inputs:
  * PRIOR runs/round2/pod4_lower_round2/common/c7sq.py  (conventions/verifier)
  * PRIOR runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/outputs/
        baseline_m11_x_p0.0005.json  (degree-3 SCS pseudo-moment)
  * research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/
        npa2_sdp.py  (moment builders)

Provides:
  * Gc reconstruction (corrected site-dependent conjugation)
  * fast residual metrics (cross max / sum residual) and F objective+gradient
  * exact-sum PSD POVM parameterisation (W11-style X=L L^*, A=S^-1/2 X S^-1/2,
    beta = diag(sqrt(lam)) A diag(sqrt(lam)), lam=softmax(theta)) with analytic
    gradient backpropagated through S^-1/2 and softmax.
  * auxiliary projected-gradient / alternating-projection utilities.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = AGENT.parents[4]
ROOT = CAMPAIGN.parents[2]
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR_R2 = PRIOR / "runs/round2/pod4_lower_round2"
PRIOR_R1 = PRIOR / "runs/round1/pod4_quantum_alpha"
PRIOR_COMMON = PRIOR_R2 / "common"
PSEUDO_JSON = PRIOR_R1 / "upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json"
OLD_SDP = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
W06_ARRAYS = PRIOR_R2 / "agents/lq-p4l-w06/outputs/arrays"
W07_OUT = PRIOR_R2 / "agents/lq-p4l-w07/outputs"
LEAD_OUT = PRIOR_R2 / "agents/lq-pod4-lower/outputs"

OUT = AGENT / "outputs"
ARRAYS = OUT / "arrays"
LOGS = OUT / "logs"
REPORTS = OUT / "reports"
for _d in (OUT, ARRAYS, LOGS, REPORTS):
    _d.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(PRIOR_COMMON))
import c7sq  # noqa: E402

NV = c7sq.NV
assert NV == 49
M = np.asarray(c7sq.M, dtype=np.float64)
assert M.shape == (49, 49) and int(M.sum()) == 441
CONF = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
CONF_U = np.array([p[0] for p in CONF], dtype=np.int64)
CONF_V = np.array([p[1] for p in CONF], dtype=np.int64)
assert len(CONF) == 441
M64 = M


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))


def herm(B):
    """Hermitian part along the last two axes."""
    return 0.5 * (B + np.conj(np.swapaxes(B, -1, -2)))


# ---------------------------------------------------------------------------
# fast residuals / objective
# ---------------------------------------------------------------------------

def fast_metrics(betas):
    """Fast metrics matching c7sq.verify_ensemble for PSD Hermitian betas.

    Returns dict with sum_residual (relative to the shared rho computed as
    message-0 sum), cross_product_fro_max, F=sum of squared cross norms over
    i<j and all ordered confusable (u,v), and the maximizing pair.
    """
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, _ = betas.shape
    assert m == 11 and nv == 49
    rho_sums = betas.sum(axis=1)
    rho0 = rho_sums[0]
    sum_res = float(np.max(np.abs(rho_sums - rho0[None])))
    sq = np.matmul(betas, betas)  # (m,NV,r,r)
    # T_ij[u,v] = ||b_i^u b_j^v||_F^2 = Tr(sq_i^u sq_j^v)
    worst = 0.0
    worst_key = None
    F = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            T = np.einsum("uab,vba->uv", sq[i], sq[j], optimize=True).real
            Tc = T[CONF_U, CONF_V]
            F += float(Tc.sum())
            k = int(np.argmax(Tc))
            t = float(Tc[k])
            if t > worst:
                worst = t
                worst_key = (i, j, int(CONF_U[k]), int(CONF_V[k]))
    return {
        "sum_residual": sum_res,
        "cross_product_fro_max": float(np.sqrt(max(worst, 0.0))),
        "F": F,
        "worst_sq": worst,
        "worst_key": worst_key,
        "residual_metric": max(sum_res, float(np.sqrt(max(worst, 0.0)))),
    }


def obj_grad(betas):
    """F(beta) and its Hermitian gradient (exact for Hermitian betas).

    F = sum_{i<j} sum_{(u,v): M[u,v]=1} ||beta_i^u beta_j^v||_F^2
      = 0.5 * sum_i sum_u Tr((beta_i^u)^2 Q_i^u),
      Q_i^u = sum_{j != i} sum_v M[u,v] (beta_j^v)^2.
    Gradient wrt Hermitian beta_i^u: {beta_i^u, Q_i^u} (anticommutator).
    """
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    sq = np.matmul(betas, betas)
    Ss = [np.tensordot(M, sq[j], axes=([1], [0])) for j in range(m)]
    Stot = sum(Ss)
    F = 0.0
    G = np.empty_like(betas)
    for i in range(m):
        Q = Stot - Ss[i]
        tr = np.einsum("uab,uba->", sq[i], Q, optimize=True)
        F += 0.5 * float(tr.real)
        Gi = np.matmul(betas[i], Q) + np.matmul(Q, betas[i])
        G[i] = 0.5 * (Gi + np.conj(np.swapaxes(Gi, -1, -2)))
    return F, G


def obj_value(betas):
    # cheap value avoiding gradient allocation
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    sq = np.matmul(betas, betas)
    Ss = [np.tensordot(M, sq[j], axes=([1], [0])) for j in range(m)]
    Stot = sum(Ss)
    F = 0.0
    for i in range(m):
        Q = Stot - Ss[i]
        tr = np.einsum("uab,uba->", sq[i], Q, optimize=True)
        F += 0.5 * float(tr.real)
    return F


def pair_T_arrays(betas):
    """Return T[i,j,u,v] = ||beta_i^u beta_j^v||_F^2 = Tr(sq_i^u sq_j^v)
    for all ordered confusable (u,v), as a list of (i,j,Tconf) with Tconf
    ordered along CONF (441,)."""
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    sq = np.matmul(betas, betas)
    out = []
    for i in range(m):
        for j in range(i + 1, m):
            T = np.einsum("uab,vba->uv", sq[i], sq[j], optimize=True).real
            out.append((i, j, T[CONF_U, CONF_V]))
    return out


def weighted_obj_grad(betas, W4):
    """F_W(beta)=sum_{i<j} sum_{u,v} W4[i,j,u,v] ||beta_i^u beta_j^v||_F^2
    with W4 shape (m,m,NV,NV), symmetric W4[j,i,v,u]=W4[i,j,u,v], zero
    outside confusable pairs / i==j.

    Gradient wrt Hermitian beta_i^u: {beta_i^u, Q_i^u},
    Q_i^u = sum_{j!=i} sum_v W4[i,j,u,v] (beta_j^v)^2.
    """
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    sq = np.matmul(betas, betas)
    Q = np.zeros_like(betas)
    F = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            Wm = W4[i, j]
            if not np.any(Wm):
                continue
            T = np.einsum("uab,vba->uv", sq[i], sq[j], optimize=True).real
            F += float(np.sum(Wm * T))
            Q[i] += np.einsum("uv,vab->uab", Wm, sq[j], optimize=True)
            Q[j] += np.einsum("uv,uab->vab", Wm, sq[i], optimize=True)
    G = np.empty_like(betas)
    for i in range(m):
        Gi = np.matmul(betas[i], Q[i]) + np.matmul(Q[i], betas[i])
        G[i] = 0.5 * (Gi + np.conj(np.swapaxes(Gi, -1, -2)))
    return float(F), G


# ---------------------------------------------------------------------------
# projections (for PGD baseline / feasibility repair)
# ---------------------------------------------------------------------------

def psd_proj(A):
    H = herm(A)
    w, V = np.linalg.eigh(H)
    wp = np.maximum(w, 0.0)
    return (V * wp[..., None, :]) @ np.conj(np.swapaxes(V, -1, -2))


def proj_sum_equal(X, rho_target=None):
    """Orthogonal projection onto {sum_u X_i^u = rho same for all i}.

    If rho_target is None the common rho is the average of message sums.
    """
    X = herm(X)
    S = X.sum(axis=1)
    rho_bar = S.mean(axis=0) if rho_target is None else rho_target
    delta = (rho_bar[None, :, :] - S) / float(NV)
    return X + delta[:, None, :, :]


def proj_free(X, iters=6):
    """Alternating projections: PSD blocks + equal message sums + PSD trace-1
    rho (free, recomputed as mean of message sums)."""
    X = herm(X).copy()
    rho = None
    for _ in range(iters):
        X = psd_proj(X)
        sums = X.sum(axis=1)
        rho_raw = sums.mean(axis=0)
        rho_c = psd_proj(rho_raw)
        tr = float(np.trace(rho_c).real)
        if tr <= 0:
            raise ValueError("nonpositive trace in proj_free")
        rho = rho_c / tr
        X = X / tr
        delta = (rho[None, :, :] - X.sum(axis=1)) / float(NV)
        X = X + delta[:, None, :, :]
    return X, rho


def proj_A_fixed_rho(B, rho, inner=8):
    """Dykstra projection of blocks onto {PSD blocks, sum_u B_i^u = rho}."""
    B = herm(B).copy()
    rho = herm(rho)
    X = B.copy()
    p = np.zeros_like(X)
    q = np.zeros_like(X)
    for _ in range(inner):
        Y = psd_proj(X + p)
        p = X + p - Y
        S = Y.sum(axis=1)
        delta = (rho[None, :, :] - S) / float(NV)
        X = Y + q + delta[:, None, :, :]
        q = Y + q - X
    return herm(X)


def repair_seed(rho, betas, dykstra_iters=10, delta=1e-9):
    """Make (rho, betas) exactly PSD + equal-sum, then add a tiny strictly
    positive-definite regularization so rho has positive eigenvalues.

    rho' = (1-delta) rho + (delta/r) I
    beta' = (1-delta) beta + (delta/(r*NV)) I
    so sum_u beta'^u = rho' and Tr rho' = 1.
    """
    rho = herm(np.asarray(rho, dtype=np.complex128))
    betas = herm(np.asarray(betas, dtype=np.complex128))
    m, nv, r, _ = betas.shape
    # PSD projection of rho, trace-normalize
    w, V = np.linalg.eigh(rho)
    w = np.maximum(w, 0.0)
    rho = (V * w[None, :]) @ V.conj().T
    tr = float(np.trace(rho).real)
    rho = rho / tr
    # Dykstra with fixed rho
    betas = proj_A_fixed_rho(betas, rho, inner=dykstra_iters)
    # tiny strictly-PD regularization (keeps sums exact, trace 1)
    rho_r = (1.0 - delta) * rho + (delta / r) * np.eye(r, dtype=np.complex128)
    betas_r = (1.0 - delta) * betas + (delta / (r * nv)) * np.eye(r, dtype=np.complex128)[None, None]
    return rho_r, herm(betas_r)


def diag_metrics(betas, rho=None):
    betas_h = herm(betas)
    ev = np.linalg.eigvalsh(betas_h)
    if rho is None:
        rho = betas_h.sum(axis=1)[0]
    rho_h = herm(rho)
    evr = np.linalg.eigvalsh(rho_h)
    return {
        "min_eig_beta": float(ev.min()),
        "max_eig_beta": float(ev.max()),
        "hermiticity_beta": float(np.max(np.abs(betas - betas_h))),
        "min_eig_rho": float(evr.min()),
        "trace_rho": float(np.trace(rho_h).real),
        "sum_residual": float(np.max(np.abs(betas.sum(axis=1) - rho_h[None]))),
    }


# ---------------------------------------------------------------------------
# Gc reconstruction from the prior degree-3 SCS pseudo-moment
# ---------------------------------------------------------------------------

def load_npa2():
    spec = importlib.util.spec_from_file_location("w03_old_npa2_sdp", str(OLD_SDP))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_newidx(itarget, utarget, verts):
    N = 49
    newidx = np.zeros(1 + 11 * N, dtype=int)
    newidx[0] = 0
    pi = list(range(11))
    if itarget != 0:
        pi[0], pi[itarget] = itarget, 0
    ux, uy = verts[utarget]
    for i2 in range(11):
        for u2, (a, b) in enumerate(verts):
            vv = ((a + ux) % 7, (b + uy) % 7)
            newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + verts.index(vv)
    return newidx


def reconstruct_gc(ds=(4, 5, 6)):
    """Return {d: dict(Gs_raw, rho_norm, betas_norm, lam, ...)}.

    Gc(i,u) = D^{-1/2} (E[newidx]^T L0 E[newidx]) D^{-1/2}
    with E = top-r eigenvectors of prior M2 (540x540), D=top-r eigenvalues.
    """
    import json as _json
    with open(PSEUDO_JSON, "r") as fh:
        rec = _json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    mod = load_npa2()
    par = mod.build_parameterization(11)
    M2 = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    evM, evecs = np.linalg.eigh(M2)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    ev_desc = evM[order]
    VERT = c7sq.VERT
    out = {}
    for d in ds:
        r = d * d
        t0 = time.time()
        lam = np.clip(ev_desc[:r], 1e-300, None)
        E = Efull[:, :r]
        inv_sqrt = 1.0 / np.sqrt(lam)
        Gs = np.empty((11, NV, r, r), dtype=np.complex128)
        for it in range(11):
            for ut in range(NV):
                idx = build_newidx(it, ut, VERT)
                Ei = E[idx]
                Gs[it, ut] = (Ei.T @ L0 @ Ei) * inv_sqrt[:, None] * inv_sqrt[None, :]
        Gs = herm(Gs)
        Hs = Gs.sum(axis=1)
        H0 = herm(Hs[0])
        trH0 = float(np.trace(H0).real)
        rho = H0 / trH0
        betas = Gs / trH0
        out[d] = {
            "Gs_raw": Gs, "rho": rho, "betas": betas, "lam": lam,
            "Tr_H0_raw": trH0, "H_diff_raw": float(np.max(np.abs(Hs - Hs[0]))),
            "seconds": round(time.time() - t0, 2),
        }
    return out


# ---------------------------------------------------------------------------
# exact-sum PSD POVM parameterisation with analytic gradients
# ---------------------------------------------------------------------------

def softmax_last0(theta):
    """theta length r-1 -> probabilities length r with logits [theta, 0]."""
    r = len(theta) + 1
    z = np.empty(r, dtype=np.float64)
    z[:-1] = theta
    z[-1] = 0.0
    z = z - np.max(z)
    e = np.exp(z)
    return e / e.sum()


class ExactSumPOVM:
    """Exact-sum PSD POVM parameterisation.

    Parameters p (real vector):
      * L: for each (i,u) a complex lower-triangular r x r matrix with real
        diagonal (r^2 real parameters per block); X_i^u = L_i^u (L_i^u)^H.
      * theta (r-1 real): lam = softmax([theta,0]); rho = diag(lam).
    Forward:
      S_i = sum_u X_i^u, Y_i = S_i^{-1/2},
      A_i^u = Y_i X_i^u Y_i  (PSD, sum_u A_i^u = I_r),
      beta_i^u = diag(sqrt(lam)) A_i^u diag(sqrt(lam)).
    Then beta_i^u PSD, sum_u beta_i^u = diag(lam) = rho for every i,
    Tr rho = 1.  Objective F(beta) as in w03lib.obj_grad.
    """

    def __init__(self, m=11, r=16, nv=NV):
        self.m = int(m)
        self.r = int(r)
        self.nv = int(nv)
        self.n_diag = r
        self.n_off = r * (r - 1) // 2
        self.n_block = self.n_diag + 2 * self.n_off  # r^2 real per block
        self.nL = self.m * self.nv * self.n_block
        self.ntheta = r - 1
        self.n = self.nL + self.ntheta
        self._tri_cache = None

    # -- packing helpers ---------------------------------------------------
    def _pack_block(self, L):
        """L complex lower-tri (real diag) -> real vector of length n_block."""
        r = self.r
        vals = [np.real(np.diag(L))]
        idx = np.tril_indices(r, -1)
        off = L[idx]
        return np.concatenate([vals[0], off.real, off.imag])

    def _unpack_blocks(self, pL):
        """Real vector (m*nv*n_block) -> L complex (m,nv,r,r)."""
        r = self.r
        m, nv = self.m, self.nv
        B = pL.reshape(m, nv, self.n_block)
        L = np.zeros((m, nv, r, r), dtype=np.complex128)
        d = B[:, :, : self.n_diag]
        a = np.arange(r)
        L[:, :, a, a] = d
        idx = np.tril_indices(r, -1)
        noff = len(idx[0])
        off_re = B[:, :, self.n_diag: self.n_diag + noff]
        off_im = B[:, :, self.n_diag + noff:]
        L[:, :, idx[0], idx[1]] = off_re + 1j * off_im
        return L

    def pack_betas(self, betas, rho=None, val_floor_rel=1e-14):
        """Construct a parameter vector reproducing given beta (approximately
        exactly when betas are PSD with exact common sum and rho diag-able).

        We rotate to rho eigenbasis, set lam=eigvals(rho), A=D^-1 beta D^-1,
        renormalise A_i to exact sum I (whitening), clip PSD, Cholesky.
        """
        betas = herm(np.asarray(betas, dtype=np.complex128))
        m, nv, r, _ = betas.shape
        assert m == self.m and nv == self.nv and r == self.r
        if rho is None:
            rho = betas.sum(axis=1)[0]
        rho = herm(rho)
        vals, U = np.linalg.eigh(rho)
        # keep all eigvals positive for softmax logits
        vals = np.clip(vals, 1e-300, None)
        vals = vals / vals.sum()
        U = U  # columns eigenvectors
        brot = np.einsum("ab,iubc,cd->iuad", U.conj().T, betas, U, optimize=True)
        brot = herm(brot)
        s = np.sqrt(vals)
        # whitening with floor to avoid explosion on numerically-zero directions
        inv = np.where(vals > val_floor_rel * vals.max(), 1.0 / s, 0.0)
        A = brot * inv[None, None, :, None] * inv[None, None, None, :]
        A = herm(A)
        # make exact sum_u A_i^u = I per message by congruence whitening
        Ssum = A.sum(axis=1)
        for i in range(m):
            w, V = np.linalg.eigh(herm(Ssum[i]))
            w = np.maximum(w, 1e-30)
            Yi = (V * (w ** -0.5)[None, :]) @ V.conj().T
            A[i] = Yi[None] @ A[i] @ Yi[None]
            A[i] = herm(A[i])
        # clip tiny negative eigenvalues, then renormalise sums exactly
        for it in range(8):
            w, V = np.linalg.eigh(A)
            wp = np.maximum(w, 0.0)
            A = (V * wp[..., None, :]) @ np.conj(np.swapaxes(V, -1, -2))
            Ssum = A.sum(axis=1)
            for i in range(m):
                w2, V2 = np.linalg.eigh(herm(Ssum[i]))
                w2 = np.maximum(w2, 1e-30)
                Yi = (V2 * (w2 ** -0.5)[None, :]) @ V2.conj().T
                A[i] = Yi[None] @ A[i] @ Yi[None]
                A[i] = herm(A[i])
        # Cholesky of each A_i^u (with tiny jitter if needed)
        L = np.zeros((m, nv, r, r), dtype=np.complex128)
        maxerr = 0.0
        for i in range(m):
            for u in range(nv):
                Mmat = herm(A[i, u])
                w, V = np.linalg.eigh(Mmat)
                w = np.maximum(w, 0.0)
                # factor with columns sqrt(w) V^H: M = (sqrt(w) V^H)^H (...)? use L = (V*sqrt(w)) via Cholesky
                # want lower triangular L with L L^H = M
                try:
                    Li = np.linalg.cholesky(Mmat + 1e-300 * np.eye(r))
                except np.linalg.LinAlgError:
                    # fall back to eigen factor avoiding 0
                    Li = (V * np.sqrt(np.maximum(w, 0.0))[None, :])
                    Li = Li.astype(np.complex128)
                L[i, u] = np.tril(Li)
                a = np.arange(r)
                L[i, u, a, a] = np.real(L[i, u, a, a]) + 0j
                rec = L[i, u] @ L[i, u].conj().T
                maxerr = max(maxerr, float(np.max(np.abs(rec - Mmat))))
        pL = np.concatenate([self._pack_block(L[i, u]) for i in range(m) for u in range(nv)])
        logits = np.log(vals) - np.log(vals[-1]) if vals[-1] > 0 else np.log(vals)
        theta = logits[:-1].astype(np.float64)
        # center theta to keep softmax stable (shift invariant)
        theta = theta - np.max(np.concatenate([theta, [0.0]]))
        p = np.concatenate([pL, theta])
        info = {
            "rho_eigvals": vals.astype(np.float64).tolist(),
            "rho_rotation_herm_err": float(np.max(np.abs(U @ np.diag(vals) @ U.conj().T - rho))),
            "A_psd_clip_maxerr": maxerr,
            "sumA_err": float(np.max(np.abs(A.sum(axis=1) - np.eye(r)[None]))),
        }
        return p, info, U

    # -- forward / objective / gradient -----------------------------------
    def forward(self, p):
        r = self.r
        m, nv = self.m, self.nv
        pL = p[: self.nL]
        theta = p[self.nL:]
        L = self._unpack_blocks(pL)
        Lh = np.conj(np.swapaxes(L, -1, -2))
        X = np.matmul(L, Lh)
        X = herm(X)
        S = X.sum(axis=1)
        lam = softmax_last0(theta)
        s = np.sqrt(lam)
        # S^{-1/2} and eigendecomposition per message
        eigs = []
        Ys = np.empty((m, r, r), dtype=np.complex128)
        for i in range(m):
            w, V = np.linalg.eigh(herm(S[i]))
            w = np.maximum(w, 1e-300)
            Ys[i] = (V * (w ** -0.5)[None, :]) @ V.conj().T
            eigs.append((w, V))
        Yb = Ys[:, None, :, :]
        A = np.matmul(np.matmul(Yb, X), Yb)
        A = herm(A)
        beta = A * s[None, None, :, None] * s[None, None, None, :]
        beta = herm(beta)
        return {
            "L": L, "X": X, "S": S, "Ys": Ys, "eigs": eigs, "lam": lam,
            "s": s, "A": A, "beta": beta, "theta": theta,
        }

    def objective_grad(self, p, need_grad=True, W4=None):
        fw = self.forward(p)
        beta = fw["beta"]
        r = self.r
        m, nv = self.m, self.nv
        if W4 is None:
            F, G_beta = obj_grad(beta)
        else:
            F, G_beta = weighted_obj_grad(beta, W4)
        if not need_grad:
            return float(F), None, fw
        s = fw["s"]
        A = fw["A"]
        # dF/dA = D G_beta D
        G_A = G_beta * s[None, None, :, None] * s[None, None, None, :]
        G_A = herm(G_A)
        # g_lam
        ASG = np.matmul(A, s[None, None, :, None] * G_beta)
        g_lam = np.einsum("iuaa->a", ASG).real / s
        dot = float(np.dot(g_lam, fw["lam"]))
        g_theta = fw["lam"][:-1] * (g_lam[:-1] - dot)
        # backprop through A = Y X Y and Y = S^{-1/2}
        grad = np.empty(self.n, dtype=np.float64)
        pL = p[: self.nL]
        # accumulate G_L per block
        GL_all = np.empty((m, nv, r, r), dtype=np.complex128)
        for i in range(m):
            Yi = fw["Ys"][i]
            Xi = fw["X"][i]
            GAi = G_A[i]
            YG = np.matmul(Yi[None, :, :], GAi)
            term1 = np.matmul(Xi, YG).sum(axis=0)
            term2 = np.matmul(np.matmul(GAi, Yi[None, :, :]), Xi).sum(axis=0)
            H = term1 + term2
            H = 0.5 * (H + H.conj().T)
            w, V = fw["eigs"][i]
            Heig = V.conj().T @ H @ V
            sq = np.sqrt(w)
            denom = sq[:, None] * sq[None, :] * (sq[:, None] + sq[None, :])
            with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
                Kmat = -1.0 / denom
            Kmat = np.where(denom > 1e-250, Kmat, 0.0)
            GS = V @ (Kmat * Heig) @ V.conj().T
            GS = 0.5 * (GS + GS.conj().T)
            # G_X^u = Y GA^u Y + GS
            GX = np.matmul(np.matmul(Yi[None, :, :], GAi), Yi[None, :, :]) + GS[None, :, :]
            # GL = 2 G_X L
            GL_all[i] = 2.0 * np.matmul(GX, fw["L"][i])
        # pack
        k = 0
        for i in range(m):
            for u in range(nv):
                GL = GL_all[i, u]
                blk = np.empty(self.n_block, dtype=np.float64)
                blk[: self.n_diag] = np.real(np.diag(GL))
                idx = np.tril_indices(r, -1)
                off = GL[idx]
                noff = len(off)
                blk[self.n_diag: self.n_diag + noff] = off.real
                blk[self.n_diag + noff:] = off.imag
                grad[k: k + self.n_block] = blk
                k += self.n_block
        grad[self.nL:] = g_theta
        return float(F), grad, fw

    def betas_from_p(self, p):
        fw = self.forward(p)
        return fw["beta"], np.diag(fw["lam"]).astype(np.complex128), fw


def fd_check_gradient(obj, p, n_dirs=6, eps=1e-6, seed=0):
    """Finite-difference check of analytic gradient along random real dirs."""
    rng = np.random.default_rng(seed)
    F0, g, _ = obj(p, True)
    out = []
    for k in range(n_dirs):
        d = rng.standard_normal(p.size)
        d = d / np.linalg.norm(d)
        Fp = obj(p + eps * d, False)[0]
        Fm = obj(p - eps * d, False)[0]
        fd = (Fp - Fm) / (2 * eps)
        an = float(np.dot(g, d))
        out.append({
            "dir": k, "analytic": an, "fd": fd,
            "abs_err": abs(an - fd),
            "rel_err": abs(an - fd) / max(abs(an), abs(fd), 1e-300),
        })
    return out
