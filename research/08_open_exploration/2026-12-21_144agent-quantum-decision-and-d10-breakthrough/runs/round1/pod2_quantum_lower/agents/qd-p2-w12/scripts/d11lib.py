#!/usr/bin/env python3
"""d=11 local-dimension projective / block-frame search library for m=11 on C7^2.

Exact unrestricted entanglement-assisted zero-error ensemble (CLMW / Li-Zuiddam):
    beta_i^u >= 0,   sum_u beta_i^u = rho  (Tr rho = 1),
    beta_i^u beta_j^v = 0  for i != j and u ~ v (u=v or edge of C7 boxtimes C7).

Block-frame parametrisation (exact for general PSD beta at Schmidt rank r and
per-site factor rank s = K, complete when K = r):
    Q_i in C^{(49 K) x r},  Q_i^* Q_i = I_r,  lam in R^r_{>0}, ||lam||=1
    W_i = Q_i diag(lam)  (49K x r)
    beta_i^u = (W_i^u)^* W_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*  (r x r)
    rho = diag(lam^2) = sum_u beta_i^u  (same for every i).
Objective (trace / "Fo"):
    Fo = 2 sum_{i<j} || M_K o (W_i W_j^*) ||_F^2
       = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v)
The residual metric of common/c7sq.verify_ensemble is
    max(sum residual, max_{i<j,u~v} || beta_i^u beta_j^v ||_F).
We also optimise the direct squared-Frobenius residual
    F2 = sum_{i<j} sum_{u~v} || beta_i^u beta_j^v ||_F^2
       = sum_{i<j} sum_{u~v} Tr((beta_i^u)^2 (beta_j^v)^2),
whose gradient in beta space is
    G_i^u = 0.5 * (beta_i^u U_i^u + U_i^u beta_i^u),
    U_i^u = sum_{j!=i} sum_{v~u} (beta_j^v)^2.
Both objectives are differentiated analytically w.r.t. the Stiefel product Q
and softmax(theta) for lam.

Everything is CPU numpy only.  No floating-point object is claimed as an exact
witness; only residual_metric < 1e-12 would be a numerical survivor, and an
exact Q(zeta7) lift would be required separately.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
PRIOR_COMMON = Path(
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
    "runs/round2/pod4_lower_round2/common")
if str(PRIOR_COMMON) not in sys.path:
    sys.path.insert(0, str(PRIOR_COMMON))
import c7sq  # noqa: E402

M = c7sq.M.astype(np.float64)
NV = c7sq.NV
M11 = 11
R = 11

# 9 torus shifts (u -> u + shift), including (0,0); S_i^u = sum_v M_uv T_i^v
_SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
_SHIDX = np.zeros((len(_SHIFTS), NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(_SHIFTS):
    for _u, (_a, _b) in enumerate(c7sq.VERT):
        _SHIDX[_si, _u] = c7sq.VERT.index(((_a + _d1) % 7, (_b + _d2) % 7))
assert len(_SHIFTS) == 9 and int(M.sum()) == NV * 9


def neighbor_sum(T):
    """(..., NV, r, r) -> (..., NV, r, r), S^u = sum_v M_uv T^v."""
    out = np.zeros_like(T)
    for si in range(len(_SHIFTS)):
        out += np.take(T, _SHIDX[si], axis=-3)
    return out


def softmax(theta):
    th = np.asarray(theta, dtype=np.float64)
    th = th - np.max(th)
    e = np.exp(th)
    return e / e.sum()


def polar_columns(Q, clamp=1e-13):
    """Polar retraction onto the complex Stiefel manifold (columns orthonormal).

    Q shape (m, n, K, r).  Returns Q with Q_i^* Q_i = I_r (batched via Gram)."""
    Q = np.asarray(Q, dtype=np.complex128)
    m, r = Q.shape[0], Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    G = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Qf)
    G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
    w, V = np.linalg.eigh(G)
    if float(np.min(w)) <= clamp:
        U, sv, Vh = np.linalg.svd(Qf, full_matrices=False)
        return (U @ Vh).reshape(Q.shape)
    Ginv = np.matmul(V * (w ** -0.5)[..., None, :],
                     np.conj(np.swapaxes(V, -1, -2)))
    return np.matmul(Qf, Ginv).reshape(Q.shape)


def stiefel_project(Q, G):
    """Horizontal tangent projection at Q of the gradient G (same shape)."""
    m, r = Q.shape[0], Q.shape[-1]
    Qf = Q.reshape(m, -1, r)
    Gf = G.reshape(m, -1, r)
    A = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    A = 0.5 * (A + np.conj(np.swapaxes(A, -1, -2)))
    return (Gf - np.matmul(Qf, A)).reshape(Q.shape)


# ---------------------------------------------------------------------------
# core objective / gradient
# ---------------------------------------------------------------------------

def core_terms(Q, theta_or_lam, objective="F2", is_theta=True):
    """Return (value, grad_Q_raw, grad_lam, diagnostics).

    Q: (m, NV, K, r) complex, columns orthonormal per message.
    lam: softmax(theta) if is_theta else given directly (positive, unit norm).
    objective: 'Fo' (trace), 'F2' (squared Frobenius residual) or 'Fo+F2'.
    """
    Q = np.asarray(Q, dtype=np.complex128)
    m, nv, K, r = Q.shape
    if is_theta:
        rho_eig = softmax(theta_or_lam)
        lam = np.sqrt(rho_eig)
    else:
        lam = np.asarray(theta_or_lam, dtype=np.float64)
        rho_eig = lam ** 2
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))           # (m,NV,r,K)
    T = np.matmul(Xh, X)                            # (m,NV,r,r) = beta
    T = 0.5 * (T + np.conj(np.swapaxes(T, -1, -2)))
    S = neighbor_sum(T)
    A = S.sum(axis=0)
    diag = {}
    if objective in ("Fo", "Fo+F2"):
        Bfo = A[None, :, :, :] - S
        Fo = float(np.sum(T * np.swapaxes(Bfo, -1, -2)).real)
        diag["Fo"] = Fo
    if objective in ("F2", "Fo+F2"):
        T2 = np.matmul(T, T)
        S2 = neighbor_sum(T2)
        Stot = S2.sum(axis=0)
        U = Stot[None, :, :, :] - S2
        F2 = 0.5 * float(np.sum(T2 * np.swapaxes(U, -1, -2)).real)
        Gf2 = 0.5 * (np.matmul(T, U) + np.matmul(U, T))
        Gf2 = 0.5 * (Gf2 + np.conj(np.swapaxes(Gf2, -1, -2)))
        diag["F2"] = F2
    if objective == "Fo":
        F = Fo
        G = Bfo
    elif objective == "F2":
        F = F2
        G = Gf2
    elif objective == "Fo+F2":
        F = Fo + F2
        G = Bfo + Gf2
    else:
        raise ValueError(objective)
    # dF/dX = 2 X G  (convention dF = 2 Re Tr((XG)^H dX) = Re sum conj(GX)*dX)
    GX = 2.0 * np.matmul(X, G)
    GQraw = GX * lam[None, None, None, :]
    Qf = Q.reshape(m, -1, r)
    Gf = GQraw.reshape(m, -1, r)
    Gram = np.matmul(np.conj(np.swapaxes(Qf, -1, -2)), Gf)
    Asym = 0.5 * (Gram + np.conj(np.swapaxes(Gram, -1, -2)))
    GQ = (Gf - np.matmul(Qf, Asym)).reshape(Q.shape)
    gl = 2.0 * np.sum((np.conj(Q) * GX).real, axis=(0, 1, 2))
    if is_theta:
        # lam = sqrt(softmax(theta)); chain rule
        u = gl / (2.0 * lam)
        gth = rho_eig * (u - float(np.dot(rho_eig, u)))
    else:
        gth = gl
    diag["lam"] = lam
    diag["rho_eig"] = rho_eig
    diag["T"] = T
    diag["gl"] = gl
    return float(F), GQ, gth, diag


def objective_only(Q, theta_or_lam, objective="F2", is_theta=True):
    return core_terms(Q, theta_or_lam, objective=objective,
                      is_theta=is_theta)[0]


def betas_from_Q(Q, lam):
    X = Q * lam[None, None, None, :]
    Xh = np.conj(np.swapaxes(X, -1, -2))
    T = np.matmul(Xh, X)
    T = 0.5 * (T + np.conj(np.swapaxes(T, -1, -2)))
    rho = np.diag((lam ** 2).astype(np.complex128))
    return rho, T


def fast_residual_from_T(T):
    """Return (cross_fro_max, F2sum, sum_residual) using T=betas and exact rho."""
    m, nv, r, _ = T.shape
    T2 = np.matmul(T, T)
    # flatten Hermitian matrices to real vectors: Tr(A B) for Hermitian A,B
    # = Re vec(A)^* . vec(B); use complex flattened matrices directly.
    F = T2.reshape(m, nv, r * r)
    maxsq = 0.0
    sumsq = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            # Tr(T2_i^u T2_j^v) = vec(T2_i^u)^T vec(T2_j^v^T)
            # since T2 Hermitian: Tr(A B) = sum_{ab} A_ab B_ba
            g = np.matmul(F[i], F[j].reshape(nv, r * r).conj().T)  # (nv,nv)
            g = g.real
            gm = g[M > 0]
            if gm.size:
                mx = float(gm.max())
                if mx > maxsq:
                    maxsq = mx
                sumsq += float(gm.sum())
    rho = T[0].sum(axis=0)
    sumres = 0.0
    for i in range(m):
        sumres = max(sumres, float(np.max(np.abs(T[i].sum(axis=0) - rho))))
    return float(np.sqrt(max(0.0, maxsq))), float(sumsq), float(sumres)


def true_frob2_from_T(T, weights=None):
    """Vectorised F2 = sum_{i<j,u~v} ||T_i^u T_j^v||_F^2 and per-pair max."""
    m, nv, r, _ = T.shape
    T2 = np.matmul(T, T)
    F = T2.reshape(m, nv, r * r)
    mask = M > 0
    sumsq = 0.0
    maxsq = 0.0
    nv_idx = np.nonzero(mask)
    for i in range(m):
        for j in range(i + 1, m):
            g = np.real(np.matmul(F[i], F[j].conj().T))   # (nv,nv) with g[u,v]=Tr(B2_i^u B2_j^v)
            vals = g[nv_idx]
            sumsq += float(vals.sum())
            mx = float(vals.max())
            if mx > maxsq:
                maxsq = mx
    return sumsq, float(np.sqrt(max(0.0, maxsq)))


# ---------------------------------------------------------------------------
# optimisers
# ---------------------------------------------------------------------------

def adam_optimize(Q0, theta0, objective="F2", steps=1000, lr=0.02,
                  lr_final_ratio=0.05, beta1=0.9, beta2=0.999, eps=1e-12,
                  track_every=0, keep_best=True, real=False):
    """Adam on (Stiefel)^m x R^r with polar retraction and softmax weights."""
    Q = np.array(Q0, dtype=np.complex128 if not real else np.float64, copy=True)
    if real:
        Q = Q.real.astype(np.float64)
    theta = np.array(theta0, dtype=np.float64, copy=True)
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    mt = np.zeros_like(theta)
    vt = np.zeros_like(theta)
    best = {"val": float("inf"), "Q": Q.copy(), "theta": theta.copy()}
    hist = []
    for t in range(1, steps + 1):
        frac = (t - 1) / max(steps - 1, 1)
        cur_lr = lr * (lr_final_ratio ** frac)
        if real:
            F, GQ, gth, diag = core_terms(Q.astype(np.complex128), theta,
                                           objective=objective, is_theta=True)
            GQ = GQ.real
        else:
            F, GQ, gth, diag = core_terms(Q, theta, objective=objective,
                                           is_theta=True)
        if not np.isfinite(F):
            break
        if F < best["val"]:
            best = {"val": float(F), "Q": Q.copy(), "theta": theta.copy()}
        if track_every and (t == 1 or t % track_every == 0 or t == steps):
            hist.append((t, float(F)))
        mQ = beta1 * mQ + (1 - beta1) * GQ
        vQ = beta2 * vQ + (1 - beta2) * (np.abs(GQ) ** 2)
        mhat = mQ / (1 - beta1 ** t)
        vhat = vQ / (1 - beta2 ** t)
        upd = Q - cur_lr * mhat / (np.sqrt(vhat) + eps)
        if real:
            upd = upd.real
            Q = polar_columns(upd.astype(np.complex128)).real
        else:
            Q = polar_columns(upd)
        mt = beta1 * mt + (1 - beta1) * gth
        vt = beta2 * vt + (1 - beta2) * (gth ** 2)
        theta = theta - cur_lr * (mt / (1 - beta1 ** t)) / (
            np.sqrt(vt / (1 - beta2 ** t)) + eps)
    return {"best_val": best["val"], "Q": best["Q"], "theta": best["theta"],
            "lam": softmax(best["theta"]), "history": hist,
            "final_val": float(F)}


def rgrad_descent(Q0, theta0, objective="F2", steps=2000, lr=0.05,
                  armijo=1e-4, backtrack=12, real=False, verbose=False):
    """Riemannian gradient descent with Armijo backtracking (polar retraction).

    Uses BB/adaptive step capped at lr; useful for late-stage monotone polish.
    """
    Q = np.array(Q0, dtype=np.complex128 if not real else np.float64, copy=True)
    if real:
        Q = Q.real.astype(np.float64)
    theta = np.array(theta0, dtype=np.float64, copy=True)
    F, GQ, gth, _ = core_terms(Q.astype(np.complex128), theta,
                                objective=objective, is_theta=True)
    if real:
        GQ = GQ.real
    best = {"val": float(F), "Q": Q.copy(), "theta": theta.copy()}
    alpha = float(lr)
    for t in range(steps):
        gnorm2 = float(np.sum(np.abs(GQ) ** 2) + np.sum(gth ** 2))
        if gnorm2 <= 1e-30:
            break
        accepted = False
        a = alpha
        for _ in range(backtrack):
            Qn = Q - a * GQ
            Qn = polar_columns(Qn.astype(np.complex128))
            if real:
                Qn = Qn.real
            thn = theta - a * gth
            Fn = objective_only(Qn.astype(np.complex128), thn,
                                objective=objective, is_theta=True)
            if np.isfinite(Fn) and Fn <= F - armijo * a * gnorm2:
                accepted = True
                break
            a *= 0.5
        if not accepted:
            alpha = max(a, 1e-18)
            break
        Fn, GQn, gthn, _ = core_terms(Qn.astype(np.complex128), thn,
                                       objective=objective, is_theta=True)
        if real:
            GQn = GQn.real
        # BB step estimate on full manifold variables (approximate)
        s_len = float(np.sum(np.abs(Qn - Q) ** 2) + np.sum((thn - theta) ** 2))
        y_len = float(np.sum(np.abs(GQn - GQ) ** 2) + np.sum((gthn - gth) ** 2))
        Q, theta, F, GQ, gth = Qn, thn, Fn, GQn, gthn
        if F < best["val"]:
            best = {"val": float(F), "Q": Q.copy(), "theta": theta.copy()}
        if y_len > 1e-300:
            alpha = min(max(s_len / y_len, 1e-12), 10.0)
        else:
            alpha = min(alpha * 1.2, 10.0)
        if verbose and (t % 100 == 0):
            print("    grad it=%d F=%.6e alpha=%.3g" % (t, F, alpha), flush=True)
    return {"best_val": best["val"], "Q": best["Q"], "theta": best["theta"],
            "lam": softmax(best["theta"]), "final_val": float(F)}


# ---------------------------------------------------------------------------
# conversions / seeds
# ---------------------------------------------------------------------------

def classical_m10_Q(r=11, K=1, indep=None, indep2=None):
    """Exact feasible m=10 block-frame seed (10 messages, r columns).

    K=1: columns a=0..9 placed at two disjoint maximum independent sets
    (I0/I1); columns a>=10 zero (caller adds an 11th random message/columns).
    Returns Q shape (10, NV, K, r)."""
    if indep is None:
        indep = np.array([0, 2, 12, 15, 17, 26, 29, 31, 41, 46], dtype=int)
    if indep2 is None:
        indep2 = np.array([1, 3, 13, 16, 18, 21, 30, 32, 35, 47], dtype=int)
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


def random_Q(m, K, r, seed, real=False, scale=1.0):
    rng = np.random.default_rng(int(seed))
    if real:
        Z = rng.normal(size=(m, NV, K, r))
    else:
        Z = rng.normal(size=(m, NV, K, r)) + 1j * rng.normal(size=(m, NV, K, r))
    return polar_columns(Z * scale)


def theta_from_lam(lam, eps=1e-14):
    lam = np.maximum(np.asarray(lam, dtype=np.float64), eps)
    rho_eig = lam ** 2
    rho_eig = rho_eig / rho_eig.sum()
    return np.log(rho_eig)


def frame_project_Q(W):
    """Arbitrary W (m, NV, K, r) -> frame-exact (Q, theta) with
    Q^*Q=I, W ~ Q diag(lam); uses polar per message and averaged rho."""
    W = np.asarray(W, dtype=np.complex128)
    m, NV_, K, r = W.shape
    Qs = np.zeros_like(W)
    # first polar-project each W_i and get sqrt of W_i^* W_i
    Hlist = []
    for i in range(m):
        Wf = W[i].reshape(NV_ * K, r)
        U, sv, Vh = np.linalg.svd(Wf, full_matrices=False)
        Qs[i] = (U @ Vh).reshape(NV_, K, r)
        Hlist.append((Vh.conj().T * sv[None, :]) @ Vh)
    Hbar = sum(Hlist) / m
    Hbar = 0.5 * (Hbar + Hbar.conj().T)
    w, R = np.linalg.eigh(Hbar)
    w = np.clip(w, 0.0, None)
    ss = float(np.sum(w ** 2))
    lam = w / np.sqrt(ss) if ss > 0 else np.ones(r) / np.sqrt(r)
    Qs = np.matmul(Qs, R)
    return Qs, theta_from_lam(lam)


def embed_factor_betas(rho, betas, s, r=11):
    """Convert explicit (rho,betas) r x r to block-frame (Q, theta) with
    factor rank K=s by truncated spectral factor.  Returns Q, theta, error."""
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m = betas.shape[0]
    assert rho.shape == (r, r) and betas.shape == (m, NV, r, r)
    # diagonalise rho
    w, U = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    w = np.clip(w, 0.0, None)
    # WLOG beta' = U^* beta U, rho'=diag(w).  Note beta' still sums to diag(w).
    betas_d = np.einsum("ba,iubc,cd->iuad", U.conj(), betas, U)
    # L = diag(sqrt(w)) (rho = L L^*), A = L^{-1} beta L^{-1*}, Y = L Z
    sw = np.sqrt(w)
    W = np.zeros((m, NV, s, r), dtype=np.complex128)
    Y = np.zeros((m, NV, r, s), dtype=np.complex128)
    err = 0.0
    for i in range(m):
        for u in range(NV):
            b = 0.5 * (betas_d[i, u] + betas_d[i, u].conj().T)
            # Y Y^* = beta: eigendecomp
            ev, V = np.linalg.eigh(b)
            idx = np.argsort(ev)[::-1]
            ev = ev[idx]
            V = V[:, idx]
            # keep top s
            keep = ev[:s].copy()
            keep = np.clip(keep, 0.0, None)
            # A = L^{-1} Y (only need Y directly as L Z)
            # Y_cols = L @ V_sel @ diag(sqrt(keep))
            # handle zero w_i
            inv_sw = np.where(sw > 1e-12, 1.0 / sw, 0.0)
            Z = (inv_sw[:, None] * V[:, :s]) * np.sqrt(keep)[None, :]
            Yc = sw[:, None] * Z
            Y[i, u] = Yc
            # W = Y^H  (s x r), rows (k,:) = conj(Y[:,k])
            W[i, u] = Yc.conj().T
            err = max(err, float(np.linalg.norm(b - Yc @ Yc.conj().T)))
    # frame_project W to enforce exact Q^*Q=I and shared lam
    Q, theta = frame_project_Q(W)
    return Q, theta, err


def embed_prior_betas_to_K(rho, betas, s, r=11):
    """Exact truncated spectral factorisation at chosen K=s (for warm starts)."""
    return embed_factor_betas(rho, betas, s, r=r)


if __name__ == "__main__":
    # tiny self-test
    Q = random_Q(11, 2, 11, 0)
    th = np.zeros(11)
    F, GQ, gth, d = core_terms(Q, th, objective="F2")
    print("smoke F2", F, "Fo", d.get("Fo"))
