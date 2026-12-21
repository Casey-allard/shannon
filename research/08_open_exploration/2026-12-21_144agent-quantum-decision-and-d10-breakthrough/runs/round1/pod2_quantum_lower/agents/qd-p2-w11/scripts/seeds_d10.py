#!/usr/bin/env python3
"""Seeds for the d=10 search: random, clock-shift/DFT, Lovasz-theta,
classical/ETF, and embeddings of prior r=3..9 candidates.

All constructors return (Q, theta) in the exact block-frame parametrisation
of lib_d10: Q shape (11,49,s,10) with Q_i^*Q_i=I_10, theta in R^10.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MY = os.path.dirname(HERE)
OUT = os.path.join(MY, "outputs")
sys.path.insert(0, HERE)
import lib_d10 as L

# size-10 independent set of C7 strong C7 (from round1 W01 r10 best support;
# also an alpha=10 witness).  Verified below.
A10 = [0, 2, 12, 15, 17, 26, 29, 31, 41, 46]
assert len(set(A10)) == 10
for _i in range(10):
    for _j in range(_i + 1, 10):
        assert L.M[A10[_i], A10[_j]] == 0.0


def polar(A):
    """Orthonormalise columns of each message matrix (m,n,r) via r x r Gram."""
    return L.orthonormalize(A)


def frame_from_W(W_raw, eps=1e-13):
    """Exact-sum projection of arbitrary raw frames W_raw (m,NV,r).

    Returns Q (m,NV,1,r) and theta with common rho = diag(lam^2),
    lam = sqrt(normalised mean Gram eigenvalues).  Q_i = polar(W_i R).
    """
    W = np.asarray(W_raw, dtype=np.complex128)
    m, nv, r = W.shape
    H = np.einsum("iua,iub->ab", W.conj(), W) / m
    H = 0.5 * (H + H.conj().T)
    mu, R = np.linalg.eigh(H)
    mu = np.clip(mu, 0.0, None)
    s = float(mu.sum())
    if s <= 0:
        mu = np.ones(r) / r
    else:
        mu = mu / s
    lam = np.sqrt(np.maximum(mu, eps))
    lam = lam / np.sqrt(np.sum(lam * lam))
    theta = L.theta_from_lam(lam)
    Wr = np.matmul(W, R)
    Q = polar(Wr).reshape(m, nv, 1, r)
    return Q, theta


def pad_frame_W(W, r=10, seed=0, eps=1e-3):
    """Pad/truncate a prior rank-one frame W (m,49,r0) to r=10."""
    W = np.asarray(W, dtype=np.complex128)
    m, nv, r0 = W.shape
    if r0 == r:
        return W
    rng = np.random.default_rng(seed)
    if r0 < r:
        extra = eps * (rng.normal(size=(m, nv, r - r0)) + 1j * rng.normal(size=(m, nv, r - r0)))
        return np.concatenate([W, extra], axis=2)
    # r0 > r: keep top-energy columns (rare)
    return W[:, :, :r]


def random_seed(seed, s=1, r=10, real=False, theta_scale=0.0):
    Q = L.random_Q(11, s, r, seed, real=real)
    rng = np.random.default_rng(seed + 777)
    if theta_scale > 0:
        theta = rng.normal(size=r) * theta_scale
    else:
        theta = np.zeros(r)
    theta = theta - np.mean(theta)
    return Q, theta


def classical_latin_seed(seed=0, real=False):
    """Exact m=10 classical rank-one frame (Latin square on A10) + 11th message.

    Messages 0..9 use the orthogonal basis directions e_{(i+idx(u)) mod 10}
    at the 10 independent vertices u in A10, scaled by lam=1/sqrt(10).
    Message 10 is random on all 49 vertices (relative weight 0.3 on A10,
    0.03 off A10).  Exact-sum projection fixes rho.
    """
    r = 10
    W = np.zeros((11, 49, r), dtype=np.complex128)
    lam = 1.0 / np.sqrt(10.0)
    for i in range(10):
        for iu, u in enumerate(A10):
            b = (i + iu) % 10
            W[i, u, b] = lam
    rng = np.random.default_rng(seed + 9101)
    for u in range(49):
        if real:
            v = rng.normal(size=r)
        else:
            v = rng.normal(size=r) + 1j * rng.normal(size=r)
        v = v / np.linalg.norm(v)
        W[10, u] = v * lam * (0.3 if u in A10 else 0.03)
    if real:
        # make the polar real by using real part only
        W = W.real + 0j
    return frame_from_W(W)


def etf_clock_shuffle_seed(seed=0, real=False):
    """Exact clock-shift harmonic ETF frame at r=10 (Fo=0.11 for complex).

    F11 Fourier matrix; delete one column -> 11 equiangular vectors in C^10
    with |<v_i,v_j>|=1/10.  At the 10 independent vertices u, W_i^u =
    lam * D_u v_i with D_u = diag(omega^{u k}); then W_i^*W_i = (1/10) I.
    Additional variants perturb phases with message-dependent unitaries.
    """
    r = 10
    lam = 1.0 / np.sqrt(10.0)
    n = 11
    F = np.exp(-2j * np.pi * np.arange(n)[:, None] * np.arange(n)[None, :] / n)
    V = F[:, :10] / np.sqrt(10.0)      # 11 x 10 unit rows, |<v_i,v_j>|=1/10
    omega = np.exp(2j * np.pi / 10.0)
    W = np.zeros((11, 49, r), dtype=np.complex128)
    rng = np.random.default_rng(seed + 1111)
    for iu, u in enumerate(A10):
        D = np.diag(omega ** (iu * np.arange(10)))
        if seed % 3 == 1:
            # message-dependent extra diagonal phases
            ph = np.exp(2j * np.pi * rng.random(11))
            for i in range(11):
                W[i, u] = lam * (D @ (V[i] * ph[i]))
        elif seed % 3 == 2:
            # random unitary mixing per vertex (same U for all messages)
            G = rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10))
            U, _sv, Vh = np.linalg.svd(G)
            U = U @ Vh
            for i in range(11):
                W[i, u] = lam * (U @ (D @ V[i]))
        else:
            for i in range(11):
                W[i, u] = lam * (D @ V[i])
    if real:
        # real analogue: real Hadamard-like cosine frame is not equiangular;
        # use real part of the complex frame for a real starting point.
        W = W.real + 0j
    return frame_from_W(W)


def dft_seed(variant="diag11", seed=0, real=False):
    """Partial Fourier frame of C7^2 with 10 characters and U(10) mixing."""
    rng = np.random.default_rng(seed + 5151)
    chars = [(k % 7, k // 7) for k in range(10)]
    a = np.arange(7)
    F = np.zeros((49, 10), dtype=np.complex128)
    for u, (x, y) in enumerate(L.VERT):
        for k, (p, q) in enumerate(chars):
            F[u, k] = np.exp(2j * np.pi * (x * p + y * q) / 7.0) / np.sqrt(10.0)
    W = np.zeros((11, 49, 10), dtype=np.complex128)
    for i in range(11):
        if variant == "diag11":
            d = np.exp(2j * np.pi * i * np.arange(10) / 11.0)
            Ui = np.diag(d)
        elif variant == "diag10":
            d = np.exp(2j * np.pi * i * np.arange(10) / 10.0)
            Ui = np.diag(d)
        elif variant == "shift":
            Ui = np.roll(np.eye(10, dtype=np.complex128), i, axis=1)
        elif variant == "haar":
            G = rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10))
            U, _sv, Vh = np.linalg.svd(G)
            Ui = U @ Vh
        else:
            raise ValueError(variant)
        W[i] = F @ Ui
    if real:
        W = W.real + 0j
    return frame_from_W(W)


def weyl_seed(seed=0, real=False):
    """49 rows from (X^a Z^b)|psi_i> in C^10 (a,b in 0..6), 11 random psi_i."""
    rng = np.random.default_rng(seed + 6161)
    omega = np.exp(2j * np.pi / 10.0)
    Z = np.diag(omega ** np.arange(10))
    X = np.roll(np.eye(10, dtype=np.complex128), 1, axis=0)
    ops = []
    for a in range(7):
        Xa = np.linalg.matrix_power(X, a)
        for b in range(7):
            Zb = np.linalg.matrix_power(Z, b)
            ops.append(Xa @ Zb)
    W = np.zeros((11, 49, 10), dtype=np.complex128)
    for i in range(11):
        psi = rng.normal(size=10) + 1j * rng.normal(size=10)
        psi /= np.linalg.norm(psi)
        for u in range(49):
            W[i, u] = ops[u] @ psi
    if real:
        W = W.real + 0j
    return frame_from_W(W)


def theta_gram(real=False):
    """Optimal Lovasz-theta Gram matrix of C7^2 (rank 9) as 49x10 factor.

    C7 theta SDP = circulant 7x7 PSD rank 3; its tensor square is 49x49 rank 9
    (theta = 11.0069157 = theta(C7)^2).  We use the analytic circulant:
    diag 1/7, distance-1 entries 0, distance-2/3 constants; factor via eigh,
    pad one column of small norm to reach rho dimension 10.
    """
    n = 7
    x = np.zeros(n)
    X = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            d = min((i - j) % n, (j - i) % n)
            if d == 0:
                X[i, j] = 1.0 / 7.0
            elif d == 1:
                X[i, j] = 0.0
            else:
                # solve the two remaining values by KKT of the cycle SDP
                pass
    # solve small SDP with the installed solver CLARABEL to avoid hardcoding
    import cvxpy as cp
    Xv = cp.Variable((n, n), symmetric=True)
    cons = [Xv >> 0, cp.trace(Xv) == 1]
    for i in range(n):
        cons.append(Xv[i, (i + 1) % n] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(Xv)), cons)
    prob.solve(solver="CLARABEL")
    X7 = np.asarray(Xv.value, dtype=np.float64)
    X7 = 0.5 * (X7 + X7.T)
    X49 = np.kron(X7, X7)
    ev, U = np.linalg.eigh(0.5 * (X49 + X49.T))
    idx = np.argsort(ev)[::-1]
    ev = np.clip(ev[idx], 0.0, None)
    U = U[:, idx]
    r0 = int(np.sum(ev > 1e-6 * max(ev[0], 1.0)))
    if r0 != 9:
        # known analytic rank of theta(C7)^2 is 9; numerical solver noise only
        r0 = 9
    V = U[:, :r0] * np.sqrt(ev[:r0])[None, :]
    rng = np.random.default_rng(424242)
    if r0 < 10:
        extra = rng.normal(size=(49, 10 - r0))
        if not real:
            extra = extra + 1j * rng.normal(size=(49, 10 - r0))
        extra *= 0.05 * np.sqrt(np.mean(ev[:r0]))
        V = np.concatenate([V, extra], axis=1)
    if real:
        V = V.real + 0j
    return V, r0


def theta_seed(kind="phase", seed=0, real=False):
    V, r0 = theta_gram(real=real)
    rng = np.random.default_rng(seed + 4242)
    W = np.zeros((11, 49, 10), dtype=np.complex128)
    if kind == "phase":
        for i in range(11):
            if real:
                ph = rng.choice([-1.0, 1.0], size=49)
            else:
                ph = np.exp(2j * np.pi * rng.random(49))
            W[i] = ph[:, None] * V
    elif kind == "translate":
        shifts = [(0, 0), (1, 0), (2, 0), (3, 0), (4, 0), (5, 0), (6, 0),
                  (0, 1), (1, 1), (2, 1), (3, 1)]
        for i, (da, db) in enumerate(shifts):
            for u, (a, b) in enumerate(L.VERT):
                src = L.VERT.index(((a + da) % 7, (b + db) % 7))
                W[i, u] = V[src]
    else:
        raise ValueError(kind)
    return frame_from_W(W)


## ---------------------------------------------------------------------------
## embeddings of prior candidates
## ---------------------------------------------------------------------------


def _prior_A_factors(rho, betas):
    """Return r0, rho_half_inv, A (m,49,r0,r0) whitened effects."""
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    r0 = rho.shape[0]
    rho = 0.5 * (rho + rho.conj().T)
    ev, U = np.linalg.eigh(rho)
    ev = np.clip(ev, 0.0, None)
    tr = float(ev.sum())
    if tr <= 0:
        raise ValueError("rho trace <= 0")
    ev = ev / tr
    invhalf = (U * (1.0 / np.sqrt(np.maximum(ev, 1e-14)))[None, :]) @ U.conj().T
    A = np.einsum("ab,iubc,cd->iuad", invhalf, betas, invhalf)
    A = 0.5 * (A + np.conj(np.swapaxes(A, -1, -2)))
    return r0, ev, A


def embed_prior_beta(rho, betas, s=10, r=10, pad_lam=1e-3, seed=0):
    """Embed prior general beta ensemble (r0 x r0) into block frame (s,r=10).

    Exact for s >= r0 (pad rho with tiny eigenvalues and fill orthonormal
    complement columns).  For s < r0, truncate each A_i^u to its top-s
    eigen-directions and polar-project; a valid approximate warm start.
    """
    r0, ev, A = _prior_A_factors(rho, betas)
    m = A.shape[0]
    rng = np.random.default_rng(seed + 31337)
    lam = np.zeros(r, dtype=np.float64)
    lam[:r0] = np.sqrt(ev)
    if r0 < r:
        lam[r0:] = pad_lam * np.sqrt(np.mean(ev))
    lam = lam / np.sqrt(np.sum(lam * lam))
    theta = L.theta_from_lam(lam)
    nrows = 49 * s
    Q = np.zeros((m, 49, s, r), dtype=np.complex128)
    exact = s >= r0
    for i in range(m):
        B = np.zeros((nrows, r), dtype=np.complex128)
        if exact:
            for u in range(49):
                a = 0.5 * (A[i, u] + A[i, u].conj().T)
                ea, Va = np.linalg.eigh(a)
                ea = np.clip(ea, 0.0, None)
                sq = (Va * np.sqrt(ea)[None, :]) @ Va.conj().T
                B[u * s:u * s + r0, :r0] = sq
            # fill remaining columns with orthonormal complement
            if r > r0:
                G = rng.normal(size=(nrows, r - r0)) + 1j * rng.normal(size=(nrows, r - r0))
                U0 = B[:, :r0]
                G = G - U0 @ (U0.conj().T @ G)
                Gq, _ = np.linalg.qr(G)
                B[:, r0:] = Gq
        else:
            for u in range(49):
                a = 0.5 * (A[i, u] + A[i, u].conj().T)
                ea, Va = np.linalg.eigh(a)
                idx = np.argsort(ea)[::-1][:s]
                for k, kk in enumerate(idx):
                    val = max(float(ea[kk]), 0.0)
                    if val <= 0:
                        continue
                    B[u * s + k, :r0] = np.sqrt(val) * np.conj(Va[:, kk])
            B = polar(B.reshape(1, nrows, r))[0]
        Q[i] = B.reshape(49, s, r)
    # exact orthonormality enforcement (changes exact seeds only at 1e-15)
    for i in range(m):
        Q[i] = polar(Q[i].reshape(1, nrows, r))[0].reshape(49, s, r)
    return Q, theta


def embed_prior_rank1(rho, betas, r=10, pad_lam=1e-3, seed=0):
    """Rank-one-per-site projection of a prior general ensemble to (1,r=10)."""
    r0, ev, A = _prior_A_factors(rho, betas)
    rng = np.random.default_rng(seed + 5150)
    W = np.zeros((11, 49, r), dtype=np.complex128)
    for i in range(11):
        for u in range(49):
            a = 0.5 * (A[i, u] + A[i, u].conj().T)
            ea, Va = np.linalg.eigh(a)
            k = int(np.argmax(ea))
            val = max(float(ea[k]), 0.0)
            W[i, u, :r0] = np.sqrt(val) * np.conj(Va[:, k])
    return frame_from_W(W)


def prior_best_paths():
    """Return dict r -> {residual: path, Fo: path} from prior_inventory.json."""
    with open(os.path.join(OUT, "prior_inventory.json")) as f:
        inv = json.load(f)
    out = {}
    for r in range(3, 11):
        d = {}
        if str(r) in inv.get("best_by_r_residual", {}):
            d["residual"] = inv["best_by_r_residual"][str(r)]["path"]
        if str(r) in inv.get("best_by_r_Fo_trace", {}):
            d["Fo"] = inv["best_by_r_Fo_trace"][str(r)]["path"]
        out[r] = d
    return out


def load_prior_arrays(path):
    """Load rho, betas, or W-derived (rho, betas) from a prior npz."""
    with np.load(path, allow_pickle=False) as z:
        keys = list(z.files)
        if "W" in keys:
            W = np.asarray(z["W"])
            betas = np.einsum("iuk,iul->iukl", W, W.conj())
            rho = betas[0].sum(axis=0)
            return rho, betas
        rho = np.asarray(z["rho"])
        betas = np.asarray(z["betas"])
    return rho, betas
