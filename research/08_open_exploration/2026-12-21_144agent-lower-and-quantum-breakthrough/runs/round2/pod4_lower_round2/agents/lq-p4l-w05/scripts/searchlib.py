#!/usr/bin/env python3
"""searchlib.py -- core definitions and analytic-gradient objectives for the
W05 low-rank POVM search on C7 strong-square C7.

All conventions match lower/common/c7sq.py:
  V = 49 vertices of C7 x C7 (king graph on Z7^2), M[u,v]=1 iff u==v or u~v
  (closed neighborhood, 9 per vertex, 441 ordered pairs, 196 edges).

Three parameterisations are implemented here:

(A) rank-one-per-site, frame-exact (FRAME):
      W_i = Q_i diag(lam),  Q_i^* Q_i = I_r,  rho = diag(lam^2)
      Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2 .
    This is the old 2026-12-20 alpha-star campaign parametrisation, but with
    many more restarts / optimisers.

(C) general/direct POVM, exact-sum (POVM):
      A_i^u >= 0 (r x r complex Hermitian),  sum_u A_i^u = I_r,  rho=diag(lam)
      O  = 2 sum_{i<j} sum_{u,v} M_uv || A_i^u rho A_j^v ||_F^2 .
    Exact sum is built in through X_i^u = L_i^u L_i^{u*}, S_i=sum_u X_i^u,
    A_i^u = S_i^{-1/2} X_i^u S_i^{-1/2}, with L_i^u lower triangular.
    This covers ALL general PSD beta_i^u = rho^{1/2} A_i^u rho^{1/2}
    (which are recovered as beta_i^u = rho^{1/2} A_i^u rho^{1/2}).

(B) general beta, raw PSD factors with sum penalty (RAW):
      B_i^u = Y_i^u Y_i^{u*}, beta_i^u = m B_i^u / T, T=sum_{i,u}Tr(B_i^u).
      P  = sum_i || rho_i - rho ||_F^2, rho_i=sum_u beta_i^u, rho=mean_i rho_i.
      F  = O_beta + w P ; O_beta = 2 sum_{i<j} sum_{u,v} M_uv ||beta_i^u beta_j^v||_F^2.
    This is a different (penalised, redundant gauge) parametrisation of the
    same general-beta feasible set. It is used for landscape comparison and
    as an independent implementation/check.

The theory note (README.md) explains why rank-one-per-site is NOT WLOG for
the general alpha* ensemble at fixed r: splitting a rank-k beta into rank-one
summands keeps k>1 summands at the same site, which cannot be represented by
one vector per (message, site). An explicit small-dimensional separation is
in outputs/small_example.json.
"""
from __future__ import annotations

import math
import numpy as np

N = 7
NV = 49
VERT = [(i, j) for i in range(N) for j in range(N)]


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
MD = M.astype(np.complex128)
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
assert int(M.sum()) == 441 and len(EDGES) == 196


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------

def _eig_inv_sqrt(S):
    w, V = np.linalg.eigh(0.5 * (S + S.conj().T))
    w = np.maximum(w, 1e-15)
    return w, V, (V * (w ** -0.5)[None, :]) @ V.conj().T


def _chol_param_count(r, real):
    if real:
        return r * (r + 1) // 2
    return r * r


def _fill_L(vec, r, real):
    """Fill lower triangular L from a real parameter slice.

    Complex mode: diagonal entries real, strict lower entries complex.
    Real mode: all entries real.
    """
    L = np.zeros((r, r), dtype=np.complex128 if not real else np.float64)
    k = 0
    for a in range(r):
        for b in range(a + 1):
            if a == b:
                L[a, a] = vec[k]
                k += 1
            elif real:
                L[a, b] = vec[k]
                k += 1
            else:
                L[a, b] = vec[k] + 1j * vec[k + 1]
                k += 2
    return L


def _extract_L_grad(G_L, r, real):
    """Real gradient of F w.r.t. the packed lower-triangular parameters."""
    out = []
    for a in range(r):
        for b in range(a + 1):
            if a == b:
                out.append(2.0 * float(np.real(G_L[a, a])))
            elif real:
                out.append(2.0 * float(np.real(G_L[a, b])))
            else:
                out.append(2.0 * float(np.real(G_L[a, b])))
                out.append(2.0 * float(np.imag(G_L[a, b])))
    return np.asarray(out, dtype=np.float64)


def cholesky_lower(A):
    """Lower Cholesky with positive real diagonal (A Hermitian PSD)."""
    A = np.asarray(A, dtype=np.complex128)
    try:
        L = np.linalg.cholesky(A)
    except np.linalg.LinAlgError:
        # sparse/semidefinite rank-one blocks: build by hand from leading cols
        w, V = np.linalg.eigh(0.5 * (A + A.conj().T))
        w = np.maximum(w, 0.0)
        B = (V * np.sqrt(w)[None, :])
        L = B.copy()
        # L L^* = A ; B is not lower triangular. Re-Cholesky with jitter.
        L = np.linalg.cholesky(0.5 * (A + A.conj().T) + 1e-14 * np.eye(A.shape[0]))
    return L


# ----------------------------------------------------------------------------
# (A) rank-one-per-site frame-exact
# ----------------------------------------------------------------------------

def orthonormalize(Q):
    """Polar projection onto {Q: Q^* Q = I_r} (columns orthonormal)."""
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_project(Q, G):
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def frame_objective(W, need_grad=True):
    """Fo(W)=2 sum_{i<j} ||M o (W_i W_j^*)||_F^2 and Euclidean gradient."""
    m = len(W)
    Fo = 0.0
    G = [np.zeros_like(w) for w in W] if need_grad else None
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            if need_grad:
                G[i] += 2.0 * (K @ W[j])
                G[j] += 2.0 * (K.conj().T @ W[i])
    return Fo, G


def frame_obj_grad(Q, lam, need_grad=True):
    m = len(Q)
    r = len(lam)
    W = [Q[i] * lam[None, :] for i in range(m)]
    if not need_grad:
        Fo, _ = frame_objective(W, need_grad=False)
        return Fo, None, None
    Fo, Gw = frame_objective(W, need_grad=True)
    GQ = []
    gl = np.zeros(r)
    for i in range(m):
        GQi = stiefel_project(Q[i], Gw[i] * lam[None, :])
        GQ.append(GQi)
        gl += np.real(np.diag(Q[i].conj().T @ Gw[i]))
    return Fo, GQ, 2.0 * gl


def frame_to_beta(Q, lam):
    """Return rho, betas for a frame-exact rank-one-per-site state."""
    m = len(Q)
    r = len(lam)
    W = np.asarray([Q[i] * lam[None, :] for i in range(m)])
    betas = W[:, :, :, None] * W[:, :, None, :].conj()
    rho = betas[0].sum(axis=0)
    return rho, betas


def frame_to_povm(Q, lam):
    """A_i^u = v_i^u v_i^{u*} with v rows of Q_i; rho=diag(lam^2)."""
    m = len(Q)
    r = len(lam)
    A = np.asarray(Q)[:, :, :, None] * np.asarray(Q)[:, :, None, :].conj()
    return np.diag(lam ** 2), A


# ----------------------------------------------------------------------------
# (C) general POVM exact-sum parametrisation
# ----------------------------------------------------------------------------

def _povm_slots(r, real):
    out = []
    k = 0
    for a in range(r):
        for b in range(a + 1):
            if a == b:
                out.append(("d", a, b, k)); k += 1
            elif real:
                out.append(("r", a, b, k)); k += 1
            else:
                out.append(("c", a, b, k)); k += 2
    return out, k


def _extract_L_grad_batch(GL, r, real):
    """Vectorised lower-triangular real-gradient extraction for a batch of
    r x r matrices GL (NV,r,r). Returns length NV*per vector in the same
    order as POVMParams.pack."""
    slots, per = _povm_slots(r, real)
    nv = GL.shape[0]
    out = np.zeros((nv, per), dtype=np.float64)
    for typ, a, b, q in slots:
        if typ == "d":
            out[:, q] = 2.0 * np.real(GL[:, a, a])
        elif typ == "r":
            out[:, q] = 2.0 * np.real(GL[:, a, b])
        else:
            out[:, q] = 2.0 * np.real(GL[:, a, b])
            out[:, q + 1] = 2.0 * np.imag(GL[:, a, b])
    return out.reshape(-1)


class POVMParams:
    """Packing/unpacking of the exact-sum general POVM parameters."""

    def __init__(self, m, r, real=False):
        self.m = m
        self.r = r
        self.real = bool(real)
        self.per = _chol_param_count(r, real)
        self.nL = m * NV * self.per
        self.nlam = r - 1  # softmax with last logit fixed at 0
        self.n = self.nL + self.nlam

    # ---- packing (vectorised over messages and sites) ----
    def pack(self, L, lam):
        L = np.asarray(L)
        m, nv, r = self.m, NV, self.r
        slots, per = _povm_slots(r, self.real)
        chunks = np.zeros((m, nv, per), dtype=np.float64)
        for typ, a, b, q in slots:
            if typ == "d":
                chunks[:, :, q] = np.real(L[:, :, a, a])
            elif typ == "r":
                chunks[:, :, q] = np.real(L[:, :, a, b])
            else:
                chunks[:, :, q] = np.real(L[:, :, a, b])
                chunks[:, :, q + 1] = np.imag(L[:, :, a, b])
        out = np.zeros(self.n, dtype=np.float64)
        out[:self.nL] = chunks.reshape(-1)
        lam = np.asarray(lam, dtype=np.float64)
        if r > 1:
            out[self.nL:] = np.log(np.maximum(lam[:-1], 1e-300)) - math.log(max(lam[-1], 1e-300))
        return out

    def unpack(self, p):
        m, nv, r = self.m, NV, self.r
        slots, per = _povm_slots(r, self.real)
        chunks = p[:self.nL].reshape(m, nv, per)
        dtype = np.float64 if self.real else np.complex128
        L = np.zeros((m, nv, r, r), dtype=dtype)
        for typ, a, b, q in slots:
            if typ == "d":
                L[:, :, a, a] = chunks[:, :, q]
            elif typ == "r":
                L[:, :, a, b] = chunks[:, :, q]
            else:
                L[:, :, a, b] = chunks[:, :, q] + 1j * chunks[:, :, q + 1]
        if r == 1:
            lam = np.ones(1)
        else:
            t = np.concatenate([p[self.nL:], [0.0]])
            t = t - t.max()
            e = np.exp(t)
            lam = e / e.sum()
        return L, lam

    # some standard initialisations
    def random_L(self, rng, scale=1.0):
        m, nv, r = self.m, NV, self.r
        L = np.zeros((m, nv, r, r), dtype=np.complex128)
        if self.real:
            L = np.zeros((m, nv, r, r), dtype=np.float64)
            for a in range(r):
                L[:, :, a, a] = np.abs(rng.normal(size=(m, nv))) * scale + 0.1 * scale
                for b in range(a):
                    L[:, :, a, b] = rng.normal(size=(m, nv)) * scale
        else:
            for a in range(r):
                L[:, :, a, a] = np.abs(rng.normal(size=(m, nv))) * scale + 0.1 * scale
                for b in range(a):
                    L[:, :, a, b] = (rng.normal(size=(m, nv)) + 1j * rng.normal(size=(m, nv))) * scale / math.sqrt(2.0)
        return L

    def from_A(self, A, lam):
        """Pack a POVM A_i^u (sum_u A=I) into L=chol(A) and lam."""
        A = np.asarray(A, dtype=np.complex128)
        m, nv, r = self.m, NV, self.r
        L = np.zeros((m, nv, r, r), dtype=np.complex128 if not self.real else np.float64)
        for i in range(m):
            for u in range(nv):
                Lu = cholesky_lower(A[i, u])
                if self.real:
                    if np.max(np.abs(Lu.imag)) > 1e-9:
                        raise ValueError("non-real A in real mode")
                    L[i, u] = np.real(Lu)
                else:
                    L[i, u] = Lu
        return self.pack(L, lam)


def _povm_grad_prep():
    pass


def povm_objective(A, lam, need_grad=True, real=False):
    """O = 2 sum_{i<j} sum_{u,v} M_uv || A_i^u rho A_j^v ||_F^2.

    A: (m,NV,r,r) Hermitian PSD, sum_u A_i^u = I_r.
    lam: (r,) positive diagonal entries of rho.
    Returns (O, G_A, g_lam) where g_lam[a] = dO/dlam_a (lam treated as free
    positive diagonal entries, with rho=diag(lam)).
    """
    A = np.asarray(A)
    m = A.shape[0]
    r = A.shape[2]
    lam = np.asarray(lam, dtype=np.float64)
    rho = lam
    dtype = A.dtype
    G_A = np.zeros_like(A) if need_grad else None
    O = 0.0
    # squares and T=rho A^2 rho
    if need_grad:
        A2 = np.einsum('iuab,iubc->iuac', A, A)
        T = A2 * (lam[None, None, :, None] * lam[None, None, None, :])
        # Q_i^u = diag(lam) A_i^u^2 = rho A_i^u^2 (row scaling)
        Q = A2 * lam[None, None, :, None]
    g_lam = np.zeros(r)
    for i in range(m):
        Ai = A[i]
        AiR = Ai * lam[None, None, :]
        for j in range(i + 1, m):
            C = np.einsum('uab,vbc->uvac', AiR, A[j], optimize=True)
            Mc = C * M[:, :, None, None]
            O += 2.0 * float(np.sum(np.abs(Mc) ** 2))
            if need_grad:
                Tj = T[j]
                Ti = T[i]
                Wj = np.einsum('uv,vab->uab', M, Tj, optimize=True)
                Wi = np.einsum('uv,vab->uab', M, Ti, optimize=True)
                # G_A[i,u] += Wj[u] A_i[u] + A_i[u] Wj[u]
                G_A[i] += np.einsum('uab,ubc->uac', Wj, Ai) + np.einsum('uab,ubc->uac', Ai, Wj)
                G_A[j] += np.einsum('uab,ubc->uac', Wi, A[j]) + np.einsum('uab,ubc->uac', A[j], Wi)
                # rho gradient: dO/d rho = sum_{i<j,u,v} 2 M_uv (B^2 rho A^2 + A^2 rho B^2)
                # diagonal entries: H_aa = 2 Re (B^2_j rho A_i^2)_{aa}
                C1 = np.einsum('vab,ubc->uvac', A2[j], Q[i], optimize=True)
                diagsum = np.real(np.einsum('uv,uvcc->c', M, C1, optimize=True))
                g_lam += 4.0 * diagsum
    return O, G_A, g_lam


def povm_forward(p, params):
    """Map packed base parameters p -> (L, lam, X, S_list, Y_list, A)."""
    m, r, real = params.m, params.r, params.real
    L, lam = params.unpack(p)
    X = np.einsum('iuab,iucb->iuac', L, L.conj(), optimize=True) if not real else \
        np.einsum('iuab,iucb->iuac', L, L, optimize=True)
    # make sure Hermitian exact in complex
    if not real:
        X = 0.5 * (X + np.swapaxes(X.conj(), -1, -2))
    S = X.sum(axis=1)  # (m,r,r)
    Ys = []
    eigs = []
    for i in range(m):
        w, V, Y = _eig_inv_sqrt(S[i])
        Ys.append(Y)
        eigs.append((w, V))
    A = np.empty_like(X)
    for i in range(m):
        Y = Ys[i]
        A[i] = np.einsum('ab,ubc,cd->uad', Y, X[i], Y, optimize=True)
    A = 0.5 * (A + np.swapaxes(A.conj(), -1, -2)) if not real else 0.5 * (A + np.swapaxes(A, -1, -2))
    return L, lam, X, S, Ys, eigs, A


def povm_obj_grad(p, params, need_grad=True):
    """Objective and real gradient w.r.t. packed vector p for the exact-sum
    general POVM parametrisation."""
    m, r, real = params.m, params.r, params.real
    L, lam = params.unpack(p)
    dtype = np.float64 if real else np.complex128
    L = L.astype(dtype, copy=False)
    X = np.einsum('iuab,iucb->iuac', L, L.conj() if not real else L, optimize=True)
    if not real:
        X = 0.5 * (X + np.swapaxes(X.conj(), -1, -2))
    S = X.sum(axis=1)
    Ys = []
    eigs = []
    for i in range(m):
        w, V, Y = _eig_inv_sqrt(S[i])
        Ys.append(Y)
        eigs.append((w, V))
    A = np.empty_like(X)
    for i in range(m):
        Y = Ys[i]
        A[i] = np.einsum('ab,ubc,cd->uad', Y, X[i], Y, optimize=True)
    if not real:
        A = 0.5 * (A + np.swapaxes(A.conj(), -1, -2))
    else:
        A = 0.5 * (A + np.swapaxes(A, -1, -2))
    O, G_A, g_lam = povm_objective(A, lam, need_grad=need_grad, real=real)
    if not need_grad:
        return O, None
    grad = np.zeros(params.n)
    k = 0
    for i in range(m):
        Y = Ys[i]
        X_i = X[i]
        # H_total = sum_u X_i^u Y G_A[i,u] + G_A[i,u] Y X_i^u
        H = np.zeros((r, r), dtype=dtype)
        for u in range(NV):
            YG = Y @ G_A[i, u]
            H += X_i[u] @ YG + (G_A[i, u] @ Y) @ X_i[u]
        w, V = eigs[i]
        Heig = V.conj().T @ H @ V
        sq = np.sqrt(w)
        K = -1.0 / (sq[:, None] * sq[None, :] * (sq[:, None] + sq[None, :]))
        GS = V @ (K * Heig) @ V.conj().T
        for u in range(NV):
            GX = Y @ G_A[i, u] @ Y + GS
            GL = 2.0 * (GX @ L[i, u])
            if real:
                GL = np.real(GL)
            g = _extract_L_grad(GL, r, real)
            n = len(g)
            grad[k:k + n] = g
            k += n
    assert k == params.nL
    if r > 1:
        # g_lam already = dO/dlam (lam free)
        # softmax chain with last logit fixed 0
        dot = float(np.dot(g_lam, lam))
        for a in range(r - 1):
            grad[params.nL + a] = lam[a] * (g_lam[a] - dot)
    return O, grad


# ----------------------------------------------------------------------------
# (B) general beta raw PSD factors with sum penalty
# ----------------------------------------------------------------------------

class RawBetaParams:
    def __init__(self, m, r, real=False):
        self.m = m
        self.r = r
        self.real = bool(real)
        self.per = _chol_param_count(r, real)
        self.n = m * NV * self.per

    def unpack(self, p):
        m, nv, r = self.m, NV, self.r
        Y = np.zeros((m, nv, r, r), dtype=np.float64 if self.real else np.complex128)
        k = 0
        for i in range(m):
            for u in range(nv):
                for a in range(r):
                    for b in range(a + 1):
                        if a == b:
                            Y[i, u, a, b] = p[k]
                            k += 1
                        elif self.real:
                            Y[i, u, a, b] = p[k]
                            k += 1
                        else:
                            Y[i, u, a, b] = p[k] + 1j * p[k + 1]
                            k += 2
        return Y

    def pack(self, Y):
        m, nv, r = self.m, NV, self.r
        out = np.zeros(self.n)
        k = 0
        for i in range(m):
            for u in range(nv):
                for a in range(r):
                    for b in range(a + 1):
                        if a == b:
                            out[k] = float(np.real(Y[i, u, a, b]))
                            k += 1
                        elif self.real:
                            out[k] = float(np.real(Y[i, u, a, b]))
                            k += 1
                        else:
                            out[k] = float(np.real(Y[i, u, a, b]))
                            out[k + 1] = float(np.imag(Y[i, u, a, b]))
                            k += 2
        return out

    def random(self, rng, scale=1.0):
        m, nv, r = self.m, NV, self.r
        Y = np.zeros((m, nv, r, r), dtype=np.float64 if self.real else np.complex128)
        for a in range(r):
            Y[:, :, a, a] = np.abs(rng.normal(size=(m, nv))) * scale + 0.1 * scale
            for b in range(a):
                if self.real:
                    Y[:, :, a, b] = rng.normal(size=(m, nv)) * scale
                else:
                    Y[:, :, a, b] = (rng.normal(size=(m, nv)) + 1j * rng.normal(size=(m, nv))) * scale / math.sqrt(2.0)
        return Y


def raw_beta_forward(Y, beta_weight=1.0, penalty_weight=1.0):
    """Return objective, gradients w.r.t. Y (complex/real gradient convention
    dF = 2 Re sum conj(G) dY for complex, or usual real gradient convention
    multiplied by 1? See raw_beta_obj_grad)."""
    m, nv, r = Y.shape[0], Y.shape[1], Y.shape[2]
    real = not np.iscomplexobj(Y)
    B = np.einsum('iuab,iucb->iuac', Y, Y.conj() if not real else Y, optimize=True)
    if not real:
        B = 0.5 * (B + np.swapaxes(B.conj(), -1, -2))
    T = float(sum(np.trace(B[i, u]).real for i in range(m) for u in range(nv)))
    T = max(T, 1e-300)
    beta = (m / T) * B
    rho_i = beta.sum(axis=1)  # (m,r,r)
    rho = rho_i.mean(axis=0)
    # penalty
    diff = rho_i - rho
    P = float(sum(np.sum(np.abs(diff[i]) ** 2).real for i in range(m)))
    # orthogonality O = 2 sum_{i<j} sum_uv M_uv ||beta_i^u beta_j^v||^2
    O = 0.0
    G_beta = np.zeros_like(beta)
    Bsq = np.einsum('iuab,iubc->iuac', beta, beta, optimize=True)
    for i in range(m):
        for j in range(i + 1, m):
            C = np.einsum('uab,vbc->uvac', beta[i], beta[j], optimize=True)
            O += 2.0 * float(np.sum(np.abs(C * M[:, :, None, None]) ** 2))
            Wj = np.einsum('uv,vab->uab', M, Bsq[j], optimize=True)
            Wi = np.einsum('uv,vab->uab', M, Bsq[i], optimize=True)
            G_beta[i] += np.einsum('uab,ubc->uac', Wj, beta[i]) + np.einsum('uab,ubc->uac', beta[i], Wj)
            G_beta[j] += np.einsum('uab,ubc->uac', Wi, beta[j]) + np.einsum('uab,ubc->uac', beta[j], Wi)
    # penalty gradient: G_beta += 2? earlier dP=2Re Tr((rho_i-rho) d beta); convention dF=2Re Tr(G dB)
    G_beta += beta_weight * 0.0 + penalty_weight * diff[:, None, :, :]
    # chain through normalization beta = m B / T
    alpha = 0.0
    for i in range(m):
        for u in range(nv):
            alpha += float(np.trace(G_beta[i, u] @ beta[i, u]).real)
    G_B = (m / T) * G_beta - (alpha / T) * np.eye(r, dtype=beta.dtype)[None, None, :, :]
    G_Y = 2.0 * np.einsum('iuab,iubc->iuac', G_B, Y, optimize=True)
    F = O + penalty_weight * P
    return {
        "F": float(F), "O_beta": float(O), "P": float(P), "T": T,
        "G_Y": G_Y, "beta": beta, "rho": rho, "rho_i": rho_i, "B": B,
    }


def raw_real_grad_from_GY(G_Y, real):
    if real:
        return 2.0 * np.real(G_Y)
    return G_Y


# ----------------------------------------------------------------------------
# small verification helpers
# ----------------------------------------------------------------------------

def batch_grad_check(fun, p, ncheck=12, eps=1e-6, seed=0):
    """Compare analytic gradient at random coordinates with central finite
    differences. `fun(p)->(f,g)`."""
    rng = np.random.default_rng(seed)
    f, g = fun(p)
    idx = rng.choice(len(p), size=min(ncheck, len(p)), replace=False)
    rows = []
    for k in idx:
        pp = p.copy(); pp[k] += eps
        pm = p.copy(); pm[k] -= eps
        fp, _ = fun(pp)
        fm, _ = fun(pm)
        fd = (fp - fm) / (2 * eps)
        rows.append({"index": int(k), "analytic": float(g[k]), "fd": float(fd),
                     "abs_err": float(abs(g[k] - fd)),
                     "rel_err": float(abs(g[k] - fd) / max(1.0, abs(fd)))})
    max_abs = max(r["abs_err"] for r in rows)
    max_rel = max(r["rel_err"] for r in rows)
    return {"f": float(f), "max_abs_err": max_abs, "max_rel_err": max_rel, "rows": rows}


# ----------------------------------------------------------------------------
# (A_K) block-frame family: K row-vectors per site, K=1..r
#   W_i in C^{(49*K) x r},  W_i = Q_i diag(lam), Q_i^* Q_i = I_r
#   beta_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*
#   MK = M kron ones(K,K);  Fo = 2 sum_{i<j} || MK o (W_i W_j^*) ||_F^2
#   K=r is a COMPLETE parametrisation of general PSD beta at rank r;
#   K=1 is the one-vector-per-site rank-one-per-site restriction.
# ----------------------------------------------------------------------------

def block_mask(K):
    MK = np.kron(M, np.ones((K, K)))
    assert MK.shape == (NV * K, NV * K)
    return MK


def block_objective_grad(Q, lam, MK, need_grad=True):
    """Fo and Euclidean gradients for W_i=Q_i diag(lam) (block K rows/site)."""
    m = len(Q)
    r = len(lam)
    W = [Q[i] * lam[None, :] for i in range(m)]
    Fo = 0.0
    if need_grad:
        G = [np.zeros_like(w) for w in W]
    else:
        G = None
    for i in range(m):
        for j in range(i + 1, m):
            Kmat = MK * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(Kmat) ** 2))
            if need_grad:
                G[i] += 2.0 * (Kmat @ W[j])
                G[j] += 2.0 * (Kmat.conj().T @ W[i])
    if not need_grad:
        return Fo, None, None
    GQ = []
    gl = np.zeros(r)
    for i in range(m):
        GQi = stiefel_project(Q[i], G[i] * lam[None, :])
        GQ.append(GQi)
        gl += 2.0 * np.real(np.diag(Q[i].conj().T @ G[i]))
    return Fo, GQ, gl


def block_adam(Q0, lam0, MK=None, steps=400, lr=0.02, beta1=0.9, beta2=0.999,
               eps=1e-12, lr_end=None, log_every=None, best_tol=0.0,
               real=False, K=None):
    """Adam on (Stiefel)^m x positive sphere with polar retraction.

    lr_end: if given, cosine/linear decay of lr from lr to lr_end.
    Returns best (Fo, Q, lam), final Fo, history.
    """
    Q = [q.copy() for q in Q0]
    lam = lam0.copy()
    m = len(Q)
    r = len(lam)
    if K is None:
        K = Q[0].shape[0] // NV
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), [q.copy() for q in Q], lam.copy())
    hist = []
    for t in range(1, steps + 1):
        Fo, GQ, gl = block_obj_grad_fast2(Q, lam, K, need_grad=True)
        hist.append(float(Fo))
        if Fo < best[0]:
            best = (float(Fo), [q.copy() for q in Q], lam.copy())
            if best_tol > 0 and Fo <= best_tol:
                break
        if lr_end is not None:
            frac = (t - 1) / max(1, steps - 1)
            lrt = lr * (lr_end / lr) ** frac
        else:
            lrt = lr
        b1c = 1.0 - beta1 ** t
        b2c = 1.0 - beta2 ** t
        for i in range(m):
            mQ[i] = beta1 * mQ[i] + (1 - beta1) * GQ[i]
            vQ[i] = beta2 * vQ[i] + (1 - beta2) * (np.abs(GQ[i]) ** 2)
            upd = (mQ[i] / b1c) / (np.sqrt(vQ[i] / b2c) + eps)
            Q[i] = orthonormalize(Q[i] - lrt * upd)
        ml = beta1 * ml + (1 - beta1) * gl
        vl = beta2 * vl + (1 - beta2) * (gl ** 2)
        lam = lam - lrt * (ml / b1c) / (np.sqrt(vl / b2c) + eps)
        lam = np.maximum(lam, 1e-10)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    return best, float(hist[-1] if hist else float("inf")), hist


def block_to_beta(Q, lam, K):
    """Convert block-frame Q_i (49K x r) to rho and betas (m,49,r,r)."""
    Q = np.asarray(Q)
    m = Q.shape[0]
    r = Q.shape[2]
    W = Q * lam[None, None, :]
    Wb = W.reshape(m, NV, K, r)
    betas = np.einsum('iuk a,iuk b->iuab', Wb, Wb.conj()) if np.iscomplexobj(W) else \
        np.einsum('iuka,iukb->iuab', Wb, Wb)
    rho = betas[0].sum(axis=0)
    return rho, betas


def classical_m10_block(r, K, nv=NV, indep_vertices=None):
    """Rank-r classical m=10 code in the block-frame family.

    Uses r consecutive vertices of a maximum independent set, with the r
    coordinate vectors as the K=1 rows; all other block rows are zero.
    Q_i has rows sqrt(r)*W_i: e_j at (vertex I[(i+j)%10], k=0).
    rho = I_r / r, lam = 1/sqrt(r) each.
    """
    if indep_vertices is None:
        indep_vertices = CLASSICAL_M10
    N = nv * K
    Q = [np.zeros((N, r), dtype=np.complex128) for _ in range(10)]
    for i in range(10):
        for j in range(r):
            u = indep_vertices[(i + j) % 10]
            row = u * K + 0  # first block row at this site
            Q[i][row, j] = 1.0
    lam = np.ones(r) / math.sqrt(r)
    return Q, lam


# one explicit maximum independent set of C7 strong-square, size 10 (Hales)
# (i,j) in Z7^2 with j - 2 i mod 7 in {0,1,3}?  We compute it deterministically
# below by a tiny exact backtracking search so no hard-coded claim is trusted.
def find_m10_independent_set():
    # greedy/backtracking over 49 vertices; deterministic. One known pattern:
    # {(i, 2i mod 7)} for i=0..6 plus 3 more vertices.  We simply search.
    V = VERT
    adj = [[v for v in range(NV) if v != u and M[u, v] > 0] for u in range(NV)]
    best = []

    def bt(cand, cur):
        nonlocal best
        if len(cur) + len(cand) <= len(best):
            return
        if not cand:
            if len(cur) > len(best):
                best = list(cur)
            return
        v = cand[0]
        rest = cand[1:]
        # include v
        newc = [x for x in rest if M[v, x] == 0]
        bt(newc, cur + [v])
        # exclude v
        bt(rest, cur)

    # use symmetry: force vertex 0 in the set (vertex-transitive graph)
    cand0 = [v for v in range(1, NV) if M[0, v] == 0]
    bt(cand0, [0])
    assert len(best) == 10, len(best)
    return best


CLASSICAL_M10 = find_m10_independent_set()


# ---- fast sparse-neighbour implementation of the block-frame objective ----
# Each vertex has exactly 9 confusable vertices (itself + 8 king-neighbours).
IDX_N = np.array([[v for v in range(NV) if M[u, v] > 0] for u in range(NV)], dtype=np.int64)
assert IDX_N.shape == (NV, 9)


def block_obj_grad_fast(Q, lam, K, need_grad=True):
    """Same objective/gradients as block_objective_grad, but only touches the
    9 confusable vertex blocks per row (O(9*K^2*r) per pair instead of
    O(49^2*K^2*r))."""
    m = len(Q)
    r = len(lam)
    W = np.stack([Q[i] * lam[None, :] for i in range(m)]).reshape(m, NV, K, r)
    Fo = 0.0
    GW = np.zeros_like(W) if need_grad else None
    for i in range(m):
        Wi = W[i]  # (NV,K,r)
        for j in range(i + 1, m):
            Wj = W[j]
            Wjn = Wj[IDX_N]  # (NV,9,K,r)
            # G[u,n,k,l] = sum_a W_i[u,k,a] conj(W_j[v_n,l,a])
            Wi_f = Wi.reshape(NV, K, r)
            Wjn_f = Wjn.reshape(NV, 9 * K, r)
            Gk = Wi_f @ Wjn_f.conj().transpose(0, 2, 1)  # (NV,K,9K)
            Fo += 2.0 * float(np.sum(np.abs(Gk) ** 2))
            if need_grad:
                # gradient wrt W_i: 2 * Gk @ Wjn_f
                GW[i] += 2.0 * (Gk @ Wjn_f).reshape(NV, K, r)
                # gradient wrt W_j: scatter conj(G) @ W_i
                Gi = Gk.reshape(NV, K, 9, K).transpose(0, 2, 1, 3).reshape(NV, 9, K, K)
                contrib = np.einsum('unkl,uka->unla', Gi.conj(), Wi, optimize=True)
                flat_idx = IDX_N.reshape(-1)
                flat_vals = contrib.reshape(NV * 9, K, r)
                # accumulate into GW[j][v]
                np.add.at(GW[j], flat_idx, 2.0 * flat_vals)
    if not need_grad:
        return Fo, None, None
    GQ = []
    gl = np.zeros(r)
    # GW currently is (m,NV,K,r) reshaped to (m,NV*K,r)
    for i in range(m):
        Gwi = GW[i].reshape(NV * K, r)
        GQi = stiefel_project(Q[i], Gwi * lam[None, :])
        GQ.append(GQi)
        gl += 2.0 * np.real(np.diag(Q[i].conj().T @ Gwi))
    return Fo, GQ, gl


def block_obj_grad_fast2(Q, lam, K, need_grad=True):
    """Batched-neighbour block objective: loop over j=1..m-1 with batched
    matmuls over all earlier messages i<j and all vertices/neighbours."""
    m = len(Q)
    r = len(lam)
    W = np.stack([Q[i] * lam[None, :] for i in range(m)]).reshape(m, NV, K, r)
    Fo = 0.0
    GW = np.zeros_like(W) if need_grad else None
    for j in range(1, m):
        Wj = W[j]  # (NV,K,r)
        Wjn = Wj[IDX_N]  # (NV,9,K,r)
        Wjn_flat = Wjn.reshape(NV, 9 * K, r)
        Wi = W[:j]  # (j,NV,K,r)
        Wi_t = np.ascontiguousarray(Wi.transpose(1, 0, 2, 3))  # (NV,j,K,r)
        # G[u,i,k,nl] = sum_a Wi[i,u,k,a] conj(Wjn[u,nl,a])
        G = Wi_t @ Wjn_flat.conj().transpose(0, 2, 1)[:, None, :, :]  # (NV,j,K,9K)
        Fo += 2.0 * float(np.sum(np.abs(G) ** 2))
        if need_grad:
            # grad wrt earlier Wi: 2 * G @ Wjn_flat
            gwi = G @ Wjn_flat[:, None, :, :]  # (NV,j,K,r)
            GW[:j] += 2.0 * gwi.transpose(1, 0, 2, 3)
            # grad wrt Wj: H[u,nl,a] = sum_{i,k} conj(G[u,i,k,nl]) Wi_t[u,i,k,a]
            Gm = G.conj().reshape(NV, j * K, 9 * K)
            Wim = Wi_t.reshape(NV, j * K, r)
            H = Gm.transpose(0, 2, 1) @ Wim  # (NV,9K,r)
            np.add.at(GW[j], IDX_N.reshape(-1), 2.0 * H.reshape(NV * 9, K, r))
    if not need_grad:
        return Fo, None, None
    GQ = []
    gl = np.zeros(r)
    for i in range(m):
        Gwi = GW[i].reshape(NV * K, r)
        GQ.append(stiefel_project(Q[i], Gwi * lam[None, :]))
        gl += 2.0 * np.real(np.diag(Q[i].conj().T @ Gwi))
    return Fo, GQ, gl


# ----------------------------------------------------------------------------
# fast sparse-neighbour POVM objective / gradient (exact-sum parametrisation)
# ----------------------------------------------------------------------------

def povm_objective_fast(A, lam, need_grad=True):
    A = np.asarray(A)
    m = A.shape[0]
    r = A.shape[2]
    lam = np.asarray(lam, dtype=np.float64)
    G_A = np.zeros_like(A) if need_grad else None
    O = 0.0
    if need_grad:
        A2 = np.matmul(A, A)
        T = A2 * (lam[None, None, :, None] * lam[None, None, None, :])
        Q = A2 * lam[None, None, :, None]
    g_lam = np.zeros(r)
    for i in range(m):
        Ai = A[i]
        AiR = Ai * lam[None, None, :]
        for j in range(i + 1, m):
            Aj = A[j]
            Ajn = Aj[IDX_N]  # (NV,9,r,r)
            C = AiR[:, None, :, :] @ Ajn  # (NV,9,r,r)
            O += 2.0 * float(np.sum(np.abs(C) ** 2))
            if need_grad:
                Tj = T[j]
                Ti = T[i]
                Wj = Tj[IDX_N].sum(axis=1)
                Wi = Ti[IDX_N].sum(axis=1)
                G_A[i] += Wj @ Ai + Ai @ Wj
                G_A[j] += Wi @ Aj + Aj @ Wi
                Q_i = Q[i]
                C1 = A2[j][IDX_N] @ Q_i[:, None, :, :]  # (NV,9,r,r)
                diag = np.real(np.einsum('unaa->a', C1, optimize=True))
                g_lam += 4.0 * diag
    return O, G_A, g_lam


def povm_obj_grad_fast(p, params, need_grad=True):
    m, r, real = params.m, params.r, params.real
    L, lam = params.unpack(p)
    dtype = np.float64 if real else np.complex128
    L = L.astype(dtype, copy=False)
    Lh = L.conj().transpose(0, 1, 3, 2) if not real else L.transpose(0, 1, 3, 2)
    X = np.matmul(L, Lh)
    if not real:
        X = 0.5 * (X + X.conj().transpose(0, 1, 3, 2))
    S = X.sum(axis=1)
    Ys = []
    eigs = []
    for i in range(m):
        w, V, Y = _eig_inv_sqrt(S[i])
        Ys.append(Y)
        eigs.append((w, V))
    Y = np.asarray(Ys)
    Yb = Y[:, None, :, :]
    A = np.matmul(np.matmul(Yb, X), Yb)
    if not real:
        A = 0.5 * (A + A.conj().transpose(0, 1, 3, 2))
    else:
        A = 0.5 * (A + A.transpose(0, 1, 3, 2))
    O, G_A, g_lam = povm_objective_fast(A, lam, need_grad=need_grad)
    if not need_grad:
        return O, None
    grad = np.zeros(params.n)
    k = 0
    for i in range(m):
        Yi = Ys[i]
        Xi = X[i]
        GA = G_A[i]
        # H = sum_u Xi^u Yi GA^u + GA^u Yi Xi^u
        YG = np.matmul(Yi, GA)
        H = np.matmul(Xi, YG).sum(axis=0) + np.matmul(np.matmul(GA, Yi), Xi).sum(axis=0)
        if real:
            H = 0.5 * (H + H.T)
        else:
            H = 0.5 * (H + H.conj().T)
        w, V = eigs[i]
        Heig = V.conj().T @ H @ V
        sq = np.sqrt(w)
        Kmat = -1.0 / (sq[:, None] * sq[None, :] * (sq[:, None] + sq[None, :]))
        GS = V @ (Kmat * Heig) @ V.conj().T
        if real:
            GS = np.real(GS)
        GX = np.matmul(np.matmul(Yi, GA), Yi) + GS
        GL = 2.0 * np.matmul(GX, L[i])
        g = _extract_L_grad_batch(GL, r, real)
        n = len(g)
        grad[k:k + n] = g
        k += n
    assert k == params.nL
    if r > 1:
        dot = float(np.dot(g_lam, lam))
        for a in range(r - 1):
            grad[params.nL + a] = lam[a] * (g_lam[a] - dot)
    return O, grad
