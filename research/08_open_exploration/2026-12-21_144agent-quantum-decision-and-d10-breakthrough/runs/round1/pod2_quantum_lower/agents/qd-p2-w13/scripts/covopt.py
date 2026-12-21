#!/usr/bin/env python3
"""Optimisation helpers for covariant ansaetze (analytic gradients)."""
from __future__ import annotations

import numpy as np


# ---------------------------------------------------------------------------
# generic Adam on real parameters
# ---------------------------------------------------------------------------

def adam(fg, x0, steps=2000, lr=0.02, b1=0.9, b2=0.999, eps=1e-8, callback=None):
    x = np.array(x0, dtype=np.float64, copy=True)
    m = np.zeros_like(x)
    v = np.zeros_like(x)
    best_f = np.inf
    best_x = x.copy()
    for t in range(1, steps + 1):
        f, g = fg(x)
        if np.isfinite(f) and f < best_f:
            best_f = f
            best_x = x.copy()
        m = b1 * m + (1 - b1) * g
        v = b2 * v + (1 - b2) * (g * g)
        mh = m / (1 - b1 ** t)
        vh = v / (1 - b2 ** t)
        x = x - lr * mh / (np.sqrt(vh) + eps)
        if callback is not None and (t % max(1, steps // 5) == 0):
            callback(t, f)
    f, g = fg(x)
    if np.isfinite(f) and f < best_f:
        best_f = f
        best_x = x.copy()
    return best_x, best_f


# ---------------------------------------------------------------------------
# rank-one common-modulus phase-covariant objective
#   z_i(a) = sqrt(p_a) exp(i theta_i(a)),  a = 0..L-1
#   C_{ij,d} = sum_a conj(z_i(a)) z_j(a) S[a,d]
#   Fo = sum_{i<j} sum_d |C_{ij,d}|^2
#   mode 'uniform': p_a = 1/L fixed;  mode 'free': p = softmax(u).
# ---------------------------------------------------------------------------

def phase_fg(theta, p, S, m, L):
    """theta (m,L) real, p (L,) positive sum1, S (L,nd) complex. Returns Fo, grad_theta."""
    dth = theta[None, :, :] - theta[:, None, :]  # [i,j,a] = theta_j - theta_i
    # only use i<j
    Fo = 0.0
    g = np.zeros_like(theta)
    pe = p[None, None, :]  # (1,1,L)
    for i in range(m):
        for j in range(i + 1, m):
            dz = np.exp(1j * (theta[j] - theta[i]))  # (L,)
            C = (p * dz) @ S  # (nd,)
            Fo += float(np.sum(np.abs(C) ** 2))
            # A_a = conj(C) * dz_a ; contribution 2 p_a Im(conj(C) dz_a S[a,d]) summed over d
            # M_a := sum_d Im(conj(C_d) dz_a S[a,d]) = Im(dz_a * sum_d conj(C_d) S[a,d])
            vec = S @ np.conj(C)  # (L,) = sum_d conj(C_d) S[a,d]
            M = np.imag(dz * vec) * p  # (L,)
            g[i] += 2.0 * M
            g[j] -= 2.0 * M
    return Fo, g


def phase_fg_full(x, m, L, S, mode="uniform", fix0=True):
    """x = [theta_flat (m*L or (m-1)*L), (u logits L if free)]."""
    nd = S.shape[1]
    if fix0:
        th = np.zeros((m, L))
        th[1:] = x[: (m - 1) * L].reshape(m - 1, L)
        off = (m - 1) * L
    else:
        th = x[: m * L].reshape(m, L)
        off = m * L
    if mode == "uniform":
        p = np.full(L, 1.0 / L)
        Fo, g = phase_fg(th, p, S, m, L)
        if fix0:
            return Fo, g[1:].ravel().copy()
        return Fo, g.ravel().copy()
    else:
        u = x[off: off + L]
        e = np.exp(u - np.max(u))
        p = e / e.sum()
        Fo, g = phase_fg(th, p, S, m, L)
        # gradient wrt p
        gp = np.zeros(L)
        # recompute C and accumulate
        for i in range(m):
            for j in range(i + 1, m):
                dz = np.exp(1j * (th[j] - th[i]))
                C = (p * dz) @ S
                # dFo/dp_a = 2 Re conj(C) e^{i dth(a)} S[a,d]
                vec = S @ np.conj(C)
                gp += 2.0 * np.real(dz * vec)
        gu = p * (gp - np.dot(p, gp))
        if fix0:
            return Fo, np.concatenate([g[1:].ravel(), gu])
        return Fo, np.concatenate([g.ravel(), gu])


# ---------------------------------------------------------------------------
# direct-covariance (r small) group-covariant PSD-seed objective
#   seeds C_i = L(V_i V_i^H / n_i), trace 1, S_j = sum_{d in D} D_d C_j^2 D_d^H
#   Fo = sum_{i<j} sum_d || C_i D_d C_j D_d^H ||_F^2
#        = 1/2 sum_i Tr(C_i^2 (T_i)) with T_i = sum_{j != i} S_j.
#   L = identity or commutant projector (average over F^k . F^{-k}).
# ---------------------------------------------------------------------------

def make_seed_fg(r, k, m, Dlist, projector=None):
    npar = m * r * k

    def unpack(x):
        V = (x[:npar] + 1j * x[npar:]).reshape(m, r, k)
        return V

    def fg(x):
        V = unpack(x)
        # X_i = V_i V_i^H / n_i
        X = np.einsum("iab,icb->iac", V, V.conj())  # (m,r,r)
        n = np.real(np.einsum("iab,iab->i", V.conj(), V))
        n = np.maximum(n, 1e-300)
        Xn = X / n[:, None, None]
        if projector is None:
            C = Xn
        else:
            C = projector(Xn)
        # Q_i = C_i^2
        Q = np.einsum("iab,ibc->iac", C, C)
        S = np.zeros((m, r, r), dtype=np.complex128)
        Mdag = np.zeros((m, r, r), dtype=np.complex128)
        for d in Dlist:
            S += np.einsum("ab,ibc,cd->iad", d, Q, d.conj().T)      # D Q D^H
            Mdag += np.einsum("ab,ibc,cd->iad", d.conj().T, Q, d)   # D^H Q D
        # Fo = sum_{i<j} Tr(C_i^2 S_j)
        Fo = 0.0
        for i in range(m):
            for j in range(i + 1, m):
                Fo += float(np.real(np.sum(Q[i] * S[j].T)))
        # derivative wrt C_i: pairs with i as first index use S_j (j>i),
        # pairs with i as second index use Mdag_k (k<i):
        #   T_i = sum_{j>i} S_j + sum_{k<i} Mdag_k
        T = np.zeros((m, r, r), dtype=np.complex128)
        for i in range(m):
            if i + 1 < m:
                T[i] += S[i + 1:].sum(axis=0)
            if i > 0:
                T[i] += Mdag[:i].sum(axis=0)
        # (for inverse-closed Dlist, Mdag_k = S_k and T_i = sum_{j!=i} S_j)
        GradC = np.einsum("iab,ibc->iac", C, T) + np.einsum("iab,ibc->iac", T, C)
        if projector is not None:
            A = projector(GradC)
        else:
            A = GradC
        # Grad_V_i = (2/n_i)(A_i - Tr(A_i X_i) I) V_i
        trAX = np.real(np.einsum("iab,iba->i", A, Xn))  # Tr(A_i X_i)
        B = A - trAX[:, None, None] * np.eye(r)[None, :, :]
        GradV = (2.0 / n[:, None, None]) * np.einsum("iab,ibc->iac", B, V)
        g = np.concatenate([GradV.real.ravel(), GradV.imag.ravel()])
        return Fo, g

    return fg, unpack


def heisenberg_Dlist():
    """9 Weyl operators D_d for d in {-1,0,1}^2 (current ordering a=0..6,b=0..6)."""
    import wlib as W
    Wops = W.weyl_ops_7(flux=1)
    # Weyl label (a,b) -> operator W_{a,b}; d in D2 as (d1,d2) -> W_{d1,d2}
    return [Wops[W.site_index(d[0], d[1])] for d in W.D2]


def projector_over_F(F):
    def L(X):
        out = np.zeros_like(X)
        cur = X
        for _ in range(4):
            out = out + cur
            # F @ cur @ F^H
            cur = np.einsum("ab,ibc,dc->iad", F, cur, F.conj())
        return out / 4.0

    return L
