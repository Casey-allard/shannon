#!/usr/bin/env python3
"""Core library for the strip-local general PSD-effect counterexample search.

Strip-local problem (C7-cyclic, m messages, local dimension d):

    X_i^b >= 0                       (i = 0..m-1, b in Z7)
    sum_b X_i^b <= I_d               for every message i
    X_i^b X_j^{b'} = 0               for i != j and |b-b'|_cyc <= 1
    maximize  T = (1/d) sum_{i,b} Tr X_i^b.

For PSD matrices, X_i^b X_j^{b'} = 0  <=>  Tr(X_i^b X_j^{b'}) = 0.
Effects are parameterised by factors X = V V^dagger (real or complex).
"""
import numpy as np


def conf_pairs(m, nb=7):
    """Neighbour lists: for p=(i,b), all q=(j,b') with j!=i and dist(b,b')<=1."""
    nbr = [[] for _ in range(m * nb)]
    for i in range(m):
        for b in range(nb):
            p = i * nb + b
            for j in range(m):
                if j == i:
                    continue
                for db in (0, 1, -1):
                    bp = (b + db) % nb
                    nbr[p].append(j * nb + bp)
    return nbr


def loss_grad(X, lam_sum, lam_orth, nbr=None, target=None):
    """X: (m, nb, d, d) PSD.  Returns L, G_X, stats.

    L = -sum Tr X + lam_sum * sum_i ||[A_i - I]_+||_F^2
                     + lam_orth * sum_{conf pairs} Tr(X_p X_q)
    """
    m, nb, d, _ = X.shape
    tr = float(np.real(np.einsum('ibxx->', X)))
    # orthogonality penalty and gradient
    Xf = X.reshape(m * nb, d, d)
    G = np.zeros_like(Xf)
    Po = 0.0
    for p, qs in enumerate(nbr):
        if qs:
            S = Xf[qs].sum(axis=0)
            G[p] += S
            Po += 0.5 * float(np.real(np.trace(Xf[p] @ S)))
    # sum <= I penalty
    G = G.reshape(m, nb, d, d).copy()
    G -= np.eye(d)[None, None, :, :]
    Ps = 0.0
    for i in range(m):
        S = X[i].sum(axis=0)
        w, U = np.linalg.eigh(0.5 * (S + S.conj().T))
        wp = np.maximum(w - 1.0, 0.0)
        Ps += float(np.sum(wp * wp))
        P = (U * wp) @ U.conj().T
        G[i] += lam_sum * 2.0 * P
    G *= lam_orth if False else 1.0
    # orthogonality term already scaled below; rescale G orth part
    # (G currently has -I + lam_sum*2P + orth; correct orth scaling:)
    G_orth = G + 0  # placeholder
    L = -tr + lam_sum * Ps + lam_orth * Po
    # the orth part currently unscaled: build final gradient explicitly
    Gf = (-np.eye(d)[None, None, :, :] + (G - (-np.eye(d)[None, None, :, :])) * 0).reshape(m, nb, d, d)
    # recompute cleanly
    G_orth = np.zeros((m * nb, d, d), dtype=X.dtype)
    for p, qs in enumerate(nbr):
        if qs:
            G_orth[p] = Xf[qs].sum(axis=0)
    G_orth = G_orth.reshape(m, nb, d, d)
    G = -np.eye(d)[None, None, :, :] + lam_orth * G_orth
    for i in range(m):
        S = X[i].sum(axis=0)
        w, U = np.linalg.eigh(0.5 * (S + S.conj().T))
        wp = np.maximum(w - 1.0, 0.0)
        P = (U * wp) @ U.conj().T
        G[i] += lam_sum * 2.0 * P
    return L, G, {"tr": tr, "Ps": Ps, "Po": Po}


def diagnostics(X, nbr=None, m=None, nb=7):
    X = np.asarray(X)
    mm, nbb, d, _ = X.shape
    if nbr is None:
        nbr = conf_pairs(mm, nbb)
    tr = float(np.real(np.einsum('ibxx->', X)))
    Smax = 0.0
    mineig = 1e9
    for i in range(mm):
        S = X[i].sum(axis=0)
        Smax = max(Smax, float(np.linalg.eigvalsh(0.5 * (S + S.conj().T))[-1]))
        for b in range(nbb):
            mineig = min(mineig, float(np.linalg.eigvalsh(0.5 * (X[i, b] + X[i, b].conj().T))[0]))
    orth_trace = 0.0
    orth_maxeig = 0.0
    orth_frob = 0.0
    Xf = X.reshape(mm * nbb, d, d)
    seen = set()
    for p, qs in enumerate(nbr):
        for q in qs:
            if p < q:
                P = Xf[p] @ Xf[q]
                orth_trace += float(np.real(np.trace(P)))
                orth_frob = max(orth_frob, float(np.linalg.norm(P)))
                orth_maxeig = max(orth_maxeig, float(np.linalg.eigvalsh(0.5 * (P + P.conj().T))[-1]))
    return {
        "T": tr / d,
        "trace_total": tr,
        "sum_le_I_max_eig": Smax,
        "sum_le_I_violation": max(0.0, Smax - 1.0),
        "orthogonality_trace_sum": orth_trace,
        "orthogonality_max_fro": orth_frob,
        "orthogonality_max_eig": orth_maxeig,
        "min_eig_X": mineig,
    }


def classical_init(m, nb, d, r=None, complex_=False):
    r = d if r is None else r
    dt = np.complex128 if complex_ else np.float64
    V = np.zeros((m, nb, d, r), dtype=dt)
    for i, b in enumerate((0, 2, 4)):
        if i < m:
            V[i, b, :min(d, r), :min(d, r)] = np.eye(min(d, r))
    return V


def factor_to_X(V):
    return np.einsum('ibxy,ibzy->ibxz', V, V.conj())


def grad_to_V(G, V):
    return 2.0 * np.einsum('ibxz,ibzy->ibxy', G, V)


def adam_run(V0, d, iters=400, lr=0.01, lam_sum=50.0, lam_orth=50.0,
             nbr=None, log=None, lr_final=None, callback=None):
    """Adam on factor variables.  Returns (V, best_loss, best_pack)."""
    m, nb, d0, r = V0.shape
    if nbr is None:
        nbr = conf_pairs(m, nb)
    V = V0.copy()
    mt = np.zeros_like(V)
    vt = np.zeros_like(V)
    best = None
    for it in range(iters):
        X = factor_to_X(V)
        L, G, st = loss_grad(X, lam_sum, lam_orth, nbr=nbr)
        if best is None or L < best[0]:
            best = (float(L), V.copy(), X.copy(), st.copy(), it)
        GV = grad_to_V(G, V)
        mt = 0.9 * mt + 0.1 * GV
        vt = 0.999 * vt + 0.001 * (GV.real ** 2 + GV.imag ** 2)
        mh = mt / (1 - 0.9 ** (it + 1))
        vh = vt / (1 - 0.999 ** (it + 1))
        step = lr if lr_final is None else lr + (lr_final - lr) * it / max(1, iters - 1)
        V = V - step * mh / (np.sqrt(vh) + 1e-12)
        if callback is not None and (it % 50 == 0):
            callback(it, X, st, L)
    return V, best
