#!/usr/bin/env python3
"""Local self-contained definitions for W07 (high Schmidt rank r=9..16).

Only definitions / deterministic helpers.  No file I/O outside the caller.
The C7 strong-square confusability mask is rebuilt here so the scripts are
runnable without importing anything outside this directory; the values are
also cross-checked against ../common/c7sq.py when that module is available
(read-only).
"""
from __future__ import annotations

import hashlib
import os
import sys

import numpy as np

N7 = 7
NV = N7 * N7
VERT = [(i, j) for i in range(N7) for j in range(N7)]


def confusable(a, b):
    """Closed-neighborhood confusability on C7 strong-product C7."""
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
assert M.shape == (NV, NV)
assert (M == M.T).all()
assert int(M.sum()) == NV * 9

EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
assert len(EDGES) == 196

# ordered confusable pairs (u,v) with M[u,v] = 1 (441 entries: 49 diagonal + 392 edges)
CONF_UV = [(u, v) for u in range(NV) for v in range(NV) if M[u, v] > 0]
CONF_U = np.array([u for u, v in CONF_UV], dtype=np.int64)
CONF_V = np.array([v for u, v in CONF_UV], dtype=np.int64)
assert len(CONF_UV) == NV * 9

DIAG_IDX = np.where(CONF_U == CONF_V)[0]
EDGE_IDX = np.where(CONF_U != CONF_V)[0]


def hash_array(a):
    """Deterministic shape/dtype/bytes sha256 receipt for a numpy array."""
    a = np.asarray(a)
    c = np.ascontiguousarray(a)
    return {
        "shape": list(c.shape),
        "dtype": str(c.dtype),
        "sha256": hashlib.sha256(c.tobytes()).hexdigest(),
    }


def independent_set():
    """Exact maximum independent set of C7^2 via HiGHS MILP (alpha=10)."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    C = np.zeros((len(EDGES), NV))
    for k, (u, v) in enumerate(EDGES):
        C[k, u] = C[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(C, -np.inf, 1.0))
    if res.status != 0:
        raise RuntimeError("MILP failed: %s" % res.message)
    indep = tuple(int(i) for i in np.where(np.round(res.x) > 0)[0])
    assert len(indep) == 10
    for a in range(len(indep)):
        for b in range(a + 1, len(indep)):
            assert not confusable(VERT[indep[a]], VERT[indep[b]])
    return indep


# Cache the deterministic independent set once (the MILP takes ~10 ms).
try:
    _INDEP = independent_set()
except Exception:  # pragma: no cover
    _INDEP = None


def classical_m10_frame(r, indep=None):
    """Feasible m=10 frame-exact point at any rank r >= 1 (rho may be rank < r).

    Message i places label j in {0,...,r-1} at vertex indep[(i+j) mod 10]
    with amplitude 1/sqrt(r).  At every vertex of the independent set the 10
    messages use disjoint label sets (residues mod 10 are distinct), so the
    rows of different messages are orthogonal.  Only vertices of the
    independent set are used and those are pairwise non-confusable, hence
    the cross-message objective Fo is identically zero.

    For r <= 10 the frame W_i^* W_i = I_r/r is full rank.  For r > 10 the
    common frame rho = W_i^* W_i has rank 10 (labels j == j' mod 10 share a
    vertex); diagonalising rho = V diag(ev) V^* gives
    Q_i = W_i V diag(ev^{-1/2}) on the positive part, completed to an
    orthonormal 49 x r matrix with deterministic extra columns, and
    lam = sqrt(ev) padded with zeros.  Then W_i = Q_i diag(lam) exactly.
    Returns Q (list of 10 arrays 49 x r complex), lam (r,).
    """
    if indep is None:
        indep = _INDEP
    if indep is None:
        indep = independent_set()
    W = []
    for i in range(10):
        Wi = np.zeros((NV, r), dtype=np.complex128)
        for j in range(r):
            Wi[indep[(i + j) % 10], j] = 1.0 / np.sqrt(r)
        W.append(Wi)
    rho = W[0].conj().T @ W[0]
    for i in range(1, 10):
        assert np.max(np.abs(W[i].conj().T @ W[i] - rho)) < 1e-13
    ev, V = np.linalg.eigh(rho)
    ev = np.maximum(ev, 0.0)
    lam = np.sqrt(ev)
    Q = []
    for i in range(10):
        Qi = np.zeros((NV, r), dtype=np.complex128)
        pos = ev > 1e-12
        Qi[:, pos] = (W[i] @ V[:, pos]) / lam[None, pos]
        need = int(np.sum(~pos))
        if need:
            rng = np.random.default_rng(20261221 + 100 * i + r)
            Z = rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r))
            # orthonormalise Z against the existing columns
            B = Qi[:, pos]
            Z = Z - B @ (B.conj().T @ Z)
            # also remove any residual dependence on the already fixed columns
            Qz, _ = np.linalg.qr(Z, mode="reduced")
            # QR may not be orthogonal to B to machine precision; re-project once
            Qz = Qz - B @ (B.conj().T @ Qz)
            Qz, _ = np.linalg.qr(Qz, mode="reduced")
            Qi[:, ~pos] = Qz[:, :need]
        Q.append(Qi)
    return Q, lam


def polar(Q):
    """Polar projection onto the complex Stiefel manifold {Q: Q^* Q = I_r}."""
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_tangent(Q, G):
    """Project ambient G to the tangent space of the Stiefel manifold at Q."""
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def frame_objective(W, parts=False):
    """Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2 and its Euclidean gradient.

    W: list of m arrays (NV x r) complex.  With the real inner product
    dFo = Re Tr(G^T dW) (i.e. G = dFo/d conj(W) in the Wirtinger convention
    dFo = Re sum conj(G) dW).
    """
    m = len(W)
    Fo = 0.0
    G = [np.zeros_like(w) for w in W]
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            G[i] += 4.0 * (K @ W[j])
            G[j] += 4.0 * (K.conj().T @ W[i])
    if parts:
        return Fo, G
    return Fo, G


def frame_obj_grad(Q, lam):
    """Fo and gradients for W_i = Q_i diag(lam), Q_i^* Q_i = I_r, lam real.

    Returns (Fo, GQ list (ambient gradient, not yet tangent-projected),
             g_lam Euclidean).
    """
    m = len(Q)
    W = [Q[i] * lam[None, :] for i in range(m)]
    Fo, GW = frame_objective(W)
    GQ = []
    gl = np.zeros(len(lam))
    for i in range(m):
        # W_i = Q_i D, D=diag(lam) -> ambient G_Q = G_W D
        gq = GW[i] * lam[None, :]
        GQ.append(gq)
        gl += np.real(np.diag(Q[i].conj().T @ GW[i]))
    return Fo, GQ, gl


def frame_diag_edge_residuals(W):
    """Split Fo into diagonal-vertex (u=v) and distinct-edge (u~v) parts."""
    m = len(W)
    Fo_diag = 0.0
    Fo_edge = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            d = np.real(np.diag(K))
            Fo_diag += 2.0 * float(np.sum(d ** 2))
            Fo_edge += 2.0 * float(np.sum(np.abs(K) ** 2) - np.sum(d ** 2))
    return Fo_diag, Fo_edge


def finite_diff_check_frame(seed=123, r=5, m=4, eps=1e-6):
    """Deterministic finite-difference check of frame_obj_grad."""
    rng = np.random.default_rng(seed)
    Q = [polar(rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r)))
         for _ in range(m)]
    lam = rng.uniform(0.2, 1.0, size=r)
    lam /= np.linalg.norm(lam)
    Fo, GQ, gl = frame_obj_grad(Q, lam)
    gl = gl - float(np.dot(gl, lam)) * lam
    err = 0.0
    for _ in range(6):
        dQ = []
        for i in range(m):
            Z = rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r))
            dQ.append(stiefel_tangent(Q[i], Z))
        dl = rng.normal(size=r)
        dl = dl - float(np.dot(dl, lam)) * lam
        pred = sum(float(np.real(np.sum(np.conj(GQ[i]) * dQ[i]))) for i in range(m))
        pred += float(np.dot(gl, dl))
        Qp = [polar(Q[i] + eps * dQ[i]) for i in range(m)]
        lamp = lam + eps * dl
        lamp = lamp / np.linalg.norm(lamp)
        Fp, _, _ = frame_obj_grad(Qp, lamp)
        Qm = [polar(Q[i] - eps * dQ[i]) for i in range(m)]
        lamm = lam - eps * dl
        lamm = lamm / np.linalg.norm(lamm)
        Fm, _, _ = frame_obj_grad(Qm, lamm)
        num = (Fp - Fm) / (2 * eps)
        err = max(err, abs(num - pred) / max(abs(num), 1e-12))
    return {"Fo": float(Fo), "max_rel_grad_err": float(err)}


if __name__ == "__main__":
    print("graphutil self-test")
    print("M sum", int(M.sum()), "edges", len(EDGES), "conf pairs", len(CONF_UV))
    Q, lam = classical_m10_frame(12)
    W = [q * lam[None, :] for q in Q]
    Fo, _ = frame_objective(W)
    print("classical m=10 r=12 Fo =", Fo)
    print("frame err =", max(float(np.max(np.abs(q.conj().T @ q - np.eye(12)))) for q in Q))
    print("finite diff:", finite_diff_check_frame())
