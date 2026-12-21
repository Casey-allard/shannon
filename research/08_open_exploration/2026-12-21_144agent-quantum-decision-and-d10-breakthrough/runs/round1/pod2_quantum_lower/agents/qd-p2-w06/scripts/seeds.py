#!/usr/bin/env python3
"""Structured and warm-start seeds for the rank-one-per-site frame search."""
from __future__ import annotations

import os
import glob
import numpy as np

import frame_engine as fe
from frame_engine import M, NV, MESSAGES, polar_q

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)

ROOT = None
_p = HERE
for _ in range(14):
    if os.path.isdir(os.path.join(_p, "research", "08_open_exploration")):
        ROOT = _p
        break
    q = os.path.dirname(_p)
    if q == _p:
        break
    _p = q
CAMPAIGN = os.path.join(ROOT, "research", "08_open_exploration",
                        "2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
PRIOR_CAMPAIGN = os.path.join(ROOT, "research", "08_open_exploration",
                              "2026-12-21_144agent-lower-and-quantum-breakthrough")
R1_W01 = os.path.join(PRIOR_CAMPAIGN, "runs", "round1", "pod4_quantum_alpha",
                      "lower", "agents", "lq-p4l-w01", "outputs", "best_frames")
R2_W05 = os.path.join(PRIOR_CAMPAIGN, "runs", "round2", "pod4_lower_round2",
                      "agents", "lq-p4l-w05", "outputs", "arrays")

VERT = fe.c7sq.VERT
OMEGA = np.exp(2j * np.pi / 7)


def _finish(Qraw, lam, real=False):
    """Polar-project rows of Qraw to an exact frame; return (A=Q, lam)."""
    Qraw = np.asarray(Qraw, dtype=np.float64 if real else np.complex128)
    if real:
        # Some real-mode structured seeds are rank deficient (<= r-1); the
        # polar factor then overflows.  Add deterministic tiny jitter so the
        # seed is a valid full-rank point on the real Stiefel manifold.
        rng = np.random.default_rng(20261221)
        for i in range(Qraw.shape[0]):
            sv = np.linalg.svd(Qraw[i], compute_uv=False)
            if sv[-1] < 1e-8 * max(1.0, sv[0]):
                Qraw[i] = Qraw[i] + 1e-3 * rng.normal(size=Qraw[i].shape)
    Q, _, _ = polar_q(Qraw, real)
    lam = np.asarray(lam, dtype=np.float64)
    lam = lam / np.linalg.norm(lam)
    return Q, lam


# ---------------------------------------------------------------------------
# 1. proper-colouring / clock-shift seeds
# ---------------------------------------------------------------------------

def proper_coloring_7():
    """c(x,y) = (x + 2y) mod 7 is a proper 7-colouring of C7 strong-square C7.

    Check: dx,dy in {-1,0,1}; dx+2dy == 0 mod 7 only when dx=dy=0
    (dx+2dy ranges over -3..3).  Each colour class is an independent set of
    size 7, i.e. an orthogonal representation of the confusability graph in
    C^7 (rows e_c / sqrt(7) give K_uv=0 for every confusable u != v).
    """
    return np.array([(x + 2 * y) % 7 for (x, y) in VERT], dtype=int)


def seed_coloring(r=7, real=False, mode="shift", seed=0, lam_mode="uniform"):
    rng = np.random.default_rng(seed)
    c = proper_coloring_7() % r
    Qraw = np.zeros((MESSAGES, NV, r), dtype=np.float64 if real else np.complex128)
    perm = np.zeros((MESSAGES, r), dtype=int)
    for i in range(MESSAGES):
        if mode == "shift":
            s = i % r
            perm[i] = [(a + s) % r for a in range(r)]
        else:
            perm[i] = rng.permutation(r)
    for i in range(MESSAGES):
        for u, (x, y) in enumerate(VERT):
            col = perm[i][c[u]]
            if real:
                sgn = 1.0
                if mode == "random_perm_sign":
                    sgn = 1.0 if rng.random() < 0.5 else -1.0
                Qraw[i, u, col] = sgn / np.sqrt(7.0)
            else:
                ph = 1.0
                if mode == "shift_phase":
                    a, b = rng.integers(0, 7, size=2)
                    ph = OMEGA ** ((a * x + b * y) % 7)
                elif mode == "random_phase":
                    ph = OMEGA ** rng.integers(0, 7)
                Qraw[i, u, col] = ph / np.sqrt(7.0)
    if lam_mode == "uniform":
        lam = np.ones(r) / np.sqrt(r)
    elif lam_mode == "random":
        lam = rng.random(r) + 0.05
    else:
        lam = np.ones(r) / np.sqrt(r)
    return _finish(Qraw, lam, real)


# ---------------------------------------------------------------------------
# 2. Heisenberg/Weyl clock-shift orbit in C^7
# ---------------------------------------------------------------------------

def weyl_ops_7():
    X = np.zeros((7, 7), dtype=np.complex128)
    for j in range(7):
        X[(j + 1) % 7, j] = 1.0
    Z = np.diag(OMEGA ** np.arange(7))
    ops = {}
    for a in range(7):
        for b in range(7):
            Wab = np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)
            ops[(a, b)] = Wab
    return X, Z, ops


def seed_weyl(r=7, real=False, mode="basis", seed=0):
    """Clock-shift / Weyl orbit seed only exists in its natural d=7 form.

    w_i^{(a,b)} = W_{ab} phi_i / 7 gives sum_u w_u w_u^H = I/7 = diag(lam^2)
    with lam=1/sqrt(7) for EVERY i and any unit phi_i.  This is an exact
    isometric row frame; the cross condition at u=v forces phi_i mutually
    orthogonal, so at most 7 messages can be strictly zero-error in a pure
    Weyl orbit (reported as a structural limitation; seed still useful).
    """
    assert r == 7
    X, Z, ops = weyl_ops_7()
    rng = np.random.default_rng(seed)
    if mode == "basis":
        phis = [np.eye(7, dtype=np.complex128)[i % 7] for i in range(MESSAGES)]
    elif mode == "random":
        phis = []
        for i in range(MESSAGES):
            v = rng.normal(size=7) + 1j * rng.normal(size=7)
            phis.append(v / np.linalg.norm(v))
    elif mode == "mixed":
        phis = []
        F = np.exp(2j * np.pi * np.outer(np.arange(7), np.arange(7)) / 7) / np.sqrt(7)
        for i in range(MESSAGES):
            if i < 7:
                phis.append(np.eye(7, dtype=np.complex128)[i])
            else:
                phis.append(F[:, i - 7])
    else:
        raise ValueError(mode)
    Qraw = np.zeros((MESSAGES, NV, 7), dtype=np.complex128)
    for i in range(MESSAGES):
        for u, (a, b) in enumerate(VERT):
            Qraw[i, u, :] = ops[(a, b)] @ phis[i] / np.sqrt(7.0)
    Q, _ = _finish(Qraw, np.ones(7), real=False)
    if real:
        # take real parts as a real-mode seed only if meaningful; we instead
        # return a real randomisation of the same orbit structure
        return seed_coloring(7, True, mode="random_perm_sign", seed=seed)
    return Q, np.ones(7) / np.sqrt(7)


# ---------------------------------------------------------------------------
# 3. DFT / clock-shift colour seed
# ---------------------------------------------------------------------------

def seed_dft(r=7, real=False, mode="linear_phase", seed=0):
    rng = np.random.default_rng(seed)
    if r == 7:
        k = np.arange(7)
        F = np.exp(2j * np.pi * np.outer(k, k) / 7) / np.sqrt(7)
        c = proper_coloring_7()
    else:
        # non-natural dimension: use truncated/rotated Fourier-like columns
        F = np.exp(2j * np.pi * np.outer(np.arange(7), np.arange(r)) / 7) / np.sqrt(7)
        c = proper_coloring_7() % r
    Qraw = np.zeros((MESSAGES, NV, r), dtype=np.complex128)
    ph_session = []
    for i in range(MESSAGES):
        if mode == "linear_phase":
            a, b = (i % 7, (2 * i) % 7)
            ph = np.array([OMEGA ** ((a * x + b * y) % 7) for (x, y) in VERT])
        elif mode == "random_phase":
            ph = OMEGA ** rng.integers(0, 7, size=NV)
        else:
            ph = np.ones(NV, dtype=np.complex128)
        # per-message column permutation
        perm = rng.permutation(r)
        for u in range(NV):
            Qraw[i, u, :] = ph[u] * F[perm[c[u]], :] / np.sqrt(7.0)
    if real:
        Qraw = np.real(Qraw)
    lam = np.ones(r) / np.sqrt(r)
    Q, lam = _finish(Qraw, lam, real)
    return Q, lam


# ---------------------------------------------------------------------------
# 4. eigenvectors-of-M seeds
# ---------------------------------------------------------------------------

_EIG_M = None


def eig_M():
    global _EIG_M
    if _EIG_M is None:
        w, U = np.linalg.eigh(M)
        _EIG_M = (w, U)
    return _EIG_M


def seed_eig_M(r=7, real=False, mode="top7", seed=0):
    rng = np.random.default_rng(seed)
    w, U = eig_M()
    idxs = np.argsort(w)  # ascending
    if mode.startswith("top"):
        sel = idxs[-r:]
    elif mode.startswith("bottom"):
        sel = idxs[:r]
    elif mode.startswith("middle"):
        lo = (len(idxs) - r) // 2
        sel = idxs[lo:lo + r]
    elif mode.startswith("spread"):
        sel = idxs[np.linspace(0, len(idxs) - 1, r).astype(int)]
    else:
        sel = rng.choice(len(idxs), size=r, replace=False)
    U7 = U[:, sel].astype(np.complex128)  # 49 x r isometry
    suffix = mode.split("_", 1)[1] if "_" in mode else "phase"
    Qraw = np.zeros((MESSAGES, NV, r), dtype=np.complex128)
    for i in range(MESSAGES):
        if suffix == "phase":
            d = np.exp(1j * rng.uniform(0, 2 * np.pi, size=r))
            Di = np.diag(d)
        elif suffix == "dft":
            k = np.arange(r)
            Di = np.exp(2j * np.pi * np.outer(k, k) / max(r, 1)) / np.sqrt(r)
            if r != 7:
                Di = np.linalg.qr(rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r)))[0]
        elif suffix == "unitary":
            G = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
            Di, _ = np.linalg.qr(G)
        else:
            Di = np.eye(r, dtype=np.complex128)
        Qraw[i] = U7 @ Di
    if real:
        Qraw = np.real(Qraw)
        # real polar projection still yields an isometry if rank r
    lam = np.ones(r) / np.sqrt(r)
    return _finish(Qraw, lam, real)


# ---------------------------------------------------------------------------
# 5. padded prior rank-one frames (W01 round1: r=3,5,7 best) and
#    leading-eigenvector compression of prior general POVM candidates
# ---------------------------------------------------------------------------

def _complete_isometry(Q0, r_target, real=False, seed=0):
    """Complete columns of Q0 (m,NV,r0) to an orthonormal r_target-frame."""
    rng = np.random.default_rng(seed)
    m, nv, r0 = Q0.shape
    if r0 == r_target:
        return Q0.copy()
    dtype = np.float64 if real else np.complex128
    Q = np.zeros((m, nv, r_target), dtype=dtype)
    Q[:, :, :r0] = Q0
    for i in range(m):
        G = rng.normal(size=(nv, r_target - r0))
        if not real:
            G = G + 1j * rng.normal(size=(nv, r_target - r0))
        # orthogonalise G against existing columns and itself
        G = G - Q[i, :, :r0] @ (Q[i, :, :r0].conj().T @ G)
        # modified Gram-Schmidt
        cols = []
        for c in range(r_target - r0):
            v = G[:, c].copy()
            for u in cols:
                v = v - u * np.vdot(u, v)
            nrm = np.linalg.norm(v)
            if nrm < 1e-8:
                v = rng.normal(size=nv)
                if not real:
                    v = v + 1j * rng.normal(size=nv)
                for u in cols:
                    v = v - u * np.vdot(u, v)
                nrm = np.linalg.norm(v)
            cols.append(v / nrm)
        Q[i, :, r0:] = np.stack(cols, axis=1)
    return Q


def seed_pad_prior(rvar, r_target=7, real=False, pad_lam=1e-3, seed=0):
    """Pad a prior W01 rank-one frame of rank rvar to rank r_target."""
    path = os.path.join(R1_W01, "r%02d_best.npz" % rvar)
    z = np.load(path)
    Q0 = z["Q"]
    lam0 = np.asarray(z["lam"], dtype=np.float64)
    if real and np.iscomplexobj(Q0) and np.max(np.abs(Q0.imag)) > 1e-10:
        # real mode requires a real seed; use the real part then polarise
        Qr = _complete_isometry(np.real(Q0).astype(np.float64), r_target, True, seed)
        lam = np.concatenate([lam0, np.full(r_target - len(lam0), pad_lam)])
        return _finish(Qr, lam, True)
    Q = _complete_isometry(np.asarray(Q0, dtype=np.complex128), r_target, real, seed)
    lam = np.concatenate([np.abs(lam0),
                          np.full(max(0, r_target - len(lam0)), pad_lam)])
    lam = lam / np.linalg.norm(lam)
    return Q, lam


def seed_from_general_povm(path, r_target=7, real=None, pad_lam=5e-3, seed=0):
    """Leading-eigenvector rank-one compression of a prior general-POVM array."""
    z = np.load(path)
    A = z["A"]
    lam = np.asarray(z["lam"], dtype=np.float64)
    r = A.shape[-1]
    if real is None:
        real = not np.iscomplexobj(A)
    rho_half = np.sqrt(np.maximum(lam, 0.0))
    beta = A * (rho_half[None, None, :, None] * rho_half[None, None, None, :])
    beta = 0.5 * (beta + np.swapaxes(beta.conj(), -1, -2))
    Wraw = np.zeros((MESSAGES, NV, r), dtype=np.complex128)
    for i in range(MESSAGES):
        for u in range(NV):
            ev, V = np.linalg.eigh(beta[i, u])
            k = int(np.argmax(ev))
            val = max(float(ev[k]), 0.0)
            Wraw[i, u, :] = np.sqrt(val) * V[:, k]
    # per-message polar frame
    Qr = np.zeros((MESSAGES, NV, r), dtype=np.complex128)
    for i in range(MESSAGES):
        q, _, _ = polar_q(Wraw[i][None], False)
        Qr[i] = q[0]
    # estimate lam from leading eigh of the raw frame (per message average)
    rho_avg = np.zeros((r, r), dtype=np.complex128)
    for i in range(MESSAGES):
        rho_avg += Wraw[i].T @ Wraw[i].conj()
    rho_avg /= MESSAGES
    ev = np.linalg.eigvalsh(0.5 * (rho_avg + rho_avg.conj().T))
    lam_est = np.sqrt(np.maximum(np.sort(ev)[::-1], 0.0))[:r]
    lam_r = np.concatenate([lam_est, np.full(max(0, r_target - r), pad_lam)])
    Q = _complete_isometry(Qr.astype(np.float64 if real else np.complex128),
                           r_target, real, seed)
    if real:
        Q = np.real(Q).astype(np.float64)
    return _finish(Q, lam_r / np.linalg.norm(lam_r), real)


def seed_random(r=7, real=False, seed=0, lam_mode="uniform", cond=None):
    rng = np.random.default_rng(seed)
    if real:
        A = rng.normal(size=(MESSAGES, NV, r))
    else:
        A = rng.normal(size=(MESSAGES, NV, r)) + 1j * rng.normal(size=(MESSAGES, NV, r))
    if lam_mode == "uniform":
        lam = np.ones(r) / np.sqrt(r)
    elif lam_mode == "random":
        lam = rng.random(r) + 0.05
    elif lam_mode == "decay":
        lam = np.exp(-0.5 * np.arange(r) / max(1, r - 1))
    elif lam_mode == "rank_k":
        k = int(cond) if cond is not None else max(1, r - 1)
        lam = np.full(r, 1e-3)
        lam[:k] = 1.0
    else:
        lam = np.ones(r) / np.sqrt(r)
    Q, lam = _finish(A, lam, real)
    return Q, lam
