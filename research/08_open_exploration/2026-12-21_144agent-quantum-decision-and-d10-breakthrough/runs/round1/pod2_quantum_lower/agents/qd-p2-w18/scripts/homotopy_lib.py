#!/usr/bin/env python3
"""Homotopy / continuation / penalty-annealing library for m=11 ensembles on C7^2.

Agent qd-p2-w18 (Pod 2, Round 1).

We use the exact-sum block-frame (Stiefel) parametrisation of a general PSD
beta ensemble at local dimension d (ambient Hilbert dimension = rank rho = d):

    Q_i is (NV*K) x d with blocks Q_i^u (K x d),  Q_i^* Q_i = I_d
    A_i^u = (Q_i^u)^* Q_i^u  >= 0,   sum_u A_i^u = I_d
    rho = diag(lam),  lam = softmax(theta) on the simplex
    beta_i^u = rho^{1/2} A_i^u rho^{1/2} = D^{1/2} A_i^u D^{1/2}
    sum_u beta_i^u = rho,  beta_i^u >= 0.

For a symmetric non-negative weight matrix Mw (NV x NV):
    F_w(Q,theta) = 2 sum_{i<j} sum_{u,v} Mw[u,v] Tr(beta_i^u beta_j^v)
                 = sum_{i != j} sum_{u,v} Mw[u,v] Tr(D A_i^u D A_j^v) >= 0.
F_w = 0 iff beta_i^u beta_j^v = 0 for all weighted pairs (since all terms
Tr(XY)>=0 for PSD X,Y).  With Mw = I (diagonal only) the trivial partition
ensembles below are exact feasible points (F_w = 0).  The full graph C7^2
uses Mw = M (c7sq.M, includes the diagonal).

K=1 is the rank-one-per-site frame ansatz; K=d is complete for general PSD
beta at Schmidt rank d.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
OUT_DIR = AGENT_DIR / "outputs"
LOG_DIR = OUT_DIR / "logs"
TRAJ_DIR = OUT_DIR / "trajectories"
ARRAY_DIR = OUT_DIR / "arrays"

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
PRIOR_COMMON = (
    ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
    / "runs/round2/pod4_lower_round2/common"
)
if str(PRIOR_COMMON) not in sys.path:
    sys.path.insert(0, str(PRIOR_COMMON))
import c7sq  # noqa: E402

NV = c7sq.NV  # 49
M = np.asarray(c7sq.M, dtype=np.float64)
assert M.shape == (NV, NV)
IDENT = np.eye(NV)
OFF = M - IDENT  # 196 unordered edges -> 392 ordered off-diagonal pairs
assert int(OFF.sum()) == 392
# ordered confusable pairs (u,v)
CONF_U, CONF_V = np.where(M > 0)
assert len(CONF_U) == NV * 9
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
assert len(EDGES) == 196


def ensure_dirs():
    for d in (OUT_DIR, LOG_DIR, TRAJ_DIR, ARRAY_DIR):
        d.mkdir(parents=True, exist_ok=True)


# ----------------------------------------------------------------------------
# small numeric helpers
# ----------------------------------------------------------------------------
def softmax(theta):
    th = np.asarray(theta, dtype=np.float64)
    th = th - np.max(th)
    e = np.exp(th)
    return e / e.sum()


def dsoftmax(theta, dlam):
    lam = softmax(theta)
    return lam * (dlam - float(np.dot(lam, dlam)))


def herm_err(X):
    return float(np.max(np.abs(X - X.conj().T))) if X.size else 0.0


def min_herm_eig(X):
    H = 0.5 * (X + X.conj().T)
    return float(np.min(np.linalg.eigvalsh(H)))


def mask_from_w(w):
    """Mw = I + w*OFF for scalar w (diagonal always weight 1)."""
    return IDENT + float(w) * OFF


def weighted_mask_diag(w_diag, w_off):
    return float(w_diag) * IDENT + float(w_off) * OFF


# ----------------------------------------------------------------------------
# block-frame objective / gradient
# ----------------------------------------------------------------------------
def block_A(Q):
    """A_i^u = (Q_i^u)^* Q_i^u ; Q shape (m,NV,K,d)."""
    return np.einsum("muka,mukb->muab", Q.conj(), Q, optimize=True)


def objective_grad(Q, theta, Mw, need_grad=True):
    """F_w and its gradients.

    Returns F, G_Q (same shape as Q, Euclidean Wirtinger gradient in the
    convention dF = 2 Re Tr(G_Q^* dQ) per entry), g_theta, diag.
    """
    Q = np.asarray(Q, dtype=np.complex128)
    m, nv, K, d = Q.shape
    lam = softmax(theta)
    A = block_A(Q)  # (m,nv,d,d)
    # C_i^u = D A_i^u D
    C = A * lam[None, None, :, None] * lam[None, None, None, :]
    # contraction over vertices with the mask: T[j,u] = sum_v Mw[u,v] A[j,v]
    Af = A.transpose(1, 0, 2, 3).reshape(nv, m * d * d)
    Tf = (Mw @ Af).reshape(nv, m, d, d).transpose(1, 0, 2, 3)
    sumAC = Tf.sum(axis=0)[None, :, :, :] - Tf  # (m,nv,d,d)
    F = float(np.real(np.einsum("miab,miba->", C, sumAC)))
    diag = {
        "F_weighted": F,
        "lam": lam,
        "A": A,
        "min_eig_A": min(min_herm_eig(A[i, u]) for i in range(m) for u in range(nv)),
    }
    if not need_grad:
        return F, None, None, diag

    # grad wrt A_i^u: 2 * D (sum_{j!=i} Mw@A_j)^u D
    G_A = 2.0 * sumAC * lam[None, None, :, None] * lam[None, None, None, :]
    # chain A_i^u = Q_i^{u*} Q_i^u.  Candidate: G_Q = Q @ G_A (validated by FD)
    G_Q = np.matmul(Q, G_A)
    # gradient wrt lam: dF/dlam_c = 2 sum_{i!=j,u,v} Mw Re (A_i^u D A_j^v)_{cc}
    # = 2 sum_i sum_u Re (A_i^u D (sum_{j!=i} Mw@A_j)^u)_{cc}
    ADsum = np.matmul(A * lam[None, None, None, :], sumAC)  # A_i D sumAC
    dlam = 2.0 * np.real(np.einsum("miaa->a", ADsum))
    g_theta = dsoftmax(theta, dlam)
    diag["dlam"] = dlam
    return F, G_Q, g_theta, diag


def objective_grad_sq(Q, theta, Mw, need_grad=True):
    """Squared-Frobenius cross penalty
        G_w = 2 sum_{i<j} sum_{u,v} Mw[u,v] ||beta_i^u beta_j^v||_F^2
            = sum_{i != j} sum_{u,v} Mw[u,v] Tr(D At_i D At_j),
        At_i^u = A_i^u D A_i^u = beta_i^{u2} in A-coordinates.
    G_w >= 0 and G_w = 0 iff beta_i^u beta_j^v = 0 on weighted pairs.
    """
    Q = np.asarray(Q, dtype=np.complex128)
    m, nv, K, d = Q.shape
    lam = softmax(theta)
    A = block_A(Q)
    AD = A * lam[None, None, None, :]          # A D
    At = np.matmul(AD, A)                      # A D A
    Ct = At * lam[None, None, :, None] * lam[None, None, None, :]  # D At D
    Af = At.transpose(1, 0, 2, 3).reshape(nv, m * d * d)
    Tf = (Mw @ Af).reshape(nv, m, d, d).transpose(1, 0, 2, 3)
    sumT = Tf.sum(axis=0)[None, :, :, :] - Tf  # sum_{j!=i} Mw@At_j
    G = float(np.real(np.einsum("miab,miba->", Ct, sumT)))
    diag = {"G_weighted": G, "lam": lam, "A": A, "At": At,
            "min_eig_A": min(min_herm_eig(A[i, u]) for i in range(m) for u in range(nv))}
    if not need_grad:
        return G, None, None, diag
    # gradient wrt At_i: 2 D sumT_i D
    G_X = 2.0 * sumT * lam[None, None, :, None] * lam[None, None, None, :]
    # chain At = A D A: H_A = D A G_X + G_X A D
    H_A = (np.matmul(A * lam[None, None, :, None], G_X)
           + np.matmul(G_X, A * lam[None, None, None, :]))
    G_Q = np.matmul(Q, H_A)
    # lam gradient: outer + inner
    ADt = At * lam[None, None, None, :]        # At D
    outer = np.matmul(ADt, sumT)               # (At D) sumT
    dlam_outer = 2.0 * np.real(np.einsum("miaa->a", outer))
    AG = np.matmul(A, G_X)
    AGA = np.matmul(AG, A)
    dlam_inner = np.real(np.einsum("miaa->a", AGA))
    dlam = dlam_outer + dlam_inner
    g_theta = dsoftmax(theta, dlam)
    diag["dlam"] = dlam
    return G, G_Q, g_theta, diag


# ----------------------------------------------------------------------------
# Stiefel geometry
# ----------------------------------------------------------------------------
def stiefel_project(Q, G):
    """Tangent projection at Q (blocks (m,NV,K,d) viewed as (m,NV*K,d))."""
    m, nv, K, d = Q.shape
    Qf = Q.reshape(m, nv * K, d)
    Gf = G.reshape(m, nv * K, d)
    A = np.einsum("mki,mkj->mij", Qf.conj(), Gf)  # Q^* G
    Her = 0.5 * (A + A.conj().swapaxes(1, 2))
    Gt = Gf - Qf @ Her
    return Gt.reshape(m, nv, K, d)


def polar_retract(Z):
    """Polar retraction onto V^*V=I for Z (m,NV*K,d) -> same shape."""
    U, s, Vh = np.linalg.svd(Z, full_matrices=False)
    return U @ Vh


def stiefel_violation(Q):
    m, nv, K, d = Q.shape
    Qf = Q.reshape(m, nv * K, d)
    G = np.einsum("mki,mkj->mij", Qf.conj(), Qf)
    return float(np.max(np.abs(G - np.eye(d)[None])))


# ----------------------------------------------------------------------------
# exact feasible initial ensembles on the empty graph (diagonal-only mask)
# ----------------------------------------------------------------------------
def balanced_groups(vertices, m, rng=None):
    """Split `vertices` into m nonempty groups, sizes as balanced as possible."""
    verts = list(vertices)
    if rng is not None:
        rng.shuffle(verts)
    n = len(verts)
    base = n // m
    rem = n % m
    sizes = [base + (1 if i < rem else 0) for i in range(m)]
    groups = []
    k = 0
    for s in sizes:
        groups.append(verts[k:k + s])
        k += s
    return groups


def init_diagonal(m=11, d=7, K=None, seed=0, mode="same", lam_kind="uniform",
                  theta_value=None, group_seed=None):
    """Exact feasible ensemble for the diagonal-only mask Mw = I.

    For each rho eigen-direction c in 0..d-1 we partition the 49 vertices
    among the m messages (possibly a different partition per c when
    mode='independent').  Set A_i^u = diag(a_i^u(1),...,a_i^u(d)) with
    a_i^u(c) = 1/|S_{c,i}| for u in S_{c,i} else 0.  Then
        sum_u A_i^u = I_d, A_i^u >= 0 diagonal,
        A_i^u D A_j^u = 0 for i != j (diagonal entries at each c have
        disjoint supports across messages), i.e. beta_i^u beta_j^u = 0.
    Q_i^u = diag(sqrt(a_i^u)) (K=d; K>d padded with zeros).
    """
    if K is None:
        K = d
    assert K >= d, "diagonal init needs K >= d"
    rng = np.random.default_rng(seed)
    if mode == "same":
        gseed = seed if group_seed is None else group_seed
        grng = np.random.default_rng(gseed)
        base_groups = balanced_groups(range(NV), m, grng)
        partitions = [base_groups for _ in range(d)]
    elif mode == "independent":
        partitions = [balanced_groups(range(NV), m, rng) for _ in range(d)]
    elif mode == "cyclic":
        partitions = [balanced_groups([(u + c) % NV for u in range(NV)], m, None)
                      for c in range(d)]
    elif mode == "identity_shift":
        # deterministic: direction c uses assignment (u - c) mod ... spread
        partitions = []
        for c in range(d):
            order = list(range(NV))
            order = order[(c * 7) % NV:] + order[:(c * 7) % NV]
            partitions.append(balanced_groups(order, m, None))
    else:
        raise ValueError(mode)
    Q = np.zeros((m, NV, K, d), dtype=np.complex128)
    for c in range(d):
        groups = partitions[c]
        for i in range(m):
            S = groups[i]
            if len(S) == 0:
                continue
            val = 1.0 / len(S)
            for u in S:
                Q[i, u, c, c] = np.sqrt(val)
    if theta_value is not None:
        theta = np.asarray(theta_value, dtype=np.float64)
    elif lam_kind == "uniform":
        theta = np.zeros(d)
    elif lam_kind == "random":
        theta = np.random.default_rng(seed + 918273).normal(scale=0.6, size=d)
        theta -= theta.mean()
    else:
        raise ValueError(lam_kind)
    return Q, theta


def random_unitary(d, rng):
    """Haar-random complex unitary dxd via QR."""
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Qm, R = np.linalg.qr(Z)
    ph = np.diag(R) / np.abs(np.diag(R))
    return Qm * ph[None, :]


def init_rotated(m=11, d=7, K=None, seed=0, lam_kind="uniform",
                 theta_value=None, partition="balanced", real_rot=False):
    """Exact feasible ensemble for the diagonal-only mask, NON-diagonal in rho basis.

    Vertices are split into m private groups G_i (partition).  For message i
    choose a random dxd unitary U_i and split the d basis directions into
    r_i = min(d, |G_i|) nonempty groups.  On the r_i assigned vertices of G_i:
        A_i^u = U_i diag(indicator(group_c)) U_i^* = rotated projector,
    and 0 on the other vertices of G_i.  Then
        sum_u A_i^u = U_i I U_i^* = I_d,
        A_i^u >= 0 projector,  B_i^u = D^{1/2} A_i^u D^{1/2}.
    Since each vertex is active for at most one message, B_i^u B_j^u = 0 for
    i != j at t=0 (diagonal-only mask).  For generic U_i the blocks have
    non-zero off-diagonal coherences in the rho eigenbasis, so this point is
    NOT a critical point of F_w for w > 0 in the coherence directions.
    Q_i^u = A_i^u (K=d: A = Q^* Q since A is a projector) satisfies
    Q_i^* Q_i = sum_u A_i^u = I_d.
    """
    if K is None:
        K = d
    assert K >= d, "rotated init needs K >= d (padded rows for K>d)"
    rng = np.random.default_rng(seed)
    if partition == "balanced":
        groups = balanced_groups(list(range(NV)), m,
                                 np.random.default_rng(seed + 424242))
    elif partition == "cyclic":
        groups = [list(range(i, NV, m)) for i in range(m)]
    else:
        groups = balanced_groups(list(range(NV)), m,
                                 np.random.default_rng(seed + 424242))
    Q = np.zeros((m, NV, K, d), dtype=np.complex128)
    for i in range(m):
        G = groups[i]
        r = min(d, len(G))
        # choose which vertices of G are active
        active = list(G[:r]) if partition == "cyclic" else list(G[:r])
        base = d // r
        rem = d % r
        sizes = [base + (1 if c < rem else 0) for c in range(r)]
        if real_rot:
            Z = rng.normal(size=(d, d)) + 0j
        else:
            Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        U, _ = np.linalg.qr(Z)
        ph = np.diag(_) / np.abs(np.diag(_))
        U = U * ph[None, :]
        c0 = 0
        for c, u in enumerate(active):
            idx = list(range(c0, c0 + sizes[c]))
            c0 += sizes[c]
            # projector onto U e_idx
            P = U[:, idx] @ U[:, idx].conj().T
            Q[i, u, :d, :] = P  # K=d: rows 0..d-1
    if theta_value is not None:
        theta = np.asarray(theta_value, dtype=np.float64)
    elif lam_kind == "uniform":
        theta = np.zeros(d)
    elif lam_kind == "random":
        theta = np.random.default_rng(seed + 918273).normal(scale=0.6, size=d)
        theta -= theta.mean()
    else:
        raise ValueError(lam_kind)
    return Q, theta


# ----------------------------------------------------------------------------
# packing, independent residual audit
# ----------------------------------------------------------------------------
def pack_ensemble(Q, theta):
    """Return (rho, betas) from Q, theta."""
    lam = softmax(theta)
    A = block_A(Q)
    sq = np.sqrt(lam)
    betas = A * sq[None, None, :, None] * sq[None, None, None, :]
    rho = np.diag(lam.astype(np.complex128))
    return rho, betas.astype(np.complex128)


def audit(Q, theta, tol=1e-12, full=True):
    """Independent residual audit with c7sq.verify_ensemble plus Fo_trace."""
    rho, betas = pack_ensemble(Q, theta)
    if full:
        out = c7sq.verify_ensemble(rho, betas, tol=tol)
    else:
        out = {"residual_metric": None}
    # unweighted Fo_trace = 2 sum_{i<j,u~v} Tr(beta_i^u beta_j^v)
    lam = softmax(theta)
    A = block_A(Q)
    C = A * lam[None, None, :, None] * lam[None, None, None, :]
    AC = np.einsum("uv,jvab->juab", M, A, optimize=True)
    sumAC = AC.sum(axis=0)[None] - AC
    Fo_trace = float(np.real(np.einsum("miab,miba->", C, sumAC)))
    out["Fo_trace"] = Fo_trace
    out["lam"] = [float(x) for x in lam]
    out["sum_residual"] = out.get("sum_residual", None)
    out["cross_product_fro_max"] = out.get("cross_product_fro_max", None)
    return out


def save_solution(prefix, Q, theta, meta=None, save_betas=True):
    """Save Q/theta and packed rho/betas .npz + manifest in outputs/arrays."""
    ensure_dirs()
    rho, betas = pack_ensemble(Q, theta)
    z = {"Q": Q, "theta": np.asarray(theta, dtype=np.float64),
         "rho": rho, "betas": betas}
    npz = ARRAY_DIR / (prefix + ".npz")
    np.savez(npz, **z)
    raw = npz.read_bytes()
    man = {
        "npz": str(npz.name),
        "sha256_npz": hashlib.sha256(raw).hexdigest(),
        "Q": c7sq.hash_array(Q),
        "theta": c7sq.hash_array(np.asarray(theta, dtype=np.float64)),
        "rho": c7sq.hash_array(rho),
        "betas": c7sq.hash_array(betas),
        "meta": meta or {},
    }
    mpath = ARRAY_DIR / (prefix + ".manifest.json")
    mpath.write_text(json.dumps(man, indent=2))
    return man


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    def default(o):
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        return str(o)

    path.write_text(json.dumps(obj, indent=2, default=default))


# ----------------------------------------------------------------------------
# Adam stage on the product of Stiefel manifolds x simplex
# ----------------------------------------------------------------------------
def adam_stage(Q0, theta0, Mw, steps=100, lr=0.02, lr_final=None,
               beta1=0.9, beta2=0.999, eps=1e-12, freeze_theta=False,
               log_every=0, verbose=False, eval_audit_every=0,
               audit_tol=1e-12, kind="fo"):
    """Adam with Riemannian tangent projection + polar retraction."""
    Q = Q0.copy()
    theta = np.asarray(theta0, dtype=np.float64).copy()
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    mth = np.zeros_like(theta)
    vth = np.zeros_like(theta)
    best = {"F": float("inf"), "Q": Q.copy(), "theta": theta.copy()}
    hist = []
    t0 = time.time()
    last_F = None
    for t in range(1, steps + 1):
        frac = (t - 1) / max(steps - 1, 1)
        if lr_final is None:
            cur_lr = lr
        elif lr > 0 and lr_final > 0:
            cur_lr = lr * (lr_final / lr) ** frac
        else:
            cur_lr = lr * (1 - frac) + lr_final * frac
        if kind == "sq":
            F, GQ, gth, diag = objective_grad_sq(Q, theta, Mw, need_grad=True)
        else:
            F, GQ, gth, diag = objective_grad(Q, theta, Mw, need_grad=True)
        last_F = F
        if F < best["F"]:
            best = {"F": float(F), "Q": Q.copy(), "theta": theta.copy()}
        if t == 1 or t % max(log_every, 1) == 0 or t == steps:
            rec = {"t": int(t), "F_weighted": float(F),
                   "lam": [float(x) for x in diag["lam"]],
                   "min_eig_A": float(diag["min_eig_A"]),
                   "lr": float(cur_lr)}
            if eval_audit_every and (t == 1 or t % eval_audit_every == 0 or t == steps):
                au = audit(Q, theta, tol=audit_tol)
                rec["audit"] = {k: au.get(k) for k in
                                ("sum_residual", "cross_product_fro_max",
                                 "Fo_trace", "residual_metric", "min_eig_beta",
                                 "min_eig_rho", "feasible_numeric_1e-12")}
            hist.append(rec)
            if verbose and log_every and (t == 1 or t % log_every == 0 or t == steps):
                msg = f"    [adam] t={t} Fw={F:.6e} lam={np.round(diag['lam'],4)} lr={cur_lr:.2e}"
                if "audit" in rec:
                    msg += (f" cross={rec['audit']['cross_product_fro_max']:.4e}"
                            f" sum={rec['audit']['sum_residual']:.2e}")
                print(msg, flush=True)
        Gt = stiefel_project(Q, GQ)
        mQ = beta1 * mQ + (1 - beta1) * Gt
        vQ = beta2 * vQ + (1 - beta2) * (np.abs(Gt) ** 2)
        Qupd = Q - cur_lr * (mQ / (1 - beta1 ** t)) / (np.sqrt(vQ / (1 - beta2 ** t)) + eps)
        m, nv, K, d = Q.shape
        Q = polar_retract(Qupd.reshape(m, nv * K, d)).reshape(m, nv, K, d)
        if not freeze_theta:
            mth = beta1 * mth + (1 - beta1) * gth
            vth = beta2 * vth + (1 - beta2) * (gth ** 2)
            theta = theta - cur_lr * (mth / (1 - beta1 ** t)) / (
                np.sqrt(vth / (1 - beta2 ** t)) + eps)
    # final evaluation at the returned point (not necessarily the best; report both)
    if kind == "sq":
        F_end, _, _, diag_end = objective_grad_sq(Q, theta, Mw, need_grad=False)
    else:
        F_end, _, _, diag_end = objective_grad(Q, theta, Mw, need_grad=False)
    return {
        "Q": Q, "theta": theta, "F_end": float(F_end),
        "F_best": float(best["F"]),
        "Q_best": best["Q"], "theta_best": best["theta"],
        "lam_end": [float(x) for x in diag_end["lam"]],
        "history": hist,
        "elapsed_sec": float(time.time() - t0),
        "n_steps": int(steps),
        "lr": float(lr), "lr_final": (None if lr_final is None else float(lr_final)),
    }
