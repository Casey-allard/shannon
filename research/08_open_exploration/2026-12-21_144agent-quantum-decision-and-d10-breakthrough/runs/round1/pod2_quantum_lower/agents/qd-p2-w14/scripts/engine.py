#!/usr/bin/env python3
"""Engine for general PSD beta ensembles on C7^2 at matrix rank d=7,8.

Parametrisation (exact general block-frame / factor-rank form):
    W_i = Q_i diag(lam),  Q_i in C^{(49*K) x d},  Q_i^* Q_i = I_d,
    rho = diag(lam^2),  ||lam||_2 = 1  (so Tr rho = 1),
    beta_i^u = sum_{k=1}^K w_{i,u,k} w_{i,u,k}^*  (rank <= K per site),
    MK = M kron ones(K,K),
    Fo = 2 sum_{i<j} || MK o (W_i W_j^*) ||_F^2
       = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v).

K=1 is the rank-one-per-site frame ansatz; K=d represents every general PSD
beta ensemble with d x d matrices.  The objective, gradient and Stiefel
retraction are those of the validated prior factor_engine.py (copied read-only
as factor_engine_ref.py), independently checked in calibrate_engine.py.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c7sq  # noqa: E402
import factor_engine_ref as fe  # noqa: E402

M = fe.M
NV = fe.NV
M_MSG = 11

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
R1L = (ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
       "runs/round1/pod4_quantum_alpha/lower/agents")

# fixed maximum independent set of C7 strong-product C7 (size 10)
INDEP = [0, 2, 12, 15, 17, 26, 29, 31, 41, 46]
assert len(INDEP) == 10
for _a in range(10):
    for _b in range(_a + 1, 10):
        assert not c7sq.confusable(c7sq.VERT[INDEP[_a]], c7sq.VERT[INDEP[_b]])


# ---------------------------------------------------------------------------
# frame <-> betas <-> metrics
# ---------------------------------------------------------------------------
def frame_to_ensemble(Q, lam):
    """Q (m,49,K,d), lam (d,) -> rho (d,d), betas (m,49,d,d), Y (m,49,d,K)."""
    Q = np.asarray(Q, dtype=np.complex128)
    lam = np.asarray(lam, dtype=np.float64)
    return fe.ensemble_from_Q(Q, lam)


def fast_residuals(rho, betas):
    """Vectorised copy of c7sq.verify_ensemble's sum/cross residual metrics."""
    m, nv, r, _ = betas.shape
    sum_res = 0.0
    for i in range(m):
        sum_res = max(sum_res, float(np.max(np.abs(betas[i].sum(axis=0) - rho))))
    # ordered confusable pairs via the 9 shifts
    worst = 0.0
    for (d1, d2) in [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 0), (0, 1), (1, -1), (1, 0), (1, 1)]:
        idx = np.array([c7sq.VERT.index(((a + d1) % 7, (b + d2) % 7))
                        for (a, b) in c7sq.VERT])
        Bs = betas[:, idx]                      # (m,49,r,r): beta_j^{v}
        for i in range(m):
            for j in range(i + 1, m):
                P = betas[i] @ Bs[j]            # (49,r,r)
                worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
    return {"sum_residual": float(sum_res), "cross_product_fro_max": float(worst)}


def full_metrics(rho, betas, check_c7sq=False):
    out = {
        "rho_trace_re": float(np.trace(rho).real),
        "rho_trace_abs_err": float(abs(np.trace(rho) - 1.0)),
        "sum_residual": 0.0,
        "cross_product_fro_max": 0.0,
    }
    # min eigenvalues over Hermitian parts
    def min_eig(x):
        h = 0.5 * (x + x.conj().T)
        return float(np.min(np.linalg.eigvalsh(h)))
    out["min_eig_rho"] = min_eig(rho)
    out["min_eig_beta"] = min(min_eig(betas[i, u]) for i in range(betas.shape[0])
                              for u in range(NV))
    fr = fast_residuals(rho, betas)
    out.update(fr)
    out["residual_metric"] = max(out["sum_residual"], out["cross_product_fro_max"])
    out["feasible_numeric_1e-12"] = bool(
        out["min_eig_rho"] >= -1e-12 and out["min_eig_beta"] >= -1e-12
        and out["residual_metric"] <= 1e-12)
    if check_c7sq:
        v = c7sq.verify_ensemble(rho, betas)
        out["c7sq_residual_metric"] = v["residual_metric"]
        out["c7sq_cross_product_fro_max"] = v["cross_product_fro_max"]
        out["c7sq_sum_residual"] = v["sum_residual"]
        out["c7sq_min_eig_beta"] = v["min_eig_beta"]
        out["c7sq_feasible_numeric_1e-12"] = v["feasible_numeric_1e-12"]
    return out


# ---------------------------------------------------------------------------
# initialisation
# ---------------------------------------------------------------------------
def random_frame(s, d, seed, real=False, lam_kind="uniform"):
    rng = np.random.default_rng(seed)
    if real:
        Z = rng.normal(size=(M_MSG, NV * s, d)) + 0j
    else:
        Z = rng.normal(size=(M_MSG, NV * s, d)) + 1j * rng.normal(size=(M_MSG, NV * s, d))
    U, sv, Vh = np.linalg.svd(Z, full_matrices=False)
    Q = U @ Vh
    if lam_kind == "uniform":
        lam = np.ones(d) / np.sqrt(d)
    else:
        z = rng.normal(size=d)
        lam = np.exp(0.25 * z)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    return Q.reshape(M_MSG, NV, s, d), lam


def m10_warm_frame(s, d, seed=0):
    """Classical m=10 rank-one-per-outcome code embedded in K=s block frame,
    plus a random 11th message; rho = diagonal with lam uniform."""
    rng = np.random.default_rng(seed)
    Q = np.zeros((M_MSG, NV, s, d), dtype=np.complex128)
    for i in range(10):
        for j in range(d):
            u = INDEP[(i + j) % 10]
            Q[i, u, 0, j] = 1.0
    Z = rng.normal(size=(NV * s, d)) + 1j * rng.normal(size=(NV * s, d))
    U, sv, Vh = np.linalg.svd(Z, full_matrices=False)
    Q[10] = (U @ Vh).reshape(NV, s, d)
    lam = np.ones(d) / np.sqrt(d)
    if s > 1:
        # small random amplitude in the extra factor rows so they receive gradient
        noise = 1e-3 * (rng.normal(size=(M_MSG, NV, s, d)) +
                        1j * rng.normal(size=(M_MSG, NV, s, d)))
        noise[:, :, 0, :] = 0.0
        Q11 = np.zeros((M_MSG, NV, s, d), dtype=np.complex128)
        Q = fe.orthonormalize_batch((Q + noise).reshape(M_MSG, NV * s, d)).reshape(M_MSG, NV, s, d)
    return Q, lam


def load_prior_candidates(d):
    """Return dict tag -> (rho, betas) for prior r=d near-candidates (read-only)."""
    out = {}
    # block-frame/general arrays carrying betas
    for kind in ("K1", "K4", "K7" if d == 7 else "K8"):
        for init in ("random", "warm"):
            g = sorted((R1L / "lq-p4l-w11/outputs/arrays").glob(
                f"blockframe_r{d}_{kind}_{init}_seed*.npz"))
            for p in g:
                with np.load(p, allow_pickle=True) as z:
                    out[f"w11_r{d}_{kind}_{init}"] = (
                        np.asarray(z["rho"], dtype=np.complex128),
                        np.asarray(z["betas"], dtype=np.complex128))
    # W01 best frames (Q, lam, W, rho)
    for p in [R1L / "lq-p4l-w01/outputs/best_frames" / f"r{d:02d}_best.npz",
              R1L / "lq-p4l-w01/outputs/best_frames" / f"r{d:02d}_probe.npz"]:
        if p.exists():
            with np.load(p, allow_pickle=True) as z:
                if "betas" in z.files:
                    out[f"w01_r{d}_{p.stem}"] = (np.asarray(z["rho"], complex),
                                                 np.asarray(z["betas"], complex))
                else:
                    W = np.asarray(z["W"], dtype=np.complex128)
                    rho, beta = c7sq.frame_to_betas(W)
                    out[f"w01_r{d}_{p.stem}"] = (rho, beta)
    # W08 K=1 frames
    for p in sorted((R1L / "lq-p4l-w08/outputs/best_arrays").glob(f"best_r{d}_*.npz")):
        with np.load(p, allow_pickle=True) as z:
            W = np.asarray(z["W"], dtype=np.complex128)
            rho, beta = c7sq.frame_to_betas(W)
            out[f"w08_r{d}_{p.stem.replace('best_r' + str(d) + '_', '')}"] = (rho, beta)
    if d == 8:
        for tag, rel in [("w02_r8_K1", "lq-p4l-w02/outputs/block_frame/r8_K1_random_s0_best.npz"),
                         ("w02_r8_K8", "lq-p4l-w02/outputs/block_frame/r8_K8_random_s0_best.npz")]:
            p = R1L / rel
            if p.exists():
                with np.load(p, allow_pickle=True) as z:
                    out[tag] = (np.asarray(z["rho"], dtype=np.complex128),
                                np.asarray(z["betas"], dtype=np.complex128))
    return out


def factor_frame_from_betas(rho, betas, s):
    """Project PSD beta ensemble to factor-rank-s frame-exact (Q,lam).

    Y_i^u = top-s eigenvectors*sqrt(eigs) of beta_i^u, W_i = W_from_Y(Y),
    then polar projection + averaged rho gives exact-sum Q_i^*Q_i=I_d.
    """
    d = betas.shape[2]
    Y = fe.factor_betas_to_Y(np.asarray(betas, dtype=np.complex128), d, s)
    W = fe.W_from_Y(Y)
    Q, lam = fe.frame_project(W)
    return Q, np.asarray(lam, dtype=np.float64)


# ---------------------------------------------------------------------------
# optimisers
# ---------------------------------------------------------------------------
def adam_run(Q0, lam0, steps=800, lr=0.01, min_lr_ratio=0.01, lr_decay="cosine",
             track_every=0, beta1=0.9, beta2=0.999, eps=1e-12):
    """Adam on (Stiefel)^m x positive sphere with CONSISTENT best tracking.

    (factor_engine_ref.adam_run_fast records the Fo of the pre-update point
    together with the post-update Q/lam; here the objective is recomputed at
    the new point, so best_Fo always belongs to the returned Q,lam.)
    """
    Q = np.asarray(Q0, dtype=np.complex128).copy()
    lam = np.asarray(lam0, dtype=np.float64).copy()
    mQ = np.zeros_like(Q)
    vQ = np.zeros_like(Q)
    ml = np.zeros_like(lam)
    vl = np.zeros_like(lam)
    Fo, GQ, gl = fe.objective_grad_fast(Q, lam, need_grad=True)
    hist = []
    traj = []
    best = (float(Fo), Q.copy(), lam.copy())
    for t in range(1, steps + 1):
        if lr_decay == "cosine":
            lr_t = lr * (min_lr_ratio + (1 - min_lr_ratio) * 0.5 *
                         (1 + np.cos(np.pi * (t - 1) / steps)))
        else:
            lr_t = lr
        mQ = beta1 * mQ + (1 - beta1) * GQ
        vQ = beta2 * vQ + (1 - beta2) * (np.abs(GQ) ** 2)
        mhat = mQ / (1 - beta1 ** t)
        vhat = vQ / (1 - beta2 ** t)
        Q = fe.orthonormalize_batch_fast(Q - lr_t * mhat / (np.sqrt(vhat) + eps))
        ml = beta1 * ml + (1 - beta1) * gl
        vl = beta2 * vl + (1 - beta2) * (gl ** 2)
        mhat_l = ml / (1 - beta1 ** t)
        vhat_l = vl / (1 - beta2 ** t)
        lam = lam - lr_t * mhat_l / (np.sqrt(vhat_l) + eps)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
        Fo, GQ, gl = fe.objective_grad_fast(Q, lam, need_grad=True)
        hist.append(float(Fo))
        if Fo < best[0]:
            best = (float(Fo), Q.copy(), lam.copy())
        if track_every and t % track_every == 0:
            traj.append((t, float(Fo)))
    return {"best_Fo": float(best[0]), "Q": best[1], "lam": best[2],
            "final_Fo": float(hist[-1]) if hist else float("nan"),
            "history": hist, "traj": traj, "final_Q": Q, "final_lam": lam}


def gd_polish(Q, lam, iters=150, alpha0=None, verbose=False):
    """Riemannian projected-gradient descent with Armijo backtracking on the
    product (Stiefel)^m x positive-sphere.  Returns best (Fo,Q,lam)."""
    Q = np.asarray(Q, dtype=np.complex128).copy()
    lam = np.asarray(lam, dtype=np.float64).copy()
    lam = np.maximum(lam, 1e-15)
    lam /= np.sqrt(np.sum(lam ** 2))
    Fo, GQ, gl = fe.objective_grad_fast(Q, lam)
    if alpha0 is None:
        gn = np.sqrt(np.sum(np.abs(GQ) ** 2) + np.sum(gl ** 2))
        alpha = min(0.05, 1.0 / max(gn, 1e-12) * 0.1)
    else:
        alpha = alpha0
    hist = [(0, float(Fo))]
    best = (float(Fo), Q.copy(), lam.copy())
    for t in range(1, iters + 1):
        # project gl off the radial direction (sphere ||lam||=1)
        gl_t = gl - np.sum(gl * lam) * lam
        gnorm2 = float(np.sum(np.abs(GQ) ** 2) + np.sum(gl_t ** 2))
        if gnorm2 < 1e-30:
            break
        accepted = False
        for _ in range(40):
            Qn = fe.orthonormalize_batch_fast(Q - alpha * GQ)
            ln = np.maximum(lam - alpha * gl_t, 1e-300)
            ln = ln / np.sqrt(np.sum(ln ** 2))
            Fn, Gn, gln = fe.objective_grad_fast(Qn, ln)
            if Fn <= Fo - 1e-4 * alpha * gnorm2:
                Q, lam, Fo, GQ, gl = Qn, ln, Fn, Gn, gln
                alpha *= 1.5
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            break
        hist.append((t, float(Fo)))
        if Fo < best[0]:
            best = (float(Fo), Q.copy(), lam.copy())
        if gnorm2 < 1e-26:
            break
    return {"best_Fo": float(best[0]), "Q": best[1], "lam": best[2],
            "iters": len(hist) - 1, "hist": hist}


def embed_frame_to_more_factors(Q_old, s_old, s_new, d, seed, noise=1e-3):
    """Continue a K=s_old frame to K=s_new by zero-padding + small noise,
    then orthonormalising.  Old rows keep their layout."""
    Q_old = np.asarray(Q_old, dtype=np.complex128)
    Q = np.zeros((M_MSG, NV, s_new, d), dtype=np.complex128)
    Q[:, :, :s_old, :] = Q_old
    rng = np.random.default_rng(seed)
    noise_arr = noise * (rng.normal(size=(M_MSG, NV, s_new - s_old, d)) +
                         1j * rng.normal(size=(M_MSG, NV, s_new - s_old, d)))
    Q[:, :, s_old:, :] = noise_arr
    Q = fe.orthonormalize_batch(Q.reshape(M_MSG, NV * s_new, d)).reshape(M_MSG, NV, s_new, d)
    return Q
