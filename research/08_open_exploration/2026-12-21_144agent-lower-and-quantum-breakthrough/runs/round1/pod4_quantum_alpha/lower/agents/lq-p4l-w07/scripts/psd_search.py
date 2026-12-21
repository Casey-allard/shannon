#!/usr/bin/env python3
"""W07 prong 2: general PSD beta_i^u (rank s>1 per site) search at r=9..12.

Equivalent operator form (lead notes_exact_constraints.md sec.2):
    A_i^u >= 0,  sum_u A_i^u = I_r,  rho >= 0, Tr rho = 1,
    A_i^u rho A_j^v = 0  for i != j and u ~ v (confusable, including u=v).
Then beta_i^u := rho^{1/2} A_i^u rho^{1/2} is a general PSD ensemble.

Parametrisation of rank-s POVM effects (s=1 is rank-one per site, s>=2
strictly more general):
    A_i^u = Y_i^u (Y_i^u)^*,   Y_i^u in C^{r x s},
    retraction: Y_i^u <- S_i^{-1/2} Y_i^u with S_i = sum_u Y_i^u (Y_i^u)^*
    (so sum_u A_i^u = I_r holds EXACTLY after every step),
    rho = L L^*,  L in C^{r x r}, Tr(L^* L) = 1 (retracted after every step).

Loss (zero iff feasible):
    F = sum_{i<j} sum_{(u,v) confusable} || A_i^u rho A_j^v ||_F^2
      = sum_{i<j} sum_{(u,v)} Tr(H^* B_i^u H B_j^v),
    H = (Y_i^u)^* rho Y_j^v = (L^* Y_i^u)^* (L^* Y_j^v),
    B_i^u = (Y_i^u)^* Y_i^u   (s x s Gram matrices).
Only s x s batched matrices are needed; analytic gradients via backprop are
finite-difference checked with --check-grad.

Run:
 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
   scripts/psd_search.py --ranks 9-12 --rankA 2 --steps 300 --seeds 1 --workers 3
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import graphutil as gu  # noqa: E402

OUT_DIR = HERE.parent / "outputs"
RNG_BASE = 2026122300

CONF_U = gu.CONF_U
CONF_V = gu.CONF_V
NV = gu.NV

# Confusable ordered pairs decomposed into the 9 torus shifts (king moves).
_VID = {(i, j): i * 7 + j for i in range(7) for j in range(7)}
SHIFTS = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
_SH = len(SHIFTS)
U2 = np.zeros((_SH, NV), dtype=np.int64)
V2 = np.zeros((_SH, NV), dtype=np.int64)
INV2 = np.zeros((_SH, NV), dtype=np.int64)
for _si, (_d1, _d2) in enumerate(SHIFTS):
    for _u in range(NV):
        _a, _b = divmod(_u, 7)
        U2[_si, _u] = _u
        V2[_si, _u] = _VID[((_a + _d1) % 7, (_b + _d2) % 7)]
    for _v in range(NV):
        _a, _b = divmod(_v, 7)
        INV2[_si, _v] = _VID[((_a - _d1) % 7, (_b - _d2) % 7)]
# sanity: union of shifted pairs equals the graphutil confusable ordered pairs
_pair_set = set(zip(U2.reshape(-1).tolist(), V2.reshape(-1).tolist()))
assert _pair_set == set(zip(gu.CONF_U.tolist(), gu.CONF_V.tolist()))
assert len(_pair_set) == NV * 9
_SHAR = np.arange(_SH)[:, None]


# --------------------------------------------------------------------------
# small linear algebra helpers
# --------------------------------------------------------------------------

def inv_sqrt_herm(S, clamp=1e-12):
    """Hermitian inverse square root S^{-1/2} via eigendecomposition."""
    S = 0.5 * (S + S.conj().T)
    ev, U = np.linalg.eigh(S)
    ev = np.maximum(ev, clamp)
    return (U * (1.0 / np.sqrt(ev))[None, :]) @ U.conj().T


def retract_Y(Y, clamp=1e-12):
    """Normalise each message so sum_u Y_i^u (Y_i^u)^* = I_r exactly."""
    out = []
    for Yi in Y:
        S = np.einsum("uab,ucb->ac", Yi, Yi.conj())
        P = inv_sqrt_herm(S, clamp)
        out.append(np.einsum("ab,ubc->uac", P, Yi))
    return out


def normalize_L(L):
    n = math.sqrt(float(np.real(np.sum(L.conj() * L))))
    if n < 1e-300:
        raise ValueError("zero L")
    return L / n


def random_L(r, rng, full_rank=True):
    L = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
    return normalize_L(L)


def random_Y(m, r, s, rng):
    Y = []
    for _ in range(m):
        Yi = (rng.normal(size=(NV, r, s)) + 1j * rng.normal(size=(NV, r, s)))
        Y.append(Yi)
    return retract_Y(Y)


# --------------------------------------------------------------------------
# forward / backward
# --------------------------------------------------------------------------

def loss_and_grad(Y, L, need_grad=True):
    """Loss F and analytic gradients (G_Y list, G_L) on the current manifold.

    Y is assumed normalised (sum_u Y_i^u Y_i^{u*} = I_r); L normalised
    (Tr L^* L = 1).  Gradients are Euclidean ambient gradients for the
    retraction-based descent: Y <- retract(Y - lr*G_Y),
    L <- normalize(L - lr*G_L) with G_L tangent-projected.
    """
    m = len(Y)
    r = L.shape[0]
    s = Y[0].shape[2]
    # B_i^u = Y_i^{u*} Y_i^u  (49,s,s)
    B = [np.einsum("uab,uac->ubc", Yi.conj(), Yi) for Yi in Y]
    # Z_i^u = L^* Y_i^u (49,r,s)
    Z = [np.einsum("ca,ucb->uab", L.conj(), Yi) for Yi in Y]
    G_B = [np.zeros((NV, s, s), dtype=np.complex128) for _ in range(m)]
    G_Z = [np.zeros((NV, r, s), dtype=np.complex128) for _ in range(m)]
    G_L = np.zeros((r, r), dtype=np.complex128)
    F = 0.0
    for i in range(m):
        Zi = Z[i]
        Bi = B[i]
        for j in range(i + 1, m):
            Zj = Z[j]
            # batch dimension (9 shifts, 49 vertices)
            ZI = np.tile(Zi, (9, 1, 1, 1))                # (9,49,r,s)
            ZJ = Zj[V2]                                   # (9,49,r,s)
            BiB = np.tile(Bi, (9, 1, 1, 1))               # (9,49,s,s)
            BjB = B[j][V2]                                # (9,49,s,s)
            H = ZI.conj().transpose(0, 1, 3, 2) @ ZJ      # (9,49,s,s)
            Hh = H.conj().transpose(0, 1, 3, 2)
            W = Hh @ BiB @ H
            F += float(np.real(np.sum(W * BjB.transpose(0, 1, 3, 2))))
            # contribution to G_B[j] at vertex v from pair (u,v)
            G_B[j] += np.sum(W[_SHAR, INV2], axis=0)
            T = H @ BjB @ Hh
            G_B[i] += np.sum(T, axis=0)
            if need_grad:
                GH = 2.0 * (BiB @ H @ BjB)                # (9,49,s,s)
                GHh = GH.conj().transpose(0, 1, 3, 2)
                GZi = ZJ @ GHh                            # (9,49,r,s) at u
                GZj = ZI @ GH                             # (9,49,r,s) at u
                G_Z[i] += np.sum(GZi, axis=0)
                G_Z[j] += np.sum(GZj[_SHAR, INV2], axis=0)
    if not need_grad:
        return F, None, None
    G_Y = []
    for i in range(m):
        GB = G_B[i]
        # Hermitise the small Gram gradient (loss is real; Hermitian part acts)
        GBh = 0.5 * (GB + GB.conj().transpose(0, 2, 1))
        g1 = 2.0 * np.matmul(Y[i], GBh)
        g2 = np.einsum("ab,ubc->uac", L, G_Z[i])
        G_Y.append(g1 + g2)
        G_L += np.einsum("uab,ucb->ac", Y[i], G_Z[i].conj())
    # Hermitise G_L for the Hermitian-compatible sphere tangent projection
    G_L = 0.5 * (G_L + G_L.conj().T) if False else G_L
    return F, G_Y, G_L


def loss_unnorm(Y, L):
    """Raw loss without any normalisation/retraction (for finite-diff check)."""
    m = len(Y)

    def Bof(Yi):
        return np.einsum("uab,uac->ubc", Yi.conj(), Yi)

    def Zof(Yi):
        return np.einsum("ca,ucb->uab", L.conj(), Yi)

    B = [Bof(Yi) for Yi in Y]
    Z = [Zof(Yi) for Yi in Y]
    F = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            ZI = Z[i][CONF_U]
            ZJ = Z[j][CONF_V]
            H = ZI.conj().transpose(0, 2, 1) @ ZJ
            W = H.conj().transpose(0, 2, 1) @ B[i][CONF_U] @ H
            F += float(np.real(np.einsum("pab,pba->", W, B[j][CONF_V])))
    return F


def grad_check(seed=7, r=5, s=2, m=3, eps=1e-6):
    rng = np.random.default_rng(seed)
    Y0 = random_Y(m, r, s, rng)
    L0 = random_L(r, rng)
    F, GY, GL = loss_and_grad(Y0, L0, need_grad=True)
    errs = []
    # directional derivative wrt Y (raw perturbation, compare loss_unnorm)
    for _ in range(4):
        dY = [(rng.normal(size=(NV, r, s)) + 1j * rng.normal(size=(NV, r, s)))
              for _ in range(m)]
        pred = sum(float(np.real(np.sum(GY[i].conj() * dY[i]))) for i in range(m))
        Fp = loss_unnorm([Y0[i] + eps * dY[i] for i in range(m)], L0)
        Fm = loss_unnorm([Y0[i] - eps * dY[i] for i in range(m)], L0)
        num = (Fp - Fm) / (2 * eps)
        errs.append(abs(num - pred) / max(abs(num), 1e-14))
    # directional derivative wrt L, tangent to sphere at L0
    for _ in range(4):
        dL = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
        dL = dL - L0 * float(np.real(np.sum(L0.conj() * dL)))
        pred = float(np.real(np.sum(GL.conj() * dL)))
        # raw loss with rho = L L^* / Tr(L^*L)
        def F_L(Lx):
            n = float(np.real(np.sum(Lx.conj() * Lx)))
            rho = Lx @ Lx.conj().T / n
            Fx = 0.0
            for i in range(m):
                for j in range(i + 1, m):
                    Ai = Y0[i] @ Y0[i].conj().transpose(0, 2, 1)
                    Aj = Y0[j] @ Y0[j].conj().transpose(0, 2, 1)
                    T = Ai @ rho[None, :, :]
                    # only confusable pairs
                    C = T[CONF_U] @ Aj[CONF_V]
                    Fx += float(np.sum(np.abs(C) ** 2))
            return Fx
        F0 = F_L(L0)
        Fp = F_L(L0 + eps * dL)
        Fm = F_L(L0 - eps * dL)
        num = (Fp - Fm) / (2 * eps)
        errs.append(abs(num - pred) / max(abs(num), 1e-14))
    # tangent G_L projection check: GL should already be tangential up to roundoff
    tang_err = abs(float(np.real(np.sum(L0.conj() * GL))))
    return {"F": F, "max_rel_grad_err": max(errs), "GL_radial_component": tang_err}


# --------------------------------------------------------------------------
# initialisations
# --------------------------------------------------------------------------

def init_from_frame(Q, lam, s, rng, noise=0.05):
    """Warm start from a frame-exact solution (Q_i^*Q_i=I, W_i=Q_i diag lam).

    The rank-one POVM is A_i^u = y_i^u y_i^{u*}, y_i^u = conj(Q_i row).
    Extra s-1 columns are small random vectors; retraction restores
    sum_u A_i^u = I_r exactly.
    """
    m = len(Q)
    r = Q[0].shape[1]
    Y = []
    for i in range(m):
        Yi = np.zeros((NV, r, s), dtype=np.complex128)
        Yi[:, :, 0] = Q[i].conj()
        if s > 1:
            Z = (rng.normal(size=(NV, r, s - 1)) +
                 1j * rng.normal(size=(NV, r, s - 1))) * noise
            Yi[:, :, 1:] = Z
        Y.append(Yi)
    Y = retract_Y(Y)
    lam_full = np.maximum(np.asarray(lam, dtype=float), 1e-4)
    lam_full = lam_full / np.linalg.norm(lam_full)
    L = np.diag(lam_full).astype(np.complex128)
    L = normalize_L(L)
    return Y, L


def init_random(m, r, s, seed):
    rng = np.random.default_rng(seed)
    Y = random_Y(m, r, s, rng)
    L = random_L(r, rng)
    return Y, L


def init_m10_direct_sum(r, rng, rank_pair=None):
    """Feasible m=10 calibration with rank-2-per-site: direct sum of two
    normalised rank-one POVMs on block ranks r1+r2=r.  rho = rho_A + rho_B
    normalised to trace 1 by dividing by 2."""
    if rank_pair is None:
        r1 = min(10, r - 1)
        r2 = r - r1
    else:
        r1, r2 = rank_pair
    assert r1 >= 1 and r2 >= 1 and r1 + r2 == r
    QA, lamA = gu.classical_m10_frame(r1)
    QB, lamB = gu.classical_m10_frame(r2)
    m = 10
    Y = []
    for i in range(m):
        Yi = np.zeros((NV, r, 2), dtype=np.complex128)
        Yi[:, :r1, 0] = QA[i].conj()
        Yi[:, r1:, 1] = QB[i].conj()
        Y.append(Yi)
    Y = retract_Y(Y)
    L = np.diag(np.concatenate([lamA, lamB]) / math.sqrt(2.0)).astype(np.complex128)
    L = normalize_L(L)
    return Y, L


# --------------------------------------------------------------------------
# optimisation
# --------------------------------------------------------------------------

def adam_psd(Y0, L0, steps=300, lr=0.08, lr_final_ratio=0.05,
             beta1=0.9, beta2=0.999, eps=1e-12):
    Y = [np.array(y, dtype=np.complex128, copy=True) for y in Y0]
    L = np.array(L0, dtype=np.complex128, copy=True)
    L = normalize_L(L)
    Y = retract_Y(Y)
    m = len(Y)
    r = L.shape[0]
    s = Y[0].shape[2]
    mY = [np.zeros_like(y) for y in Y]
    vY = [np.zeros_like(y) for y in Y]
    mL = np.zeros_like(L)
    vL = np.zeros_like(L)
    best_F = float("inf")
    best_Y = None
    best_L = None
    initial_F = None
    t0 = time.time()
    for t in range(1, steps + 1):
        F, GY, GL = loss_and_grad(Y, L, need_grad=True)
        if initial_F is None:
            initial_F = float(F)
        if F < best_F:
            best_F = float(F)
            best_Y = [y.copy() for y in Y]
            best_L = L.copy()
        # tangent projection for L on the unit sphere Tr(L^*L)=1
        GL = GL - L * float(np.real(np.sum(L.conj() * GL)))
        frac = (t - 1) / max(steps - 1, 1)
        lr_t = lr * (lr_final_ratio ** frac)
        b1t = 1.0 - beta1 ** t
        b2t = 1.0 - beta2 ** t
        for i in range(m):
            mY[i] = beta1 * mY[i] + (1.0 - beta1) * GY[i]
            vY[i] = beta2 * vY[i] + (1.0 - beta2) * (np.abs(GY[i]) ** 2)
            upd = (mY[i] / b1t) / (np.sqrt(vY[i] / b2t) + eps)
            Y[i] = Y[i] - lr_t * upd
        mL = beta1 * mL + (1.0 - beta1) * GL
        vL = beta2 * vL + (1.0 - beta2) * (np.abs(GL) ** 2)
        updL = (mL / b1t) / (np.sqrt(vL / b2t) + eps)
        L = L - lr_t * updL
        # retractions
        Y = retract_Y(Y)
        L = normalize_L(L)
    # recompute exact best loss on the manifold
    F_best, _, _ = loss_and_grad(best_Y, best_L, need_grad=False)
    # POVM / rho diagnostics at best
    def povm_residual(Yc):
        worst = 0.0
        for Yi in Yc:
            S = np.einsum("uab,ucb->ac", Yi, Yi.conj())
            worst = max(worst, float(np.max(np.abs(S - np.eye(r)))))
        return worst
    return {
        "best_F": float(best_F),
        "F_recomputed": float(F_best),
        "initial_F": float(initial_F),
        "povm_completeness_error": povm_residual(best_Y),
        "L_trace": float(np.real(np.sum(best_L.conj() * best_L))),
        "runtime_sec": float(time.time() - t0),
        "_Y": best_Y, "_L": best_L,
    }


def qr_orth_completion(Qi, r):
    return gu.polar(Qi)


def worker(task):
    idx, r, s, init_name, seed, steps, lr, m = task
    t0 = time.time()
    rng = np.random.default_rng(seed)
    if init_name == "warm_m10_direct_sum":
        Y0, L0 = init_m10_direct_sum(r, rng)
        m = 10
    elif init_name == "random":
        Y0, L0 = init_random(m, r, s, seed)
    elif init_name == "warm_frame":
        # load best frame-exact arrays for this r if present, else Haar frame
        npz = OUT_DIR / "frame_best" / ("best_frame_r%d.npz" % r)
        if npz.exists():
            z = np.load(npz)
            Q = [z["Q"][i].astype(np.complex128) for i in range(z["Q"].shape[0])]
            lam = z["lam"].astype(float)
            if len(Q) != m:
                m = len(Q)
        else:
            Q = [gu.polar(rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r)))
                 for _ in range(m)]
            lam = np.ones(r) / math.sqrt(r)
        Y0, L0 = init_from_frame(Q, lam, s, rng, noise=0.15)
    elif init_name == "basis_orthogonal":
        Q, lam = __import__("frame_search").init_basis_orthogonal(m, r, seed)
        Y0, L0 = init_from_frame(Q, lam, s, rng, noise=0.15)
    else:
        raise ValueError(init_name)
    F0, _, _ = loss_and_grad(Y0, L0, need_grad=False)
    res = adam_psd(Y0, L0, steps=steps, lr=lr)
    rec = {
        "idx": idx, "r": int(r), "s": int(s), "m": int(m),
        "init": init_name, "seed": int(seed), "steps": int(steps), "lr": float(lr),
        "initial_F": float(F0), "best_F": res["best_F"],
        "F_recomputed": res["F_recomputed"],
        "povm_completeness_error": res["povm_completeness_error"],
        "L_trace": res["L_trace"],
        "runtime_sec": res["runtime_sec"], "wall_sec": float(time.time() - t0),
    }
    return rec, res["_Y"], res["_L"]


def residual_report(Y, L):
    """Independent residual audit of the beta-ensemble beta_i^u = L A_i^u L^*."""
    m = len(Y)
    r = L.shape[0]
    rho = L @ L.conj().T
    rho = rho / np.real(np.trace(rho))
    Ln = L / math.sqrt(float(np.real(np.trace(L @ L.conj().T))))
    betas = np.zeros((m, NV, r, r), dtype=np.complex128)
    for i in range(m):
        W = np.einsum("ab,ubc->uac", Ln, Y[i])   # (49,r,s)
        betas[i] = W @ W.conj().transpose(0, 2, 1)
    # local verify_ensemble from common/c7sq.py (read-only import)
    common_dir = HERE.parents[2] / "common"
    out = None
    if common_dir.exists():
        try:
            if str(common_dir) not in sys.path:
                sys.path.insert(0, str(common_dir))
            import c7sq  # type: ignore
            out = c7sq.verify_ensemble(rho, betas)
        except Exception as exc:  # pragma: no cover
            out = {"error": repr(exc)}
    # own compact residual (Frobenius of beta_i beta_j over ordered conf pairs)
    worst = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            # beta_i^u beta_j^v for conf pairs; vectorised over CONF
            P = betas[i][CONF_U] @ betas[j][CONF_V]
            worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
    sum_res = max(float(np.max(np.abs(betas[i].sum(axis=0) - rho))) for i in range(m))
    herr = max(float(np.max(np.abs(betas[i, u] - betas[i, u].conj().T)))
               for i in range(m) for u in range(NV))
    mineig = min(float(np.min(np.linalg.eigvalsh(0.5 * (betas[i, u] + betas[i, u].conj().T))))
                 for i in range(m) for u in range(NV))
    mineig_rho = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))))
    return {
        "rho_trace": float(np.real(np.trace(rho))),
        "sum_residual": sum_res,
        "hermiticity_beta_max": herr,
        "min_eig_beta": mineig,
        "min_eig_rho": mineig_rho,
        "max_cross_product_fro": worst,
        "residual_metric_own": max(sum_res, worst, herr, max(0.0, -mineig)),
        "common_verify_ensemble": out,
    }


def parse_ranks(spec):
    out = []
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out.extend(range(int(a), int(b) + 1))
        elif part:
            out.append(int(part))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranks", default="9-12")
    ap.add_argument("--rankA", type=int, default=2, help="factor rank s per site")
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--steps", type=int, default=250)
    ap.add_argument("--seeds", type=int, default=1)
    ap.add_argument("--lr", type=float, default=0.08)
    ap.add_argument("--inits", default="warm_frame,random")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--out", default=str(OUT_DIR / "psd_search.json"))
    ap.add_argument("--best-dir", default=str(OUT_DIR / "psd_best"))
    ap.add_argument("--check-grad", action="store_true")
    ap.add_argument("--calib", action="store_true",
                    help="run only the feasible m=10 direct-sum calibration")
    ap.add_argument("--tag", default="")
    args = ap.parse_args()

    if args.check_grad:
        gc = grad_check()
        print(json.dumps(gc, indent=2))
        out = {"grad_check": gc}
        with open(OUT_DIR / "psd_grad_check.json", "w") as fh:
            json.dump(out, fh, indent=2)
        return

    out_path = Path(args.out)
    best_dir = Path(args.best_dir)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    best_dir.mkdir(parents=True, exist_ok=True)
    ranks = parse_ranks(args.ranks)
    inits = [x.strip() for x in args.inits.split(",") if x.strip()]

    if args.calib:
        calib = []
        for r in ranks:
            for s in (2,):
                rng = np.random.default_rng(12345 + r)
                Y0, L0 = init_m10_direct_sum(r, rng)
                F, _, _ = loss_and_grad(Y0, L0, need_grad=False)
                rep = residual_report(Y0, L0)
                calib.append({"r": r, "s": s, "m": 10, "F": F,
                              "residual": rep})
                print("calib r=%d m=10 s=2 F=%.3e residual=%.3e" %
                      (r, F, rep["residual_metric_own"]), flush=True)
        with open(out_path, "w") as fh:
            json.dump({"calibration_m10_direct_sum": calib}, fh, indent=2)
        return

    tasks = []
    idx = 0
    for r in ranks:
        for ii, init_name in enumerate(inits):
            for sd in range(args.seeds):
                seed = RNG_BASE + 1000 * r + 100 * ii + sd
                tasks.append((idx, r, args.rankA, init_name, seed, args.steps,
                              args.lr, args.m))
                idx += 1
    tasks = [t for t in tasks if t[3] != "warm_m10_direct_sum"]
    # direct-sum m=10 calibration at each rank
    for r in ranks:
        tasks.append((idx, r, 2, "warm_m10_direct_sum", 0, 1, args.lr, 10))
        idx += 1

    print("tasks:", len(tasks), "ranks:", ranks, "s:", args.rankA,
          "steps:", args.steps, "workers:", args.workers, flush=True)
    t_start = time.time()
    results = []
    if args.workers <= 1:
        for t in tasks:
            results.append(worker(t))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(worker, t) for t in tasks]
            for fut in as_completed(futs):
                results.append(fut.result())
    records = []
    best = {}
    for rec, Y, L in results:
        records.append(rec)
        r = rec["r"]
        key = (r, rec["m"])
        if rec["init"] == "warm_m10_direct_sum":
            continue
        if r not in best or rec["best_F"] < best[r][0]:
            best[r] = (rec["best_F"], rec, Y, L)
        print("r=%2d s=%d %-15s seed=%d initF=%.4g bestF=%.5g t=%.1fs" %
              (rec["r"], rec["s"], rec["init"], rec["seed"],
               rec["initial_F"], rec["best_F"], rec["runtime_sec"]), flush=True)
    records.sort(key=lambda x: (x["r"], x["best_F"]))
    best_summary = {}
    for r in sorted(best):
        F, rec, Y, L = best[r]
        Ys = np.stack(Y, axis=0)   # (m,49,r,s)
        rho = L @ L.conj().T
        rho = rho / np.real(np.trace(rho))
        rep = residual_report(Y, L)
        npz = best_dir / ("best_psd_r%d_s%d.npz" % (r, args.rankA))
        np.savez(npz, Y=Ys, L=L.astype(np.complex128), rho=rho.astype(np.complex128),
                 F=np.float64(F), r=np.int64(r), s=np.int64(args.rankA))
        man = {
            "file": npz.name, "r": int(r), "s": int(args.rankA),
            "best_F": float(F), "init": rec["init"], "seed": rec["seed"],
            "Y": gu.hash_array(Ys), "L": gu.hash_array(L.astype(np.complex128)),
            "rho": gu.hash_array(rho.astype(np.complex128)),
            "note": "best general rank-s PSD ensemble arrays; A_i^u=Y_i^u Y_i^{u*}, rho=L L^*/Tr; beta_i^u=L Y_i^u Y_i^{u*} L^*; not a witness unless residual<1e-12.",
        }
        with open(best_dir / ("best_psd_r%d_s%d.manifest.json" % (r, args.rankA)), "w") as fh:
            json.dump(man, fh, indent=2)
        best_summary[str(r)] = {
            "best_F": float(F), "init": rec["init"], "seed": rec["seed"],
            "residual_report": rep, "npz": os.path.relpath(str(npz), str(HERE.parent)),
            "Y_hash": man["Y"], "L_hash": man["L"], "rho_hash": man["rho"],
        }
        print("BEST r=%d F=%.6g residual_own=%.3e" %
              (r, F, rep["residual_metric_own"]), flush=True)

    summary = {
        "agent": "lq-p4l-w07", "prong": "general_psd_beta_rank_s_per_site",
        "form": "A_i^u=Y_i^u (Y_i^u)^* rank<=s, sum_u A_i^u=I_r exact; rho=L L^*, Tr rho=1; beta_i^u=L A_i^u L^*; A_i^u rho A_j^v=0",
        "loss": "F = sum_{i<j} sum_{(u,v) in CONF} ||A_i^u rho A_j^v||_F^2 = sum Tr(H^* B_i H B_j); lr_final_ratio=0.05",
        "factor_rank_s": args.rankA,
        "ranks": ranks, "inits": inits, "steps": args.steps, "seeds": args.seeds,
        "lr": args.lr, "m": args.m,
        "best_by_r": best_summary,
        "witness_found": False,
        "min_F_by_r": {str(r): float(best[r][0]) for r in sorted(best)},
        "runtime_sec": float(time.time() - t_start),
        "n_runs": len(records),
        "tag": args.tag,
        "runs": records,
        "calibration_runs": [rec for rec in records if rec["init"] == "warm_m10_direct_sum"],
        "notes": [
            "s=1 is rank-one per site; s>=2 allows rank>1 PSD effects per site (strictly more general).",
            "A nonzero numerical F is local nonconvex negative evidence only, not an exclusion proof.",
        ],
    }
    # witness flag from computed residual reports
    summary["witness_found"] = any(
        v["residual_report"]["residual_metric_own"] < 1e-12
        for v in best_summary.values())
    with open(out_path, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps({"min_F_by_r": summary["min_F_by_r"],
                      "witness_found": summary["witness_found"],
                      "runtime_sec": summary["runtime_sec"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
