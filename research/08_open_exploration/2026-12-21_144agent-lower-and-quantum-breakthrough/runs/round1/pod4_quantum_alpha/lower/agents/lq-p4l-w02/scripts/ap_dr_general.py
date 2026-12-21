#!/usr/bin/env python3
"""ap_dr_general.py -- alternating projection (AP), Douglas-Rachford (DR) and
projected-gradient (PGD) feasibility search on the GENERAL PSD beta ensemble
for m=11 messages on C7 strong-square.

Variables: beta_i^u in Herm(r), i=0..m-1, u=0..48.
Constraint sets:
  P = {beta_i^u >= 0}                                   (PSD cone, convex)
  E = {sum_u beta_i^u is the same matrix rho for all i} (linear, convex)
      (optionally rho fixed to a chosen density matrix instead of free)
  Z = {beta_i^u beta_j^v = 0 for i!=j, u confusable v}  (nonconvex)
  A = P cap E                                           (convex)

Maps (batched over the (m,49) blocks):
  proj_P  : eigclip every block to PSD.
  proj_E  : subtract (sum_u beta_i^u - rho_bar)/49 from every block
            (rho_bar = mean marginal, or the fixed rho target).
  proj_A  : Dykstra alternating P/E (projection onto convex cone A).
  T_Z     : soft range-orthogonalisation map.  For each (i,u) form the
            forbidden aggregate F_i^u = sum_{j!=i} sum_{v~u} beta_j^v (PSD
            part), let Q be the projector onto its top --z-top positive
            eigenvectors (or all eigenvalues above a relative --z-frac), and
            set beta_i^u <- (I-Q) beta_i^u (I-Q).  Removing only the leading
            forbidden directions avoids the immediate collapse to zero that
            the full-support map suffers on dense random PSD input; repeated
            steps drive supports into mutually orthogonal subspaces.
  Normalisation: homogeneous scaling so Tr(rho_bar)=1 (free rho only).

AP iteration:   B <- proj_A( T_Z(B) )                       (renormalised)
DR iteration:   X <- X + lam ( proj_A(2 T_Z(X)-X) - T_Z(X) ) (renormalised)
PGD iteration:  B <- proj_A( B - eta * grad Fo_cross(B) )    (backtracking)

Fixed points that lie in A cap Z are feasible beta ensembles.  Everything is
deterministic (numpy default_rng) and CPU only.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/ap_dr_general.py --method ap --r 4 --iters 200 --seed 0 \
      --init random_psd --rho free --z-top 1 --out ../outputs/ap_dr
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import w02lib as L


# ---------- batched Hermitian helpers ----------

def _herm(A):
    return 0.5 * (A + A.conj().swapaxes(-1, -2))


def eigh_batch(A):
    return np.linalg.eigh(_herm(A))


def clip_psd(A):
    w, V = eigh_batch(A)
    wc = np.maximum(w, 0.0)
    return (V * wc[..., None, :]) @ V.conj().swapaxes(-1, -2)


def proj_P(B):
    return clip_psd(B)


def proj_E(B, rho_target=None):
    B = _herm(B)
    S = B.sum(axis=1)                 # (m,r,r)
    if rho_target is None:
        rho_bar = S.mean(axis=0)
    else:
        rho_bar = rho_target
    delta = (rho_bar[None, :, :] - S) / L.NV
    return B + delta[:, None, :, :]


def proj_A(B, inner=8, rho_target=None, dyckstra=True):
    """Projection onto A = {PSD, sum_u beta_i^u = rho_bar (or rho_target)}."""
    B = _herm(B).copy()
    X = B.copy()
    if not dyckstra:
        for _ in range(inner):
            X = proj_P(X)
            X = proj_E(X, rho_target)
        return X
    p = np.zeros_like(X)
    q = np.zeros_like(X)
    for _ in range(inner):
        Y = proj_P(X + p)
        p = X + p - Y
        X = proj_E(Y + q, rho_target)
        q = Y + q - X
    return X


def support_projector(F, tol=1e-11, top=None, frac=None):
    """Projector onto selected positive eigenspace of each Hermitian block."""
    w, V = eigh_batch(F)
    if top is not None and top > 0:
        order = np.argsort(-w, axis=-1)
        wsel = np.take_along_axis(w, order[..., :top], axis=-1)
        Vsel = np.take_along_axis(V, order[..., None, :top], axis=-1)
        mask = wsel > tol * np.maximum(np.maximum(wsel[..., :1], 1e-300), 1e-300)
        # relative-to-block-max threshold with floor
        Vm = Vsel * mask[..., None, :]
        return Vm @ Vm.conj().swapaxes(-1, -2)
    wmax = np.maximum(np.max(w, axis=-1, keepdims=True), 1e-300)
    if frac is not None:
        mask = w > frac * wmax
    else:
        mask = w > tol * wmax
    Vm = V * mask[..., None, :]
    return Vm @ Vm.conj().swapaxes(-1, -2)


def zmap(B, inner=1, tol=1e-10, damping=1.0, z_top=1, z_frac=None):
    """Soft range-orthogonalisation surrogate T_Z on PSD parts of B."""
    B = _herm(B)
    for _ in range(inner):
        Bp = clip_psd(B)
        S = Bp[:, L.NBR].sum(axis=2)          # (m,NV,r,r): sum_{v~u} B_j^v
        S_total = S.sum(axis=0, keepdims=True)
        F = S_total - S                        # forbidden aggregate for (i,u)
        Q = support_projector(F, tol=tol, top=z_top if z_top and z_top > 0 else None,
                              frac=z_frac)
        I = np.eye(B.shape[-1], dtype=np.complex128)
        R = I[None, None] - Q
        newB = np.matmul(np.matmul(R, Bp), R)
        if damping < 1.0:
            newB = damping * newB + (1 - damping) * Bp
        B = newB
    return B


def normalize(B):
    """Scale so that mean message marginal has trace 1."""
    B = _herm(B)
    S = B.sum(axis=1)
    tr = float(np.real(np.trace(S.mean(axis=0))))
    if tr <= 0 or not np.isfinite(tr):
        return B, 0.0
    return B / tr, tr


def make_rho_target(r, kind, seed, m=11):
    if kind == "free":
        return None
    if kind == "uniform":
        return np.eye(r, dtype=np.complex128) / r
    if kind == "dirichlet":
        rng = np.random.default_rng(seed + 424242)
        p = rng.dirichlet(np.ones(r) * 1.5)
        return np.diag(np.sqrt(p).astype(np.complex128) * 0 + p).astype(np.complex128)
    raise ValueError(kind)


# ---------- residuals ----------

def cross_metric(B):
    """Fo_beta = 2 sum_{i<j} sum_{u~v} ||B_i^u B_j^v||_F^2 and max block norm."""
    B = _herm(B)
    m = B.shape[0]
    Fo = 0.0
    mx = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            K = np.matmul(B[i][:, None, :, :], B[j][L.NBR])  # (NV,9,r,r)
            nrm2 = float(np.sum(np.abs(K) ** 2))
            Fo += 2.0 * nrm2
            if nrm2 > 0:
                v = float(np.sqrt(np.max(np.sum(np.abs(K) ** 2, axis=(2, 3)))))
                if v > mx:
                    mx = v
    return float(Fo), float(mx)


def state_report(B, rho_target=None):
    B = _herm(B)
    S = B.sum(axis=1)
    rho_bar = S.mean(axis=0)
    if rho_target is None:
        sum_res = float(max(np.linalg.norm(S[i] - rho_bar) for i in range(B.shape[0])))
    else:
        sum_res = float(max(np.linalg.norm(S[i] - rho_target) for i in range(B.shape[0])))
    w_b = np.linalg.eigvalsh(B)
    w_rho = np.linalg.eigvalsh(_herm(rho_bar))
    Fo, mx = cross_metric(B)
    return {
        "Fo_beta": Fo,
        "cross_max": mx,
        "sum_residual": sum_res,
        "min_eig_beta": float(np.min(w_b)),
        "min_eig_rho": float(np.min(w_rho)),
        "trace_rho": float(np.real(np.trace(rho_bar))),
        "rho_fro": float(np.linalg.norm(rho_bar)),
    }


def grad_cross(B):
    """Euclidean gradient (Hermitian) of Fo_cross = 2 sum_{i<j,u~v} ||B_i^u B_j^v||_F^2."""
    B = _herm(B)
    m, nv, r, _ = B.shape
    G = np.zeros_like(B)
    # aggregate squared neighbors: T_i^u = sum_{j != i} sum_{v~u} (B_j^v)^2
    B2 = np.matmul(B, B)                      # B Hermitian -> B^2
    S2 = B2[:, L.NBR].sum(axis=2)             # (m,NV,r,r)
    T = S2.sum(axis=0, keepdims=True) - S2    # (m,NV,r,r)
    # G_i^u = 2 ( B_i^u T_i^u + T_i^u B_i^u ) * 2 ?  (see derivation)
    G = 2.0 * (np.matmul(B, T) + np.matmul(T, B))
    return _herm(G)


# ---------- initialisations ----------

def init_beta(r, seed, kind="random_psd", m=11):
    rng = np.random.default_rng(seed)
    if kind == "random_psd":
        X = rng.normal(size=(m, L.NV, r, r)) + 1j * rng.normal(size=(m, L.NV, r, r))
        B = np.matmul(X.conj().swapaxes(-1, -2), X)
        return B
    if kind == "random_sqrt":
        X = rng.normal(size=(m, L.NV, r, r)) + 1j * rng.normal(size=(m, L.NV, r, r))
        H = X + X.conj().swapaxes(-1, -2)
        w, V = np.linalg.eigh(H)
        X = (V * np.abs(w)[..., None, :]) @ V.conj().swapaxes(-1, -2)
        return X
    if kind == "classical_warm":
        indep = L.classical_independent_set()
        W, lam = L.classical_block_frame(indep, r=r, K=r)
        _, betas10 = L.W_to_betas_rho(np.asarray(W))
        B = np.zeros((m, L.NV, r, r), dtype=np.complex128)
        B[:10] = betas10
        X = rng.normal(size=(L.NV, r, r)) + 1j * rng.normal(size=(L.NV, r, r))
        B10 = np.matmul(X.conj().swapaxes(-1, -2), X)
        B10 *= (float(np.real(np.trace(B[:10].sum(axis=1).mean(axis=0)))) /
                max(float(np.real(np.trace(B10.sum(axis=0)))), 1e-300))
        B[10] = B10
        return B
    if kind == "classical_sym":
        indep = L.classical_independent_set()
        W, lam = L.classical_block_frame(indep, r=r, K=r)
        _, betas10 = L.W_to_betas_rho(np.asarray(W))
        B = np.zeros((m, L.NV, r, r), dtype=np.complex128)
        B[:10] = betas10
        B[10] = betas10[0]
        return B
    raise ValueError(kind)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", choices=["ap", "dr", "pgd", "zmap_only"], default="ap")
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--iters", type=int, default=150)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--init", default="random_psd",
                    choices=["random_psd", "random_sqrt", "classical_warm",
                             "classical_sym", "npz"])
    ap.add_argument("--npz", default=None, help="initial betas from an .npz (key betas)")
    ap.add_argument("--rho", default="free", choices=["free", "uniform", "dirichlet"])
    ap.add_argument("--inner-z", type=int, default=1)
    ap.add_argument("--inner-a", type=int, default=20)
    ap.add_argument("--z-top", type=int, default=1,
                    help="remove top-z-top eigenvectors per block (0=use z-frac)")
    ap.add_argument("--z-frac", type=float, default=None)
    ap.add_argument("--lam-dr", type=float, default=1.0)
    ap.add_argument("--tol-z", type=float, default=1e-10)
    ap.add_argument("--damping", type=float, default=1.0)
    ap.add_argument("--eta", type=float, default=0.05, help="PGD initial step")
    ap.add_argument("--log-every", type=int, default=10)
    ap.add_argument("--out", default=None)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()

    here_agent = os.path.normpath(os.path.join(_HERE, ".."))
    outdir = args.out or os.path.join(here_agent, "outputs", "ap_dr")
    if not os.path.isabs(outdir):
        outdir = os.path.normpath(os.path.join(here_agent, outdir))
    os.makedirs(outdir, exist_ok=True)
    tag = args.tag or ("%s_r%d_%s_%s_s%d" % (args.method, args.r, args.init, args.rho, args.seed))
    t0 = time.time()

    rho_target = make_rho_target(args.r, args.rho, args.seed)
    if args.init == "npz":
        if args.npz is None:
            raise SystemExit("--npz required for --init npz")
        with np.load(args.npz) as z:
            B = np.array(z["betas"], dtype=np.complex128)
        assert B.shape == (args.m, L.NV, args.r, args.r)
    else:
        B = init_beta(args.r, args.seed, args.init, m=args.m)
    print("[ap_dr] tag=%s method=%s r=%d init=%s rho=%s seed=%d iters=%d z_top=%s z_frac=%s" %
          (tag, args.method, args.r, args.init, args.rho, args.seed, args.iters,
           args.z_top, args.z_frac), flush=True)

    if rho_target is None:
        B, tr0 = normalize(B)
    else:
        tr0 = 1.0
        B = proj_A(B, inner=args.inner_a, rho_target=rho_target)
        if args.method in ("ap", "zmap_only"):
            B = proj_A(zmap(B, inner=args.inner_z, tol=args.tol_z,
                            damping=args.damping, z_top=args.z_top, z_frac=args.z_frac),
                       inner=args.inner_a, rho_target=rho_target)
    X = B.copy()
    history = []
    best_cross = float("inf")
    best_B = B.copy()
    prevB = None
    eta = args.eta

    def maybe_log(k, Bcur, delta):
        nonlocal best_cross, best_B
        Fo_k, mx_k = cross_metric(Bcur)
        if mx_k < best_cross:
            best_cross = mx_k
            best_B = Bcur.copy()
        if k == 0 or k % args.log_every == 0 or k == args.iters:
            rep = state_report(Bcur, rho_target)
            rep["iter"] = int(k)
            rep["step_norm"] = delta
            rep["elapsed_sec"] = round(time.time() - t0, 2)
            history.append(rep)
            print("  k=%d Fo=%.6g crossmax=%.6g sumres=%.3e mineig=%.3e mineig_rho=%.3e step=%s" %
                  (k, rep["Fo_beta"], rep["cross_max"], rep["sum_residual"],
                   rep["min_eig_beta"], rep["min_eig_rho"],
                   "None" if delta is None else "%.3e" % delta), flush=True)

    maybe_log(0, B, None)
    for k in range(1, args.iters + 1):
        if args.method == "ap":
            Y = zmap(B, inner=args.inner_z, tol=args.tol_z, damping=args.damping,
                     z_top=args.z_top, z_frac=args.z_frac)
            Bn = proj_A(Y, inner=args.inner_a, rho_target=rho_target)
            if rho_target is None:
                Bn, _ = normalize(Bn)
            delta = float(np.linalg.norm(Bn - B))
            prevB = B
            B = Bn
        elif args.method == "zmap_only":
            Y = zmap(B, inner=args.inner_z, tol=args.tol_z, damping=args.damping,
                     z_top=args.z_top, z_frac=args.z_frac)
            if rho_target is None:
                Bn, _ = normalize(Y)
            else:
                Bn = Y
            delta = float(np.linalg.norm(Bn - B))
            B = Bn
        elif args.method == "dr":
            Zx = zmap(X, inner=args.inner_z, tol=args.tol_z, damping=args.damping,
                      z_top=args.z_top, z_frac=args.z_frac)
            Ax = proj_A(2.0 * Zx - X, inner=args.inner_a, rho_target=rho_target)
            Xn = X + args.lam_dr * (Ax - Zx)
            if rho_target is None:
                Xn, _ = normalize(Xn)
            delta = float(np.linalg.norm(Xn - X))
            prevB = X
            X = Xn
            B = X
        else:  # pgd
            F0, _ = cross_metric(B)
            G = grad_cross(B)
            accepted = False
            for _try in range(12):
                Bt = proj_A(B - eta * G, inner=args.inner_a, rho_target=rho_target)
                if rho_target is None:
                    Bt, _ = normalize(Bt)
                Ft, _ = cross_metric(Bt)
                if Ft < F0 - 1e-16:
                    accepted = True
                    break
                eta *= 0.5
            if accepted:
                delta = float(np.linalg.norm(Bt - B))
                B = Bt
                eta = min(eta * 1.2, 2.0)
            else:
                delta = 0.0
                eta *= 0.5
        maybe_log(k, B, delta)

    rep = state_report(B, rho_target)
    print("[ap_dr] final Fo=%.6g crossmax=%.6g sumres=%.3e mineig=%.3e" %
          (rep["Fo_beta"], rep["cross_max"], rep["sum_residual"], rep["min_eig_beta"]),
          flush=True)

    rho = _herm(B[0].sum(axis=0))
    common_verify = L.verify_common(rho, B)
    best_rep = state_report(best_B, rho_target)
    rec = {
        "tag": tag, "method": args.method, "r": args.r, "m": args.m,
        "iters": args.iters, "seed": args.seed, "init": args.init,
        "rho_mode": args.rho, "inner_z": args.inner_z, "inner_a": args.inner_a,
        "z_top": args.z_top, "z_frac": args.z_frac,
        "lam_dr": args.lam_dr, "tol_z": args.tol_z, "damping": args.damping,
        "initial_trace_rho": tr0,
        "final_report": rep,
        "common_verify": common_verify,
        "best_cross_max_seen": best_cross,
        "best_cross_report": best_rep,
        "history": history,
        "elapsed_sec": round(time.time() - t0, 2),
        "witness_found": bool(common_verify["feasible_numeric_1e-12"]),
    }
    npz_path = os.path.join(outdir, tag + "_final.npz")
    np.savez_compressed(npz_path, betas=B, rho=rho)
    rec["final_npz"] = os.path.basename(npz_path)
    if (rep["cross_max"] < 1e-12 and rep["sum_residual"] < 1e-12
            and rep["min_eig_beta"] >= -1e-12):
        cdir = os.path.join(outdir, "CANDIDATE_" + tag)
        man = L.save_best(cdir, "candidate", rho, B,
                          meta={k: v for k, v in rec.items() if k != "history"})
        rec["candidate_dir"] = cdir
        rec["candidate_manifest"] = man
        print("[ap_dr] CANDIDATE SAVED", cdir, flush=True)
    with open(os.path.join(outdir, tag + ".json"), "w") as fh:
        json.dump(rec, fh, indent=2)


if __name__ == "__main__":
    main()
