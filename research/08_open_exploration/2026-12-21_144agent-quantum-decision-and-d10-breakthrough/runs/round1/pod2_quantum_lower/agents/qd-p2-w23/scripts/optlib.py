#!/usr/bin/env python3
"""Riemannian L-BFGS + negative-curvature saddle-escape utilities for the
frame / block-frame objective Fo on prod_i St(49K, r) x S^{r-1}."""
from __future__ import annotations

import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import hesslib as hl  # noqa: E402


def tdot(A, B):
    """Coordinate Euclidean inner product on tangent pairs (V,v)."""
    return float(np.real(np.sum(A[0].conj() * B[0])) + np.dot(A[1], B[1]))


def tscale(A, c):
    return (A[0] * c, A[1] * c)


def tadd(A, B):
    return (A[0] + B[0], A[1] + B[1])


def grad_pair(Q, lam):
    """Euclidean coordinate gradient pair g=(2 GQ, glam)."""
    Fo, GQ, glam = hl.fo_grad(Q, lam)
    return Fo, (2.0 * GQ, glam)


def transport(Q, lam, A):
    """Project a tangent pair onto the tangent space at (Q,lam) (used as a
    cheap vector transport between nearby manifold points)."""
    return hl.tangent_project(Q, lam, A[0], A[1])


def riemannian_lbfgs(Q, lam, max_iter=300, gtol=1e-9, memory=12,
                     c1=1e-4, max_ls=45, log=None, verbose=False):
    """Riemannian L-BFGS on prod St(49K,r) x S^{r-1} for objective Fo."""
    t0 = time.time()
    Q = np.array(Q, dtype=np.complex128, copy=True)
    lam = np.array(lam, dtype=np.float64, copy=True)
    lam = lam / np.linalg.norm(lam)
    Fo, g = grad_pair(Q, lam)
    gn = np.sqrt(tdot(g, g))
    hist = []
    n_eval = 0
    n_iter = 0
    status = "max_iter"
    for it in range(max_iter):
        n_iter = it
        if gn <= gtol:
            status = "gtol"
            break
        # two-loop recursion
        q = g
        alphas = []
        for s, y in reversed(hist):
            sp = transport(Q, lam, s)
            yp = transport(Q, lam, y)
            sy = tdot(yp, sp)
            if abs(sy) < 1e-18:
                alphas.append(None)
                continue
            rho = 1.0 / sy
            a = rho * tdot(sp, q)
            q = tadd(q, tscale(yp, -a))
            alphas.append((rho, sp, yp, a))
        gamma = 1.0
        if hist:
            s_last, y_last = hist[-1]
            sp = transport(Q, lam, s_last)
            yp = transport(Q, lam, y_last)
            yy = tdot(yp, yp)
            if yy > 1e-20:
                gamma = max(min(tdot(sp, yp) / yy, 1e3), 1e-3)
        r = tscale(q, gamma)
        for item in reversed(alphas):
            if item is None:
                continue
            rho, sp, yp, a = item
            b = rho * tdot(yp, r)
            r = tadd(r, tscale(sp, a - b))
        p = tscale(r, -1.0)
        gp = tdot(g, p)
        if not np.isfinite(gp) or gp >= -1e-16 * tdot(g, g):
            hist = []
            p = tscale(g, -1.0)
            gp = -tdot(g, g)
        t = 1.0
        accepted = False
        Fo_new = Fo
        Q_new = None
        lam_new = None
        for ls in range(max_ls):
            trial = hl.retract(Q, lam, p[0], p[1], t)
            n_eval += 1
            if trial is not None:
                Ft = hl.fo_fast(trial[0], trial[1])
                if np.isfinite(Ft) and Ft <= Fo + c1 * t * gp:
                    Q_new, lam_new = trial
                    Fo_new = Ft
                    accepted = True
                    break
            t *= 0.5
        if not accepted:
            # reset memory, try one steepest-descent step
            hist = []
            p = tscale(g, -1.0)
            gp = -tdot(g, g)
            t = 1.0
            for ls in range(max_ls):
                trial = hl.retract(Q, lam, p[0], p[1], t)
                n_eval += 1
                if trial is not None:
                    Ft = hl.fo_fast(trial[0], trial[1])
                    if np.isfinite(Ft) and Ft <= Fo + c1 * t * gp:
                        Q_new, lam_new = trial
                        Fo_new = Ft
                        accepted = True
                        break
                t *= 0.5
            if not accepted:
                status = "line_search_fail"
                break
        g_old = g
        Q, lam = Q_new, lam_new
        Fo, GQ, glam = hl.fo_grad(Q, lam)
        g = (2.0 * GQ, glam)
        gn_new = np.sqrt(tdot(g, g))
        # new history pair
        s_new = transport(Q, lam, tscale(p, t))
        g_old_t = transport(Q, lam, g_old)
        y_new = tadd(g, tscale(g_old_t, -1.0))
        sy = tdot(s_new, y_new)
        if sy > 1e-16 * max(np.sqrt(tdot(s_new, s_new) * tdot(y_new, y_new)), 1e-30):
            hist.append((s_new, y_new))
            if len(hist) > memory:
                hist.pop(0)
        gn = gn_new
        if verbose and (it % 10 == 0 or it < 5):
            print(f"    it {it:3d} Fo={Fo:.12g} gnorm={gn:.3e} t={t:.3g} mem={len(hist)}",
                  flush=True)
        if log is not None and (it % 10 == 0 or accepted is False):
            log.append({"it": it, "Fo": float(Fo), "gnorm": float(gn)})
    return {"Q": Q, "lam": lam, "Fo": float(Fo), "gnorm": float(gn),
            "iters": int(n_iter), "status": status,
            "n_eval": int(n_eval), "sec": round(time.time() - t0, 2),
            "history": log or []}


def residual_from_frame(Q, lam):
    """Independent residual audit via common/c7sq.verify_ensemble."""
    rho, betas = _rho_betas(Q, lam)
    res = hl.c7sq.verify_ensemble(rho, betas)
    return res


def bubble_residual(Y):
    """Lightweight residual: max ||beta_i^u beta_j^v||_F (same as
    c7sq.cross_product_fro_max), vectorised via Tr(beta_i^2 beta_j^2)."""
    b = np.asarray(Y, dtype=np.complex128)
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    return bubble_from_herm(b)


def bubble_from_herm(b):
    B2 = b @ b
    m = b.shape[0]
    worst = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            S = np.einsum("uab,vba->uv", B2[i], B2[j])
            mx = float(np.max(S.real[c7mask()]))
            if mx > worst:
                worst = mx
    return float(np.sqrt(max(worst, 0.0)))


_MASK_CACHE = {}


def c7mask():
    if "m" not in _MASK_CACHE:
        _MASK_CACHE["m"] = hl.M > 0
    return _MASK_CACHE["m"]


def frame_residual_metrics(Q, lam, full=False):
    rho, betas = _rho_betas(Q, lam)
    cross = bubble_from_herm(betas)
    out = {"cross_product_fro_max": cross,
           "sum_residual": float(max(np.max(np.abs(betas[i].sum(axis=0) - rho))
                                     for i in range(betas.shape[0]))),
           "min_eig_beta": float(min(float(np.min(np.linalg.eigvalsh(
               0.5 * (betas[i, u] + betas[i, u].conj().T))))
               for i in range(betas.shape[0]) for u in range(hl.NV))),
           "min_eig_rho": float(np.min(np.linalg.eigvalsh(rho)))}
    out["residual_metric"] = max(out["cross_product_fro_max"], out["sum_residual"])
    if full:
        out["verify_ensemble"] = hl.c7sq.verify_ensemble(rho, betas)
    return out


def _rho_betas(Q, lam):
    """Return common rho (r,r) and betas (m,49,r,r), trace normalised.

    Sum_u beta_i^u is the same matrix for every message by the equal-sum
    parameterisation; take its message average as rho, then normalise
    Trace(rho)=1 by dividing both rho and betas by the same factor.
    """
    _, T = hl.block_to_betas(Q, lam)          # T = betas (m,49,r,r)
    betas = 0.5 * (T + np.swapaxes(T.conj(), -1, -2))
    rho = betas.sum(axis=1).mean(axis=0)      # (r,r)
    rho = 0.5 * (rho + rho.conj().T)
    tr = float(np.trace(rho).real)
    if tr > 0:
        rho = rho / tr
        betas = betas / tr
    return rho, betas


def escape_along(Q, lam, V, v, Fo0, t_grid=None, want_best=True):
    """Line search along tangent direction (V,v); return best descent state."""
    if t_grid is None:
        t_grid = [1.0, 0.5, 0.25, 0.12, 0.06, 0.03, 0.015, 0.007, 0.003,
                  0.0015, 0.0007, 0.0003]
    best = {"Fo": Fo0, "t": 0.0, "Q": Q, "lam": lam}
    for t in t_grid:
        trial = hl.retract(Q, lam, V, v, t)
        if trial is None:
            continue
        Ft = hl.fo_fast(trial[0], trial[1])
        if Ft < best["Fo"]:
            best = {"Fo": float(Ft), "t": float(t), "Q": trial[0], "lam": trial[1]}
    return best


def save_state(path, Q, lam, meta=None):
    rho, betas = _rho_betas(Q, lam)
    np.savez(path, Q=np.asarray(Q, dtype=np.complex128),
             lam=np.asarray(lam, dtype=np.float64),
             rho=np.asarray(rho, dtype=np.complex128),
             betas=np.asarray(betas, dtype=np.complex128))
    return {"rho": hl.c7sq.hash_array(rho), "betas": hl.c7sq.hash_array(betas),
            "Q": hl.c7sq.hash_array(Q), "lam": hl.c7sq.hash_array(lam),
            "meta": meta or {}}


# ---------------------------------------------------------------------------
# Trust-region Newton-CG (Steihaug) on the factor manifold
# ---------------------------------------------------------------------------
def hvp_pair(Q, lam, s, eps=3e-6):
    return hl.hvp(Q, lam, s[0], s[1], eps=eps, project=True)


def _boundary_tau(s, d, delta):
    a = tdot(d, d)
    if a <= 1e-300:
        return 0.0
    b = 2.0 * tdot(s, d)
    c = tdot(s, s) - delta * delta
    disc = max(b * b - 4.0 * a * c, 0.0)
    return float((-b + np.sqrt(disc)) / (2.0 * a))


def _tr_cg(Q, lam, g, delta, max_cg=30, tol=1e-9, eps=3e-6):
    """Steihaug-CG solve of H s = -g in the trust region ||s||<=delta.

    Returns (s, info, info_dict) with s a tangent pair at (Q,lam).
    """
    zero = (np.zeros_like(g[0]), np.zeros_like(g[1]))
    s = zero
    r = g
    d = tscale(g, -1.0)
    rr = tdot(r, r)
    info = "max_cg"
    n_hvp = 0
    for it in range(max_cg):
        if np.sqrt(rr) <= tol * max(1.0, np.sqrt(tdot(g, g))):
            info = "converged"
            break
        Hd = hl.hvp(Q, lam, d[0], d[1], eps=eps, project=True)
        n_hvp += 1
        dHd = tdot(d, Hd)
        dd = tdot(d, d)
        if dHd <= 1e-14 * max(dd, 1e-30):
            tau = _boundary_tau(s, d, delta)
            s = tadd(s, tscale(d, tau))
            info = "negative_curvature"
            break
        alpha = rr / dHd
        s_new = tadd(s, tscale(d, alpha))
        if tdot(s_new, s_new) >= delta * delta:
            tau = _boundary_tau(s, d, delta)
            s = tadd(s, tscale(d, tau))
            info = "boundary"
            break
        s = s_new
        r_new = tadd(r, tscale(Hd, alpha))
        rr_new = tdot(r_new, r_new)
        if np.sqrt(rr_new) <= tol * max(1.0, np.sqrt(tdot(g, g))):
            r = r_new
            rr = rr_new
            info = "converged"
            break
        beta = rr_new / rr
        d = tadd(tscale(d, beta), tscale(r_new, -1.0))
        r = r_new
        rr = rr_new
    else:
        it = max_cg - 1
    return s, info, {"cg_iters": int(it + 1), "n_hvp": int(n_hvp)}


def trust_region_newton(Q, lam, max_outer=25, delta0=0.1, delta_max=5.0,
                        gtol=1e-9, max_cg=25, tol_cg=1e-8, eps=3e-6,
                        verbose=False):
    """Trust-region Newton-CG refinement of Fo on the factor manifold.

    Uses exact Riemannian HVP.  Negative curvature detected by CG is followed
    to the trust-region boundary, so this also performs saddle escape.
    """
    t0 = time.time()
    Q = np.array(Q, dtype=np.complex128, copy=True)
    lam = np.array(lam, dtype=np.float64, copy=True)
    lam = lam / np.linalg.norm(lam)
    Fo, g = grad_pair(Q, lam)
    gn = np.sqrt(tdot(g, g))
    delta = float(delta0)
    log = []
    status = "max_outer"
    n_hvp = 0
    for outer in range(max_outer):
        if gn <= gtol:
            status = "gtol"
            break
        s, info, cginfo = _tr_cg(Q, lam, g, delta, max_cg=max_cg,
                                 tol=tol_cg, eps=eps)
        n_hvp += cginfo["n_hvp"]
        if tdot(s, s) < 1e-28:
            status = "zero_step"
            break
        Hs = hl.hvp(Q, lam, s[0], s[1], eps=eps, project=True)
        n_hvp += 1
        pred = -(tdot(g, s) + 0.5 * tdot(s, Hs))
        trial = hl.retract(Q, lam, s[0], s[1], 1.0)
        accepted = False
        ared = 0.0
        rho = 0.0
        if trial is not None:
            Ft = hl.fo_fast(trial[0], trial[1])
            ared = Fo - Ft
            rho = ared / max(pred, 1e-300)
            if ared > 0.0 and rho > 0.02:
                Q, lam = trial
                Fo_old = Fo
                Fo = Ft
                Fo2, g = grad_pair(Q, lam)
                gn = np.sqrt(tdot(g, g))
                accepted = True
                if rho > 0.75 and info != "negative_curvature":
                    delta = min(2.0 * delta, delta_max)
                elif rho < 0.25:
                    delta = max(0.5 * delta, 1e-10)
        if not accepted:
            delta *= 0.25
            if delta < 1e-12:
                status = "delta_underflow"
                break
        log.append({"outer": outer + 1, "Fo": float(Fo), "gnorm": float(gn),
                    "delta": float(delta), "cg_info": info,
                    "cg_iters": cginfo["cg_iters"], "rho": float(rho),
                    "accepted": bool(accepted),
                    "pred": float(pred), "ared": float(ared)})
        if verbose:
            print(f"    TR it {outer+1:2d} Fo={Fo:.12g} gn={gn:.2e} "
                  f"delta={delta:.2e} {info} rho={rho:.2f} acc={accepted}",
                  flush=True)
    return {"Q": Q, "lam": lam, "Fo": float(Fo), "gnorm": float(gn),
            "status": status, "outer_iters": len(log), "n_hvp": int(n_hvp),
            "sec": round(time.time() - t0, 2), "log": log}
