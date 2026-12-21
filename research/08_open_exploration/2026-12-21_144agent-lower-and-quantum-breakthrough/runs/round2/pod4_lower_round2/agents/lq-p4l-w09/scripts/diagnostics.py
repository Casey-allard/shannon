#!/usr/bin/env python3
"""R2-W09: structural / rank / KKT diagnostics of the top m=11 near-candidates.

Candidates (all read-only from round 1, or regenerated in our outputs/candidates):
  W05 r=5 complex general POVM best
  W02 r=3 PGD uniform and free-rho
  W07 s=2 general PSD beta r=9,10,11,12 (beta = L Y Y* L*)
  GNS d=4 r=16 (our normalized reconstruction from round-1 upper W08)

For each: rho spectrum/rank, beta spectra/ranks, rank-budget per vertex,
tight/slack vertices, sum residuals, cross-product residual (max/top pairs),
active constraints, gradient of the smooth feasibility objective on the
PSD+sum manifold, and projection onto the PSD tangent cone to detect
rank/degeneracy blocking.

Writes outputs/diagnostics.json only.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ROUND2 = os.path.dirname(os.path.dirname(AGENT))
COMMON = os.path.join(ROUND2, "common")
sys.path.insert(0, COMMON)
import c7sq  # noqa: E402

CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(ROUND2)))
RL = os.path.join(CAMPAIGN, "runs", "round1", "pod4_quantum_alpha", "lower",
                  "agents")

M = c7sq.M
CONF_U, CONF_V = np.where(M > 0)
assert len(CONF_U) == 441


def herm(x):
    return 0.5 * (x + np.conj(np.swapaxes(x, -1, -2)))


def spectrum_stats(X, rel_thr=1e-9):
    """X: (..., r, r) Hermitian PSD-ish. Returns rank stats via absolute/relative thresholds."""
    w = np.linalg.eigvalsh(herm(X))
    wmax = np.maximum(w.max(axis=-1), 1e-300)
    rank_abs = (w > 1e-9).sum(axis=-1)
    rank_rel = (w > rel_thr * wmax[..., None]).sum(axis=-1)
    return w, wmax, rank_abs, rank_rel


def cross_stats(rho, betas):
    """Cross-product Frobenius norms on all ordered confusable (u,v), i<j."""
    m = betas.shape[0]
    maxv = 0.0
    sq = 0.0
    cnt = 0
    top = []
    tr_max = 0.0
    for i in range(m):
        Xi = betas[i][CONF_U]
        for j in range(i + 1, m):
            Yj = betas[j][CONF_V]
            P = Xi @ Yj
            norms = np.linalg.norm(P, axis=(1, 2))
            k = int(np.argmax(norms))
            if norms[k] > maxv:
                maxv = float(norms[k])
                best = (i, j, int(CONF_U[k]), int(CONF_V[k]), float(norms[k]))
            # trace product absolute max
            trp = np.abs(np.einsum("kab,kba->k", Xi, Yj))
            tr_max = max(tr_max, float(trp.max()))
            sq += float(np.sum(norms ** 2))
            cnt += len(norms)
            # top 3 per pair then trim
            idx = np.argsort(norms)[-3:]
            for kk in idx:
                if norms[kk] > 0:
                    top.append((float(norms[kk]), i, j, int(CONF_U[kk]), int(CONF_V[kk])))
    top.sort(reverse=True)
    return {"max_fro": maxv, "rms_fro": float(np.sqrt(sq / cnt)),
            "sum_sq": float(sq), "n_conf_pairs": int(cnt),
            "trace_product_abs_max": float(tr_max),
            "worst": {"i": int(best[0]), "j": int(best[1]),
                      "u": int(best[2]), "v": int(best[3]), "norm": float(best[4])},
            "top5": [{"norm": t[0], "i": t[1], "j": t[2], "u": t[3], "v": t[4]}
                     for t in top[:5]]}


def objective_grad(betas):
    """F_beta = 2 sum_{i<j} sum_{(u,v) conf} ||beta_i^u beta_j^v||_F^2 and
    Hermitian gradient G_i^u = 2 sum_{j!=i} sum_{v: v~u} (Y^2 X + X Y^2)."""
    m, nv, r, _ = betas.shape
    X = betas
    G = np.zeros_like(X)
    F = 0.0
    # precompute squares
    X2 = herm(X @ X)
    for i in range(m):
        for j in range(i + 1, m):
            Xi = X[i][CONF_U]
            Yj = X[j][CONF_V]
            P = Xi @ Yj
            F += 2.0 * float(np.sum(np.abs(P) ** 2))
            # gradient contributions
            # d/dX_i^u : 2 (Y^2 X + X Y^2), at (i, u=CONF_U), Y=X_j^v
            Y2 = X2[j][CONF_V]
            gi = 2.0 * (Y2 @ Xi + Xi @ Y2)
            np.add.at(G[i], CONF_U, gi)
            X2i = X2[i][CONF_U]
            gj = 2.0 * (X2i @ Yj + Yj @ X2i)
            np.add.at(G[j], CONF_V, gj)
    return F, herm(G)


def grad_selftest(seed=1):
    rng = np.random.default_rng(seed)
    r = 2
    X = np.zeros((2, 49, r, r), dtype=complex)
    for i in range(2):
        for u in range(49):
            Z = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
            X[i, u] = Z @ Z.conj().T
    F0, G = objective_grad(X)
    # finite difference on one Hermitian entry: perturb X[0,0] by symmetrized dE
    i, u, a, b = 0, 0, 0, 1
    D = np.zeros((r, r), dtype=complex)
    D[a, b] = 1.0
    D[b, a] = 1.0
    eps = 1e-6
    Xp = X.copy()
    Xp[i, u] += eps * D
    Fp, _ = objective_grad(Xp)
    fd = (Fp - F0) / eps
    an = float(np.real(np.sum(G[i, u] * D)))
    return {"analytic": an, "finite_diff": float(fd),
            "rel_err": float(abs(an - fd) / max(1.0, abs(fd)))}


def psd_tangent_projection(Gp, X, rel_tol=1e-9):
    """Project gradient direction onto the tangent cone of PSD at X.
    For PSD X with kernel P0, the tangent cone allows arbitrary range/cross
    blocks but requires the kernel-kernel block to be PSD. We clip that block.
    Returns (projected G, fraction_norm_removed)."""
    m, nv, r, _ = X.shape
    Out = Gp.copy()
    removed = 0.0
    nrem = 0.0
    for i in range(m):
        for u in range(nv):
            w, V = np.linalg.eigh(herm(X[i, u]))
            mx = max(float(w.max()), 1e-300)
            ker = w <= rel_tol * mx
            if not np.any(ker):
                continue
            P0 = V[:, ker]
            B = Gp[i, u]
            K = P0.conj().T @ B @ P0
            K = 0.5 * (K + K.conj().T)
            kw, KV = np.linalg.eigh(K)
            neg = kw < 0
            if np.any(neg):
                Kplus = KV @ np.diag(np.maximum(kw, 0.0)) @ KV.conj().T
                Bnew = B - P0 @ K @ P0.conj().T + P0 @ Kplus @ P0.conj().T
                Out[i, u] = Bnew
                nrm = float(np.linalg.norm(P0 @ (K - Kplus) @ P0.conj().T))
                removed += nrm ** 2
                nrem += 1
    return Out, float(np.sqrt(removed)), nrem


def projected_gradient_diagnostics(rho, betas):
    """Gradient of F_beta w.r.t. beta, projected onto:
       (i) tangent of sum_u beta_i^u = rho  (subtract per-message mean)
       (ii) PSD tangent cone at each block
    Reports norm ratios and a predicted first-order descent."""
    m, nv, r, _ = betas.shape
    F, G = objective_grad(betas)
    Gnorm = float(np.linalg.norm(G))
    # (i) sum constraint projection
    Gs = G - G.mean(axis=1, keepdims=True)
    # (ii) PSD tangent cone
    Gt, removed_norm, n_blocks_removed = psd_tangent_projection(Gs, betas)
    Gtnorm = float(np.linalg.norm(Gt))
    inner = float(np.real(np.sum(G * Gt)))
    # also gradient component on the kernel-kernel blocks before clipping
    return {
        "F_beta": float(F),
        "grad_norm": Gnorm,
        "grad_after_sum_projection_norm": float(np.linalg.norm(Gs)),
        "grad_after_sum_and_psd_tangent_norm": Gtnorm,
        "ratio_projected_over_raw": float(Gtnorm / max(Gnorm, 1e-300)),
        "psd_tangent_removed_norm": removed_norm,
        "psd_tangent_removed_blocks": int(n_blocks_removed),
        "inner_G_Gproj": inner,
        "predicted_descent_ratio": float(-inner / max(Gnorm ** 2, 1e-300)),
    }


def diagnose(name, rho, betas, path, extra=None):
    rho = herm(rho)
    betas = herm(betas)
    m, nv, r, _ = betas.shape
    assert m == 11 and nv == 49
    out = {"name": name, "path": path, "r": int(r)}
    # rho
    wr = np.linalg.eigvalsh(rho)
    out["rho"] = {
        "trace_real": float(np.trace(rho).real),
        "trace_imag": float(np.trace(rho).imag),
        "min_eig": float(wr[0]), "max_eig": float(wr[-1]),
        "eigs_desc": [float(x) for x in wr[::-1]],
        "rank_gt_1e-9": int((wr > 1e-9).sum()),
        "condition_number": float(wr[-1] / max(wr[0], 1e-300)) if wr[0] > 0 else None,
        "purity_Tr_rho2": float(np.real(np.trace(rho @ rho))),
        "hermiticity_err": float(np.max(np.abs(rho - rho.conj().T))),
    }
    # verify metric (common)
    ver = c7sq.verify_ensemble(rho, betas)
    out["verify_common"] = {k: ver[k] for k in
                            ("m", "r", "rho_fro", "hermiticity_rho", "hermiticity_beta_max",
                             "min_eig_rho", "min_eig_beta", "sum_residual",
                             "sum_residual_rel", "cross_product_fro_max",
                             "cross_product_fro_rel", "trace_product_abs_max_nontrivial",
                             "residual_metric", "feasible_numeric_1e-12")}
    # sum residuals per message
    sm = np.abs(betas.sum(axis=1) - rho)
    out["sum_residual_by_message"] = [float(np.max(np.abs(betas[i].sum(axis=0) - rho))) for i in range(m)]
    # beta spectra
    wb, wmax, rank_abs, rank_rel = spectrum_stats(betas)
    out["beta_spectra"] = {
        "min_eig": float(wb.min()), "max_eig": float(wb.max()),
        "min_eig_positive_rank_abs_1e-9": int((wb > 1e-9).sum()),
        "rank_abs_1e-9_hist": {int(k): int(v) for k, v in
                                zip(*np.unique(rank_abs, return_counts=True))},
        "rank_rel_1e-9_hist": {int(k): int(v) for k, v in
                                zip(*np.unique(rank_rel, return_counts=True))},
        "num_blocks": int(m * nv),
        "eig_quantiles": [float(x) for x in np.quantile(wb, [0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])],
        "n_eigs_below_1e-12": int((np.abs(wb) < 1e-12).sum()),
        "n_eigs_below_1e-9": int((wb < 1e-9).sum()),
        "n_eigs_below_1e-6": int((wb < 1e-6).sum()),
    }
    # rank budget per vertex using relative rank (tol rel 1e-9)
    ranks_at = {}
    for thr in ("abs1e-9", "rel1e-9", "abs1e-8"):
        if thr == "abs1e-9":
            rr = rank_abs
        elif thr == "rel1e-9":
            rr = rank_rel
        else:
            rr = (wb > 1e-8).sum(axis=-1)
        s = rr.sum(axis=0)  # per vertex
        ranks_at[thr] = {
            "rank_sum_per_vertex_hist": {int(k): int(v) for k, v in
                                          zip(*np.unique(s, return_counts=True))},
            "tight_vertices_sum_eq_r": int((s == r).sum()),
            "slack_vertices_sum_lt_r": int((s < r).sum()),
            "overfull_vertices_sum_gt_r": int((s > r).sum()),
            "max_rank_sum": int(s.max()),
            "n_nonzero_blocks": int((rr > 0).sum()),
            "support_size_per_message_hist": {int(k): int(v) for k, v in
                                              zip(*np.unique((rr > 0).sum(axis=1), return_counts=True))},
        }
    out["rank_budget"] = ranks_at
    # cross stats
    out["cross_products"] = cross_stats(rho, betas)
    # gradient / KKT
    out["projected_gradient"] = projected_gradient_diagnostics(rho, betas)
    if extra:
        out["extra"] = extra
    return out


def main():
    t0 = time.time()
    cands = []

    def add(name, path, transforms=None):
        cands.append((name, path, transforms))

    cands.append(("W05_r5_cplx", os.path.join(RL, "lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz"), None))
    cands.append(("W02_r3_uniform", os.path.join(RL, "lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz"), None))
    cands.append(("W02_r3_free", os.path.join(RL, "lq-p4l-w02/outputs/ap_dr/pgd_r3_free_s0_final.npz"), None))
    for r in (9, 10, 11, 12):
        cands.append(("W07_r%d_s2" % r,
                      os.path.join(RL, "lq-p4l-w07/outputs/psd_best/best_psd_r%d_s2.npz" % r), "w07"))
    for d, r in ((4, 16), (5, 25), (6, 36)):
        cands.append(("GNS_d%d_r%d" % (d, r),
                      os.path.join(OUT, "candidates", "GNS_d%d_r%d_trace1.npz" % (d, r)), None))

    out = {"gradient_selftest": grad_selftest(),
           "candidates": {}, "note": "diagnostics only; none of these is a code"}
    for name, path, kind in cands:
        if not os.path.exists(path):
            out["candidates"][name] = {"path": path, "MISSING": True}
            continue
        z = np.load(path)
        if kind == "w07":
            rho = z["rho"]
            L = z["L"]
            Y = z["Y"]
            LY = np.einsum("ab,ijbg->ijag", L, Y)
            betas = np.einsum("ijag,ijhg->ijah", LY, LY.conj())
            tr = np.trace(rho).real
            rho = rho / tr
            betas = betas / tr
            extra = {"source_keys": list(z.files), "s_factor_rank": 2,
                     "F_stored": float(z["F"])}
        else:
            rho = z["rho"]
            betas = z["betas"]
            tr = np.trace(rho).real
            rho = rho / tr
            betas = betas / tr
            extra = {"source_keys": list(z.files)}
        rec = diagnose(name, rho, betas, path, extra)
        out["candidates"][name] = rec
        cv = rec["cross_products"]
        pg = rec["projected_gradient"]
        print("%-16s r=%2d cross=%.4e rms=%.4e rankhist=%s tight=%s projgrad_ratio=%.3e F=%.4e" % (
            name, rec["r"], cv["max_fro"], cv["rms_fro"],
            rec["beta_spectra"]["rank_rel_1e-9_hist"],
            rec["rank_budget"]["rel1e-9"]["tight_vertices_sum_eq_r"],
            pg["ratio_projected_over_raw"], pg["F_beta"]), flush=True)
    out["runtime_sec"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "diagnostics.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
