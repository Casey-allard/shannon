#!/usr/bin/env python3
"""Direct beta-space F2 projected-gradient polish (general PSD beta, r=11).

F2(T) = sum_{i<j} sum_{u~v} ||T_i^u T_j^v||_F^2 = sum_{i<j,u~v} Tr((T_i^u)^2 (T_j^v)^2)
Gradient (Hermitian): G_i^u = 0.5 (T_i^u U_i^u + U_i^u T_i^u),
    U_i^u = sum_{j!=i} sum_{v~u} (T_j^v)^2.
Retraction: projected/batched PSD clip + exact linear sum equalisation to a
common rho with trace 1.  Used for warm starts only; authoritative residual is
common/c7sq.verify_ensemble.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d11lib as d11
M = d11.M
NV = 49
MASK = M > 0
NV_IDX = np.nonzero(MASK)


def f2_grad(T, need_grad=True):
    T = 0.5 * (T + np.swapaxes(T.conj(), -1, -2))
    T2 = np.matmul(T, T)
    S2 = d11.neighbor_sum(T2)
    Stot = S2.sum(axis=0)
    U = Stot[None, :, :, :] - S2
    F = 0.5 * float(np.sum(T2 * np.swapaxes(U, -1, -2)).real)
    if not need_grad:
        return F, None
    G = 0.5 * (np.matmul(T, U) + np.matmul(U, T))
    G = 0.5 * (G + np.swapaxes(G.conj(), -1, -2))
    return F, G


def fast_stats(T):
    """Return (F2, max_cross, sum_res, min_eig_beta) quickly."""
    T = 0.5 * (T + np.swapaxes(T.conj(), -1, -2))
    T2 = np.matmul(T, T)
    F = T2.reshape(T.shape[0], NV, -1)
    sumsq = 0.0
    maxsq = 0.0
    m = T.shape[0]
    for i in range(m):
        for j in range(i + 1, m):
            g = np.real(np.matmul(F[i], F[j].conj().T))
            vals = g[NV_IDX]
            sumsq += float(vals.sum())
            mx = float(vals.max())
            if mx > maxsq:
                maxsq = mx
    rho = T[0].sum(axis=0)
    sumres = max(float(np.max(np.abs(T[i].sum(axis=0) - rho))) for i in range(m))
    mine = float(np.min(np.linalg.eigvalsh(T)))
    return sumsq, float(np.sqrt(max(0.0, maxsq))), sumres, mine


def project_feasible(T, iters=8):
    T = np.array(T, dtype=np.complex128, copy=True)
    m, n, r, _ = T.shape
    for _ in range(iters):
        h = 0.5 * (T + np.swapaxes(T.conj(), -1, -2))
        e, V = np.linalg.eigh(h)
        e = np.clip(e, 0.0, None)
        T = (V * e[..., None, :]) @ np.swapaxes(V.conj(), -1, -2)
        s = T.sum(axis=1)
        rho = s.mean(axis=0)
        tr = float(np.trace(rho).real)
        if tr > 0:
            rho = rho / tr
        T = T + (rho[None, None] - s[:, None]) / float(n)
    T = 0.5 * (T + np.swapaxes(T.conj(), -1, -2))
    return T


def finalize(T, iters=20):
    T = project_feasible(T, iters)
    s = T.sum(axis=1)
    rho = s.mean(axis=0)
    rho = 0.5 * (rho + rho.conj().T)
    tr = float(np.trace(rho).real)
    if tr > 0:
        rho = rho / tr
    s = T.sum(axis=1)
    T = T + (rho[None, None] - s[:, None]) / float(NV)
    T = 0.5 * (T + np.swapaxes(T.conj(), -1, -2))
    mine = float(np.min(np.linalg.eigvalsh(T)))
    if mine < -1e-14:
        T = project_feasible(T, 10)
        s = T.sum(axis=1)
        rho = s.mean(axis=0)
        rho = rho / float(np.trace(rho).real)
        T = T + (rho[None, None] - s[:, None]) / float(NV)
        T = 0.5 * (T + np.swapaxes(T.conj(), -1, -2))
    return T, rho


def polish(T0, steps=200, lr0=0.05, step_seed=0, log_every=10):
    T = project_feasible(T0, 12)
    F, G = f2_grad(T)
    res_fast = fast_stats(T)
    best = {"F": F, "T": T.copy(), "res": res_fast[1], "step": 0}
    lr = lr0
    acc = 0
    hist = []
    for step in range(steps):
        gn = float(np.sqrt(np.sum(np.abs(G) ** 2)))
        if gn < 1e-300:
            break
        d = G / gn
        accepted = False
        for bt in range(10):
            trial = project_feasible(T - lr * d, 8)
            Ft, Gt = f2_grad(trial)
            if Ft < F * (1 - 1e-14):
                T, F, G = trial, Ft, Gt
                lr = min(lr * 1.15, lr0 * 8.0)
                accepted = True
                acc += 1
                break
            lr *= 0.5
        if not accepted:
            break
        if F < best["F"]:
            st = fast_stats(T)
            best = {"F": F, "T": T.copy(), "res": st[1], "step": step + 1,
                    "sum_res": st[2], "min_eig": st[3]}
        if log_every and (step + 1) % log_every == 0:
            hist.append((step + 1, F, lr))
    Tb, rhob = finalize(best["T"])
    v = d11.c7sq.verify_ensemble(rhob, Tb)
    return {"best_F2": float(best["F"]), "best_step": int(best["step"]),
            "accepted_steps": int(acc), "lr_final": float(lr),
            "residual_metric": v["residual_metric"],
            "cross_product_fro_max": v["cross_product_fro_max"],
            "sum_residual": v["sum_residual"],
            "min_eig_beta": v["min_eig_beta"],
            "min_eig_rho": v["min_eig_rho"],
            "feasible_numeric_1e-12": v["feasible_numeric_1e-12"],
            "T": Tb, "rho": rhob, "hist": hist}


if __name__ == "__main__":
    prior = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
    prior1 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents")
    which = sys.argv[1] if len(sys.argv) > 1 else "w08"
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    if which == "w08":
        with np.load(prior / "agents/lq-p4l-w08/outputs/improved/w07_r11_s2.npz") as z:
            rho0 = z["rho"].astype(np.complex128); b0 = z["betas"].astype(np.complex128)
    elif which == "w07":
        with np.load(prior1 / "lq-p4l-w07/outputs/psd_best/best_psd_r11_s2.npz") as z:
            Y = np.asarray(z["Y"], dtype=np.complex128)
            L = np.asarray(z["L"], dtype=np.complex128)
            rho0 = np.asarray(z["rho"], dtype=np.complex128)
            b0 = np.einsum("ab,iubc,dc->iuad", L, np.einsum("iubc,dc->iubd", Y, L.conj())) if False else None
            # W07 convention: beta = L A L^* with A=Y Y^*
            A = np.einsum("iuba,iubc->iuac", Y, Y.conj())
            b0 = np.einsum("ab,iubc,cd->iuad", L, A, L.conj().T)
    else:
        raise SystemExit("unknown")
    t0 = time.time()
    out = polish(b0, steps=steps, lr0=0.05)
    print(which, "start cross", d11.c7sq.verify_ensemble(rho0, b0)["cross_product_fro_max"])
    print({k: v for k, v in out.items() if k not in ("T", "rho", "hist")})
    print("elapsed", time.time() - t0, "hist", out["hist"][:10])
