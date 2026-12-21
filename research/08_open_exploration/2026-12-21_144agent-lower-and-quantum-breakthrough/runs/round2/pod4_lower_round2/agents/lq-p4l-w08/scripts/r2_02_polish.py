#!/usr/bin/env python3
"""R2 W08 -- fast bounded basin/saddle polish of Round-1 near-candidates.

Works directly in PSD beta space with the exact squared-residual objective
    F2(beta) = sum_{i<j} sum_{u~v} || beta_i^u beta_j^v ||_F^2
             = sum_{i<j} sum_{u~v} Tr( (beta_i^u)^2 (beta_j^v)^2 )
and the Hermitian gradient
    G_i^u = sum_{j!=i} sum_{v~u} (beta_i^u (beta_j^v)^2 + (beta_j^v)^2 beta_i^u).
Takes projected-gradient steps with backtracking and retraction to
{beta_i^u >= 0, sum_u beta_i^u = rho common, Tr rho=1} by alternating
batched PSD clipping and exact linear sum-equalisation.

Saves improved arrays + manifests and authoritative common.verify_ensemble
residuals.  Bounded/deterministic; no randomness in the descent (only a
diagnostic random-direction probe seeded fixed).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/r2_02_polish.py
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
AGENT = HERE.parent
OUT = AGENT / "outputs"
IMP = OUT / "improved"
IMP.mkdir(parents=True, exist_ok=True)
LOGS = AGENT / "logs"
CAMPAIGN = HERE.parents[5]
COMMON = CAMPAIGN / "runs" / "round2" / "pod4_lower_round2" / "common"
sys.path.insert(0, str(COMMON))
import c7sq  # noqa: E402

M = c7sq.M
MASK = M > 0


def fast_residual(b):
    """max_{i<j, u~v} ||beta_i^u beta_j^v||_F via Tr(B2_i B2_j)."""
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    B2 = b @ b
    m = b.shape[0]
    maxsq = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            T = np.einsum("uab,vba->uv", B2[i], B2[j])
            mx = float(np.max(T.real[MASK]))
            if mx > maxsq:
                maxsq = mx
    return float(np.sqrt(max(0.0, maxsq)))


def f2_grad(b):
    """F2 and Hermitian beta-space gradient (for Hermitian PSD beta)."""
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    B2 = b @ b
    S2 = np.einsum("uv,jvab->juab", M, B2)
    Stot = S2.sum(axis=0)
    F = 0.0
    for i in range(b.shape[0]):
        F += 0.5 * float(np.real(np.einsum("uab,uab->", B2[i], Stot - S2[i])))
    G = np.zeros_like(b)
    for i in range(b.shape[0]):
        T = Stot - S2[i]
        G[i] = 0.5 * (b[i] @ T + T @ b[i])
    G = 0.5 * (G + np.swapaxes(G.conj(), -1, -2))
    return float(F), G


def project_feasible(b, iters=10):
    """Approximate retraction to PSD + equal message sums + trace 1."""
    b = b.copy()
    m, n, r, _ = b.shape
    for _ in range(iters):
        h = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
        e, V = np.linalg.eigh(h)
        e = np.clip(e, 0.0, None)
        b = (V * e[..., None, :]) @ np.swapaxes(V.conj(), -1, -2)
        s = b.sum(axis=1)
        rho = s.mean(axis=0)
        tr = float(np.trace(rho).real)
        if tr > 0:
            rho = rho / tr
        b = b + (rho[None, None] - s[:, None]) / float(n)
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    return b


def finalize(b):
    """Final projection + exact equalised rho and diagnostics."""
    b = project_feasible(b, 20)
    s = b.sum(axis=1)
    rho = s.mean(axis=0)
    rho = 0.5 * (rho + rho.conj().T)
    # enforce trace 1 on rho and shift sums linearly
    tr = float(np.trace(rho).real)
    if tr > 0:
        rho = rho / tr
    s = b.sum(axis=1)
    b = b + (rho[None, None] - s[:, None]) / 49.0
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    # last PSD guard: clip only if needed, re-equalise lightly
    mine = float(np.min(np.linalg.eigvalsh(b)))
    if mine < -1e-14:
        b = project_feasible(b, 10)
        s = b.sum(axis=1)
        rho = s.mean(axis=0)
        rho = rho / float(np.trace(rho).real)
        b = b + (rho[None, None] - s[:, None]) / 49.0
    return b, rho


def authoritative(rho, b):
    r = c7sq.verify_ensemble(rho, b)
    return {k: r[k] for k in ("residual_metric", "cross_product_fro_max",
                              "sum_residual", "min_eig_rho", "min_eig_beta",
                              "feasible_numeric_1e-12")}


def hash_array(a):
    c = np.ascontiguousarray(a)
    return {"shape": list(c.shape), "dtype": str(c.dtype),
            "sha256": hashlib.sha256(c.tobytes()).hexdigest()}


def polish(name, b0, rho0, steps, lr0, seed):
    t0 = time.time()
    b = project_feasible(b0, 12)
    F0, G = f2_grad(b)
    gn0 = float(np.sqrt(np.sum(np.abs(G) ** 2)))
    # diagnostic random zero-sum direction probe (derivative and curvature)
    rng = np.random.default_rng(seed)
    X = rng.normal(size=b.shape) + 1j * rng.normal(size=b.shape)
    H = 0.5 * (X + np.swapaxes(X.conj(), -1, -2))
    D = H - H.sum(axis=1)[:, None] / 49.0
    D = D / max(float(np.sqrt(np.sum(np.abs(D) ** 2))), 1e-300)
    dir_deriv = float(np.real(np.sum(G.conj() * D)))
    eps = 1e-4
    bp = project_feasible(b + eps * D, 8)
    bm = project_feasible(b - eps * D, 8)
    Fp, _ = f2_grad(bp)
    Fm, _ = f2_grad(bm)
    curv = (Fp + Fm - 2.0 * F0) / (eps * eps)
    del H, X, D, bp, bm
    res_fast0 = fast_residual(b)
    F_start = F0
    lr = lr0
    best_b = b.copy()
    best_F = F0
    best_res = res_fast0
    acc = 0
    for step in range(steps):
        Dstep = G / max(gn0 if step == 0 else float(np.sqrt(np.sum(np.abs(G) ** 2))), 1e-300)
        accepted = False
        for bt in range(7):
            trial = project_feasible(b - lr * Dstep, 8)
            Ft, Gt = f2_grad(trial)
            if Ft < F0 * (1.0 - 1e-13):
                b = trial
                F0 = Ft
                G = Gt
                gn = float(np.sqrt(np.sum(np.abs(G) ** 2)))
                lr = min(lr * 1.15, lr0 * 4.0)
                accepted = True
                acc += 1
                break
            lr *= 0.5
        if not accepted:
            break
        Fchk, _ = f2_grad(b)
        if Fchk < best_F:
            best_F = Fchk
            best_b = b.copy()
            # update fast residual only on improvement (cheap at low r)
            best_res = fast_residual(b)
        if step % 5 == 0:
            print(f"    {name}: step {step} F2={Fchk:.6e} res={best_res:.4e} lr={lr:.3g}", flush=True)
    b, rho = finalize(best_b)
    auth = authoritative(rho, b)
    out = {
        "name": name, "steps_limit": steps, "lr0": lr0, "accepted_steps": acc,
        "start_F2_on_projected": F_start,
        "grad_norm_start": gn0, "random_dir_derivative": dir_deriv,
        "random_dir_curvature_estimate": float(curv),
        "start_fast_residual": res_fast0,
        "polished_fast_residual": float(best_res),
        "baseline_authoritative": authoritative(rho0, b0),
        "polished_authoritative": auth,
        "runtime_sec": round(time.time() - t0, 2),
    }
    npz = IMP / (name + ".npz")
    np.savez(npz, rho=rho.astype(np.complex128), betas=b.astype(np.complex128))
    man = {"name": name, "npz": npz.name,
           "rho": hash_array(rho), "betas": hash_array(b),
           "manifest_basis": "common/c7sq.py verify_ensemble; witness requires residual_metric<1e-12",
           "witness": bool(auth["feasible_numeric_1e-12"]),
           "residual": auth}
    with open(IMP / (name + ".manifest.json"), "w") as fh:
        json.dump(man, fh, indent=1)
    out["saved_npz"] = str(npz.relative_to(AGENT))
    return out


def main():
    t_all = time.time()
    out = {"agent": "lq-p4l-w08", "round": 2, "script": "r2_02_polish.py",
           "note": "GNS used the upper-W08 formula Gu (no conjugation change): normalized residual 2.29078e-5.",
           "results": {}}
    jobs = [
        ("w02_r3_uniform", 30, 0.1, 101),
        ("w05_r5_cplx", 25, 0.1, 102),
        ("w07_r9_s2", 12, 0.05, 103),
        ("w07_r10_s2", 12, 0.05, 104),
        ("w07_r11_s2", 12, 0.05, 105),
        ("w07_r12_s2", 12, 0.05, 106),
        ("gns_r16", 6, 0.02, 107),
    ]
    for name, steps, lr, seed in jobs:
        z = np.load(OUT / "start" / (name + ".npz"))
        rho0, b0 = z["rho"], z["betas"]
        print("== polishing", name, "shape", b0.shape, flush=True)
        out["results"][name] = polish(name, b0, rho0, steps, lr, seed)
        r = out["results"][name]
        print("   ->", name, "baseline", r["baseline_authoritative"]["residual_metric"],
              "polished", r["polished_authoritative"]["residual_metric"], flush=True)
        # save incrementally
        with open(OUT / "polish_results.json", "w") as fh:
            json.dump(out, fh, indent=1)
    out["runtime_sec"] = round(time.time() - t_all, 2)
    with open(OUT / "polish_results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote", OUT / "polish_results.json", "runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
