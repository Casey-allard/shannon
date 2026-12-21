#!/usr/bin/env python3
"""Round-2 qd-p2-w19 bounded targeted search for a genuine m=11 zero-error
ensemble (POVM code) seeded from the best Round-1 candidates and from
phase-space / projective seeds.

Two bounded engines:
  (A) direct PSD-beta projected-gradient polish of Round-1 near-candidates
      (w02 r49/r36/r25; objective F2 = sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2,
      retraction to PSD + equal message sums + trace 1 using prior w08
      projected-gradient code);
  (B) K=1 block-frame F2 Adam on Heisenberg-Weyl phase-space projective seeds
      (r=7,8,9,10,11) and on the best saved Round-1 qd-p2-w19 arrays (r=8,11).
All saved arrays are audited with PRIOR/common/c7sq.verify_ensemble.
Diagnostics only; no <1e-12 / certificate claim.
"""
from __future__ import annotations

import importlib.util
import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
OUT = AGENT / "outputs"
ARRAYS = AGENT / "arrays"
LOGS = AGENT / "logs"
OUT.mkdir(parents=True, exist_ok=True)
ARRAYS.mkdir(parents=True, exist_ok=True)

W02_BEST = (CAMPAIGN / "runs" / "round1" / "pod2_quantum_lower" / "agents" /
            "qd-p2-w02" / "outputs" / "best")
W19_R1_ARRAYS = (CAMPAIGN / "runs" / "round1" / "pod2_quantum_lower" / "agents" /
                 "qd-p2-w19" / "arrays")
W19_R1_SCRIPTS = (CAMPAIGN / "runs" / "round1" / "pod2_quantum_lower" / "agents" /
                  "qd-p2-w19" / "scripts")


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S = load_mod("searchlib_r1_w19_r2", W19_R1_SCRIPTS / "searchlib.py")
S.OUT = OUT
S.ARRAYS = ARRAYS
S.LOGS = LOGS
c7sq = S.c7sq


# ---------------------------------------------------------------------------
# Direct PSD-beta projected gradient (adapted from prior lq-p4l-w08 polish)
# ---------------------------------------------------------------------------

def fast_residual(b):
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    B2 = b @ b
    m = b.shape[0]
    maxsq = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            T = np.einsum("uab,vba->uv", B2[i], B2[j])
            mx = float(np.max(T.real[S.MASK]))
            if mx > maxsq:
                maxsq = mx
    return float(np.sqrt(max(0.0, maxsq)))


def f2_grad(b):
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    B2 = b @ b
    S2 = np.einsum("uv,jvab->juab", S.M, B2)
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


def project_feasible(b, iters=6):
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
    b = project_feasible(b, 12)
    s = b.sum(axis=1)
    rho = s.mean(axis=0)
    rho = 0.5 * (rho + rho.conj().T)
    tr = float(np.trace(rho).real)
    if tr > 0:
        rho = rho / tr
    s = b.sum(axis=1)
    b = b + (rho[None, None] - s[:, None]) / 49.0
    b = 0.5 * (b + np.swapaxes(b.conj(), -1, -2))
    return b, rho


def authoritative(rho, b):
    v = c7sq.verify_ensemble(rho.astype(np.complex128), b.astype(np.complex128))
    return {k: v[k] for k in ("residual_metric", "cross_product_fro_max",
                              "sum_residual", "min_eig_rho", "min_eig_beta",
                              "feasible_numeric_1e-12")}


def polish_psd(name, path, r, steps, lr0):
    t0 = time.time()
    z = np.load(path)
    rho0 = np.asarray(z["rho"], dtype=np.complex128)
    b0 = np.asarray(z["betas"], dtype=np.complex128)
    baseline = authoritative(rho0, b0)
    b = project_feasible(b0, 4)
    F0, G = f2_grad(b)
    best_F, best_b = F0, b.copy()
    lr = lr0
    acc = 0
    hist = []
    for step in range(steps):
        Dstep = G / max(float(np.sqrt(np.sum(np.abs(G) ** 2))), 1e-300)
        accepted = False
        for bt in range(5):
            trial = project_feasible(b - lr * Dstep, 4)
            Ft, Gt = f2_grad(trial)
            if Ft < F0 * (1.0 - 1e-13):
                b, F0, G = trial, Ft, Gt
                lr = min(lr * 1.15, lr0 * 4.0)
                accepted = True
                acc += 1
                break
            lr *= 0.5
        if not accepted:
            break
        hist.append(float(F0))
        if F0 < best_F:
            best_F, best_b = F0, b.copy()
        print(f"  {name} step {step} F2={F0:.6e} lr={lr:.3g} accepted={accepted}",
              flush=True)
    bfin, rho = finalize(best_b)
    auth = authoritative(rho, bfin)
    npz = ARRAYS / f"psdpolish_{name}.npz"
    np.savez(npz, rho=rho.astype(np.complex128), betas=bfin.astype(np.complex128))
    out = {
        "name": name, "r": r, "source": str(path), "steps_limit": steps,
        "lr0": lr0, "accepted_steps": acc, "history_F2": hist,
        "baseline_official": baseline, "polished_official": auth,
        "npz": npz.name, "seconds": time.time() - t0,
    }
    print(f"  -> {name}: baseline residual={baseline['residual_metric']:.6e} "
          f"polished={auth['residual_metric']:.6e} ({out['seconds']:.1f}s)",
          flush=True)
    return out


# ---------------------------------------------------------------------------
# Phase-space / projective seeds at K=1
# ---------------------------------------------------------------------------

def weyl_matrices(r):
    w = np.exp(2j * np.pi / r)
    Z = np.diag(w ** np.arange(r))
    X = np.zeros((r, r), dtype=np.complex128)
    for j in range(r):
        X[(j + 1) % r, j] = 1.0
    Ds = {}
    P = np.eye(r, dtype=np.complex128)
    Xpows = [np.linalg.matrix_power(X, a) for a in range(r)]
    Zpows = [np.linalg.matrix_power(Z, b) for b in range(r)]
    for a in range(7):
        for b in range(7):
            Ds[(a, b)] = Xpows[a % r] @ Zpows[b % r]
    return Ds


def weyl_seed(r, rng, variant="random"):
    Ds = weyl_matrices(r)
    W = np.zeros((11, 49, r), dtype=np.complex128)
    # seed vectors g_i in C^r
    if variant == "basis":
        gs = []
        for i in range(11):
            g = np.zeros(r, dtype=np.complex128)
            g[i % r] = 1.0
            gs.append(g)
    else:
        gs = []
        for i in range(11):
            g = rng.normal(size=r) + 1j * rng.normal(size=r)
            g = g / np.linalg.norm(g)
            gs.append(g)
    for i in range(11):
        phases = np.exp(2j * np.pi * rng.random(49))
        for u, (a, b) in enumerate(S.VERT):
            W[i, u, :] = phases[u] * (Ds[(a, b)] @ gs[i])
    return W


def projective_fourier_seed(r, rng):
    """Random projective rank-one frame from Fourier character rows + phases."""
    Wb = np.zeros((49, r), dtype=np.complex128)
    w7 = np.exp(2j * np.pi / 7.0)
    chars = [(p, q) for p in range(7) for q in range(7)]
    idx = rng.choice(len(chars), size=min(r, len(chars)), replace=False)
    for u, (a, b) in enumerate(S.VERT):
        for col, j in enumerate(idx):
            p, q = chars[int(j)]
            Wb[u, col] = w7 ** ((p * a + q * b) % 7) / 7.0
    maps = S._dihedral_aut(rng, "random_aut")
    W = np.zeros((11, 49, r), dtype=np.complex128)
    for i in range(11):
        for u in range(49):
            W[i, u] = Wb[S.VERT_INDEX[maps[i](S.VERT[u])]]
    W = W * np.exp(2j * np.pi * rng.random((11, 49, 1)))
    return W


def main():
    t_all = time.time()
    out = {
        "agent": "qd-p2-w19", "pod": "pod2_vq_model_cert",
        "task": "bounded targeted nonlinear search seeded from Round-1 best + phase-space/projective seeds",
        "status": "numerical_diagnostic_only",
        "psd_polish": {}, "blockframe_adam": {},
    }

    # (A) direct PSD-beta projected gradient on best round-1 candidates
    jobs = [
        ("w02_d7_r49", W02_BEST / "rlbfgs_d7_r49_best_arrays.npz", 49, 3, 0.04),
        ("w02_d6_r36", W02_BEST / "rlbfgs_d6_best_arrays.npz", 36, 5, 0.05),
        ("w02_d5_r25", W02_BEST / "rlbfgs_d5_best_arrays.npz", 25, 8, 0.08),
    ]
    for name, path, r, steps, lr in jobs:
        print(f"== PSD polish {name} (r={r}) ==", flush=True)
        try:
            out["psd_polish"][name] = polish_psd(name, path, r, steps, lr)
        except Exception as exc:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            out["psd_polish"][name] = {"error": type(exc).__name__ + ": " + str(exc)}

    # (B) phase-space / projective seeds, K=1 block frame F2 Adam
    rng = np.random.default_rng(20261222)
    seed_specs = []
    for r in (7, 8, 9, 10, 11):
        seed_specs.append((f"weyl_r{r}_random", r, "weyl_random", None))
        seed_specs.append((f"weyl_r{r}_basis", r, "weyl_basis", None))
        seed_specs.append((f"projective_r{r}", r, "projective", None))
    # best saved Round-1 qd-p2-w19 arrays as additional seeds
    seed_specs.append(("r1_w19_d11_r11", 11, "saved", W19_R1_ARRAYS / "cell_d11_r11_top0.npz"))
    seed_specs.append(("r1_w19_d11_r8", 8, "saved", W19_R1_ARRAYS / "cell_d11_r8_top0.npz"))

    for name, r, kind, saved in seed_specs:
        tt = time.time()
        try:
            if kind == "saved":
                z = np.load(saved)
                Q0 = np.asarray(z["Q"], dtype=np.complex128)
                lam0 = np.asarray(z["lam"], dtype=np.float64)
                # keep only block 0 if the saved Q has K>1 -> convert to K=1 only
                # if higher blocks are numerically zero; else keep Q as is.
                if Q0.shape[2] > 1 and np.max(np.abs(Q0[:, :, 1:, :])) < 1e-14:
                    Q0 = Q0[:, :, :1, :]
                # if K>1 non-negligible, compress rho^1/2 frame rows to K=1
                if Q0.shape[2] > 1:
                    # use rho, betas -> build rank-one per site sqrt factor? skip:
                    # instead optimise the saved general PSD state with a short
                    # K=r-agnostic? Here keep first block and renormalise as seed.
                    Q0 = Q0[:, :, :1, :].copy()
                Q0 = S.orthonormalize_batch(Q0)
            else:
                if kind == "weyl_random":
                    W = weyl_seed(r, rng, "random")
                elif kind == "weyl_basis":
                    W = weyl_seed(r, rng, "basis")
                else:
                    W = projective_fourier_seed(r, rng)
                Q0, lam0 = S.state_from_W(W, r, eps=1e-4)
            res = S.adam_run_f2(Q0, lam0, steps=25, lr=0.03,
                                lr_decay="cosine", min_lr_ratio=0.05)
            rho, betas = S.ensemble_from_Q(res["Q"], res["lam"])
            auth = authoritative(rho, betas)
            npz = ARRAYS / f"targeted_{name}.npz"
            np.savez(npz, Q=res["Q"].astype(np.complex128),
                     lam=res["lam"].astype(np.float64),
                     rho=rho.astype(np.complex128),
                     betas=betas.astype(np.complex128))
            rec = {
                "name": name, "r": r, "kind": kind, "K": int(res["Q"].shape[2]),
                "F2_start": res["Fo0"], "F2_best": res["best_Fo"],
                "F2_final": res["final_Fo"], "official": auth,
                "npz": npz.name, "seconds": time.time() - tt,
            }
            out["blockframe_adam"][name] = rec
            print(f"  {name}: K={rec['K']} F2 {rec['F2_start']:.4e}->"
                  f"{rec['F2_best']:.4e} residual={auth['residual_metric']:.4e} "
                  f"({rec['seconds']:.2f}s)", flush=True)
        except Exception as exc:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            out["blockframe_adam"][name] = {"error": type(exc).__name__ + ": " + str(exc)}

    # summary
    allc = []
    for k, v in out["psd_polish"].items():
        if "polished_official" in v:
            allc.append((v["polished_official"]["residual_metric"], k,
                         v["polished_official"]))
    for k, v in out["blockframe_adam"].items():
        if "official" in v:
            allc.append((v["official"]["residual_metric"], k, v["official"]))
    allc.sort()
    out["summary"] = {
        "best_residual": allc[0][0] if allc else None,
        "best_name": allc[0][1] if allc else None,
        "n_saved": len(allc),
        "n_feasible_1e-12": int(sum(1 for x in allc
                                    if x[2].get("feasible_numeric_1e-12"))),
        "seconds": time.time() - t_all,
        "note": "all float64 numerical diagnostics; no candidate <1e-12, no code claim",
    }
    S.write_json(OUT / "targeted_search.json", out)
    print("wrote", OUT / "targeted_search.json",
          "best", out["summary"]["best_residual"], flush=True)


if __name__ == "__main__":
    main()
