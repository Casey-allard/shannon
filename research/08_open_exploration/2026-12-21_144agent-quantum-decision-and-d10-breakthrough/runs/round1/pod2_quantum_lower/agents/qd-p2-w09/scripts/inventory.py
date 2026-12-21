#!/usr/bin/env python3
"""Inventory best prior d=4,5,6,7,8 arrays (read-only) and test conversion."""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import engine as E

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2"
R1 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower"
OUT = HERE.parent / "outputs"


def metrics_from_rho_betas(rho, betas):
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    m, nv, r, _ = betas.shape
    sum_res = 0.0
    for i in range(m):
        sum_res = max(sum_res, float(np.max(np.abs(betas[i].sum(axis=0) - rho))))
    cu = np.repeat(np.arange(nv), nv)[E.M.reshape(-1) > 0]
    cv = np.tile(np.arange(nv), nv)[E.M.reshape(-1) > 0]
    worst = 0.0
    for i in range(m):
        Bi = betas[i, cu]
        for j in range(i + 1, m):
            P = np.matmul(Bi, betas[j, cv])
            worst = max(worst, float(np.max(np.linalg.norm(P, axis=(1, 2)))))
    min_eig = min(float(np.min(np.linalg.eigvalsh(0.5 * (b + b.conj().T))))
                  for b in betas.reshape(-1, r, r))
    min_eig_rho = float(np.min(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))))
    return {"sum_residual": float(sum_res),
            "cross_product_fro_max": float(worst),
            "residual_metric": float(max(sum_res, worst)),
            "min_eig_beta": min_eig, "min_eig_rho": min_eig_rho,
            "trace_rho": float(np.trace(rho).real)}


def main():
    t0 = time.time()
    paths = []
    # W11 round2 best blockframe K=r arrays
    for r in (4, 5, 6, 7, 8):
        p = PRIOR / f"agents/lq-p4l-w11/outputs/arrays/r2_blockframe_r{r}_best.npz"
        paths.append(p)
    # W05 round2 arrays r4..r8
    w05 = PRIOR / "agents/lq-p4l-w05/outputs/arrays"
    for r in (4, 5, 6, 7, 8):
        pats = sorted(w05.glob(f"r2_best_{r}_cplx_r{r}_*.npz"))
        paths.extend(pats)
    # W01 round1 K=1 frame best
    for r in (4, 5, 6, 7, 8):
        paths.append(R1 / f"agents/lq-p4l-w01/outputs/best_frames/r{r:02d}_best.npz")
    # W11 round1 blockframe warm/random
    for p in sorted((R1 / "agents/lq-p4l-w11/outputs/arrays").glob("blockframe_r[4-8]_*.npz")):
        paths.append(p)
    # W07 round1 frame_best r9.. no r<=8; add psd r9 not relevant
    recs = []
    for p in paths:
        if not p.exists():
            continue
        try:
            z = np.load(p)
            keys = list(z.files)
            rho = betas = None
            if "rho" in keys and "betas" in keys:
                rho = np.asarray(z["rho"], dtype=np.complex128)
                betas = np.asarray(z["betas"], dtype=np.complex128)
            elif "Q" in keys and "lam" in keys:
                Q = np.asarray(z["Q"], dtype=np.complex128)
                lam = np.asarray(z["lam"], dtype=np.float64)
                if Q.ndim == 3 and Q.shape[1] == E.NV:
                    # W01 convention: rows are w_i^u (vectors)
                    betas = np.einsum("iua,iub->iuab", Q, Q.conj())
                    rho = betas[0].sum(axis=0)
                elif Q.ndim == 4:
                    rho, betas = E.frame_to_betas(Q, lam)
            elif "Y" in keys and "rho" in keys:
                Y = np.asarray(z["Y"], dtype=np.complex128)
                rho = np.asarray(z["rho"], dtype=np.complex128)
                betas = np.matmul(Y, Y.conj().swapaxes(-1, -2))
            elif "A" in keys and "lam" in keys:
                A = np.asarray(z["A"], dtype=np.complex128)
                lam_v = np.asarray(z["lam"], dtype=np.float64)
                if A.ndim == 4 and A.shape[-1] == A.shape[-2]:
                    sl = np.sqrt(lam_v).astype(np.complex128)
                    betas = sl[None, None, :, None] * A * sl[None, None, None, :]
                    rho = np.diag(lam_v.astype(np.complex128))
                    A = None
            z.close()
            if rho is None or betas is None:
                continue
            r = betas.shape[2]
            met = metrics_from_rho_betas(rho, betas)
            recs.append({"path": str(p), "relpath": str(p.relative_to(ROOT)),
                         "r": int(r), "K": int(betas.shape[1] // 1) if False else None,
                         "keys": keys, **met})
        except Exception as e:  # noqa
            recs.append({"path": str(p), "error": repr(e)})
    # best per r
    best = {}
    for rec in recs:
        if "residual_metric" not in rec:
            continue
        r = rec["r"]
        if r not in best or rec["residual_metric"] < best[r]["residual_metric"]:
            best[r] = rec
    # conversion check: W11 r8 best -> prior_to_frame K=8
    checks = []
    for r, K in ((6, 6), (7, 7), (8, 8), (8, 4), (8, 1)):
        p = PRIOR / f"agents/lq-p4l-w11/outputs/arrays/r2_blockframe_r{r}_best.npz"
        if not p.exists():
            continue
        z = np.load(p)
        rho0 = np.asarray(z["rho"], dtype=np.complex128)
        betas0 = np.asarray(z["betas"], dtype=np.complex128)
        z.close()
        Q, lam = E.prior_to_frame(rho0, betas0, r, K, seed=11)
        met = E.metrics_from_Q(Q, lam)
        checks.append({"source": str(p.name), "r": r, "K": K,
                       "Fo": met["Fo"], "cross": met["cross_product_fro_max"],
                       "sum": met["sum_residual"], "min_eig_beta": met["min_eig_beta"],
                       "lam": [float(x) for x in lam]})
    out = {"records": recs, "best_per_r": {str(k): v for k, v in sorted(best.items())},
           "conversion_checks": checks, "elapsed_sec": time.time() - t0}
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "inventory.json", "w") as f:
        json.dump(out, f, indent=2)
    for r, rec in sorted(best.items()):
        print(f"r={r} residual={rec['residual_metric']:.4e} cross={rec['cross_product_fro_max']:.4e} "
              f"min_eig={rec['min_eig_beta']:.2e} {Path(rec['path']).name}")
    print("conversion checks:")
    for c in checks:
        print(f"  r={c['r']} K={c['K']} Fo={c['Fo']:.6g} cross={c['cross']:.4e} sum={c['sum']:.2e}")
    print("elapsed", out["elapsed_sec"])


if __name__ == "__main__":
    main()
