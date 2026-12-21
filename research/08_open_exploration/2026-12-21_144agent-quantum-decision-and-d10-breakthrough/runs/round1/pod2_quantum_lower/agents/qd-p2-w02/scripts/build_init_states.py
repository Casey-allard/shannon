#!/usr/bin/env python3
"""Build and save feasible manifold initial states from Gc seeds (d=4,5,6)."""
from __future__ import annotations

import time

import numpy as np

import common_paths as CP
import engine as E


def main():
    out = {}
    for d in (4, 5, 6):
        r = d * d
        z = np.load(CP.SEEDS / f"gc_seed_d{d}.npz")
        betas = z["betas"].astype(np.complex128)
        t0 = time.time()
        L, Vs, info = E.build_state_from_betas(betas, iters=80)
        F, mc, gL, gVs, b = E.obj_grad(L, Vs)
        rho = E.rho_of(L)
        dg = E.diagnostics_from_betas(b, rho)
        ver = CP.c7sq.verify_ensemble(rho, b)
        path = CP.OUT / "init" / f"gc_state_d{d}.npz"
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(path, L=L, Vs=Vs, rho=rho, betas=b)
        rec = {
            "d": d, "r": r, "init_seconds": round(time.time() - t0, 2),
            "F": F, "mc": mc,
            "verify": ver,
            "diag": dg,
            "v_stiefel_err": max(E.v_stiefel_residual(Vs[i]) for i in range(11)),
            "gL_norm": float(np.linalg.norm(gL)),
            "gV_norm": float(np.linalg.norm(gVs)),
            "grad_norm": float(np.sqrt(np.linalg.norm(gL) ** 2 + np.linalg.norm(gVs) ** 2)),
            "state_npz": str(path.relative_to(CP.AGENT)),
            "state_sha256": CP.sha_file(path),
            "cleaned_seed_diag": info["cleaned"],
            "max_factor_err": info["max_factor_err"],
        }
        out[str(d)] = rec
        print(f"d={d}: F={F:.6e} mc={mc:.6e} verify_mc={ver['cross_product_fro_max']:.6e} "
              f"sum={ver['sum_residual']:.2e} mineigb={dg['min_eig_betas']:.2e} "
              f"gnorm={rec['grad_norm']:.3e} time={rec['init_seconds']}s", flush=True)
    CP.write_json(CP.OUT / "init_states.json", out)


if __name__ == "__main__":
    main()
