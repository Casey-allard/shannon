#!/usr/bin/env python3
"""Build feasible manifold initial state for d=7 (r=49) from the Gc seed.

Uses the same alternating-projection clean + whitening + PSD factorization as
build_init_states.py (d=4,5,6), with a bounded projection iteration count so the
r=49 initialization is quick.
"""
from __future__ import annotations

import sys
import time

import numpy as np

import common_paths as CP
import engine as E


def main():
    iters = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    d = 7
    r = 49
    z = np.load(CP.SEEDS / f"gc_seed_d{d}.npz")
    betas = z["betas"].astype(np.complex128)
    t0 = time.time()
    L, Vs, info = E.build_state_from_betas(betas, iters=iters)
    t_init = time.time() - t0
    F, mc, gL, gVs, b = E.obj_grad(L, Vs)
    rho = E.rho_of(L)
    dg = E.diagnostics_from_betas(b, rho)
    ver = CP.c7sq.verify_ensemble(rho, b)
    path = CP.OUT / "init" / f"gc_state_d{d}.npz"
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, L=L, Vs=Vs, rho=rho, betas=b)
    rec = {
        "d": d, "r": r, "projection_iters": iters,
        "init_seconds": round(t_init, 2),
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
    CP.write_json(CP.OUT / "init_state_d7.json", rec)
    print(f"d=7 r=49 iters={iters}: F={F:.6e} mc={mc:.6e} verify_mc={ver['cross_product_fro_max']:.6e} "
          f"sum={ver['sum_residual']:.2e} mineigb={dg['min_eig_betas']:.2e} "
          f"mineigr={dg['min_eig_rho']:.2e} gnorm={rec['grad_norm']:.3e} time={rec['init_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
