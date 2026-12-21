#!/usr/bin/env python3
"""Validate manifold initialization, feasibility and analytic gradient."""
from __future__ import annotations

import json
import time

import numpy as np

import common_paths as CP
import engine as E


def inner(L1, V1, L2, V2):
    return float(np.real(np.vdot(L1, L2)) + np.real(np.vdot(V1, V2)))


def main():
    rng = np.random.default_rng(12345)
    out = {}
    for d in (4, 5, 6):
        r = d * d
        z = np.load(CP.SEEDS / f"gc_seed_d{d}.npz")
        betas = z["betas"].astype(np.complex128)
        rho_seed = z["rho"].astype(np.complex128)
        t0 = time.time()
        L, Vs, info = E.build_state_from_betas(betas, iters=80)
        t_init = time.time() - t0
        rho = E.rho_of(L)
        herm_state = max(E.v_stiefel_residual(Vs[i]) for i in range(11))
        F, mc, gL, gVs, b = E.obj_grad(L, Vs)
        dg = E.diagnostics_from_betas(b, rho)
        # independent common.verify_ensemble on state betas
        ver = CP.c7sq.verify_ensemble(rho, b)
        rec = {
            "d": d, "r": r,
            "init_seconds": round(t_init, 3),
            "cleaned_seed": info["cleaned"],
            "max_factor_err": info["max_factor_err"],
            "v_stiefel_max_err": herm_state,
            "F": F,
            "cross_fro_max_internal": mc,
            "verify": ver,
            "diag": dg,
            "gL_norm": float(np.linalg.norm(gL)),
            "gV_norm": float(np.linalg.norm(gVs)),
            "grad_squared_norm": float(np.linalg.norm(gL) ** 2 + np.linalg.norm(gVs) ** 2),
        }
        print(f"d={d}: init {t_init:.2f}s F={F:.6e} mc={mc:.6e} verify_cross={ver['cross_product_fro_max']:.6e} "
              f"verify_sum={ver['sum_residual']:.2e} mineigb={dg['min_eig_betas']:.2e} mineigr={dg['min_eig_rho']:.2e} "
              f"Stiefel_err={herm_state:.2e} gnorm={np.sqrt(rec['grad_squared_norm']):.3e}", flush=True)

        # finite difference check along random tangent
        if d == 4:
            dL = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
            dL = E.project_L_tangent(L, dL)
            dVs = rng.normal(size=Vs.shape) + 1j * rng.normal(size=Vs.shape)
            for i in range(11):
                dVs[i] = E.project_v_tangent(Vs[i], dVs[i])
            # normalize direction
            nrm = np.sqrt(inner(dL, dVs, dL, dVs))
            dL = dL / nrm
            dVs = dVs / nrm
            pred = inner(gL, gVs, dL, dVs)
            eps_list = [1e-4, 3e-5, 1e-5, 3e-6]
            fd = []
            for eps in eps_list:
                Ln, Vn = E.retract(L, Vs, dL, dVs, eps)
                Fn, _ = E.obj_grad(Ln, Vn, need_mc=False)[:2]
                fd.append((eps, (Fn - F) / eps))
            rec["fd_check"] = {"pred_directional": pred,
                               "fd": [{"eps": e, "dir_deriv": v} for e, v in fd]}
            # also check tangent projection orthogonality to normal directions
            print("  FD pred", pred, "fd", fd, flush=True)
        out[str(d)] = rec
    CP.write_json(CP.OUT / "test_engine.json", out)


if __name__ == "__main__":
    main()
