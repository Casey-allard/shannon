#!/usr/bin/env python3
"""Extract corrected site-dependent Gc seed at d=7 (r=49), same concrete formula
as reconstruct_gc.py:
  Gc(i,u) = D^{-1/2} E_r[newidx]^T L0 E_r[newidx] D^{-1/2}
with E_r = top-49 eigenvectors of M2, D=diag(top-49 eigenvalues).
Saves seeds/gc_raw_d7.npz, seeds/gc_seed_d7.npz and seeds_audit_d7.json.
"""
from __future__ import annotations

import json
import time

import numpy as np

import common_paths as CP


def build_newidx(itarget, utarget):
    newidx = np.zeros(1 + 11 * CP.NV, dtype=int)
    newidx[0] = 0
    pi = list(range(11))
    if itarget != 0:
        pi[0], pi[itarget] = itarget, 0
    ux, uy = CP.VERT[utarget]
    for i2 in range(11):
        for u2, (a, b) in enumerate(CP.VERT):
            vv = ((a + ux) % 7, (b + uy) % 7)
            newidx[1 + i2 * CP.NV + u2] = 1 + pi[i2] * CP.NV + CP.VERT.index(vv)
    assert len(np.unique(newidx)) == 1 + 11 * CP.NV
    return newidx


def main():
    t0 = time.time()
    mod = CP.load_module("old_npa2_sdp", CP.OLD_NPA2)
    with open(CP.BASE_JSON, "r") as f:
        rec = json.load(f)
    X = np.array(rec["x_vector"], dtype=float)
    par = mod.build_parameterization(11)
    M2 = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    M2 = 0.5 * (M2 + M2.conj().T)
    L0 = 0.5 * (L0 + L0.conj().T)
    evM, evecs = np.linalg.eigh(M2)
    order = np.argsort(evM)[::-1]
    ev_desc = evM[order]
    Efull = evecs[:, order]
    d = 7
    r = d * d
    lam = np.clip(ev_desc[:r], 1e-300, None)
    E = Efull[:, :r]
    inv_sqrt = 1.0 / np.sqrt(lam)
    perms = {}
    for i in range(11):
        for u in range(CP.NV):
            perms[(i, u)] = build_newidx(i, u)
    Gs = np.zeros((11, CP.NV, r, r), dtype=np.complex128)
    td = time.time()
    for i in range(11):
        for u in range(CP.NV):
            idx = perms[(i, u)]
            Ei = E[idx]
            A = Ei.conj().T @ L0
            B = A @ Ei
            Gs[i, u] = 0.5 * (B + B.conj().T) * inv_sqrt[:, None] * inv_sqrt[None, :]
    t_extract = time.time() - td
    herm = float(np.max(np.abs(Gs - Gs.conj().swapaxes(-1, -2))))
    evG = np.linalg.eigvalsh(Gs)
    Hs = Gs.sum(axis=1)
    H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
    TrH = float(np.trace(H0).real)
    rho = H0 / TrH
    betas = Gs / TrH
    site_var = float(max(np.max(np.abs(Gs[i, u] - Gs[0, 0]))
                         for i in range(11) for u in range(CP.NV)))
    Hdiff = float(np.max(np.abs(Hs - Hs[0][None])))
    v = CP.c7sq.verify_ensemble(rho, betas)
    raw_npz = CP.SEEDS / f"gc_raw_d{d}.npz"
    seed_npz = CP.SEEDS / f"gc_seed_d{d}.npz"
    np.savez_compressed(raw_npz, G=Gs, Hs=Hs, H0=H0, lam=lam)
    np.savez_compressed(seed_npz, rho=rho, betas=betas)
    out = {
        "agent": "qd-p2-w02", "d": d, "r": r,
        "method": "corrected site-dependent Gc (same concrete formula as d=4,5,6)",
        "lam_top_slice_min": float(lam.min()),
        "min_eig_all_G_raw": float(evG.min()),
        "hermiticity_err_raw": herm,
        "H0_min_eig_raw": float(np.linalg.eigvalsh(H0)[0]),
        "H0_trace_raw": TrH,
        "max_i_diff_Hi_H0_raw": Hdiff,
        "site_variation_max_abs_G": site_var,
        "verify_seed": v,
        "extract_seconds": round(t_extract, 2),
        "raw_npz": str(raw_npz.relative_to(CP.AGENT)),
        "raw_npz_sha256": CP.sha_file(raw_npz),
        "seed_npz": str(seed_npz.relative_to(CP.AGENT)),
        "seed_npz_sha256": CP.sha_file(seed_npz),
        "G_hash": CP.c7sq.hash_array(Gs),
        "elapsed_s": round(time.time() - t0, 2),
    }
    CP.write_json(CP.OUT / "seeds_audit_d7.json", out)
    print(f"d=7 r=49: mineigG={evG.min():.3e} H0min={out['H0_min_eig_raw']:.3e} "
          f"TrH={TrH:.6f} sitevar={site_var:.3e} Hdiff={Hdiff:.2e} "
          f"cross={v['cross_product_fro_max']:.6e} sum={v['sum_residual']:.2e} "
          f"mineigb={v['min_eig_beta']:.3e} mineigr={v['min_eig_rho']:.3e} "
          f"extract={t_extract:.2f}s elapsed={out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
