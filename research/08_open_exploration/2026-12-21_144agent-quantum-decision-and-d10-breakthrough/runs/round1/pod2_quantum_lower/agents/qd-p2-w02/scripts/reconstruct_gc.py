#!/usr/bin/env python3
"""Independently reconstruct the CORRECTED site-dependent GNS Gc seeds.

Convention (W07/lead round-2 correction; upper-W08 formula was wrong):
  M2 = full degree-3 moment Gram (540x540), L0 = full localizing matrix at
  site (message 0, vertex 0).  Truncate to top r=d^2 eigenvectors of M2:
    lam (descending), E (540 x r).
  For each site a=(message i, vertex u), let newidx_a be the S_11 x Aut(C7^2)
  permutation of basis indices with newidx_a[0]=0.  Then
    G_a = diag(1/sqrt(lam)) E[newidx_a]^T L0 E[newidx_a] diag(1/sqrt(lam)).
  Note: the failed upper-W08 formula is E[newidx]^T (L0 E)[newidx], which
  collapses to the site-independent E^T L0 E.  Here BOTH E factors are
  permuted and L0 stays fixed, giving genuine site dependence.

Outputs:
  outputs/seeds/gc_raw_d{4,5,6}.npz   (G, Hs, H0, lam)
  outputs/seeds/gc_seed_d{4,5,6}.npz  (rho, betas) normalized Tr rho=1
  outputs/seeds_audit.json
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

import common_paths as CP


def build_newidx(itarget, utarget):
    """Permutation newidx (length 540) for site (itarget, utarget)."""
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
    t = time.time()
    M2 = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    t_build = time.time() - t
    M2 = 0.5 * (M2 + M2.conj().T)
    L0 = 0.5 * (L0 + L0.conj().T)
    evM, evecs = np.linalg.eigh(M2)
    order = np.argsort(evM)[::-1]
    ev_desc = evM[order]
    Efull = evecs[:, order]

    out = {
        "agent": "qd-p2-w02",
        "method": "independent reconstruction of corrected site-dependent Gc",
        "input_json": str(CP.BASE_JSON),
        "input_sha256": CP.sha_file(CP.BASE_JSON),
        "old_npa2_sha256": CP.sha_file(CP.OLD_NPA2),
        "full_M_dim": int(M2.shape[0]),
        "M_min_eig": float(ev_desc[-1]),
        "M_max_eig": float(ev_desc[0]),
        "rank_M_gt_1e-10": int(np.sum(ev_desc > 1e-10)),
        "timing": {"build_M2_L0_s": round(t_build, 2),
                   "eigh_s": round(time.time() - t - t_build, 2)},
        "d": {},
    }
    print(f"M2/L0 built in {t_build:.1f}s; top eig {ev_desc[0]:.6f}, min {ev_desc[-1]:.3e}", flush=True)

    # precompute all newidx permutations once
    perms = {}
    for i in range(11):
        for u in range(CP.NV):
            perms[(i, u)] = build_newidx(i, u)

    for d in (4, 5, 6):
        r = d * d
        td = time.time()
        lam = np.clip(ev_desc[:r], 1e-300, None)
        E = Efull[:, :r]
        inv_sqrt = 1.0 / np.sqrt(lam)
        Gs = np.zeros((11, CP.NV, r, r), dtype=np.complex128)
        for i in range(11):
            for u in range(CP.NV):
                idx = perms[(i, u)]
                Ei = E[idx]                     # (540, r) row-permuted E
                # G = (Ei^T L0 Ei) * outer(inv_sqrt, inv_sqrt)
                A = Ei.conj().T @ L0            # (r, 540)
                B = A @ Ei                     # (r, r)
                G = B * inv_sqrt[:, None] * inv_sqrt[None, :]
                Gs[i, u] = 0.5 * (G + G.conj().T)
        t_extract = time.time() - td
        herm = float(np.max(np.abs(Gs - Gs.conj().swapaxes(-1, -2))))
        evG = np.linalg.eigvalsh(Gs)
        Hs = Gs.sum(axis=1)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        TrH = float(np.trace(H0).real)
        rho = H0 / TrH
        betas = Gs / TrH
        # site variation (true GNS tuple must be site dependent)
        site_var = float(max(np.max(np.abs(Gs[i, u] - Gs[0, 0]))
                             for i in range(11) for u in range(CP.NV)))
        Hdiff = float(np.max(np.abs(Hs - Hs[0][None])))
        v = CP.c7sq.verify_ensemble(rho, betas)
        raw_npz = CP.SEEDS / f"gc_raw_d{d}.npz"
        seed_npz = CP.SEEDS / f"gc_seed_d{d}.npz"
        np.savez_compressed(raw_npz, G=Gs, Hs=Hs, H0=H0, lam=lam)
        np.savez_compressed(seed_npz, rho=rho, betas=betas)
        recd = {
            "d": d, "r": r,
            "lam_top_slice_min": float(lam.min()),
            "min_eig_all_G_raw": float(evG.min()),
            "hermiticity_err_raw": herm,
            "H0_min_eig_raw": float(np.linalg.eigvalsh(H0)[0]),
            "H0_max_eig_raw": float(np.linalg.eigvalsh(H0)[-1]),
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
        }
        # comparison with prior W07 G_direct at r=16
        if d == 4:
            z7 = np.load(CP.PRIOR / "agents/lq-p4l-w07/outputs/gns_r16.npz")
            recd["compare_w07_G_direct_max_abs"] = float(np.max(np.abs(Gs - z7["G_direct"])))
        out["d"][str(d)] = recd
        print(f"d={d} r={r}: mineigG={evG.min():.3e} H0min={recd['H0_min_eig_raw']:.3e} "
              f"TrH={TrH:.6f} sitevar={site_var:.3e} Hdiff={Hdiff:.2e} "
              f"cross={v['cross_product_fro_max']:.6e} sum={v['sum_residual']:.2e} "
              f"time={t_extract:.1f}s", flush=True)
    out["elapsed_s"] = round(time.time() - t0, 2)
    CP.write_json(CP.OUT / "seeds_audit.json", out)
    print("elapsed", out["elapsed_s"], flush=True)


if __name__ == "__main__":
    main()
