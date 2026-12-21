#!/usr/bin/env python3
"""Reconstruct upper W08's GNS multiplication-operator extraction for d=4,5,6
(ranks r=d^2=16,25,36) from the degree-3 SCS m=11 p=0.0005 pseudo-moment.

Logic reproduced from round1 upper W08 falsifier.py (baseline_audit / gns block):
  L_a[b,c] = tau(A_b A_a A_c) = <v_b, pi(A_a) v_c>
  M2 = V^dag V;  top-r PSD truncation lam,E;
  G_a = diag(1/sqrt(lam)) E^T L_a E diag(1/sqrt(lam)).
All 539 G_(i,u) are obtained from L_{0,0} by the S_m x Aut(C7^2) permutations.

Then for common.verify_ensemble orientation:
  H_i = sum_u G_{(i,u)}; H0 = (H_0 + H_0^*)/2; TrH = Tr H0.
  rho = H0/TrH,  betas[i,u] = G_(i,u)/TrH.
We independently run common.verify_ensemble(rho, betas) and check that the
normalized cross residual equals TrH^{-2} * raw residual (orientation check).
"""
from __future__ import annotations

import json
import time

import numpy as np

import r2lib as L

OFFSETS = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
VERTICES = L.VERT


def main():
    t0 = time.time()
    c7sq = L.c7sq
    mod = L.load_npa2()
    with open(L.INPUT_JSON, "r") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    par = mod.build_parameterization(11)
    M2 = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    evM = np.linalg.eigvalsh(M2)
    evM_sorted = np.sort(evM)[::-1]
    pos = np.clip(evM, 0.0, None)
    pos_sorted = np.sort(pos)[::-1]
    evecs = np.linalg.eigh(M2)[1]
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]

    out = {
        "agent": "lq-p4l-w06",
        "input": str(L.INPUT_JSON.relative_to(L.AGENT)),
        "input_sha256": L.sha_file(L.INPUT_JSON),
        "source_rec": rec.get("source"),
        "full_M_dim": int(M2.shape[0]),
        "M_min_eig": float(evM_sorted[-1]),
        "M_max_eig": float(evM_sorted[0]),
        "rank_M_gt_1e-10": int(np.sum(evM > 1e-10)),
        "d": {},
    }
    # list of confusable ordered pairs (u,v) with M[u,v]=1
    conf_pairs = [(u, v) for u in range(L.NV) for v in range(L.NV) if c7sq.M[u, v] > 0]
    assert len(conf_pairs) == 441

    for d in (4, 5, 6):
        r = d * d
        td = time.time()
        lam = pos_sorted[:r].copy()
        lam[lam <= 0] = 1e-300
        E = Efull[:, :r]
        Bmat = L0 @ E
        inv_sqrt = 1.0 / np.sqrt(lam)

        def G_at(itarget, utarget):
            newidx = np.zeros(1 + 11 * L.NV, dtype=int)
            newidx[0] = 0
            pi = list(range(11))
            if itarget != 0:
                pi[0], pi[itarget] = itarget, 0
            ux, uy = VERTICES[utarget]
            for i2 in range(11):
                for u2, (a, b) in enumerate(VERTICES):
                    vv = ((a + ux) % 7, (b + uy) % 7)
                    newidx[1 + i2 * L.NV + u2] = 1 + pi[i2] * L.NV + c7sq.VERT.index(vv)
            return (E[newidx].T @ Bmat[newidx]) * inv_sqrt[:, None] * inv_sqrt[None, :]

        Gs = np.zeros((11, L.NV, r, r), dtype=complex)
        for i in range(11):
            for u in range(L.NV):
                Gs[i, u] = G_at(i, u)
        herm = float(np.max(np.abs(Gs - np.conj(np.transpose(Gs, (0, 1, 3, 2))))))
        evG = np.linalg.eigvalsh(0.5 * (Gs + np.conj(np.transpose(Gs, (0, 1, 3, 2)))))
        mineig = float(np.min(evG))
        Hs = Gs.sum(axis=1)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        TrH = float(np.trace(H0).real)
        Heig = np.linalg.eigvalsh(H0)
        Hdiff = float(np.max([np.max(np.abs(Hs[i] - Hs[0])) for i in range(11)]))
        raw_orth_max = 0.0
        for (u, v) in conf_pairs:
            nrm = float(np.linalg.norm(Gs[0, u] @ Gs[1, v], "fro"))
            raw_orth_max = max(raw_orth_max, nrm)

        rho = H0 / TrH
        betas = Gs / TrH
        # independent verification using shared common
        tv = time.time()
        ver = c7sq.verify_ensemble(rho, betas)
        ver_time = time.time() - tv
        orientation = {
            "raw_orth_pair01_max_fro": raw_orth_max,
            "normalized_orth_pair01_max_fro": raw_orth_max / (TrH ** 2),
            "verify_cross_product_fro_max": ver["cross_product_fro_max"],
            "ratio_verify_over_raw_scaled": float(ver["cross_product_fro_max"] / max(raw_orth_max / (TrH ** 2), 1e-300)),
            "sum_residual": ver["sum_residual"],
            "sum_residual_rel": ver["sum_residual_rel"],
            "orientation_confirmed": bool(
                abs(ver["cross_product_fro_max"] - raw_orth_max / TrH ** 2) <= 1e-9 * max(1.0, ver["cross_product_fro_max"]) + 1e-15),
        }
        # raw orth_max was pair(0,1) only over all ordered conf pairs; verify covers all i<j.
        recd = {
            "d": d, "r": r,
            "lam_top_slice_min": float(np.min(lam)),
            "min_eig_all_G_raw": mineig,
            "hermiticity_err_raw": herm,
            "H0_min_eig_raw": float(Heig[0]),
            "H0_max_eig_raw": float(Heig[-1]),
            "H0_trace_raw": TrH,
            "max_i_diff_Hi_H0_raw": Hdiff,
            "raw_orth_confusable_pair01_max_fro": raw_orth_max,
            "normalized_orth_pair01_max_fro": raw_orth_max / (TrH ** 2),
            "verify_ensemble": ver,
            "orientation": orientation,
            "seconds_extract": round(time.time() - td, 2),
            "seconds_verify": round(ver_time, 2),
        }
        out["d"][str(d)] = recd
        print(f"d={d} r={r}: min_eig={mineig:.3e} H0_min={Heig[0]:.3e} TrH={TrH:.6f} "
              f"Hdiff={Hdiff:.2e} raw_orth={raw_orth_max:.4e} norm_orth={raw_orth_max/TrH**2:.4e} "
              f"verify_cross={ver['cross_product_fro_max']:.4e} sum_res={ver['sum_residual']:.2e} "
              f"orient={orientation['orientation_confirmed']}", flush=True)

        # save raw and normalized arrays
        L.ARRAYS.mkdir(parents=True, exist_ok=True)
        raw_npz = L.ARRAYS / f"gns_raw_d{d}.npz"
        np.savez_compressed(raw_npz, G=Gs.astype(np.complex128), Hs=Hs.astype(np.complex128),
                            H0=H0.astype(np.complex128), lam=lam)
        norm_npz = L.ARRAYS / f"gns_norm_d{d}.npz"
        np.savez_compressed(norm_npz, rho=rho.astype(np.complex128),
                            betas=betas.astype(np.complex128))
        recd["raw_npz"] = str(raw_npz.relative_to(L.AGENT))
        recd["raw_npz_sha256"] = L.sha_file(raw_npz)
        recd["norm_npz"] = str(norm_npz.relative_to(L.AGENT))
        recd["norm_npz_sha256"] = L.sha_file(norm_npz)
        recd["raw_hash"] = c7sq.hash_array(Gs.astype(np.complex128))
        recd["norm_rho_hash"] = c7sq.hash_array(rho.astype(np.complex128))
        recd["norm_betas_hash"] = c7sq.hash_array(betas.astype(np.complex128))

    out["elapsed_s"] = round(time.time() - t0, 2)
    L.write_json("gns_extract.json", out)
    print("elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
