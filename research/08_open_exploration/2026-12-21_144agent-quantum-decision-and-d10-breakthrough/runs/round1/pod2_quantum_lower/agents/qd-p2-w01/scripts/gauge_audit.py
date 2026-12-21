#!/usr/bin/env python3
"""Gauge / degeneracy audit of the GNS Gc extraction, plus cluster-complete
truncation controls.

Finding audited here: the moment matrix M2 of the degree-3 SCS pseudo-moment
has large exact (to machine precision) eigenvalue clusters because it is built
from the symmetry-reduced parameterization.  The target ranks r=16,25,36 all
cut through a degenerate cluster:
  r=16: cuts an 8-fold cluster (indices 15..22, takes 2)
  r=25: cuts a 4-fold cluster (indices 23..26, takes 3)
  r=36: cuts a 40-fold cluster (indices 27..66, takes 10)
Therefore the top-r spectral truncation E (and hence Gc) is only defined up to
the choice of a k-dimensional subspace inside the cut eigenspace.  This script
samples that Grassmannian gauge and reports the spread of all metrics.

It also computes "cluster-complete" truncations r in {14,22,26,66} (unions of
whole eigenspaces), whose residual norms and spectra are invariant under basis
changes inside each full cluster.

Writes outputs/gauge_audit.json (no large arrays).
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import time
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR_CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR = PRIOR_CAMPAIGN / "runs/round2/pod4_lower_round2"
PRIOR_R1 = PRIOR_CAMPAIGN / "runs/round1/pod4_quantum_alpha"
BASELINE = PRIOR_R1 / "upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json"
OLD_MOD = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
C7SQ_PATH = PRIOR / "common/c7sq.py"
sys.path.insert(0, str(C7SQ_PATH.parent))
import c7sq  # noqa: E402

N = 49
M_MSG = 11
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}


def herm(x):
    return 0.5 * (x + np.conj(np.swapaxes(x, -1, -2)))


def build_newidx(itarget: int, utarget: int) -> np.ndarray:
    newidx = np.zeros(1 + M_MSG * N, dtype=int)
    newidx[0] = 0
    pi = list(range(M_MSG))
    if itarget != 0:
        pi[0], pi[itarget] = itarget, 0
    ux, uy = VERTICES[utarget]
    for i2 in range(M_MSG):
        for u2, (a, b) in enumerate(VERTICES):
            vv = ((a + ux) % 7, (b + uy) % 7)
            newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + VIDX[vv]
    return newidx


def gc_metrics(E, lam, L0, r, want_gu=False):
    inv_sqrt = 1.0 / np.sqrt(lam)
    Gs = np.empty((M_MSG, N, r, r), dtype=np.complex128)
    for it in range(M_MSG):
        for ut in range(N):
            ni = build_newidx(it, ut)
            Ei = E[ni]
            Gs[it, ut] = (Ei.T @ L0 @ Ei) * inv_sqrt[:, None] * inv_sqrt[None, :]
    herm_err = float(np.max(np.abs(Gs - np.conj(np.transpose(Gs, (0, 1, 3, 2))))))
    Gs = herm(Gs)
    Hs = Gs.sum(axis=1)
    H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
    trH0 = float(np.trace(H0).real)
    rho = H0 / trH0
    betas = Gs / trH0
    v = c7sq.verify_ensemble(rho, betas)
    evH0 = np.linalg.eigvalsh(H0)
    evG = np.linalg.eigvalsh(Gs)
    out = {
        "r": r,
        "Tr_H0_raw": trH0,
        "min_eig_all_G_raw": float(np.min(evG)),
        "H0_min_eig_raw": float(evH0[0]),
        "H0_max_eig_raw": float(evH0[-1]),
        "max_i_diff_Hi_H0_raw": float(np.max([np.max(np.abs(Hs[i] - H0)) for i in range(M_MSG)])),
        "hermiticity_err_raw": herm_err,
        "site_variation_max_abs_raw": float(np.max(np.abs(Gs - Gs[0, 0][None, None]))),
        "residual_metric": v["residual_metric"],
        "cross_product_fro_max": v["cross_product_fro_max"],
        "cross_product_fro_rel": v["cross_product_fro_rel"],
        "sum_residual": v["sum_residual"],
        "sum_residual_rel": v["sum_residual_rel"],
        "min_eig_rho": v["min_eig_rho"],
        "min_eig_beta": v["min_eig_beta"],
        "hermiticity_rho": v["hermiticity_rho"],
        "hermiticity_beta_max": v["hermiticity_beta_max"],
        "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
    }
    if want_gu:
        Bmat = L0 @ E
        ni00 = build_newidx(0, 0)
        Gu = (E[ni00].T @ Bmat[ni00]) * inv_sqrt[:, None] * inv_sqrt[None, :]
        H0u = herm(Gu.sum(axis=1)) if Gu.ndim == 4 else Gu
        # For an r x r constant Gu repeated at all sites, H0u = 49*Gu.
        H0u = herm(49.0 * Gu)
        trH0u = float(np.trace(H0u).real)
        rhou = H0u / trH0u
        betasu = np.broadcast_to(Gu / trH0u, (M_MSG, N, r, r)).copy()
        vu = c7sq.verify_ensemble(rhou, betasu)
        out["Gu"] = {
            "Tr_H0u_raw": trH0u,
            "min_eig_all_Gu_raw": float(np.min(np.linalg.eigvalsh(herm(Gu)))),
            "residual_metric": vu["residual_metric"],
            "cross_product_fro_max": vu["cross_product_fro_max"],
            "min_eig_rho": vu["min_eig_rho"],
            "min_eig_beta": vu["min_eig_beta"],
            "sum_residual": vu["sum_residual"],
        }
    return out


def main():
    t0 = time.time()
    with open(BASELINE, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", str(OLD_MOD))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    par = mod.build_parameterization(M_MSG)
    M2 = mod.build_full_M2(M_MSG, par, X)
    L0 = mod.build_full_L(M_MSG, par, X, 0, 0)
    evM, evecs = np.linalg.eigh(M2)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    ev_desc = evM[order]
    pos_sorted = np.sort(np.clip(evM, 0.0, None))[::-1]

    report = {
        "agent": "qd-p2-w01",
        "note": (
            "Top-r spectral truncations r=16,25,36 cut degenerate eigenvalue clusters of M2; "
            "residual metrics depend on the arbitrary choice of k-plane inside the cut cluster. "
            "Cluster-complete truncations are included as gauge-invariant controls."
        ),
        "eigenvalues_1_based_top40": [float(x) for x in ev_desc[:40]],
        "clusters": [],
        "d_cut": {},
        "cluster_complete": {},
    }
    clusters = []
    start = 0
    for k in range(1, len(ev_desc)):
        if abs(ev_desc[k] - ev_desc[k - 1]) <= 1e-9 * max(abs(ev_desc[k - 1]), 1e-300):
            continue
        clusters.append({"start_1based": start + 1, "end_1based": k, "size": k - start,
                         "value_mean": float(np.mean(ev_desc[start:k]))})
        start = k
    clusters.append({"start_1based": start + 1, "end_1based": len(ev_desc),
                     "size": len(ev_desc) - start, "value_mean": float(np.mean(ev_desc[start:]))})
    report["clusters"] = clusters
    report["cluster_sizes_top80"] = [c["size"] for c in clusters[:12]]

    gauge_counts = {4: 6, 5: 5, 6: 4}
    for d in (4, 5, 6):
        r = d * d
        lam = pos_sorted[:r].copy()
        lam = np.maximum(lam, 1e-300)
        E0 = Efull[:, :r].copy()
        # identify cluster cut by index r-1 (0-based)
        k0 = r - 1
        while k0 > 0 and abs(ev_desc[k0 - 1] - ev_desc[k0]) <= 1e-9 * max(abs(ev_desc[k0]), 1e-300):
            k0 -= 1
        k1 = r - 1
        while k1 + 1 < len(ev_desc) and abs(ev_desc[k1 + 1] - ev_desc[k1]) <= 1e-9 * max(abs(ev_desc[k1]), 1e-300):
            k1 += 1
        cluster_size = k1 - k0 + 1
        taken = r - k0
        cut_info = {
            "r": r, "cluster_start_1based": k0 + 1, "cluster_end_1based": k1 + 1,
            "cluster_size": cluster_size, "taken": taken,
            "cluster_eigenvalue": float(np.mean(ev_desc[k0:k1 + 1])),
            "gauge_note": (
                "E_r[:, k0:r] may be replaced by any orthonormal basis of a "
                f"{taken}-plane in the {cluster_size}-fold cluster span."
            ),
        }
        base = gc_metrics(E0, lam, L0, r, want_gu=True)
        base["gauge"] = "original LAPACK gauge (prior W07 convention)"
        cut_info["baseline_original_gauge"] = base
        gauges = []
        cluster_basis = Efull[:, k0:k1 + 1]
        for g in range(gauge_counts[d]):
            rng = np.random.default_rng(1000 * d + g + 1)
            Z = rng.normal(size=(cluster_size, taken))
            Q, _ = np.linalg.qr(Z)
            Eg = E0.copy()
            Eg[:, k0:r] = cluster_basis @ Q
            orth_err = float(np.max(np.abs(Eg.conj().T @ Eg - np.eye(r))))
            diag_err = float(np.max(np.abs(Eg.conj().T @ M2 @ Eg - np.diag(lam))))
            m = gc_metrics(Eg, lam, L0, r, want_gu=(g == 0))
            m["gauge"] = f"random_gauge_{g}"
            m["seed"] = 1000 * d + g + 1
            m["orthonormality_err"] = orth_err
            m["E_M2_E_minus_diag_max_abs"] = diag_err
            gauges.append(m)
            print("  gauge d=%d g=%d cross=%.6e sum=%.2e mineig_rho=%.3e mineig_beta=%.3e"
                  % (d, g, m["cross_product_fro_max"], m["sum_residual"],
                     m["min_eig_rho"], m["min_eig_beta"]), flush=True)
        cut_info["random_gauges"] = gauges
        keys = ["residual_metric", "cross_product_fro_max", "sum_residual",
                "min_eig_rho", "min_eig_beta", "Tr_H0_raw", "min_eig_all_G_raw",
                "H0_min_eig_raw", "H0_max_eig_raw", "max_i_diff_Hi_H0_raw",
                "site_variation_max_abs_raw"]
        allm = [base] + gauges
        cut_info["spread"] = {
            k: {"min": float(min(m[k] for m in allm)),
                "max": float(max(m[k] for m in allm)),
                "range": float(max(m[k] for m in allm) - min(m[k] for m in allm)),
                "base": float(base[k])}
            for k in keys
        }
        report["d_cut"][str(d)] = cut_info
        print("d=%d baseline cross=%.6e sum=%.2e; gauge cross range [%.6e, %.6e]"
              % (d, base["cross_product_fro_max"], base["sum_residual"],
                 cut_info["spread"]["cross_product_fro_max"]["min"],
                 cut_info["spread"]["cross_product_fro_max"]["max"]), flush=True)

    # cluster-complete truncations: include whole eigenvalue clusters
    cum = 0
    complete_rs = []
    for c in clusters[:12]:
        cum += c["size"]
        if cum in (14, 22, 26, 66):
            complete_rs.append(cum)
    for rc in complete_rs:
        tr = time.time()
        lam = np.maximum(pos_sorted[:rc].copy(), 1e-300)
        E = Efull[:, :rc]
        m = gc_metrics(E, lam, L0, rc, want_gu=True)
        # invariance control: rotate all eigenvectors inside each full cluster by
        # a random orthogonal matrix; residual metric / spectra must be unchanged
        rng = np.random.default_rng(rc)
        Erot = E.copy()
        pos = 0
        for c in clusters:
            sz = c["size"]
            if pos + sz > rc:
                break
            Z = rng.normal(size=(sz, sz))
            Q, _ = np.linalg.qr(Z)
            Erot[:, pos:pos + sz] = E[:, pos:pos + sz] @ Q
            pos += sz
        mrot = gc_metrics(Erot, lam, L0, rc, want_gu=False)
        m["rotation_control"] = {
            "rotated_residual_metric": mrot["residual_metric"],
            "metric_abs_diff": abs(m["residual_metric"] - mrot["residual_metric"]),
            "min_eig_beta_abs_diff": abs(m["min_eig_beta"] - mrot["min_eig_beta"]),
            "Tr_H0_abs_diff": abs(m["Tr_H0_raw"] - mrot["Tr_H0_raw"]),
        }
        report["cluster_complete"][str(rc)] = m
        print("cluster-complete r=%d cross=%.6e metric=%.6e sum=%.2e mineigG=%.3e mineig_rho=%.3e mineig_beta=%.3e (%.1fs)"
              % (rc, m["cross_product_fro_max"], m["residual_metric"], m["sum_residual"],
                 m["min_eig_all_G_raw"], m["min_eig_rho"], m["min_eig_beta"], time.time() - tr),
              flush=True)
    report["runtime_sec"] = round(time.time() - t0, 3)
    out = OUT / "gauge_audit.json"
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("wrote", out, "runtime_sec", report["runtime_sec"], flush=True)


if __name__ == "__main__":
    main()
