#!/usr/bin/env python3
"""Exact uniform-ensemble identity audit for prior polished_d4/d5/d6 and the
GNS normalized seeds gns_norm_d4/d5/d6 in
PRIOR/agents/lq-p4l-w06/outputs/arrays/.

For every array pair (rho, betas) this script:
  * reproduces common.verify_ensemble;
  * measures max_{i,u} ||beta_i^u - rho/49||_F;
  * compares the spectra of beta_i^u with eig(rho)/49;
  * checks the exact identity residual_metric == ||rho^2||_F / 2401
    = sqrt(Tr rho^4)/2401 for the uniform ensemble;
  * records pair-residual spread, commutators, ranks;
  * records the uniform-family floors:
      observed   ||rho^2||_F/2401
      rank-r_min 1/(r^(3/2)*2401)  (uniform on full r-space)
      rank-k_obs 1/(k_obs^(3/2)*2401) (uniform on observed support).
No floating point result is a certificate."""
from __future__ import annotations

import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qdl as Q


def audit(tag, path, do_verify=True):
    rho, betas = Q.load_npz(path)
    rho = Q.herm(rho)
    B = Q.herm(betas)
    m, nv, r, _ = B.shape
    rec = {"tag": tag, "path": path, "sha256": Q.sha256_file(path),
           "shape": [m, nv, r], "r": int(r)}
    if do_verify:
        rec["verify_common"] = Q.verify_common(rho, betas)
    U = rho / 49.0
    d = np.array([np.linalg.norm(B[i, u] - U) for i in range(m) for u in range(nv)])
    rec["uniform_distance"] = {
        "max_fro": float(d.max()), "median": float(np.median(d)),
        "max_rel_to_rho_over_49": float(d.max() / np.linalg.norm(U)),
        "rho_over_49_fro": float(np.linalg.norm(U)),
    }
    # eigenvalue comparison for a few betas against eig(rho)/49
    er = np.linalg.eigvalsh(rho)[::-1]
    ev0 = np.linalg.eigvalsh(B[0, 0])[::-1]
    ev_last = np.linalg.eigvalsh(B[-1, -1])[::-1]
    # match beta spectrum to rho/49 via sorted eigenvalues (mod sign of tiny noise)
    rec["spectrum"] = {
        "rho_eigs": [float(x) for x in er],
        "beta00_eigs": [float(x) for x in ev0],
        "beta_last_eigs": [float(x) for x in ev_last],
        "max_abs_eig_diff_beta00_vs_rho_over_49": float(np.max(np.abs(ev0 - er / 49.0))),
        "all_beta_spectra_identical_maxdiff": float(max(
            np.max(np.abs(np.linalg.eigvalsh(B[i, u])[::-1] - ev0))
            for i in range(m) for u in range(nv))),
        "rho_rank_gt_1e-10": int((er > 1e-10).sum()),
        "rho_rank_gt_1e-6": int((er > 1e-6).sum()),
        "rho_trace": float(np.trace(rho).real),
        "rho_min_eig": float(er.min()),
    }
    pr = Q.pair_residuals(B)
    T = pr["T"]
    pred = float(np.sqrt(np.sum(er ** 4)) / 2401.0)
    rec["residual_identity"] = {
        "observed_mc": pr["mc"],
        "||rho^2||_F/2401": pred,
        "abs_diff": float(abs(pr["mc"] - pred)),
        "rel_diff": float(abs(pr["mc"] - pred) / pred),
        "F": pr["F"],
        "F_formula_24255*Tr(rho^4)/2401^2": float(24255.0 * np.sum(er ** 4) / 2401.0 ** 2),
        "Tmin_over_Tmax": float(T.min() / T.max()),
        "all_24255_pair_fro_equal_rel_spread": float((np.sqrt(T.max()) - np.sqrt(T.min())) / np.sqrt(T.max())),
        "n_pairs": int(len(T)),
    }
    # commutator sample
    comm = []
    for i in range(min(3, m)):
        for u in range(min(3, nv)):
            for j in range(i + 1, min(4, m)):
                for v in range(min(2, nv)):
                    comm.append(float(np.linalg.norm(B[i, u] @ B[j, v] - B[j, v] @ B[i, u])))
    rec["commutator_max_sample"] = float(max(comm))
    kobs = int((er > 1e-10).sum())
    rec["uniform_family_floors"] = {
        "observed_rho": pred,
        "uniform_rank_kobs": float(1.0 / (kobs ** 1.5 * 2401.0)),
        "uniform_full_rank_r": float(1.0 / (r ** 1.5 * 2401.0)),
        "note": "uniform beta_i^u=rho/49 gives mc=||rho^2||_F/2401; over trace-1 PSD rho the minimum is sqrt(Tr rho^4)/2401, attained uniquely at rho=I/r: 1/(r^(3/2)*2401).",
    }
    rec["rank_observed"] = kobs
    return rec


def main():
    t0 = time.time()
    base = os.path.join(Q.PRIOR, "agents/lq-p4l-w06/outputs/arrays")
    out = {"agent": "qd-p2-w05",
           "task": "uniform identity audit of prior polished_d4/d5/d6 and gns_norm_d*"}
    for d in (4, 5, 6):
        for stem in (f"polished_d{d}", f"gns_norm_d{d}"):
            tag = stem
            rec = audit(tag, os.path.join(base, stem + ".npz"))
            out[tag] = rec
            v = rec["verify_common"]
            ri = rec["residual_identity"]
            print(f"{tag}: verify_metric={v['residual_metric']:.12e} "
                  f"sum={v['sum_residual']:.3e} mc={ri['observed_mc']:.12e} "
                  f"pred={ri['||rho^2||_F/2401']:.12e} rel={ri['rel_diff']:.2e} "
                  f"uniform_max={rec['uniform_distance']['max_fro']:.2e} "
                  f"rank={rec['rank_observed']} floor_full={rec['uniform_family_floors']['uniform_full_rank_r']:.6e}", flush=True)
    # Also audit prior d4/d5 polished arrays saved by W08 for comparison? Not needed.
    out["seconds"] = round(time.time() - t0, 2)
    Q.write_json("uniform_identity.json", out)
    print("wrote", os.path.join(Q.OUTPUTS, "uniform_identity.json"), "in", out["seconds"], "s")


if __name__ == "__main__":
    main()
