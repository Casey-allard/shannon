#!/usr/bin/env python3
"""05 -- correction/re-audit of saved candidates after fixing the vectorised
auditor to use the Frobenius norm (as in c7sq.verify_ensemble) rather than the
max-entry norm.  No new optimisation; only re-verification of saved arrays.

Also cross-checks c7sq.verify_ensemble against the corrected wlib.fast_verify
on the r=7 and r=8 saved candidates.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import wlib as W
import c7sq

OUT = os.path.join(os.path.dirname(HERE), "outputs")
Us7 = [W.weyl_ops_7(flux=1)[u] for u in range(49)]
reaudit = {"note": "Frobenius-corrected re-audit of saved 03/04 candidates", "candidates": {}}

# ---------------- 03 saved r=7 seed candidates ----------------
j03p = os.path.join(OUT, "03_direct_covariant_search.json")
j03 = json.load(open(j03p))

for name, key in [("r7_heis_k1", ("r7_heisenberg_direct", "k1")),
                  ("r7_heis_k2", ("r7_heisenberg_direct", "k2")),
                  ("r7_heis_k3", ("r7_heisenberg_direct", "k3")),
                  ("r7_G7_k2", ("r7_G7_clifford_direct", "k2")),
                  ("r7_G7_k3", ("r7_G7_clifford_direct", "k3"))]:
    p = os.path.join(OUT, f"03_{name}_best_seeds.npz")
    C = np.load(p)["C"]
    rho, betas = W.materialize_covariant(C / 49.0, Us7)
    rho = np.eye(7, dtype=np.complex128) / 7.0
    t0 = time.time()
    ver = W.fast_verify(rho, betas)
    rec = {"residual_metric": ver["residual_metric"], "cross_product_fro_max": ver["cross_product_fro_max"],
           "sum_residual": ver["sum_residual"], "min_eig_beta": ver["min_eig_beta"],
           "min_eig_rho": ver["min_eig_rho"], "hermiticity_beta_max": ver["hermiticity_beta_max"],
           "seconds": time.time() - t0}
    # independent cross-check with the shared c7sq.verify_ensemble for the r=7 candidates
    t0 = time.time()
    vc = c7sq.verify_ensemble(rho, betas)
    rec["common_verify_residual_metric"] = vc["residual_metric"]
    rec["common_verify_cross_product_fro_max"] = vc["cross_product_fro_max"]
    rec["common_verify_seconds"] = time.time() - t0
    reaudit["candidates"][name] = rec
    # update json record
    d = j03["experiments"][key[0]][key[1]]
    old = d.get("residual_metric")
    d.update({k: rec[k] for k in ("residual_metric", "cross_product_fro_max", "sum_residual",
                                  "min_eig_beta", "min_eig_rho")})
    d["residual_metric_before_frobenius_fix"] = old
    j03["experiments"][key[0]][key[1]] = d
    print(name, "Frobenius residual", rec["residual_metric"], "common", rec["common_verify_residual_metric"])

# ---------------- 03 saved r=8 theta candidate ----------------
p8 = os.path.join(OUT, "03_r8_noncommuting_best_theta.npz")
z8 = np.load(p8)
th8 = z8["theta"]; chars8 = [tuple(int(v) for v in row) for row in z8["chars"]]
m, L = th8.shape
z = (1.0 / np.sqrt(L)) * np.exp(1j * th8)
C8 = np.einsum("ik,il->ikl", z, z.conj())
Us8 = []
for (x, y) in W.VERT:
    Us8.append(np.diag([W.OMEGA ** ((a * x + b * y) % 7) for (a, b) in chars8]))
rho8, betas8 = W.materialize_covariant(C8 / 49.0, Us8)
rho8 = np.eye(8, dtype=np.complex128) / 8.0
ver8 = W.fast_verify(rho8, betas8)
vc8 = c7sq.verify_ensemble(rho8, betas8)
rec8 = {"residual_metric": ver8["residual_metric"], "cross_product_fro_max": ver8["cross_product_fro_max"],
        "sum_residual": ver8["sum_residual"], "min_eig_beta": ver8["min_eig_beta"],
        "min_eig_rho": ver8["min_eig_rho"],
        "common_verify_residual_metric": vc8["residual_metric"],
        "common_verify_cross_product_fro_max": vc8["cross_product_fro_max"]}
reaudit["candidates"]["r8_noncommuting"] = rec8
d8 = j03["experiments"]["r8_noncommuting_direct_phase"]
old8 = d8.get("residual_metric")
d8.update({k: rec8[k] for k in ("residual_metric", "cross_product_fro_max", "sum_residual",
                                "min_eig_beta", "min_eig_rho")})
d8["residual_metric_before_frobenius_fix"] = old8
print("r8 Frobenius residual", rec8["residual_metric"], "common", rec8["common_verify_residual_metric"])
j03["fast_verify_metric_note"] = (
    "auditor fixed to use Frobenius norm per site (matching c7sq.verify_ensemble); "
    "residual_metric values were corrected by 05_reaudit_frobenius.py. Fo and optimised seeds unchanged.")
W.jdump(j03, j03p)

# ---------------- 04 saved r=49 ensemble ----------------
j04p = os.path.join(OUT, "04_operator_rankone_covariant.json")
j04 = json.load(open(j04p))
ens = np.load(os.path.join(OUT, "04_r49_best_ensemble.npz"))
rho49, betas49 = ens["rho"], ens["betas"]
t0 = time.time()
ver49 = W.fast_verify(rho49, betas49)
rec49 = {"residual_metric": ver49["residual_metric"], "cross_product_fro_max": ver49["cross_product_fro_max"],
         "cross_product_fro_rel": ver49["cross_product_fro_rel"], "sum_residual": ver49["sum_residual"],
         "sum_residual_rel": ver49["sum_residual_rel"], "min_eig_beta": ver49["min_eig_beta"],
         "min_eig_rho": ver49["min_eig_rho"], "hermiticity_beta_max": ver49["hermiticity_beta_max"],
         "hermiticity_rho": ver49["hermiticity_rho"], "feasible_numeric_1e-12": ver49["feasible_numeric_1e-12"],
         "seconds": time.time() - t0}
reaudit["candidates"]["r49_weyl_rankone_best"] = rec49
old49 = j04["best_candidate"].get("residual_metric")
j04["best_candidate"].update(rec49)
j04["best_candidate"]["residual_metric_before_frobenius_fix"] = old49
j04["fast_verify_metric_note"] = (
    "auditor fixed to use Frobenius norm per site (matching c7sq.verify_ensemble); "
    "best_candidate residual values were corrected by 05_reaudit_frobenius.py. "
    "trial residual_est = maxC/2401 is the correct rank-one Frobenius estimate.")
W.jdump(j04, j04p)
print("r49 Frobenius residual", rec49["residual_metric"], "cross", rec49["cross_product_fro_max"],
      "sum", rec49["sum_residual"])

W.jdump(reaudit, os.path.join(OUT, "05_reaudit.json"))
print("wrote outputs/05_reaudit.json")
