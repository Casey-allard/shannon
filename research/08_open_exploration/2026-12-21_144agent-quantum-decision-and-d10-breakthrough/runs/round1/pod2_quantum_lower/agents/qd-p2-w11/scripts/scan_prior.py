#!/usr/bin/env python3
"""Inventory prior (read-only) lower-bound candidates with Schmidt rank <= 10.

Scans the prior campaign Round-2 Pod-4 lower agent arrays and the Round-1
Pod-4 lower rank-one frame arrays.  For every candidate with r in 3..10 we
compute the independent residual metric (matching prior common/c7sq.py) and
the trace-overlap objective Fo_trace = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v).
Writes outputs/prior_inventory.json and outputs/prior_best.npz (the warm-start
arrays, only copy arrays, no source mutation).
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MY = os.path.dirname(HERE)
CAMPAIGN = os.path.abspath(os.path.join(MY, "../../../../.."))
ROOT = os.path.abspath(os.path.join(CAMPAIGN, "../../.."))
assert os.path.basename(CAMPAIGN) == "2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
assert os.path.isfile(os.path.join(ROOT, "PICKUP.md")) or os.path.isdir(os.path.join(ROOT, "research"))
PRIOR_R2 = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
    "runs/round2/pod4_lower_round2/agents")
PRIOR_R1 = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
    "runs/round1/pod4_quantum_alpha/lower/agents")

sys.path.insert(0, HERE)
import lib_d10 as L


def trace_overlap(betas):
    """Fo_trace = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v) (real scalar)."""
    m = betas.shape[0]
    Fo = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            P = np.einsum("uab,vbc->uvac", betas[i], betas[j])
            vals = P[L.CONF_U, L.CONF_V]
            tr = np.trace(vals, axis1=1, axis2=2)
            Fo += 2.0 * float(np.sum(tr.real))
    return Fo


def eval_candidate(rho, betas, check_eigs=True):
    res = L.verify_arrays(rho, betas, check_eigs=check_eigs)
    res["Fo_trace"] = trace_overlap(betas)
    return res


def main():
    t0 = time.time()
    outdir = os.path.join(MY, "outputs")
    os.makedirs(outdir, exist_ok=True)
    records = []
    # ---- round 2 agents: rho + betas arrays ----
    for agent in sorted(os.listdir(PRIOR_R2)):
        adir = os.path.join(PRIOR_R2, agent)
        if not os.path.isdir(adir):
            continue
        for dirpath, _dirs, files in os.walk(adir):
            for fn in files:
                if not fn.endswith(".npz"):
                    continue
                p = os.path.join(dirpath, fn)
                try:
                    with np.load(p, allow_pickle=False) as z:
                        keys = list(z.files)
                        if "rho" not in keys or "betas" not in keys:
                            continue
                        rho_shape = z["rho"].shape
                        bshape = z["betas"].shape
                        if (len(rho_shape) != 2 or rho_shape[0] != rho_shape[1]
                                or len(bshape) != 4 or bshape[0] != 11
                                or bshape[1] != 49
                                or bshape[2] != rho_shape[0]
                                or bshape[3] != rho_shape[0]):
                            continue
                        r = int(rho_shape[0])
                        if not (3 <= r <= 10):
                            continue
                        rho = np.asarray(z["rho"])
                        betas = np.asarray(z["betas"])
                except Exception as e:  # noqa: BLE001
                    records.append({"path": p, "skip": f"load_error: {e}"})
                    continue
                try:
                    res = eval_candidate(rho, betas, check_eigs=True)
                except Exception as e:  # noqa: BLE001
                    records.append({"path": p, "r": r, "skip": f"eval_error: {e}"})
                    continue
                rel = os.path.relpath(p, PRIOR_R2)
                records.append({"path": p, "rel": "r2/" + rel, "source": "r2",
                                "r": r, "keys": keys,
                                "residual_metric": res["residual_metric"],
                                "sum_residual": res["sum_residual"],
                                "cross_product_fro_max": res["cross_product_fro_max"],
                                "min_eig_rho": res["min_eig_rho"],
                                "min_eig_beta": res["min_eig_beta"],
                                "Fo_trace": res["Fo_trace"],
                                "feasible_numeric_1e-12": res["feasible_numeric_1e-12"]})
    # ---- round 1 lower agents: W frame arrays (rank-one) ----
    for agent in sorted(os.listdir(PRIOR_R1)):
        adir = os.path.join(PRIOR_R1, agent)
        if not os.path.isdir(adir):
            continue
        for dirpath, _dirs, files in os.walk(adir):
            for fn in files:
                if not fn.endswith(".npz"):
                    continue
                p = os.path.join(dirpath, fn)
                try:
                    with np.load(p, allow_pickle=False) as z:
                        keys = list(z.files)
                        if "W" not in keys:
                            continue
                        W = np.asarray(z["W"])
                        if W.ndim != 3 or W.shape[0] != 11 or W.shape[1] != 49:
                            continue
                        if W.shape[2] > 10 or W.shape[2] < 3:
                            continue
                except Exception:  # noqa: BLE001
                    continue
                r = int(W.shape[2])
                if True:
                    print("r1", agent, os.path.relpath(p, adir), "r", r, flush=True)
                betas = np.einsum("iuk,iul->iukl", W, W.conj())
                rho = betas[0].sum(axis=0)
                res = eval_candidate(rho, betas, check_eigs=False)
                rel = os.path.relpath(p, PRIOR_R1)
                records.append({"path": p, "rel": "r1/" + rel, "source": "r1",
                                "r": r, "keys": keys,
                                "residual_metric": res["residual_metric"],
                                "sum_residual": res["sum_residual"],
                                "cross_product_fro_max": res["cross_product_fro_max"],
                                "min_eig_rho": None,
                                "min_eig_beta": None,
                                "Fo_trace": res["Fo_trace"],
                                "Fo_dense": L.dense_Fo(W),
                                "feasible_numeric_1e-12": False})
    valid = [x for x in records if "residual_metric" in x]
    best_by_r_res = {}
    best_by_r_Fo = {}
    for r in range(3, 11):
        sub = [x for x in valid if x["r"] == r]
        if not sub:
            continue
        best_by_r_res[str(r)] = min(sub, key=lambda x: x["residual_metric"])
        best_by_r_Fo[str(r)] = min(sub, key=lambda x: x["Fo_trace"])
    summary = {
        "prior_r2_path": PRIOR_R2,
        "prior_r1_path": PRIOR_R1,
        "n_npz_scanned": len(records),
        "n_valid_r3_10": len(valid),
        "n_feasible_1e-12": int(sum(x["feasible_numeric_1e-12"] for x in valid)),
        "best_by_r_residual": best_by_r_res,
        "best_by_r_Fo_trace": best_by_r_Fo,
        "elapsed_sec": time.time() - t0,
        "records": valid,
    }
    with open(os.path.join(outdir, "prior_inventory.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("scanned", len(records), "valid", len(valid), "elapsed", time.time() - t0)
    for r in map(str, range(3, 11)):
        if r in best_by_r_res:
            a = best_by_r_res[r]
            b = best_by_r_Fo[r]
            print(f"r={r}: best residual {a['residual_metric']:.6e} Fo {a['Fo_trace']:.6e} ({a['rel']})")
            if b is not a:
                print(f"      best Fo     {b['Fo_trace']:.6e} residual {b['residual_metric']:.6e} ({b['rel']})")


if __name__ == "__main__":
    main()
