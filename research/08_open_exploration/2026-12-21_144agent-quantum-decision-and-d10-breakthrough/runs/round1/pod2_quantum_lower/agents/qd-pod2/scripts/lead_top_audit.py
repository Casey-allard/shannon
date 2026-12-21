#!/usr/bin/env python3
"""Lead qd-pod2 final audit of top Pod-2 non-uniform and uniform-artifact arrays.

Uses only the prior shared common/c7sq.py verification helpers (read-only).
Writes agents/qd-pod2/outputs/lead_top_audit.json.
"""
from __future__ import annotations
import importlib.util, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
POD = AGENT.parents[1]
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = next(p for p in POD.parents if p.name == "shannon")
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2"


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


c7 = load_mod("c7sq_prior", PRIOR / "common/c7sq.py")

CANDIDATES = [
    # (label, path relative to pod2/agents, expected uniform branch?)
    ("w02_rlbfgs_d4_r16", "qd-p2-w02/outputs/best/rlbfgs_d4_best.npz", "uniform"),
    ("w02_rlbfgs_d5_r25", "qd-p2-w02/outputs/best/rlbfgs_d5_best.npz", "nonuniform"),
    ("w02_rlbfgs_d6_r36", "qd-p2-w02/outputs/best/rlbfgs_d6_best.npz", "nonuniform"),
    ("w02_rlbfgs_d7_r49", "qd-p2-w02/outputs/best/rlbfgs_d7_r49_best.npz", "nonuniform"),
    ("w03_lbfgs_gc_d4_r16", "qd-p2-w03/outputs/candidates/lbfgs_gc_d4_lbfgs/lbfgs_gc_d4_lbfgs_candidate.npz", "uniform"),
    ("w03_lbfgs_gc_d4_test", "qd-p2-w03/outputs/candidates/lbfgs_gc_d4_test/lbfgs_gc_d4_test_candidate.npz", "nonuniform"),
    ("w03_lbfgs_gc_d5_cont", "qd-p2-w03/outputs/candidates/lbfgs_gc_d5_cont/lbfgs_gc_d5_cont_candidate.npz", "nonuniform"),
    ("w03_lbfgs_gc_d6_cont", "qd-p2-w03/outputs/candidates/lbfgs_gc_d6_cont/lbfgs_gc_d6_cont_candidate.npz", "nonuniform"),
    ("w03_lbfgs_polished_d6", "qd-p2-w03/outputs/candidates/lbfgs_polished_d6_lbfgs/lbfgs_polished_d6_lbfgs_candidate.npz", "uniform"),
    ("w01_pgd_smoke_d4", "qd-p2-w01/outputs/pgd_smoke/gns_gc_d4_pgd2.npz", "nonuniform"),
    ("w01_pgd_smoke_d5", "qd-p2-w01/outputs/pgd_smoke/gns_gc_d5_pgd2.npz", "nonuniform"),
    ("w01_pgd_smoke_d6", "qd-p2-w01/outputs/pgd_smoke/gns_gc_d6_pgd2.npz", "nonuniform"),
    ("w01_canonical_gc_d4", "qd-p2-w01/outputs/canonical/gns_gc_d4_r16.npz", "nonuniform"),
    ("w01_canonical_gc_d5", "qd-p2-w01/outputs/canonical/gns_gc_d5_r25.npz", "nonuniform"),
    ("w01_canonical_gc_d6", "qd-p2-w01/outputs/canonical/gns_gc_d6_r36.npz", "nonuniform"),
]

out = {"metric_definition": "verify_ensemble residual_metric=max(sum_residual,cross_product_fro_max); uniform_dev=max_{i,u}||beta_i^u - rho/49||_F over all messages/sites", "candidates": {}}
for label, rel, branch in CANDIDATES:
    p = POD / "agents" / rel
    if not p.exists():
        out["candidates"][label] = {"path": rel, "missing": True}
        continue
    z = np.load(p)
    if "rho" in z.files and "betas" in z.files:
        rho, b = z["rho"], z["betas"]
    else:
        out["candidates"][label] = {"path": rel, "error": "no rho/betas", "keys": list(z.files)}
        continue
    r = c7.verify_ensemble(rho, b)
    dev = float(np.max(np.abs(b - rho[None, None] / 49.0))) if b.shape[0] == 11 else None
    eig = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    out["candidates"][label] = {
        "path": rel, "intended_branch": branch,
        "r": int(r["r"]), "residual_metric": r["residual_metric"],
        "cross_product_fro_max": r["cross_product_fro_max"],
        "sum_residual": r["sum_residual"],
        "min_eig_rho": r["min_eig_rho"], "min_eig_beta": r["min_eig_beta"],
        "feasible_numeric_1e-12": r["feasible_numeric_1e-12"],
        "uniform_max_dev": dev,
        "rho_eig_min": float(eig[0]), "rho_eig_max": float(eig[-1]),
        "rho_rank_num": int(np.sum(eig > 1e-10)),
        "uniform_floor_at_r": 1.0 / (r["r"] ** 1.5 * 2401.0),
        "classified_uniform_artifact": bool(dev is not None and dev < 1e-8),
    }
    print(f'{label:26s} resid={r["residual_metric"]:.9e} r={r["r"]:2d} dev={dev:.2e} mineig_b={r["min_eig_beta"]:.2e} '
          f'uniform_artifact={out["candidates"][label]["classified_uniform_artifact"]}')

with open(OUT / "lead_top_audit.json", "w") as fh:
    json.dump(out, fh, indent=2)
print("wrote", OUT / "lead_top_audit.json")
