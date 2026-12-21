"""Demonstrate: pinned v1.1.0 povm_code path is float/tolerance-based.

Builds the exact rational rank-2 control (m=2, rho=I/2) in two ways:
  A. exact float64 arrays of the rational control;
  B. the same arrays perturbed by eps = 1e-13 on one off-diagonal pair of
     E_{0,(0,0)} (Hermitian perturbation; PSD strictly violated by ~eps^2,
     completeness violated by ~sqrt(2)*eps, orthogonality violated by ~eps/2).

Then:
  * runs the pinned verifier subprocess on both float manifests;
  * runs the exact Q(zeta_7) check on the exact rational data and on the
    rationalized perturbation eps = 1/10^13.

Expected: pinned verifier accepts BOTH (tolerances 1e-9/1e-12), whereas the
exact Q(zeta_7) path rejects the rationalized perturbation (the perturbed
effect is not PSD exactly, and exact completeness/orthogonality fail).

Writes artifacts into examples/ and prints a deterministic JSON summary.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import cyclotomic_povm as cp
from cyclotomic_povm import (
    Z7, ZERO, ONE, ZETA, mat_zero, mat_eye, mat_scale, mat_diag,
    default_sites, sha256_file, verify_exact_manifest, povm_exact_report,
)

EXAMPLES = HERE / "examples"
CAMP = HERE.parents[4]
VERIFIER = CAMP / "checks" / "verify_lower_and_quantum.py"
SITES = default_sites()
P0, P3 = 0 * 7 + 0, 3 * 7 + 3
EPS = 1e-13


def rational_rank2_control():
    rho = mat_scale(mat_eye(2), Z7("1/2"))
    proj0 = mat_diag([Z7("1/2"), ZERO])
    proj1 = mat_diag([ZERO, Z7("1/2")])
    eff = [[mat_zero(2) for _ in range(49)] for _ in range(2)]
    eff[0][P0] = proj0
    eff[0][P3] = proj1
    eff[1][P0] = proj1
    eff[1][P3] = proj0
    return rho, eff


def to_numpy(rho, eff, eps=0.0):
    import numpy as np
    rho_np = np.zeros((2, 2), dtype=np.complex128)
    for i in range(2):
        for j in range(2):
            rho_np[i, j] = rho[i][j].to_complex()
    eff_np = np.zeros((2, 49, 2, 2), dtype=np.complex128)
    for i in range(2):
        for u in range(49):
            for a in range(2):
                for b in range(2):
                    eff_np[i, u, a, b] = eff[i][u][a][b].to_complex()
    if eps:
        eff_np[0, P0, 0, 1] += eps
        eff_np[0, P0, 1, 0] += eps
    return rho_np, eff_np


def write_float_fixture(stem, rho_np, eff_np):
    import numpy as np
    EXAMPLES.mkdir(parents=True, exist_ok=True)
    npz_path = EXAMPLES / f"float_arrays_{stem}.npz"
    np.savez(npz_path, rho=rho_np, effects=eff_np)
    man = {
        "manifest_kind": "povm_code",
        "claim_id": f"float-control-{stem}",
        "claim_type": "povm_control",
        "graph": "C7⊠²",
        "m": 2,
        "rank": 2,
        "local_dimension": 2,
        "sites": SITES,
        "data": {"path": npz_path.name, "sha256": sha256_file(npz_path)},
    }
    man_path = EXAMPLES / f"float_manifest_{stem}.json"
    man_path.write_text(json.dumps(man, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    return man_path, npz_path


def run_pinned(manifest_path):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER),
           "--manifest", str(manifest_path)]
    proc = subprocess.run(cmd, cwd=str(CAMP), env=env,
                          capture_output=True, text=True, timeout=300)
    if proc.returncode != 0:
        raise RuntimeError(f"verifier rc={proc.returncode}: {proc.stderr[-2000:]}")
    full = json.loads(proc.stdout)
    if len(full.get("results", [])) != 1:
        raise RuntimeError("expected exactly one verifier result")
    return full, full["results"][0]


def exact_perturbed_rational():
    rho, eff = rational_rank2_control()
    eps = Z7("1/10000000000000")  # 1e-13 exactly
    # Hermitian perturbation with symmetric entries; PSD fails at order eps^2.
    eff[0][P0] = [[Z7("1/2"), eps], [eps, ZERO]]
    return rho, eff


def main():
    out = {}
    rho, eff = rational_rank2_control()
    rho_np, eff_np = to_numpy(rho, eff, eps=0.0)
    man_a, npz_a = write_float_fixture("m2_rational_control", rho_np, eff_np)
    full_a, res_a = run_pinned(man_a)
    out["pinned.float_exact_rational_control"] = {
        "ok": res_a["ok"], "accepted": res_a["accepted"], "status": res_a["status"],
        "failed_checks": [c["name"] for c in res_a["checks"] if not c["ok"]],
        "rho_min_eigenvalue": res_a["details"].get("rho_min_eigenvalue"),
        "orthogonality_residual_frobenius_max":
            res_a["details"].get("orthogonality_residual_frobenius_max"),
        "completeness_residual_frobenius_max":
            res_a["details"].get("completeness_residual_frobenius_max"),
    }
    (HERE / "captured_outputs" / "pinned_float_rational_control.json").write_text(
        json.dumps(full_a, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    rho_np_b, eff_np_b = to_numpy(rho, eff, eps=EPS)
    man_b, npz_b = write_float_fixture("m2_rational_control_perturbed_1e-13",
                                       rho_np_b, eff_np_b)
    full_b, res_b = run_pinned(man_b)
    out["pinned.float_perturbed_1e-13"] = {
        "ok": res_b["ok"], "accepted": res_b["accepted"], "status": res_b["status"],
        "failed_checks": [c["name"] for c in res_b["checks"] if not c["ok"]],
        "rho_min_eigenvalue": res_b["details"].get("rho_min_eigenvalue"),
        "effects_min_eigenvalue": res_b["details"].get("effects_min_eigenvalue"),
        "orthogonality_residual_frobenius_max":
            res_b["details"].get("orthogonality_residual_frobenius_max"),
        "orthogonality_residual_max_abs":
            res_b["details"].get("orthogonality_residual_max_abs"),
        "completeness_residual_frobenius_max":
            res_b["details"].get("completeness_residual_frobenius_max"),
    }
    (HERE / "captured_outputs" / "pinned_float_perturbed_1e-13.json").write_text(
        json.dumps(full_b, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Exact Q(zeta_7) path on exact rational control.
    rep_exact = povm_exact_report(rho, effects=eff, m=2, effect_psd_mode="ldl")
    out["exact.rational_control"] = {
        "ok": rep_exact["ok"],
        "failed_gating_checks": [k for k, v in rep_exact["checks"].items()
                                 if v.get("gating", True) and not v["ok"]],
    }
    # Exact Q(zeta_7) path on the rationalized 1e-13 perturbation.
    rho_p, eff_p = exact_perturbed_rational()
    rep_pert = povm_exact_report(rho_p, effects=eff_p, m=2, effect_psd_mode="ldl")
    out["exact.rational_control_perturbed_1e-13"] = {
        "ok": rep_pert["ok"],
        "failed_gating_checks": [k for k, v in rep_pert["checks"].items()
                                 if v.get("gating", True) and not v["ok"]],
        "effects_psd_first": rep_pert["checks"]["effects.psd"].get("first"),
        "completeness_violations":
            rep_pert["checks"]["completeness.per_message_sum_equals_rho"].get("violations"),
        "orthogonality_nonzero_products":
            rep_pert["checks"]["orthogonality.confusable_pairs_zero"].get("nonzero_products"),
    }
    (HERE / "captured_outputs" / "exact_perturbed_report.json").write_text(
        json.dumps(rep_pert, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print(json.dumps(out, indent=2, sort_keys=True))
    expect = (out["pinned.float_exact_rational_control"]["ok"] is True and
              out["pinned.float_perturbed_1e-13"]["ok"] is True and
              out["exact.rational_control"]["ok"] is True and
              out["exact.rational_control_perturbed_1e-13"]["ok"] is False)
    print("DEMONSTRATION_EXPECTED_BEHAVIOR:", expect)
    return 0 if expect else 1


if __name__ == "__main__":
    raise SystemExit(main())
