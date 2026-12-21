#!/usr/bin/env python3
"""probe_shared_povm.py -- black-box probe of the published shared verifier's
povm_code acceptance conditions (checks/verify_lower_and_quantum.py).

The shared verifier is only INVOKED here (read-only); every probe manifest and
array file is written inside this agent's directory under shared_probe/.

Probe questions:
  A. Does the shared verifier accept the CLMW beta-operator form
     (sum_u beta_i^u = rho, beta_i^u beta_j^v = 0)?
  B. Does it accept a non-uniform-rho rank-2 toy witness embedded in C7^2?
  C. Does it accept a standard Alice-POVM/state witness (sum_u A_i^u = I,
     A_i^u rho A_j^v = 0 on the support) when A is supplied as "effects"?
     (An independent verifier must accept or explicitly convert it.)
  D. Is the beta-converted form of the same POVM witness accepted?
  E. Does it check declared local_dimension against anything (embedding in
     larger C^D)?

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_shared_povm.py
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]  # .../2026-12-21_144agent-lower-and-quantum-breakthrough
SHARED = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
PROBE = HERE / "shared_probe"
RESULTS = HERE / "results"

SITES = [[x, y] for x in range(7) for y in range(7)]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def confusable(a, b):
    dx = abs(a[0] - b[0])
    dy = abs(a[1] - b[1])
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


def save_case(name, rho, effects, m, rank, local_dimension, claim_type="povm_control",
              sites=None, extra_manifest=None):
    d = PROBE / name
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True, exist_ok=True)
    npz_path = d / "arrays.npz"
    np.savez(npz_path, rho=np.asarray(rho), effects=np.asarray(effects))
    manifest = {
        "manifest_kind": "povm_code",
        "claim_id": "w04-shared-probe-" + name,
        "claim": "w04 black-box probe of shared verifier povm_code conditions",
        "claim_type": claim_type,
        "graph": "C7⊠²",
        "m": int(m),
        "rank": int(rank),
        "local_dimension": int(local_dimension),
        "sites": SITES if sites is None else sites,
        "data": {"path": npz_path.name, "sha256": sha256_file(npz_path),
                 "rho_key": "rho", "effects_key": "effects"},
    }
    if extra_manifest:
        manifest.update(extra_manifest)
    # Use a non-.json suffix so a campaign-wide --scan-dir discovery pass
    # (which walks *.json) never mistakes these probe manifests for submitted
    # POD-4 candidates or reports the intentionally rejected probes as scan
    # failures. The shared verifier accepts any path given to --manifest.
    manifest_path = d / "manifest.probe"
    with open(manifest_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, sort_keys=True)
        fh.write("\n")
    return manifest_path


def run_shared(manifest_path: Path):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(SHARED),
           "--manifest", str(manifest_path)]
    proc = subprocess.run(cmd, cwd=str(CAMPAIGN), env=env, capture_output=True, text=True)
    out = {"returncode": int(proc.returncode), "stderr_tail": proc.stderr[-600:]}
    try:
        rep = json.loads(proc.stdout)
        res = rep["results"][0]
        out["ok"] = bool(res.get("ok"))
        out["accepted"] = bool(res.get("accepted"))
        out["status"] = res.get("status")
        out["failed_checks"] = [c["name"] for c in res.get("checks", []) if not c.get("ok")]
        out["checks_total"] = len(res.get("checks", []))
        out["selected_details"] = {k: v for k, v in res.get("details", {}).items()
                                   if k in ("m", "rank", "rho_dim", "rho_numeric_rank",
                                            "rho_min_eigenvalue", "effects_min_eigenvalue",
                                            "completeness_residual_frobenius_max",
                                            "orthogonality_residual_frobenius_max",
                                            "gram_residual_max_abs",
                                            "confusable_ordered_pairs")}
    except Exception as exc:
        out["parse_error"] = "%s: %s" % (type(exc).__name__, exc)
        out["stdout_tail"] = proc.stdout[-600:]
    return out


def main() -> int:
    if not SHARED.is_file():
        print("shared verifier missing:", SHARED, file=sys.stderr)
        return 2
    RESULTS.mkdir(parents=True, exist_ok=True)
    if PROBE.exists():
        shutil.rmtree(PROBE)
    PROBE.mkdir(parents=True, exist_ok=True)

    u0 = 7 * 0 + 0    # (0,0)
    u14 = 7 * 2 + 0   # (2,0), non-confusable with (0,0)
    assert not confusable(SITES[u0], SITES[u14])

    # ---- rank-1 classical m=10 control (beta form, rho=[1]) ----
    indep = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
    eff10 = np.zeros((10, 49, 1, 1), dtype=np.float64)
    for i, (x, y) in enumerate(indep):
        eff10[i, 7 * x + y, 0, 0] = 1.0
    rho1 = np.array([[1.0]])
    cases = []
    cases.append(("A_control_classical_m10_beta",
                  save_case("A_control_classical_m10_beta", rho1, eff10,
                            m=10, rank=1, local_dimension=1), True, False,
                  "valid beta-operator witness (classical m10) should pass checks"))

    # ---- toy non-uniform rank-2 witness embedded in C7^2, beta form ----
    rho2 = np.diag([9.0 / 25.0, 16.0 / 25.0])
    beta2 = np.zeros((2, 49, 2, 2), dtype=np.float64)
    beta2[0, u0] = np.diag([9.0 / 25.0, 0.0])
    beta2[0, u14] = np.diag([0.0, 16.0 / 25.0])
    beta2[1, u0] = np.diag([0.0, 16.0 / 25.0])
    beta2[1, u14] = np.diag([9.0 / 25.0, 0.0])
    cases.append(("B_control_rank2_nonuniform_beta",
                  save_case("B_control_rank2_nonuniform_beta", rho2, beta2,
                            m=2, rank=2, local_dimension=2), True, False,
                  "valid non-uniform-rho beta witness (rank 2) should pass checks"))

    # ---- same toy as standard Alice-POVM/state witness: A sums to I_2 ----
    alice2 = np.zeros((2, 49, 2, 2), dtype=np.float64)
    e00 = np.array([[1.0, 0.0], [0.0, 0.0]])
    e11 = np.array([[0.0, 0.0], [0.0, 1.0]])
    alice2[0, u0] = e00
    alice2[0, u14] = e11
    alice2[1, u0] = e11
    alice2[1, u14] = e00
    cases.append(("C_alice_povm_toy_form",
                  save_case("C_alice_povm_toy_form", rho2, alice2,
                            m=2, rank=2, local_dimension=2), False, False,
                  "standard POVM/state form (sum A=I, A rho A=0) - shared verifier expects sum=rho"))

    # ---- beta-converted form of the same Alice POVM: beta = R A^T R ----
    R = np.diag([3.0 / 5.0, 4.0 / 5.0])
    beta_from_alice2 = np.zeros_like(alice2)
    for i in range(2):
        for u in (u0, u14):
            beta_from_alice2[i, u] = R @ alice2[i, u].T @ R
    cases.append(("D_toy_beta_from_alice",
                  save_case("D_toy_beta_from_alice", rho2, beta_from_alice2,
                            m=2, rank=2, local_dimension=2), True, False,
                  "beta=rho^{1/2}A^T rho^{1/2} conversion of the toy POVM should pass checks"))

    # ---- m=10 exact POVM fixture converted to float, Alice form ----
    rho10 = 0.25 * np.eye(4, dtype=np.float64)
    alice10 = np.zeros((10, 49, 4, 4), dtype=np.float64)
    for i in range(10):
        for j in range(4):
            alice10[i, 7 * indep[(i + j) % 10][0] + indep[(i + j) % 10][1], j, j] = 1.0
    cases.append(("E_alice_povm_m10_form",
                  save_case("E_alice_povm_m10_form", rho10, alice10,
                            m=10, rank=4, local_dimension=4), False, False,
                  "valid m=10 POVM/state witness (sum A=I_4, A_i rho A_j=0) - shared verifier expects sum=rho"))
    beta10 = 0.25 * alice10
    cases.append(("F_m10_beta_from_alice",
                  save_case("F_m10_beta_from_alice", rho10, beta10,
                            m=10, rank=4, local_dimension=4), True, False,
                  "beta=(1/4)A conversion of the m=10 POVM should pass checks"))

    # ---- local_dimension is only checked as >= rho dimension ----
    cases.append(("G_local_dimension_inflated",
                  save_case("G_local_dimension_inflated", rho1, eff10,
                            m=10, rank=1, local_dimension=999), True, False,
                  "declared local_dimension=999 with 1x1 arrays: probes what local_dimension is checked against"))

    out_cases = []
    all_expected = True
    for name, path, exp_ok, exp_acc, note in cases:
        res = run_shared(path)
        matched = (res.get("ok") == exp_ok and res.get("accepted") == exp_acc)
        all_expected = all_expected and matched
        rec = {"name": name, "manifest": str(path.relative_to(HERE)),
               "note": note, "expected_ok": exp_ok, "expected_accepted": exp_acc,
               "matched_expectation": bool(matched)}
        rec.update(res)
        out_cases.append(rec)
        print("%-34s ok=%-5s accepted=%-5s failed=%s"
              % (name, res.get("ok"), res.get("accepted"), res.get("failed_checks")))

    report = {
        "tool": "w04-shared-povm-probe",
        "shared_verifier": str(SHARED.relative_to(CAMPAIGN)),
        "shared_verifier_sha256": sha256_file(SHARED),
        "all_probe_expectations_met": bool(all_expected),
        "cases": out_cases,
        "findings": [
            "A/B/D/F: the shared povm_code checker accepts the CLMW beta-operator form "
            "(sum_u effects[i,u] = rho, effects[i,u] effects[j,v] = 0 on confusable pairs), "
            "including non-uniform rho and rank-2 controls.",
            "C/E: a standard Alice-POVM/state witness (sum_u A_i^u = I_D, A_i^u rho A_j^v = 0 "
            "on supp(rho), beta_i^u = rho^{1/2}(A_i^u)^T rho^{1/2}) is REJECTED when its A "
            "matrices are supplied as 'effects': the checker computes sum_u effects = I, "
            "compares it to rho != I, and fails 'completeness.equal_sum_to_rho'. The shared "
            "schema's 'effects' are really the CLMW beta operators, not Alice POVM effects. "
            "The schema document should state this explicitly; alternatively accept beta or "
            "support-projected A and convert A -> beta internally.",
            "G: local_dimension is only constrained by local_dimension >= rho dimension; "
            "declaring local_dimension=999 with 1x1 arrays passes. This is mathematically "
            "harmless (the witness lives on the r-dimensional support) but means the declared "
            "local dimension is not validated.",
        ],
    }
    out_path = RESULTS / "shared_povm_probe.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print("all expectations met:", all_expected, "->", out_path)
    return 0 if all_expected else 1


if __name__ == "__main__":
    sys.exit(main())
