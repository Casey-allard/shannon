#!/usr/bin/env python3
"""Build a complete `npa_degree4` manifest from w02's saved CLARABEL point and
submit it to Pod 6's shared verifier (expected REJECTED).

The w02 mode-X m=11 run `maxp_default` returned CLARABEL status
`NumericalError` with primal PSD block minimum eigenvalue -35.3694 and
inequality violation 1.38e-5.  It is NOT a certificate; this manifest is built
as a red-team rejection fixture to record exactly which shared-verifier checks
fail.  Values are taken from our independent recomputation
(`outputs/w02_X_m11_independent_recheck.json`) and w02's saved arrays/JSON.

Run locked:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/build_rejected_manifest.py
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
R2 = HERE.parent.parent
W02 = R2 / "agents" / "lq-p4u-w02"
OUT = HERE / "outputs"
VERIFIER = (HERE.parents[4] / "checks" / "verify_lower_and_quantum.py")


def main():
    with open(OUT / "w02_X_m11_independent_recheck.json", "r", encoding="utf-8") as fh:
        rc = json.load(fh)
    with open(W02 / "outputs" / "run_X_m11.json", "r", encoding="utf-8") as fh:
        js = json.load(fh)
    run = rc["runs"]["maxp_default"]
    jr = js["runs"]["maxp_default"]
    eigs = [b["min_eig_recomputed"] for b in run["dual"]["blocks"]]
    min_eig = min(eigs)
    dual_obj = float(jr["raw_obj_dual"])
    primal_obj = float(jr["raw_obj_primal"])
    threshold = 11.0
    manifest = {
        "manifest_kind": "npa_degree4",
        "claim_id": "w02-modeX-m11-maxp-default-REJECTED-receipt",
        "claim_type": "upper",
        "level": 4,
        "definition": (
            "Degree-4 NPA clique-localizer lift, mode X = old degree-3 blocks "
            "(392 vars: p, 10 a_d, 10 b_d, 371 third moments) + L_{H^2} block; "
            "412 real variables, 22 realified PSD blocks (old sizes [42,20,12,6,24,12,24,12,48,24,50,49] "
            "plus X sizes [21,10,6,3,12,6,12,6,24,12]); 53 equality rows, 44 inequality rows; "
            "normalization tau=Tr/d, tau(1)=1, tau(H)=1/d; direct CLARABEL 0.11.1 API, "
            "mode-X m=11 run maxp_default. Status NumericalError: REJECTED diagnostic only."
        ),
        "solver": {"name": "CLARABEL", "status": "NumericalError",
                   "raw_status": "NumericalError", "iterations": int(jr.get("iterations", -1)),
                   "wall_time_s": float(jr.get("wall_time_s", float("nan")))},
        "objectives": {"primal": primal_obj, "dual": dual_obj,
                       "gap": abs(primal_obj - dual_obj)},
        "residuals": {
            "primal_equality_max_abs": float(run["primal"]["max_abs_eq_residual"]),
            "primal_inequality_max_violation": float(run["primal"]["max_ineq_violation"]),
            "dual_stationarity_linf": float(run["dual"]["stationarity_inf"]),
            "primal_psd_violation_abs_min_eig": abs(float(run["primal"]["min_block_eig"])),
        },
        "psd_min_eigenvalues": {
            "primal_min_block": float(run["primal"]["min_block_eig"]),
            "dual_min_block": float(run["dual"]["min_dual_block_eig"]),
        },
        "dual_receipt": {
            "threshold": threshold,
            "margin": threshold - dual_obj,
            "claimed_dual_objective": dual_obj,
            "claimed_min_eigenvalue": min_eig,
            "eigenvalues": eigs,
        },
        "note": ("Built only as a red-team REJECTED manifest from the best saved "
                 "CLARABEL mode-X m=11 point. It is not a feasible SDP point and "
                 "not an exclusion certificate."),
        "source": {
            "agent": "lq-p4u-w02",
            "json": "outputs/run_X_m11.json",
            "arrays": "outputs/run_X_m11_arrays.npz",
            "arrays_x_sha256": run["array_hashes"]["x"]["sha256"],
            "arrays_z_sha256": run["array_hashes"]["z"]["sha256"],
            "arrays_s_sha256": run["array_hashes"]["s"]["sha256"],
            "independent_recheck": "outputs/w02_X_m11_independent_recheck.json",
        },
    }
    mp = OUT / "rejected_npa_degree4_w02_X_m11.json"
    with open(mp, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, default=str)
    # locate shared verifier robustly
    ver = None
    for cand in (VERIFIER, HERE.parents[3] / "checks" / "verify_lower_and_quantum.py"):
        if cand.exists():
            ver = cand
            break
    if ver is None:
        raise FileNotFoundError("shared verifier not found")
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1",
                "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    cp = subprocess.run([sys.executable, "-B", "-W", "error", str(ver),
                         "--manifest", str(mp)],
                        cwd=str(ver.parent.parent), env=env,
                        capture_output=True, text=True, timeout=300)
    out_json = OUT / "pod6_verifier_on_rejected_w02_manifest.json"
    try:
        rep = json.loads(cp.stdout)
    except Exception:
        rep = {"parse_error": cp.stdout[-2000:], "returncode": cp.returncode,
               "stderr": cp.stderr[-2000:]}
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump({"returncode": cp.returncode, "report": rep,
                   "stderr_tail": cp.stderr[-2000:]}, fh, indent=2, default=str)
    r0 = (rep.get("results") or [{}])[0] if isinstance(rep, dict) else {}
    print("verifier:", ver)
    print("returncode:", cp.returncode, "ok:", r0.get("ok"),
          "accepted:", r0.get("accepted"), "status:", r0.get("status"))
    failed = [c["name"] for c in r0.get("checks", []) if not c.get("ok")]
    print("failed checks:", failed)
    print("wrote", mp, "and", out_json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
