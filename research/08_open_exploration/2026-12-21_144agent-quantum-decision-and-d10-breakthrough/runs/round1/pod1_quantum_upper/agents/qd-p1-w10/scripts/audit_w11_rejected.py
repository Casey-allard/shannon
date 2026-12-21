#!/usr/bin/env python3
"""audit_w11_rejected.py -- explain, check by check, why the prior Round-2 w11
npa_degree4 manifest was rejected by the shared verifier v1.1.0.

Read-only input: prior campaign
  2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/
      agents/lq-p4u-w11/outputs/rejected_npa_degree4_w02_X_m11.json
Writes only under this agent's outputs/:
  w11_rejected_verifier_report.json  (raw shared-verifier CLI report)
  w11_rejected_audit.json            (per-failed-check explanation + deep audit)
  W11_REJECTED_AUDIT.md              (human-readable summary)
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent


def find_campaign_root(p: Path):
    for q in [p] + list(p.parents):
        if (q / "checks" / "verify_lower_and_quantum.py").is_file():
            return q
    return None


def main():
    root = find_campaign_root(HERE)
    if root is None:
        raise SystemExit("campaign root not found")
    prior = (root.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" / "round2"
             / "pod4_upper_round2" / "agents" / "lq-p4u-w11" / "outputs"
             / "rejected_npa_degree4_w02_X_m11.json")
    if not prior.is_file():
        raise SystemExit(f"prior manifest not found: {prior}")
    outdir = AGENT / "outputs"
    outdir.mkdir(exist_ok=True)
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    verifier = root / "checks" / "verify_lower_and_quantum.py"
    proc = subprocess.run([sys.executable, "-B", "-W", "error", str(verifier),
                           "--manifest", str(prior)], capture_output=True, text=True, env=env)
    (outdir / "w11_rejected_verifier_report.json").write_text(proc.stdout, encoding="utf-8")
    rep = json.loads(proc.stdout)
    res = rep["results"][0]
    failed = [c["name"] for c in res["checks"] if not c["ok"]]
    passed = [c["name"] for c in res["checks"] if c["ok"]]
    m = json.loads(prior.read_text())
    obj = m["objectives"]
    primal, dual = float(obj["primal"]), float(obj["dual"])
    gap = abs(primal - dual)
    tol = 1e-6 * max(1.0, abs(primal), abs(dual))
    margin = float(m["dual_receipt"]["threshold"]) - dual
    explanations = {
        "solver.status_decisive": (
            "CLARABEL terminated with status 'NumericalError' (12 iterations, 76 s) on the "
            "mode-X m=11 run. The shared verifier accepts only status in {optimal, "
            "optimal_inaccurate, solved}; 'NumericalError' is not a decisive solve. The "
            "raw CLARABEL primal point is therefore not a solution of the SDP."),
        "objectives.primal_dual_agreement": (
            f"primal={primal!r}, dual={dual!r}; |primal-dual|={gap!r} exceeds "
            f"1e-6*max(1,|p|,|d|)={tol!r}. Both numbers are also p=tau(A_a)-scale "
            "values (~1/49 at m=10), NOT an alpha*(C7^2) bound."),
        "residuals.bounded": (
            "The manifest reports residuals beyond the 1e-6 tolerance: "
            "dual_stationarity_linf=0.40750685825062366, "
            "primal_inequality_max_violation=1.3794359743115778e-05, "
            "primal_psd_violation_abs_min_eig=35.369409179721806. Only "
            "primal_equality_max_abs=3.5537574598613484e-08 is within tolerance. "
            "A dual vector with stationarity residual 0.41 is not dual feasible."),
        "psd.min_eigenvalues_bounded": (
            "psd_min_eigenvalues.primal_min_block=-35.369409179721806 < -1e-7: the "
            "reported primal PSD blocks are massively non-PSD (min eigenvalue -35.37). "
            "The dual block envelope (+0.00311) alone does not make the point a "
            "certificate."),
    }
    deep = [
        {"issue": "dual_receipt uses a scalar eigenvalue list, not hash-bound matrices",
         "detail": ("dual_receipt.eigenvalues is a list of 22 scalar minimum eigenvalues of the "
                    "dual blocks. The shared verifier accepts such a list, but it carries no "
                    "matrix data/hashes and no stationarity check, so it cannot establish PSD "
                    "of any dual slack matrix by itself.")},
        {"issue": "threshold/margin bookkeeping is not an alpha* bound",
         "detail": (f"margin = threshold(11.0) - dual({dual!r}) = {margin!r} >= 1e-6 passes "
                    "arithmetically, but the objective is maximize p=tau(A_a) (p~1/49 at m=10), "
                    "not alpha*. A genuine exclusion needs an exact dual certificate with "
                    "D <= 0 (or Farkas infeasibility for m=11), not 11 - D > 0.")},
        {"issue": "no claimed_bound and no exact / rational certificate attached",
         "detail": ("The manifest has no claimed_bound <= 10 and no rational Farkas package. "
                    "Pod 6's exact rational_farkas verifier is the only route to an exact "
                    "exclusion; this float-only manifest cannot be one.")},
        {"issue": "primal is not feasible (PSD violation 35.37), so no strong duality",
         "detail": ("CLARABEL NumericalError trajectory; dual stationarity residual 0.41. "
                    "The saved point is not feasible, not dual feasible, and not optimal.")},
        {"issue": "relaxation level / model caveat",
         "detail": ("mode X = old degree-3 blocks + L_{H^2} only (412 vars); it is a "
                    "relaxation of the fuller K master lift (4,957 vars, 22 blocks), not the "
                    "tightest model. Even a valid mode-X exclusion would need the model to be "
                    "an outer relaxation of true protocols (it is), but this point is not one.")},
        {"issue": "honesty of the artifact itself",
         "detail": ("claim_id contains 'REJECTED-receipt' and note says it is not a claim; "
                    "the prior author did NOT overclaim. The rejection is the correct, "
                    "honest outcome; 0 valid certificates exist in the prior Round-2 upper "
                    "outputs.")},
    ]
    audit = {
        "schema": "w11-rejected-manifest-audit/1",
        "manifest_path": str(prior),
        "manifest_claim_id": m.get("claim_id"),
        "verifier": {"path": str(verifier), "version": rep.get("version"),
                     "returncode": proc.returncode,
                     "summary": rep.get("summary")},
        "result": {"ok": res.get("ok"), "accepted": res.get("accepted"), "status": res.get("status")},
        "failed_checks": failed,
        "failed_check_explanations": [
            {"check": name, "explanation": explanations.get(name, "see raw report")} for name in failed
        ],
        "passed_checks_count": len(passed),
        "total_checks": len(res["checks"]),
        "quantities": {
            "objectives_primal": primal, "objectives_dual": dual,
            "abs_gap": gap, "gap_tolerance": tol,
            "threshold": float(m["dual_receipt"]["threshold"]),
            "margin_threshold_minus_dual": margin,
            "claimed_min_eigenvalue": m["dual_receipt"].get("claimed_min_eigenvalue"),
            "claimed_dual_objective": m["dual_receipt"].get("claimed_dual_objective"),
            "primal_min_block_eig": m["psd_min_eigenvalues"].get("primal_min_block"),
            "dual_min_block_eig": m["psd_min_eigenvalues"].get("dual_min_block"),
            "residuals": m.get("residuals"),
        },
        "deeper_semantic_findings": deep,
        "conclusion": ("REJECTED, correctly. Four shared-verifier checks fail "
                       "(solver.status_decisive, objectives.primal_dual_agreement, "
                       "residuals.bounded, psd.min_eigenvalues_bounded) and the artifact is "
                       "not and does not claim to be an exclusion certificate. No accepted "
                       "npa_degree4 manifest exists in the prior Round-2 upper outputs."),
    }
    (outdir / "w11_rejected_audit.json").write_text(json.dumps(audit, indent=1, sort_keys=True) + "\n",
                                                    encoding="utf-8")
    md = ["# Audit of prior w11 rejected `npa_degree4` manifest", "",
          f"- Manifest: `{prior}`",
          f"- Claim id: `{m.get('claim_id')}`",
          f"- Shared verifier v{rep.get('version')}: **ok={res.get('ok')}**, "
          f"**accepted={res.get('accepted')}**, status `{res.get('status')}`",
          f"- Failed {len(failed)} of {len(res['checks'])} checks: " + ", ".join(f"`{x}`" for x in failed), "",
          "## Failed checks and exact reasons", ""]
    for it in audit["failed_check_explanations"]:
        md.append(f"### `{it['check']}`")
        md.append("")
        md.append(it["explanation"])
        md.append("")
    md += ["## Deeper semantic findings (not enforced by the shared verifier)", ""]
    for it in deep:
        md.append(f"- **{it['issue']}** — {it['detail']}")
    md += ["", "## Bottom line", "", audit["conclusion"], ""]
    (outdir / "W11_REJECTED_AUDIT.md").write_text("\n".join(md), encoding="utf-8")
    print(json.dumps({"ok": True, "failed": failed, "ok_field": res.get("ok"),
                      "accepted": res.get("accepted"),
                      "audit": str(outdir / "w11_rejected_audit.json")}, indent=1))


if __name__ == "__main__":
    main()
