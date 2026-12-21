#!/usr/bin/env python3
"""Deterministic tests of qd-p2-w21's residual checker and manifest generator.

Runs only inside this agent's outputs/tests directory.  Captures every
subprocess stdout/stderr into outputs/tests/test_log.json.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
YOURDIR = os.path.dirname(HERE)
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
ROOT = os.path.abspath(os.path.join(CAMPAIGN, "..", "..", ".."))
VERIFIER = os.path.join(CAMPAIGN, "checks", "verify_lower_and_quantum.py")
PRIOR = os.path.join(ROOT, "research", "08_open_exploration",
                     "2026-12-21_144agent-lower-and-quantum-breakthrough",
                     "runs", "round2", "pod4_lower_round2")
BEST = os.path.join(PRIOR, "agents", "lq-p4l-w06", "outputs", "arrays", "polished_d6.npz")
NEG = os.path.join(PRIOR, "agents", "lq-p4l-w08", "outputs", "improved", "gns_r16.npz")
PY = sys.executable
TESTS = os.path.join(YOURDIR, "outputs", "tests")
os.makedirs(TESTS, exist_ok=True)
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""


def run(name, cmd, cwd=YOURDIR):
    p = subprocess.run(cmd, cwd=cwd, env=ENV, capture_output=True, text=True)
    rec = {"name": name, "cmd": cmd, "returncode": p.returncode,
           "stdout": p.stdout, "stderr": p.stderr}
    return rec


def main():
    log = []
    # ---- build controls ----
    log.append(run("make_controls", [PY, "-B", "-W", "error", os.path.join(HERE, "make_controls.py")]))

    # ---- standalone residual checker on controls and best prior ----
    def indep_path(*a):
        return os.path.join(TESTS, *a)

    log.append(run("checker_control_m10", [PY, "-B", "-W", "error",
        os.path.join(HERE, "independent_residual.py"),
        "--npz", indep_path("control_m10_classical.npz"), "--effects-key", "effects",
        "--out", indep_path("checker_control_m10.json")]))
    log.append(run("checker_control_m10_yx", [PY, "-B", "-W", "error",
        os.path.join(HERE, "independent_residual.py"),
        "--npz", indep_path("control_m10_classical_yx.npz"), "--effects-key", "effects",
        "--out", indep_path("checker_control_m10_yx.json")]))
    log.append(run("checker_control_m2_rank2", [PY, "-B", "-W", "error",
        os.path.join(HERE, "independent_residual.py"),
        "--npz", indep_path("control_m2_rank2.npz"), "--effects-key", "effects",
        "--out", indep_path("checker_control_m2_rank2.json")]))
    log.append(run("checker_control_m2_rank1", [PY, "-B", "-W", "error",
        os.path.join(HERE, "independent_residual.py"),
        "--npz", indep_path("control_m2_rank1_planted.npz"), "--effects-key", "effects",
        "--out", indep_path("checker_control_m2_rank1.json")]))
    log.append(run("checker_best_prior", [PY, "-B", "-W", "error",
        os.path.join(HERE, "independent_residual.py"),
        "--npz", BEST, "--out", indep_path("checker_polished_d6.json")]))

    # ---- manifest generator: positive controls pass schema ----
    gen = os.path.join(HERE, "povm_manifest.py")
    # m10 classical, canonical xy order
    m10 = indep_path("manifest_control_m10.json")
    log.append(run("gen_control_m10", [PY, "-B", "-W", "error", gen,
        "--npz", indep_path("control_m10_classical.npz"), "--effects-key", "effects",
        "--out", m10, "--claim-id", "qd-p2-w21-control-m10-classical",
        "--claim-type", "povm_control"]))
    log.append(run("verify_control_m10", [PY, "-B", "-W", "error", VERIFIER, "--manifest", m10]))
    # m10 classical, yx order
    m10yx = indep_path("manifest_control_m10_yx.json")
    log.append(run("gen_control_m10_yx", [PY, "-B", "-W", "error", gen,
        "--npz", indep_path("control_m10_classical_yx.npz"), "--effects-key", "effects",
        "--site-order", "yx", "--out", m10yx,
        "--claim-id", "qd-p2-w21-control-m10-classical-yx",
        "--claim-type", "povm_control"]))
    log.append(run("verify_control_m10_yx", [PY, "-B", "-W", "error", VERIFIER, "--manifest", m10yx]))
    # rank-2 m2 control
    m2 = indep_path("manifest_control_m2_rank2.json")
    log.append(run("gen_control_m2_rank2", [PY, "-B", "-W", "error", gen,
        "--npz", indep_path("control_m2_rank2.npz"), "--effects-key", "effects",
        "--out", m2, "--claim-id", "qd-p2-w21-control-m2-rank2",
        "--claim-type", "povm_control"]))
    log.append(run("verify_control_m2_rank2", [PY, "-B", "-W", "error", VERIFIER, "--manifest", m2]))
    # rank-1 m2 planted feasible -> --require-survivor guard passes
    m2r1 = indep_path("manifest_control_m2_rank1_guarded.json")
    log.append(run("gen_control_m2_rank1_guarded", [PY, "-B", "-W", "error", gen,
        "--npz", indep_path("control_m2_rank1_planted.npz"), "--effects-key", "effects",
        "--out", m2r1, "--claim-id", "qd-p2-w21-control-m2-rank1",
        "--claim-type", "povm_control", "--require-survivor"]))
    log.append(run("verify_control_m2_rank1_guarded", [PY, "-B", "-W", "error", VERIFIER,
        "--manifest", m2r1]))

    # ---- negative tests: near-candidate m=11 must not become a claim ----
    # 1) --require-survivor refuses to issue povm_m11_code
    neg_out = indep_path("manifest_REFUSED_nearcand_m11.json")
    log.append(run("gen_nearcand_m11_guarded_MUST_REFUSE", [PY, "-B", "-W", "error", gen,
        "--npz", NEG, "--out", neg_out, "--claim-id", "NEGATIVE-TEST-nearcand-gns-r16",
        "--claim-type", "povm_m11_code", "--require-survivor"]))
    # 2) unguarded bad m=11 manifest -> verifier must reject
    bad_m11 = indep_path("manifest_bad_m11_gns_r16_NEGATIVE_TEST.npz")
    bad_man = indep_path("manifest_bad_m11_gns_r16_NEGATIVE_TEST.json")
    log.append(run("gen_bad_m11_NEGATIVE_TEST", [PY, "-B", "-W", "error", gen,
        "--npz", NEG, "--write-npz", bad_m11, "--out", bad_man,
        "--claim-id", "NEGATIVE-TEST-gns-r16-not-a-claim",
        "--claim-type", "povm_m11_code"]))
    log.append(run("verify_bad_m11_NEGATIVE_TEST", [PY, "-B", "-W", "error", VERIFIER,
        "--manifest", bad_man]))
    # 3) canonical m11 control manifest -> verifier rejects (not a code)
    bad_ctrl = indep_path("manifest_m11_control_negative.json")
    log.append(run("gen_m11_control_negative", [PY, "-B", "-W", "error", gen,
        "--npz", NEG, "--out", bad_ctrl,
        "--claim-id", "NEGATIVE-TEST-gns-r16-control",
        "--claim-type", "povm_control"]))
    log.append(run("verify_m11_control_negative", [PY, "-B", "-W", "error", VERIFIER,
        "--manifest", bad_ctrl]))

    # 4) polished_d6 rank-guard: numeric rank 33 != declared rank 36 -> refuse
    log.append(run("gen_polished_d6_rank_guard_MUST_REFUSE", [PY, "-B", "-W", "error", gen,
        "--npz", BEST, "--out", indep_path("manifest_REFUSED_polished_d6_rank.json"),
        "--claim-id", "NEGATIVE-TEST-polished-d6-rank", "--claim-type", "povm_m11_code"]))

    # ---- Pod-6 relayed verifier v1.1.0 caveat probes -------------------
    # A schema-valid povm_m11_code manifest with absent/null `data` can be
    # reported accepted=true by the copied verifier with NO arrays at all.
    # Our independent data-present guard must reject such manifests.
    sites = [[x, y] for x in range(7) for y in range(7)]
    base_obj = {
        "manifest_kind": "povm_code", "claim_id": "CAVEAT-PROBE-not-a-claim",
        "claim_type": "povm_m11_code", "graph": "C7⊠²", "m": 11, "rank": 1,
        "local_dimension": 1, "sites": sites,
    }
    probe_missing = indep_path("manifest_CAVEAT_PROBE_no_data_key.json")
    with open(probe_missing, "w") as fh:
        json.dump(base_obj, fh, indent=2)
    log.append(run("verify_CAVEAT_PROBE_no_data_key", [PY, "-B", "-W", "error", VERIFIER,
        "--manifest", probe_missing]))
    log.append(run("dataguard_CAVEAT_PROBE_no_data_key_MUST_REJECT", [PY, "-B", "-W", "error", gen,
        "--validate-manifest", probe_missing]))
    obj_null = dict(base_obj); obj_null["claim_id"] = "CAVEAT-PROBE-null-data-not-a-claim"
    obj_null["data"] = None
    probe_null = indep_path("manifest_CAVEAT_PROBE_null_data.json")
    with open(probe_null, "w") as fh:
        json.dump(obj_null, fh, indent=2)
    log.append(run("verify_CAVEAT_PROBE_null_data", [PY, "-B", "-W", "error", VERIFIER,
        "--manifest", probe_null]))
    log.append(run("dataguard_CAVEAT_PROBE_null_data_MUST_REJECT", [PY, "-B", "-W", "error", gen,
        "--validate-manifest", probe_null]))
    # data-present guard accepts a genuinely valid control manifest
    log.append(run("dataguard_control_m10_MUST_ACCEPT", [PY, "-B", "-W", "error", gen,
        "--validate-manifest", m10]))
    # data-present guard rejects the unguarded negative-test m11 manifest?
    # (it has valid data arrays, so the guard passes structurally; the
    #  verifier rejects orthogonality separately -- shown above)
    log.append(run("dataguard_bad_m11_STRUCTURALLY_VALID", [PY, "-B", "-W", "error", gen,
        "--validate-manifest", bad_man]))

    with open(os.path.join(TESTS, "test_log.json"), "w") as fh:
        json.dump(log, fh, indent=2)
    # compact summary
    summary = []
    for rec in log:
        row = {"name": rec["name"], "returncode": rec["returncode"]}
        try:
            out = json.loads(rec["stdout"]) if rec["stdout"].strip().startswith("{") else None
        except Exception:
            out = None
        if out:
            if "results" in out:
                res = out["results"][0]
                row["top_ok"] = out.get("ok")
                row["accepted"] = res.get("accepted"); row["status"] = res.get("status")
                failed = [c.get("name") for c in res.get("checks", []) if not c.get("ok", True)]
                if failed:
                    row["failed_checks"] = failed[:12]
                if res.get("details"):
                    row["details_min"] = {k: res["details"].get(k) for k in (
                        "rho_min_eigenvalue", "effects_min_eigenvalue",
                        "completeness_residual_frobenius_max",
                        "orthogonality_residual_frobenius_max") if k in res["details"]}
            elif "accepted" in out:
                row["ok"] = out.get("ok"); row["accepted"] = out.get("accepted"); row["status"] = out.get("status")
                if out.get("details"):
                    row["details_min"] = {k: out["details"].get(k) for k in (
                        "rho_min_eigenvalue", "effects_min_eigenvalue",
                        "completeness_residual_frobenius_max",
                        "orthogonality_residual_frobenius_max") if k in out["details"]}
                if not out.get("ok", True):
                    failed = [c.get("name") for c in out.get("checks", []) if not c.get("ok", True)]
                    row["failed_checks"] = failed[:12]
            elif "residual_metric" in out:
                row["residual_metric"] = out["residual_metric"]
                row["feasible_numeric_1e-12"] = out["feasible_numeric_1e-12"]
                row["min_eig_rho"] = out["min_eig_rho"]; row["min_eig_beta"] = out["min_eig_beta"]
            elif "data_present_and_valid" in out:
                row["data_present_and_valid"] = out["data_present_and_valid"]
                row["guard_errors"] = out.get("errors")
        summary.append(row)
    with open(os.path.join(TESTS, "test_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
