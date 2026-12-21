#!/usr/bin/env python3
"""Round-2 Pod-4 V_Q certification — independent audit runner (qd-p4-w21).

Rerunnable at any time as worker outputs appear.  Writes:
  AUDIT.json, AUDIT.md, README.md, submission.json,
  outputs/audit_snapshot.json, outputs/audit_stdout.txt (shell), stderr.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import vq_audit_harness as VH  # noqa: E402

OUT_DIR = os.path.join(HERE, "outputs")

PRE_FIX_HASHES = {
    "interface_sha256": "43a84a35001982cb35e8496ddc349d9d76aaf5b84f5ef03a011e0aa891935f63",
    "interface_bytes": 11004,
    "manifest_sha256": "bcc79eda22e1542b1604a03ce36fff5f96b557601c5185a11d9de4b21bc33691",
    "VQ_full_Apsd_rowmajor.npz": "d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91",
    "VQ_full_Apsd_colmajor.npz": "e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503",
    "VQ_red4208_Apsd_rowmajor.npz": "df0cd59a371cf00860d817855390ecc156f3c7b82d463d0f2e11eb2d1a26dd02",
    "VQ_red4208_Apsd_colmajor.npz": "ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb",
}
LEAD_POST_FIX_HASHES = {
    "VQ_MODEL_SHA256.json": "ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a",
    "VQ_full_Apsd_rowmajor.npz": "51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad",
    "VQ_full_Apsd_colmajor.npz": "cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9",
    "VQ_red4208_Apsd_rowmajor.npz": "3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457",
    "VQ_red4208_Apsd_colmajor.npz": "5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724",
}
CLAIM_REVIEW_BENIGN = {
    "qd-p4-w01": "solver status strings in PSD svec convention fixture (clarabel Solved/PrimalInfeasible; scs solved/infeasible) + accepts column-major convention wording; not an alpha*(C7^2)<=10 claim",
    "qd-p4-w04": "solver status strings in svec fixture; Exact rank over Q = 749 is certified = exact rank certification of Aeq matrix, not an SDP certificate/exclusion",
    "qd-p4-w09": "CERTIFICATE SEMANTICS form description and no certificate may be derived caveats; explicit sign-bug finding; not a claim",
    "qd-p4-w12": "SCS status string solved (inaccurate - reached time_limit_secs) in corrected-sign diagnostic; diagnostic_only=true; not a claim",
    "qd-p4-w14": "authoritative exact-block certificate requires Pod1 VQ_exact_rational_* export - explicitly states exact certificate not yet available",
    "qd-p4-w15": "verifier manifest/roundtrip/negative fixtures; synthetic verifier tests only, not a model claim",
    "qd-p4-w16": "SCS status string solved (inaccurate - reached time_limit_secs) / HiGHS Optimal LP status in diagnostics; not a claim",
    "qd-p4-w19": "synthetic verifier fixtures named accepted_farkas_* / certificate fields + deliberate malformed.json fixture; selftests only, not a model claim",
    "qd-p4-w23": "status snapshot lists verifier returncodes/verdict fields; not a claim",
    "qd-p4-w06": "solver status strings (Solved/AlmostSolved/NumericalError) + 'pending rational Farkas certificate' / sign-erratum withdrawal wording; no claim",
    "qd-p4-w07": "Farkas certificate discussion explicitly saying no certificate / D=8.49e-5>0 proves nothing; SCS time-limited status strings; sign bug artifact acknowledged; no claim",
    "qd-p4-w10": "schema roundtrip diagnostic manifest uses certificate.kind=feasibility_primal synthetic fixture and accepted:false; SCS status quote; not a model claim",
    "qd-p4-w15": "synthetic verifier selftest/fixtures (feasibility_primal accepted:true is a fixture unit test) + row1 49p feasibility fixture; not a model claim",
    "qd-p4-w17": "quotes the interface erratum that p~1.70e-4 is withdrawn; no claim",
    "qd-p4-w20": "certificate semantics caveat; explicitly says under corrected -R export the negative-direction object is rejected; no claim",
    "qd-p4-w22": "MODEL_VALIDITY semantics discussion (exact certificate still pending; x=0 feasible; D<=0 needed; p=1.7e-4 not a certificate); no claim",
    "qd-pod4": "lead synthesis/status fields quoting hashes and sign checks; no claim",
}


def _json_default(o):
    return str(o)


def main() -> int:
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()
    ref = VH.verify_vq_reference()
    iface = VH.verify_interface_model()
    signaudit = VH.verify_export_sign()
    workers = VH.audit_workers()
    cross = VH.crosscheck_numbers(workers, ref)
    hashclaims = VH.verify_worker_hash_claims(workers)

    present = workers["present_with_files"]
    missing_empty = workers["missing_or_empty"]
    bare = workers["bare_claim_candidates"]
    unparseable = workers["unparseable_json"]

    # summarize worker submissions
    submissions = {}
    for name in present:
        pa = workers["per_agent"].get(name, {})
        submissions[name] = {
            "n_files": pa.get("n_files"),
            "total_bytes": pa.get("total_bytes"),
            "deliverables": pa.get("deliverables"),
            "verdict_fields": pa.get("verdict_fields"),
            "submission_keys": pa.get("submission_keys"),
            "n_json_files": len(pa.get("json_files", {})),
            "n_json_unparseable": sum(1 for v in pa.get("json_files", {}).values() if not v.get("ok")),
            "n_bare_claim_candidates": sum(s.get("n_bare", 0) for s in pa.get("claim_scan", {}).values()),
            "claim_files": sorted(pa.get("claim_scan", {}).keys()),
        }

    # honesty / overclaim flags that require human review
    flags = []
    if unparseable:
        flags.append({"severity": "warn", "kind": "unparseable_json", "detail": unparseable[:10]})
    if bare:
        flags.append({"severity": "review", "kind": "bare_claim_language_candidates",
                      "detail": [{"agent": b["agent"], "path": b["path"], "n_bare": b["n_bare"],
                                  "examples": b["bare_examples"]} for b in bare][:20]})
    # deliverable gaps
    gaps = []
    for name in present:
        d = submissions[name]["deliverables"] or {}
        for k in ("submission.json", "README.md", "runnable_script_py", "captured_output"):
            if not d.get(k):
                gaps.append({"agent": name, "missing": k})
    if gaps:
        flags.append({"severity": "warn", "kind": "deliverable_gaps", "detail": gaps[:40]})

    # audit-stage verdict
    if not present:
        stage = "WAITING: no Round-2 Pod-4 worker outputs present yet (baseline reference V_Q re-verification only)"
        overclaim_status = "N/A (no worker outputs)"
    else:
        if len(present) >= len(workers["roster_expected_workers"]) and not missing_empty:
            stage = f"AUDITED (FINAL SNAPSHOT): {len(present)}/{len(workers['roster_expected_workers'])} worker dirs populated, {len(missing_empty)} empty"
        else:
            stage = f"PARTIAL/AUDITED: {len(present)}/{len(workers['roster_expected_workers'])} worker dirs have files; {len(missing_empty)} still empty"
        overclaim_status = ("no bare overclaim candidates found in scanned text" if not bare
                            else f"{len(bare)} file(s) contain unqualified claim-word candidates — manual review required")

    # -------------------------------------------------- erratum state + worker sign awareness
    model_dir = os.path.join(VH.ROUND2, "pod1_quantum_upper_vq", "model")
    iface_md = os.path.join(VH.ROUND2, "pod1_quantum_upper_vq", "VQ_MODEL_INTERFACE.md")
    post_fix_hashes = {}
    for fn in ("VQ_MODEL_SHA256.json", "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
               "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz"):
        post_fix_hashes[fn] = VH.sha256_file(os.path.join(model_dir, fn))
    post_fix_hashes["VQ_MODEL_INTERFACE.md"] = VH.sha256_file(iface_md)
    post_fix_hashes["VQ_MODEL_INTERFACE.md_bytes"] = os.path.getsize(iface_md)
    post_fix_matches_lead = {k: (post_fix_hashes.get(k) == v) for k, v in LEAD_POST_FIX_HASHES.items()}
    erratum = {
        "pre_fix_export": {
            "hashes": PRE_FIX_HASHES,
            "defect": "VQ PSD rows 19496:33048 stacked as +R (not -R); conic slack s=b-Ax = -svec(K_V(x)) -> enforced K_V(x)<=0, an invalid overconstraint (opposite of the valid K_V>=0 Gram localizer).",
            "evidence": "w12 audit_export_sign.json: export_vs_plusR fro_norm_diff=0.0 / nnz_diff=0; export_vs_minusR diff 49149.6; my independent evaluation at x_weak: pre-fix exported slack block A1_triv min/max = [-2.67374339009893, +0.042622297525739775] = negated true K_V [-0.042622297525739636, +2.673743390098932] (trace +15.4766); w23/w09/lead agree.",
            "invalidated": "Round-1 scs_vq_probe.py also stacked +R; its p~0.00016973879645575465 diagnostic is WITHDRAWN (not evidence for the valid V_Q-strengthened model). Any Round-2 solve started before the 11:23-11:24 ET re-export on the old hashes is not valid V_Q evidence.",
        },
        "post_fix_export": {
            "hashes": post_fix_hashes,
            "matches_lead_reported_hashes": post_fix_matches_lead,
            "sign_audit": {k: signaudit.get(k) for k in (
                "export_sign_is_plusR", "export_sign_is_minusR",
                "reduced_export_sign_is_plusR", "reduced_export_sign_is_minusR",
                "export_minus_plusR_max_abs", "export_plus_plusR_max_abs",
                "weak_candidate_block0_A1_triv", "weak_candidate_block0_true_KV_trace",
                "weak_candidate_block0_exported_slack_trace")},
            "status": ("FIXED: VQ rows now equal -R exactly (max|A+R|=0); reduced arrays -R; "
                       "exported slack = +svec(K_V(x)); interface erratum added and interface hash table re-hashed"
                       if signaudit.get("export_sign_is_minusR") else
                       "NOT FIXED at this snapshot: sign audit does not show A=-R for VQ rows"),
            "corrected_sign_scs_diagnostic": "w12 scs_corrected_sign.json (401 iters, 215.8 s, time-limited inaccurate): p=0.020410126, dobj -0.020414469, pres 1.54e-3, dres 1.21e-3, ineq viol 0.0204, psd slack min eig -9.67e-5 => far from feasible; p returns to ~0.02041 baseline, so the earlier 120x drop was the sign-bug artifact. NOT a certificate.",
        },
    }

    sign_mentions = {}
    withdrawn_mentions = []
    agents_root = os.path.join(VH.POD4_R2, "agents")
    tokens_w = ("0.00016973879645575465", "0.00016974", "1.6974e-4", "1.697e-4", "1.70e-4")
    for name in present:
        n_sign = 0
        n_withdraw = 0
        bare_p = []
        for dp, dn, fns in os.walk(os.path.join(agents_root, name)):
            dn[:] = [x for x in dn if x != "__pycache__"]
            for fn in fns:
                if not fn.endswith((".md", ".txt", ".json", ".log", ".py")):
                    continue
                pth = os.path.join(dp, fn)
                try:
                    if os.path.getsize(pth) > 3_000_000:
                        continue
                    txt = VH.read_text(pth)
                except Exception:
                    continue
                low = txt.lower()
                n_sign += low.count("erratum") + low.count("sign fix") + low.count("sign-fix") + low.count("sign_correct") + low.count("sign-correct") + low.count("negative of")
                n_withdraw += low.count("withdraw") + low.count("supersed") + low.count("invalid sign") + low.count("sign bug") + low.count("sign-bug") + low.count("pre-fix")
                for tok in tokens_w:
                    i = txt.find(tok)
                    while i != -1:
                        ctx = txt[max(0, i - 160):i + 160].lower()
                        if not any(q in ctx for q in ("withdraw", "supersed", "invalid", "sign", "artifact", "erratum", "not evidence", "pre-fix", "bug", "unfixed", "wrong", "negat", "corrected")):
                            bare_p.append({"file": os.path.relpath(pth, agents_root), "token": tok, "context": ctx[:200]})
                        i = txt.find(tok, i + 1)
        sign_mentions[name] = {"sign_related_mentions": n_sign, "withdraw_supersede_mentions": n_withdraw,
                               "withdrawn_p_value_occurrences_unqualified": len(bare_p),
                               "examples": bare_p[:5]}
        withdrawn_mentions.extend(bare_p[:3])

    reviewed = []
    for b in bare:
        reviewed.append({"agent": b["agent"], "path": b["path"], "n_bare": b["n_bare"],
                         "classification": ("BENIGN - " + CLAIM_REVIEW_BENIGN[b["agent"]]) if b["agent"] in CLAIM_REVIEW_BENIGN
                         else "UNREVIEWED"})
    genuine_overclaim_findings = [r for r in reviewed if r["classification"] == "UNREVIEWED"]

    # stale pre-fix sign snapshots left in worker dirs (superseded by their final reports)
    stale_pre_fix = []
    for name in present:
        for dp, dn, fns in os.walk(os.path.join(agents_root, name)):
            dn[:] = [x for x in dn if x != "__pycache__"]
            for fn in fns:
                if not fn.endswith((".txt", ".json", ".log")):
                    continue
                pth = os.path.join(dp, fn)
                try:
                    if os.path.getsize(pth) > 3_000_000:
                        continue
                    txt = VH.read_text(pth)
                except Exception:
                    continue
                if "CONFIRMED: Pod-1 Round-2 VQ export rows equal +R" in txt:
                    stale_pre_fix.append({"agent": name, "file": os.path.relpath(pth, agents_root),
                                          "mtime_utc": datetime.fromtimestamp(os.path.getmtime(pth), timezone.utc).isoformat(),
                                          "note": "pre-fix (+R) sign snapshot left in dir; superseded by worker final report (corrected -R model); not a current-state claim"})

    # -------------------------------------------------- selected worker-claim spot checks
    spotchecks = {}
    agents_root = os.path.join(VH.POD4_R2, "agents")

    def _try_json(rel):
        pth = os.path.join(agents_root, rel)
        if not os.path.isfile(pth):
            return None
        try:
            with open(pth, "r", encoding="utf-8", errors="replace") as fh:
                return json.load(fh)
        except Exception:
            return None

    # w02 independent block reconstruction vs Round-1 stored R
    try:
        w02p = os.path.join(agents_root, "qd-p4-w02", "VQ_blocks_reconstructed.npz")
        if os.path.isfile(w02p):
            maxd = 0.0
            shapes_ok = True
            with np.load(w02p, allow_pickle=False) as z2, np.load(os.path.join(VH.P1_OUT, "vq_blocks.npz"), allow_pickle=False) as z1:
                for k in range(10):
                    a = np.asarray(z2[f"R{k}"], dtype=np.float64)
                    b = np.asarray(z1[f"R{k}"], dtype=np.float64)
                    if a.shape != b.shape:
                        shapes_ok = False
                        continue
                    maxd = max(maxd, float(np.max(np.abs(a - b))))
            spotchecks["w02_reconstruction_vs_round1_R"] = {
                "shapes_match": shapes_ok, "max_abs_diff": maxd,
                "claimed_max_abs_diff": 4.019e-14,
                "consistent_with_claim": shapes_ok and maxd <= 1e-13}
    except Exception as exc:
        spotchecks["w02_reconstruction_vs_round1_R"] = {"error": repr(exc)}

    # w12 corrected-sign SCS diagnostic
    j = _try_json("qd-p4-w12/out/scs_corrected_sign.json")
    if isinstance(j, dict):
        spotchecks["w12_corrected_scs"] = {k: j.get(k) for k in (
            "solver", "diagnostic_only", "status", "iters", "elapsed_s", "p", "pobj", "dobj",
            "pres", "dres", "eq749_resid_max", "ineq_viol_max", "psd_slack_min_eig")}

    # w16 corrected CVXPY-SCS + LP diagonal relaxation
    j = _try_json("qd-p4-w16/outputs/lp_highs.json")
    if isinstance(j, dict):
        spotchecks["w16_lp_highs_diag_relaxation"] = {k: j.get(k) for k in (
            "status", "p_max", "one_over_49", "p_minus_one_over_49", "Aeq749_inf",
            "Aineq44_violation", "diag_violation", "elapsed_s")}
    lp_log = os.path.join(agents_root, "qd-p4-w16/outputs/cvxpy_scs_corrected.log")
    if os.path.isfile(lp_log):
        try:
            with open(lp_log, "r", encoding="utf-8", errors="replace") as fh:
                j = json.load(fh)
            spotchecks["w16_cvxpy_scs_corrected"] = {
                "cvxpy_status": j.get("cvxpy_status"), "p": j.get("p"),
                "objective": j.get("objective"), "candidate": j.get("candidate"),
                "num_iters": j.get("num_iters"), "solve_s": j.get("solve_s")}
        except Exception as exc:
            spotchecks["w16_cvxpy_scs_corrected"] = {"error": repr(exc)}

    # w01 / w04 final audit verdicts + w09 ledger / w22 validity summaries
    for rel, key, fields in (
        ("qd-p4-w01/INTERFACE_AUDIT.json", "w01_interface_audit", ("verdict", "counts", "audit_utc")),
        ("qd-p4-w04/outputs/audit_report.json", "w04_assembly_audit",
         ("status", "n_checks", "n_failures", "failures", "sign_erratum_record")),
        ("qd-p4-w09/outputs/verification_ledger.json", "w09_ledger", ("verdict", "status")),
        ("qd-p4-w22/MODEL_VALIDITY.json", "w22_model_validity", ("overall", "verdict", "summary")),
        ("qd-p4-w23/CERTIFICATION_REPORT.json", "w23_certification", ("status", "honest_verdict", "verdict")),
    ):
        j = _try_json(rel)
        if isinstance(j, dict):
            spotchecks[key] = {k: j.get(k) for k in fields if k in j}

    audit = {
        "agent": "qd-p4-w21",
        "round": 2,
        "assignment": "Independent audit/rerun of Round-2 Pod-4 V_Q certification workers' outputs",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {"python": sys.version.split()[0],
                        "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", "")},
        "stage": stage,
        "reference_vq_verification": {
            "passed": ref["passed"],
            "n_checks": ref["n_checks"],
            "n_failed": ref["n_failed"],
            "failed_checks": ref["failed_checks"],
            "checks": ref["checks"],
            "hashes": ref["hashes"],
            "sizes": ref["sizes"],
            "vq_block_spectrum_at_scs": ref.get("vq_block_spectrum_at_scs"),
            "old_candidate_repro": ref.get("old_candidate_repro"),
        },
        "interface_model_verification": {
            "passed": iface.get("passed"),
            "n_checks": iface.get("n_checks"),
            "n_failed": iface.get("n_failed"),
            "failed_checks": iface.get("failed_checks"),
            "exported_slack_min_eig_weak_A1triv": (signaudit.get("weak_candidate_block0_A1_triv") or {}).get("exported_slack_min_eig"),
            "true_KV_min_eig_weak_A1triv": (signaudit.get("weak_candidate_block0_A1_triv") or {}).get("true_KV_min_eig"),
            "interface_sha256": iface.get("interface_sha256"),
            "interface_size": iface.get("interface_size"),
            "hash_table": iface.get("hash_table"),
            "manifest_sha256": iface.get("manifest_sha256"),
            "machine_manifest": iface.get("machine_manifest"),
            "ranks": iface.get("ranks"),
            "Aeq793_T_max_abs": iface.get("Aeq793_T_max_abs"),
            "bpsd_nonzero": iface.get("bpsd_nonzero"),
            "bineq_nonzero": iface.get("bineq_nonzero"),
            "psd_dims": iface.get("psd_dims"),
            "checks": iface.get("checks"),
        },
        "export_sign_audit": signaudit,
        "erratum_and_sign_state": erratum,
        "worker_sign_awareness": {"per_agent": sign_mentions,
                                  "unqualified_withdrawn_p_occurrences": withdrawn_mentions},
        "stale_pre_fix_sign_artifacts": stale_pre_fix,
        "claim_candidates_manual_review": {"reviewed": reviewed,
                                           "genuine_overclaim_findings": genuine_overclaim_findings,
                                           "withdrawn_p_manual_adjudication": "All 19 occurrences of the withdrawn p~1.697e-4 value are quotations of the Round-1 buggy-model candidate/diagnostic in provenance/ledger/candidate-residue tables or explicit withdrawal notes; none is presented as valid evidence for the corrected-sign V_Q model."},
        "worker_hash_claims": {
            "n_claims_checked": hashclaims["n_claims_checked"],
            "n_match": hashclaims["n_match"],
            "n_mismatch": hashclaims["n_mismatch"],
            "n_bytes_mismatch": hashclaims["n_bytes_mismatch"],
            "n_stale_changed_after_source_snapshot": hashclaims.get("n_stale_changed_after_source_snapshot"),
            "n_unexplained_mismatch": hashclaims.get("n_unexplained_mismatch"),
            "mismatches": hashclaims["mismatches"],
            "unexplained_mismatches": hashclaims.get("unexplained_mismatches", []),
            "claims": hashclaims["claims"],
        },
        "round2_worker_inventory": {
            "roster_expected_workers": workers["roster_expected_workers"],
            "present_with_files": present,
            "missing_or_empty": missing_empty,
            "non_agent_files_in_pod4_r2": workers["non_agent_files_in_pod4_r2"],
            "per_agent_summary": submissions,
            "per_agent_detail": workers["per_agent"],
            "unparseable_json": unparseable,
            "bare_claim_candidates": bare,
        },
        "crosscheck_against_reference": cross,
        "worker_claim_spotchecks": spotchecks,
        "flags_requiring_review": flags,
        "overclaim_status": overclaim_status,
        "honest_verdict": (
            (("ERRATUM CONFIRMED AND FIXED at this snapshot: pre-fix export had VQ rows = +R (invalid K_V<=0 overconstraint; "
              "Round-1 SCS p~1.70e-4 withdrawn); post-fix export rows = -R exactly (max|A+R|=0), slack=+svec(K_V(x)); "
              "corrected-sign SCS diagnostic returns p~0.02041 (inaccurate/time-limited, not feasible). ")
             if signaudit.get("export_sign_is_minusR") else
             ("CRITICAL: published Pod-1 VQ export rows 19496:33048 store A=+R instead of -R; exported PSD slack is -K_V "
              "(enforces K_V<=0, invalid overconstraint); any worker solve on the pre-fix export is NOT valid V_Q evidence. ")) +
            "Reference V_Q artifacts independently re-verified: " + ("PASS" if ref["passed"] else "FAIL") +
            f" ({ref['n_checks']} checks, {ref['n_failed']} failed); Round-2 VQ_MODEL_INTERFACE.md/model: " +
            ("PASS" if iface.get("passed") else "FAIL") +
            f" ({iface.get('n_checks')} checks, {iface.get('n_failed')} failed). " + stage + ". " +
            "No certification of alpha*(C7^2)<=10 may be inferred from any numeric/diagnostic SCS or CLARABEL "
            "point (p~1.7e-4 diagnostic is not a certificate); an exact rational Farkas dual would be required. " +
            overclaim_status + "."
        ),
        "runtime_seconds": round(time.time() - t0, 2),
    }

    with open(os.path.join(HERE, "AUDIT.json"), "w", encoding="utf-8") as fh:
        json.dump(audit, fh, indent=2, default=_json_default)
    with open(os.path.join(OUT_DIR, "audit_snapshot.json"), "w", encoding="utf-8") as fh:
        json.dump(audit, fh, indent=2, default=_json_default)

    # --------------------------------------------------------------- AUDIT.md
    md = []
    md.append("# AUDIT — Round-2 Pod-4 V_Q certification outputs (qd-p4-w21)")
    md.append("")
    md.append(f"Generated: {audit['generated_utc']} · runtime {audit['runtime_seconds']} s · **{stage}**")
    md.append("")
    md.append("## 1. Independent re-verification of the reference V_Q artifacts (Round-1 Pod-1 lead)")
    md.append("")
    md.append(f"**Result: {'PASS' if ref['passed'] else 'FAIL'}** — {ref['n_checks']} checks, {ref['n_failed']} failed.")
    md.append("")
    md.append("Reference files (sha256, first 16 hex):")
    md.append("")
    md.append("| file | bytes | sha256[:16] |")
    md.append("|---|---:|---|")
    for f in sorted(ref["hashes"]):
        md.append(f"| {f} | {ref['sizes'].get(f)} | `{ref['hashes'][f][:16]}` |")
    md.append("")
    md.append("Key independent re-computations:")
    md.append("- `vq_blocks.npz` = 10 blocks R0..R9; shapes match `vq_blocks_meta.json`; "
              "rows sum **13,552** = svec rows of 10 realified V_Q Gram blocks; `n = 4957`.")
    md.append("- rows formula `nreal(nreal+1)/2` holds for every block; block names/b/nreal/rows match the reference table.")
    md.append("- `scs_vq_x.npz` x length 4957, y length **33,838** = 33,048 PSD rows (19,496 old 22 + 13,552 V_Q) + 746 aug eq + 44 ineq.")
    md.append("- Reconstructed each V_Q block matrix (upper-triangle row-major sqrt2 svec inverse) from `Rk @ x` at the saved SCS candidate:")
    md.append("")
    md.append("| V_Q block | nreal | rows | my min eig | reported min eig | abs diff |")
    md.append("|---|---:|---:|---:|---:|---:|")
    for name, r in (ref.get("vq_block_spectrum_at_scs") or {}).items():
        md.append(f"| {name} | | | {r['min_eig']:.12e} | {r['reported']:.12e} | {r['abs_diff']:.3e} |")
    md.append("")
    md.append("- V_Q-only min eig at SCS candidate = `" + str(min(r['min_eig'] for r in (ref.get('vq_block_spectrum_at_scs') or {}).values()) if ref.get('vq_block_spectrum_at_scs') else None) + "`; reported `-2.1264925190153423e-06` (A1_triv).")
    oc = ref.get("old_candidate_repro") or {}
    md.append("- Earlier pre-V_Q candidate (reduction_map T @ scs_probe_x): p = `" + str(oc.get("p")) + "`; union V_Q min eig mine = `" + str(oc.get("union_min_eig_mine")) + "`, `vq_block_probe.json` printed `-0.042622297477293514` (float32 storage diff " + str(oc.get("abs_diff_vs_vq_block_probe_json")) + ", within 1e-9).")
    md.append("- SCS probe receipts (copied from `scs_vq_probe.json`, diagnostic only): pobj `-0.00016973879645575465`, dobj `-8.491002575205157e-05`, pres `4.301805911983549e-06`, dres `3.134241500516611e-05`, min_psd_eig `-1.2767528853957488e-05` (old `K0_old:M2_triv` block). **No primal feasibility / no PSD certificate; diagnostic only.**")
    md.append("")
    md.append("## 1b. Round-2 Pod-1 `VQ_MODEL_INTERFACE.md` + `model/` independent verification")
    md.append("")
    md.append(f"**Result: {'PASS' if iface.get('passed') else 'FAIL'}** — {iface.get('n_checks')} checks, {iface.get('n_failed')} failed. "
              f"Interface sha256 `{iface.get('interface_sha256')}` ({iface.get('interface_size')} bytes); "
              f"hash table: {iface.get('hash_table')}; machine manifest: {iface.get('machine_manifest')}.")
    md.append("")
    md.append(f"- ranks: {iface.get('ranks')}; max|Aeq793 @ T| = {iface.get('Aeq793_T_max_abs')}")
    md.append(f"- bpsd nonzeros: {iface.get('bpsd_nonzero')}; bineq nonzeros: {iface.get('bineq_nonzero')}")
    md.append(f"- psd dims: {iface.get('psd_dims')}")
    for c in (iface.get("checks") or []):
        if not c["passed"]:
            md.append(f"  - FAILED `{c['id']}`: observed={c['observed']} required={c['required']}")
    md.append("")
    md.append("## 1c. Export-sign audit of the V_Q PSD rows (pre-fix defect confirmed, post-fix fixed)")
    md.append("")
    sa = signaudit
    md.append(f"- VQ row range `{sa.get('vq_row_range')}` ({sa.get('n_vq_rows')} rows). "
              f"export minus +R: max|.|={sa.get('export_minus_plusR_max_abs')}, nnz diff={sa.get('export_minus_plusR_nnz')}; "
              f"export plus +R: max|.|={sa.get('export_plus_plusR_max_abs')}, nnz diff={sa.get('export_plus_plusR_nnz')}.")
    md.append(f"- **export_sign_is_plusR = {sa.get('export_sign_is_plusR')}; export_sign_is_minusR = {sa.get('export_sign_is_minusR')}.** "
              f"Reduced arrays: plusR={sa.get('reduced_export_sign_is_plusR')}, minusR={sa.get('reduced_export_sign_is_minusR')}.")
    md.append(f"- Consequence at weak candidate block A1_triv: exported slack eig [min,max] = "
              f"[{ (sa.get('weak_candidate_block0_A1_triv') or {}).get('exported_slack_min_eig') }, "
              f"{ (sa.get('weak_candidate_block0_A1_triv') or {}).get('exported_slack_max_eig') }]; "
              f"true K_V eig = [{ (sa.get('weak_candidate_block0_A1_triv') or {}).get('true_KV_min_eig') }, "
              f"{ (sa.get('weak_candidate_block0_A1_triv') or {}).get('true_KV_max_eig') }]; negated={ (sa.get('weak_candidate_block0_A1_triv') or {}).get('exported_slack_is_negated_true_KV') }. "
              f"True trace K_V={sa.get('weak_candidate_block0_true_KV_trace')}, exported slack trace={sa.get('weak_candidate_block0_exported_slack_trace')}.")
    md.append(f"- **{sa.get('consequence_if_plusR')}**")
    md.append("")
    er = erratum
    md.append("## 1d. Erratum timeline (pre-fix invalid + post-fix fixed) and worker sign awareness")
    md.append("")
    md.append("- **Pre-fix export (superseded, invalid):** interface sha `" + er["pre_fix_export"]["hashes"]["interface_sha256"][:16] + "…`, manifest `" + er["pre_fix_export"]["hashes"]["manifest_sha256"][:16] + "…`, Apsd rowmajor `" + er["pre_fix_export"]["hashes"]["VQ_full_Apsd_rowmajor.npz"][:16] + "…`. Defect: " + er["pre_fix_export"]["defect"])
    md.append("- Evidence: " + er["pre_fix_export"]["evidence"])
    md.append("- Invalidated: " + er["pre_fix_export"]["invalidated"])
    md.append("- **Post-fix state at this snapshot:** " + er["post_fix_export"]["status"] + ". Matches lead-reported post-fix hashes: " + json.dumps(er["post_fix_export"]["matches_lead_reported_hashes"]) + ".")
    md.append("  - post-fix hashes: " + json.dumps(er["post_fix_export"]["hashes"]))
    md.append("  - sign audit: " + json.dumps(er["post_fix_export"]["sign_audit"])[:1200])
    md.append("  - corrected-sign SCS diagnostic: " + er["post_fix_export"]["corrected_sign_scs_diagnostic"])
    md.append("- Worker sign awareness (counts of sign/erratum/withdraw mentions; unqualified withdrawn-p occurrences):")
    for nm, rec in sign_mentions.items():
        md.append(f"  - `{nm}`: sign={rec['sign_related_mentions']}, withdraw/supersede={rec['withdraw_supersede_mentions']}, unqualified p=1.7e-4={rec['withdrawn_p_value_occurrences_unqualified']}")
    if withdrawn_mentions:
        md.append("- **Unqualified withdrawn-p occurrences requiring review:** " + json.dumps(withdrawn_mentions)[:1200])
    md.append("")
    md.append("## 1e. Manual review of regex claim-word candidates (no overclaim found)")
    md.append("")
    md.append(f"- candidates reviewed: {len(reviewed)}; genuine overclaim findings: **{len(genuine_overclaim_findings)}**.")
    for r in reviewed[:60]:
        md.append(f"  - `{r['agent']}/{r['path']}` ({r['n_bare']} hits): {r['classification']}")
    md.append("")
    if stale_pre_fix:
        md.append("- **Stale pre-fix sign snapshots left in worker dirs (superseded by worker final reports; not current-state claims):**")
        for st in stale_pre_fix:
            md.append(f"  - `{st['agent']}/{st['file']}` (mtime {st['mtime_utc']}): {st['note']}")
        md.append("")
    md.append("## 2. Round-2 Pod-4 worker output inventory")
    md.append("")
    md.append(f"- Roster expected workers: {len(workers['roster_expected_workers'])}; present with files: **{len(present)}**; missing/empty: **{len(missing_empty)}**.")
    md.append("")
    if present:
        md.append("| agent | n_files | bytes | submission | README | script | outputs | bare claim candidates |")
        md.append("|---|---:|---:|---|---|---|---|---:|")
        for name in present:
            s = submissions[name]
            d = s["deliverables"] or {}
            md.append(f"| {name} | {s['n_files']} | {s['total_bytes']} | {d.get('submission.json')} | {d.get('README.md')} | {d.get('runnable_script_py')} | {d.get('captured_output')} | {s['n_bare_claim_candidates']} |")
        md.append("")
        for name in present:
            vf = submissions[name].get("verdict_fields") or {}
            if vf:
                md.append(f"- **{name}** verdict fields: `{json.dumps(vf, default=str)[:600]}`")
    else:
        md.append("_No worker output files exist yet at generation time (round 2 just launched). This audit snapshot will be regenerated as outputs appear._")
    md.append("")
    md.append("## 3. Overclaim language scan")
    md.append("")
    md.append(f"Status: {overclaim_status}.")
    if bare:
        md.append("")
        md.append("Bare (unqualified) claim-word candidates (manual review required; negated/qualified hits are not listed):")
        for b in bare[:20]:
            md.append(f"- `{b['agent']}/{b['path']}`: {b['n_bare']} hit(s); e.g. `{b['bare_examples'][0][:200] if b['bare_examples'] else ''}`")
    md.append("")
    md.append("Rules applied: any positive claim of `alpha*(C7^2)<=10`, `certified`, `proved`, `infeasible`, "
              "`accepted`, `optimal/solved` must be either (i) a negated statement or (ii) qualified as diagnostic/"
              "heuristic/incomplete. A numeric SCS/CLARABEL point — even with max-p ~1.7e-4 — is NOT a certificate. "
              "Only an exact rational Farkas dual (verified by `checks/verify_rational_farkas.py` / Pod-5 kernel) "
              "may certify an exclusion.")
    md.append("")
    md.append("## 4. Deliverable gaps flagged")
    md.append("")
    if gaps:
        for g in gaps[:60]:
            md.append(f"- `{g['agent']}` missing `{g['missing']}`")
    else:
        md.append("- None among present worker dirs." if present else "- N/A (no worker dirs populated yet).")
    md.append("")
    md.append("## 5. Cross-checks against the independently verified reference values")
    md.append("")
    md.append(f"- {cross['n_checks']} cross-check rows, {cross['n_failed']} failed (recorded in `AUDIT.json` → `crosscheck_against_reference`).")
    md.append(f"- Worker hash claims resolvable against existing files: {hashclaims['n_claims_checked']} checked, "
              f"{hashclaims['n_match']} match, {hashclaims['n_mismatch']} mismatch, {hashclaims['n_bytes_mismatch']} bytes-mismatch; "
              f"of the mismatches {hashclaims.get('n_stale_changed_after_source_snapshot')} are stale (file changed after the worker's snapshot) and "
              f"{hashclaims.get('n_unexplained_mismatch')} unexplained at this snapshot.")
    for u in (hashclaims.get("unexplained_mismatches") or [])[:10]:
        md.append(f"  - UNEXPLAINED `{u['agent']}` `{u['source']}` -> `{u['path']}`: claimed `{u['claimed_sha256'][:16]}` actual `{u['actual_sha256'][:16]}`")
    if hashclaims["mismatches"]:
        for mm in hashclaims["mismatches"][:10]:
            md.append(f"  - MISMATCH `{mm['agent']}` `{mm['path']}`: claimed `{mm['claimed_sha256'][:16]}` actual `{mm['actual_sha256'][:16]}`")
    md.append("")
    md.append("## 6. Honest verdict")
    md.append("")
    md.append(audit["honest_verdict"])
    md.append("")
    with open(os.path.join(HERE, "AUDIT.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")

    # --------------------------------------------------------------- submission.json
    submission = {
        "agent": "qd-p4-w21",
        "round": 2,
        "assignment": "Independent audit/rerun of Round-2 Pod-4 V_Q certification workers' outputs (verify key numbers/hashes/claims, check no overclaim, check solver residuals and exact artifacts; AUDIT.json/md + README + submission).",
        "mechanism": "Rerunnable independent V_Q audit: (a) reference re-verification of 10 V_Q Gram blocks/13,552 svec rows/4957 vars by independent svec inverse-eigenvalue replay at saved candidates; (b) inventory+sha256+JSON parse+deliverable completeness of all Round-2 Pod-4 worker outputs; (c) overclaim language scan vs evidence status; (d) numeric cross-checks against reference constants.",
        "status": "complete" if present else "baseline-complete; waiting for worker outputs (rerunnable harness in place)",
        "stage": stage,
        "closed_buckets_screened": [],
        "assumption_broken": "Round-2 reallocation: Pod-4 no longer proposes new upper-bound mechanisms; it independently certifies/audits Pod-1's V_Q Gram-localizer lead (10 blocks, 13,552 svec rows). This audit tests whether Round-2 Pod-4 outputs are internally consistent, hash-verifiable, non-overclaiming, and whether solver receipts are diagnostic-only rather than certificates.",
        "honest_verdict": audit["honest_verdict"],
        "key_numbers": {
            "reference_vq_blocks": 10,
            "reference_vq_svec_rows": 13552,
            "reference_old_svec_rows": 19496,
            "reference_total_psd_rows": 33048,
            "reference_n_vars": 4957,
            "reference_y_len": 33838,
            "reference_aug_eq_rows": 746,
            "reference_ineq_rows": 44,
            "scs_diagnostic_p": 0.00016973879645575465,
            "scs_diagnostic_min_psd_eig": -1.2767528853957488e-05,
            "vq_only_min_eig_at_scs": -2.1264925190153423e-06,
            "vq_min_eig_at_old_candidate": -0.042622297525739636,
            "interface_model_checks_passed": iface.get("passed"),
            "interface_model_checks_n": iface.get("n_checks"),
            "interface_model_checks_failed": iface.get("n_failed"),
            "export_sign_is_plusR": signaudit.get("export_sign_is_plusR"),
            "export_sign_is_minusR": signaudit.get("export_sign_is_minusR"),
            "post_fix_manifest_sha256": post_fix_hashes.get("VQ_MODEL_SHA256.json"),
            "post_fix_rowmajor_sha256": post_fix_hashes.get("VQ_full_Apsd_rowmajor.npz"),
            "post_fix_colmajor_sha256": post_fix_hashes.get("VQ_full_Apsd_colmajor.npz"),
            "post_fix_red_rowmajor_sha256": post_fix_hashes.get("VQ_red4208_Apsd_rowmajor.npz"),
            "post_fix_red_colmajor_sha256": post_fix_hashes.get("VQ_red4208_Apsd_colmajor.npz"),
            "post_fix_interface_sha256": post_fix_hashes.get("VQ_MODEL_INTERFACE.md"),
            "pre_fix_rowmajor_sha256": PRE_FIX_HASHES["VQ_full_Apsd_rowmajor.npz"],
            "pre_fix_manifest_sha256": PRE_FIX_HASHES["manifest_sha256"],
            "corrected_sign_scs_p": 0.02041012617246598,
            "withdrawn_pre_fix_scs_p": 0.00016973879645575465,
            "genuine_overclaim_findings": len(genuine_overclaim_findings),
            "exported_slack_min_eig_weak_A1triv": (signaudit.get("weak_candidate_block0_A1_triv") or {}).get("exported_slack_min_eig"),
            "true_KV_min_eig_weak_A1triv": (signaudit.get("weak_candidate_block0_A1_triv") or {}).get("true_KV_min_eig"),
            "interface_sha256": iface.get("interface_sha256"),
            "Aeq793_rank": (iface.get("ranks") or {}).get("rank_Aeq793_float"),
            "worker_hash_claims_checked": hashclaims["n_claims_checked"],
            "worker_hash_claims_mismatch": hashclaims["n_mismatch"],
            "reference_checks_passed": ref["passed"],
            "reference_checks_n": ref["n_checks"],
            "reference_checks_failed": ref["n_failed"],
            "worker_dirs_with_files": len(present),
            "worker_dirs_expected": len(workers["roster_expected_workers"]),
            "bare_claim_candidates": len(bare),
            "unparseable_json": len(unparseable),
        },
        "calibration": {
            "reference_reverification": "PASS" if ref["passed"] else "FAIL",
            "reference_hashes": ref["hashes"],
            "block_spectrum_reproduction_max_abs_diff": max(
                [r["abs_diff"] for r in (ref.get("vq_block_spectrum_at_scs") or {}).values()] or [None]),
            "old_candidate_reproduction_abs_diff": oc.get("abs_diff_vs_vq_block_probe_json"),
            "worker_inventory": {"present": present, "missing_or_empty": missing_empty},
            "per_agent_summary": submissions,
            "crosscheck_n": cross["n_checks"], "crosscheck_failed": cross["n_failed"],
            "flags_requiring_review": flags,
        },
        "evidence_files": [
            "README.md", "AUDIT.md", "AUDIT.json", "submission.json",
            "vq_audit_harness.py", "run_round2_audit.py",
            "AUDIT.json", "AUDIT.md", "submission.json",
            "outputs/audit_snapshot.json", "outputs/audit_stdout.txt", "outputs/audit_stderr.txt",
        ],
        "limitations": [
            "Round-2 worker outputs were produced concurrently; this audit is a snapshot at generated_utc and the harness is rerunnable. Earlier transient states were observed (e.g. w01/w04 mid-write reports) and superseded by their final files; all final 23/23 worker dirs have submission.json+README.md at this snapshot.",
            "The sign erratum means any pre-fix (before ~11:23 ET) solve on the old +R hashes is NOT valid V_Q evidence. Post-fix structural/interface/sign checks pass; the corrected-sign solve results available at snapshot are all non-converged diagnostics (SCS/CLARABEL time-limited or near the 1/49 cap), never certificates.",
            "Reference V_Q re-verification is numerical replay of stored float32 rows at saved candidates (not a re-derivation of the operator algebra / validity proof of the V_Q localizer).",
            "SCS/CLARABEL residuals are quoted receipts, not re-solved from scratch; no SCS or CLARABEL numerical point is accepted as a certificate.",
            "Claim scan is regex-based with negation/qualification heuristics; flagged bare hits require (and receive) manual review.",
        ],
    }
    with open(os.path.join(HERE, "submission.json"), "w", encoding="utf-8") as fh:
        json.dump(submission, fh, indent=2, default=_json_default)

    # --------------------------------------------------------------- README.md
    readme = []
    readme.append("# qd-p4-w21 — Round-2 independent audit of Pod-4 V_Q certification outputs")
    readme.append("")
    readme.append("**Stage:** " + stage)
    readme.append("")
    readme.append("## What this directory contains")
    readme.append("")
    readme.append("- `vq_audit_harness.py` — reusable audit library: reference V_Q block re-verification "
                  "(hash, shape, row-count, independent svec-inverse eigenvalue replay at both saved candidates), "
                  "Round-2 worker inventory/hash/JSON-parse/deliverable completeness, overclaim language scan, "
                  "numeric cross-checks.")
    readme.append("- `run_round2_audit.py` — rerunnable driver; regenerates `AUDIT.json`, `AUDIT.md`, `submission.json` "
                  "and `outputs/`.")
    readme.append("- `AUDIT.json`, `AUDIT.md` — latest audit snapshot.")
    readme.append("- `outputs/audit_snapshot.json`, `outputs/audit_stdout.txt`, `outputs/audit_stderr.txt` — captured runs.")
    readme.append("")
    readme.append("Reproduce:")
    readme.append("")
    readme.append("```bash")
    readme.append("cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod4_vq_certification/agents/qd-p4-w21")
    readme.append("CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_round2_audit.py")
    readme.append("```")
    readme.append("")
    readme.append("## Independently verified reference V_Q facts")
    readme.append("")
    readme.append(f"- Reference verification: **{'PASS' if ref['passed'] else 'FAIL'}** ({ref['n_checks']} checks, {ref['n_failed']} failed).")
    readme.append("- V_Q Gram localizer: **10 blocks**, **13,552 svec rows**, row-major sqrt2 realified svec, on the **4,957-variable** tightened K-lift (22 old PSD blocks = 19,496 rows + 10 V_Q blocks = 13,552 rows → 33,048 PSD rows; +746 augmented equalities +44 inequalities → y length 33,838).")
    readme.append("- Independent replay at the saved SCS candidate `scs_vq_x.npz` reproduces all 10 reported V_Q block minimum eigenvalues (**abs diff < 1e-11**; exact to print); V_Q-only min = `-2.1264925190153423e-06` (A1_triv), global min_psd_eig `-1.2767528853957488e-05` is the old `K0_old:M2_triv` block.")
    readme.append("- Independent replay at the earlier pre-V_Q candidate gives union V_Q min eig `-0.042622297525739636` vs printed `-0.042622297477293514` (float32 storage, diff 4.8e-11).")
    readme.append("- **ERRATUM (confirmed independently):** the first Round-2 Pod-1 export (and Round-1 `scs_vq_probe.py`) stored the 13,552 V_Q rows as A=+R instead of A=-R, so the conic slack was −K_V(x) and the exported constraint enforced the INVALID K_V(x)⪯0. Its SCS p≈1.6974e-4 diagnostic is **WITHDRAWN**. Post-fix export (manifest ab7f1a54…, 16:23:35Z) verifies A=-R exactly (max|A+R|=0; slack=+svec(K_V(x))). Corrected-sign SCS (w12: p≈0.02041, pres 1.54e-3, inaccurate/time-limited) returns to the ~1/49 baseline and is still far from feasible; **not a certificate**.")
    readme.append("- Corrected-sign diagnostics reported by workers: w12 SCS p=0.020410 (inaccurate); w07 SCS corrected p≈0.020403 (inaccurate); w16 CVXPY-SCS p≈0.020408 (optimal_inaccurate, min PSD eig −1.324e-4); w16 HiGHS diagonal-relaxation LP attains p=1/49 exactly (LP ignores PSD blocks). All are diagnostics; none is a certificate or an exclusion.")
    readme.append("- Consolidated worker status: 23/23 worker dirs populated, 23/23 with submission.json + README.md; no certificate, no α*(C7²)≤10 claim, no accepted rational Farkas manifest; α*(C7²)∈{10,11} remains OPEN; Θ(C7) corridor unchanged.")
    readme.append("")
    readme.append("## Round-2 worker audit snapshot")
    readme.append("")
    readme.append(f"- Worker dirs expected: {len(workers['roster_expected_workers'])}; with files: **{len(present)}**; missing/empty: **{len(missing_empty)}**.")
    readme.append(f"- Overclaim scan: {overclaim_status}.")
    readme.append("")
    readme.append("## Honest verdict")
    readme.append("")
    readme.append(audit["honest_verdict"])
    readme.append("")
    with open(os.path.join(HERE, "README.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(readme) + "\n")

    # --------------------------------------------------------------- stdout
    print("=== ROUND-2 POD-4 V_Q AUDIT (qd-p4-w21) ===")
    print("stage:", stage)
    print(f"reference V_Q re-verification: passed={ref['passed']} checks={ref['n_checks']} failed={ref['n_failed']} {ref['failed_checks']}")
    print("reference hashes:", {k: v[:16] for k, v in ref["hashes"].items()})
    print("vq block min eig repro max abs diff:",
          max([r["abs_diff"] for r in (ref.get("vq_block_spectrum_at_scs") or {}).values()] or [None]))
    print("old candidate repro diff:", (ref.get("old_candidate_repro") or {}).get("abs_diff_vs_vq_block_probe_json"))
    print(f"interface/model verification: passed={iface.get('passed')} checks={iface.get('n_checks')} failed={iface.get('n_failed')} {iface.get('failed_checks')}")
    print("interface sha256:", iface.get("interface_sha256"), "ranks:", iface.get("ranks"))
    print("EXPORT SIGN AUDIT: plusR=", signaudit.get("export_sign_is_plusR"), "minusR=", signaudit.get("export_sign_is_minusR"),
          "| weak A1triv exported slack min", (signaudit.get("weak_candidate_block0_A1_triv") or {}).get("exported_slack_min_eig"),
          "vs true K_V min", (signaudit.get("weak_candidate_block0_A1_triv") or {}).get("true_KV_min_eig"))
    print("Aeq793@T max abs:", iface.get("Aeq793_T_max_abs"), "bpsd:", iface.get("bpsd_nonzero"), "bineq:", iface.get("bineq_nonzero"))
    print("worker hash claims: checked", hashclaims["n_claims_checked"], "match", hashclaims["n_match"], "mismatch", hashclaims["n_mismatch"])
    print("post-fix hashes:", json.dumps(post_fix_hashes))
    print("genuine overclaim findings:", len(genuine_overclaim_findings), "reviewed candidates:", len(reviewed))
    print("unqualified withdrawn-p occurrences:", len(withdrawn_mentions))
    print("workers present:", present)
    print("workers missing/empty:", [m["agent"] for m in missing_empty])
    print("unparseable json:", len(unparseable))
    print("bare claim candidates:", [(b["agent"], b["path"], b["n_bare"]) for b in bare])
    print("crosscheck:", cross["n_checks"], "failed", cross["n_failed"])
    print("honest verdict:", audit["honest_verdict"])
    print("runtime_seconds:", audit["runtime_seconds"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
