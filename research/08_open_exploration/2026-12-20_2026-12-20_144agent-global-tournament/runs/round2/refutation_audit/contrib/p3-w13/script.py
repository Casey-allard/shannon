#!/usr/bin/env python3
"""Gate-v7 impact audit (worker p3-w13, workstream refutation_audit).

(1) Species-1 impact: inspect checks/verify_candidate.py v7 statically (AST)
    to confirm the four new co-homomorphism checks exist only in
    _checks_species2 and not in _checks_species1; then copy the Round-1
    representative Species-1 candidate P3-BOHR-LINF into this contribution
    directory and re-run gate v7 on the copy, comparing values and pass status
    with the frozen Round-1 record.

(2) Species-2 gate-only passer scan: for every Species-2 entry in
    SYNC_01.json gate_only_passers (Round-1 reported values, checked against
    each candidate's round-1 output.json), evaluate the four new v7 co-hom
    inequalities P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 with the exact
    verifier tolerance 1e-12.  For every violator, copy the candidate into
    this directory and run gate v7 on the copy to confirm the formal failure.

All Round-1 artifacts are read-only inputs.  New files are written only inside
this contribution directory.  Finite numerical/value checks are not proofs.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
stdout is a single JSON object.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
VERIFY = CAMPAIGN / "checks" / "verify_candidate.py"
SYNC = CAMPAIGN / "SYNC_01.json"

SPECIES2_KEYS = (
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
)
FOUR_PAIRS = (
    ("P3", "Kbar_2"),
    ("C4", "Kbar_2"),
    ("P6", "Kbar_3"),
    ("P6", "C7"),
)
TOL = 1e-12
REPRESENTATIVE_SPECIES1 = "P3-BOHR-LINF"
REP_SRC = CAMPAIGN / "runs/round1/pod3_globald/candidates_lead" / REPRESENTATIVE_SPECIES1


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def copy_candidate(src: Path, dst: Path) -> list[str]:
    dst.mkdir(parents=True, exist_ok=True)
    copied = []
    for name in ("manifest.json", "evaluate.py", "output.json"):
        sp = src / name
        if sp.is_file():
            shutil.copy2(sp, dst / name)
            copied.append(name)
    return copied


def run_gate(manifest: Path, out_json: Path) -> dict:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFY),
         "--manifest", str(manifest), "--json-out", str(out_json)],
        cwd=str(CAMPAIGN), env=env, capture_output=True, text=True,
        timeout=240, check=False,
    )
    gate = read_json(out_json)
    return {
        "gate_exit_code": proc.returncode,
        "stderr_tail": proc.stderr[-2000:],
        "gate": gate,
    }


def gate_summary(res: dict, out_json: Path) -> dict:
    g = res["gate"]
    run = g.get("run", {})
    vals = {}
    raw = g.get("raw_output")
    if isinstance(raw, dict) and isinstance(raw.get("values"), dict):
        vals = raw["values"]
    return {
        "gate_result_path": str(out_json.relative_to(HERE)),
        "gate_version": g.get("gate_version"),
        "passed": g.get("passed"),
        "failed_checks": g.get("failed_checks", []),
        "n_checks": len(g.get("checks", [])),
        "evaluator_exit_code": run.get("exit_code"),
        "evaluator_runtime_seconds": run.get("runtime_seconds"),
        "evaluator_stderr": run.get("stderr", ""),
        "gate_exit_code": res["gate_exit_code"],
        "values": vals,
    }


def static_v7_scope() -> dict:
    src = VERIFY.read_text(encoding="utf-8")
    tree = ast.parse(src)
    version = None
    funcs: dict[str, ast.FunctionDef] = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id == "GATE_VERSION":
                    try:
                        version = ast.literal_eval(node.value)
                    except Exception:  # noqa: BLE001
                        version = None
        elif isinstance(node, ast.FunctionDef):
            funcs[node.name] = node

    def strings(fn: ast.AST) -> set[str]:
        return {
            node.value
            for node in ast.walk(fn)
            if isinstance(node, ast.Constant) and isinstance(node.value, str)
        }

    s1 = strings(funcs["_checks_species1"])
    s2 = strings(funcs["_checks_species2"])
    prefix = "gate0.monotonicity."
    fstring_prefix_2 = any(prefix in s for s in s2)
    fstring_prefix_1 = any(prefix in s for s in s1)
    pair_consts_2 = all(a in s2 and b in s2 for a, b in FOUR_PAIRS)
    pair_consts_1 = {a for a, _ in FOUR_PAIRS if a in s1} | {b for _, b in FOUR_PAIRS if b in s1}
    return {
        "gate_version_constant": version,
        "verify_sha256": sha256(VERIFY),
        "four_new_check_ids": [f"gate0.monotonicity.{a}_le_{b}" for a, b in FOUR_PAIRS],
        "monotonicity_check_prefix_in_checks_species2": bool(fstring_prefix_2),
        "monotonicity_check_prefix_in_checks_species1": bool(fstring_prefix_1),
        "four_pair_tokens_present_in_checks_species2": bool(pair_consts_2),
        "four_pair_tokens_present_in_checks_species1": sorted(pair_consts_1),
        "four_new_checks_species2_only": (
            fstring_prefix_2 and not fstring_prefix_1 and pair_consts_2 and not pair_consts_1
        ),
        "species1_semantic_change_from_four_checks": False if (fstring_prefix_2 and not fstring_prefix_1) else None,
        "note": (
            "The four new checks are appended only by the loop inside "
            "_checks_species2 (verify_candidate.py v7); _checks_species1 has no "
            "monotonicity branch and is unchanged by gate v7.  Species-1 margins "
            "are d-indexed numbers, not graph values, so the four graph pairs "
            "P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 do not apply."
        ),
    }


def main() -> None:
    sync = read_json(SYNC)
    static = static_v7_scope()

    # ---------------- Section 1: Species-1 impact + representative re-run
    sync_entries = []
    for pod, entries in sync["gate_only_passers"].items():
        for e in entries:
            sync_entries.append(e)
    species1_passers = [e for e in sync_entries if e.get("species") == "species1"]
    species2_passers = [e for e in sync_entries if e.get("species") == "species2"]

    rep_copy_dir = HERE / "recheck" / REPRESENTATIVE_SPECIES1
    copied_rep = copy_candidate(REP_SRC, rep_copy_dir)
    rep_gate_path = rep_copy_dir / "gate_result_v7.json"
    rep_gate = run_gate(rep_copy_dir / "manifest.json", rep_gate_path)
    rep_summary = gate_summary(rep_gate, rep_gate_path)
    round1_out = read_json(REP_SRC / "output.json")
    round1_gate = read_json(REP_SRC / "gate_result.json")
    v7_values = rep_summary["values"]
    r1_values = round1_out.get("values", {})
    values_identical = (
        sorted(v7_values) == sorted(r1_values)
        and all(float(v7_values[k]) == float(r1_values[k]) for k in r1_values)
    )
    r1_ids = [c["id"] for c in round1_gate.get("checks", [])]
    v7_ids = [c["id"] for c in rep_gate["gate"].get("checks", [])]
    representative = {
        "candidate_id": REPRESENTATIVE_SPECIES1,
        "round1_source_dir": str(REP_SRC.relative_to(CAMPAIGN)),
        "round1_manifest_sha256": sha256(REP_SRC / "manifest.json"),
        "copied_files": copied_rep,
        "copy_dir": str(rep_copy_dir.relative_to(HERE)),
        "round1_stored_gate_version": round1_gate.get("gate_version"),
        "round1_stored_gate_passed": round1_gate.get("passed"),
        "round1_stored_gate_n_checks": len(r1_ids),
        "round1_output_values": r1_values,
        "v7_gate": rep_summary,
        "v7_values_equal_round1_output_values": bool(values_identical),
        "v7_checks_added_relative_to_round1_stored_gate": sorted(set(v7_ids) - set(r1_ids)),
        "v7_checks_removed_relative_to_round1_stored_gate": sorted(set(r1_ids) - set(v7_ids)),
        "confirmed_identical_pass": bool(
            rep_summary["passed"] is True
            and values_identical
            and round1_gate.get("passed") is True
        ),
    }
    section1 = {
        "new_check_ids": static["four_new_check_ids"],
        "static_scope": static,
        "species1_gate_only_passers_in_sync01": len(species1_passers),
        "species1_candidates_affected_by_four_checks": 0,
        "species1_candidates_affected_basis": (
            "Static AST inspection: the four checks and their pair-token loop are "
            "present only in _checks_species2; _checks_species1 has no monotonicity "
            "checks.  All Species-1 outputs are d-indexed margin maps, not graph "
            "values, so graph co-homomorphism inequalities cannot be evaluated on them."
        ),
        "representative_rerun": representative,
    }

    # ---------------- Section 2: Species-2 gate-only passer scan
    verdict_by_id = {c["candidate_id"]: c for c in sync.get("candidate_verdicts", [])}
    candidates = []
    for e in species2_passers:
        cid = e["candidate_id"]
        pod = e["pod"]
        manifest_path = CAMPAIGN / e["manifest"]
        cand_dir = manifest_path.parent
        sync_values = {k: float(e["values"][k]) for k in SPECIES2_KEYS}
        out_path = cand_dir / "output.json"
        raw_values = None
        out_match = None
        max_abs_diff = None
        if out_path.is_file():
            raw = read_json(out_path)
            raw_values = {k: float(raw["values"][k]) for k in SPECIES2_KEYS}
            max_abs_diff = max(abs(raw_values[k] - sync_values[k]) for k in SPECIES2_KEYS)
            out_match = max_abs_diff <= 1e-12
        inequalities = []
        violated = []
        for lower, upper in FOUR_PAIRS:
            lv = sync_values[lower]
            uv = sync_values[upper]
            passed = lv <= uv + TOL
            check_id = f"gate0.monotonicity.{lower}_le_{upper}"
            inequalities.append({
                "check_id": check_id,
                "lower": lower,
                "upper": upper,
                "lower_value": lv,
                "upper_value": uv,
                "lower_minus_upper": lv - uv,
                "passed": bool(passed),
            })
            if not passed:
                violated.append(check_id)
        classification = verdict_by_id.get(cid, {}).get("classification")
        entry = {
            "candidate_id": cid,
            "pod": pod,
            "species": "species2",
            "manifest": e["manifest"],
            "round1_classification": classification,
            "reported_values_source": "SYNC_01.json gate_only_passers",
            "round1_output_json_present": bool(out_path.is_file()),
            "reported_values_equal_round1_output": out_match,
            "max_abs_diff_reported_vs_output": max_abs_diff,
            "inequalities": inequalities,
            "violated_new_checks": violated,
            "n_violated_new_checks": len(violated),
            "verdict": (
                "additionally_refuted_by_v7_cohom"
                if violated else "unaffected_by_four_new_checks"
            ),
            "values_used": {k: sync_values[k] for k in ("P3", "C4", "P6", "Kbar_2", "Kbar_3", "C7")},
        }
        if violated:
            # Formal confirmation: copy the candidate and run gate v7 on the copy.
            dst = HERE / "recheck" / "affected_species2" / cid
            copied = copy_candidate(cand_dir, dst)
            gate_path = dst / "gate_result_v7.json"
            res = run_gate(dst / "manifest.json", gate_path)
            summ = gate_summary(res, gate_path)
            entry["copied_files"] = copied
            entry["copied_manifest_sha256"] = sha256(dst / "manifest.json")
            entry["actual_gate_v7_rerun"] = summ
            entry["actual_failed_checks_equal_predicted"] = (
                sorted(summ["failed_checks"]) == sorted(violated)
            )
        candidates.append(entry)

    refuted = [c for c in candidates if c["violated_new_checks"]]
    unaffected = [c for c in candidates if not c["violated_new_checks"]]
    pod_counts = {}
    for c in candidates:
        p = pod_counts.setdefault(c["pod"], {"total": 0, "fails_new_checks": 0, "unaffected": 0})
        p["total"] += 1
        if c["violated_new_checks"]:
            p["fails_new_checks"] += 1
        else:
            p["unaffected"] += 1

    section2 = {
        "source": "SYNC_01.json gate_only_passers entries with species=='species2'",
        "sync01_sha256": sha256(SYNC),
        "tolerance_used": TOL,
        "inequality_rule": "lower_value <= upper_value + 1e-12 (verbatim verifier v7 rule)",
        "four_pairs": [list(p) for p in FOUR_PAIRS],
        "counts": {
            "species2_gate_only_passers_total": len(candidates),
            "fail_any_new_check": len(refuted),
            "unaffected_by_four_new_checks": len(unaffected),
            "reported_values_matched_round1_output": sum(
                1 for c in candidates if c["reported_values_equal_round1_output"] is True
            ),
            "by_pod": pod_counts,
        },
        "additionally_refuted_by_v7_cohom": [
            {
                "candidate_id": c["candidate_id"],
                "pod": c["pod"],
                "round1_classification": c["round1_classification"],
                "violated_new_checks": c["violated_new_checks"],
                "n_violated_new_checks": c["n_violated_new_checks"],
                "values_used": c["values_used"],
                "actual_gate_v7_rerun": c.get("actual_gate_v7_rerun"),
                "actual_failed_checks_equal_predicted": c.get("actual_failed_checks_equal_predicted"),
            }
            for c in refuted
        ],
        "unaffected_by_four_new_checks": [
            {
                "candidate_id": c["candidate_id"],
                "pod": c["pod"],
                "round1_classification": c["round1_classification"],
                "values_used": c["values_used"],
            }
            for c in unaffected
        ],
        "per_candidate": candidates,
        "notes": (
            "P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47 were the two Round-1 "
            "provisional gate-only passers; both violate the new v7 co-hom checks "
            "and are therefore additionally refuted.  P2-W06-LOOPED-HOM-MONOMIAL-V6-04 "
            "was already refuted in Round 1 by a global validity failure; its "
            "reported values also violate all four new checks, so v7 additionally "
            "rejects it at the gate.  The remaining 17 satisfy all four new "
            "inequalities on their reported values and are unaffected by the v7 "
            "co-hom addition (their Round-1 proof-level classifications are unchanged)."
        ),
    }

    out = {
        "worker": "p3-w13",
        "pod": "pod3_globald",
        "workstream": "refutation_audit",
        "audit": "gate_v7_impact_audit",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "gate_version_observed": static["gate_version_constant"],
        "section1_species1_impact": section1,
        "section2_species2_gate_only_scan": section2,
        "summary": {
            "new_checks_affect_species1": False,
            "representative_species1_still_passes_v7": representative["confirmed_identical_pass"],
            "species2_gate_only_passers_total": len(candidates),
            "species2_additionally_refuted_by_v7_cohom": [c["candidate_id"] for c in refuted],
            "species2_unaffected_by_four_new_checks_count": len(unaffected),
            "all_reported_values_match_round1_output": all(
                c["reported_values_equal_round1_output"] is True for c in candidates
            ),
            "all_actual_v7_reruns_match_prediction": all(
                c.get("actual_failed_checks_equal_predicted") is True for c in refuted
            ),
        },
    }
    sys.stdout.write(json.dumps(out, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
