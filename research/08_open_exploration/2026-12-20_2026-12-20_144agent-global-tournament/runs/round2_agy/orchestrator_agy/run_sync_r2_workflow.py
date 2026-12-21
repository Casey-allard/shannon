"""Hard Sync Barrier run_workflow driver for Round 2 AGY (SYNC_02_AGY)."""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

WORKSPACE = Path(WORKSPACES[0])
CAMPAIGN_REL = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
CAMPAIGN_DIR = WORKSPACE / CAMPAIGN_REL
ROUND2_DIR = CAMPAIGN_DIR / "runs" / "round2_agy"
GATE_SCRIPT = CAMPAIGN_DIR / "checks" / "verify_candidate.py"
PY315 = "/opt/homebrew/opt/python@3.15/bin/python3"

phase("Round-2 AGY Deterministic Inventory & Gate v8 Sweep (Python 3.15)")

submissions: list[dict] = []
for sub_path in sorted(ROUND2_DIR.rglob("submission.json")):
    try:
        data = json.loads(sub_path.read_text(encoding="utf-8"))
        submissions.append({
            "path": str(sub_path.relative_to(WORKSPACE)),
            "agent": data.get("agent"),
            "pod": data.get("pod"),
            "subteam": data.get("subteam"),
            "status": data.get("status"),
            "is_candidate": bool(data.get("is_candidate", False)),
            "gate_passed_claimed": bool(data.get("gate_passed", False)),
            "claim": data.get("claim"),
        })
    except Exception as exc:
        submissions.append({"path": str(sub_path.relative_to(WORKSPACE)), "parse_error": str(exc)})

env = dict(os.environ)
env["CUDA_VISIBLE_DEVICES"] = ""
env["PYTHONDONTWRITEBYTECODE"] = "1"

manifest_results: list[dict] = []
for manifest in sorted(ROUND2_DIR.rglob("manifest.json")):
    out_json = manifest.parent / "gate_result_sync_r2.json"
    proc = subprocess.run(
        [PY315, "-B", "-W", "error", str(GATE_SCRIPT), "--manifest", str(manifest), "--json-out", str(out_json)],
        cwd=str(CAMPAIGN_DIR),
        env=env,
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )
    gate_data = {}
    if out_json.is_file():
        try:
            gate_data = json.loads(out_json.read_text(encoding="utf-8"))
        except Exception as exc:
            gate_data = {"parse_error": str(exc)}
    manifest_results.append({
        "manifest": str(manifest.relative_to(WORKSPACE)),
        "gate_result_sync_r2": str(out_json.relative_to(WORKSPACE)),
        "exit_code": proc.returncode,
        "gate_version": gate_data.get("gate_version"),
        "python_executable": gate_data.get("python_executable"),
        "candidate_id": gate_data.get("candidate_id"),
        "species": gate_data.get("species"),
        "passed": bool(gate_data.get("passed", False)),
        "failed_checks": gate_data.get("failed_checks", []),
        "claim": gate_data.get("claim"),
    })

lean_dir = ROUND2_DIR / "pod5_lean" / "staging"
lean_files = sorted(str(p.relative_to(WORKSPACE)) for p in lean_dir.glob("*.lean")) if lean_dir.is_dir() else []
gate_passed_list = [m for m in manifest_results if m["passed"]]

log(f"R2 AGY: {len(submissions)} submissions, {len(manifest_results)} manifests ({len(gate_passed_list)} Gate-v8 PASSED), {len(lean_files)} Lean staging files")

inv_path = ROUND2_DIR / "pod6_redteam" / "sync_02_agy_inventory.json"
inv_path.parent.mkdir(parents=True, exist_ok=True)
inv_path.write_text(
    json.dumps({
        "python_executable": PY315,
        "gate_version": "2026-12-20-v8",
        "submissions_count": len(submissions),
        "manifests_count": len(manifest_results),
        "gate_passed_count": len(gate_passed_list),
        "lean_staging_count": len(lean_files),
        "gate_passed": gate_passed_list,
        "all_manifests": manifest_results,
        "lean_files": lean_files,
        "submissions": submissions,
    }, indent=2) + "\n",
    encoding="utf-8",
)

phase("Pod 6 Lead (p6_r2_lead) Round-2 Hard Sync Audit & SYNC_02_AGY")

LEAD_SCHEMA = {
    "type": "object",
    "properties": {
        "agent_id": {"type": "string"},
        "status": {"type": "string"},
        "surviving_candidates": {"type": "array", "items": {"type": "string"}},
        "escalation_triggered": {"type": "boolean"},
        "escalation_reason": {"type": "string"},
        "lean_compiled_count": {"type": "integer"},
        "new_obstructions_count": {"type": "integer"},
        "d4_terwilliger_phi4_vartheta": {"type": "string"},
        "d4_terwilliger_phi4_330": {"type": "string"},
        "best_d7_d8_witnesses": {"type": "string"},
        "summary": {"type": "string"},
        "files_written": {"type": "array", "items": {"type": "string"}},
    },
    "required": [
        "agent_id",
        "status",
        "surviving_candidates",
        "escalation_triggered",
        "escalation_reason",
        "lean_compiled_count",
        "new_obstructions_count",
        "d4_terwilliger_phi4_vartheta",
        "d4_terwilliger_phi4_330",
        "best_d7_d8_witnesses",
        "summary",
        "files_written",
    ],
}

lead_prompt = f"""Role: p6_r2_lead — Pod 6 Round-2 AGY Hard Sync Barrier Synthesizer (Agent #144 of 144)
Repository root: `{WORKSPACE}`
Campaign root: `{CAMPAIGN_REL}`
Round-2 AGY root: `{CAMPAIGN_REL}/runs/round2_agy/`
Sync inventory (just computed deterministically under Python 3.15 + Gate v8): `{CAMPAIGN_REL}/runs/round2_agy/pod6_redteam/sync_02_agy_inventory.json`

HARD SYNC BARRIER IS NOW OPEN for `runs/round2_agy/`: read ALL six pods inside `{CAMPAIGN_REL}/runs/round2_agy/`, plus `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`.
**STRICT ISOLATION:** Do NOT touch or overwrite `runs/round2/`, `SYNC_01.*`, `SYNC_02.*`, `SYNC_02_ADDENDUM.md`, `MASTER_OBSTRUCTION_MAP_APPEND_01.md`, `MASTER_OBSTRUCTION_MAP_APPEND_02.md`, `ROUND2_BRIEF.md`, `ShannonC7/`, `papers/`, `RESULTS.md`, `memory/`, or `MASTER_OBSTRUCTION_MAP_2026-12-20.md`. Do NOT run git commands.

Use `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 {PY315} -B -W error` for all Python commands.

REQUIRED DELIVERABLES (DISTINCT `_AGY` FILENAMES!):
1. `{CAMPAIGN_REL}/SYNC_02_AGY.md` — containing ONLY these four sections:
   - `## 1. Surviving Candidates (Exact Scripts & Numbers)` (if 0 survive adversarial audit, list every Gate-v8 passer/near-miss and exact kill reason, PLUS the exact `d=4` 3-point Terwilliger/Lasserre-2 SDP results from Pod 3 and the `p2_w12` odd-cycle hyperbolic power-sum verdict from Pod 1 `g4`).
   - `## 2. Newly Compiled Lean 4 Lemmas` (exact file paths, verified zero-sorry compile count, axiom check status in `runs/round2_agy/pod5_lean/staging/`).
   - `## 3. Newly Proved Impossibility Theorems (Proposed for MASTER_OBSTRUCTION_MAP)` (only concrete script-verified or proof-verified new kills not already in Buckets 1–37 or the 3 Round-2 exclusions).
   - `## 4. Reallocation Orders (Round 3)` (concrete reallocation of dead subteams onto any surviving partial result or next unclosed target).
2. `{CAMPAIGN_REL}/SYNC_02_AGY.json` — machine-readable mirror including `escalation_triggered`.
3. `{CAMPAIGN_REL}/MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md` — clean markdown table rows (Buckets 38+) for newly proved, script-verified obstructions only (or explicitly note none).
4. `{CAMPAIGN_REL}/runs/round2_agy/pod6_redteam/p6_r2_lead/submission.json`, `README.md`, `script.py`, `output.json`.

Be strictly adversarial: verify every Gate-v8 passer's code, CLARABEL dual-eig/residual receipt, `C_5@sqrt(5)` null-separation, Pod 4 witness counts (exact double-check), and Pod 5 Lean audit report.
"""

lead_res = await agent(
    prompt=lead_prompt,
    schema=LEAD_SCHEMA,
    role="p6_r2_lead: Round-2 AGY Hard Sync (SYNC_02_AGY)",
    type_name="self",
    workspace="inherit",
    model="pro",
)
log(f"p6_r2_lead done: escalation={lead_res['escalation_triggered']}, survivors={lead_res['surviving_candidates']}")

escalation_notes = None
if lead_res.get("escalation_triggered") and lead_res.get("surviving_candidates"):
    phase("ESCALATION: Independent Adversarial Verification + Lean 4 Check")
    surv = lead_res["surviving_candidates"]
    adv_prompt = (
        f"ESCALATION ADVERSARIAL VERIFIER (Round 2 AGY): Independently verify surviving candidate(s) {surv} "
        f"from scratch under {PY315} (zero shared code). Check all Gate v8 inequalities, dual-eig/residual "
        f"receipts, C5@sqrt(5) null-separation, G27 control, Cbar_7 sqcup K_1, Paley(17), and Buckets 1-37. "
        f"Write `{CAMPAIGN_REL}/runs/round2_agy/pod6_redteam/ESCALATION_ADVERSARIAL_R2_AGY.json`."
    )
    lean_prompt = (
        f"ESCALATION LEAN 4 FORMALIZER (Round 2 AGY): Attempt immediate standalone pure Lean 4.32.2 formalization "
        f"(under `{CAMPAIGN_REL}/runs/round2_agy/pod5_lean/staging/EscalationCandidateR2.lean`, zero sorry, `#print axioms`) "
        f"of the core certificate/lemma for {surv}. Report exact compile status and any gap caught at compile time."
    )
    adv_res, lean_res = await parallel(
        [("adv", adv_prompt, "R2 Escalation Adversarial Verifier"), ("lean", lean_prompt, "R2 Escalation Lean Formalizer")],
        lambda item: agent(prompt=item[1], schema={"type": "string"}, role=item[2], type_name="self", workspace="inherit", model="pro"),
    )
    escalation_notes = {"adversarial": adv_res, "lean": lean_res}

print(json.dumps({
    "inventory_counts": {
        "submissions": len(submissions),
        "manifests": len(manifest_results),
        "gate_passed": len(gate_passed_list),
        "lean_staging": len(lean_files),
    },
    "p6_r2_lead": lead_res,
    "escalation_notes": escalation_notes,
}, indent=2))
