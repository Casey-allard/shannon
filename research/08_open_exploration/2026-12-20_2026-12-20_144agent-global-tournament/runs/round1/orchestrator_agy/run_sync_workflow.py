"""Hard Sync Barrier run_workflow driver (Pod 6 lead + deterministic gate re-verification)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

WORKSPACE = Path(WORKSPACES[0])
CAMPAIGN_REL = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
CAMPAIGN_DIR = WORKSPACE / CAMPAIGN_REL
ROUND1_DIR = CAMPAIGN_DIR / "runs" / "round1"
GATE_SCRIPT = CAMPAIGN_DIR / "checks" / "verify_candidate.py"

phase("Deterministic Sync Inventory & Independent Gate Sweep")

submissions: list[dict] = []
for sub_path in sorted(ROUND1_DIR.rglob("submission.json")):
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
for manifest in sorted(ROUND1_DIR.rglob("manifest.json")):
    out_json = manifest.parent / "gate_result_sync.json"
    proc = subprocess.run(
        [sys.executable, "-B", str(GATE_SCRIPT), "--manifest", str(manifest), "--json-out", str(out_json)],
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
        "gate_result_sync": str(out_json.relative_to(WORKSPACE)),
        "exit_code": proc.returncode,
        "candidate_id": gate_data.get("candidate_id"),
        "species": gate_data.get("species"),
        "passed": bool(gate_data.get("passed", False)),
        "failed_checks": gate_data.get("failed_checks", []),
        "claim": gate_data.get("claim"),
    })

lean_files = sorted(str(p.relative_to(WORKSPACE)) for p in (ROUND1_DIR / "pod5_lean" / "staging").glob("*.lean")) if (ROUND1_DIR / "pod5_lean" / "staging").is_dir() else []
gate_passed_list = [m for m in manifest_results if m["passed"]]

log(f"Found {len(submissions)} submission.json, {len(manifest_results)} manifest.json ({len(gate_passed_list)} gate-PASSED), {len(lean_files)} Lean staging files")

inventory_path = ROUND1_DIR / "pod6_redteam" / "sync_01_inventory.json"
inventory_path.parent.mkdir(parents=True, exist_ok=True)
inventory = {
    "submissions_count": len(submissions),
    "manifests_count": len(manifest_results),
    "gate_passed_count": len(gate_passed_list),
    "lean_staging_count": len(lean_files),
    "gate_passed": gate_passed_list,
    "all_manifests": manifest_results,
    "lean_files": lean_files,
    "submissions": submissions,
}
inventory_path.write_text(json.dumps(inventory, indent=2) + "\n", encoding="utf-8")

phase("Pod 6 Lead (p6_lead) Hard Sync Audit & Synthesis")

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
        "summary",
        "files_written",
    ],
}

p6_lead_prompt = f"""Role: p6_lead — Pod 6 Hard Sync Barrier Synthesizer (Agent #144 of 144)
Repository root: `{WORKSPACE}`
Campaign root: `{CAMPAIGN_REL}`
Sync inventory (just computed deterministically by re-running `checks/verify_candidate.py`): `{CAMPAIGN_REL}/runs/round1/pod6_redteam/sync_01_inventory.json`

HARD SYNC BARRIER IS NOW OPEN: You are authorized and required to read outputs from ALL six pods under `{CAMPAIGN_REL}/runs/round1/`, plus `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`.

STRICT RULES:
- Run all shell commands with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1` and `python3 -B -W error`.
- Do NOT modify `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`, `memory/`, or `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (write proposed appends to `MASTER_OBSTRUCTION_MAP_APPEND_01.md` only; root integrates).
- Do NOT run git commands.
- Be strictly adversarial: discard prose-only claims, verify every gate-passing candidate's actual code & math (watch for hardcoded JSON, O(1)-conditioning disguised as global-in-d, empirical-only record-code values disguised as certified upper bounds, false C_5 kills, Buckets 1-28 duplicates, or single-solver SCS errors).

REQUIRED DELIVERABLES:
1. `{CAMPAIGN_REL}/SYNC_01.md` — containing ONLY these four sections:
   - `## 1. Surviving Candidates (Exact Scripts & Numbers)` (if zero genuinely survive adversarial audit, explicitly list every gate-passing/near-miss submission and its exact kill reason!)
   - `## 2. Newly Compiled Lean 4 Lemmas` (exact file paths, verified zero-sorry compile count, axiom check status)
   - `## 3. Newly Proved Impossibility Theorems (Proposed for MASTER_OBSTRUCTION_MAP)` (only concrete script-verified or proof-verified new kills not already in Buckets 1-28)
   - `## 4. Reallocation Orders (Round 2)` (concrete assignment of every dead sub-team / worker group onto either attacking the strongest surviving partial result or a fresh cross-domain transplant queue)
2. `{CAMPAIGN_REL}/SYNC_01.json` — structured machine-readable mirror of SYNC_01.md including `escalation_triggered` (`true` ONLY if a candidate genuinely passes all 3 Species 2 gates including `C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7` & complement duality without cheating, OR genuinely certifies `Phi_d(vartheta-eps) < 1` uniformly past `d=5`).
3. `{CAMPAIGN_REL}/MASTER_OBSTRUCTION_MAP_APPEND_01.md` — clean markdown table rows (Buckets 29+) for newly proved, script-verified obstructions only (or explicitly note none meet the threshold).
4. `{CAMPAIGN_REL}/runs/round1/pod6_redteam/p6_lead/submission.json` (plus `README.md` and any audit `script.py` / `output.json` you ran).

First run `p6_w23/aggregate_round1.py` if present and inspect `sync_01_inventory.json`, `POD1`..`POD5` summaries, `pod4_witness/witness_catalog.json`, and every `manifest.json` whose `passed` is `true` in `sync_01_inventory.json`. Then independently audit any surviving candidate directly with Python before setting `escalation_triggered`.
"""

lead_res = await agent(
    prompt=p6_lead_prompt,
    schema=LEAD_SCHEMA,
    role="p6_lead: Hard Sync Barrier SYNC_01",
    type_name="self",
    workspace="inherit",
    model="pro",
)
log(f"p6_lead finished: escalation_triggered={lead_res['escalation_triggered']}, survivors={lead_res['surviving_candidates']}")

# If escalation genuinely triggered, run immediate independent verification + Lean staging probe
escalation_notes = None
if lead_res.get("escalation_triggered") and lead_res.get("surviving_candidates"):
    phase("ESCALATION: Independent Adversarial Verification + Lean Check")
    surv = lead_res["surviving_candidates"]
    adv_prompt = (
        f"ESCALATION ADVERSARIAL VERIFIER: Independently verify surviving candidate(s) {surv} from scratch "
        f"(zero shared code with the candidate author). Check exact graph definitions, Kbar_2..4 validity, "
        f"strong-product submultiplicativity (including C5^2, C7^2, C7 x Cbar7, C5 x C7, C7^3), C5 >= sqrt(5), "
        f"C7 < vartheta(C7), Cbar7 > 1+sec(pi/7), C7*Cbar7 >= 7, G27 control, dual-solver CLARABEL vs SCS if SDP, "
        f"and Buckets 1-28 duplication. Write report to `{CAMPAIGN_REL}/runs/round1/pod6_redteam/ESCALATION_ADVERSARIAL_CHECK.json`."
    )
    lean_prompt = (
        f"ESCALATION LEAN 4 FORMALIZER: Attempt immediate standalone pure Lean 4.32.2 formalization (under "
        f"`{CAMPAIGN_REL}/runs/round1/pod5_lean/staging/EscalationCandidate.lean`, zero sorry, `#print axioms`) "
        f"of the core lemma/certificate for surviving candidate(s) {surv}. Report exact compile status and any gap caught at compile time."
    )
    adv_res, lean_res = await parallel(
        [
            ("adv", adv_prompt, "Escalation Adversarial Verifier"),
            ("lean", lean_prompt, "Escalation Lean 4 Formalizer"),
        ],
        lambda item: agent(
            prompt=item[1],
            schema={"type": "string"},
            role=item[2],
            type_name="self",
            workspace="inherit",
            model="pro",
        ),
    )
    escalation_notes = {"adversarial": adv_res, "lean": lean_res}

final = {
    "inventory_counts": {
        "submissions": len(submissions),
        "manifests": len(manifest_results),
        "gate_passed": len(gate_passed_list),
        "lean_staging": len(lean_files),
    },
    "p6_lead": lead_res,
    "escalation_notes": escalation_notes,
}
print(json.dumps(final, indent=2))
