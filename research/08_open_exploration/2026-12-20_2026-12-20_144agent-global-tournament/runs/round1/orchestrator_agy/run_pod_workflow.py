"""Resumable per-pod run_workflow driver for Round 1 of the 144-agent Theta(C7) tournament."""
from __future__ import annotations

import json
from pathlib import Path

WORKSPACE = Path(WORKSPACES[0])
CAMPAIGN_REL = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
CAMPAIGN_DIR = WORKSPACE / CAMPAIGN_REL

pod_name = args["pod"]
roster_path = Path(args["roster_path"])
exclude_leads = bool(args.get("exclude_leads", False))

roster = json.loads(roster_path.read_text(encoding="utf-8"))
pod_agents = [
    a for a in roster["agents"]
    if a["pod"] == pod_name and not (exclude_leads and a["role_type"] == "lead")
]
if not pod_agents:
    raise RuntimeError(f"No agents found for pod={pod_name} (exclude_leads={exclude_leads})")

waves_map: dict[int, list[dict]] = {}
for a in pod_agents:
    waves_map.setdefault(int(a["wave"]), []).append(a)
ordered_waves = [waves_map[k] for k in sorted(waves_map)]

RESULT_SCHEMA = {
    "type": "object",
    "properties": {
        "agent_id": {"type": "string"},
        "status": {"type": "string"},
        "is_candidate": {"type": "boolean"},
        "gate_passed": {"type": "boolean"},
        "summary": {"type": "string"},
        "key_files": {"type": "array", "items": {"type": "string"}},
    },
    "required": ["agent_id", "status", "is_candidate", "gate_passed", "summary", "key_files"],
}

COMMON_PREAMBLE = f"""HARD GLOBAL RULES (MANDATORY — VIOLATION = AUTO-REJECT):
1. Read `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28) and `{CAMPAIGN_REL}/checks/exclusion_buckets.json` first (do NOT read giant archive logs wholesale).
2. Auto-rejected closed buckets: (1) any fixed-level Lasserre/Terwilliger SDP, (2) any l2/Hilbert norm or Hilbert-space PSD relaxation, (3) any field/submodular/fractional Haemers rank, (4) any degree-2 RLT/Shor LP, (5) any scalar 3-tensor functor. You must name your closest bucket(s) and explicitly state which closed assumption you break (or confirm exact kill).
3. 60-second executable gate for ANY candidate (must run with CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error):
   `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B {CAMPAIGN_REL}/checks/verify_candidate.py --manifest <your_dir>/manifest.json --json-out <your_dir>/gate_result.json`
   - Species 2: finite values for Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7; Gate 1 (Kbar_m >= m and submultiplicative), Gate 2 (C5 >= sqrt(5)=2.23606797749979), Gate 3 (C7 < 3.3176672073940954 and Cbar7 > 2.109916264174742), complement duality C7*Cbar7 >= 7.
   - Species 1: named higher_is_better certified margin at d=4,5,6,7 strictly beating (3/7)^d at d=5,6,7 (and honest distinction between certified all-7^d-coordinate bound vs empirical measurement!).
4. ENVIRONMENT LOCK & LOCAL NOTES:
   - Always run shell commands with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1` and `python3 -B -W error`.
   - Do NOT use `scripts/archive_search.py` (it hardcodes `/home/callard/shannon` and fails on macOS); use `rg`/`grep` or direct file reads instead.
   - Installed Python libs: `numpy`, `scipy`, `cvxpy`, `clarabel`, `scs`. NOT installed: `sympy`, `ortools`, `networkx`, `numba`.
   - Lean 4.32.2 is at `/opt/homebrew/bin/lean`. NO `.lake/` Mathlib cache exists locally — any `.lean` files MUST be standalone pure Lean 4.32.2 (core/`Init` only, zero external imports, zero `sorry`, verified with `lean <file>` and `#print axioms`).
   - Staged record codes (read-only):
     * d=4 (M=108): `research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json`
     * d=5 (M=367): `research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json`
     * d=6 (M=1109): `research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt`
     * d=7 (M=3670): `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt`
     * d=7 (M=3686): `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt`
   - Calibration ground truth: `scripts/calibration_suite.py` (`C5`, `c5_nonlinear_keyed_flat_4d`, `G27`, `W32.3`).
5. PROTECTED PATHS & GIT:
   - NEVER modify `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`, `memory/`, `HANDOFF.md`, `PLAN.md`, `MASTER_OBSTRUCTION_MAP_2026-12-20.md`, or any read-only campaign.
   - NEVER run `git commit`, `git push`, `git switch`, `git restore`, or `git checkout`.
   - NEVER spawn further subagents.
   - Delete any compiled binaries or `__pycache__` you create; leave `scratch/` clean.
6. STRICT ROUND-1 ISOLATION:
   - Do NOT read or copy outputs from any OTHER pod under `runs/round1/`. Stay strictly within your own pod/subteam inputs and existing repo files (Pods 1-4 work purely from the map + repo; Pod 5 works from the map + `ShannonC7/` read-only + own staging; Pod 6 prep works from the map + repo + `checks/`).
7. EVIDENCE CONTRACT (NO PROSE-ONLY CLAIMS):
   - Write ALL outputs strictly inside your assigned directory `<agent_dir>` (except Pod 5 `.lean` modules also go in `{CAMPAIGN_REL}/runs/round1/pod5_lean/staging/`).
   - Required files in `<agent_dir>`:
     * `submission.json` (matching `{CAMPAIGN_REL}/templates/SUBMISSION_TEMPLATE.json`, valid JSON)
     * One runnable `script.py` + captured `output.json` (or compilable `.lean` file + compile/axiom log)
     * Short `README.md` stating what is proved, what is only numerical, and what was killed
     * If proposing a candidate: also `manifest.json`, `evaluate.py`, `output.json`, and `gate_result.json` produced by `checks/verify_candidate.py`.
   - Valid status vocabulary: `proved (Lean)`, `proved (written proof)`, `computer-assisted (exact arithmetic)`, `numerical`, `refuted`, `conjecture`, `killed`.
   - Be rigorously honest: negative results and exact kills are first-class progress. Never fabricate citations, proofs, or numbers. Keep compute brisk (finish well within a few minutes; never launch huge runaway searches).
"""


def _is_done(spec: dict) -> dict | None:
    sub_path = WORKSPACE / spec["dir"] / "submission.json"
    if not sub_path.is_file():
        return None
    try:
        data = json.loads(sub_path.read_text(encoding="utf-8"))
        if isinstance(data, dict) and data.get("agent") and data.get("claim"):
            return {
                "agent_id": spec["agent_id"],
                "status": str(data.get("status", "cached")),
                "is_candidate": bool(data.get("is_candidate", False)),
                "gate_passed": bool(data.get("gate_passed", False)),
                "summary": f"Resumed existing submission.json ({data.get('status')})",
                "key_files": [str(sub_path.relative_to(WORKSPACE))],
            }
    except Exception:
        return None
    return None


def _build_prompt(spec: dict) -> str:
    agent_dir = spec["dir"]
    lead_extra = ""
    if spec["role_type"] == "lead":
        if spec["pod"] == "pod1_transplant":
            lead_extra = f"\nNOTE: As subteam lead, you MAY read your own subteam's worker directories inside `{CAMPAIGN_REL}/runs/round1/pod1_transplant/subteams/{spec['subteam']}/` (do NOT read other subteams or other pods)."
        else:
            lead_extra = f"\nNOTE: As pod lead, you MAY read all worker directories inside `{CAMPAIGN_REL}/runs/round1/{spec['pod']}/` (do NOT read any other pod)."
    return (
        f"Role: {spec['agent_id']} — {spec['title']}\n"
        f"Pod: {spec['pod']}" + (f" / Subteam: {spec['subteam']}" if spec["subteam"] else "") + "\n"
        f"Assigned directory: `{agent_dir}`\n"
        f"Repository root: `{WORKSPACE}`\n"
        f"{lead_extra}\n\n"
        f"{COMMON_PREAMBLE}\n"
        f"ASSIGNMENT:\n{spec['assignment']}\n\n"
        f"When done, call `finish` with your exact agent_id `{spec['agent_id']}`, status, is_candidate, gate_passed, concise factual summary (with key exact numbers), and list of relative file paths written."
    )


async def _run_one(spec: dict) -> dict:
    cached = _is_done(spec)
    if cached is not None:
        log(f"[SKIP] {spec['agent_id']} already complete")
        return cached
    prompt = _build_prompt(spec)
    last_err = ""
    for attempt in (1, 2):
        try:
            log(f"[START] {spec['agent_id']} (attempt {attempt}, model={spec['model']})")
            res = await agent(
                prompt=prompt,
                schema=RESULT_SCHEMA,
                role=f"{spec['agent_id']}: {spec['title'][:36]}",
                type_name="self",
                workspace="inherit",
                model=spec["model"],
            )
            log(f"[DONE] {spec['agent_id']} -> {res.get('status')} (cand={res.get('is_candidate')}, gate={res.get('gate_passed')})")
            return res
        except Exception as exc:  # noqa: BLE001 - isolate sibling failures
            last_err = f"{type(exc).__name__}: {exc}"
            log(f"[ERR] {spec['agent_id']} attempt {attempt} failed: {last_err}")
    return {
        "agent_id": spec["agent_id"],
        "status": "ERROR",
        "is_candidate": False,
        "gate_passed": False,
        "summary": f"Failed after 2 attempts: {last_err}",
        "key_files": [],
    }


phase(f"Pod {pod_name} ({len(pod_agents)} agents, {len(ordered_waves)} waves)")
all_results: list[dict] = []
for w_idx, wave_specs in enumerate(ordered_waves, start=1):
    phase(f"{pod_name} — Wave {w_idx}/{len(ordered_waves)} ({len(wave_specs)} agents)")
    wave_res = await parallel(wave_specs, _run_one)
    all_results.extend(wave_res)

ok = [r for r in all_results if r.get("status") != "ERROR"]
errs = [r for r in all_results if r.get("status") == "ERROR"]
cands = [r for r in all_results if r.get("is_candidate")]
gates = [r for r in all_results if r.get("gate_passed")]

summary = {
    "pod": pod_name,
    "total_agents": len(all_results),
    "completed": len(ok),
    "errors": len(errs),
    "candidates": len(cands),
    "gate_passed": len(gates),
    "error_agents": [{"agent_id": e["agent_id"], "summary": e["summary"]} for e in errs],
    "gate_passed_agents": [g["agent_id"] for g in gates],
}
log(f"POD SUMMARY {pod_name}: {json.dumps(summary)}")
print(json.dumps(summary, indent=2))
