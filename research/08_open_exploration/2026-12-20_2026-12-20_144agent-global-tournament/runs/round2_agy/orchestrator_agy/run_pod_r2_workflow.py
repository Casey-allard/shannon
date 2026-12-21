"""Resumable per-pod run_workflow driver for Round 2 AGY (runs/round2_agy/)."""
from __future__ import annotations

import json
from pathlib import Path

WORKSPACE = Path(WORKSPACES[0])
CAMPAIGN_REL = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
PY315 = "/opt/homebrew/opt/python@3.15/bin/python3"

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

COMMON_PREAMBLE = f"""ROUND-2 AGY HARD GLOBAL RULES (MANDATORY — VIOLATION = AUTO-REJECT):
1. Read `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (§2 Buckets 1–28, §8 Buckets 29–37) and `{CAMPAIGN_REL}/runs/round2_agy/ROUND2_AGY_BRIEF.md` first.
2. **Closed Buckets 1–37 + 3 NEW Round-2 Exclusions (do NOT waste seats re-proposing them):**
   - Auto-rejected families: fixed-level Lasserre/Terwilliger SDP, l2/Hilbert/PSD relaxation, field/submodular Haemers rank, degree-2 RLT/Shor LP, scalar 3-tensor functor, plus Buckets 29–37 (CB/Paulsen/Haagerup/Kosaki, diagonal-slice Haemers/MPS/M^k/tdet/multiplicity-CLP, ordered deg-3/H<=S_4, Vinberg/V(m,r)/K_exp/octonions/Max-Rains, sign-flip pinching/pi_p/p-Hoffman/Riesz/Barthe/Talagrand, cluster/Pirogov-Sinai/Kikuchi/Bethe-Hessian, KM diag-spike/const-r, polar-reciprocal/F5_polar_KL, poset non-pinning/p2_w11/P2-W04/P2-W22).
   - NEW Exclusion 1: `POD1C-FINITE-POSET-ANSATZ` global extension is refuted at 8 vertices (`Cbar_7 sqcup K_1` gives `c*theta(C_7)=1.0180>1`, `Paley(17)` hits `1+sqrt(5)=3.236068`).
   - NEW Exclusion 2: Finite-order k-body Shearer on cube-injection `U = X - V mod 7` (`T4-SHEARER-TC-1118`) is blind for all `k < d` (ceilings >= 3.419 across d=4..7).
   - NEW Exclusion 3: Single-vertex `P_3^d` local Lovasz-field `Phi_I(x)` has no variance floor (`min|Phi-1| <= 3.24e-7` by d=10).
   - `p2_w11` (`T_7(1.75)`) bifurcation is RETIRED (killed under v7/v8).
3. **GATE v8 (PINNED TO PYTHON 3.15):**
   `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 {PY315} -B {CAMPAIGN_REL}/checks/verify_candidate.py --manifest <your_dir>/manifest.json --json-out <your_dir>/gate_result.json`
   - Species 2 (19 keys): includes `K_2>=1, Cbar9>=2, C9>=sqrt(18), C9_sq>=18, C13>=sqrt(39), Petbar>=2, Cbar9<=Cbar7, C7<=C9, C7<=Pet, C9_sq<=C9^2, C9*Cbar9>=9, Pet*Petbar>=10`.
   - Species 1: requires `c5_control` (`d4..d7 <= 1e-9` on tight `C_5@sqrt(5)`), `is_certified_all_coords: true`, `assumes_irrational_integer_size: false`.
   - AST anti-hardcoding screen rejects literal constant tables and zero-compute evaluators.
   - Any `cvxpy`/SDP evaluator MUST output `solver_receipt` with `solver='CLARABEL'`, `status='optimal'`, `min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`.
   - `closest_buckets` accepts IDs `1..37`.
4. **ENVIRONMENT LOCK:**
   - Always run Python with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 {PY315} -B -W error` (numpy 2.5.4, scipy 1.18.1, cvxpy 1.9.4, clarabel 0.11.1, scs 3.4.0). Do NOT use default `python3` (3.14 lacks numpy/cvxpy) and do NOT use `scripts/archive_search.py`.
   - Lean 4.32.2 is at `/opt/homebrew/bin/lean` (no local Mathlib cache — pure `Init`-only Lean 4.32.2, zero `sorry`, `#print axioms`).
   - Staged record codes (read-only):
     * d=4 (M=108): `research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json`
     * d=5 (M=367): `research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json`
     * d=6 (M=1109): `research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt`
     * d=6 (M=1118): `{CAMPAIGN_REL}/runs/round1/pod4_witness/data/d6_stage25_1118.txt`
     * d=7 (M=3670): `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt`
     * d=7 (M=3686): `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt`
     * d=8 (M=12143): `{CAMPAIGN_REL}/runs/round1/pod4_witness/data/d8_stage21_12143.txt`
5. **PROTECTED PATHS & STRICT ISOLATION:**
   - NEVER touch `runs/round2/`, `SYNC_01.*`, `SYNC_02.*`, `SYNC_02_ADDENDUM.md`, `MASTER_OBSTRUCTION_MAP_APPEND_01.md`, `MASTER_OBSTRUCTION_MAP_APPEND_02.md`, `ROUND2_BRIEF.md`, `ShannonC7/`, `papers/`, `RESULTS.md`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`, `memory/`, or `MASTER_OBSTRUCTION_MAP_2026-12-20.md`.
   - NEVER run git commands. Delete any `__pycache__` or compiled binaries you create. Do NOT spawn subagents.
   - Round-2 pod isolation: do NOT read other pods' outputs under `runs/round2_agy/`.
6. **EVIDENCE CONTRACT:**
   - Write strictly inside `<agent_dir>` (and Pod 5 `.lean` files in `{CAMPAIGN_REL}/runs/round2_agy/pod5_lean/staging/`).
   - Required: `submission.json` (valid JSON matching template), runnable `script.py` + `output.json` (or `.lean` + compile/axiom log), concise `README.md` separating proved / exact / numerical / killed. If proposing a candidate: `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` via Gate v8.
   - Valid statuses: `proved (Lean)`, `proved (written proof)`, `computer-assisted (exact arithmetic)`, `numerical`, `refuted`, `conjecture`, `killed`. Be rigorously honest; keep compute brisk.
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
            lead_extra = f"\nNOTE: As subteam lead, you MAY read your own subteam's worker dirs inside `{CAMPAIGN_REL}/runs/round2_agy/pod1_transplant/subteams/{spec['subteam']}/` (NOT other subteams/pods)."
        else:
            lead_extra = f"\nNOTE: As pod lead, you MAY read all worker dirs inside `{CAMPAIGN_REL}/runs/round2_agy/{spec['pod']}/` (NOT any other pod)."
    return (
        f"Role: {spec['agent_id']} — {spec['title']}\n"
        f"Pod: {spec['pod']}" + (f" / Subteam: {spec['subteam']}" if spec["subteam"] else "") + "\n"
        f"Assigned directory: `{agent_dir}`\n"
        f"Repository root: `{WORKSPACE}`\n"
        f"{lead_extra}\n\n"
        f"{COMMON_PREAMBLE}\n"
        f"ASSIGNMENT:\n{spec['assignment']}\n\n"
        f"When done, call `finish` with exact agent_id `{spec['agent_id']}`, status, is_candidate, gate_passed, concise factual summary (with exact numbers), and list of relative file paths written."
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
        except Exception as exc:  # noqa: BLE001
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


phase(f"Round-2 AGY Pod {pod_name} ({len(pod_agents)} agents, {len(ordered_waves)} waves)")
all_results: list[dict] = []
for w_idx, wave_specs in enumerate(ordered_waves, start=1):
    phase(f"R2 {pod_name} — Wave {w_idx}/{len(ordered_waves)} ({len(wave_specs)} agents)")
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
log(f"R2 POD SUMMARY {pod_name}: {json.dumps(summary)}")
print(json.dumps(summary, indent=2))
