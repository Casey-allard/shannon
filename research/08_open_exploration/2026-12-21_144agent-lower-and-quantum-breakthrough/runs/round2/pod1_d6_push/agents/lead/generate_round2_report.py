#!/usr/bin/env python3
"""Generate Round-2 POD_REPORT.json and POD_REPORT.md for Pod 1 d6 push."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent          # agents/lead
AGENTS = HERE.parent                            # agents
POD = AGENTS.parent                             # pod1_d6_push
ROOT = POD.parents[2]                           # campaign root

R1_BEST = {4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143}
R2_TARGET = {5: 368, 6: 1198}                   # minimal M beating certified baseline
BASELINE = "3.2588407547461085"


def load(p, default=None):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return default


def main():
    roster = load(POD / "ROSTER.json", {})
    lead_verify = load(HERE / "lead_verify_report.json", {})
    shared = load(HERE / "shared_verifier_report.json", {})
    blockers = load(HERE / "blockers_by_agent.json", {}) or {}
    lead_wit = {str(Path(r["file"])).replace("\\", "/"): r for r in lead_verify.get("witnesses", [])}
    shared_by_path = {r.get("path", ""): r for r in shared.get("results", [])}

    members = []
    witnesses = []
    best = dict(R1_BEST)
    for meta in roster.get("members", []):
        name = meta.get("agent")
        is_lead = meta.get("role") == "lead"
        d = AGENTS / ("lead" if is_lead else name)
        files = sorted(str(p.relative_to(d)) for p in d.rglob("*")
                       if p.is_file() and "__pycache__" not in p.parts and "/tmp/" not in str(p))
        scripts = [f for f in files if f.endswith((".py", ".sh", ".c"))]
        outputs = [f for f in files if f.endswith((".json", ".txt", ".log", ".out", ".md", ".sha256"))]
        sub = load(d / "submission.json")
        sub_error = None
        if sub is None:
            sub_error = "missing submission.json"
        else:
            if not is_lead and sub.get("agent") != name:
                sub_error = f"agent field mismatch: {sub.get('agent')}"
            if is_lead and sub.get("agent") not in ("lq-pod1", "lead"):
                sub_error = f"agent field mismatch: {sub.get('agent')}"
            for req in ["agent", "pod", "claim", "status", "scripts", "outputs", "files", "falsifier", "closed_bucket_check"]:
                if req not in sub:
                    sub_error = (sub_error + "; " if sub_error else "") + f"missing field {req}"
            c = (sub.get("claim") or "").lower()
            if "in progress" in c or "placeholder" in c or "work in progress" in c:
                sub_error = (sub_error + "; " if sub_error else "") + "claim still marked in-progress/placeholder"
        agent_wit = []
        for wf in sorted(d.glob("witness_*.json")):
            raw = wf.read_bytes()
            sha = hashlib.sha256(raw).hexdigest()
            wj = load(wf, {})
            rel = str(wf.relative_to(ROOT)).replace("\\", "/")
            lv = lead_wit.get(str(wf).replace("\\", "/")) or {}
            sv = shared_by_path.get(rel) or {}
            side = wf.with_name(wf.name + ".sha256")
            side_ok = None
            if side.exists():
                try:
                    side_ok = side.read_text().split()[0] == sha
                except Exception:
                    side_ok = False
            entry = {
                "path": str(wf.relative_to(POD)).replace("\\", "/"),
                "witness_id": wj.get("witness_id"),
                "d": wj.get("d"),
                "claimed_M": wj.get("claimed_M"),
                "len_points": len(wj.get("points", [])),
                "sha256": sha,
                "sha256_matches_sidecar": side_ok,
                "lead_verified": bool(lv.get("pass")),
                "lead_methods": {
                    "bitmask_conflict": lv.get("method_i_bitmask_conflict"),
                    "cyclic_coordinate_conflict": lv.get("method_ii_cyclic_coordinate_conflict"),
                    "pairwise_conflict": lv.get("method_iii_pairwise_conflict"),
                },
                "shared_verifier_status": sv.get("status"),
                "beats_certified_baseline": lv.get("beats_certified_baseline"),
                "M_root_d": lv.get("M_root_d"),
            }
            agent_wit.append(entry)
            witnesses.append(entry)
            if lv.get("pass") and isinstance(wj.get("d"), int) and isinstance(wj.get("claimed_M"), int):
                best[wj["d"]] = max(best.get(wj["d"], 0), wj["claimed_M"])
        members.append({
            "agent": name, "role": meta.get("role"), "dir": meta.get("dir"),
            "assignment": meta.get("assignment"),
            "has_readme": (d / "README.md").exists(), "has_submission": sub is not None,
            "submission_error": sub_error,
            "status": sub.get("status") if sub else None,
            "claim": sub.get("claim") if sub else None,
            "scripts": scripts, "outputs_count": len(outputs), "outputs_sample": outputs[:60],
            "witnesses": agent_wit,
            "evidence_complete": bool((d / "README.md").exists() and sub is not None and not sub_error and len(scripts) > 0),
            "blocked_items": blockers.get(name, []),
        })

    new_records = [w for w in witnesses if w.get("lead_verified") and isinstance(w.get("d"), int)
                   and w["d"] in R1_BEST and isinstance(w.get("claimed_M"), int) and w["claimed_M"] > R1_BEST[w["d"]]]
    baseline_beaters = [w for w in witnesses if w.get("lead_verified")
                        and isinstance(w.get("d"), int) and w["d"] in R2_TARGET
                        and isinstance(w.get("claimed_M"), int) and w["claimed_M"] >= R2_TARGET[w["d"]]]
    report = {
        "pod": "pod1_d6_push", "pod_id": "lq-pod1", "round": 2,
        "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
        "tree": "tree-cf3b9aaf4be9b9c1", "tasks": "lq-pod1,lq-reallocate",
        "shared_team_task": "task-29",
        "headcount": len(members), "roster_file": "ROSTER.json",
        "roster_verified": all(m["has_submission"] and m["has_readme"] and not m["submission_error"] for m in members),
        "certified_baseline": BASELINE,
        "round1_best_M": {str(k): v for k, v in R1_BEST.items()},
        "round2_target_M_to_beat_certified_baseline": {str(k): v for k, v in R2_TARGET.items()},
        "starting_witness": {"path": "START_d6_M1120.json", "d": 6, "M": 1120,
                             "sha256": "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7"},
        "best_verified_M": {str(k): best[k] for k in sorted(best)},
        "new_records": [
            {k: w.get(k) for k in ["path", "witness_id", "d", "claimed_M", "sha256",
                                   "lead_verified", "shared_verifier_status",
                                   "beats_certified_baseline", "M_root_d"]}
            for w in new_records
        ],
        "certified_baseline_improvements": [
            {k: w.get(k) for k in ["path", "witness_id", "d", "claimed_M", "sha256", "lead_verified"]}
            for w in baseline_beaters
        ],
        "witnesses": witnesses,
        "members": members,
        "pod_blockers": blockers.get("_pod", []),
        "verification_infrastructure": {
            "lead_verifier": "agents/lead/verify_exact.py (3 exact methods)",
            "lead_report": "agents/lead/lead_verify_report.json",
            "shared_verifier_report": "agents/lead/shared_verifier_report.json",
            "shared_verifier_output": "agents/lead/shared_verifier_output.txt",
        },
    }
    with open(POD / "POD_REPORT.json", "w") as f:
        json.dump(report, f, indent=2)
        f.write("\n")

    L = []
    L.append("# Pod 1 Round-2 Report — R2-1 d6 push (M=1120 -> M>=1198) + d5 secondary route")
    L.append("")
    L.append(f"- Pod `pod1_d6_push` (`lq-pod1`), Round 2, tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod1,lq-reallocate`, shared task `task-29`")
    L.append(f"- Headcount: **{len(members)} / 24** (Round-1 roster reactivated; no new workers spawned; ROSTER verified: {report['roster_verified']})")
    L.append(f"- Starting witness: `START_d6_M1120.json`, d=6 M=1120, SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` (from Round-1 w09)")
    L.append(f"- Certified baseline: `Theta(C7) >= {BASELINE}`; d6 needs **M>=1198**, d5 needs **M>=368** to beat it.")
    L.append("")
    L.append("## Best verified M per dimension")
    L.append("")
    L.append("| d | Round-1 best M | Round-2 best verified M | target to beat baseline | baseline beaten? |")
    L.append("|---:|---:|---:|---:|---|")
    for d in sorted(R1_BEST):
        tgt = R2_TARGET.get(d)
        flag = "n/a"
        if tgt is not None:
            flag = "YES" if best[d] >= tgt else "NO"
        L.append(f"| {d} | {R1_BEST[d]} | **{best[d]}** | {tgt if tgt is not None else 'n/a'} | {flag} |")
    L.append("")
    L.append("## New records / baseline beaters")
    L.append("")
    if new_records:
        L.append("| witness | d | M | baseline beaten? | lead verify | shared verifier | SHA-256 |")
        L.append("|---|---:|---:|---|---|---|---|")
        for w in new_records:
            L.append(f"| `{w['path']}` | {w['d']} | {w['claimed_M']} | {w['beats_certified_baseline']} | {w['lead_verified']} | {w['shared_verifier_status']} | `{w['sha256']}` |")
    else:
        L.append("No new verified record above the Round-1 best was produced by Pod 1 in Round 2.")
    L.append("")
    if baseline_beaters:
        L.append("**CERTIFIED-BASELINE IMPROVEMENT(S) FOUND:** " + ", ".join(
            f"d={w['d']} M={w['claimed_M']} ({w['path']})" for w in baseline_beaters))
    else:
        L.append("**No Pod-1 witness beats the certified baseline** (d6 M<1198; d5 M<368). Corridor unchanged.")
    L.append("")
    L.append("## Per-member ledger (24 agents)")
    L.append("")
    L.append("| agent | status | evidence | witnesses | claim (short) |")
    L.append("|---|---|---|---|---|")
    for m in members:
        ev = "complete" if m["evidence_complete"] else "INCOMPLETE:" + str(m["submission_error"])
        c = (m["claim"] or "").replace("\n", " ").replace("|", "/")
        c = c[:230] + ("..." if len(c) > 230 else "")
        L.append(f"| `{m['agent']}` | {m['status']} | {ev} | {len(m['witnesses'])} | {c} |")
    L.append("")
    L.append("## Member files and blocked items")
    L.append("")
    for m in members:
        L.append(f"### `{m['agent']}` — {m['status']} ({m['role']})")
        L.append(f"- Assignment: {m['assignment']}")
        L.append(f"- Dir: `{m['dir']}`; files={len(m['scripts'])+m['outputs_count']} (scripts={len(m['scripts'])}, outputs={m['outputs_count']})")
        L.append(f"- Evidence complete: {m['evidence_complete']}; submission_error: {m['submission_error']}")
        for w in m["witnesses"]:
            L.append(f"- Witness: `{w['path']}` (d={w['d']}, M={w['claimed_M']}, sha256={w['sha256']}, lead_pass={w['lead_verified']}, shared={w['shared_verifier_status']}, baseline_beaten={w['beats_certified_baseline']})")
        if m["blocked_items"]:
            for b in m["blocked_items"]:
                L.append(f"- Blocked/limit: {b}")
        else:
            L.append("- Blocked/limit: none stated")
        L.append("")
    L.append("## Pod-level blockers and limitations")
    L.append("")
    for b in report["pod_blockers"]:
        L.append(f"- {b}")
    L.append("")
    L.append("## Verification")
    L.append("")
    ss = shared.get("summary", {})
    L.append(f"- Lead independent exact verifier: `agents/lead/verify_exact.py` -> `agents/lead/lead_verify_report.json` (all seeds/START and all Round-2 `witness_*.json` present at final scan).")
    L.append(f"- Shared Pod-6 verifier final run: {ss.get('passed')}/{ss.get('checked')} passed, {ss.get('failed')} failed (`agents/lead/shared_verifier_report.json`).")
    L.append("- Every claimed new record is an explicit integer `Z7^d` witness in WITNESS_FORMAT; no unverified record is claimed. Negative search statements are finite-neighborhood/heuristic, not optimality proofs.")
    (POD / "POD_REPORT.md").write_text("\n".join(L) + "\n")
    print(json.dumps({"headcount": len(members), "best": best,
                      "new_records": [(w["path"], w["claimed_M"]) for w in new_records],
                      "baseline_beaters": [(w["path"], w["claimed_M"]) for w in baseline_beaters],
                      "incomplete": [m["agent"] for m in members if not m["evidence_complete"]]}, indent=2))


if __name__ == "__main__":
    main()
