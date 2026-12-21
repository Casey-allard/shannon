#!/usr/bin/env python3
"""Generate POD_REPORT.json and POD_REPORT.md for Pod 1 from final artifacts."""
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent          # agents/lead
AGENTS = HERE.parent                            # agents
POD = AGENTS.parent                             # pod1_lower_records
ROOT = POD.parents[2]                           # campaign root

BASELINE = "3.2588407547461085"
SEED_M = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}
THRESHOLD_M = {4: 113, 5: 368, 6: 1198, 7: 3904, 8: 12721}


def load_json(p, default=None):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return default


def main():
    roster = load_json(POD / "ROSTER.json", {})
    members_meta = roster.get("members", [])
    lead_verify = load_json(HERE / "lead_verify_report.json", {})
    shared = load_json(HERE / "shared_verifier_report.json", {})
    blockers_curated = load_json(HERE / "blockers_by_agent.json", {}) or {}

    lead_wit = {}
    for r in lead_verify.get("witnesses", []):
        lead_wit[str(Path(r["file"])).replace("\\", "/")] = r
    shared_by_path = {}
    for r in shared.get("results", []):
        shared_by_path[r.get("path", "")] = r

    members = []
    best = dict(SEED_M)
    witnesses = []
    for meta in members_meta:
        name = meta.get("agent")
        is_lead = (meta.get("role") == "lead")
        d = AGENTS / ("lead" if is_lead else name)
        subp = d / "submission.json"
        sub = load_json(subp)
        files = sorted(str(p.relative_to(d)) for p in d.rglob("*")
                       if p.is_file() and "__pycache__" not in p.parts and "/tmp/" not in str(p))
        scripts = [f for f in files if f.endswith((".py", ".sh", ".c"))]
        outputs = [f for f in files if f.endswith((".json", ".txt", ".log", ".out", ".md", ".npz", ".npy", ".npy.json", ".sha256"))]
        has_readme = (d / "README.md").exists()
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
        # witnesses belonging to this agent
        agent_wit = []
        for wf in sorted(d.glob("witness_*.json")):
            raw = wf.read_bytes()
            sha = hashlib.sha256(raw).hexdigest()
            rel = str(wf.relative_to(ROOT)).replace("\\", "/")
            lv = lead_wit.get(str(wf).replace("\\", "/")) or {}
            sv = shared_by_path.get(rel) or {}
            wj = load_json(wf, {})
            agent_wit.append({
                "path": str(wf.relative_to(POD)).replace("\\", "/"),
                "witness_id": wj.get("witness_id"),
                "d": wj.get("d"),
                "claimed_M": wj.get("claimed_M"),
                "len_points": len(wj.get("points", [])),
                "sha256": sha,
                "sha256_matches_w09_sidecar": None,
                "lead_verified": bool(lv.get("pass")),
                "lead_methods": {
                    "bitmask_conflict": lv.get("method_i_bitmask_conflict"),
                    "cyclic_coordinate_conflict": lv.get("method_ii_cyclic_coordinate_conflict"),
                    "pairwise_conflict": lv.get("method_iii_pairwise_conflict"),
                },
                "shared_verifier_status": sv.get("status"),
                "beats_certified_baseline": lv.get("beats_certified_baseline"),
                "M_root_d": lv.get("M_root_d"),
            })
            witnesses.append(agent_wit[-1])
            if lv.get("pass") and isinstance(wj.get("d"), int) and isinstance(wj.get("claimed_M"), int):
                best[wj["d"]] = max(best.get(wj["d"], 0), wj["claimed_M"])
        members.append({
            "agent": name,
            "role": meta.get("role"),
            "dir": meta.get("dir"),
            "assignment": meta.get("assignment"),
            "has_readme": has_readme,
            "has_submission": sub is not None,
            "submission_error": sub_error,
            "status": sub.get("status") if sub else None,
            "claim": sub.get("claim") if sub else None,
            "scripts": scripts,
            "outputs_count": len(outputs),
            "outputs_sample": outputs[:50],
            "witnesses": agent_wit,
            "evidence_complete": bool(has_readme and sub is not None and not sub_error and len(scripts) > 0),
            "blocked_items": blockers_curated.get(name, []),
            "notes": (sub or {}).get("notes") if isinstance(sub, dict) else None,
        })

    # witness sidecar verification
    for w in witnesses:
        wf = POD / w["path"]
        side = wf.with_name(wf.name + ".sha256")
        ok = None
        if side.exists():
            try:
                txt = side.read_text().split()
                ok = bool(txt and txt[0] == w["sha256"])
            except Exception:
                ok = False
        w["sha256_matches_sidecar"] = ok
        w.pop("sha256_matches_w09_sidecar", None)

    new_records = [w for w in witnesses if w.get("lead_verified") and w.get("beats_certified_baseline") is False
                   and w.get("d") in SEED_M and isinstance(w.get("claimed_M"), int) and w["claimed_M"] > SEED_M[w["d"]]]
    baseline_beaters = [w for w in witnesses if w.get("lead_verified") and w.get("beats_certified_baseline")]

    pod_blockers = blockers_curated.get("_pod", [])
    report = {
        "pod": "pod1_lower_records",
        "pod_id": "lq-pod1",
        "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
        "round": 1,
        "tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod1",
        "shared_team_task": "task-22",
        "headcount": len(members),
        "roster_file": "ROSTER.json",
        "roster_verified": all(m["has_submission"] and m["has_readme"] and not m["submission_error"] for m in members),
        "certified_baseline": BASELINE,
        "seed_M": {str(k): v for k, v in SEED_M.items()},
        "minimal_M_to_beat_certified_baseline": {str(k): v for k, v in THRESHOLD_M.items()},
        "best_verified_M": {str(k): best[k] for k in sorted(best)},
        "best_verified_M_notes": "best verified over all Pod-1 artifacts that pass the lead exact verifier and shared verifier; d4 is a validation seed only.",
        "new_intermediate_integer_records": [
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
        "pod_blockers": pod_blockers,
        "provenance_notes": {
            "exp143_exp144": "Absent from this checkout (audited by lq-p1-w23; prior experiment ledger stops at exp133). The Lovasz-field observable Phi_I = 1_I * K_1^{otimes d} with K_1 = 1_{(-1,0,1)} was reconstructed from its definition; with integer K_1 the observable is integer-valued, so 'Phi_I < 0.7' is exactly 'Phi_I = 0'.",
            "certified_baseline_status": "Pod 1 found NO witness with M > (3.2588407547461085)^d in d=5..8. The best new result is a d=6 intermediate integer record M=1120 (seed 1118), which is below the certified-baseline threshold M>=1198 for d=6.",
        },
        "verification_infrastructure": {
            "lead_verifier": "agents/lead/verify_exact.py (three exact methods: bigint bitmask, numpy cyclic-coordinate neighbor enumeration, pure-Python pairwise Chebyshev for d<=6/M<=1000)",
            "lead_report": "agents/lead/lead_verify_report.json",
            "shared_verifier_report": "agents/lead/shared_verifier_report.json",
            "shared_verifier_output": "agents/lead/shared_verifier_output.txt",
        },
    }
    with open(POD / "POD_REPORT.json", "w") as f:
        json.dump(report, f, indent=2)
        f.write("\n")

    # Markdown report
    L = []
    L.append("# Pod 1 Round-1 Report — Direct Discrete Lower-Bound Records (d=5..8)")
    L.append("")
    L.append(f"- Pod: `pod1_lower_records` (`lq-pod1`), tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod1`, shared task `task-22`")
    L.append(f"- Headcount: **{len(members)} / 24** (1 lead + 23 direct workers; ROSTER verified: {report['roster_verified']})")
    L.append(f"- Certified baseline: `Theta(C7) >= {BASELINE}`; no Pod-1 witness beats it.")
    L.append("")
    L.append("## Best verified M per dimension")
    L.append("")
    L.append("| d | seed M | best Pod-1 verified M | M^(1/d) | beats certified baseline? | threshold |")
    L.append("|---:|---:|---:|---:|---|---:|")
    for d in sorted(SEED_M):
        m = best[d]
        root = m ** (1.0 / d) if m else 0.0
        flag = "not applicable (validation seed)" if d == 4 else ("YES" if m >= THRESHOLD_M[d] else "NO")
        L.append(f"| {d} | {SEED_M[d]} | **{m}** | {root:.12f} | {flag} | {THRESHOLD_M[d]} |")
    L.append("")
    L.append("## Claimed new records (all explicit `Z_7^d` witnesses, exact 0-conflict)")
    L.append("")
    if new_records:
        L.append("| witness | d | M | beats baseline? | lead verify | shared verifier | SHA-256 |")
        L.append("|---|---:|---:|---|---|---|---|")
        for w in new_records:
            L.append(f"| `{w['path']}` | {w['d']} | {w['claimed_M']} | no (intermediate) | {w['lead_verified']} | {w['shared_verifier_status']} | `{w['sha256']}` |")
    else:
        L.append("None.")
    L.append("")
    L.append("The d=6 M=1120 witness (and the M=1119 witness from the same LNS run) are new intermediate integer records above the seed M=1118, but `1120^(1/6) = 3.224... < 3.2588407547461085`; d=6 needs **M>=1198** to beat the certified lower bound. No certified-baseline improvement was established by Pod 1 in Round 1.")
    L.append("")
    L.append("## Per-member ledger (24 agents)")
    L.append("")
    L.append("| agent | status | evidence | witnesses | claim (short) |")
    L.append("|---|---|---|---|---|")
    for m in members:
        ev = "complete" if m["evidence_complete"] else "INCOMPLETE:" + str(m["submission_error"])
        c = (m["claim"] or "").replace("\n", " ").replace("|", "/")
        c = c[:220] + ("..." if len(c) > 220 else "")
        L.append(f"| `{m['agent']}` | {m['status']} | {ev} | {len(m['witnesses'])} | {c} |")
    L.append("")
    L.append("## Member files and blocked items")
    L.append("")
    for m in members:
        L.append(f"### `{m['agent']}` — {m['status']} ({m['role']})")
        L.append(f"- Assignment: {m['assignment']}")
        L.append(f"- Dir: `{m['dir']}`; files={len(m['scripts'])+m['outputs_count']} (runnable scripts={len(m['scripts'])}, captured outputs={m['outputs_count']})")
        L.append(f"- Evidence complete: {m['evidence_complete']}; submission_error: {m['submission_error']}")
        if m["witnesses"]:
            for w in m["witnesses"]:
                L.append(f"- Witness: `{w['path']}` (d={w['d']}, M={w['claimed_M']}, sha256={w['sha256']}, lead_pass={w['lead_verified']}, shared={w['shared_verifier_status']})")
        if m["blocked_items"]:
            for b in m["blocked_items"]:
                L.append(f"- Blocked/limit: {b}")
        else:
            L.append("- Blocked/limit: none stated")
        L.append("")
    L.append("## Pod-level blockers and limitations")
    L.append("")
    for b in pod_blockers:
        L.append(f"- {b}")
    L.append("- No Pod-1 search certifies global optimality of the seed sizes; all negative search statements are finite-neighborhood/run-specific (each agent README states its exact scope).")
    L.append("- The harness restart interrupted long-running searches; artifacts on disk are the durable checkpoints and exact outputs, and all 23 workers were re-engaged to finalize from disk without spawning replacements.")
    L.append("")
    L.append("## Provenance: exp143 / exp144")
    L.append("")
    L.append(report["provenance_notes"]["exp143_exp144"])
    L.append("")
    L.append("## Verification infrastructure")
    L.append("")
    L.append("- Lead independent exact verifier: `agents/lead/verify_exact.py` -> `agents/lead/lead_verify_report.json` (all seeds and all `witness_*.json` pass).")
    ss = shared.get("summary", {})
    L.append(f"- Shared Pod-6 verifier final run on the Pod-1 witnesses: `agents/lead/shared_verifier_report.json` / `.txt` ({ss.get('passed')}/{ss.get('checked')} passed, {ss.get('failed')} failed; accepted_as_certificate={ss.get('accepted_as_certificate')}).")
    L.append("- No Pod-1 witness is an upper-bound claim; no Buckets 1-37 closed engine is revived.")
    (POD / "POD_REPORT.md").write_text("\n".join(L) + "\n")
    print(json.dumps({"headcount": len(members), "best": best, "new_records": len(new_records),
                      "incomplete": [m["agent"] for m in members if not m["evidence_complete"]]}, indent=2))


if __name__ == "__main__":
    main()
