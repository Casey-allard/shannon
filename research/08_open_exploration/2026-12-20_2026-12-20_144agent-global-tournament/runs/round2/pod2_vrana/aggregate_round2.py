#!/usr/bin/env python3
"""Aggregate Round-2 Pod 2 contributions into runs/round2/pod2_vrana/ROUND2_REPORT.{json,md}."""
from __future__ import annotations

import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

R2 = Path(__file__).resolve().parents[1]          # runs/round2
POD = R2 / "pod2_vrana"
CAMPAIGN = R2.parents[1]
ENV = dict(os.environ)

PO1 = R2 / "po1_closedwalk_fcc"
PO2 = R2 / "po2_msquad"
REF = R2 / "refutation_audit"

EXPECTED_WORKERS = [f"p2-w{i:02d}" for i in range(1, 24)]
ALL = ["pod2-vrana"] + EXPECTED_WORKERS
PO1_TEAM = ["p2-w04"] + ["p2-w01", "p2-w03", "p2-w05", "p2-w06", "p2-w07", "p2-w08", "p2-w09", "p2-w10", "p2-w11"]
PO2_TEAM = ["p2-w22"] + ["p2-w12", "p2-w13", "p2-w14", "p2-w15", "p2-w16", "p2-w17", "p2-w20", "p2-w21"]
SUPPORT = ["p2-w23", "p2-w02", "p2-w18", "p2-w19"]


def sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path: Path):
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except Exception as exc:  # noqa: BLE001
        return {"_read_error": f"{type(exc).__name__}: {exc}"}


def scan_contrib(root: Path):
    out = []
    cdir = root / "contrib"
    if not cdir.is_dir():
        return out
    for d in sorted(cdir.iterdir()):
        if not d.is_dir():
            continue
        entry = {"agent": d.name, "dir": str(d), "files": {}}
        for fn in ("submission.json", "README.md"):
            entry["files"][fn] = (d / fn).is_file() and (d / fn).stat().st_size > 0
        pyfiles = sorted(f.name for f in d.iterdir() if f.is_file() and f.suffix == ".py")
        outfiles = sorted(f.name for f in d.iterdir() if f.is_file() and "output" in f.name and f.suffix == ".json")
        entry["script_files"] = pyfiles
        entry["output_files"] = outfiles
        entry["files"]["script"] = bool(pyfiles)
        entry["files"]["output"] = bool(outfiles)
        entry["complete"] = all(entry["files"].values())
        entry["missing"] = [k for k, v in entry["files"].items() if not v]
        s = read_json(d / "submission.json") if entry["files"]["submission.json"] else {}
        entry["status"] = s.get("status")
        entry["claim"] = s.get("claim")
        entry["workstream"] = s.get("workstream") or root.name
        out.append(entry)
    return out


def main() -> int:
    contribs = {
        "po1": scan_contrib(PO1),
        "po2": scan_contrib(PO2),
        "pod2_vrana": scan_contrib(POD),
        "refutation_audit": scan_contrib(REF),
    }
    # member -> list of contrib dirs
    member_map = {}
    for ws, rows in contribs.items():
        for r in rows:
            member_map.setdefault(r["agent"], []).append({"workstream": ws, **r})

    members = []
    for name in ALL:
        rows = member_map.get(name, [])
        complete_here = [r for r in rows if r["complete"]]
        expected_ws = []
        if name == "pod2-vrana":
            expected_ws = ["pod2_vrana", "refutation_audit"]
        elif name in PO1_TEAM:
            expected_ws = ["po1"]
            if name in ("p2-w04",):
                expected_ws.append("refutation_audit")
        elif name in PO2_TEAM:
            expected_ws = ["po2"]
            if name in ("p2-w22",):
                expected_ws.append("refutation_audit")
        else:
            expected_ws = ["pod2_vrana"]
        members.append({
            "agent": name,
            "role": ("PO-1 lead" if name == "p2-w04" else "PO-2 lead" if name == "p2-w22" else
                     "PO-1" if name in PO1_TEAM else "PO-2" if name in PO2_TEAM else
                     "support" if name in SUPPORT else "lead"),
            "expected_workstreams": expected_ws,
            "contribs": [{"workstream": r["workstream"], "dir": r["dir"], "complete": r["complete"],
                          "status": r["status"], "claim": r["claim"], "missing": r["missing"]}
                         for r in rows],
            "any_complete": bool(complete_here),
        })

    # workstream report files
    ws_reports = {}
    for name, root in (("po1", PO1), ("po2", PO2)):
        files = {}
        for fn in ("ROUND2_REPORT.json", "ROUND2_REPORT.md", "KILL_ADDENDUM.json", "KILL_ADDENDUM.md"):
            f = root / fn
            files[fn] = {"exists": f.is_file(), "sha256": sha256(f), "path": str(f)}
        ws_reports[name] = files

    # Round-1 candidates rechecked under gate v7 (lead copies)
    gate_v7 = {}
    for cid in ("P2-W04-CLOSEDWALK-FCC", "P2-W22-MS-QUAD-47"):
        gpath = REF / "contrib" / "pod2-vrana" / cid / "gate_result.json"
        g = read_json(gpath) if gpath.is_file() else {}
        gate_v7[cid] = {
            "gate_result_path": str(gpath),
            "sha256": sha256(gpath),
            "gate_version": g.get("gate_version"),
            "passed": g.get("passed"),
            "failed_checks": g.get("failed_checks"),
            "raw_values": (g.get("raw_output") or {}).get("values"),
        }

    total = sum(len(v) for v in contribs.values())
    complete = sum(1 for v in contribs.values() for r in v if r["complete"])
    pod2_names = set(ALL)
    all_contrib_agents = sorted(member_map)
    report = {
        "pod": "pod2_vrana",
        "round": 2,
        "timeline": {"tree": "c5f2cc0dd3e255de", "tasks": "r2-po1,r2-po2,reallocate", "shared_tasks": ["task-13", "task-15", "task-20"]},
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "root": str(POD),
        "gate_version": "2026-12-20-v7",
        "pod2_headcount": len(ALL),
        "members": members,
        "contrib_counts": {
            "total_contrib_dirs": total,
            "complete_contrib_dirs": complete,
            "incomplete_all": [{"workstream": ws, "agent": r["agent"], "dir": r["dir"], "missing": r["missing"], "superseded_scratch": r["agent"] in {x["agent"] for vv in contribs.values() for x in vv if x["complete"]}}
                               for ws, rows in contribs.items() for r in rows if not r["complete"]],
            "incomplete_without_complete_deliverable": [{"workstream": ws, "agent": r["agent"], "dir": r["dir"], "missing": r["missing"]}
                               for ws, rows in contribs.items() for r in rows if not r["complete"] and r["agent"] not in {x["agent"] for vv in contribs.values() for x in vv if x["complete"]}],
            "pod2_agents_with_complete_contrib": sum(1 for m in members if m["any_complete"]),
            "cross_pod_agents_seen": sorted(set(all_contrib_agents) - pod2_names),
        },
        "contribs": contribs,
        "workstream_reports": ws_reports,
        "round1_candidates_gate_v7": gate_v7,
        "proof_level_verdicts": {
            "PO-1": {
                "candidate_id": "P2-W04-CLOSEDWALK-FCC",
                "verdict": "REFUTED as a Vrana spectral point and as a tensor-closed corner family.",
                "v7_failed_checks": ["gate0.monotonicity.P3_le_Kbar_2", "gate0.monotonicity.C4_le_Kbar_2",
                                     "gate0.monotonicity.P6_le_Kbar_3", "gate0.monotonicity.P6_le_C7"],
                "tensor_counterexample": "G=H=C7, w=19^3*51^(-223/100) in (1,6/5), b=c=(H,L,L,L,L,L,H), L=2(w-1), H=5-4w; b in C(C7); J independent 10-set in C7xC7 has weight 1+4(w-1)^2>1, so b tensor b not in STAB(C7xC7)^o. Also C17 uniform counterexample (p2-w04).",
                "p4_witness": "phi(P3)=2.436977360452>2=phi(Kbar2); phi(C4)=2.068510089292>2; phi(P6)=3.373720863911>3=phi(Kbar3) and >phi(C7)=3.278602262107.",
            },
            "PO-2": {
                "candidate_id": "P2-W22-MS-QUAD-47",
                "verdict": "REFUTED as a Vrana spectral point by verified co-hom P6<=Kbar_3.",
                "v7_failed_checks": ["gate0.monotonicity.P6_le_Kbar_3"],
                "witness": "phi(P6)=201/61=3.295081967213115 > 3=phi(Kbar_3); hom bar(P6)->K3 via colour classes {0,1},{2,3},{4,5}. P6=C7=201/61 so P6<=C7 is not violated.",
            },
        },
        "survivors": [],
        "exact_paths": {
            "pod_root": str(POD),
            "po1": str(PO1),
            "po2": str(PO2),
            "refutation_audit": str(REF),
            "assignments": str(POD / "ROUND2_ASSIGNMENTS.md"),
            "redirect": str(POD / "ROUND2_REDIRECT.md"),
            "lead_refutation_audit": str(REF / "contrib" / "pod2-vrana"),
            "lead_po1_p4_check": str(POD / "contrib" / "pod2-vrana" / "verify_po1_p4.py"),
            "lead_po1_counterexample_check": str(POD / "contrib" / "pod2-vrana" / "verify_po1_counterexample.py"),
            "round1_w04_manifest": str(CAMPAIGN / "runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/manifest.json"),
            "round1_msquad_manifest": str(CAMPAIGN / "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json"),
        },
    }
    (POD / "ROUND2_REPORT.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    L = []
    L.append("# Pod 2 Round-2 report — `pod2-vrana` (ORD-7 / PO-1 + PO-2 refutation audit)\n")
    L.append(f"Generated: {report['generated_at_utc']}  ")
    L.append("Timeline: tree=`c5f2cc0dd3e255de`; logical tasks=`r2-po1,r2-po2,reallocate`; shared tasks `task-13` (PO-1), `task-15` (PO-2), `task-20` (support).  ")
    L.append(f"Pod root: `{POD}`  ")
    L.append(f"Shared verifier: gate v7 (`check outs/verify_candidate.py`, GATE_VERSION `2026-12-20-v7`)\n")
    L.append("## Bottom line\n")
    L.append("- **Zero survivors.** Both Round-1 provisional tables are proof-level REFUTED; no Θ(C7) bound moved; corridor unchanged.")
    L.append("- **PO-1 `P2-W04-CLOSEDWALK-FCC`: REFUTED** on gate v7 (4 co-hom failures) and by explicit tensor-closure counterexamples (C7, C17) plus P1–P4 witnesses.")
    L.append("- **PO-2 `P2-W22-MS-QUAD-47`: REFUTED** on gate v7 by verified co-hom `P6 <= Kbar_3`: φ(P6)=201/61>3=φ(Kbar₃).")
    L.append("\n## Gate v7 reruns (lead copies)\n")
    for cid, info in gate_v7.items():
        L.append(f"- `{cid}`: gate_version={info['gate_version']}, passed={info['passed']}, failed={info['failed_checks']}")
        L.append(f"  - gate_result: `{info['gate_result_path']}` sha256 `{info['sha256']}`")
    L.append("\n## Workstream reports\n")
    for ws, files in ws_reports.items():
        for fn, info in files.items():
            L.append(f"- {ws}/{fn}: exists={info['exists']} sha256={info['sha256']} path=`{info['path']}`")
    L.append("\n## Contributions\n")
    L.append(f"- Total contrib dirs: **{total}**; complete (all four deliverables): **{complete}**; pod2 agents with complete contrib: **{report['contrib_counts']['pod2_agents_with_complete_contrib']}/{len(ALL)}**.")
    L.append(f"- Incomplete dirs total: {len(report['contrib_counts']['incomplete_all'])} (superseded pre-redirect scratch = {sum(1 for x in report['contrib_counts']['incomplete_all'] if x['superseded_scratch'])}).")
    uns = report["contrib_counts"]["incomplete_without_complete_deliverable"]
    L.append(f"- Incomplete dirs whose agent has NO complete deliverable elsewhere: **{len(uns)}**" + (f" — {uns}" if uns else " (none among pod2 agents; see JSON for cross-pod pending dirs)."))
    L.append(f"- Cross-pod agents seen: {report['contrib_counts']['cross_pod_agents_seen']}")
    for ws, rows in contribs.items():
        L.append(f"\n### {ws} contribs (complete deliverables)\n")
        L.append("| agent | status | claim (truncated) |")
        L.append("|---|---|---|")
        for r in rows:
            if not r["complete"]:
                continue
            claim = str(r.get("claim", "")).replace("|", "/").replace("\n", " ")[:220]
            L.append(f"| `{r['agent']}` | {r.get('status','-')} | {claim} |")
    L.append("\n## Directories\n")
    for m in members:
        ds = ", ".join(f"`{c['dir']}`" for c in m["contribs"]) or "NONE"
        L.append(f"- `{m['agent']}` ({m['role']}): {ds}")
    (POD / "ROUND2_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")

    print(json.dumps({
        "pod2_headcount": len(ALL),
        "contrib_counts": report["contrib_counts"],
        "gate_v7_passed": {k: v["passed"] for k, v in gate_v7.items()},
    }, indent=2)[:3000])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
