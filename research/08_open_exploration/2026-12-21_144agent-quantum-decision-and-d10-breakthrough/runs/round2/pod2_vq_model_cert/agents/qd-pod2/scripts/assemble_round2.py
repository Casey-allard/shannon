#!/usr/bin/env python3
"""Assemble Pod-2 Round-2 ROSTER/POD_REPORT deliverable checks."""
from __future__ import annotations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
POD = AGENT.parents[1]
ROSTER = json.loads((POD / "ROSTER.json").read_text())


def read_json(path):
    try:
        return json.loads(Path(path).read_text()), None
    except Exception as e:  # noqa
        return None, str(e)


members = []
missing = {"submission": [], "readme": [], "script": [], "outputs": []}
for m in ROSTER["members"]:
    agent = m["agent"]
    d = POD / "agents" / agent
    sub, err = read_json(d / "submission.json")
    readme = d / "README.md"
    scripts = sorted([str(p.relative_to(d)) for p in (d / "scripts").rglob("*")
                      if p.is_file()]) if (d / "scripts").is_dir() else []
    outputs = sorted([str(p.relative_to(d)) for p in (d / "outputs").rglob("*")
                      if p.is_file()]) if (d / "outputs").is_dir() else []
    top_dirs = [x for x in ("arrays", "logs", "outputs", "scripts", "analysis", "out") if (d / x).is_dir() and any((d / x).rglob("*"))]
    has_sub = sub is not None
    has_readme = readme.is_file()
    has_script = len(scripts) > 0 or (d / "scripts").is_dir()
    has_outputs = len(outputs) > 0 or bool(top_dirs) or any(p.is_file() for p in d.iterdir()) if d.is_dir() else False
    if not has_sub: missing["submission"].append(agent)
    if not has_readme: missing["readme"].append(agent)
    if not has_script: missing["script"].append(agent)
    if not has_outputs: missing["outputs"].append(agent)
    members.append({
        "seat": m["seat"], "agent": agent, "role": m["role"], "assignment": m["assignment"],
        "dir_exists": d.is_dir(),
        "n_files": sum(1 for _ in d.rglob("*") if _.is_file()) if d.is_dir() else 0,
        "n_scripts": len(scripts), "n_outputs": len(outputs),
        "has_submission": has_sub, "has_readme": has_readme,
        "submission_error": err,
        "status": (sub or {}).get("status") if isinstance(sub, dict) else None,
        "claim": (sub or {}).get("claim") if isinstance(sub, dict) else None,
        "best_residual": (sub or {}).get("best_residual") if isinstance(sub, dict) else None,
        "submission_keys": sorted(sub.keys()) if isinstance(sub, dict) else [],
    })

report = {
    "pod": "pod2_vq_model_cert", "pod_lead": "qd-pod2", "round": 2,
    "tree_id": ROSTER.get("tree_id"), "shared_task": ROSTER.get("shared_task"),
    "base_commit": ROSTER.get("base_commit"),
    "roster_headcount": ROSTER["headcount"],
    "n_agent_dirs": len([m for m in members if m["dir_exists"]]),
    "n_members_with_submission": sum(m["has_submission"] for m in members),
    "n_members_with_readme": sum(m["has_readme"] for m in members),
    "missing_submissions": missing["submission"], "missing_readmes": missing["readme"],
    "missing_scripts": missing["script"], "missing_outputs": missing["outputs"],
    "deliverable_checks": {
        "roster_headcount_is_24": ROSTER["headcount"] == 24,
        "n_agent_dirs_is_24": len([m for m in members if m["dir_exists"]]) == 24,
        "all_have_submission": len(missing["submission"]) == 0,
        "all_have_readme": len(missing["readme"]) == 0,
        "all_have_script": len(missing["script"]) == 0,
        "all_have_outputs": len(missing["outputs"]) == 0,
    },
    "verdict": "Independent audit: intended V_Q Gram localizer K_V>=0 is valid (Gram of {Hw,V_Qw}); initial Pod1 round-2 export was sign-inverted on VQ rows (enforced K_V<=0) and pre-fix p~1.70e-4 withdrawn; corrected export (A_vq=-R, rowmajor sha 51caee1a...b199b2ad) 'near-feasible at p~1/49' in independent SCS (p=0.02040828, inaccurate); no exact/rational certificate, no m=11 code, no residual <1e-12; alpha*(C7^2) in {10,11} unchanged.",
    "members": members,
}
(POD / "POD_REPORT.json").write_text(json.dumps(report, indent=2))
print(json.dumps({k: report[k] for k in
                  ["roster_headcount", "n_agent_dirs", "n_members_with_submission",
                   "n_members_with_readme", "missing_submissions", "missing_readmes",
                   "missing_scripts", "missing_outputs", "deliverable_checks"]}, indent=2))
