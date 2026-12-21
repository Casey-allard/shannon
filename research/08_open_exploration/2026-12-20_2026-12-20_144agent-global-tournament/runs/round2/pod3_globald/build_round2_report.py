#!/usr/bin/env python3
"""Pod-3 Round-2 lead aggregator (ORD-8 / task-19).

Scans the ORD-8 contributions of official p3-w01..p3-w23 under:
  runs/round2/po1_closedwalk_fcc/contrib/<agent>/
  runs/round2/po2_msquad/contrib/<agent>/
  runs/round2/t4_globald/contrib/<agent>/
and writes:
  runs/round2/pod3_globald/ROUND2_REPORT.json + .md   (Pod-3 aggregate)
  runs/round2/t4_globald/ROUND2_REPORT.json + .md     (T-4 workstream report)

Read-only outside pod3's own report files.  Stdlib only.
"""
from __future__ import annotations

import datetime
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
ROUND1 = R2.parent / "round1"
CAMPAIGN = R2.parents[1]

ASSIGNMENTS = {
    "refutation_audit": ["p3-w04", "p3-w05", "p3-w07", "p3-w09",
                         "p3-w10", "p3-w11", "p3-w13", "p3-w16"],
    "t4_globald": ["p3-w01", "p3-w02", "p3-w03", "p3-w12", "p3-w18",
                   "p3-w20", "p3-w23", "p3-w06", "p3-w08", "p3-w14",
                   "p3-w15", "p3-w17", "p3-w19", "p3-w21", "p3-w22"],
}
WORKSTREAM_TITLES = {
    "refutation_audit": "Refutation audit — gate v7 co-homomorphism certificates (PO-1/PO-2 redirected)",
    "t4_globald": "T-4 — fresh all-d global-in-d obstruction on all 7^d coordinates",
}
SUPERSEDED = {
    "po1_closedwalk_fcc": ["p3-w04", "p3-w05", "p3-w07", "p3-w09",
                           "p3-w10", "p3-w11", "p3-w13", "p3-w16"],
    "po2_msquad": ["p3-w17", "p3-w19", "p3-w21", "p3-w22",
                   "p3-w15", "p3-w06", "p3-w08", "p3-w14"],
    "note": "At ~19:22 EST the root announced gate v7 refutes P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47 by co-homomorphism monotonicity; PO-1/PO-2 obligations are moot. The 16 agents were redirected: 8 to refutation_audit/, 8 to T-4 support. Partial files under po1/po2 contrib dirs are superseded and not counted.",
}


def load_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def scan_agent(ws: str, agent: str) -> dict:
    cdir = R2 / ws / "contrib" / agent
    files = sorted(p.name for p in cdir.iterdir() if p.is_file()) if cdir.is_dir() else []
    sub = load_json(cdir / "submission.json") if cdir.is_dir() else None
    rec = {
        "agent": agent,
        "workstream": ws,
        "dir": str(cdir.relative_to(CAMPAIGN)) if cdir.exists() else None,
        "exists": cdir.is_dir(),
        "files": files,
        "has_submission": sub is not None,
        "has_script": any(n.endswith(".py") for n in files),
        "has_output": "output.json" in files,
        "has_readme": "README.md" in files,
    }
    if sub:
        rec.update({
            "subteam": sub.get("subteam") or sub.get("workstream"),
            "claim": sub.get("claim"),
            "status": sub.get("status"),
            "is_candidate": sub.get("is_candidate"),
            "gate_passed": sub.get("gate_passed"),
            "all_d_proof_status": sub.get("all_d_proof_status"),
            "scripts": sub.get("scripts"),
            "outputs": sub.get("outputs"),
            "candidate_dir": sub.get("candidate_dir"),
        })
    rec["complete"] = bool(rec["has_submission"] and rec["has_script"]
                           and rec["has_output"] and rec["has_readme"])
    # candidates anywhere inside the contrib dir
    cands = []
    if cdir.is_dir():
        for mf in sorted(cdir.rglob("manifest.json")):
            if "candidates" not in mf.parts:
                continue  # only packaged candidate dirs, not copied inputs
            man = load_json(mf)
            if not isinstance(man, dict):
                continue
            c = mf.parent
            g = load_json(c / "gate_result.json")
            out = load_json(c / "output.json")
            entry = {
                "dir": str(c.relative_to(CAMPAIGN)),
                "candidate_id": man.get("candidate_id"),
                "metric_name": man.get("metric_name"),
                "values": (out or {}).get("values") if isinstance(out, dict) else None,
            }
            if g:
                entry["gate_version"] = g.get("gate_version")
                entry["gate_passed"] = bool(g.get("passed"))
                entry["failed_checks"] = g.get("failed_checks", [])
            else:
                entry["gate_passed"] = None
                entry["note"] = "manifest without gate_result.json"
            cands.append(entry)
    rec["candidates"] = cands
    return rec


def main() -> int:
    ws_reports = {}
    for ws, agents in ASSIGNMENTS.items():
        rows = [scan_agent(ws, a) for a in agents]
        cands = [c for r in rows for c in r["candidates"]]
        summary = {
            "workstream": ws,
            "title": WORKSTREAM_TITLES[ws],
            "expected_agents": agents,
            "expected_count": len(agents),
            "complete_count": sum(1 for r in rows if r["complete"]),
            "incomplete_agents": [r["agent"] for r in rows if not r["complete"]],
            "contributors": rows,
            "candidate_count": len(cands),
            "candidates": cands,
            "gate_passed_ids": [c["candidate_id"] for c in cands if c.get("gate_passed")],
            "gate_failed_ids": [c["candidate_id"] for c in cands
                                if c.get("gate_passed") is False],
            "statuses": {},
        }
        for r in rows:
            st = r.get("status") or "missing"
            summary["statuses"][st] = summary["statuses"].get(st, 0) + 1
        ws_reports[ws] = summary

    t4 = ws_reports["t4_globald"]
    report = {
        "pod": "pod3_globald",
        "round": 2,
        "tree": "c5f2cc0dd3e255de",
        "tasks": ["r2-po1", "r2-po2", "r2-t4", "reallocate", "task-19"],
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "official_agents": sorted(sum(ASSIGNMENTS.values(), [])),
        "agent_count": sum(len(v) for v in ASSIGNMENTS.values()),
        "workstreams": ws_reports,
        "superseded_workstreams": SUPERSEDED,
        "gate_v6_note": "Passing Species-1 gate v7 (the live frozen verifier) is provisional, never a proof; all-d proof is mandatory for survivor status.",
        "lead_summary": {
            "official_agents": 23,
            "split": {"refutation_audit": 8, "t4_globald_support": 8, "t4_globald_core": 7},
            "refutation_audit": "Gate v7 co-homomorphism refutation of P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47 independently verified by 8 agents: P2-W04 fails P3<=Kbar2 (+0.436977), C4<=Kbar2 (+0.068510), P6<=Kbar3 (+0.373721), P6<=C7 (+0.095119); P2-W22 fails P6<=Kbar3 (+0.295082). All four co-homomorphisms verified by exhaustive map search; selftest 17/17; no rescue found; Species-1 unaffected.",
            "t4_all_d_verdict": "NO all-d Theta(C7) upper bound was proved. 0 proof-verified survivors. 3 Species-1 gate-v7-passing finite-level candidates were produced, all explicitly labelled numerical/gate-only finite-level diagnostics on the corrected benchmark (d6 M=1118).",
            "t4_proved_all_d_results": [
                "p3-w08: exact all-d identity sum_{e in {0,+-1}^d} r(e)=M implies clique-Fourier balance margin mu_d=(3/7)^d - 1/M < (3/7)^d for every finite M>0 (written proof); this all-d route can never beat local conditioning.",
                "p3-w17: Q_d(rho) = {x>=0 on Z_7^d: sum x=rho^d, xhat=0 on B_0 minus {0}, 2^d-clique sums <=1} is nonempty iff rho<=7/2 for every d (uniform vector); any inequality valid on nonnegativity+Fourier zeros+clique sums cannot certify rho_*<vartheta; exact gap 7/2-theta=0.1823327926.",
                "p3-w06: exact all-d Shearer/Bregman identity log M = sum_i H(U_i) - d log2 - TC(U) with X uniform on I, V uniform on {0,1}^d, U=X-V mod 7, TC>=0; universal positive TC bound is REFUTED by product code {0,2,4}^d (M=3^d, TC=0 for all d); capacity-regime TC lower bound open.",
                "p3-w15: S3 = sum_{a+b+c=0} xhat(a)xhat(b)xhat(c) = 7^{2d} M exactly for every 0/1 indicator; eff=S3/S3_abs in [1/sqrt(M),1]; F7-linear subgroup codes have eff=1 exactly (rate 7^{3/5}=3.214096), refuting universal phase-decay bounds for rate <= 3.214096.",
            ],
            "t4_killed_routes": "reverse hypercontractivity/global Lp (Buckets 9,17,21), Shannon/Shearer entropy (Bucket 7), additive energy + clique coupling (Buckets 12,25-27; p3-w22 LP rate climbs to 3.5), Croot-Lev-Pach/slice rank (8,11,14,24), fixed-level Lasserre-2/Terwilliger (Bucket 27), Renyi-2 (3,7,9,12), universal inverse theorem/Bohr rank/heavy-peak/slab (refuted by R1/R2/R3/E2 and Stage-36 Thm 36-T3.1). The only open-adjacent target is R09: a d-uniform global 3-point/degree-4 (or non-SDP analytic) optimal-face Booleanity inequality on all 7^d coordinates.",
            "corrected_d6_benchmark": "d=6 canonical record is M=1118 (two distinct codes A_chiral=stage25 and B_cycle2, intersection 718, union 1518, rate 3.2216149645731527); corrected Fourier bias max_{chi!=0}|xhat|/M = 0.684613,0.674063,0.643811,0.692482 at d=4,5,6,7; d6 b1 mass 37.207%, heavy b1 count 64, rank 6/6, l4np 3.172360, spec entropy deficit 0.248339.",
        },
        "sources": {
            "round2_brief": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/ROUND2_BRIEF.md",
            "sync01": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/SYNC_01.md",
        },
    }
    (HERE / "ROUND2_REPORT.json").write_text(json.dumps(report, indent=2, default=str) + "\n", encoding="utf-8")

    def md_for(ws: str, rep: dict) -> str:
        L = []
        w = rep["workstreams"][ws]
        L.append(f"# Round 2 report — {w['title']}\n")
        L.append(f"**Pod:** pod3_globald · **tree:** c5f2cc0dd3e255de · **tasks:** r2-po1, r2-po2, r2-t4, reallocate, task-19  ")
        L.append(f"**Generated (UTC):** {rep['generated_at_utc']}  ")
        L.append(f"**Agents:** {len(w['expected_agents'])} ({', '.join(w['expected_agents'])}); complete: {w['complete_count']}/{w['expected_count']}  ")
        L.append("> Species-1 gate v6 passes are provisional finite-level numerical screen results; all-d proof is mandatory for survivor status. No Θ(C7) bound may be quoted unless an all-d proof is written and independently verified.\n")
        L.append("## Contributors\n")
        L.append("| agent | status | complete | candidate(s) | claim (truncated) |")
        L.append("|---|---|---|---|---|")
        for r in w["contributors"]:
            cids = ", ".join(c.get("candidate_id") or "?" for c in r["candidates"]) or "—"
            claim = (r.get("claim") or "").replace("\n", " ")[:220]
            L.append(f"| {r['agent']} | {r.get('status', 'MISSING')} | {'Y' if r['complete'] else 'N'} | {cids} | {claim} |")
        L.append("\n## Candidates (gate v6 evidence)\n")
        if not w["candidates"]:
            L.append("- none produced in this workstream by Pod-3 contributors\n")
        for c in w["candidates"]:
            L.append(f"- **`{c.get('candidate_id')}`** — gate_version `{c.get('gate_version')}`, gate_passed `{c.get('gate_passed')}`, values {c.get('values')}, failed {c.get('failed_checks')}, dir `{c['dir']}`")
        L.append("\n## Status tally\n")
        L.append(json.dumps(w["statuses"], indent=2))
        L.append("\n## Paths\n")
        L.append(f"- Contributions: `runs/round2/{ws}/contrib/<agent>/`")
        L.append(f"- Aggregate JSON: `runs/round2/pod3_globald/ROUND2_REPORT.json`")
        L.append("- Round-1 artifacts remain frozen.")
        return "\n".join(L) + "\n"

    (R2 / "t4_globald" / "ROUND2_REPORT.json").write_text(
        json.dumps(t4, indent=2, default=str) + "\n", encoding="utf-8")
    (R2 / "t4_globald" / "ROUND2_REPORT.md").write_text(md_for("t4_globald", report), encoding="utf-8")
    ra = ws_reports["refutation_audit"]
    (R2 / "refutation_audit" / "ROUND2_REPORT.json").write_text(
        json.dumps(ra, indent=2, default=str) + "\n", encoding="utf-8")
    (R2 / "refutation_audit" / "ROUND2_REPORT.md").write_text(md_for("refutation_audit", report), encoding="utf-8")

    L = []
    L.append("# Pod 3 — Round 2 aggregate report (ORD-8 reallocation)\n")
    L.append(f"**Pod:** pod3_globald · **tree:** c5f2cc0dd3e255de · **tasks:** r2-po1, r2-po2, r2-t4, reallocate, task-19  ")
    L.append(f"**Generated (UTC):** {report['generated_at_utc']}  ")
    L.append(f"**Official agents:** 23 = p3-w01..p3-w23 (split 8 PO-1 / 8 PO-2 / 7 T-4)\n")
    L.append("> Passing Species-1 gate v6 is provisional, never a proof; all-d proof is mandatory for survivor status.\n")
    for ws, w in ws_reports.items():
        L.append(f"## {w['title']}\n")
        L.append(f"- Directory: `runs/round2/{ws}/contrib/<agent>/` — complete {w['complete_count']}/{w['expected_count']}; incomplete: {w['incomplete_agents']}")
        L.append(f"- Candidates: {w['candidate_count']} (gate-passed: {w['gate_passed_ids']}; gate-failed: {w['gate_failed_ids']})")
        L.append(f"- Status tally: {w['statuses']}\n")
        L.append("| agent | status | complete | candidate(s) |")
        L.append("|---|---|---|---|")
        for r in w["contributors"]:
            cids = ", ".join(c.get("candidate_id") or "?" for c in r["candidates"]) or "—"
            L.append(f"| {r['agent']} | {r.get('status', 'MISSING')} | {'Y' if r['complete'] else 'N'} | {cids} |")
        L.append("")
    L.append("## Exact paths\n")
    L.append("- PO-1: `runs/round2/po1_closedwalk_fcc/contrib/<agent>/`")
    L.append("- PO-2: `runs/round2/po2_msquad/contrib/<agent>/`")
    L.append("- T-4: `runs/round2/t4_globald/contrib/<agent>/`; `runs/round2/t4_globald/ROUND2_REPORT.{json,md}`")
    L.append("- Pod-3 aggregate: `runs/round2/pod3_globald/ROUND2_REPORT.{json,md}`")
    L.append("- Round-1 artifacts are frozen and unchanged.")
    (HERE / "ROUND2_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")

    print(json.dumps({
        ws: {"complete": w["complete_count"], "expected": w["expected_count"],
             "incomplete": w["incomplete_agents"],
             "candidates": w["candidate_count"],
             "gate_passed": w["gate_passed_ids"]}
        for ws, w in ws_reports.items()}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
