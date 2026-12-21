#!/usr/bin/env python3
"""Assemble Round-2 ROUND2_REPORT.json / ROUND2_REPORT.md for the
additive_combinatorics subteam (ORD-1 reallocation)."""
from __future__ import annotations
import json, hashlib
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent          # runs/round2/pod1a_additive_combinatorics
R2 = ROOT.parent                                  # runs/round2
MEMBERS = {
    "p1a-addcomb": {
        "reallocation": "ORD-1: -> PO-1 (lead, with p1a-w3)",
        "workstream_dir": "po1_closedwalk_fcc/contrib/p1a-addcomb",
        "audit_dir": "refutation_audit/p1a-addcomb",
        "contribution": "Exact tensor-closure counterexample on C7 x C7: b=(2W-2 on 0..4, 5-4W on 5,6), W=19^3*51^-2.23; weight 4W^2-8W+5 = 1+4(W-1)^2 = 1.018240169987... > 1 on an independent 10-set J of C7 boxtimes C7. Also independently re-verified the v7 monotonicity refutations of PO-1 and PO-2 (explicit co-homomorphism maps, fresh gate v7 runs).",
    },
    "p1a-w3": {
        "reallocation": "ORD-1: -> PO-1 (with p1a-addcomb)",
        "workstream_dir": "po1_closedwalk_fcc/contrib/p1a-w3",
        "audit_dir": "refutation_audit/p1a-w3",
        "contribution": "Independent exact rational tensor-closure counterexample on C7 x C7: b=(27/200 x5, 73/100 x2), c=shift by 2, independent 10-set J, sum b_u c_v = 40729/40000 = 1.018225 > 1. Also exact co-homomorphism contravariance counterexample Cbar7<=C5 with pullback mass 979/500 = 1.958 > 1 on independent pair {5,6}. Stand-down note filed; search stopped per lead.",
    },
    "p1a-w1": {
        "reallocation": "ORD-1: -> PO-2 (with p1a-w2)",
        "workstream_dir": "po2_msquad/contrib/p1a-w1",
        "audit_dir": "refutation_audit/p1a-w1",
        "contribution": "Independently verified PO-2 refutation: explicit co-homomorphism P6<=Kbar_3 map (0,0,1,1,2,2), exact phi(P6)=201/61>3=phi(Kbar_3), gate v7 passes=false with sole failure gate0.monotonicity.P6_le_Kbar_3. Partial exact PO-2 artifact: submultiplicativity ALSO fails on G=C5[Kbar_2]: q(G)=1/4 (phi=4), G boxtimes G has independent set of size 20 -> q(G^2)<=1/20<1/16=q(G)^2. Search stopped per lead; partial artifacts kept in contrib dir with README_PARTIAL.md.",
    },
    "p1a-w2": {
        "reallocation": "ORD-1: -> PO-2 (with p1a-w1)",
        "workstream_dir": "po2_msquad/contrib/p1a-w2",
        "audit_dir": "refutation_audit/p1a-w2",
        "contribution": "Independently verified PO-2 refutation: explicit P6<=Kbar_3 co-homomorphism, exact rational KKT support enumeration (63 supports) q(P6)=61/201, phi(P6)=201/61>3=phi(Kbar_3), exact x=(49,21,21,49,0,61)/201 with x^T M x=61/201; gate v7 fails exactly gate0.monotonicity.P6_le_Kbar_3. Stand-down note filed (STANDDOWN.md) with partial structural lemmas; all PO-2 search stopped.",
    },
}
ORDER = ["p1a-addcomb", "p1a-w1", "p1a-w2", "p1a-w3"]


def load(p):
    with open(p, "rb") as fh:
        raw = fh.read()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def main():
    members = []
    for name in ORDER:
        info = MEMBERS[name]
        wdir = R2 / info["workstream_dir"]
        adir = R2 / info["audit_dir"]
        ent = {"name": name, "reallocation": info["reallocation"], "contribution": info["contribution"]}
        ent["workstream_dir"] = "runs/round2/" + info["workstream_dir"]
        ent["audit_dir"] = "runs/round2/" + info["audit_dir"]
        ent["workstream_files"] = sorted([p.name for p in wdir.iterdir() if p.is_file()]) if wdir.is_dir() else []
        ent["audit_files"] = sorted([p.name for p in adir.iterdir() if p.is_file()]) if adir.is_dir() else []
        for label, path in (("workstream_submission", wdir / "submission.json"), ("audit_submission", adir / "submission.json")):
            if path.is_file():
                s, h = load(path)
                ent[label] = {
                    "path": "runs/round2/" + str(path.relative_to(R2)),
                    "sha256": h,
                    "agent": s.get("agent"),
                    "status": s.get("status"),
                    "is_candidate": s.get("is_candidate", False),
                    "gate_passed": s.get("gate_passed", False),
                    "claim": s.get("claim"),
                }
        members.append(ent)

    out = {
        "subteam": "additive_combinatorics",
        "pod": "pod1_transplant",
        "round": 2,
        "tree": "c5f2cc0dd3e255de",
        "tasks": ["r2-po1", "r2-po2", "reallocate"],
        "reallocation_order": "ORD-1",
        "reallocation": {
            "p1a-addcomb": "PO-1 (runs/round2/po1_closedwalk_fcc)",
            "p1a-w3": "PO-1 (runs/round2/po1_closedwalk_fcc)",
            "p1a-w1": "PO-2 (runs/round2/po2_msquad)",
            "p1a-w2": "PO-2 (runs/round2/po2_msquad)",
        },
        "headcount": 4,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "outcome": {
            "PO-1": "REFUTED. Official: shared gate v7 monotonicity failures P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 for P2-W04-CLOSEDWALK-FCC. Additional independent refutations: explicit exact tensor-closure counterexamples on C7 x C7 (p1a-addcomb mass 1.018240169987>1; p1a-w3 rational mass 40729/40000=1.018225>1) and a co-homomorphism contravariance counterexample Cbar7<=C5 (p1a-w3 pullback mass 979/500).",
            "PO-2": "REFUTED. Official: shared gate v7 failure P6<=Kbar_3 for P2-W22-MS-QUAD-47 (phi(P6)=201/61 > 3=phi(Kbar_3)). Additional independent refutation: strong-product submultiplicativity also fails exactly on G=C5[Kbar_2] (q(G)=1/4, G boxtimes G contains independent set size 20, so q(G^2)<=1/20<1/16=q(G)^2); recorded as partial PO-2 artifact by p1a-w1.",
            "survivors": "none; no candidate was proposed or gate-passed by this subteam in Round 2",
            "round1_impact": "Round-1 artifacts untouched; no commits; no new Theta(C7) bound. Gate version used in refutation audits: 2026-12-20-v7.",
        },
        "members": members,
        "exact_paths": {
            "subteam_root": "runs/round2/pod1a_additive_combinatorics",
            "report_json": "runs/round2/pod1a_additive_combinatorics/ROUND2_REPORT.json",
            "report_md": "runs/round2/pod1a_additive_combinatorics/ROUND2_REPORT.md",
            "PO-1": "runs/round2/po1_closedwalk_fcc/contrib/{p1a-addcomb,p1a-w3}",
            "PO-2": "runs/round2/po2_msquad/contrib/{p1a-w1,p1a-w2}",
            "refutation_audit": "runs/round2/refutation_audit/{p1a-addcomb,p1a-w1,p1a-w2,p1a-w3}",
        },
    }
    with open(ROOT / "ROUND2_REPORT.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
        fh.write("\n")

    lines = []
    lines.append("# ROUND2_REPORT — additive_combinatorics subteam (ORD-1)")
    lines.append("")
    lines.append(f"- tree: {out['tree']}; tasks: {', '.join(out['tasks'])}; order: {out['reallocation_order']}")
    lines.append(f"- headcount: {out['headcount']}; generated_at_utc: {out['generated_at_utc']}")
    lines.append("- survivors: **none** (no candidates proposed; PO-1 and PO-2 both refuted)")
    lines.append("")
    lines.append("## Outcome")
    lines.append("")
    for k, v in out["outcome"].items():
        lines.append(f"- **{k}:** {v}")
    lines.append("")
    lines.append("## Members and exact paths")
    lines.append("")
    for m in members:
        lines.append(f"### {m['name']} — {m['reallocation']}")
        lines.append("")
        lines.append(m["contribution"])
        lines.append("")
        lines.append(f"- workstream dir: `{m['workstream_dir']}`")
        lines.append(f"- files: {', '.join(m['workstream_files']) if m['workstream_files'] else '(none)'}")
        lines.append(f"- refutation audit dir: `{m['audit_dir']}`")
        lines.append(f"- audit files: {', '.join(m['audit_files']) if m['audit_files'] else '(none)'}")
        for k in ("workstream_submission", "audit_submission"):
            if k in m:
                s = m[k]
                lines.append(f"- {k}: `{s['path']}` status={s['status']} is_candidate={s['is_candidate']} gate_passed={s['gate_passed']}")
        lines.append("")
    lines.append("## Exact paths")
    lines.append("")
    for k, v in out["exact_paths"].items():
        lines.append(f"- {k}: `{v}`")
    lines.append("")
    with open(ROOT / "ROUND2_REPORT.md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))
    print(json.dumps({"wrote": ["ROUND2_REPORT.json", "ROUND2_REPORT.md"], "members": ORDER, "headcount": 4}, indent=2))


if __name__ == "__main__":
    main()
