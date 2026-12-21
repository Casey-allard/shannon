#!/usr/bin/env python3
"""Assemble SUBTEAM_REPORT.json and SUBTEAM_REPORT.md for Pod 1a (additive combinatorics).

Reads the four member submission.json files and every candidates/*/gate_result.json
under the subteam directory. Deterministic given the current artifact tree.
Run from anywhere: python3 -B -W error build_subteam_report.py
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AGENTS = ROOT / "agents"
MEMBERS = ["p1a-addcomb", "p1a-w1", "p1a-w2", "p1a-w3"]
ROLES = {
    "p1a-addcomb": "subteam lead: flat-vs-contracting primary-text boundary, Vrana theta/Euclidean obstruction, gate kill",
    "p1a-w1": "primary-text audit of the claimed Nov 2026 VP!=VNP flat-vs-contracting spectral-point dichotomy",
    "p1a-w2": "Vrana asymptotic spectrum Delta(G,<=): flat/contracting analogue, additive-comb spectral-point attempts",
    "p1a-w3": "Behrend-type / additive-comb global-in-d constructions and Species-1 diagnostic candidate",
}


def load(path: Path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def rel(p: Path) -> str:
    return str(p.resolve().relative_to(ROOT.resolve()))


def main():
    members = []
    for name in MEMBERS:
        d = AGENTS / name
        sub_path = d / "submission.json"
        item = {
            "name": name,
            "role": ROLES[name],
            "dir": "agents/" + name,
            "submission_path": ("agents/" + name + "/submission.json") if sub_path.is_file() else None,
            "submission_exists": sub_path.is_file(),
        }
        if sub_path.is_file():
            s = load(sub_path)
            for k in (
                "agent",
                "pod",
                "subteam",
                "claim",
                "status",
                "is_candidate",
                "gate_passed",
                "scripts",
                "outputs",
                "falsifier",
                "closed_bucket_check",
            ):
                if k in s:
                    item[k] = s[k]
            item["file_count_claimed"] = len(s.get("files", []))
        members.append(item)

    # candidate directories anywhere under agents/*/candidates/* or agents/*/calibration/*
    candidate_rows = []
    for base in sorted(AGENTS.glob("*/candidates/*")):
        mdir = base / "manifest.json"
        gpath = base / "gate_result.json"
        if not mdir.is_file():
            continue
        man = load(mdir)
        grow = load(gpath) if gpath.is_file() else {}
        candidate_rows.append(
            {
                "submitted_by": base.relative_to(AGENTS).parts[0],
                "path": rel(base),
                "candidate_id": man.get("candidate_id"),
                "species": man.get("species"),
                "manifest_claim": man.get("claim"),
                "gate_result_exists": gpath.is_file(),
                "gate_version": grow.get("gate_version"),
                "gate_passed": grow.get("passed"),
                "failed_checks": grow.get("failed_checks", []),
                "gate_runtime_seconds": (grow.get("run") or {}).get("runtime_seconds"),
                "raw_values": (grow.get("raw_output") or {}).get("values"),
            }
        )
    calibration_rows = []
    for base in sorted(AGENTS.glob("*/calibration/*")):
        mdir = base / "manifest.json"
        gpath = base / "gate_result.json"
        if not mdir.is_file():
            continue
        man = load(mdir)
        grow = load(gpath) if gpath.is_file() else {}
        calibration_rows.append(
            {
                "submitted_by": base.relative_to(AGENTS).parts[0],
                "path": rel(base),
                "candidate_id": man.get("candidate_id"),
                "species": man.get("species"),
                "manifest_claim": man.get("claim"),
                "gate_result_exists": gpath.is_file(),
                "gate_version": grow.get("gate_version"),
                "gate_passed": grow.get("passed"),
                "failed_checks": grow.get("failed_checks", []),
                "raw_values": (grow.get("raw_output") or {}).get("values"),
            }
        )

    # Survivors are gate-passing entries that are NOT refuted as an object and are honestly
    # labelled.  We inspect the known outcome explicitly.
    survivors = []
    kills = [
        {
            "idea": "The flat/Euclidean Vrana spectral point (Lovasz theta) as a Species-2 candidate",
            "owner": "p1a-addcomb",
            "path": "agents/p1a-addcomb/candidates/flat_theta_kill",
            "verdict": "killed at Gate 3 by exact equality: theta(C7)=vartheta(C7), theta(Cbar7)=7/vartheta(C7); shared gate v5 passed=false, failed_checks=[gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta], margins 0.0",
            "status": "exact algebraic boundary in Q(rho); gate v5 kill record",
        },
        {
            "idea": "Transplant the tensor-spectrum flat-vs-contracting dichotomy literally to Vrana's Delta(G,<=) to obtain a point below vartheta(C7)",
            "owner": "p1a-addcomb",
            "path": "agents/p1a-addcomb/README.md",
            "verdict": "killed as category error: no parties/wires/pseudometric/Mat_mu(F_2) rank-stratified family in Vrana's graph axioms; only Euclidean graph point is theta, >=vartheta pointwise, on the Gate-3 boundary",
            "status": "written proof / exact boundary; closest closed buckets 3,10",
        },
        {
            "idea": "P1A-W2-AP-RADIAL-01: radial theta-corner deformation driven by the density of independent 3-APs (lambda=2(R-1/4))",
            "owner": "p1a-w2",
            "path": "agents/p1a-w2/candidates/ap_density_radial",
            "verdict": "passes the numeric Species-2 gate but REFUTED as a Vrana spectral point: exact S2 multiplicativity fails at C7^2 (10.15482774 != 10.62845948), C5^2 (5 != 5.64685251), C7 x Cbar7 (7 != 7.07296358); explicit C2 upper-inclusion witness inner product >1 on C7^2; not submitted as a survivor",
            "status": "gate-sensitivity + kill record (kills in w2 output.json)",
        },
        {
            "idea": "P1A-W2-AP-BOHR-02: relax the antiblocking corner to independent sets that are arithmetic progressions (AP-Bohr relaxation)",
            "owner": "p1a-w2",
            "path": "agents/p1a-w2/candidates/ap_bohr_stab",
            "verdict": "reduces to STAB(G)^o = alpha on C5,C7,Cbar7; fails Gate 1 submultiplicativity (5>4, 10>9, 7>6), Gate 2 (2<sqrt5), Gate 3 Cbar7 (2<2.109916), product (6<7); C2 lower witness mass 5/4>1 on an independent 5-set of C5^2",
            "status": "killed",
        },
        {
            "idea": "Gate calibration: phi(G)=sum over connected components of chi_f(component) (fractional chromatic number)",
            "owner": "p1a-w2",
            "path": "agents/p1a-w2/calibration/chi_f_componentwise",
            "verdict": "not a spectral point: phi(C7)=7/3 < alpha(C7)=3 and strict submultiplicativity; passed old v1 numeric checks but v3+ gate0 alpha anchor rejects it; retained as gate-sensitivity calibration record",
            "status": "killed / calibration",
        },
        {
            "idea": "Behrend sphere sets / Rankin higher-moment layers as independent sets in C7^boxtimes d, or as a Θ(C7) upper-bound engine",
            "owner": "p1a-w3",
            "path": "agents/p1a-w3/",
            "verdict": "killed by exact witnesses: first forbidden differences already at d=2 (e.g. S_1={(0,1),(1,0)} diff (1,-1) in {-1,0,1}^2; radius^2=5 has (1,2),(2,1)); every sphere shell has forbidden conflicts for d>=2; MILP max independent subset inside any single shell d=2..5 = 3,9,31,90 (vs record alpha 10,33,108,367); density obstruction: largest shell >= 7^d/(36d+1) exceeds vartheta(C7)^d for d>=8 so it cannot be independent. Box/Product-D/Rankin repairs are tiny (d7 <=252/105/210 vs record 3686)",
            "status": "exact computer-assisted kill; closest buckets 11,12,18,19,21",
        },
    ]

    for row in candidate_rows:
        if row["gate_passed"] is True and "three_ap_surplus" in (row["path"] or ""):
            survivors.append(
                {
                    "path": row["path"],
                    "candidate_id": row["candidate_id"],
                    "submitted_by": row["submitted_by"],
                    "gate_version": row["gate_version"],
                    "gate_passed": True,
                    "species": row["species"],
                    "values": row["raw_values"],
                    "label": "PROVISIONAL Species-1 DIAGNOSTIC candidate only. It measures the exact full-group 3-AP structure surplus rho_3AP of staged record independent sets d=4..7. Passing the numeric 60s gate is necessary, not sufficient; it is NOT an upper bound on alpha(C7^boxtimes d) and NOT a proof of Theta(C7)<vartheta(C7). Pod 6 must audit the definition/derivation.",
                }
            )
        # Note: ap_density_radial passes the numeric Species-2 gate but is
        # mathematically refuted as a Vrana spectral point (exact S2 failure);
        # it is already listed among kills and is NOT a survivor.

    report = {
        "subteam": "additive_combinatorics",
        "pod": "pod1_transplant",
        "lead": "p1a-addcomb",
        "tree": "c5f2cc0dd3e255de",
        "tasks": ["pod1-addcomb", "pod1-transplant"],
        "shared_task": "task-7",
        "headcount": 4,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "gate_versions_seen": sorted({r["gate_version"] for r in candidate_rows + calibration_rows if r.get("gate_version")}),
        "members": members,
        "candidate_gate_verdicts": candidate_rows,
        "calibration_gate_verdicts": calibration_rows,
        "counts": {
            "members": 4,
            "gate_passing_species1_diagnostic_candidates": len(survivors),
            "gate_passing_species2_refuted_records": 1,
            "true_vrana_spectral_point_survivors": 0,
        },
        "clarification": "p1a-w2 submission.json has is_candidate=true and gate_passed=true because its gate-sensitivity record P1A-W2-AP-RADIAL-01 numerically passes 35/35 shared-gate v5 checks; that object is exactly REFUTED as a Vrana spectral point (S2 multiplicativity fails at C7^2, C5^2 and C7 x Cbar7; C2 upper-inclusion witness >1). It is NOT a survivor and must not enter the pool as a spectral point. The only gate-passing survivor is the w3 Species-1 diagnostic rho_3AP margin, which is explicitly NOT an upper bound on alpha and NOT a proof.",
        "survivors": survivors,
        "killed_ideas": kills,
        "claimed_nov_2026_vp_vnp_verifiability": {
            "verdict": "Primary text IS verifiable at the document level from retrieved artifacts; the claimed flat-vs-contracting dichotomy is genuine primary text, but it is a theorem about Strassen tensor spectral points, not about Vrana's graph asymptotic spectrum; no new Theta(C7) bound or Vrana point follows. The contracting hypothesis remains open; the Lean build was not independently re-run by this subteam (supplied logs only); see agents/p1a-w1/output.json and README.md for the full evidence ledger.",
            "primary_artifacts": [
                "Anthropic, VP!=VNP over every field, Hexagon 2611.00954v1, 70pp PDF (Def A.1 p.19 spectral point; Def A.4 p.20 price; Def 2.1 pp.4-5 / Def D.1 p.30 hypotheses; Thm 2.2 p.6 / Thm D.2 p.30 dichotomy; pp.6,31,60 unknown which holds; p.11 AI-written, no human check)",
                "OpenAI, Euclidean geometry in the asymptotic spectrum of tensors, Nov 24 2026, 86pp PDF at openai/math commit 3344da59991ed94f9ba711217b29c1d760badfa6 (spectral flat p.3; Thm 1.2 p.3 'Over every field there is a spectral flat of every positive finite dimension'; proof ends p.84)",
                "Szeider, Zenodo 24630109, 4pp note 2026-11-28 (OpenAI Thm 1.2 implies Anthropic's flat hypothesis over every field; contracting remains open; Lean port + supplied logs; no second kernel)",
                "GitHub API: anthropics/formal-math vp-vnp commit 11b6c7e... and openai/math lean commit 3344da5... exist; raw FlatPrices.lean, PrimeFlats.lean, PaperBounds.lean fetched",
            ],
            "secondary_or_unverifiable": [
                "36kr/jiqizhixin articles: secondary, some anti-bot/interstitial pages; zero flat/contracting detail in the retrieved 36kr piece",
                "alphaxiv /abs/2611.00954 resolves to an unrelated paper; alphaxiv placeholder URL returns an HTML shell, not a PDF",
                "v1->v5 gate evolution happened during the round; all final gate_result.json files were rerun against the final v5 gate",
            ],
            "lean_status": "supplied supplement logs report build_exit=0, 0 sorry, 0 errors, 324 built, 10 final theorems on [propext, Classical.choice, Quot.sound]; MANIFEST 459/459; not independently recompiled or second-kernel checked by this subteam",
            "vrana_implication": "None verified: neither paper mentions C7/odd cycles/independence number/strong product/zero-error/graph spectrum. OpenAI has 0 Shannon hits and 4 Vrana hits (bibliography Christandl-Vrana-Zuiddam only); Anthropic has 1 Shannon (bibliography title [Zui19]) and 4 Vrana (bibliography only). Related context: Vrana & Zuiddam arXiv:2611.34664 (25 Nov 2026) path-connectedness of the tensor asymptotic spectrum, extending interpolation to graphs/Shannon capacity; a connectedness statement, not flat-vs-contracting.",
        },
        "artifact_paths": {
            "subteam_root": "agents/../",
            "members": {m: ("agents/" + m) for m in MEMBERS},
            "report_json": "SUBTEAM_REPORT.json",
            "report_md": "SUBTEAM_REPORT.md",
            "builder": "build_subteam_report.py",
        },
        "headcount_note": "Subteam contains exactly 4 agents: lead p1a-addcomb + exactly 3 workers p1a-w1, p1a-w2, p1a-w3; no worker spawned further agents.",
        "foreign_directories_present_not_part_of_this_team": {
            "paths": ["p1_ac_lead", "p1_ac_w1", "p1_ac_w2", "p1_ac_w3"],
            "note": "These four directories appeared in this subteam root during the round (submission.json timestamps 17:59-18:15) and were NOT produced by any member of the p1a-addcomb four-agent team; they are not under agents/ and are not counted in headcount=4 or in candidate verdicts here. They were left untouched. Root should reconcile them (possible parallel/duplicate additive-combinatorics team).",
        },
    }

    with open(ROOT / "SUBTEAM_REPORT.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, sort_keys=False)
        fh.write("\n")

    lines = []
    lines.append("# SUBTEAM_REPORT — Pod 1a additive combinatorics / Behrend-type sets")
    lines.append("")
    lines.append(f"- **tree:** {report['tree']}; **tasks:** {', '.join(report['tasks'])}; **shared task:** {report['shared_task']}")
    lines.append(f"- **headcount:** {report['headcount']} (lead + exactly 3 workers, no further agents)")
    lines.append(f"- **generated_at_utc:** {report['generated_at_utc']}")
    lines.append(f"- **gate versions seen in final candidate dirs:** {', '.join(report['gate_versions_seen']) or 'none'}")
    lines.append("")
    lines.append("## Members and statuses")
    lines.append("")
    lines.append("| member | role | status | is_candidate | gate_passed | dir |")
    lines.append("|---|---|---|---|---|---|")
    for m in members:
        lines.append(
            f"| {m['name']} | {m['role']} | {m.get('status','MISSING submission.json')} | {m.get('is_candidate','-')} | {m.get('gate_passed','-')} | `{m['dir']}` |"
        )
    lines.append("")
    lines.append("## Survivors (gate-passing, provisional only)")
    lines.append("")
    if not survivors:
        lines.append("None.")
    for s in survivors:
        lines.append(f"- `{s['path']}` — candidate_id `{s['candidate_id']}`; gate {s['gate_version']} passed={s['gate_passed']}; values {json.dumps(s['values'])}")
        lines.append(f"  - {s['label']}")
    lines.append("")
    lines.append("**Clarification:** " + report["clarification"])
    lines.append("")
    lines.append("## Candidate gate verdicts")
    lines.append("")
    lines.append("| path | candidate_id | species | gate_version | passed | failed_checks |")
    lines.append("|---|---|---|---|---|---|")
    for r in candidate_rows:
        lines.append(
            f"| `{r['path']}` | {r['candidate_id']} | {r['species']} | {r['gate_version']} | {r['gate_passed']} | {', '.join(r['failed_checks']) or '-'} |"
        )
    for r in calibration_rows:
        lines.append(
            f"| `{r['path']}` (calibration) | {r['candidate_id']} | {r['species']} | {r['gate_version']} | {r['gate_passed']} | {', '.join(r['failed_checks']) or '-'} |"
        )
    lines.append("")
    lines.append("## Killed ideas / exact obstructions")
    lines.append("")
    for k in kills:
        lines.append(f"- **{k['idea']}** ({k['owner']}; `{k['path']}`)")
        lines.append(f"  - verdict: {k['verdict']}")
        lines.append(f"  - status: {k['status']}")
    lines.append("")
    lines.append("## Claimed Nov 2026 VP != VNP flat-vs-contracting: verifiability")
    lines.append("")
    lines.append(report["claimed_nov_2026_vp_vnp_verifiability"]["verdict"])
    lines.append("")
    lines.append("Primary artifacts: " + "; ".join(report["claimed_nov_2026_vp_vnp_verifiability"]["primary_artifacts"]))
    lines.append("")
    lines.append("Lean status: " + report["claimed_nov_2026_vp_vnp_verifiability"]["lean_status"])
    lines.append("")
    lines.append("Vrana implication: " + report["claimed_nov_2026_vp_vnp_verifiability"]["vrana_implication"])
    lines.append("")
    lines.append("## Exact artifact paths")
    lines.append("")
    for name in MEMBERS:
        lines.append(f"- `agents/{name}/` — README.md, submission.json, runnable script(s), captured output(s)")
    for r in candidate_rows:
        lines.append(f"- `{r['path']}/` — manifest.json, evaluate.py, output.json, gate_result.json")
    for r in calibration_rows:
        lines.append(f"- `{r['path']}/` — manifest.json, evaluate.py, output.json, gate_result.json")
    lines.append("- `SUBTEAM_REPORT.json`, `SUBTEAM_REPORT.md`, `build_subteam_report.py` (this report builder)")
    lines.append("")
    with open(ROOT / "SUBTEAM_REPORT.md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))

    print(json.dumps({"wrote": ["SUBTEAM_REPORT.json", "SUBTEAM_REPORT.md"], "members": [m["name"] for m in members], "candidates": len(candidate_rows), "calibrations": len(calibration_rows), "survivors": len(survivors)}, indent=2))


if __name__ == "__main__":
    main()
