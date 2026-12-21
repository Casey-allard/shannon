#!/usr/bin/env python3
"""Aggregate the Pod 1f spectral_limits subteam artifacts into
SUBTEAM_REPORT.json and SUBTEAM_REPORT.md.

Reads (relative to this script's directory):
  agents/<name>/submission.json
  agents/<name>/README.md
  candidates/<id>/manifest.json, gate_result.json
Writes SUBTEAM_REPORT.json, SUBTEAM_REPORT.md next to this script.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AGENTS = ["pod1-limits", "p1f-w1", "p1f-w2", "p1f-w3"]
ROLES = {
    "pod1-limits": "subteam lead",
    "p1f-w1": "worker: primary-source audit of the claimed Nov 2026 flat-vs-contracting spectral-point dichotomy",
    "p1f-w2": "worker: Vrana asymptotic spectrum Δ(G,≤) analogue on C7 vs Cbar7",
    "p1f-w3": "worker: spectral graph limits / global-in-d candidate and gate test",
}


def rel(p: Path) -> str:
    try:
        return str(p.resolve().relative_to(ROOT.parent.parent.parent.parent.parent.parent.parent))
    except Exception:
        return str(p)


def load(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def main() -> int:
    workers = []
    for name in AGENTS:
        d = ROOT / "agents" / name
        sub = load(d / "submission.json")
        files = sorted(str(p.relative_to(ROOT)) for p in d.rglob("*") if p.is_file()) if d.exists() else []
        workers.append(
            {
                "agent": name,
                "role": ROLES[name],
                "dir": str(d.relative_to(ROOT)),
                "has_submission_json": sub is not None,
                "has_readme": (d / "README.md").exists(),
                "has_script": (d / "script.py").exists() or (d / "script.py").exists(),
                "status": (sub or {}).get("status"),
                "claim": (sub or {}).get("claim"),
                "is_candidate": (sub or {}).get("is_candidate"),
                "gate_passed": (sub or {}).get("gate_passed"),
                "closed_bucket_check": (sub or {}).get("closed_bucket_check"),
                "files": files,
            }
        )

    candidates = []
    cand_dirs = sorted(p for p in (ROOT / "candidates").iterdir() if p.is_dir()) if (ROOT / "candidates").exists() else []
    for ag in (ROOT / "agents").iterdir() if (ROOT / "agents").exists() else []:
        fc = ag / "failed_candidates"
        if fc.is_dir():
            cand_dirs += sorted(p for p in fc.iterdir() if p.is_dir())
    for cd in cand_dirs:
        man = load(cd / "manifest.json")
        gate = load(cd / "gate_result.json")
        out = load(cd / "output.json")
        old = sorted(str(p.name) for p in cd.glob("*gate_result*"))
        failed = (gate or {}).get("failed_checks", [])
        passed = bool((gate or {}).get("passed"))
        species = (gate or {}).get("species") or (man or {}).get("species")
        # verdict: explicit refuted/killed language in manifest/claim overrides a pass
        claim = (man or {}).get("claim", "")
        invalid = ("KILL" in claim.upper()) or ("REFUTED" in claim.upper()) or ("INVALID" in claim.upper())
        if passed and not invalid:
            verdict = "provisional survivor (gate-passed, NOT proof)"
        elif passed and invalid:
            verdict = "killed: gate passed but candidate explicitly refuted/invalid"
        else:
            verdict = "killed: fails the current shared gate"
        candidates.append(
            {
                "candidate_id": (man or {}).get("candidate_id", cd.name),
                "dir": str(cd.relative_to(ROOT)),
                "species": species,
                "gate_version": (gate or {}).get("gate_version"),
                "gate_passed": passed,
                "failed_checks": failed,
                "output": out,
                "verdict": verdict,
                "gate_result_files": old,
            }
        )

    vp = None
    w1out = load(ROOT / "agents" / "p1f-w1" / "output.json")
    if isinstance(w1out, dict):
        vp = w1out.get("verifiability_verdict")

    n_submitted = sum(1 for w in workers if w["has_submission_json"])
    survivors = [c for c in candidates if c["verdict"].startswith("provisional")]
    report = {
        "report": "Pod 1f spectral_limits subteam report",
        "timeline": {
            "tree": "c5f2cc0dd3e255de",
            "tasks": ["pod1-limits", "pod1-transplant"],
            "shared_task": "task-12",
            "campaign": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
        },
        "headcount": 4,
        "headcount_note": "lead pod1-limits + exactly three workers p1f-w1,p1f-w2,p1f-w3; no further agents spawned",
        "subteam_root": "runs/round1/pod1_transplant/subteams/spectral_limits/",
        "workers": workers,
        "n_workers_with_submission_json": n_submitted,
        "candidates": candidates,
        "survivors": survivors,
        "survivor_count": len(survivors),
        "gate_verdict_summary": {
            "total_candidates": len(candidates),
            "pass_current_gate": sum(1 for c in candidates if c["gate_passed"]),
            "fail_current_gate": sum(1 for c in candidates if not c["gate_passed"]),
            "provisional_survivors": len(survivors),
        },
        "vp_verifiability": vp,
        "killed_ideas": [
            "Uniform contraction of the flat Lovasz point phi(G)=vartheta(G)-eps (lead): fails phi(Kbar_m)>=m validity for every eps>0.",
            "Theta/H_f interpolation phi_t(G)=theta^(1-t) H_f^t (lead, numerical grid t in [-4,4]): t>0 raises C7, t<0 lowers Cbar7; no t passes.",
            "Shifted spectral-radius point phi(G)=rho(I+A_G) (w3): exactly strong-product multiplicative and passed the historical v1 formal gate, but is invalid: phi(C7)=3<3.258840066218353<=Theta(C7), phi(C7^2)=9<10=alpha(C7^2), phi(P6)=1+2cos(pi/7)=2.80194<3=alpha(P6), phi(C9)=1+2=3<4=alpha(C9). Under gate v5 it fails known-lower-bound checks and is a killed gate-loophole artifact.",
            "Perron spectral-radius Species-1 margin M(d)=(3^d-1)/7^d=(3/7)^d-7^{-d} (w3): strictly below local-conditioning decay (3/7)^d at d=5,6,7; killed.",
            "Vrana log-convex interpolation of theta and chi_bar_f (w2): C7 value >= theta always (Gate 3a fails).",
            "Power family theta^(1-a) chi_bar_f^a (w2): C7<theta iff a<0, then C5<sqrt5, Cbar7<theta_bar, product<7; killed.",
            "Affine/geometric alpha-theta blends (w2): alpha is not a spectral point; t<1 fails Gate 2 and complement duality; t=1 is theta (strict Gate 3 fails).",
            "Complement-reflection theta mixture f_t(G)=theta(G)^(1-t) theta(Gbar)^t (w2): t>0 fails Kbar_m validity (m^(1-t)<m), t<=0 fails Gate 3a; killed.",
            "Gate-only table (w2): a 14-number table (Kbar_2..4=2,3,4; P3=2; C4=2; P6=3; C9=4.36009; Pet=4; C5=sqrt5; C7=3.29; Cbar7=2.13; C5_sq=5; C7_sq=10.82; C7x Cbar7=7) passes all v5 formal checks but is not a multiplicative functional (strictly submultiplicative on C7^2: 10.82<3.29^2=10.8241); not submitted, recorded as gate-calibration caveat.",
            "Adjacency spectrum / Hoffman-ratio spectral limit (lead): exact spectrum enumeration shows empirical normalized spectral measure -> delta_0, edge density ->0, degree ->infinity; Hoffman bound equals theta only at d=1 and exceeds theta^d for d>=2 with ratio growing ~0.21(7/theta)^d (same on C5); dense graphon collapse is prior art F24-C2, not claimed new.",
        ],
        "key_results": {
            "lead": "agents/pod1-limits/output.json: exact Z[rho] spectrum of C7^{boxtimes d}, d=1..8; trace identities; spectral-measure tail mass below (3/7)^d for d>=3; Hoffman ratio bound non-multiplicative; exact theta(C7)theta(Cbar7)=7; C5 calibration; killed theta-shift family.",
            "p1f-w1": "see agents/p1f-w1/source_dossier.md and output.json for primary-source verification, pinned commits/SHAs, 57 verbatim quotes, phrase audit, and extracted proof operations.",
            "p1f-w2": "agents/p1f-w2/output.json: exact/high-precision value table for theta and chi_bar_f on minimal poset + 3 gate graphs, poset co-homomorphisms, exact complement squeeze, four killed parametric families, no gate-passing asymmetric point (all flat points = theta).",
            "p1f-w3": "agents/p1f-w3/output.json: exact spectrum/moments/rate-flag densities/spectral zeta for d=1..7; gate-passing-but-invalid shifted spectral radius kill; failed Species-1 Perron margin kill; explicit 10-code in C7^2.",
        },
        "paths": {
            "lead_agent_dir": "agents/pod1-limits/",
            "w1_agent_dir": "agents/p1f-w1/",
            "w2_agent_dir": "agents/p1f-w2/",
            "w3_agent_dir": "agents/p1f-w3/",
            "candidates_dir": "candidates/",
            "report_json": "SUBTEAM_REPORT.json",
            "report_md": "SUBTEAM_REPORT.md",
        },
    }
    (ROOT / "SUBTEAM_REPORT.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Markdown
    L = []
    L.append("# SUBTEAM_REPORT — Pod 1f (`spectral_limits`)\n")
    L.append("**Timeline:** tree `c5f2cc0dd3e255de`, tasks `pod1-limits`, `pod1-transplant`, shared task `task-12`  ")
    L.append("**Headcount:** 4 (lead `pod1-limits` + exactly three workers `p1f-w1`, `p1f-w2`, `p1f-w3`)  ")
    L.append("**Subteam root:** `runs/round1/pod1_transplant/subteams/spectral_limits/`\n")
    L.append("## Workers and statuses\n")
    L.append("| agent | role | status | submission.json | README | script | dir |")
    L.append("|---|---|---|---|---|---|---|")
    for w in workers:
        L.append(
            f"| `{w['agent']}` | {w['role']} | {w['status']} | "
            f"{'yes' if w['has_submission_json'] else 'MISSING'} | {'yes' if w['has_readme'] else 'MISSING'} | "
            f"{'yes' if w['has_script'] else 'MISSING'} | `{w['dir']}/` |"
        )
    L.append("")
    L.append("## Candidate gate verdicts (current shared gate)\n")
    if not candidates:
        L.append("No candidates were produced by this subteam.\n")
    else:
        L.append("| candidate_id | species | gate_version | gate_passed | failed_checks | verdict | dir |")
        L.append("|---|---|---|---|---|---|---|")
        for c in candidates:
            L.append(
                f"| `{c['candidate_id']}` | {c['species']} | {c['gate_version']} | {c['gate_passed']} | "
                f"{', '.join(c['failed_checks']) if c['failed_checks'] else '(none)'} | {c['verdict']} | `{c['dir']}/` |"
            )
    L.append("")
    for c in candidates:
        if len(c.get("gate_result_files", [])) > 1:
            L.append(f"- `{c['candidate_id']}` extra gate records: " + ", ".join(f"`{x}`" for x in c["gate_result_files"]))
    L.append("")
    L.append(f"**Provisional survivors (current gate): {len(survivors)}**  ")
    L.append("**Killed / failed candidates retained as records:** "
             + ", ".join(f"`{c['candidate_id']}`" for c in candidates if not c["verdict"].startswith("provisional")) + "\n")
    L.append("## Killed ideas (subteam ledger)\n")
    for k in report["killed_ideas"]:
        L.append(f"- {k}")
    L.append("")
    L.append("## VP ≠ VNP primary-source verifiability (from `p1f-w1`)\n")
    if vp:
        for k in [
            "primary_text_verified",
            "claimed_phrase_in_any_primary_text",
            "claimed_phrase_note",
            "nov2026_vp_vnp_primary_exists",
            "openai_vp_vnp_paper",
            "anthropic_paper",
            "openai_euclid_paper",
        ]:
            if k in vp:
                L.append(f"- **{k}:** {vp[k]}")
    else:
        L.append("- `p1f-w1/output.json` verifiability_verdict not found (see `agents/p1f-w1/source_dossier.md`).")
    L.append("")
    L.append("### Lead's summary of the flat-vs-contracting finding\n")
    L.append("The claimed Nov 2026 flat-vs-contracting spectral-point dichotomy is **verified primary text**, "
             "not rumor: Anthropic's *VP ≠ VNP over every field* (Claude, Anthropic; 70-page PDF with Lean) "
             "states the two cases (Definition 2.1 / Definition D.1, Theorem 2.2 / Theorem D.2: at least one "
             "of the flat and contracting hypotheses holds over every field), with the flat hypothesis = "
             "\"all finite subsets of all Euclidean spaces with their metrics are prices\" and the contracting "
             "hypothesis an inequality on the spectral-point pseudometrics over Mat_mu(F2). The exact hyphenated "
             "phrase 'flat-vs-contracting spectral-point dichotomy' is a secondary gloss; Anthropic uses "
             "'flat case' / 'contracting case'. Szeider's Zenodo note 24630107 (28 Nov 2026) proves the flat case "
             "holds over every field using OpenAI's spectral-flats theorem (OpenAI, *Euclidean geometry in the "
             "asymptotic spectrum of tensors*, 24 Nov 2026, Theorem 1.2), with a Lean-checked combined lower bound "
             "using no module of the contracting case; the contracting hypothesis remains open. Anthropic's README "
             "states the proof was produced by an AI model and no human mathematician has checked it (Lean "
             "formalization supplied). OpenAI's companion *VP and VNP are different* (23 Nov 2026) uses a "
             "different hinge (strict shortening vs direct Euclidean-rigidity proof).\n")
    L.append("### Vrana spectrum analogue\n")
    L.append("For Vrana's graph spectrum Δ(G,≤) there is no proved flat-vs-contracting theorem: all flat/Hilbert "
             "(Lovász θ, θ' = θ⁺ = θ) points equal θ on the minimal poset and cannot bulge C7; the 'contracting' "
             "graph analogue would be a non-Hilbert anti-blocking body that breaks the ℓ2-Bessel/PSD certificate "
             "(Buckets 3/13/17/20/26/27). All four tested parametric families and the gate-only table are killed. "
             "The genuine open target is the Vrana dual-corner missing lemma (map §5 Target (b)) or the "
             "flat-spectrum inverse theorem (Target (a)).\n")
    L.append("## Exact paths\n")
    for k, v in report["paths"].items():
        L.append(f"- {k}: `{v}`")
    L.append("")
    (ROOT / "SUBTEAM_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(json.dumps({"written": ["SUBTEAM_REPORT.json", "SUBTEAM_REPORT.md"], "headcount": 4,
                      "workers_with_submission": n_submitted, "candidates": len(candidates),
                      "survivors": len(survivors)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
