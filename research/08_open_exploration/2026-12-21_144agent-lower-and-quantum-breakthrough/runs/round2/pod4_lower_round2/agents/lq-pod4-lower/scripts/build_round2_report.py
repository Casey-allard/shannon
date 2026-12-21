#!/usr/bin/env python3
"""Build ROUND2_REPORT.json and ROUND2_REPORT.md from the 12 Round-2 agent dirs.

Run from runs/round2/pod4_lower_round2/:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      agents/lq-pod4-lower/scripts/build_round2_report.py
"""
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LEAD = os.path.dirname(HERE)
BASE = os.path.dirname(os.path.dirname(LEAD))  # pod4_lower_round2
assert os.path.basename(BASE) == "pod4_lower_round2", BASE


def read_json(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception as e:  # noqa: BLE001
        return {"_error": "%s: %s" % (type(e).__name__, e)}


def main():
    roster = read_json(os.path.join(BASE, "ROSTER.json"))
    members = []
    for m in roster["members"]:
        agent = m["agent"]
        d = os.path.join(BASE, "agents", agent)
        sub = read_json(os.path.join(d, "submission.json"))
        has_sub = os.path.isfile(os.path.join(d, "submission.json"))
        has_readme = os.path.isfile(os.path.join(d, "README.md"))
        scripts = sorted(f for f in os.listdir(os.path.join(d, "scripts"))
                         if f.endswith(".py")) if os.path.isdir(os.path.join(d, "scripts")) else []
        outp = os.path.join(d, "outputs")
        n_out = 0
        if os.path.isdir(outp):
            for _, _, files in os.walk(outp):
                n_out += len(files)
        members.append({
            "seat": m["seat"], "agent": agent, "role": m["role"], "task": m["task"],
            "dir": "agents/" + agent, "has_submission": has_sub,
            "has_readme": has_readme, "n_scripts": len(scripts),
            "n_outputs": n_out,
            "submission_status": sub.get("status") if isinstance(sub, dict) else None,
            "submission_claim": sub.get("claim") if isinstance(sub, dict) else None,
            "submission_error": sub.get("_error") if isinstance(sub, dict) else None,
        })
    audit = read_json(os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                                   "lead_r2_candidate_audit.json"))
    gns_u = read_json(os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                                   "lead_gns_reconstruction.json"))
    gns_c = read_json(os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                                   "lead_gns_correct.json"))
    checks = {
        "roster_headcount_is_12": roster.get("headcount") == 12 and len(roster.get("members", [])) == 12,
        "n_agent_dirs": len(members),
        "all_have_submission": all(m["has_submission"] for m in members),
        "all_have_readme": all(m["has_readme"] for m in members),
        "all_have_script": all(m["n_scripts"] >= 1 for m in members),
        "all_have_outputs": all(m["n_outputs"] >= 1 for m in members),
        "missing_submissions": [m["agent"] for m in members if not m["has_submission"]],
        "missing_readmes": [m["agent"] for m in members if not m["has_readme"]],
    }
    def norm_d(d, key):
        try:
            return d["d"][key]["normalized"]
        except Exception:  # noqa: BLE001
            return None
    report = {
        "report_id": "pod4-quantum-alpha-lower-round2-report",
        "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
        "round": 2, "order": "R2-6",
        "timeline": {"tree": "tree-cf3b9aaf4be9b9c1", "tasks": "lq-pod4,lq-reallocate",
                     "shared_task": "task-33"},
        "half": "lower", "headcount": len(members),
        "generated_at_unix": time.time(),
        "verdict": {
            "alpha_star_bracket": "10 <= alpha*(C7^2) <= 11",
            "m11_code_found": False,
            "accepted_m11_povm_code_manifests": 0,
            "n_candidates_checked_by_lead_audit": audit.get("n_candidates_checked"),
            "n_feasible_numeric_1e-12": audit.get("n_feasible_numeric_1e-12"),
            "best_overall_near_candidate": audit.get("best_overall"),
            "best_r_le_16_psd_near_candidate": audit.get("best_r_le_16_psd"),
            "honest_best_residual": audit.get("best_overall", {}).get("residual_metric"),
            "statement": (
                "R2-6 lower half constructed no m=11 code and no candidate reaches residuals <1e-12; "
                "no m=11 povm_code manifest prepared. Best round-2 near-feasible PSD beta ensembles: "
                "W06 polished GNS-extraction (upper-W08 Gu formula) d6/r36 2.5093e-6, d5/r25 4.0337e-6, "
                "d4/r16 7.1692e-6; W08 polished W07 s=2 r9..12 1.581e-5..1.060e-5; W08 W05 r5 3.7258e-5; "
                "all ~6-7 orders above the 1e-12 threshold, hence NOT codes/certificates. Bracket "
                "10 <= alpha*(C7^2) <= 11 unchanged."),
            "gns_formula_audit": {
                "upper_w08_formula": "E[newidx]^T (L0 E)[newidx] = E^T L0 E constant across site/message (site-invariant artifact, not genuine GNS)",
                "upper_formula_Gu_normalized": norm_d(gns_u, "4"),
                "correct_conjugation_Gc_normalized": norm_d(gns_c, "4"),
                "note": "Gu is still a valid PSD near-ensemble and was polished by W06/W08; Gc is the mathematically correct conjugated GNS multiplication-operator extraction, PSD with residual 3.26358e-5, nonstationary under projected gradient, not polished before wrap-up.",
            },
        },
        "candidate_audit": {
            "path": "agents/lq-pod4-lower/outputs/lead_r2_candidate_audit.json",
            "n_npz_total": audit.get("n_npz_total"),
            "n_candidates_checked": audit.get("n_candidates_checked"),
            "n_feasible_numeric_1e-12": audit.get("n_feasible_numeric_1e-12"),
            "n_psd_within_1e-9": audit.get("n_psd_within_1e-9"),
            "top12_smallest_residual": audit.get("top25_smallest_residual", [])[:12],
        },
        "members": members,
        "checks": checks,
        "blocked_items": [],
    }
    with open(os.path.join(BASE, "ROUND2_REPORT.json"), "w") as f:
        json.dump(report, f, indent=2)

    lines = []
    lines.append("# Pod 4 Lower half — ROUND-2 REPORT (R2-6, task-33, tree-cf3b9aaf4be9b9c1)")
    lines.append("")
    lines.append("**Verdict:** " + report["verdict"]["statement"])
    lines.append("")
    lines.append("- `alpha*(C7⊠²) in {10,11}` unchanged; **0 accepted m=11 `povm_code` manifests**; no residual `<1e-12`.")
    lines.append("- Roster headcount **12** (1 lead + same 11 direct workers; no new workers).")
    lines.append("- Lead independent audit: %s Round-2 rho+beta candidates checked from %s `.npz`; **%s feasible at 1e-12**; %s PSD within 1e-9." % (
        audit.get("n_candidates_checked"), audit.get("n_npz_total"),
        audit.get("n_feasible_numeric_1e-12"), audit.get("n_psd_within_1e-9")))
    lines.append("")
    lines.append("## Best near-feasible candidates (lead independent audit)")
    lines.append("")
    lines.append("| residual metric | rank r | min eig beta | min eig rho | file |")
    lines.append("|---:|---:|---:|---:|---|")
    for x in audit.get("top25_smallest_residual", [])[:12]:
        lines.append("| %.4e | %d | %+.2e | %+.2e | `%s` |" % (
            x["residual_metric"], x["r"], x["min_eig_beta"], x["min_eig_rho"], x["path"]))
    lines.append("")
    lines.append("All are numerical near-candidates only, ~6–7 orders of magnitude above the 1e-12 witness threshold. The r=36/25/16 W06 rows and W08 r16 row are polished versions of upper-W08's constant-block `Gu` formula; W08 r9..12 rows are genuine general-PSD polish of round1 W07 s=2 candidates.")
    lines.append("")
    lines.append("## GNS rank-16 formula audit")
    lines.append("")
    gu = norm_d(gns_u, "4")
    gc = norm_d(gns_c, "4")
    lines.append("- Upper-W08 formula `E[newidx]^T (L0 E)[newidx]` is site/message-constant (`Gu`): normalized cross residual `%s`, min eig beta `%s`." % (
        gu.get("cross_product_fro_max") if gu else None, gu.get("min_eig_beta") if gu else None))
    lines.append("- Correct conjugation `E[newidx]^T L0 E[newidx]` (`Gc`, lead + W07 independent): normalized cross residual `%s`, min eig beta `%s`, min eig rho `%s`." % (
        gc.get("cross_product_fro_max") if gc else None, gc.get("min_eig_beta") if gc else None, gc.get("min_eig_rho") if gc else None))
    lines.append("- Both are PSD near-ensembles, NOT codes. W09: Gu stationary under projected gradient (ratio 5.6e-16); Gc nonstationary (ratio 0.69). Gc was not polished before wrap-up.")
    lines.append("")
    lines.append("## Members and artifacts")
    lines.append("")
    lines.append("| seat | agent | role | status | files | scripts | outputs |")
    lines.append("|---:|---|---|---|---:|---:|---:|")
    for m in members:
        lines.append("| %s | `%s` | %s | %s | %s | %d | %d |" % (
            m["seat"], m["agent"], m["role"], m["submission_status"],
            "OK" if (m["has_submission"] and m["has_readme"]) else "MISSING",
            m["n_scripts"], m["n_outputs"]))
    lines.append("")
    lines.append("### Member claims (from submission.json)")
    lines.append("")
    for m in members:
        cl = " ".join(str(m.get("submission_claim") or "").split())[:340]
        lines.append("- **%s** (`%s`): %s" % (m["agent"], m["submission_status"], cl))
    lines.append("")
    lines.append("## Deliverable checks")
    lines.append("")
    for k, v in checks.items():
        lines.append("- `%s`: `%s`" % (k, v))
    lines.append("")
    lines.append("## Exactness / honesty")
    lines.append("")
    lines.append("- No m=11 code; no manifest claiming one; controls only as `checked_noncertificate`.")
    lines.append("- W04 independent audit of 38 unique arrays and rational/algebraic lift probe: no candidate passes exact screen; lift fails (entry errors far above rational reconstruction threshold).")
    lines.append("- Near-candidates all have residuals ~1e-6..1e-4 >> 1e-12 and are labelled numerical only; alpha*(C7^2) remains in {10,11}.")
    with open(os.path.join(BASE, "ROUND2_REPORT.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(json.dumps({"checks": checks, "n_members": len(members),
                      "n_checked": audit.get("n_candidates_checked"),
                      "n_feasible": audit.get("n_feasible_numeric_1e-12")}, indent=2))


if __name__ == "__main__":
    main()
