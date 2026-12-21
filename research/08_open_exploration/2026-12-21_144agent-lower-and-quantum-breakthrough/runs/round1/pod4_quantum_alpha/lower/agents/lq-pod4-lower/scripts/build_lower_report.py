#!/usr/bin/env python3
"""Build LOWER_REPORT.json and LOWER_REPORT.md from the 12 lower-half agent dirs.

Run from lower/:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      agents/lq-pod4-lower/scripts/build_lower_report.py
"""
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
LEAD = os.path.dirname(HERE)
BASE = os.path.dirname(os.path.dirname(LEAD))  # lower/
assert os.path.basename(BASE) == "lower", BASE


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
        outputs = []
        if os.path.isdir(outp):
            for root, _, files in os.walk(outp):
                for f in files:
                    outputs.append(os.path.relpath(os.path.join(root, f), d))
        outputs = sorted(outputs)
        rec = {
            "seat": m["seat"], "agent": agent, "role": m["role"], "task": m["task"],
            "dir": "agents/" + agent,
            "has_submission": has_sub,
            "has_readme": has_readme,
            "scripts": scripts,
            "n_outputs": len(outputs),
            "outputs_sample": outputs[:20],
            "submission_status": sub.get("status") if isinstance(sub, dict) else None,
            "submission_claim": sub.get("claim") if isinstance(sub, dict) else None,
            "submission_error": sub.get("_error") if isinstance(sub, dict) else None,
        }
        members.append(rec)

    checks = {
        "roster_headcount_is_12": roster.get("headcount") == 12 and len(roster.get("members", [])) == 12,
        "n_agent_dirs": len(members),
        "all_have_submission": all(m["has_submission"] for m in members),
        "all_have_readme": all(m["has_readme"] for m in members),
        "all_have_script": all(len(m["scripts"]) >= 1 for m in members),
        "all_have_outputs": all(m["n_outputs"] >= 1 for m in members),
        "missing_submissions": [m["agent"] for m in members if not m["has_submission"]],
        "missing_readmes": [m["agent"] for m in members if not m["has_readme"]],
    }

    lead = read_json(os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                                  "lead_constraints_and_baseline.json"))
    high = read_json(os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                                  "lead_highrank_sweep.json"))
    gen = {}
    for tag in ("r3_K3", "r4_K4", "r5_K5", "r3_K2", "r4_K2", "r6_K6"):
        p = os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                         "general_block_%s.json" % tag)
        if os.path.isfile(p):
            d = read_json(p)
            gen[tag] = {
                "r": d.get("r"), "K": d.get("K"),
                "best_Fo": min(x["best_Fo"] for x in d.get("runs", [])) if d.get("runs") else None,
                "min_residual_metric": min(x["verify"]["residual_metric"]
                                           for x in d.get("runs", [])) if d.get("runs") else None,
            }
    m10 = read_json(os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                                 "m10_control", "verifier_report.json"))
    audit = read_json(os.path.join(BASE, "agents", "lq-pod4-lower", "outputs",
                                   "lead_candidate_audit.json"))

    report = {
        "report_id": "pod4-quantum-alpha-lower-report",
        "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
        "timeline": {"tree": "tree-cf3b9aaf4be9b9c1", "tasks": "lq-pod4", "shared_task": "task-26"},
        "half": "lower",
        "generated_at_unix": time.time(),
        "headcount": len(members),
        "verdict": {
            "alpha_star_bracket": "10 <= alpha*(C7^2) <= 11",
            "m11_code_found": False,
            "exact_exclusion_proved_by_lower_half": False,
            "statement": ("No 11-message zero-error entanglement-assisted POVM code was constructed. "
                          "Lower half provides: exact general beta/block-frame constraints and restricted "
                          "no-gos (commuting m<=10; rank-tight vertex theorem; full-rank-effect bound "
                          "theta(G[U])<=39/4; classical-support saturation; all-sites-active rigidity R2/R3); "
                          "extensive numerical negative evidence for r=2..16 (K=1 frame ansatz), general PSD "
                          "beta/block-frame K>1 at r=3..12, and SDP/spectral relaxations (theta=theta'=11.0069157, "
                          "so theta does not exclude m=11). Independent audit of all 135 saved rho/beta/Y "
                          "candidates found 0 feasible at 1e-12; the smallest near-feasible residual is "
                          "4.86e-5 (W05 general POVM r=5 complex, cross_product_fro_max), far above the "
                          "1e-12 witness threshold, so it is NOT a code or certificate. Bracket "
                          "10 <= alpha*(C7^2) <= 11 unchanged; no float-only claim recorded as exact."),
            "candidate": None,
            "closest_near_feasible": {
                "min_residual_metric": audit.get("min_residual_metric"),
                "min_residual_file": audit.get("min_residual_file"),
                "n_candidates_checked": audit.get("n_candidates_checked"),
                "n_feasible_numeric_1e-12": audit.get("n_feasible_numeric_1e-12"),
                "note": "residual ~5e-5 is far above the 1e-12 witness threshold; NOT a code/certificate",
            },
            "shared_verifier_m10_control": {
                "ok": m10.get("ok"), "summary": m10.get("summary"),
            },
        },
        "lead_results": {
            "alpha_C7sq": lead.get("alpha_C7sq"),
            "independent_confusable_pairs": lead.get("independent_confusable_pairs"),
            "m10_calibration_all_feasible": (all(x.get("feasible_numeric_1e-12") for x in
                                                 lead.get("m10_calibration", []))
                                             if lead.get("m10_calibration") else None),
            "m11_rank_one_best_Fo_by_r": {k: v.get("best_Fo") for k, v in
                                          lead.get("best_by_r", {}).items()},
            "m11_highrank_best_Fo_by_r": {k: v.get("best_Fo") for k, v in
                                          high.get("best_by_r", {}).items()},
            "general_block_best_Fo": gen,
        },
        "candidate_audit": {
            "path": "agents/lq-pod4-lower/outputs/lead_candidate_audit.json",
            "n_npz_total": audit.get("n_npz_total"),
            "n_candidates_checked": audit.get("n_candidates_checked"),
            "n_feasible_numeric_1e-12": audit.get("n_feasible_numeric_1e-12"),
            "min_residual_metric": audit.get("min_residual_metric"),
            "min_residual_file": audit.get("min_residual_file"),
            "top20_smallest_residual": audit.get("top20_smallest_residual", []),
        },
        "members": members,
        "checks": checks,
        "blocked_items": [],
    }
    with open(os.path.join(BASE, "LOWER_REPORT.json"), "w") as f:
        json.dump(report, f, indent=2)

    lines = []
    lines.append("# Lower half of Pod 4 — LOWER REPORT (task-26, tree-cf3b9aaf4be9b9c1)")
    lines.append("")
    lines.append("**Verdict:** %s" % report["verdict"]["statement"])
    lines.append("")
    lines.append("- `alpha*(C7⊠²) in {10,11}` remains the verified bracket; **no m=11 POVM code** was constructed or found.")
    lines.append("- Roster headcount: **%d** (1 lead + 11 direct workers, no further spawning)." % len(members))
    lines.append("- Shared Pod-6 m=10 control: `ok=%s`, status `%s`, summary `%s`." % (
        m10.get("ok"), (m10.get("results") or [{}])[0].get("status") if m10.get("results") else None,
        m10.get("summary")))
    lines.append("")
    lines.append("## Lead numerical results")
    lines.append("")
    lines.append("| rank r | K=1 best Fo (rank-one-per-site, m=11) | K=r / K>1 general block best Fo |")
    lines.append("|---:|---:|---:|")
    lead_r = lead.get("best_by_r", {})
    high_r = high.get("best_by_r", {})
    allr = sorted(set(list(lead_r.keys()) + list(high_r.keys())), key=int)
    gen_by_r = {}
    for tag, g in gen.items():
        if g.get("best_Fo") is not None:
            gen_by_r.setdefault(str(g["r"]), []).append((tag, g["best_Fo"]))
    for r in allr:
        v = lead_r.get(r, {}).get("best_Fo")
        v2 = high_r.get(r, {}).get("best_Fo")
        val = v if v is not None else v2
        gtxt = ", ".join("%s: %.6g" % (t, x) for t, x in gen_by_r.get(r, []))
        lines.append("| %s | %.6g | %s |" % (r, val, gtxt if gtxt else "—"))
    lines.append("")
    lines.append("All m=10 calibrations for r=3..8 were feasible (`Fo=0`, all residuals 0).")
    lines.append("")
    lines.append("## Independent audit of all saved rho/beta candidates")
    lines.append("")
    lines.append("`lead_candidate_audit.py` scanned 241 `.npz` files, checked %s rho+beta / Y-factor candidates with `common.verify_ensemble`, and found **%s** feasible at 1e-12. Smallest residual metric: `%s` in `%s`." % (
        audit.get("n_candidates_checked"), audit.get("n_feasible_numeric_1e-12"),
        audit.get("min_residual_metric"), audit.get("min_residual_file")))
    lines.append("")
    lines.append("| residual metric | file |")
    lines.append("|---:|---|")
    for rec in audit.get("top20_smallest_residual", [])[:10]:
        lines.append("| %.6e | `%s` |" % (rec["residual_metric"], rec["path"]))
    lines.append("")
    lines.append("These near-feasible general-PSD configurations are far above the 1e-12 witness threshold and are **not** codes or certificates.")
    lines.append("")
    lines.append("## Members and artifacts")
    lines.append("")
    lines.append("| seat | agent | role | status | files | scripts | outputs |")
    lines.append("|---:|---|---|---|---:|---:|---:|")
    for m in members:
        lines.append("| %s | `%s` | %s | %s | %s | %d | %d |" % (
            m["seat"], m["agent"], m["role"], m["submission_status"],
            "OK" if (m["has_submission"] and m["has_readme"]) else "MISSING",
            len(m["scripts"]), m["n_outputs"]))
    lines.append("")
    lines.append("### Member status / claim (from submission.json)")
    lines.append("")
    for m in members:
        cl = (m.get("submission_claim") or "")
        cl = " ".join(str(cl).split())[:320]
        lines.append("- **%s** (`%s`): %s" % (m["agent"], m["submission_status"], cl))
    lines.append("")
    lines.append("## Deliverable checks")
    lines.append("")
    for k, v in checks.items():
        lines.append("- `%s`: `%s`" % (k, v))
    lines.append("")
    lines.append("## Honesty / exactness")
    lines.append("")
    lines.append("- No m=11 candidate exists in any lower-half output; no float-only claim is treated as exact.")
    lines.append("- Negative results are numerical/restricted evidence, not proofs of impossibility.")
    lines.append("- The only exact claims are the operator-equivalence derivations, R1–R3 restricted structural lemmas, the reproduced alpha=10 MILP fact, and the m=10 calibration; all are stated with their hypotheses in the per-agent READMEs.")
    lines.append("")
    lines.append("Full per-member details are in `agents/<agent>/README.md`, `submission.json`, `scripts/`, `outputs/`.")
    with open(os.path.join(BASE, "LOWER_REPORT.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(json.dumps({"checks": checks, "n_members": len(members)}, indent=2))


if __name__ == "__main__":
    main()
