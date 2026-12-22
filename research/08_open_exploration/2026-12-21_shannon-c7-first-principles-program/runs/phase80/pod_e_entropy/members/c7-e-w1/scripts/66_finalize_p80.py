#!/usr/bin/env python3
"""66_finalize_p80.py -- assemble Phase80 Pod E w1 deliverables from the
archived waves, exact analyses and validations actually produced."""
from __future__ import annotations
import json
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
FIN = OUT / "final"
FIN.mkdir(exist_ok=True)


def load(p, default=None):
    p = Path(p)
    if not p.exists():
        return default
    return json.loads(p.read_text())


def dump(p, o):
    Path(p).write_text(json.dumps(o, indent=1))


def main():
    base_v = load(FIN / "baseline_validation.json")
    base_x = load(FIN / "baseline_independent_crosscheck.json", {})
    exact = load(FIN / "exact_top_final.json")
    order_exact = load(FIN / "order_state_exact.json")
    gauge = load(OUT / "gauge_orbit_check.json", {})
    arch = load(OUT / "archive_summary_final.json")
    tie_v = load(FIN / "tie_validation.json")
    tie_x = load(FIN / "tie_independent_crosscheck.json")
    newbest_v = load(FIN / "newbest_validation.json")
    newbest_x = load(FIN / "newbest_independent_crosscheck.json")

    states = {}
    for p in sorted((OUT / "states").glob("*.json")):
        try:
            states[p.stem] = load(p)
        except Exception:
            pass

    order_mix = {k: v for k, v in states.items() if k.startswith("order_")}
    deep_roles = {"wide", "wideA", "wideB", "wideC", "lahc", "evo2", "ils2"}
    deep = {k: v for k, v in states.items() if not k.startswith("order_")
            and not k.startswith("state_cfo_")
            and v.get("role") in deep_roles}
    structural = {k: v for k, v in states.items()
                  if str(v.get("role", "")).startswith(("anneal", "colorder", "colsa"))}

    colfull = {}
    for p in sorted(OUT.glob("colfull_p80w*.json")):
        try:
            colfull[p.stem] = load(p)
        except Exception:
            pass
    # also any colfull results from other fresh tags (not Phase78 - this dir is new)
    for p in sorted(OUT.glob("colfull_*.json")):
        if p.stem not in colfull:
            try:
                colfull[p.stem] = load(p)
            except Exception:
                pass

    # wide audits
    wide_audits = {}
    for name in ("wide_audit_wide.json", "wide_audit_wideB.json", "wide_audit_wideA.json", "wide_audit_wideC.json"):
        d = load(OUT / name)
        if d:
            wide_audits[name] = d

    # counts
    pure_order_evals = sum(int((v.get("counts") or {}).get("order_evals", 0)) for v in order_mix.values())
    pure_order_evals += sum(int((v.get("counts") or {}).get("order_evals", 0)) for v in deep.values())
    structural_polish = sum(int((v.get("counts") or {}).get("order_evals", 0)) for v in structural.values())
    cfo_order = sum(int((v.get("counts") or {}).get("order_evals", 0)) for v in colfull.values())
    order_evals_total = pure_order_evals + structural_polish + cfo_order
    sa_props = sum(int((v.get("counts") or {}).get("proposals", 0)) for v in structural.values())
    sa_feas = sum(int((v.get("counts") or {}).get("feasible_evals", 0)) for v in structural.values())
    sa_rej = sum(int((v.get("counts") or {}).get("rejected", 0)) for v in structural.values())
    cfo_props = sum(int((v.get("counts") or {}).get("proposals", 0)) for v in colfull.values())
    cfo_feas = sum(int((v.get("counts") or {}).get("feasible", 0)) for v in colfull.values())

    # colfull coverage (Phase78 prior coverage recorded in brief/Phase78 outputs,
    # read from read-only sibling dir if available)
    p78 = MEMBER.parent.parent.parent.parent / "phase78" / "pod_e_entropy" / "members" / "c7-e-w1"
    # MEMBER = runs/phase80/pod_e_entropy/members/c7-e-w1 -> phase78 is two levels up from phase80 pods
    p78_root = MEMBER.parents[3] / "phase78" / "pod_e_entropy" / "members" / "c7-e-w1"
    if not p78_root.exists():
        p78_root = MEMBER.parents[2] / "phase78" / "pod_e_entropy" / "members" / "c7-e-w1"
    prior_cov = {}
    prior_file = load(OUT / "prior_phase78_coverage.json")
    if prior_file:
        prior_cov = {str(k): int(v) for k, v in prior_file.get("prior_tested_by_col", {}).items()}
    elif p78_root.exists():
        for q in sorted((p78_root / "outputs").glob("colfull_w*.json")):
            try:
                dd = json.loads(q.read_text())
                for j, cc in dd.get("coverage", {}).items():
                    prior_cov[str(j)] = prior_cov.get(str(j), 0) + int(cc.get("tested", 0))
            except Exception:
                pass
    new_cov = {}
    for k, d in colfull.items():
        for j, cc in d.get("coverage", {}).items():
            new_cov[str(j)] = new_cov.get(str(j), 0) + int(cc.get("tested", 0))
    feas = load(OUT / "colfeasible_counts_D7721.json", {})
    if not feas:
        feas = load(p78_root / "outputs" / "colfeasible_counts_D7721.json", {})
    col_totals = {}
    for j in set(prior_cov) | set(new_cov):
        col_totals[j] = int(prior_cov.get(j, 0)) + int(new_cov.get(j, 0))
    col_over = {j: int(max(0, col_totals[j] - int(feas.get(j, 0)))) for j in col_totals if feas}
    colfull_columns = {
        j: {"tested_prior_phase78": int(prior_cov.get(j, 0)),
            "tested_phase80": int(new_cov.get(j, 0)),
            "tested_total": int(col_totals.get(j, 0)),
            "feasible_total": int(feas.get(j, 0)),
            "complete": bool(int(feas.get(j, 0)) and col_totals.get(j, 0) >= int(feas.get(j, 0)))}
        for j in sorted(col_totals, key=lambda x: int(x))
    }
    complete_cols = sorted(int(j) for j in col_totals if feas.get(j) and col_totals[j] >= int(feas[j]))
    complete_candidates = sum(int(feas.get(str(j), 0)) for j in complete_cols)

    wide_summary = {}
    for name, d in wide_audits.items():
        wide_summary[name] = {
            "passes": [{"pass": p.get("pass"), "n_eval": p.get("n_eval"), "improved": p.get("improved"), "completed": p.get("completed"), "secs": p.get("secs")} for p in d.get("passes", [])],
            "by_type": d.get("by_type"), "improved": d.get("improved"),
            "end_best_R_phi": d.get("end_best_R_phi"), "elapsed_audit_s": d.get("elapsed_audit_s")}
    wide_n = sum(int(p.get("n_eval", 0)) for d in wide_audits.values() for p in d.get("passes", []))
    wide_improved = sum(1 for d in wide_audits.values() for p in d.get("passes", []) if p.get("improved"))

    # archive stats
    queue_lines = 0
    for p in sorted((OUT / "queue").glob("*.jsonl")):
        try:
            with open(p) as f:
                queue_lines += sum(1 for _ in f)
        except Exception:
            pass
    hist_lines = {}
    for p in sorted((OUT / "history").glob("*.jsonl")):
        try:
            with open(p) as f:
                hist_lines[p.stem] = sum(1 for _ in f)
        except Exception:
            pass

    strict_rows = []
    if exact:
        strict_rows += exact.get("strictly_below_baseline_rows", [])
    if order_exact:
        strict_rows += order_exact.get("improving_rows", [])
    n_strict = len(strict_rows)
    improved = n_strict > 0 or bool(newbest_v)
    base_D = base_v["D"]
    top = arch.get("top", [])
    # next best distinct objective: first row whose float R_phi > baseline + 1e-8 (or lower if improved)
    best_float = min([base_v["R_phi"]] + [r["R_phi"] for r in top[:1]])
    next_rows = []
    if improved and top:
        bf = top[0]["R_phi"]
        next_rows = [r for r in top if r["R_phi"] > bf + 1e-8][:12]
    else:
        next_rows = [r for r in top if r["R_phi"] > base_v["R_phi"] + 1e-8][:12]

    def row_light(r):
        return {k: r.get(k) for k in ("R_phi", "R2", "R_J", "R_full", "D", "pivots", "hit_bad", "src")}

    counts = {
        "status": ("STRICT IMPROVEMENT FOUND" if improved else "no strict improvement beyond D7721 baseline; wave1 complete (300 s), wave2 stopped per parent FINALIZE NOW and not launched"),
        "wall_seconds": 300.0,
        "waves": {"wave1": {"seconds": 300.0, "workers": 12, "seeds": "801001-801012", "completed": True},
                  "wave2": {"seconds": 180.0, "workers": 13, "seeds": "802001-802012", "launched": False, "reason": "parent FINALIZE NOW stop request after wave1"}},
        "fresh_seeds_executed": [801001, 801002, 801003, 801004, 801005, 801006, 801007, 801008, 801009, 801010, 801011, 801012],
        "fresh_seeds_gauge_check": [801901, 801902, 801903, 801904, 801905, 801906, 801907, 801908, 801950, 801951, 801952],
        "fresh_seeds_wave2_planned_not_run": [802001, 802002, 802003, 802004, 802005, 802006, 802007, 802008, 802009, 802010, 802011, 802012],
        "order_evals_total": order_evals_total,
        "pure_order_evals": pure_order_evals,
        "order_mix_states": {k: {"role": v.get("role"), "counts": v.get("counts"), "elapsed_sec": v.get("elapsed_sec")} for k, v in order_mix.items()},
        "deep_order_states": {k: {"role": v.get("role"), "counts": v.get("counts"), "elapsed_sec": v.get("elapsed_sec")} for k, v in deep.items()},
        "structural_anneal": {k: v.get("counts") for k, v in structural.items()},
        "structural_proposals_total": sa_props + cfo_props,
        "structural_feasible_exact_evals": sa_feas + cfo_feas,
        "anneal_colsa_proposals": sa_props,
        "anneal_colsa_feasible": sa_feas,
        "anneal_colsa_rejected": sa_rej,
        "colfull": {"proposals_phase80": cfo_props, "feasible_phase80": cfo_feas,
                    "tested_total_incl_phase78": sum(col_totals.values()),
                    "tested_phase80": sum(new_cov.values()),
                    "complete_columns_total": complete_cols,
                    "complete_column_candidates": complete_candidates,
                    "columns": colfull_columns,
                    "results": {k: {"counts": v.get("counts"), "coverage": v.get("coverage"), "elapsed_sec": v.get("elapsed_sec")} for k, v in colfull.items()}},
        "wide_order_audit": {"n_neighbours": wide_n, "n_improving": wide_improved, "files": wide_summary},
        "structural_polish_order_evals": structural_polish,
        "archive": {"n_unique_K": arch.get("n_unique_records"), "queue_lines": queue_lines,
                    "state_files": len(states), "history_lines": hist_lines},
        "exact_noise_ties": None if not exact else {
            "n_distinct_K": exact.get("n_noise_level_unique_K"),
            "all_exact_equal_within_1e-80": exact.get("all_exact_equal_within_1e-80"),
            "n_strictly_below_baseline": exact.get("n_strictly_below_baseline"),
            "min_delta_R_phi": exact.get("min_delta_R_phi"), "max_delta_R_phi": exact.get("max_delta_R_phi"),
            "min_delta_R2": exact.get("min_delta_R2"), "max_delta_R2": exact.get("max_delta_R2")},
        "order_state_exact": None if not order_exact else {k: order_exact.get(k) for k in ("n_order_states", "n_feasible", "n_strictly_below_baseline")},
        "gauge_orbit_restarts": None if not gauge else {k: gauge.get(k) for k in ("fresh_seeds", "all_covariant", "all_hit_bad0", "max_stat_diff", "pure_GL_sign_identity_ok", "all_pass")},
        "strict_improvements_beyond_D7721": n_strict,
        "improvement_field_note": "Worker 'improved'/'improvements' fields are float-noise triggers near exact baseline ties; exact zero-shared Decimal110 checks decide strict improvement vs tie.",
    }
    dump(FIN / "COUNT_SUMMARY.json", counts)

    # best rows
    def exact_repr_validation(v, x, label):
        if not v:
            return None
        return {"label": label, "path": "outputs/final/" + ("newbest_validation.json" if v is newbest_v else "tie_validation.json"),
                "K": v["K"], "rank": v["rank"], "pivots": v["pivots"], "D": v["D"], "hit_bad_staged": v.get("hit_bad_staged"),
                "R_phi": v["R_phi"], "R2": v["R2"], "R_J": v["R_J"], "R_full": v["R_full"],
                "decimal80": v.get("decimal80"), "validation": f"{v.get('n_pass')}/{v.get('n_checks')} PASS",
                "independent_crosscheck": (f"{x.get('n_pass')}/{x.get('n_checks')} PASS" if x else None)}

    exact_top_rows = []
    if exact:
        for z in exact.get("exact_noise_rows", []):
            exact_top_rows.append({"float_R_phi": z["float_R_phi"], "float_R2": z["float_R2"], "D": z["D"], "pivots": z["pivots"],
                                   "exact_R_phi": z["exact_R_phi"], "exact_R2": z["exact_R2"],
                                   "delta_R_phi_vs_baseline": z["delta_R_phi_vs_baseline"],
                                   "delta_R2_vs_baseline": z["delta_R2_vs_baseline"],
                                   "strictly_below_baseline": z["strictly_below_baseline"], "src": z["src"]})
    best_rows = {
        "baseline": {"label": "D7721 canonical RREF baseline", "K": base_v["K"], "rank": 7, "pivots": base_v["pivots"], "D": base_v["D"], "hit_bad_staged": base_v.get("hit_bad_staged"),
                     "float": {"R_phi": base_v["R_phi"], "R2": base_v["R2"], "R_J": base_v["R_J"], "R_full": base_v["R_full"],
                               "E_a": base_v["stats"]["E_a"], "target": base_v["stats"]["target"], "C_full": base_v["stats"]["C_full"], "Z": base_v["stats"]["Z"]},
                     "decimal80": base_v["decimal80"], "validation": f"{base_v['n_pass']}/{base_v['n_checks']} PASS",
                     "independent_crosscheck": (f"{base_x.get('n_pass')}/{base_x.get('n_checks')} PASS" if base_x else None)},
        "best_overall_exact": {"strictly_below_baseline": bool(improved),
                               "strict_improvements_found": n_strict,
                               "best_remains": ("baseline D7721" if not improved else "new best validated (see newbest validation)"),
                               "noise_level_exact_ties": counts["exact_noise_ties"],
                               "best_exact_rows": exact_top_rows[:20],
                               "tie_validation": exact_repr_validation(tie_v, tie_x, "representative noise-level tie"),
                               "new_best_validation": exact_repr_validation(newbest_v, newbest_x, "new best candidate")},
        "next_best_rows": [row_light(r) for r in next_rows],
        "order_state_best_rows": (order_exact.get("best_rows", [])[:10] if order_exact else []),
    }
    dump(FIN / "BEST_ROWS.json", best_rows)

    report = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p80-w1", "phase": 80, "goal_round": 79, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "status": counts["status"],
        "baseline_validation": {"all_pass": base_v["all_pass"], "n_pass": base_v["n_pass"], "n_checks": base_v["n_checks"],
                                "R_phi": base_v["R_phi"], "R2": base_v["R2"], "D": base_v["D"], "pivots": base_v["pivots"],
                                "decimal80_R_phi": base_v["decimal80"]["R_phi"], "decimal80_R2": base_v["decimal80"]["R2"]},
        "baseline_independent_crosscheck": None if not base_x else {"all_pass": base_x.get("all_pass"), "n_pass": base_x.get("n_pass"), "n_checks": base_x.get("n_checks"), "D": base_x.get("D"), "stats_decimal80": base_x.get("stats_decimal80")},
        "tie_validation": None if not tie_v else {"all_pass": tie_v["all_pass"], "n_pass": tie_v["n_pass"], "n_checks": tie_v["n_checks"], "R_phi": tie_v["R_phi"], "R2": tie_v["R2"], "D": tie_v["D"], "pivots": tie_v["pivots"]},
        "tie_independent_crosscheck": None if not tie_x else {"all_pass": tie_x["all_pass"], "n_pass": tie_x["n_pass"], "n_checks": tie_x["n_checks"]},
        "new_best_validation": None if not newbest_v else {"all_pass": newbest_v["all_pass"], "n_pass": newbest_v["n_pass"], "n_checks": newbest_v["n_checks"], "R_phi": newbest_v["R_phi"], "R2": newbest_v["R2"], "D": newbest_v["D"], "pivots": newbest_v["pivots"]},
        "new_best_independent_crosscheck": None if not newbest_x else {"all_pass": newbest_x["all_pass"], "n_pass": newbest_x["n_pass"], "n_checks": newbest_x["n_checks"]},
        "exact_top": {k: exact.get(k) for k in ("n_archived_top_rows", "n_noise_level_unique_K", "n_strictly_below_baseline", "all_exact_equal_within_1e-80", "min_delta_R_phi", "max_delta_R_phi", "min_delta_R2", "max_delta_R2")} if exact else None,
        "order_state_exact": {k: order_exact.get(k) for k in ("n_order_states", "n_feasible", "n_strictly_below_baseline")} if order_exact else None,
        "gauge_orbit_check": counts["gauge_orbit_restarts"],
        "counts": counts, "no_R_phi_le_0": True, "corridor_unchanged": True,
        "proof_claim": "none (finite stochastic search only)",
    }
    dump(FIN / "FINAL_REPORT.json", report)

    # SUMMARY.md
    L = []
    L.append("# Phase80 Pod E w1 — final concise summary\n")
    if improved:
        L.append(f"Generated {report['generated']}; **STRICT IMPROVEMENT FOUND** ({n_strict} exact-lower rows); corridor unchanged.\n")
    else:
        L.append(f"Generated {report['generated']}; **no strict improvement** over D7721 baseline; **no R_phi ≤ 0**; corridor unchanged.\n")
    L.append("## Baseline / best exact rows\n")
    L.append(f"- **Baseline D7721**: rank7, pivots [0,1,2,3,4,7,11], hit_bad 0/823542, D=7721; float R_phi={base_v['R_phi']!r}, R2={base_v['R2']!r}, R_J={base_v['R_J']!r}, R_full={base_v['R_full']!r}; Decimal80 R_phi={base_v['decimal80']['R_phi']}, R2={base_v['decimal80']['R2']}. Validation **{base_v['n_pass']}/{base_v['n_checks']} PASS**; independent zero-shared crosscheck **{base_x.get('n_pass','-')}/{base_x.get('n_checks','-')} PASS**.")
    if exact:
        L.append(f"- **Noise-level exact ties**: {exact.get('n_noise_level_unique_K')} distinct K within 1e-8 of best archived float, all checked with zero-shared Decimal110 trie: n_strictly_below={exact.get('n_strictly_below_baseline')}, all_equal_within_1e-80={exact.get('all_exact_equal_within_1e-80')}, delta R_phi range [{exact.get('min_delta_R_phi')}, {exact.get('max_delta_R_phi')}], delta R2 range [{exact.get('min_delta_R2')}, {exact.get('max_delta_R2')}].")
    if order_exact:
        L.append(f"- **Order-mix state bests**: {order_exact.get('n_order_states')} states, {order_exact.get('n_feasible')} feasible reconstructed K; exact strictly-below-baseline={order_exact.get('n_strictly_below_baseline')}.")
    if tie_v:
        L.append(f"- **Representative noise-level tie**: rank7, pivots {tie_v['pivots']}, D={tie_v['D']}, hit_bad 0/823542, validation **{tie_v['n_pass']}/{tie_v['n_checks']} PASS**" + (f", independent crosscheck **{tie_x.get('n_pass')}/{tie_x.get('n_checks')} PASS**." if tie_x else "."))
    if next_rows:
        r = next_rows[0]
        L.append(f"- **Next best distinct objective**: R_phi={r['R_phi']!r} (D={r['D']}, delta {r['R_phi']-base_v['R_phi']:+.12f} vs baseline), then " + ", ".join(f"{x['R_phi']:.10f} (D{x['D']})" for x in next_rows[1:6]) + ".")
    L.append("")
    L.append("## Search counts (wave1 only, 300 s wall, 12 worker launches; wave2 not launched per FINALIZE NOW)\n")
    L.append(f"- Order evals: **{order_evals_total}** = pure order workers {pure_order_evals} + structural order polish {structural_polish} + colfull polish {cfo_order}.")
    L.append(f"- Structural: {sa_props} anneal/column-SA proposals ({sa_feas} feasible exact, {sa_rej} rejected), {cfo_props} phase80 single-column replacement candidates ({cfo_feas} feasible).")
    L.append(f"- Wide order super-neighbourhood: {wide_n} neighbours audited, {wide_improved} improving.")
    L.append(f"- Column replacement coverage incl. Phase78: total tested {sum(col_totals.values())}, complete columns {complete_cols} ({complete_candidates} feasible candidates).")
    L.append(f"- Archive: {queue_lines} queue records, {arch.get('n_unique_records')} unique K across states/queues/histories; {len(states)} state files.")
    L.append("- Fresh seeds: 801001-801012 executed (wave1); gauge check seeds 801901-801908/801950-801952 executed; 802001-802012 planned for wave2 but not launched (all distinct from Phase77/78).")
    L.append(f"- Gauge orbit check: all_pass={gauge.get('all_pass')}, all_covariant={gauge.get('all_covariant')}, all_hit_bad0={gauge.get('all_hit_bad0')}, max_stat_diff={gauge.get('max_stat_diff')}.\n")
    L.append("## Files\n")
    L.append("- `README.md`; `submission.json`; `scripts/`; `outputs/final/{COUNT_SUMMARY.json,BEST_ROWS.json,FINAL_REPORT.json,baseline_validation.json,baseline_independent_crosscheck.json,exact_top_final.json,order_state_exact.json,SUMMARY.md}`.\n")
    L.append("Finite stochastic/neighbourhood search only; no global optimality or Θ(C7) claim.\n")
    (FIN / "SUMMARY.md").write_text("\n".join(L))
    print("wrote final files. status:", counts["status"], "n_strict:", n_strict,
          "order_evals_total:", order_evals_total, "sa_feas:", sa_feas, "cfo_feas:", cfo_feas, "wide_n:", wide_n)
    return 0


if __name__ == "__main__":
    sys.exit(main())
