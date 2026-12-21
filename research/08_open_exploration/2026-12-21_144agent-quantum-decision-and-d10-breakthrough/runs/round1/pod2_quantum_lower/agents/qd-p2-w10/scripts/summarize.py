#!/usr/bin/env python3
"""Summarise qd-p2-w10 search results into outputs/run_tables.json."""
from __future__ import annotations

import json
import os
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")


def jload(name):
    with open(os.path.join(OUT, name)) as fh:
        return json.load(fh)


def main():
    with open(os.path.join(OUT, "results.jsonl")) as fh:
        res = [json.loads(l) for l in fh if l.strip()]
    fv = jload("final_verification.json")
    best = jload("best_by_config.json")
    base_cmp = jload("trivial_baseline_comparison.json")
    adam = [r for r in res if r["kind"] == "adam"]
    lbfgsb = [r for r in res if r["kind"] == "lbfgsb"]
    base = [r for r in res if r["kind"] == "analytic_baseline"]

    def rec_brief(r):
        return {"tag": r["tag"], "K": r["K"], "real": r["real"],
                "objective": r.get("objective"), "family": r.get("family"),
                "Fo": r["metrics"]["Fo"], "R": r["metrics"]["R"],
                "residual_metric": r["metrics"]["residual_metric"],
                "cross_product_fro_max": r["metrics"]["cross_product_fro_max"],
                "sum_residual": r["metrics"]["sum_residual"],
                "min_eig_rho": r["metrics"]["min_eig_rho"],
                "min_eig_beta": r["metrics"]["min_eig_beta"]}

    # per-K best final residual and best final Fo across all objective kinds
    per_K = {}
    for K in range(1, 10):
        rows = [r for r in res if r["K"] == K and r["kind"] in ("adam", "lbfgsb")]
        if not rows:
            continue
        br = min(rows, key=lambda r: r["metrics"]["residual_metric"])
        bf = min(rows, key=lambda r: r["Fo_final"])
        per_K[str(K)] = {
            "best_residual": rec_brief(br),
            "best_Fo": rec_brief(bf),
            "n_runs": len(rows),
        }
    # best by objective kind
    best_Fo_adam = min(adam, key=lambda r: r["metrics"]["Fo"])
    best_Fo_lbfgsb = min(lbfgsb, key=lambda r: r["metrics"]["Fo"]) if lbfgsb else None
    best_res_adam = min(adam, key=lambda r: r["metrics"]["residual_metric"])
    best_res_R = min([r for r in adam if r.get("objective") == "R"],
                     key=lambda r: r["metrics"]["residual_metric"])
    # real vs complex
    rvc = {}
    for lab, boolv in (("complex", False), ("real", True)):
        rows = [r for r in res if r["kind"] in ("adam", "lbfgsb") and r["real"] == boolv]
        rows_R = [r for r in rows if r.get("objective") == "R"]
        rvc[lab] = {
            "n_runs": len(rows),
            "best_residual_all": rec_brief(min(rows, key=lambda r: r["metrics"]["residual_metric"])),
            "best_residual_R": rec_brief(min(rows_R, key=lambda r: r["metrics"]["residual_metric"])) if rows_R else None,
            "best_Fo": rec_brief(min(rows, key=lambda r: r["metrics"]["Fo"])),
        }
    # prior d=3..8 embeddings: initial metrics and best final
    prior_rows = {}
    for rr in range(3, 9):
        cand = [r for r in res if r["family"] == "prior" and r["prior_r"] == rr
                and r["K"] == 9 and not r["real"]]
        if cand:
            prior_rows[str(rr)] = {
                "init_Fo": cand[0]["Fo_init"], "init_R": cand[0]["R_init"],
                "init_residual": cand[0]["residual_init"],
                "best_final_residual": min(r["metrics"]["residual_metric"] for r in cand),
                "best_final_Fo": min(r["metrics"]["Fo"] for r in cand),
                "n_runs": len(cand)}
    # verified search-optimised best (exclude analytic trivial baseline duplicates)
    search_recs = [r for r in fv["all_records"] if "trivial" not in r["tag"]]
    top_search_res = min(search_recs, key=lambda r: r["residual_metric"])
    top_search_Fo = min(search_recs, key=lambda r: r["Fo"])
    out = {
        "n_results_records": len(res),
        "n_adam": len(adam), "n_lbfgsb": len(lbfgsb), "n_baseline": len(base),
        "groups": dict(Counter(r["group"] for r in res)),
        "objectives": dict(Counter(r.get("objective") for r in res)),
        "n_verified_npz": fv["n_records"],
        "n_feasible_numeric_1e-12": fv["n_feasible_numeric_1e-12"],
        "verified_best_residual": fv["best_residual"],
        "verified_best_Fo": fv["best_Fo"],
        "verified_best_search_residual": top_search_res,
        "verified_best_search_Fo": top_search_Fo,
        "best_Fo_adam": rec_brief(best_Fo_adam),
        "best_Fo_lbfgsb": rec_brief(best_Fo_lbfgsb) if best_Fo_lbfgsb else None,
        "best_res_adam": rec_brief(best_res_adam),
        "best_res_R_objective": rec_brief(best_res_R),
        "per_K": per_K,
        "real_vs_complex": rvc,
        "prior_embeddings_K9_complex": prior_rows,
        "trivial_comparison_rows": base_cmp["rows"],
        "best_by_config_overall_Fo": best.get("overall_Fo"),
        "best_by_config_overall_residual": best.get("overall_residual"),
    }
    with open(os.path.join(OUT, "run_tables.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("best residual verified:", fv["best_residual"]["residual_metric"],
          fv["best_residual"]["tag"])
    print("best search non-trivial residual:", top_search_res["residual_metric"],
          top_search_res["tag"])
    print("best Fo verified:", fv["best_Fo"]["Fo"], fv["best_Fo"]["tag"])
    print("best Fo lbfgsb:", out["best_Fo_lbfgsb"])
    print("real_vs_complex:", {k: (v["best_residual_all"]["residual_metric"],
                                    v["best_Fo"]["Fo"]) for k, v in rvc.items()})
    print("prior embeddings init res:",
          {k: v["init_residual"] for k, v in prior_rows.items()})


if __name__ == "__main__":
    main()
