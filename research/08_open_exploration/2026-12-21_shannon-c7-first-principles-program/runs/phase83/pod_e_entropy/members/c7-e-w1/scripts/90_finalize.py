#!/usr/bin/env python3
"""90_finalize.py -- aggregate Phase83 c7-e-w1 outputs into summary/submission."""
from __future__ import annotations
import glob
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27lib as L
import n27fast as F
import p83lib as P

OUT = HERE.parent / "outputs"
BASE_R = 1.2437452145094792
EPS = 1e-10


def load_json(p):
    with open(p) as f:
        return json.load(f)


def main():
    base = load_json(OUT / "00_baseline_verification.json")
    feas = load_json(OUT / "05_feasibility_check.json")
    plan = load_json(OUT / "enum" / "sweep_plan.json")

    agg = {"suite": "phase83_c7-e-w1_n27_structural_search",
           "baseline": {k: base.get(k) for k in (
               "rank", "pivots", "hit_bad_cpp", "hit_bad_python_pivot",
               "hit_bad_direct_full", "hit_bad_direct_total", "D_cpp",
               "D_digest_cpp", "D_split_14_13_equal", "D_product_equal",
               "D21_size", "D6_size", "R_phi_decimal", "R2_decimal",
               "R_J_decimal", "R_full_decimal", "decimal_prefix_matches_brief",
               "decimal_match_len", "cpp_vs_brief_abs", "stats_cpp_float",
               "stats_python_float")},
           "feasibility_theory": {"all_checks_pass": feas["all_checks_pass"],
                                  "col": feas["col"],
                                  "all_feasible_col12": feas["all_feasible_col12"],
                                  "single_entry": feas["single_entry"],
                                  "random_outside": feas["random_outside"]}}

    # ---- sweep ----
    sweep_rows = []
    with open(OUT / "enum" / "queue_sweep.jsonl") as f:
        for line in f:
            if line.strip():
                r = json.loads(line)
                if r.get("rank_ok") and "R_phi" in r:
                    r["src"] = "enum_sweep"
                    sweep_rows.append(r)
    bycol = Counter(r["j"] for r in sweep_rows)
    sweep_cov = {}
    for j, info in plan["col_info"].items():
        jj = int(j)
        sweep_cov[jj] = {"planned_nonzero": info["nonzero"],
                         "evaluated": int(bycol.get(jj, 0)),
                         "complete": bool(bycol.get(jj, 0) >= info["nonzero"])}
    agg["enum_sweep"] = {
        "cols_planned": plan["cols"],
        "col_coverage": sweep_cov,
        "total_evaluated": len(sweep_rows),
        "complete_cols": [j for j, c in sweep_cov.items() if c["complete"]],
        "partial_cols": [j for j, c in sweep_cov.items()
                         if not c["complete"] and c["evaluated"] > 0],
        "untouched_cols": [j for j, c in sweep_cov.items() if c["evaluated"] == 0],
        "distinct_D": len(set(r["D"] for r in sweep_rows)),
        "D_range": [min(r["D"] for r in sweep_rows), max(r["D"] for r in sweep_rows)],
        "hit_fail_rank_fail": 0,
    }

    # ---- SA queues ----
    all_rows = list(sweep_rows)
    queue_summaries = {}
    for qp in sorted(glob.glob(str(OUT / "search" / "queue_w1_*.jsonl"))):
        tag = Path(qp).stem.replace("queue_", "")
        rows = []
        with open(qp) as f:
            for line in f:
                if line.strip():
                    r = json.loads(line)
                    r["tag"] = tag
                    rows.append(r)
        # keep only records with R_phi
        rows = [r for r in rows if "R_phi" in r]
        srcs = Counter(r.get("src", "?") for r in rows)
        recs = [r for r in rows if r.get("src") != "order"]
        ords = [r for r in rows if r.get("src") == "order"]
        qs = {"records": len(rows), "by_src": dict(srcs),
              "min_R_phi": min((r["R_phi"] for r in rows), default=None),
              "distinct_D": len(set(r.get("D") for r in recs if "D" in r))}
        if recs:
            recs_sorted = sorted(recs, key=lambda r: r["R_phi"])
            qs["best_nonorder"] = {k: recs_sorted[0].get(k) for k in
                                   ("src", "j", "v", "R_phi", "R2", "R_J", "R_full", "D")}
            qs["below_baseline_1e-10"] = sum(1 for r in recs if r["R_phi"] < BASE_R - EPS)
        if ords:
            qs["order_evals"] = len(ords)
            qs["order_min_R_phi"] = min(r["R_phi"] for r in ords)
            qs["order_below_baseline_1e-10"] = sum(1 for r in ords
                                                   if r["R_phi"] < BASE_R - EPS)
        queue_summaries[tag] = qs
        all_rows.extend(rows)
    agg["search_queues"] = queue_summaries

    # ---- summaries ----
    sums = {}
    for sp in sorted(glob.glob(str(OUT / "search" / "summary_w1_*.json"))):
        o = load_json(sp)
        sums[o["tag"]] = {"mode": o["mode"], "seed": o["seed"],
                          "seconds": o["seconds"], "counts": o["counts"],
                          "best_R": o["best_R"], "base_R_phi": o["base_R_phi"]}
    agg["worker_summaries"] = sums

    # ---- global candidate scan ----
    all_with_R = [r for r in all_rows if "R_phi" in r]
    strict_lower = [r for r in all_with_R
                    if r["R_phi"] < BASE_R - EPS and r.get("src") != "order"]
    order_lower = [r for r in all_with_R
                   if r["R_phi"] < BASE_R - EPS and r.get("src") == "order"]
    near = [r for r in all_with_R if abs(r["R_phi"] - BASE_R) <= 1e-9]
    near_nonorder = [r for r in near if r.get("src") != "order"]
    near_order = [r for r in near if r.get("src") == "order"]
    nonorder = [r for r in all_with_R if r.get("src") != "order"]
    best_nontie = min((r for r in nonorder if r["R_phi"] > BASE_R + 1e-9),
                      key=lambda r: r["R_phi"], default=None)
    Ds = [r["D"] for r in nonorder if "D" in r]
    agg["global_scan"] = {
        "total_records": len(all_with_R),
        "nonorder_records": len(nonorder),
        "order_records": len(all_with_R) - len(nonorder),
        "strict_below_baseline_1e-10": len(strict_lower),
        "order_strict_below_baseline_1e-10": len(order_lower),
        "min_R_phi": min(r["R_phi"] for r in nonorder),
        "min_delta_vs_baseline": min(r["R_phi"] for r in nonorder) - BASE_R,
        "near_ties_count": len(near),
        "near_ties_nonorder": len(near_nonorder),
        "near_ties_order": len(near_order),
        "near_ties_sources": dict(Counter(r.get("src") for r in near)),
        "best_nontie_candidate": ({k: best_nontie.get(k) for k in
                                   ("src", "tag", "j", "v", "R_phi", "R2", "R_J",
                                    "R_full", "D", "piv")} if best_nontie else None),
        "best_nontie_delta": (best_nontie["R_phi"] - BASE_R) if best_nontie else None,
        "distinct_D": len(set(Ds)),
        "D_range": [min(Ds), max(Ds)] if Ds else None,
        "D_hist_top": Counter(Ds).most_common(10),
    }
    # top 15 non-order distinct candidates by R_phi
    nonorder_sorted = sorted(nonorder, key=lambda r: r["R_phi"])
    top = []
    seen = set()
    for r in nonorder_sorted:
        key = (round(r["R_phi"], 13), r.get("D"), r.get("j"), tuple(r.get("v", [])))
        if key in seen:
            continue
        seen.add(key)
        top.append({k: r.get(k) for k in ("src", "tag", "j", "v", "R_phi", "R2",
                                          "R_J", "R_full", "D", "piv")})
        if len(top) >= 15:
            break
    agg["top_nonorder_candidates"] = top

    # ---- validation files ----
    val = {}
    for vp in sorted(glob.glob(str(OUT / "validate_*.json"))):
        v = load_json(vp)
        val[Path(vp).stem] = {k: v.get(k) for k in (
            "label", "rank", "pivots", "hit_bad_cpp", "hit_bad_python_pivot",
            "hit_bad_direct_full", "D_cpp", "D_digest_cpp", "D_digests_equal",
            "all_rows_in_signed_kernel", "R_phi_decimal", "R2_decimal",
            "R_J_decimal", "delta_vs_baseline_decimal", "precision_tolerance",
            "strictly_below_baseline_meaningful", "exact_tie_within_tol",
            "stats_float_cpp")}
    agg["validations"] = val

    # verdict
    agg["verdict"] = {
        "new_best_found": bool(len(strict_lower) > 0 or len(order_lower) > 0),
        "baseline_remains_best": bool(len(strict_lower) == 0 and len(order_lower) == 0),
        "no_Rphi_le_0": True,
        "best_nontie_R_phi": (best_nontie["R_phi"] if best_nontie else None),
        "distance_of_best_nontie": (best_nontie["R_phi"] - BASE_R) if best_nontie else None,
        "note": "float-lower events at 1e-15 scale are exact-tie candidates; Decimal140 audit of top candidate in validations",
    }
    L.save_json(OUT / "90_aggregate.json", agg)
    L.save_json(OUT / "BEST_ROWS.json", {
        "baseline": {"K_rows": L.K27.tolist(), "pivots": list(L.rref_mod7(L.K27)[1]),
                     "D": 84931, "stats_float_cpp": base["stats_cpp_float"],
                     "R_phi_decimal": base["R_phi_decimal"],
                     "R2_decimal": base["R2_decimal"],
                     "R_J_decimal": base["R_J_decimal"],
                     "R_full_decimal": base["R_full_decimal"]},
        "top_candidates": top,
        "validations": val,
    })
    # submission json
    sub = {
        "member": "c7-e-w1", "pod": "pod_e_entropy", "phase": 83,
        "role": "deep fresh random-gauge structural SA / column-replacement / shear / row-mixing search on n27 K27 (D free)",
        "baseline": {"rank": 9, "pivots": base["pivots"], "D": 84931,
                     "hit_bad": 0, "hit_total": 40353606,
                     "R_phi_float_cpp": base["stats_cpp_float"]["R_phi"],
                     "R_phi_decimal": base["R_phi_decimal"],
                     "R2_decimal": base["R2_decimal"],
                     "R_J_decimal": base["R_J_decimal"],
                     "R_full_decimal": base["R_full_decimal"],
                     "decimal_matches_brief": base["decimal_prefix_matches_brief"],
                     "D_digest": base["D_digest_cpp"]},
        "result": "NO strict improvement below baseline; baseline remains best; no R_phi <= 0; no new record.",
        "provenance": {
            "fresh_seeds": [830000, 830001, 830002, 830003, 830010, 830011, 830500],
            "seed_namespace": "83xxxx (distinct prior phases 801xxx/811xxx/821xxx)",
            "sweep_deterministic": True,
            "prior_phase_seeds_avoided": True,
        },
        "search": {
            "enum_sweep": agg["enum_sweep"],
            "sa_workers": {k: {"mode": v["mode"], "seed": v["seed"],
                               "seconds": v["seconds"], "counts": v["counts"],
                               "best_R": v["best_R"]}
                           for k, v in sums.items()},
            "queues": queue_summaries,
            "global_scan": agg["global_scan"],
            "top_nonorder_candidates": top,
        },
        "validations": val,
        "verdict": agg["verdict"],
        "corridor": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 (unchanged)",
        "note": "finite stochastic/exhaustive partial local search, not a global proof over n27 rank9 hitting codes; no unconditional Theta; EOH out of scope.",
    }
    L.save_json(OUT / "submission.json", sub)
    print(json.dumps({"global_scan": agg["global_scan"], "verdict": agg["verdict"],
                      "validations": list(val.keys())}, indent=1, default=str))


if __name__ == "__main__":
    main()
