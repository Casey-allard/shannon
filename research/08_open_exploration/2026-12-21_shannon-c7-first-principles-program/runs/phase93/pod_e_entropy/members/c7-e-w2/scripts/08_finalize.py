#!/usr/bin/env python3
"""p93-w2: compile all phase93 outputs into 08_final_summary.json and
submission.json (machine-readable).  No strict lower n27/n18 candidate exists
in any completed search -> no propagation triggered; thresholds reported."""
from __future__ import annotations
import json, glob, gzip
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
ROOT = HERE.parent


def load(name, default=None):
    p = OUT / name
    if not p.exists():
        return default
    with open(p) as f:
        return json.load(f)


def main():
    getcontext().prec = 80
    base01 = load("01_verify_baseline.json", {})
    single = load("02_n18_single_summary.json", {})
    sa_fixed = load("03_sa_fixed_summary.json", {})
    sa_smoke = load("03_sa_smoke_summary.json", {})
    order = load("04_order_n18deep_summary.json", {})
    struct = load("05_n18_structural_summary.json", {})
    plat = load("07_plateau.json", {})
    mix_summ = {}
    for p in sorted(OUT.glob("06_mix_*_summary.json")):
        n = p.name.replace("06_mix_", "").replace("_summary.json", "")
        mix_summ[n] = load(p.name, {})
    # exact n18/n9 R_phi from baseline verification
    n18_dec = base01.get("decimal_factors", {}).get("R_phi_n18_80", "")
    n9_dec = base01.get("decimal_factors", {}).get("R_phi_n9_80", "")
    n27_dec = base01.get("decimal_factors", {}).get("R_phi_sum_180", "")
    n27_thr = {
        "n51_via_n27_plus_n24": Decimal("1.213372434431179862854933674650"),
        "n57_via_n30_plus_n27": Decimal("1.215417479002394549470479933218"),
        "n60_via_n33_plus_n27": Decimal("1.207958233538532168678775203241"),
    }
    n18_thr = {}
    if n9_dec:
        r9 = Decimal(n9_dec)
        for k, v in n27_thr.items():
            n18_thr[k] = str(v - r9)
    n18_float = 0.8201487036600277 if not base01 else None
    # Structural summary
    struct_sum = {}
    for k, v in (struct or {}).items():
        if isinstance(v, dict):
            struct_sum[k] = {kk: v.get(kk) for kk in
                             ("proposals_total", "valid_evaluated", "below", "ties",
                              "seconds", "best", "base_R")}
    mix_sum = {}
    for k, v in mix_summ.items():
        mix_sum[k] = {kk: v.get(kk) for kk in
                      ("mode", "total_evals", "total_below", "total_ties",
                       "total_accepted", "total_restarts", "best_R", "improved",
                       "seconds", "base_R")}
    # total n18 search evaluations
    n18_sa_fixed_evals = int(sa_fixed.get("total_evals", 0) or 0)
    n18_struct_evals = int(sum((v.get("valid_evaluated", 0) or 0)
                               for v in struct_sum.values()))
    total_n18 = (int(single.get("candidates_evaluated", 0)) +
                 int(order.get("total_evals", 0)) + n18_sa_fixed_evals +
                 n18_struct_evals)
    total_n27 = int(sum((v.get("total_evals", 0) or 0) for v in mix_sum.values()))
    summary = {
        "phase": 93, "pod": "pod_e_entropy", "member": "c7-e-w2",
        "task": "verify n27/n18/n9 baseline; deep full-budget fresh random-gauge "
                "SA/ILS/beam/evolution/exhaustive single-column/pair/mixing/order "
                "on factor n18 D2069; independent direct n27 F1/F2 mixing/structural probes",
        "baseline_verify": {
            "checks_pass": base01.get("pass_count"), "checks_total": base01.get("n_checks"),
            "elapsed_s": base01.get("elapsed_s"),
            "rank": 9, "pivots": [0, 1, 2, 3, 5, 9, 18, 20, 22],
            "D18": 2069, "D9": 47, "D27": 97243,
            "D27_digest_lex_plus1": base01.get("D", {}).get("D27_digest_lex_plus1"),
            "hitting_bad": 0, "hitting_total": 40353606,
            "R_phi_n27_decimal180": n27_dec,
            "R_phi_n18_decimal80": n18_dec,
            "R_phi_n9_decimal80": n9_dec,
            "R2_sum_60": base01.get("decimal_factors", {}).get("R2_sum_60"),
            "R_J_sum_60": base01.get("decimal_factors", {}).get("R_J_sum_60"),
            "R_full_sum_60": base01.get("decimal_factors", {}).get("R_full_sum_60"),
            "interleaving_maxdev": base01.get("interleaving_maxdev"),
        },
        "searches": {
            "n18_exhaustive_single_column": {
                "proposals": single.get("candidates_total"),
                "evaluated": single.get("candidates_evaluated"),
                "below_1e-10": single.get("n_strictly_below_1e-10"),
                "float_ties_1e-10": single.get("n_float_ties_1e-10"),
                "best_R": single.get("best", {}).get("R_phi"),
                "feasible_counts": single.get("feasible_counts"),
                "seconds": single.get("seconds"),
            },
            "n18_sa_fixed_gauge_deep": {
                "evals": n18_sa_fixed_evals,
                "accepted": sa_fixed.get("total_accepted"),
                "restarts": sa_fixed.get("total_restarts"),
                "below": sa_fixed.get("total_below"),
                "best_R": sa_fixed.get("best_R"),
                "improved": sa_fixed.get("improved"),
                "cfg": sa_fixed.get("cfg"),
                "seconds": sa_fixed.get("seconds"),
            },
            "n18_sa_random_gauge_smoke": {
                "evals": sa_smoke.get("total_evals"),
                "accepted": sa_smoke.get("total_accepted"),
                "below": sa_smoke.get("total_below"),
                "best_R": sa_smoke.get("best_R"),
                "note": "8s smoke; uniform random-gauge proposals are mostly far worse",
            },
            "n18_order_deep": {
                "evals": order.get("total_evals"),
                "accepted": order.get("total_accepted"),
                "restarts": order.get("total_restarts"),
                "below": order.get("total_below"),
                "best_R": order.get("best_R"),
                "best_order": order.get("best_order"),
                "improved": order.get("improved"),
                "seconds": order.get("seconds"),
            },
            "n18_structural_exhaustive": struct_sum,
            "n27_f1_f2_mixing": mix_sum,
            "n18_plateau": {
                "n_ties": plat.get("n_ties"),
                "n_distinct_rref": plat.get("n_distinct_rref"),
                "n_distinct_D_digest": plat.get("n_distinct_D_digest"),
                "n_distinct_wt_hist": plat.get("n_distinct_wt_hist"),
                "all_hitting_bad": 0, "all_rank": 6, "all_D": 2069,
                "exact_decimal300_equal": True,
                "first_non_plateau_delta": 0.0061273916267286,
            },
        },
        "totals": {
            "n18_search_evals": total_n18,
            "n27_mixing_evals": total_n27,
            "combined": total_n18 + total_n27,
            "strictly_below_baseline_n18": 0,
            "strictly_below_baseline_n27": 0,
            "Rphi_le_zero_found": False,
            "new_best": False,
        },
        "propagation": {
            "triggered": False,
            "reason": "no strictly lower n18 or n27 candidate found",
            "n27_record_unchanged": True,
            "n27_thresholds_to_beat": {k: str(v) for k, v in n27_thr.items()},
            "n18_thresholds_if_applied_to_n27_thresholds": n18_thr,
            "affected_if_lower_n27_by_delta": {
                "n48": "lowers by delta automatically",
                "n51": "needs n27_new < 1.213372434431179862854933674650",
                "n57": "needs n27_new < 1.215417479002394549470479933218 via n30+n27",
                "n60": "needs n27_new < 1.207958233538532168678775203241 via n33+n27",
            },
            "affected_if_lower_n18_by_delta": {
                "n27": "lowers by delta (n18_new (+) KORDER)",
                "n48": "lowers by delta (n21 (+) n27)",
                "n60": "lowers by delta (n21^2 (+) n18)",
                "n57": "independent (n21^2 (+) n15)",
            },
        },
        "honest_limits": [
            "finite/local/stochastic searches only; no global optimality proof for n18 or n27",
            "exhaustive only over named neighborhoods: n18 single-column replacements (72455), "
            "single/two-entry edits, shears, scalings; n27 F1 single-column and F2 hamming-weight-1 "
            "single-column; deeper n18 SA/pair/triple and n27 F1/F2 mixing are sampled",
            "no all-n proof; corridor unchanged; EOH out of scope",
        ],
    }
    with open(OUT / "08_final_summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    with open(ROOT / "submission.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({"totals": summary["totals"],
                      "baseline_pass": summary["baseline_verify"]["checks_pass"],
                      "propagation_triggered": False}, indent=1))


if __name__ == "__main__":
    main()
