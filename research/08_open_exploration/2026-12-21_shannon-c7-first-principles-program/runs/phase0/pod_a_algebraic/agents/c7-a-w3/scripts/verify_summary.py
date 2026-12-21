#!/usr/bin/env python3
"""Re-read the four output JSONs and assert the headline numbers.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_summary.py
"""
from __future__ import annotations
import json, math
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "outputs"


def main() -> None:
    checks = []
    qv = json.loads((OUT / "q_valuation_translate.json").read_text())
    s = qv["summary"]
    assert s["C7_d1_min"] == 5 and s["C5_d1_min"] == 3
    assert s["C7_d2_product_rank"] == 25 and s["C5_d2_product_rank"] == 9
    assert s["C7_d3_product_rank"] == 125
    assert s["C7_d1_hist"] == {"5": 1, "6": 6, "7": 42}
    assert s["C5_d1_hist"] == {"3": 1, "4": 4, "5": 20}
    for key in ["C5_d2", "C7_d2", "C7_d3"]:
        wtest = qv[key]["Q_valuation_weight_tests"]
        assert all(w["all_ge_floor"] for w in wtest)
        assert qv[key]["product_attains_floor"]
    checks += ["W3-C1/C2/C3 output checks PASS"]

    hv = json.loads((OUT / "hypergraph_conflict_valuations.json").read_text())
    assert hv["alpha_exact"]["C5"] == 2 and hv["alpha_exact"]["C7"] == 3
    assert hv["alpha_exact"]["C5^2"] == 5
    assert hv["alpha_exact"]["G27"] == 6 and hv["alpha_exact"]["G27_omega"] == 3
    code = hv["C7sq_size10_code"]
    assert code["size"] == 10 and code["independent"]
    fcc = hv["fractional_clique_cover"]
    assert abs(fcc["C5"]["fractional_clique_cover"] - 2.5) < 1e-9
    assert abs(fcc["C7"]["fractional_clique_cover"] - 3.5) < 1e-9
    assert abs(fcc["C5^2"]["fractional_clique_cover"] - 6.25) < 1e-9
    assert abs(fcc["C7^2"]["fractional_clique_cover"] - 12.25) < 1e-9
    assert abs(fcc["G27"]["fractional_clique_cover"] - 9.0) < 1e-9
    aw = hv["alpha_weighted_cover"]
    assert abs(aw["C5"]["kappa_alpha_cover"] - 2.0) < 1e-9
    assert abs(aw["C7"]["kappa_alpha_cover"] - 3.0) < 1e-9
    assert hv["summary"]["non_submultiplicativity_of_kappa_C7"]["violation"]
    checks += ["W3-C4/C5 output checks PASS"]

    gw = json.loads((OUT / "gowers_analytic_screen.json").read_text())
    dl = gw["delsarte_U2_LP"]
    v5 = math.sqrt(5.0)
    v7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    assert abs(dl["C5"]["delsarte_bound_alpha"] - v5) < 1e-12
    assert abs(dl["C7"]["delsarte_bound_alpha"] - v7) < 1e-12
    assert abs(dl["C5^2"]["delsarte_bound_alpha"] - 5.0) < 1e-9
    assert abs(dl["C7^2"]["delsarte_bound_alpha"] - v7 * v7) < 1e-9
    g = gw["gowers_stats"]
    assert g["C7"]["n_ordered_3AP"] > 0 and g["C5^2"]["n_ordered_3AP"] == 25
    assert g["C5^2"]["n_ordered_3AP"] > g["C5^2"]["random_n_ordered_3AP"]
    ar = gw["analytic_rank_closed_clique_C5_exact"]
    assert abs(ar["AR_I1"] - (-math.log(1 - (1 - 1 / 5) ** 2) / math.log(5))) < 1e-12
    assert ar["lovett_ratio_AR_over_AR_I1"] > 2.0
    ar7 = gw["analytic_rank_closed_clique_C7_sample"]
    assert ar7["AR_T1_est"] > 3.0 and ar7["status"].startswith("numerical")
    checks += ["W3-C6 output checks PASS"]

    tv = json.loads((OUT / "tropical_valuation_rank.json").read_text())
    assert tv["closed_0inf"]["C5"]["tropical_rank"] == 3
    assert tv["closed_0inf"]["C7"]["tropical_rank"] == 5
    assert tv["weighted_search"]["C5"]["best_tropical_rank"] >= 3
    assert tv["weighted_search"]["C7"]["best_tropical_rank"] >= 5
    assert tv["submultiplicativity_random_small"]["violation_found"] is False
    checks += ["W3-C7 output checks PASS"]

    lines = ["ALL OUTPUT ASSERTIONS PASS"] + checks
    txt = "\n".join(lines) + "\n"
    (OUT / "verify_summary.log").write_text(txt)
    print(txt, end="")


if __name__ == "__main__":
    main()
