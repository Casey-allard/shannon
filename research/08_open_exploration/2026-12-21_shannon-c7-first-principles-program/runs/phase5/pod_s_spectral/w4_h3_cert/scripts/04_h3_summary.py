#!/usr/bin/env python3
"""Phase 5 / w4: compact summary of H3 lower-bound certificates."""
import json, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
O = ROOT / "outputs"
q = json.loads((O / "01_q21_and_C_bounds.json").read_text())
cand = json.loads((O / "02_candidate_alpha_squares.json").read_text())
pairs = json.loads((O / "03_pair_search.json").read_text())

rows = []
for name, r in cand["graphs"].items():
    rows.append({"graph": name, "n": r["n"], "alpha": r["alpha_G"]["value"],
                 "alpha2": r["alpha_G2"]["value"], "theta": r["theta_G"].get("value"),
                 "rho2_upper_used": r["rho2_upper_used"], "rho2_label": r["rho2_upper_label"],
                 "C_lower": r["C_lower_bound"]})
best_single = max([(r["C_lower"], r["graph"]) for r in rows if r["C_lower"] is not None], default=None)
pair_rows = [{"pair": k, "alpha_product": v["alpha_product"]["value"], "ratio_lower": v["ratio_lower"],
              "rho_label_G": v["rho_label_G"], "rho_label_H": v["rho_label_H"]}
             for k, v in pairs["pairs"].items() if v["ratio_lower"] is not None]
pair_rows.sort(key=lambda r: -r["ratio_lower"])
summary = {
  "worker": "c7-pod-s/c7-s-w4", "phase": 5, "task": "task-74",
  "q2_21set": {"independent": q["independent"], "pairs_checked": q["pairs_checked"], "conflicts": q["conflicts"]},
  "best_C_lower": {
    "from_Q_squared_with_recorded_rho2Q_upper_4.00657": q["C_bounds"]["w1_dual_round_4.00657"],
    "from_Q_squared_with_w1_D1e6_bound": q["C_bounds"]["w1_dual_round_1e6"],
    "conditional_if_rho2Q_le_4": q["conditional_exact4"],
    "from_Q_cubed": q["Q3_bound"]["w1_dual_round_1e6"],
    "from_C5_squared": {"C_lower": "5/4", "decimal": 1.25},
    "from_C7_squared": {"C_lower": "10/9", "decimal": 10.0 / 9.0},
  },
  "threshold_comparison": q["comparison_to_thresholds"],
  "candidate_table": rows,
  "pair_table": pair_rows,
  "pair_max": pair_rows[0] if pair_rows else None,
  "any_pair_gt_1.3125": any(r["ratio_lower"] > 1.3125 for r in pair_rows),
  "unbounded_family_claims": "No Phase-5 w2/w1 claimed unbounded H3 lower-bound family was present at wrap time; w3 proved only an upper shape rho2(G x H)<=min(|G|/rho2(G),|H|/rho2(H))*... (linear size-dependent, not constant). No unbounded lower-bound family certified here.",
  "conclusion": "H3 constant must satisfy C >= 1.3082015799 (using recorded rho2(Q)<=4.0065661) and C >= 21/16=1.3125 if rho2(Q)=4. This already exceeds theta(Q)/4=1.304188688, killing C<=5/4 and any earlier sufficient theta-separation window below 1.3041887. No pair in our small search beats 1.3125; max pair ratio is C5 x C5 =1.25. H3 remains open; no all-n Theta bound is claimed."
}
(O / "h3_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary["best_C_lower"], indent=2))
print("wrote", O / "h3_summary.json")
