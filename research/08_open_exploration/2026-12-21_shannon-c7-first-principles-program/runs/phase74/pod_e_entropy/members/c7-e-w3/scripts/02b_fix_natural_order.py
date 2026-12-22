#!/usr/bin/env python3
"""Repair the 'previous natural order' fields of outputs/02_guidance.json.

The ordered baseline is already reordered, so its identity order is the record
order.  The Phase-73 natural-order value of the same physical code is the trie
on D_brief with the inverse permutation q=[0,3,1,2,5,4,6,...,20].  This script
recomputes r_nat at q from the baseline D and updates the affected fields and
the associated check.  All other guidance fields are untouched (and 02's source
has been patched so a full rerun reproduces them).
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L
import baseline74 as B
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
p = os.path.join(OUT, "02_guidance.json")
with open(p) as fh:
    g = json.load(fh)
K = B.K_BRIEF
D = L.mitm_D(K)
q = [0, 3, 1, 2, 5, 4] + list(range(6, 21))
r_ord = L.trie_float(D)
r_nat = L.trie_float(D, order=q)
base_float = float(r_ord["R_phi"])
ephi_delta = [float(r_ord["Ephi_levels"][i] - r_nat["Ephi_levels"][i]) for i in range(21)]
sum_ok = abs(sum(ephi_delta) - (base_float - float(r_nat["R_phi"]))) < 1e-11
ok_prev = abs(float(r_nat["R_phi"]) - 0.9694505041325909) < 1e-11
g["fragility_and_trie"]["Ephi_levels_natural"] = [float(x) for x in r_nat["Ephi_levels"]]
g["fragility_and_trie"]["Ephi_delta_ordered_minus_natural_per_level"] = ephi_delta
g["fragility_and_trie"]["previous_natural_order_on_brief_coordinates"] = q
g["fragility_and_trie"]["previous_natural_R_phi_float"] = float(r_nat["R_phi"])
g["order_landscape"]["natural_order_R_phi_float"] = float(r_nat["R_phi"])
g["order_landscape"]["previous_natural_order_on_brief_coordinates"] = q
g["order_landscape"]["previous_natural_R_phi_note"] = (
    "trie(D_brief, order=[0,3,1,2,5,4,6..20]) == Phase-73 natural-order trie value "
    "0.9694505041325693...")
for c in g["checks"]:
    if c["check"] == "ordered_vs_natural_level_Ephi_deltas_sum_to_Rphi_delta":
        c["ok"] = bool(sum_ok)
        c["detail"] = {"sum": sum(ephi_delta), "Rphi_delta": base_float - float(r_nat["R_phi"])}
g["checks"].append({"check": "previous_natural_order_R_phi_matches_phase73_float",
                    "ok": bool(ok_prev),
                    "detail": {"r_nat_float": float(r_nat["R_phi"]),
                               "phase73_float": 0.9694505041325909,
                               "order_q": q}})
g["n_checks"] = len(g["checks"])
g["all_checks_ok"] = all(c["ok"] for c in g["checks"])
g["natural_order_repair"] = {
    "description": ("02's first run compared identity with identity; the ordered "
                    "baseline identity IS the record order. The previous Phase-73 "
                    "natural order on the brief coordinates is q=inv([0,2,3,1,5,4,6..])."),
    "q": q, "R_phi_q_float": float(r_nat["R_phi"]),
    "R_phi_ordered_float": base_float,
    "Ephi_delta_per_level": ephi_delta,
    "sum_Ephi_delta": sum(ephi_delta),
    "R_phi_delta": base_float - float(r_nat["R_phi"]),
    "sum_check_ok": bool(sum_ok),
}
with open(p, "w") as fh:
    json.dump(g, fh, indent=1)
print("q", q, "R_phi_nat", r_nat["R_phi"], "ordered", base_float,
      "sum_delta", sum(ephi_delta), "sum_ok", sum_ok, "prev_ok", ok_prev,
      "n_checks", g["n_checks"], "all_ok", g["all_checks_ok"])
