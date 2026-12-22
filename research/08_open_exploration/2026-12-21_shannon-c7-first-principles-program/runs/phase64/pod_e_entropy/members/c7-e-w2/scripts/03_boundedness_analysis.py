#!/usr/bin/env python3
"""Summarise boundedness / adversarial / TRMI-bridge analysis from
outputs/iq_catalog.json and outputs/coset_q_adversarial.json."""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
MEM = HERE.parents[1]
OUT = MEM / "outputs"
with open(OUT / "iq_catalog.json", "r") as f:
    cat = json.load(f)
with open(OUT / "coset_q_adversarial.json", "r") as f:
    cos = json.load(f)

rows = cat["rows"]
s = cat["summary"]
ratios = np.array([r["ratios"]["Iq_over_Rphi"] for r in rows])
Rphis = np.array([r["R_phi"] for r in rows])
ns = np.array([r["n"] for r in rows])
Iqs = np.array([r["I_q"] for r in rows])

# small-Rphi vs large-Rphi adversarial groups
small = [r for r in rows if r["R_phi"] <= 0.56]
large = [r for r in rows if r["R_phi"] >= 1.11]
group = {
    "small_Rphi_le_0.56": {
        "count": len(small),
        "names": [r["name"] for r in small],
        "Rphi_range": [min(r["R_phi"] for r in small), max(r["R_phi"] for r in small)],
        "ratio_min": min(r["ratios"]["Iq_over_Rphi"] for r in small),
        "ratio_max": max(r["ratios"]["Iq_over_Rphi"] for r in small),
        "worst": max(small, key=lambda r: r["ratios"]["Iq_over_Rphi"])["name"],
    },
    "large_Rphi_ge_1.11": {
        "count": len(large),
        "names": [r["name"] for r in large],
        "Rphi_range": [min(r["R_phi"] for r in large), max(r["R_phi"] for r in large)],
        "ratio_min": min(r["ratios"]["Iq_over_Rphi"] for r in large),
        "ratio_max": max(r["ratios"]["Iq_over_Rphi"] for r in large),
        "worst": max(large, key=lambda r: r["ratios"]["Iq_over_Rphi"])["name"],
    },
}

max_by_n = {}
for r in rows:
    n = r["n"]
    cur = max_by_n.get(n)
    if cur is None or r["ratios"]["Iq_over_Rphi"] > cur["Iq_over_Rphi"]:
        max_by_n[n] = {"name": r["name"], "Iq_over_Rphi": r["ratios"]["Iq_over_Rphi"],
                       "R_phi": r["R_phi"], "I_q": r["I_q"]}
min_by_n = {}
for r in rows:
    n = r["n"]
    cur = min_by_n.get(n)
    if cur is None or r["ratios"]["Iq_over_Rphi"] < cur["Iq_over_Rphi"]:
        min_by_n[n] = {"name": r["name"], "Iq_over_Rphi": r["ratios"]["Iq_over_Rphi"],
                       "R_phi": r["R_phi"], "I_q": r["I_q"]}

C_candidate = 22.0
C_min_obs = float(ratios.max())
bounds = {
    "C_candidate": C_candidate,
    "max_observed_Iq_over_Rphi": C_min_obs,
    "margin_to_C22": C_candidate - C_min_obs,
    "all_26_crystals_below_C22": bool(np.all(ratios < C_candidate)),
    "all_26_crystals_below_21.5": bool(np.all(ratios < 21.5)),
    "ratio_min": float(ratios.min()),
    "ratio_max": float(ratios.max()),
    "ratio_range": float(ratios.max() - ratios.min()),
    "ratio_n24_max_minus_n3": float(max_by_n[24]["Iq_over_Rphi"] - max_by_n[3]["Iq_over_Rphi"]),
    "Rphi_over_n_min": float(min(r["ratios"]["Rphi_over_n"] for r in rows)),
    "Rphi_over_n_max": float(max(r["ratios"]["Rphi_over_n"] for r in rows)),
    "Iq_over_n_min": float(min(r["ratios"]["Iq_over_n"] for r in rows)),
    "Iq_over_n_max": float(max(r["ratios"]["Iq_over_n"] for r in rows)),
    "HL_over_Rphi_min": float(min(r["ratios"]["HL_over_Rphi"] for r in rows)),
    "HL_over_Rphi_max": float(max(r["ratios"]["HL_over_Rphi"] for r in rows)),
    "max_by_n": {str(k): max_by_n[k] for k in sorted(max_by_n)},
    "min_by_n": {str(k): min_by_n[k] for k in sorted(min_by_n)},
    "fits": s["fits"],
    "small_vs_large_Rphi_groups": group,
}

# coset-q adversarial summary
cos_sum = {
    "two_coset_mixtures": {
        "count": cos["two_coset_mixtures"]["count"],
        "exact": True,
        "max_abs_delta_vs_phase48_saved": cos["two_coset_mixtures"]["max_abs_delta_vs_phase48_w1"],
        "Iq_over_Rphi_min": cos["two_coset_mixtures"]["Iq_over_Rphi_min"],
        "Iq_over_Rphi_max": cos["two_coset_mixtures"]["Iq_over_Rphi_max"],
        "R_phi_range": [cos["two_coset_mixtures"]["R_phi_min"], cos["two_coset_mixtures"]["R_phi_max"]],
    },
    "sparse_k3_random": {
        "count": cos["sparse_random_k3"]["count"],
        "exact": True,
        "max_abs_delta_vs_phase48_saved": cos["sparse_random_k3"]["max_abs_Rphi_delta"],
        "Iq_over_Rphi_min": cos["sparse_random_k3"]["Iq_over_Rphi_min"],
        "Iq_over_Rphi_max": cos["sparse_random_k3"]["Iq_over_Rphi_max"],
        "R_phi_min": cos["sparse_random_k3"]["R_phi_min"],
    },
    "dense_phase48_w4": {
        "exact": False,
        "method": "rigorous upper bound I_q <= H(p_q) = 6 ln 7 + H(q), R_phi saved from Phase 48 w4",
        "max_Iq_over_Rphi_upper_bound": cos["dense_phase48_w4"]["max_Iq_over_Rphi_upper_bound"],
        "min_R_phi_saved": cos["dense_phase48_w4"]["min_R_phi_saved"],
    },
    "all_nonvertex_below_crystal_max": cos["summary"]["all_nonvertex_below_crystal_max"],
}

# Phase-14 full-uniform K=0 sanity row (not a listed crystal; rank 0):
# R_phi=2.21979867, target=.92930918, EH=3.16925396 (n=3 uniform).
ln7 = math.log(7.0)
theta = 7.0 / (1.0 + 2.0 / (2.0 * math.cos(math.pi / 7.0)))
Iq_unif3 = 3 * math.log(theta) - 0.92930918
sanity = {
    "n3_uniform_K0_phase14": {
        "R_phi": 2.21979867, "target": 0.92930918, "EH": 3.16925396,
        "I_q": Iq_unif3, "Iq_over_Rphi": Iq_unif3 / 2.21979867,
        "note": "trivial rank-0 full-cube crystal; far below worst ratio",
    }
}

theory = {
    "definitions": {
        "u1": "1/(2 cos(pi/7))",
        "theta": "7/(1+2u1)",
        "Delta": "(H(p)+ln m_n(s))/n",
        "Lambda": "E_q[a]/n",
        "I_q": "2H(p)-H(q) for q(x,y)=p_x p_y W_s(x,y)/m_n(s); equals mutual information I(X;Y) when q marginals equal p",
        "TRMI(beta)": "n Delta_n(s;p) >= beta I_q(s;p) for all n,s,global minimizers",
        "R_phi": "sum_i E[phi(C_i)] - target, target = Ea ln(1/u1) at u1",
        "HminusL": "sum_i E[H(q_i)] - target = ln Z at u1",
    },
    "proved_on_u1_linear_codes": [
        "uniform p on H=K^perp with K hitting is an exact u1 global minimizer; m_n(u1)=theta^{-n}",
        "n Delta = H(p)+ln m = (n-rank)ln7 - n ln theta = ln Z = HminusL",
        "I_q = (n-rank)ln7 - H(P_D) = n ln theta - target = 2H(p)-H(q_joint)",
        "R_phi <= HminusL = n Delta because phi(C_i) <= H(q_i) pointwise",
        "hence [I_q <= C R_phi for this crystal family] => n Delta >= R_phi >= I_q/C => TRMI(1/C) on the family",
        "if additionally such beta-uniform inequality held for all s in [u1,3/5] and all global minimizers, Phase-7 conditional theorem gives Theta(C7) <= theta exp(-int x_beta(s) ds/s) < theta",
    ],
    "not_proved": [
        "I_q <= C R_phi with a dimension-free C for all n, all s in the window, or all global minimizers is NOT proved; it was checked only on 26 finite u1 crystals + Phase-48 coset-q points",
        "positivity R_phi>0 alone does NOT imply I_q <= C R_phi: positivity permits R_phi/I_q -> 0 (then beta -> 0 and no strict Theta bound); one needs a quantitative lower bound R_phi >= I_q/C ~ c n",
        "even the empirical bounded ratio at u1 crystals would only establish the u1 endpoint inequality, not the all-s TRMI needed for the Phase-7 conditional improvement",
        "R_phi positivity itself remains unproved uniformly; no all-n proof here",
    ],
    "heuristic": "The catalog ratio I_q/R_phi stays in [17.71, 21.50] across n=3..24; a dimension-free C≈21.5-22 survives all known crystals and adversarial q variations. This is finite evidence for a possible uniform inequality, not a proof.",
    "empirical_C_if_true": {
        "max_ratio": C_min_obs,
        "candidate_C": 22.0,
        "implied_beta_at_u1": 1.0 / C_candidate,
        "observed_min_nDelta_over_Iq": float(min(r["HminusL"] / r["I_q"] for r in rows)),
        "observed_min_Rphi_over_Iq": float(min(r["R_phi"] / r["I_q"] for r in rows)),
    },
}

out = {
    "program": "Shannon C7 first-principles program", "phase": 64, "member": "c7-e-w2",
    "boundedness": bounds,
    "coset_q_adversarial": cos_sum,
    "sanity": sanity,
    "theory_bridge": theory,
    "verdict": {
        "dimension_free_boundedness": "no empirical violation; observed ratio finite and flat-ish, max 21.4968 at D153/D153^2; not a proof and no monotone divergence in n3..n24",
        "small_Rphi_adversarial": "n3 (.152490663, ratio 20.642) and n9 C1 (.429682791, ratio 21.143) do not exceed D153 ratio 21.4968; smallest positive Rphi is not an outlier",
        "n24_vs_small": "n24 D153^2 Rphi 1.118177 has ratio 21.4968 (tie with its D153 factor); n24 alternatives ratios 20.728-21.249; no growth beyond ~21.5",
        "can_positivity_imply_weak_TRMI": "only with an extra dimension-free inequality I_q<=C R_phi (or equivalent quantitative R_phi>=c n); positivity alone is insufficient. Finite catalog supports C≈21.5-22 at u1, unproved, and all-s window inequality still missing",
        "corridor": "unchanged; no unconditional Theta claim; EOH out of scope",
    },
}
with open(OUT / "boundedness_analysis.json", "w") as f:
    json.dump(out, f, indent=1)

print(json.dumps(out["verdict"], indent=1))
print("\nbounds:")
print(json.dumps(bounds, indent=1))
print("\ncoset:", json.dumps(cos_sum, indent=1))
print("\ntheory empirical:", json.dumps(theory["empirical_C_if_true"], indent=1))
