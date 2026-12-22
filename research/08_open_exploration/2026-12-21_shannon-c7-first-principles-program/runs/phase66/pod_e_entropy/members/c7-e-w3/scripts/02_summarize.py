#!/usr/bin/env python3
"""Build a compact summary JSON from 01_phase66_verification.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
with open(os.path.join(OUT, "01_phase66_verification.json")) as fh:
    j = json.load(fh)

KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def mm(d):
    return {k: d[k] for k in KEYS}


summary = {
    "phase": 66,
    "pod": "pod_e_entropy",
    "member": "c7-e-w3",
    "timeline": j["timeline"],
    "all_assertions_pass": all(j["assertions"].values()),
    "assertion_count": len(j["assertions"]),
    "failed_assertions": [k for k, v in j["assertions"].items() if not v],
    "factors": {},
    "n18new": {
        "K": j["n18new"]["K"],
        "n": j["n18new"]["n"],
        "rank": j["n18new"]["rank"],
        "pivots": j["n18new"]["pivots"],
        "D_mitm": j["n18new"]["D_mitm"],
        "D_dp": j["n18new"]["D_dp"],
        "D_equals_cartesian_product_set": j["n18new"]["D_equals_cartesian_product_set"],
        "hitting_brute": j["n18new"]["hitting_brute"],
        "metrics_decimal": mm(j["n18new"]["metrics_decimal"]),
        "metrics_double_direct": {k: j["n18new"]["metrics_double"][k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]},
    },
    "products": {},
    "comparisons": j["comparisons"],
    "obstructions": j["obstructions"],
    "correction": "PHASE66_BRIEF lists n18new^2 among 'n24 options', but n18new has length 18; n18new (+) n18new has length 36, rank 12, D=1617^2=2614689, Rphi=1.7088736717146669549. It is not an n24 code.",
}
for name, f in j["factors"].items():
    summary["factors"][name] = {
        "n": f["n"],
        "rank": f["rank"],
        "pivots": f["pivots"],
        "D": f["D_mitm"],
        "D_dp": f["D_dp"],
        "hitting": f["hitting"],
        "metrics_decimal": mm(f["metrics_decimal"]),
    }
summary["factors"]["n15new"]["D_full_3pow15"] = j["factors"]["n15new"].get("D_full_3pow15")
summary["factors"]["n15new"]["D_full_equals_mitm_set"] = j["factors"]["n15new"].get("D_full_equals_mitm_set")
for pname, r in j["products"].items():
    md = r.get("metrics_decimal_direct") or r.get("metrics_decimal_additive")
    summary["products"][pname] = {
        "factors": r["factors"],
        "n": r["n"],
        "rank": r["rank"],
        "pivots": r["pivots"],
        "D_size": r["D_size"],
        "metrics_decimal": mm(md),
        "hitting_brute": r.get("hitting_brute"),
        "hitting_structural": r["hitting_structural"],
        "D_dp_count": r.get("D_dp_count"),
        "max_abs_dec_direct_minus_additive": (
            max(float(v) for v in r["direct_vs_additive_decimal_absdiff"].values())
            if "direct_vs_additive_decimal_absdiff" in r
            else None
        ),
        "max_abs_double_direct_minus_additive": (
            max(r["direct_vs_additive_double_absdiff"].values())
            if "direct_vs_additive_double_absdiff" in r
            else None
        ),
    }
with open(os.path.join(OUT, "02_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2)
print("wrote outputs/02_summary.json; all_assertions_pass=", summary["all_assertions_pass"])
