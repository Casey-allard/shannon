#!/usr/bin/env python3
"""Phase 13 audit summary: alpha witnesses, MILP statuses, aut symmetry breaking, theta values."""
import json, math, os
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "outputs")
CAMPAIGN = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
P12 = CAMPAIGN + "/runs/phase12/pod_l_lower/members/c7-l-w2/outputs"
theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
theta = json.load(open(P12 + "/qh4_orbits_theta.json"))
wit = json.load(open(OUT + "/alpha_witness_verification.json"))
aut = json.load(open(P12 + "/qh4_aut_affine.json"))
nont = json.load(open(OUT + "/nontight_affine_aut.json"))

rows = []
for r in theta["orbits"]:
    oi = r["orbit_index"]
    a = aut["affine_groups"].get(str(oi))
    if a is None and str(oi) in nont:
        a = nont[str(oi)]
    rows.append({
        "orbit_index": oi, "rep": r["rep"], "degree": r["degree"],
        "num_distinct_eigenvalues": r["num_distinct_eigenvalues"],
        "theta_lovasz": r["theta"], "theta_prime_schrijver": r["theta_prime"],
        "spectrum_min_max": r["spectrum_min_max"],
        "linear_aut_order": None if a is None else a.get("linear_aut_order"),
        "affine_aut_order": None if a is None else a.get("affine_aut_order"),
    })

out = {
    "theta_C7": theta7,
    "theta_target_m4": theta7 ** 4 / 7,
    "rows": rows,
    "alpha_C7_4_record": {"lower": 108, "upper": 112, "lean_upper": 114,
        "note": "Authoritative Phase12 synthesis: 108<=alpha(C7^4)<=112 (Lean upper114); 108 is NOT exact (Phase12 retraction P12-CORR-ALPHA108)."},
    "upper_alpha_QH": {
        "via_alpha_C7_4_112": "7*m <= alpha(C7^4) <= 112 => m <= 16 (this is the origin of upper16)",
        "via_bare_theta": "floor(theta(Q_H))=floor(17.307456)=17",
        "via_invalid_108": "m<=15 is INVALID (used 108 as exact); retracted",
        "per_graph_MILP_snapshot": {
            "deg68_w4_phase13_log": "HiGHS BestBound ~ -16.0345 => sum x <= 16.0345 => alpha<=16 (intermediate, run not final)",
            "deg74_w4_phase13_log": "HiGHS BestBound ~ -15.5122 => sum x <= 15.5122 => alpha<=15 (intermediate, run not final)",
            "note": "w4 Phase13 logs only; not certified final results; no upper16 from own exact MILP in hand."}
    },
    "witness_verification": {
        "all_available_verified": wit["all_witnesses_verified"],
        "w5_files": [(x["H"], x["n"], x["ok"]) for x in wit["w5"]],
        "w3_MILP": wit["w3"],
        "w1_files": [(x["H"], x["n"], x["ok"]) for x in wit["w1"]],
        "no_16_set_found": True
    },
    "lead_phase13_alpha_milp_status": "INVALID: runs/phase13/.../c7-pod-l/outputs/alpha_1_1_1_3.json reports kOptimal size343 (all vertices), bad_pairs=13377=all edges; model construction bug, do not use.",
    "symmetry_breaking": {
        "translation_group": "F7^3 translations order343, regular/transitive; can fix one vertex to0 (x0=1) WLOG.",
        "stabilizer_at_0": "linear stabilizer L_H in GL(3,7); orders for orbit rows: " + str([(r["orbit_index"], r["linear_aut_order"]) for r in rows]),
        "affine_aut_orders": [(r["orbit_index"], r["affine_aut_order"]) for r in rows],
        "note": "Affine subgroup translations semidirect L_H; full Aut may be larger (normality not certified). Symmetry breaking available from affine subgroup: fix 0 by translation, then quotient/orbit pruning under L_H (order 4-12 for tight six; 8 for deg74; 2352 for deg62)."
    },
    "theta_check_deg74_and_others": {
        "H_0113_deg74": {"theta": 16.576864043046193, "theta_prime": 15.367024989323669, "note": "not Lovasz-tight"},
        "H_0012_deg62": {"theta": 11.00691569901821, "theta_prime": 11.006915699018089},
        "tight_six": [[r["rep"], r["degree"], r["theta_lovasz"], r["theta_prime_schrijver"]] for r in rows if abs(r["theta_lovasz"] - theta7 ** 4 / 7) < 1e-7],
    },
    "notes": [
        "theta=Schrijver theta'=Delsarte? For the six Lovasz-tight, theta'=theta except deg68 where theta'=17.180196<theta; w1 theta_delsarte values equal theta'.",
        "theta values numerical LP (HiGHS); graph/spectral data exact algebra/float.",
        "No finite alpha result is a Theta proof; Q_H theta-tightness open."
    ]
}
with open(os.path.join(OUT, "phase13_summary.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps({k: out[k] for k in ("theta_target_m4", "alpha_C7_4_record", "lead_phase13_alpha_milp_status")}, indent=1))
print("rows:", [(r["orbit_index"], r["rep"], r["degree"], round(r["theta_lovasz"], 6), round(r["theta_prime_schrijver"], 6), r["linear_aut_order"]) for r in rows])
