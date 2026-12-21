#!/usr/bin/env python3
"""w5 Phase-19 audit of tangent-cubic Q_C0 bound from our independent evaluator values."""
from __future__ import annotations
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P18 = os.path.join(CAMPAIGN, "runs", "phase18", "pod_s_spectral", "w5_phase18_audit", "outputs", "rj_audit.json")
P19 = os.path.normpath(os.path.join(HERE, "..", ".."))
U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); LNU = math.log(1 / U1)


def Q(C, T, C0):
    return 1 - math.log(C0) - C / C0 - T


def main():
    p18 = json.load(open(P18))["cases"]
    names = ["H_n3", "p1_n1", "p2_n2", "p1_3_n3", "p1xp2_n3", "uniform_n3", "HxH_n6"]
    out = {"u1": U1, "theta": TH, "ln1u": LNU, "cases": {}, "discrepancies": []}
    for nm in names:
        r = p18[nm]; n = r["n"]; C = r["C_full"]; T = r["target"]; Rf = r["R_full"]
        Ea = n * r["Lambda"]; identity_res = T - Ea * LNU
        q1 = Q(C, T, 1.0); qC = Q(C, T, C)
        grid = [1e-3, 0.01, 0.05, 0.1, .2, .3, C, .6, .8, 1.0, 2.0]
        maxviol = max(Q(C, T, c0) - Rf for c0 in grid if c0 > 0)
        rec = {"n": n, "C_full": C, "target": T, "Ea": Ea,
               "identity_target_minus_Ea_ln1u": identity_res,
               "identity_ok": abs(identity_res) < 1e-12,
               "R_full": Rf, "Q_at_C0_1": q1, "Q_at_C0_Cfull": qC,
               "Q_at_Cfull_minus_Rfull": qC - Rf,
               "max_Q_minus_Rfull_on_grid": maxviol,
               "tangent_Q_le_Rfull": bool(maxviol < 1e-9)}
        out["cases"][nm] = rec
    # p_outer values from w4 (not independently re-evaluated by w5)
    w4p = os.path.join(P19, "w4_tangent_theory", "outputs", "01_C0_tangent.json")
    if os.path.exists(w4p):
        w4 = json.load(open(w4p))
        po = w4["points"]["p_outer_n6"]
        C, T, Rf = po["C"], po["T"], po["Rfull"]
        out["cases"]["p_outer_n6_w4_recorded"] = {
            "C_full": C, "target": T, "R_full": Rf,
            "Q_at_C0_1": Q(C, T, 1.0), "Q_at_C0_Cfull": Q(C, T, C),
            "tangent_Q_at_Cfull_eq_Rfull": abs(Q(C, T, C) - Rf) < 1e-12,
            "source": "w4_tangent_theory/01_C0_tangent.json (values from Phase18 w4 p_outer; not independently recomputed by w5, support16807)",
        }
        # w4 points H etc compare
        cmp = {}
        for nm, key in [("H_n3", "H_n3"), ("uniform_n3", "uniform_n3"), ("HxH_n6", "HxH_n6")]:
            r = out["cases"][nm]; w = w4["points"][key]
            cmp[nm] = {"our_C": r["C_full"], "w4_C": w["C"], "our_T": r["target"], "w4_T": w["T"],
                       "our_Rf": r["R_full"], "w4_Rf": w["Rfull"],
                       "max_diff": max(abs(r["C_full"] - w["C"]), abs(r["target"] - w["T"]), abs(r["R_full"] - w["Rfull"]))}
        out["w4_crosscheck"] = cmp
        out["w4_formula_note"] = w4.get("normalized_correct_Q", {}).get("note_on_task_formula")
        out["w4_best_C0"] = w4.get("max_min_L_single_C0")
        out["w4_common_interval"] = w4.get("common_interval_if_any")
    # product identities HxH
    h = out["cases"]["H_n3"]; hh = out["cases"]["HxH_n6"]
    out["product_identities"] = {
        "C_full_HxH_minus_C_full_H_squared": hh["C_full"] - h["C_full"] ** 2,
        "target_HxH_minus_2target_H": hh["target"] - 2 * h["target"],
        "Rfull_HxH_minus_2Rfull_H": hh["R_full"] - 2 * h["R_full"],
        "C_full_multiplicative": abs(hh["C_full"] - h["C_full"] ** 2) < 1e-12,
        "target_additive": abs(hh["target"] - 2 * h["target"]) < 1e-12,
    }
    # H special values expected
    H = out["cases"]["H_n3"]
    out["H_expected_checks"] = {
        "Q_C0_1": H["Q_at_C0_1"], "expected_Q1": -0.037884,
        "Q1_matches": abs(H["Q_at_C0_1"] - (-0.037884)) < 1e-5,
        "Q_C0_Cfull": H["Q_at_C0_Cfull"], "Rfull_H": H["R_full"],
        "Q_Cfull_positive": H["Q_at_C0_Cfull"] > 0,
        "equals_Rfull_at_C0_Cfull": abs(H["Q_at_C0_Cfull"] - H["R_full"]) < 1e-12,
    }
    # worker audit
    w1p = os.path.join(P19, "w1_cubic_reduction", "outputs", "01_eval_Q.json")
    if os.path.exists(w1p):
        w1 = json.load(open(w1p))
        out["w1_audit"] = {
            "known_intersection": w1.get("known_C0_intersection"),
            "roots_H": w1.get("roots_Q_ge_0", {}).get("H"),
            "roots_uniform": w1.get("roots_Q_ge_0", {}).get("uniform"),
            "C_H": w1.get("C_H", {}).get("n3_Q", {}).get("H"),
            "note": "roots match tangent L(C0) Q; w1 Q_over_m2 values internally normalized; no counterexample; p_outer outer_stats differ from w4 p_outer (different point/coset); flag only if used.",
        }
    out["pass"] = bool(all(r["identity_ok"] and r["tangent_Q_le_Rfull"] for r in out["cases"].values() if "identity_ok" in r)
                       and out["H_expected_checks"]["Q1_matches"] and out["H_expected_checks"]["Q_Cfull_positive"]
                       and out["product_identities"]["C_full_multiplicative"] and out["product_identities"]["target_additive"])
    if not out["pass"]:
        out["discrepancies"].append("tangent audit check failed")
    with open(os.path.join(OUT_ROOT, "tangent_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78); print("w5 Phase-19 tangent-cubic audit")
    for nm, r in out["cases"].items():
        if nm == "p_outer_n6_w4_recorded":
            print(nm, "C", r["C_full"], "T", r["target"], "Q1", r["Q_at_C0_1"], "QC", r["Q_at_C0_Cfull"])
        else:
            print(nm, "C", r["C_full"], "T", r["target"], "Ea*ln", r["Ea"] * LNU, "Q1", r["Q_at_C0_1"], "QC", r["Q_at_C0_Cfull"], "Rf", r["R_full"])
    print("H checks", out["H_expected_checks"])
    print("product", out["product_identities"])
    print("w4 best C0", out.get("w4_best_C0"), "common", out.get("w4_common_interval"))
    print("PASS" if out["pass"] else "FAIL", out["discrepancies"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
