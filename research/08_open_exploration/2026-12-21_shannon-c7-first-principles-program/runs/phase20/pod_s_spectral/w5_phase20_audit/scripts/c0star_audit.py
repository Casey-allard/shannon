#!/usr/bin/env python3
"""w5 Phase-20 audit: normalized Q_C0* at known benchmarks."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P18 = os.path.join(CAMPAIGN, "runs", "phase18", "pod_s_spectral", "w5_phase18_audit", "outputs", "rj_audit.json")
P19 = os.path.join(CAMPAIGN, "runs", "phase19", "pod_s_spectral")
U1 = 1 / (2 * math.cos(math.pi / 7)); TH = 7 / (1 + 2 * U1); LNU = math.log(1 / U1)


def Q(C, T, c0):
    return 1 - math.log(c0) - C / c0 - T


def main():
    p18 = json.load(open(P18))["cases"]
    pts = {}
    for nm, key in [("H", "H_n3"), ("p1", "p1_n1"), ("p2", "p2_n2"), ("p1^3", "p1_3_n3"),
                    ("p1xp2", "p1xp2_n3"), ("uniform3", "uniform_n3"), ("HxH", "HxH_n6")]:
        r = p18[key]; pts[nm] = {"C_full": r["C_full"], "target": r["target"], "R_full": r["R_full"],
                                 "Ea": r["n"] * r["Lambda"], "identity_residual": r["target"] - r["n"] * r["Lambda"] * LNU}
    w4 = json.load(open(os.path.join(P19, "w4_tangent_theory", "outputs", "01_C0_tangent.json")))
    po = w4["points"]["p_outer_n6"]
    pts["p_outer"] = {"C_full": po["C"], "target": po["T"], "R_full": po["Rfull"], "source": "w4 recorded (not independently recomputed)"}
    out = {"u1": U1, "theta": TH, "points": {}, "C0star": {}}
    for nm, r in pts.items():
        out["points"][nm] = {"C_full": r["C_full"], "target": r["target"], "R_full": r["R_full"],
                             "identity_residual": r.get("identity_residual")}
    for label, c0 in [("w4_0.4048817487", 0.4048817487), ("w3_0.404881769889", 0.404881769889)]:
        vals = {nm: Q(r["C_full"], r["target"], c0) for nm, r in pts.items()}
        out["C0star"][label] = {"C0": c0, "Q": vals, "min_Q": min(vals.values()), "min_point": min(vals, key=vals.get),
                                "all_positive": all(v > 0 for v in vals.values())}
    # C0=C_H values
    CH = pts["H"]["C_full"]
    out["C0_CH"] = {"C0": CH, "Q": {nm: Q(r["C_full"], r["target"], CH) for nm, r in pts.items()}}
    out["sos_status"] = {
        "gap": "No SOS/Handelman certificate outputs present from w1/w2 at audit time (only w1 scripts jfull_lib.py/q_lib.py). Phase19 synthesis says no SOS/moment SDP or rigorous interval B&B was constructed; cubic->quartic Gram in343 vars ~59,340 monomials, symmetry incomplete, p>=0 multipliers missing. No PSD/rational certificate to verify; any proof claim unsupported.",
        "no_counterexample": "No w3/w4 Phase20 counterexample/separating direction outputs present at audit time; at C0* all known benchmarks Q>0; no R_full<=0 or Q<0 at C0* found; C0=C_H negative for n6 p_outer/uniform6 is a C0-choice failure not a rounding artifact.",
    }
    out["pt_note"] = "p_t=(1-t)HxH+t p_outer C_full mixtures not stored/computed (w3 flags gap); not verified."
    out["pass"] = bool(all(v["all_positive"] for v in out["C0star"].values()))
    with open(os.path.join(OUT, "c0star_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("C0star w4:", out["C0star"]["w4_0.4048817487"])
    print("C0star w3:", out["C0star"]["w3_0.404881769889"])
    print("C0=CH:", out["C0_CH"])
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
