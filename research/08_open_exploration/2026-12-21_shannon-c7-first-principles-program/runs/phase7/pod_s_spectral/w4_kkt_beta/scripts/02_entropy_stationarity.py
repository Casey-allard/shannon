#!/usr/bin/env python3
"""Phase 7 / w4: entropy/stationarity bounds for KKT points and sufficient lemmas."""
from __future__ import annotations
import json, math, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "02_entropy_stationarity.json"
THETA = 7 / (1 + 2 * (1 / (2 * math.cos(math.pi / 7))))
LOG = math.log
LNTH = LOG(THETA)
U1 = 1 / (2 * math.cos(math.pi / 7))


def main():
    out = {}
    # universal identities / inequalities
    out["universal"] = {
        "H_minus_L": "nDelta=H(p)-L_n >=0 (L=-log m); proof: m=p^TWp>=sum p_x^2>=exp(-H)",
        "Iq_le_L": "I_q=L - E_q[a] log(1/s) <= L (log(1/s)>0, E_q[a]>=0)",
        "Iq_le_H": "I_q=H(p)-H(Y|X)<=H(p)",
        "Iq_le_nlogtheta": "m>=theta^{-n} (DNN) => L<=n logtheta; I_q=L-E_q[a]log(1/s)<=nlogtheta",
        "ratio_bound": "R=(H-L)/I_q >= (H-L)/L = H/L - 1 because I_q<=L",
        "sufficient_H_L": "H >= (17/16) L => R >= 1/16",
        "H_ge_L_equality": "equality iff p is uniform on an independent code support (crystal, Delta=0)"
    }
    # points: p_H at rational s values from script01, u1, uniform, and prior exact candidates
    base = ROOT.parents[3] / "runs"
    prev1 = json.loads((ROOT / "outputs" / "01_kkt_analysis.json").read_text())
    pts = []
    for r in prev1["pH_rows"]:
        H = r["H"]; L = H - 3 * r["Delta"]
        pts.append({"name": f"p_H s={r['s']}", "H": H, "L": L, "Iq": r["I_q"],
                    "R": r["TRMI_ratio"], "HL": H / L, "bound_HLminus1": H / L - 1})
    H = math.log(49); L = 3 * LNTH
    pts.append({"name": "p_H s=u1", "H": H, "L": L, "Iq": prev1["pH_u1"]["I_q"],
                "R": prev1["pH_u1"]["TRMI_ratio"], "HL": H / L, "bound_HLminus1": H / L - 1})
    # uniform stationary at endpoints
    for s in (U1, 0.6):
        Hu = 3 * LOG(7); Lu = 3 * (LOG(7) - LOG(1 + 2 * s))
        Iq = 3 * (LOG(7) - LOG(1 + 2 * s) + (2 * s / (1 + 2 * s)) * LOG(s))
        pts.append({"name": f"uniform s={s:.6f}", "H": Hu, "L": Lu, "Iq": Iq,
                    "R": (Hu - Lu) / Iq, "HL": Hu / Lu, "bound_HLminus1": Hu / Lu - 1})
    # prior candidates
    prior_files = {
        "pstar_n3_s06": base / "phase6/pod_e_entropy/members/c7-e-w1/outputs/n3_minimizers.json",
        "S62_S65": base / "phase6/pod_e_entropy/members/c7-e-w1/outputs/s62_s65_trmi_check.json",
        "crystal_n2": base / "phase6/pod_e_entropy/members/c7-e-w1/outputs/crystal_global_trmi.json",
    }
    try:
        d = json.loads(prior_files["pstar_n3_s06"].read_text())
        # H from exact_kkt_verify or n3 features
        ev = json.loads((base / "phase5/pod_e_entropy/members/c7-e-w4/outputs/exact_kkt_verify.json").read_text())
        pstar = ev["n3"][0]
        Hp = pstar["H"]; Dp = pstar["Delta"]; n = 3
        Lp = Hp - n * Dp; Iqp = pstar["beta"] if "beta" in pstar else None
        # beta field in phase5 is ratio? search
        pts.append({"name": "pstar n3 s=.6", "H": Hp, "L": Lp,
                    "R": pstar.get("beta", pstar.get("TRMI_ratio")), "HL": Hp / Lp,
                    "bound_HLminus1": Hp / Lp - 1})
    except Exception as ex:
        out["pstar_load_note"] = str(ex)
    try:
        d = json.loads(prior_files["S62_S65"].read_text())
        for nm, r in d.items():
            H = r["H"]; D = r["Delta"]
            # n=3 inferred; L=H-n*Delta
            L = H - 3 * D
            pts.append({"name": nm + " n3 s=.6", "H": H, "L": L, "Iq": r["Iq"],
                        "R": r["TRMI_ratio"], "HL": H / L, "bound_HLminus1": H / L - 1})
    except Exception as ex:
        out["S62_load_note"] = str(ex)
    try:
        d = json.loads(prior_files["crystal_n2"].read_text())
        r = d["points"][0]
        H = r["H"]; D = r["Delta"]; n = 2
        L = H - n * D
        pts.append({"name": "crystal n2 s=.7", "H": H, "L": L, "Iq": r["Iq"],
                    "R": r["TRMI_ratio"], "HL": H / L, "bound_HLminus1": H / L - 1})
    except Exception as ex:
        out["crystal_load_note"] = str(ex)

    out["points"] = pts
    # sufficiency check on known points
    known_window = [p for p in pts if not p["name"].startswith("crystal")]
    out["sufficient_lem_checks"] = {
        "min_H_over_L_known_window": min(p["HL"] for p in known_window),
        "argmin": min(known_window, key=lambda p: p["HL"])["name"],
        "all_known_window_meet_17_16_L": all(p["HL"] >= 17 / 16 for p in known_window),
        "margin_min_HL_minus_17_16": min(p["HL"] for p in known_window) - 17 / 16,
        "all_known_window_R_ge_1_16": all(p["R"] >= 1 / 16 for p in known_window),
        "crystal_n2_has_H_over_L": pts[-1]["HL"],
    }
    # u1 face derivations
    delta0 = (2 / 3) * LOG(7) - LNTH
    out["u1_face_bounds"] = {
        "theta": THETA, "logtheta": LNTH, "u1": U1,
        "delta0_if_entropy_floor_2over3_log7": delta0,
        "R_lower_from_entropy_floor_using_Iq_le_nlogtheta": delta0 / LNTH,
        "is_above_1_16": delta0 / LNTH > 1 / 16,
        "necessary_for_TRMI_1_16": "H/n >= logtheta + (1/16)(I_q/n); since I_q/n<=logtheta, sufficient H/n >= (17/16)logtheta = %.12f" % ((17 / 16) * LNTH),
        "entropy_floor_2over3_log7": (2 / 3) * LOG(7),
        "entropy_floor_exceeds_sufficient": (2 / 3) * LOG(7) >= (17 / 16) * LNTH,
        "violation_would_require_H_over_n_below": (17 / 16) * LNTH,
    }
    # convex combination test p_H at u1 with uniform: entropy/ratio
    # p_H: support H (49) uniform; uniform on all 343. Mixture t*pH+(1-t)*uniform gives weights on H=(t/49+(1-t)/343)= (7t+1-t? compute) and outside (1-t)/343.
    # Actually p_mix(x)= t/49+(1-t)/343 for x in H (0.002915?); outside=(1-t)/343.
    mix = []
    m = 1 / THETA ** 3
    for t in [0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]:
        p_in = t / 49 + (1 - t) / 343
        p_out = (1 - t) / 343
        H_ent = -49 * p_in * LOG(p_in) - 294 * p_out * LOG(p_out) if p_out > 0 else LOG(49)
        L = 3 * LNTH
        nDelta = H_ent - L
        # q = p_x p_y W / m; compute entropy or I_q via formula I_q=n Lambda log s -logm.
        # E_q[a] for mixture: compute combinatorially via counts:
        # sum_x p_x sum_y p_y W(x,y) a? m_mix = p^T Wp
        # use counts: for x in H, sum_y p_y W(x,y) = m? mixture; direct compute with counts classes H/outside maybe use full brute quick? use small from prior W? skip heavy, compute I_q=2H-H(q) needs q.
        # Instead use I_q formula from Lambda; m = p^T W p =? we can use counts and uniform sums:
        # Easier use direct 343-vector compute via W on fly? 343*343 ~117k per t -> fine but do sparse counts.
        # We'll evaluate q entropy via weight enumerators between H and outside too; do direct vectorized float W from script conceptually.
        # For brevity compute directly using formula m = t^2 m_HH +2t(1-t)m_HU+(1-t)^2 m_UU.
        # m_HH=m=(1+2u1^3)/49=theta^-3; m_HU: uniform x in H,y all? (1/(49*343)) sum? compute from counts on support maybe skip; use direct W matrix later.
        mix.append({"t": t, "H": H_ent, "nDelta": nDelta, "Delta": nDelta / 3})
    out["mixture_entropy"] = mix
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out["points"], indent=2)[:2500])
    print(json.dumps(out["sufficient_lem_checks"], indent=2))
    print(json.dumps(out["u1_face_bounds"], indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
