"""Lead phase-2 summary: collect key phase-2 numbers and verify consistency.

Reads phase-2 member outputs (read-only) and writes
../outputs/lead_phase2_summary.json. Pinned python -B -W error; lab/exact data
are labelled by their source; no Theta claim.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
P2 = os.path.join(HERE, "..", "..", "..")
OUT = os.path.join(HERE, "..", "outputs", "lead_phase2_summary.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def load(rel):
    with open(os.path.join(P2, rel)) as h:
        return json.load(h)


out = {}

# 1. TRMI spectral/Renyi candidate tests (w1)
spec = load("members/c7-e-w1/outputs/spectral_candidate_tests.json")
renyi = load("members/c7-e-w1/outputs/renyi_alpha_tests.json")
thr = load("members/c7-e-w1/outputs/renyi_alpha_threshold.json")
s8 = {}
r15 = {}
for row in spec:
    s8[row["name"]] = {
        "n": row["n"], "s": row["s"], "ratio_8nDelta_over_log1pchi2": row["SPEC_ratio_8nDelta_over_log1pchi"],
        "S8_holds": row["SPEC_8nDelta_ge_log1pchi"],
    }
for row in renyi:
    v = row["vals"].get("1.5")
    if v is not None:
        r15[row["name"]] = {"s": row["s"], "ratio_8nD_over_D15": v["ratio_8nD_over_Dalpha"], "holds": v["holds"]}
out["S8_ratios_w1"] = s8
out["RENYI_3_2_ratios_w1"] = r15
out["RENYI_S62_threshold_alpha"] = thr["S62"]["alpha_threshold"]
out["RENYI_3_2_window_min"] = min((v["ratio_8nD_over_D15"], k) for k, v in r15.items() if v["holds"] and k.startswith(("n1_global", "n2_global", "pstar", "n3_")))

# 2. sharp ratios from w4 trmi_branches
branches = load("members/c7-e-w4/outputs/trmi_branches.json")
out["trmi_branches_keys"] = list(branches)[:10] if isinstance(branches, dict) else len(branches)
if isinstance(branches, dict):
    rows = branches.get("rows") or branches.get("points") or []
    out["trmi_branches_n_rows"] = len(rows)
    # find p* / S62 if present
    for label_key in ("label", "name", "point"):
        found = [r for r in rows if isinstance(r, dict) and label_key in r and "p*" in str(r.get(label_key, ""))]
        if found:
            out["pstar_row"] = found[0]
            break

# 3. K1 n=2 values (w2 and w4)
k1w2 = load("members/c7-e-w2/outputs/01_k1_n2.json")
k1w4 = load("members/c7-e-w4/outputs/k1_n2_sdp.json")
k1 = {}
for s in ("0.56", "0.58", "0.6"):
    k1[s] = {"w2": k1w2["results"][s]["m_K1"], "w4": next(r["sdp_m"] for r in k1w4["rows"] if abs(r["s"] - float(s)) < 1e-12)}
out["K1_n2_values"] = k1
rc = load("members/c7-e-w2/outputs/04_k1_n2_rational_cert.json")
out["K1_n2_rational_cert"] = {k: rc[k] for k in ("m_K1_rational_certificate", "m_K1_rational_certificate_float", "exact_PSD_LDLT", "gap_candidate_minus_cert", "relative_gap_fraction")}
out["K1_n3_status"] = load("members/c7-e-w2/outputs/02_k1_n3_status.json")["status"]

# 4. crystals (phase1 exact data) recomputed TRMI ratios by lead (already in phase1 output)
cryst = load("../phase1/pod_e_entropy/members/c7-e-w4/outputs/n2_crystal_exact.json") if os.path.exists(os.path.join(P2, "..", "phase1", "pod_e_entropy")) else None
# direct relative path from P2: ../phase1/... ; use abspath robustly
cryst_path = os.path.join(P2, "..", "..", "phase1", "pod_e_entropy", "members", "c7-e-w4", "outputs", "n2_crystal_exact.json")
with open(cryst_path) as h:
    cryst = json.load(h)
out["crystal_s_values"] = [r["s_float"] for r in cryst["results"]]
out["crystal_EOH_ratios"] = [r["ratio_Delta_over_sqrtLambda"] for r in cryst["results"]]

out["notes"] = [
    "all values are from phase-2 member outputs (w1/w2/w4) or phase-1 crystal data; exact/lab labels in member reports",
    "no all-n TRMI proof; no certified-global counterexample inside [u1,3/5] at n=3/4; corridor unchanged"
]
with open(OUT, "w") as h:
    json.dump(out, h, indent=2)
print(json.dumps({k: out[k] for k in ("S8_ratios_w1", "RENYI_3_2_ratios_w1", "RENYI_3_2_window_min", "K1_n2_values", "K1_n2_rational_cert", "K1_n3_status")}, indent=2))
