#!/usr/bin/env python3
"""Phase 64 w2: independent I_q/H-L/R2/R_phi/RJ/Rfull re-evaluation of the
known u1 R_phi crystals n=3..24 and n6/n9 variants, plus ratio analysis.

For each crystal:
  - own D construction (MITM for n>=9) and own sequential trie evaluator
    (iq_eval.py, no prior repo imports);
  - compare D, Ea, target, R2, R_phi, R_J, R_full, HminusL with saved values;
  - compute I_q = (n-rank) ln7 - H(P_D) = n ln theta - target,
    ratios I_q/R_phi, R_phi/I_q, (H-L)/R_phi, I_q/(H-L), R_phi/n, etc.
"""
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
MEM = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from iq_eval import LN7, LN1U, LNTHETA, rank_mod7, trie_eval  # noqa: E402

OUT = MEM / "outputs"
with open(OUT / "catalog_inputs.json", "r") as f:
    CAT = json.load(f)

COMPARE = ["D", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]
MAP = {"RJ": "R_J", "Rfull": "R_full"}

rows = []
t0 = time.time()
for e in CAT["entries"]:
    name = e["name"]
    K = e["K"]
    n = e["n"]
    t1 = time.time()
    rk = rank_mod7(K)
    ev = trie_eval(K, n, check_identity=True)
    wall = time.time() - t1
    saved = e.get("saved", {})
    deltas = {}
    for key in COMPARE:
        if key in saved and saved[key] is not None:
            got = ev[key]
            deltas[key] = float(got - float(saved[key]))
    for sk, dk in MAP.items():
        if sk in saved and saved[sk] is not None:
            deltas[dk] = float(ev[dk] - float(saved[sk]))
    # ratios
    Iq = ev["I_q"]
    Rphi = ev["R_phi"]
    R2 = ev["R2"]
    HL = ev["HminusL"]
    rec = {
        "name": name,
        "n": n,
        "rank": rk,
        "rank_expected": e["rank"],
        "D": ev["D"],
        "Z": ev["Z"],
        "Ea": ev["Ea"],
        "target": ev["target"],
        "C_full": ev["C_full"],
        "R2": R2,
        "R_phi": Rphi,
        "R_J": ev["R_J"],
        "R_full": ev["R_full"],
        "HminusL": HL,
        "H_PD": ev["H_PD"],
        "I_q": Iq,
        "I_q_theta_formula": ev["I_q_theta_formula"],
        "identity_residual": ev["I_q_identity_residual"],
        "identity_ok": ev["identity_ok"],
        "ratios": {
            "Iq_over_Rphi": Iq / Rphi,
            "Rphi_over_Iq": Rphi / Iq,
            "HL_over_Rphi": HL / Rphi,
            "Iq_over_HL": Iq / HL,
            "R2_over_Rphi": R2 / Rphi,
            "target_over_Iq": ev["target"] / Iq,
            "Rphi_over_n": Rphi / n,
            "Iq_over_n": Iq / n,
            "HL_over_n": HL / n,
            "target_over_n": ev["target"] / n,
            "Ea_over_n": ev["Ea"] / n,
        },
        "saved_deltas": deltas,
        "max_abs_saved_delta": max([abs(v) for v in deltas.values()] + [0.0]),
        "source": e["source"],
        "note": e.get("note", ""),
        "wall": round(wall, 3),
        "EC": ev["EC"],
        "EH_levels": ev["EH_levels"],
        "EL_levels": ev["EL_levels"],
        "Ephi_levels": ev["Ephi_levels"],
    }
    rows.append(rec)
    print(
        "%-24s n=%2d r=%d D=%5d Rphi=%+.9f R2=%+.9f HL=%.9f Iq=%.9f "
        "Iq/Rphi=%7.3f maxdelta=%.2e wall=%.2fs"
        % (name, n, rk, ev["D"], Rphi, R2, HL, Iq, Iq / Rphi,
           rec["max_abs_saved_delta"], wall),
        flush=True,
    )

# ---------- summaries ----------
ratios = [r["ratios"]["Iq_over_Rphi"] for r in rows]
idx = sorted(range(len(rows)), key=lambda i: ratios[i])
ordered = [rows[i] for i in idx]
by_n = {}
for r in rows:
    by_n.setdefault(r["n"], []).append(r)

summary = {
    "num_crystals": len(rows),
    "min_Iq_over_Rphi": {"value": ratios[idx[0]], "name": rows[idx[0]]["name"], "n": rows[idx[0]]["n"], "R_phi": rows[idx[0]]["R_phi"]},
    "max_Iq_over_Rphi": {"value": ratios[idx[-1]], "name": rows[idx[-1]]["name"], "n": rows[idx[-1]]["n"], "R_phi": rows[idx[-1]]["R_phi"]},
    "min_Rphi": min(rows, key=lambda r: r["R_phi"])["name"],
    "max_Rphi": max(rows, key=lambda r: r["R_phi"])["name"],
    "all_identity_ok": all(r["identity_ok"] for r in rows),
    "max_abs_identity_residual": max(abs(r["identity_residual"]) for r in rows),
    "all_rank_match": all(r["rank"] == r["rank_expected"] for r in rows),
    "top5_Iq_over_Rphi": [
        {"name": r["name"], "n": r["n"], "R_phi": r["R_phi"], "I_q": r["I_q"],
         "Iq_over_Rphi": r["ratios"]["Iq_over_Rphi"]}
        for r in ordered[-5:][::-1]
    ],
    "bottom5_Iq_over_Rphi": [
        {"name": r["name"], "n": r["n"], "R_phi": r["R_phi"], "I_q": r["I_q"],
         "Iq_over_Rphi": r["ratios"]["Iq_over_Rphi"]}
        for r in ordered[:5]
    ],
    "by_n": {},
}
# linear fit ratio vs n and vs R_phi (diagnostic only)
ns = np.array([r["n"] for r in rows], dtype=float)
rr = np.array(ratios, dtype=float)
rphis = np.array([r["R_phi"] for r in rows], dtype=float)
lnphis = np.log(rphis)
Iqs = np.array([r["I_q"] for r in rows], dtype=float)
HLs = np.array([r["HminusL"] for r in rows], dtype=float)
fit_n = np.polyfit(ns, rr, 1)
fit_rphi = np.polyfit(rphis, rr, 1)
fit_log_rphi = np.polyfit(lnphis, rr, 1)
fit_n_Iq = np.polyfit(ns, Iqs, 1)
fit_n_Rphi = np.polyfit(ns, rphis, 1)
fit_n_HL = np.polyfit(ns, HLs, 1)
summary["fits"] = {
    "Iq_over_Rphi_vs_n": {"slope": float(fit_n[0]), "intercept": float(fit_n[1])},
    "Iq_over_Rphi_vs_Rphi": {"slope": float(fit_rphi[0]), "intercept": float(fit_rphi[1])},
    "Iq_over_Rphi_vs_lnRphi": {"slope": float(fit_log_rphi[0]), "intercept": float(fit_log_rphi[1])},
    "Iq_vs_n": {"slope": float(fit_n_Iq[0]), "intercept": float(fit_n_Iq[1])},
    "Rphi_vs_n": {"slope": float(fit_n_Rphi[0]), "intercept": float(fit_n_Rphi[1])},
    "HL_vs_n": {"slope": float(fit_n_HL[0]), "intercept": float(fit_n_HL[1])},
    "corr_Iq_over_Rphi_n": float(np.corrcoef(ns, rr)[0, 1]),
    "corr_Iq_over_Rphi_Rphi": float(np.corrcoef(rphis, rr)[0, 1]),
}
for n in sorted(by_n):
    lst = by_n[n]
    summary["by_n"][str(n)] = {
        "count": len(lst),
        "names": [r["name"] for r in lst],
        "Iq_over_Rphi_min": min(r["ratios"]["Iq_over_Rphi"] for r in lst),
        "Iq_over_Rphi_max": max(r["ratios"]["Iq_over_Rphi"] for r in lst),
        "Rphi_min": min(r["R_phi"] for r in lst),
        "Rphi_max": max(r["R_phi"] for r in lst),
        "Rphi_over_n_min": min(r["ratios"]["Rphi_over_n"] for r in lst),
        "Rphi_over_n_max": max(r["ratios"]["Rphi_over_n"] for r in lst),
        "Iq_over_n_min": min(r["ratios"]["Iq_over_n"] for r in lst),
        "Iq_over_n_max": max(r["ratios"]["Iq_over_n"] for r in lst),
        "HL_over_Rphi_min": min(r["ratios"]["HL_over_Rphi"] for r in lst),
        "HL_over_Rphi_max": max(r["ratios"]["HL_over_Rphi"] for r in lst),
    }

# adversary view: sorted by R_phi
by_rphi = sorted(rows, key=lambda r: r["R_phi"])
summary["sorted_by_Rphi"] = [
    {"name": r["name"], "n": r["n"], "R_phi": r["R_phi"], "I_q": r["I_q"],
     "Iq_over_Rphi": r["ratios"]["Iq_over_Rphi"], "Rphi_over_n": r["ratios"]["Rphi_over_n"]}
    for r in by_rphi
]

with open(OUT / "iq_catalog.json", "w") as f:
    json.dump({"program": "Shannon C7 first-principles program", "phase": 64,
               "member": "c7-e-w2", "definitions": {
                   "u1": 1.0 / (2 * math.cos(math.pi / 7)),
                   "theta": 7.0 / (1.0 + 2.0 / (2 * math.cos(math.pi / 7))),
                   "ln_theta": LNTHETA,
                   "ln1u": LN1U,
                   "I_q": "2H(p)-H(q_joint), p uniform on H=K^perp, q(x,x+d)=|H|^{-1} P_D(d); = (n-rank)ln7 - H(P_D) = n ln theta - target",
                   "HminusL": "sum EH - target = ln Z = n Delta at u1",
                   "R_phi": "sum E[phi(C_i)] - target",
                   "target": "Ea ln(1/u1)",
               },
               "summary": summary, "rows": rows}, f, indent=1)

# flat CSV for quick reading
cols = ["name", "n", "rank", "D", "Z", "Ea", "target", "R2", "R_phi", "R_J",
        "R_full", "HminusL", "H_PD", "I_q", "Iq_over_Rphi", "Rphi_over_Iq",
        "HL_over_Rphi", "Iq_over_HL", "Rphi_over_n", "Iq_over_n", "HL_over_n",
        "target_over_n", "max_abs_saved_delta"]
with open(OUT / "iq_catalog.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(cols)
    for r in rows:
        w.writerow([r["name"], r["n"], r["rank"], r["D"],
                    "%.15g" % r["Z"], "%.15g" % r["Ea"], "%.15g" % r["target"],
                    "%.15g" % r["R2"], "%.15g" % r["R_phi"], "%.15g" % r["R_J"],
                    "%.15g" % r["R_full"], "%.15g" % r["HminusL"],
                    "%.15g" % r["H_PD"], "%.15g" % r["I_q"],
                    "%.12f" % r["ratios"]["Iq_over_Rphi"],
                    "%.12f" % r["ratios"]["Rphi_over_Iq"],
                    "%.12f" % r["ratios"]["HL_over_Rphi"],
                    "%.12f" % r["ratios"]["Iq_over_HL"],
                    "%.12f" % r["ratios"]["Rphi_over_n"],
                    "%.12f" % r["ratios"]["Iq_over_n"],
                    "%.12f" % r["ratios"]["HL_over_n"],
                    "%.12f" % r["ratios"]["target_over_n"],
                    "%.2e" % r["max_abs_saved_delta"]])

print("\nDONE wall=%.2fs" % (time.time() - t0))
print("min Iq/Rphi", summary["min_Iq_over_Rphi"])
print("max Iq/Rphi", summary["max_Iq_over_Rphi"])
print("identity_ok", summary["all_identity_ok"], "maxres", summary["max_abs_identity_residual"])
print("fits", json.dumps(summary["fits"], indent=1))
