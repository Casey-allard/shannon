"""Lead phase-1 sharp-constant / interval scan for TRMI and EOH.

Reads phase0 exact candidate outputs (read-only) and scans the exact n=1
phase-diagram branches on fine grids.  All output is LAB DATA (not a proof and
not an all-n statement).  Pinned python -B -W error; no writes outside this
phase-1 member dir.
"""
import json
import math
import os

import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "..", "outputs", "lead_phase1_sharp.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
PH0 = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
s_star = (math.sqrt(5.0) - 1.0) / 2.0


def n1_branch(s):
    if s <= s_star:
        D = 5.0 - s - s * s
        p = np.zeros(7)
        p[0] = p[3] = 1.0 / D
        p[1] = p[2] = (1.0 - s) / D
        p[5] = (1.0 + s - s * s) / D
        name = "A"
    else:
        p = np.zeros(7)
        p[0] = p[1] = 1.0 / (2.0 * (2.0 + s))
        p[3] = p[5] = (1.0 + s) / (2.0 * (2.0 + s))
        name = "B"
    W = np.eye(7)
    for i in range(7):
        W[i, (i + 1) % 7] += s
        W[i, (i - 1) % 7] += s
    m = float(p @ W @ p)
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    q = np.outer(p, p) * W / m
    Hq = float(-np.sum(q[q > 0] * np.log(q[q > 0])))
    Iq = 2.0 * H - Hq
    # a(x,y)=1 for adjacent pairs
    adj = 0.0
    for i in range(7):
        adj += q[i, (i + 1) % 7] + q[i, (i - 1) % 7]
    Lam = adj  # n=1
    Delta = H + math.log(m)
    return dict(branch=name, s=s, m=m, H=H, Delta=Delta, Lambda=Lam,
                Iq=Iq, r_trmi=Delta / Iq if Iq > 0 else float("nan"),
                r_eoh=Delta / math.sqrt(Lam) if Lam > 0 else float("nan"))


# dense n=1 scan
grid = sorted(set([round(u1 + (0.62 - u1) * k / 2000, 12) for k in range(2001)] + [0.56, 0.58, 0.6, 0.62, s_star]))
n1 = [n1_branch(s) for s in grid]
out = {"u1": u1, "theta": theta, "s_star": s_star, "n1_scan": {}}
for lo, hi, tag in [(u1, 0.6, "window_trmi"), (0.56, 0.6, "window_eoh"),
                    (u1, 0.62, "extended"), (u1, 1.0, "full")]:
    sub = [r for r in n1 if lo - 1e-12 <= r["s"] <= hi + 1e-12]
    valid_tr = [r for r in sub if r["Iq"] > 1e-15 and r["Delta"] > 1e-15]
    valid_eo = [r for r in sub if r["Lambda"] > 1e-15 and r["Delta"] > 1e-15]
    rb = min(valid_tr, key=lambda r: r["r_trmi"]) if valid_tr else None
    re = min(valid_eo, key=lambda r: r["r_eoh"]) if valid_eo else None
    out["n1_scan"][tag] = {
        "min_r_trmi": rb,
        "min_r_eoh": re,
    }

# read saved phase-1/phase-0 exact data
cands = []
d1 = json.load(open(os.path.join(PH0, "members/c7-e-w1/outputs/n1_exact.json")))
for r in d1["rational_grid"]:
    cands.append({"n": 1, "s": r["s"], "m": r["m"], "H": r["H"], "Delta": r["Delta"],
                  "Lambda": r["Lambda"], "Iq": r["Iq"], "support_size": len(r["support"]),
                  "kind": "n1 exact global"})
d2 = json.load(open(os.path.join(PH0, "members/c7-e-w4/outputs/n2_exact.json")))
for r in d2["results"]:
    if r.get("I") is not None:
        cands.append({"n": 2, "s": r["s_float"], "m": r["m_float"], "H": r["H"], "Delta": r["Delta"],
                      "Lambda": r["Lambda_float"], "Iq": r["I"], "support_size": r["support_size"],
                      "kind": "n2 exact KKT strict-local (global not certified)"})
d3 = json.load(open(os.path.join(PH0, "members/c7-e-w4/outputs/n3_pstar_exact.json")))
cands.append({"n": 3, "s": 0.6, "m": d3["m_float"], "H": d3["H"], "Delta": d3["Delta"],
              "Lambda": d3["Lambda_float"], "Iq": d3["I"], "support_size": d3["support_size"],
              "kind": "n3 saved p* exact KKT (global open)"})
d3g = json.load(open(os.path.join(PH0, "members/c7-e-w1/outputs/n3_minimizers.json")))
for r in d3g["grid"]:
    f = r["features"]
    cands.append({"n": 3, "s": r["s"], "m": r["m"], "H": f["H"], "Delta": f["Delta"],
                  "Lambda": f["Lambda"], "Iq": f["Iq"], "support_size": r["support_size"],
                  "kind": "n3 strict-local KKT candidate (global not certified)"})

for c in cands:
    c["r_trmi"] = c["n"] * c["Delta"] / c["Iq"] if c["Iq"] and c["Iq"] > 0 else None
    c["r_eoh"] = c["Delta"] / math.sqrt(c["Lambda"]) if c["Lambda"] and c["Lambda"] > 0 else None
out["candidates"] = cands

# window summaries for verified/saved candidates
for tag, sel in [
    ("n1_exact_window", [c for c in cands if c["n"] == 1 and c["s"] <= 0.6 + 1e-12]),
    ("n2_window_3to5", [c for c in cands if c["n"] == 2 and c["s"] <= 0.6 + 1e-12]),
    ("n3_window", [c for c in cands if c["n"] == 3 and 0.56 - 1e-12 <= c["s"] <= 0.6 + 1e-12]),
    ("all_window", [c for c in cands if 0.56 - 1e-12 <= c["s"] <= 0.6 + 1e-12]),
]:
    tr = [c for c in sel if c["r_trmi"] and c["r_trmi"] > 0]
    eo = [c for c in sel if c["r_eoh"] and c["r_eoh"] > 0]
    out.setdefault("summaries", {})[tag] = {
        "min_r_trmi": min(tr, key=lambda c: c["r_trmi"]) if tr else None,
        "min_r_eoh": min(eo, key=lambda c: c["r_eoh"]) if eo else None,
        "n_points": len(sel),
    }

with open(OUT, "w") as f:
    json.dump(out, f, indent=2)
for k, v in out["n1_scan"].items():
    print("n1", k, "trmi", None if not v["min_r_trmi"] else (round(v["min_r_trmi"]["r_trmi"], 6), round(v["min_r_trmi"]["s"], 5)),
          "eoh", None if not v["min_r_eoh"] else (round(v["min_r_eoh"]["r_eoh"], 6), round(v["min_r_eoh"]["s"], 5)))
for k, v in out["summaries"].items():
    print("sum", k,
          "trmi", None if not v["min_r_trmi"] else (v["min_r_trmi"]["n"], round(v["min_r_trmi"]["r_trmi"], 6), v["min_r_trmi"]["s"]),
          "eoh", None if not v["min_r_eoh"] else (v["min_r_eoh"]["n"], round(v["min_r_eoh"]["r_eoh"], 6), v["min_r_eoh"]["s"]))
