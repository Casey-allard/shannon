#!/usr/bin/env python3
"""Phase 8 (c7-e-w3): exact entropy-gap and H2/collision margins on known points.

Targets:
  (A) H(p) >= (17/16) L_n        (implies TRMI(1/16) since I_q<=L_n)
  (B) H(p) >= H_2(p) >= (17/16)L_n <=> q_x<=m_n^{1/16} <=> ||p||^2<=m_n^{17/16}
  (C) stronger H(p)>=H_2(p)>=(2/3)n ln7 <=> ||p||^2<=7^{-2n/3} (u1 face floor).
Loads phase-7 rows, adds n=4 face tensor products p2 x p2 and p1 x H, computes
all margins. Outputs outputs/01_entropy_gap_checks.json.
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LN7 = math.log(7.0)
LNTH = math.log(TH)
FLOOR = (2.0 / 3.0) * LN7
R17 = 17.0 / 16.0
DELTA0 = FLOOR - LNTH

with open(CAMPAIGN / "runs/phase7/pod_e_entropy/members/c7-e-w3/outputs/02_entropy_checks.json") as f:
    p7 = json.load(f)
rows = list(p7["rows"])
by = {r["name"]: r for r in rows}
# add n=4 face tensor products
for newname, a, b in [("n4_p2xp2", "n2_phase0_w1_u1", "n2_phase0_w1_u1"),
                      ("n4_p1xH", "n1_vertex", "n3_H_hyperplane")]:
    pa, pb = by[a], by[b]
    n = 4
    H = pa["H"] + pb["H"]
    H2 = pa["H2"] + pb["H2"]
    norm2 = pa["norm2"] * pb["norm2"]
    m = TH ** (-n)
    L = -math.log(m)
    Delta = (H - L) / n
    qx = norm2 / m
    Lambda = None
    Iq = None
    ratio = None
    rows.append(dict(name=newname, n=n, s=U1, H=H, H2=H2, norm2=norm2, L=L,
                     Delta=Delta, Lambda=None, qx=qx, Iq=None, TRMI_ratio=None,
                     H_floor=FLOOR * n, H_floor_margin=H - FLOOR * n,
                     H_floor_holds=bool(H >= FLOOR * n - 1e-12),
                     H2_floor_margin=H2 - FLOOR * n,
                     H2_plus_floor_holds=bool(H2 >= FLOOR * n - 1e-12),
                     norm2_bound=7.0 ** (-2.0 * n / 3.0),
                     norm2_holds=bool(norm2 <= 7.0 ** (-2.0 * n / 3.0) + 1e-15),
                     qx_threshold=(TH / 7.0 ** (2.0 / 3.0)) ** n,
                     qx_bound_holds=bool(qx <= (TH / 7.0 ** (2.0 / 3.0)) ** n + 1e-12),
                     Delta0=DELTA0, Delta_ge_delta0=bool(Delta >= DELTA0 - 1e-12),
                     note="n=4 tensor product face point"))

for r in rows:
    n = r["n"]
    m = math.exp(-r["L"])
    L = r["L"]
    r["H_gap17_margin"] = r["H"] - R17 * L
    r["H_gap17_holds"] = bool(r["H_gap17_margin"] >= -1e-12)
    r["H2_gap17_margin"] = r["H2"] - R17 * L
    r["H2_gap17_holds"] = bool(r["H2_gap17_margin"] >= -1e-12)
    r["m_pow_1_16"] = m ** (1.0 / 16.0)
    r["m_pow_17_16"] = m ** R17
    r["qx_le_m1over16"] = bool(r["qx"] <= r["m_pow_1_16"] + 1e-12)
    r["norm2_le_m17over16"] = bool(r["norm2"] <= r["m_pow_17_16"] + 1e-15)
    r["H_floor_per_n"] = FLOOR
    r["R17_ln_theta"] = R17 * LNTH

window = [r for r in rows if "outside" not in r["name"]]
summary = dict(
    constants=dict(u1=U1, theta=TH, ln7=LN7, ln_theta=LNTH,
                   floor_2over3= FLOOR, floor_17over16_ln_theta=R17 * LNTH,
                   margin_floor_minus_R17=FLOOR - R17 * LNTH,
                   delta0=DELTA0),
    min_window_H_gap17_margin=min(r["H_gap17_margin"] for r in window),
    min_window_H2_gap17_margin=min(r["H2_gap17_margin"] for r in window),
    min_window_H_floor_margin=min(r["H_floor_margin"] for r in window),
    min_window_H2_floor_margin=min(r["H2_floor_margin"] for r in window),
    failures_window_H_gap17=[r["name"] for r in window if not r["H_gap17_holds"]],
    failures_window_H2_gap17=[r["name"] for r in window if not r["H2_gap17_holds"]],
    failures_window_qx_gap=[r["name"] for r in window if not r["qx_le_m1over16"]],
    failures_window_norm17=[r["name"] for r in window if not r["norm2_le_m17over16"]],
    failures_window_Hfloor=[r["name"] for r in window if not r["H_floor_holds"]],
    failures_window_H2floor=[r["name"] for r in window if not r["H2_plus_floor_holds"]],
    rows=rows,
)
with open(OUT / "01_entropy_gap_checks.json", "w") as f:
    json.dump(summary, f, indent=1)

print("constants: FLOOR/n=%.9f; (17/16)ln theta=%.9f; margin=%.9f" % (
    FLOOR, R17 * LNTH, FLOOR - R17 * LNTH))
print("min margins window: H-gap17 %.9f; H2-gap17 %.9f; H-floor %.9f; H2-floor %.9f" % (
    summary["min_window_H_gap17_margin"], summary["min_window_H2_gap17_margin"],
    summary["min_window_H_floor_margin"], summary["min_window_H2_floor_margin"]))
print("failures:", summary["failures_window_H_gap17"], summary["failures_window_H2_gap17"],
      summary["failures_window_qx_gap"], summary["failures_window_norm17"],
      summary["failures_window_Hfloor"], summary["failures_window_H2floor"])
print("name                  n  H_gap17margin  H2_gap17margin  HfloorMargin  H2floorMargin qx<=m^1/16 norm<=m^17/16")
for r in rows:
    print("%-21s %d %+14.6f %+14.6f %+13.6f %+13.6f %-5s %-5s" % (
        r["name"], r["n"], r["H_gap17_margin"], r["H2_gap17_margin"],
        r["H_floor_margin"], r["H2_floor_margin"], r["qx_le_m1over16"], r["norm2_le_m17over16"]))
