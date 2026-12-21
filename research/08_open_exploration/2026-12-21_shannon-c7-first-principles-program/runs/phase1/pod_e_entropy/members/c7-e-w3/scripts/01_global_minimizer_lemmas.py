#!/usr/bin/env python3
"""Phase 1 (c7-e-w3): all-n lemmas around global minimality for TRMI/EOH.

Everything here is either (i) an exact algebraic identity/inequality valid for
all n and all probability vectors p (or all stationary points), or (ii) a
numeric check on the read-only phase-0 rows (n<=3) and exact local KKT data.
No Theta(C7) bound is claimed.

Run from this script's directory with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_global_minimizer_lemmas.py
"""
import json
import math
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
# scripts -> c7-e-w3 -> members -> pod_e_entropy -> phase1 -> runs -> campaign
CAMPAIGN = HERE.parents[5]
W1 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs"
W4 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4/outputs"

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VART = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LO = 3.2588407547461085  # certified lower bound on Theta(C7) (brief)
L0 = math.log(VART * U1)
S_A = (math.sqrt(5.0) - 1.0) / 2.0


def m1(s):
    """Exact n=1 minimum on [u1,1] (phase-0 exact phase diagram)."""
    if s <= S_A:
        return (1.0 + s - s * s) / (5.0 - s - s * s)
    return (1.0 + s) / (4.0 + 2.0 * s)


def H(p):
    return -sum(x * math.log(x) for x in p if x > 0)


# ---------------------------------------------------------------------------
# 1. Non-crystallinity by competitor product vs code: exact direction analysis
# ---------------------------------------------------------------------------
# m_n(s) <= m_k(s)^{n/k} for k|n.  To conclude m_n(s) < 1/alpha_n (excluding
# every uniform maximum-code global minimiser) it is enough that
#     m_k(s)^{1/k} < 1/Theta,   equivalently  Theta < 1/m_k(s)^{1/k}.
# We only know Theta_lo <= Theta <= vartheta.  Every feasible energy has base
# m_k(s)^{1/k} >= 1/vartheta (since m_n(s) >= m_n(u1)=vartheta^{-n}), so
# 1/m_k(s)^{1/k} <= vartheta and the required strict upper bound on Theta is
# never implied by the known corridor.  At s=3/5 the k=1 base already satisfies
# 1/m_1(3/5)=101/31=3.2580645 < Theta_lo=3.2588408 <= Theta, so m_1(s)^n is
# *larger* than 1/alpha_n for all large n; the comparison fails.
m1_3over5 = m1(0.6)
m2_3over5 = 143104.0 / 1534511.0
m3_3over5 = 2218112.0 / 77998197.0
bases = {
    "k=1": dict(base=m1_3over5, required_upper_bound_Theta=1.0 / m1_3over5),
    "k=2": dict(base=math.sqrt(m2_3over5), required_upper_bound_Theta=1.0 / math.sqrt(m2_3over5)),
    "k=3": dict(base=m3_3over5 ** (1.0 / 3.0), required_upper_bound_Theta=1.0 / (m3_3over5 ** (1.0 / 3.0))),
}
noncryst = dict(
    direction=("m_n(s) <= m_k(s)^{n/k} < 1/alpha_n requires m_k(s)^{1/k} < 1/Theta, "
               "i.e. an UPPER bound Theta < 1/m_k(s)^{1/k}."),
    corridor_only=dict(theta_lo=THETA_LO, vartheta=VART,
                       lower_bound_on_1_over_Theta=1.0 / VART,
                       upper_bound_on_1_over_Theta=1.0 / THETA_LO),
    s_3over5_bases=bases,
    verdict=("CLOSED as a proof from the known corridor: every feasible base m_k(s)^{1/k} >= 1/vartheta, "
             "so 1/base <= vartheta; the required upper bound Theta < 1/base is not available "
             "(and for k=1 at s=3/5 it is already false since 101/31=3.2580645 < Theta_lo <= Theta). "
             "Non-crystallinity on (u1,1) remains OPEN; it would follow from a new upper bound "
             "Theta < 1/m_k(s)^{1/k} <= vartheta, which is the target itself, or from a different second-variation/global argument."),
    note_at_u1=("At s=u1, m_1=1/vartheta and m_n(u1)=vartheta^{-n}; a crystal tie occurs only if alpha_n^{1/n}=vartheta "
                "(equality branch), so the comparison is at the boundary and gives no strict exclusion either."),
)

# ---------------------------------------------------------------------------
# 2. Check the new all-n inequalities on the read-only phase-0 rows
# ---------------------------------------------------------------------------
with open(W1 / "inequality_tests.json") as _f:
    rows = json.load(_f)["rows"]
checks = []


def add(name, worst, count_fail, bad):
    checks.append(dict(name=name, max_violation=worst, failures=count_fail, examples=bad[:3]))


# identity checks / universal bounds
id_Iq_err = 0.0
id_Delta_err = 0.0
delta_vs_qx_margin = float("inf")
delta_vs_Lam_margin = float("inf")
eta_minus_Lam = float("inf")
env_low_margin = float("inf")
env_up_margin = float("inf")
Ln_upper_margin = float("inf")
Ln_lower_margin = float("inf")
collision_margin = float("inf")
var_low_margin = float("inf")
var_up_margin = float("inf")
bad = []
fail_counts = {k: 0 for k in ["Iq_envelope", "universal_Delta_Lam", "eta_ge_Lam",
                              "collision_c_le_m1mLam", "Var_bounds", "Ln_range"]}

for r in rows:
    n = r["n"]
    s = r["s"]
    Delta = r["Delta"]
    Lam = r["Lambda"]
    qx = r["qx"]
    eta = 1.0 - qx
    m = r["m"]
    Iq = r["Iq"]
    Vara = r["Vara"]
    L = -math.log(m)
    L1 = -math.log(m1(s))
    # identity I_q/n = Lambda ln s + L/n
    id_Iq_err = max(id_Iq_err, abs(Iq / n - (Lam * math.log(s) + L / n)))
    id_Delta_err = max(id_Delta_err, abs(Delta - (r["H"] + math.log(m)) / n))
    # universal: Delta >= ln(1/qx)/n >= -ln(1-Lam)/n >= Lam/n
    b_qx = math.log(1.0 / qx) / n
    b_lam = -math.log(1.0 - Lam) / n
    delta_vs_qx_margin = min(delta_vs_qx_margin, Delta - b_qx)
    delta_vs_Lam_margin = min(delta_vs_Lam_margin, Delta - b_lam)
    if Delta < b_qx - 1e-12 or Delta < b_lam - 1e-12 or Delta < Lam / n - 1e-12:
        fail_counts["universal_Delta_Lam"] += 1
        bad.append((n, s, Delta, b_qx, b_lam, Lam / n))
    eta_minus_Lam = min(eta_minus_Lam, eta - Lam)
    if eta < Lam - 1e-12:
        fail_counts["eta_ge_Lam"] += 1
    # I_q envelope: L1 - Lam ln(1/s) <= Iq/n <= ln vartheta - Lam ln(1/s)
    low = L1 - Lam * math.log(1.0 / s)
    up = math.log(VART) - Lam * math.log(1.0 / s)
    env_low_margin = min(env_low_margin, Iq / n - low)
    env_up_margin = min(env_up_margin, up - Iq / n)
    if Iq / n < low - 1e-10 or Iq / n > up + 1e-10:
        fail_counts["Iq_envelope"] += 1
    Ln_lower_margin = min(Ln_lower_margin, L / n - L1)
    Ln_upper_margin = min(Ln_upper_margin, math.log(VART) - L / n)
    if L / n < L1 - 1e-10 or L / n > math.log(VART) + 1e-10:
        fail_counts["Ln_range"] += 1
    # collision: c=||p||^2 = m qx <= m(1-Lam)
    collision_margin = min(collision_margin, (1.0 - Lam) - qx)
    if qx > 1.0 - Lam + 1e-12:
        fail_counts["collision_c_le_m1mLam"] += 1
    # variance bounds
    v_lo = (n * Lam) ** 2 * (1.0 / (1.0 - qx) - 1.0) if qx < 1.0 - 1e-15 else 0.0
    v_hi = n * n * Lam * (1.0 - Lam)
    var_low_margin = min(var_low_margin, Vara - v_lo)
    var_up_margin = min(var_up_margin, v_hi - Vara)
    if Vara < v_lo - 1e-9 or Vara > v_hi + 1e-9:
        fail_counts["Var_bounds"] += 1

# separate: at s=1 crystal rows Delta=Lambda=0, universal bound is 0>=0
# ---------------------------------------------------------------------------
# 3. S62/S65 exact strict-local KKT points (from phase-0 w4): universal bound
# ---------------------------------------------------------------------------
with open(W4 / "kkt_counterexample_eoh.json") as _f:
    kkt = json.load(_f)
kkt_checks = {}
for name in ["S62", "S65"]:
    d = kkt[name]
    Delta = d["Delta"]
    Lam = d["Lambda"]
    n = 3
    b_lam = -math.log(1.0 - Lam) / n
    kkt_checks[name] = dict(Delta=Delta, Lambda=Lam, bound_minus_log_1mLambda_over_n=b_lam,
                            margin=Delta - b_lam, holds=Delta >= b_lam,
                            ratio_Delta_over_sqrtLambda=d["ratio_Delta_over_sqrtLambda"])

# ---------------------------------------------------------------------------
# 4. Upper bounds on admissible TRMI/EOH constants from candidate rows
# ---------------------------------------------------------------------------
per_n = {}
for r in rows:
    if not r.get("in_window", False):
        continue
    n = r["n"]
    tr = r["ratios"]["Delta_over_Iq_per_n"]
    eo = r["Delta"] / math.sqrt(r["Lambda"]) if r["Lambda"] > 0 else None
    per_n.setdefault(n, []).append((r["s"], tr, eo))

const_summary = {}
for n, vals in per_n.items():
    tr_min = min(v[1] for v in vals)
    eo_min = min(v[2] for v in vals if v[2] is not None)
    const_summary[str(n)] = dict(n=n, min_TRMI_ratio=tr_min, min_EOH_ratio=eo_min,
                                 s_at_TRMI_min=min(vals, key=lambda v: v[1])[0],
                                 s_at_EOH_min=min([v for v in vals if v[2] is not None], key=lambda v: v[2])[0],
                                 n_points=len(vals))

out = dict(
    constants=dict(u1=U1, vartheta=VART, theta_lo=THETA_LO, L0=math.log(VART * U1)),
    non_crystallinity_competitor_analysis=noncryst,
    rows_summary=dict(
        n_rows=len(rows),
        identity_Iq_max_abs_err=id_Iq_err,
        identity_Delta_max_abs_err=id_Delta_err,
        min_margin_Delta_minus_ln1overqx_over_n=delta_vs_qx_margin,
        min_margin_Delta_minus_neg_ln1minusLambda_over_n=delta_vs_Lam_margin,
        min_margin_eta_minus_Lambda=eta_minus_Lam,
        min_margin_Iq_envelope_low=env_low_margin,
        min_margin_Iq_envelope_up=env_up_margin,
        min_margin_L_over_n_minus_L1=Ln_lower_margin,
        min_margin_lnvartheta_minus_L_over_n=Ln_upper_margin,
        min_margin_one_minus_Lambda_minus_qx=collision_margin,
        min_margin_Var_lower=var_low_margin,
        min_margin_Var_upper=var_up_margin,
        failure_counts=fail_counts,
        failure_examples=bad,
    ),
    checks=checks,
    kkt_S62_S65_universal_bound=kkt_checks,
    candidate_constant_upper_bounds=const_summary,
)
with open(OUT / "01_global_minimizer_lemmas.json", "w") as f:
    json.dump(out, f, indent=1)

print("non-crystallinity competitor direction: CLOSED from known corridor; bases at s=3/5:", {k:round(v["required_upper_bound_Theta"],6) for k,v in bases.items()}, "but Theta_lo=", THETA_LO)
print("row checks: identity errs", id_Iq_err, id_Delta_err, "failure_counts", fail_counts)
print("min margins: Delta-ln(1/qx)/n", delta_vs_qx_margin, " Delta+ln(1-Lam)/n", delta_vs_Lam_margin,
      " eta-Lam", eta_minus_Lam, " env_low", env_low_margin, " env_up", env_up_margin)
print("margin qx<=1-Lambda", collision_margin, " Var margins", var_low_margin, var_up_margin)
print("KKT S62/S65 universal bound margins:", kkt_checks)
print("candidate constant upper bounds (window rows):", const_summary)
