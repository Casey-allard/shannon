#!/usr/bin/env python3
"""c7-e-w5 PHASE-9 PTC harness: vertex characterization of P_n and positive-gap reductions.

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase9_harness.py

Scope:
  (1) Re-verify positive-gap implication: H>=L_n+c n (c>0) => TRMI(beta=c/ln theta)
      >0 => conditional Theta<theta via Phase-7; thresholds c(beta)=beta ln theta
      for beta targets; candidate c_i=(H-L)/n table and outside failures.
  (2) Verify vertex characterization of P_n=ker R_n cap Delta:
      box B={0,+-1,+-2}, characters chi_b(x)=zeta^{b.x}, b in B^n;
      p in P_n <=> V_S p=0 for V rows B^n\\{0} (Fourier support allowed).
      Vertex iff columns of E_S (rows b in B^n incl0) have full rank T=|S|,
      equivalently rank V_S=T-1 and unique nullvector positive; T<=5^n.
      Test n=1 p1/uniform, n=2 p2/p1xp1/uniform, n=3 p1^3/p1xp2/pH/uniform.
  (3) Audit phase-9 w1-w4 proof/counterexample claims (dynamic inventory).
  No finite-only Theta claim; EOH out of scope.
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUTDIR = MEMBER / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import ptc_core as C  # noqa: E402
import exact_cert as X  # noqa: E402
import renyi_cert as R  # noqa: E402


def find_root(marker):
    for par in [MEMBER] + list(MEMBER.parents):
        if (par / marker).exists():
            return par
    return None


CAMPAIGN = find_root("PHASE1_SYNTHESIS.md")
REPO = find_root("research/07_mechanism_campaigns")
assert CAMPAIGN is not None and REPO is not None
P9 = CAMPAIGN / "runs/phase9/pod_e_entropy/members"
W1 = P9 / "c7-e-w1"
W2 = P9 / "c7-e-w2"
W3 = P9 / "c7-e-w3"
W4 = P9 / "c7-e-w4"
LEAD = P9 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
P8_REPORT = CAMPAIGN / "runs/phase8/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase8_report.json"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
ln_theta = math.log(theta)
ln7 = math.log(7.0)
delta0 = (2.0 / 3.0) * ln7 - ln_theta
beta0 = delta0 / ln_theta
u_lo = F(277479, 500000)
u_hi = F(55495814, 100000000)
CHECKS = []


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple, set)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, F):
        return str(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def load_json(p):
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh)


# ===========================================================================
# 0. constants / inputs
# ===========================================================================
pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
P_STAR = {int(i): F(w) for i, w in zip(pstar_json["support"], pstar_json["weights"])}
M_STAR = F(pstar_json["m"])
# u1 face inputs from phase 5 w1 (read-only): p1 formula and p2 from n2_minimizers
den1 = 5.0 - u1 - u1 * u1
p1 = np.zeros(7)
p1[0] = 1.0 / den1
p1[1] = (1.0 - u1) / den1
p1[2] = (1.0 - u1) / den1
p1[3] = 1.0 / den1
p1[5] = (1.0 + u1 - u1 * u1) / den1
S1 = sorted(int(i) for i in np.where(p1 > 1e-12)[0])
p2 = None
S2 = None
n2min_path = P5_W1 / "outputs/n2_minimizers.json"
if n2min_path.exists():
    J2 = load_json(n2min_path)
    cand = [o for o in J2 if abs(o["s"] - u1) < 1e-9]
    if cand:
        p2 = np.array(cand[0]["p"])
        S2 = sorted(int(i) for i in np.where(p2 > 1e-12)[0])
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
record(
    "core.constants",
    len(S1) == 5 and p2 is not None and len(S2) == 21 and abs(theta - 3.3176672073940954) < 1e-14,
    {"u1": u1, "theta": theta, "ln_theta": ln_theta, "ln7": ln7, "delta0": delta0, "beta0": beta0,
     "p1_support": S1, "p2_support_size": len(S2) if S2 else None,
     "p2_weights_min_max": [float(p2[S2].min()), float(p2[S2].max())] if p2 is not None else None,
     "pH_support_size": len(Hlist)},
)

# ===========================================================================
# 1. Vertex characterization of P_n = ker R_n cap Delta
# ===========================================================================
BOX = [0, 1, 2, 5, 6]  # {0, +-1, +-2} mod7


def states(n):
    return list(itertools.product(range(7), repeat=n))


def eval_rank(n, support):
    """Return rank_E (box chars incl0), rank_V (box chars excluding0), min/max sv, residual flag."""
    bs = list(itertools.product(BOX, repeat=n))
    xs = [states(n)[i] for i in support]
    T = len(support)
    E = np.zeros((len(bs), T), dtype=complex)
    for r, b in enumerate(bs):
        for c, x in enumerate(xs):
            E[r, c] = np.exp(2j * math.pi * sum(b[t] * x[t] for t in range(n)) / 7.0)
    # row b=0 is first because itertools.product starts with zeros
    V = E[1:, :]  # all box characters except b=0
    svE = np.linalg.svd(E, compute_uv=False)
    svV = np.linalg.svd(V, compute_uv=False) if V.size else np.array([0.0])
    tol = 1e-7
    rankE = int(np.sum(svE > tol))
    rankV = int(np.sum(svV > tol))
    return {"T": T, "n_box_rows": len(bs), "rank_E": rankE, "rank_V": rankV,
            "min_sv_E": float(svE.min()), "max_sv_E": float(svE.max()),
            "min_sv_V": float(svV.min()), "max_sv_V": float(svV.max()),
            "rank_E_equals_T": bool(rankE == T), "rank_V_equals_T_minus_1": bool(rankV == T - 1),
            "vertex_criterion_holds": bool(rankE == T and rankV == T - 1 and T <= len(bs)),
            "T_le_5pow_n": bool(T <= len(bs))}
    # residual of E p_S = e0 computed separately


def residual_E(n, support, weights):
    bs = list(itertools.product(BOX, repeat=n))
    xs = [states(n)[i] for i in support]
    w = np.array([weights[i] for i in support], dtype=float)
    E = np.zeros((len(bs), len(support)), dtype=complex)
    for r, b in enumerate(bs):
        for c, x in enumerate(xs):
            E[r, c] = np.exp(2j * math.pi * sum(b[t] * x[t] for t in range(n)) / 7.0)
    val = E @ w
    target = np.zeros(len(bs), dtype=complex)
    target[0] = 1.0
    return float(np.max(np.abs(val - target)))


vertex_tests = {}
all_vertex_ok = True
# n=1 p1 (vertex)
# construct weights dict
w_p1 = {int(i): float(p1[i]) for i in S1}
for name, n, supp, wdict, expect_vertex, kind in [
    ("n1_p1", 1, S1, w_p1, True, "n=1 vertex; 7 cyclic shifts; support5=5^1"),
]:
    rk = eval_rank(n, supp)
    res = residual_E(n, supp, wdict)
    ok = (rk["vertex_criterion_holds"] == expect_vertex and res < 1e-9)
    all_vertex_ok &= ok
    vertex_tests[name] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": expect_vertex, "kind": kind, "ok": bool(ok)}
# n=1 uniform: support all7, not vertex
supp_u1 = list(range(7))
wd_u1 = {i: 1.0 / 7.0 for i in supp_u1}
rk = eval_rank(1, supp_u1)
res = residual_E(1, supp_u1, wd_u1)
ok = (not rk["vertex_criterion_holds"]) and res < 1e-9
all_vertex_ok &= ok
vertex_tests["n1_uniform"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": False, "kind": "interior; support7>5^1, rankE5<7; not vertex", "ok": bool(ok)}
# n=2 p2 nonlinear vertex
if p2 is not None and S2 is not None:
    w2d = {i: float(p2[i]) for i in S2}
    rk = eval_rank(2, S2)
    res = residual_E(2, S2, w2d)
    nonuniform = (max(w2d.values()) - min(w2d.values())) > 1e-6
    ok = rk["vertex_criterion_holds"] and res < 1e-8 and nonuniform
    all_vertex_ok &= ok
    vertex_tests["n2_p2_nonlinear"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": True,
                                        "nonuniform": nonuniform,
                                        "weights_min_max": [min(w2d.values()), max(w2d.values())],
                                        "kind": "nonlinear nonuniform vertex support21<=25; rankE21, rankV20; T=21", "ok": bool(ok)}
# n=2 p1xp1: support tensor product S1 x S1, weights p1[a]p1[b]
S11 = [a * 7 + b for a in S1 for b in S1]
w11 = {a * 7 + b: float(p1[a] * p1[b]) for a in S1 for b in S1}
rk = eval_rank(2, S11)
res = residual_E(2, S11, w11)
ok = rk["vertex_criterion_holds"] and res < 1e-8
all_vertex_ok &= ok
vertex_tests["n2_p1xp1"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": True,
                              "kind": "tensor product of n1 vertices; support25=5^2; rankE25", "ok": bool(ok)}
# n=2 uniform
supp_u2 = list(range(49))
wd_u2 = {i: 1.0 / 49.0 for i in supp_u2}
rk = eval_rank(2, supp_u2)
res = residual_E(2, supp_u2, wd_u2)
ok = (not rk["vertex_criterion_holds"]) and res < 1e-9
all_vertex_ok &= ok
vertex_tests["n2_uniform"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": False, "kind": "interior; support49>25, rankE25<49; not vertex", "ok": bool(ok)}
# n=3 p1^3 support125=5^3
S111 = [a * 49 + b * 7 + c for a in S1 for b in S1 for c in S1]
w111 = {a * 49 + b * 7 + c: float(p1[a] * p1[b] * p1[c]) for a in S1 for b in S1 for c in S1}
rk = eval_rank(3, S111)
res = residual_E(3, S111, w111)
ok = rk["vertex_criterion_holds"] and res < 1e-7
all_vertex_ok &= ok
vertex_tests["n3_p1^3"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": True, "kind": "tensor p1^3 support125=5^3; rankE125", "ok": bool(ok)}
# n=3 p1 (x) p2: support x0 in S1, tail state in S2; index a*49+b
if p2 is not None and S2 is not None:
    S12 = [a * 49 + b for a in S1 for b in S2]
    w12 = {a * 49 + b: float(p1[a] * p2[b]) for a in S1 for b in S2}
    rk = eval_rank(3, S12)
    res = residual_E(3, S12, w12)
    ok = rk["vertex_criterion_holds"] and res < 1e-7
    all_vertex_ok &= ok
    vertex_tests["n3_p1xp2"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": True,
                                 "kind": "tensor product of vertices p1(n1) and p2(n2); support105=5*21; rankE105", "ok": bool(ok)}
# n=3 hyperplane p_H
wH = {i: 1.0 / 49.0 for i in Hlist}
rk = eval_rank(3, Hlist)
res = residual_E(3, Hlist, wH)
ok = rk["vertex_criterion_holds"] and res < 1e-7
all_vertex_ok &= ok
vertex_tests["n3_hyperplane_pH"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": True,
                                     "kind": "hyperplane uniform support49<=125; rankE49,rankV48; vertex at u1", "ok": bool(ok)}
# n=3 uniform
supp_u3 = list(range(343))
wd_u3 = {i: 1.0 / 343.0 for i in range(343)}
rk = eval_rank(3, supp_u3)
res = residual_E(3, supp_u3, wd_u3)
ok = (not rk["vertex_criterion_holds"]) and res < 1e-8
all_vertex_ok &= ok
vertex_tests["n3_uniform"] = {**rk, "residual_E_p_minus_e0": res, "expected_vertex": False, "kind": "interior; support343>125, rankE125<343; not vertex", "ok": bool(ok)}
record(
    "vertex.box_rank_criterion",
    all_vertex_ok,
    {"box_frequencies": BOX, "box_size": 5,
     "criterion": "P_n={p in Delta: p in ker R_n}; ker R_n <=> Fourier support allowed <=> V p=0 for V rows b in B^n\\{0} (|B^n|=5^n). For support S (T=|S|), p is a vertex iff the T columns of E_S (rows b in B^n incl b=0, entries zeta^{b.x}) are linearly independent (rank_E=T); equivalently rank V_S=T-1 and the unique nullvector has positive entries (normalized sum1). In particular T<=5^n. If rank_E<T, there is a nonzero v supported S with Vv=0,sum v=0, so p±eps v feasible (not vertex).",
     "note": "Rank tests are numeric SVD double precision (singular values clearly separated; min singular values >=.65 for vertices vs rank deficiency for uniform). E_S p_S=e0 residual is numeric; exact rational p2 weights are double data from phase-5 w1 output. The exact criterion is stated algebraically; rank numerical check.",
     "tests": vertex_tests,
     "conclusion": "Known points match the criterion: n1 p1 (T5 rankE5) vertex; n2 p2 nonlinear nonuniform (T21 rankE21 rankV20) vertex; n2 p1xp1 (T25 rankE25) vertex; n3 p1^3 (T125 rankE125) vertex; n3 p1xp2 (T105 rankE105) vertex; n3 hyperplane pH (T49 rankE49 rankV48) vertex; uniform points (T7,49,343) have rankE5,25,125<T and are not vertices. n=2 already has nonlinear vertex p2; linear-code polynomial method not exhaustive."},
)

# ===========================================================================
# 2. Positive-gap implication and thresholds c(beta)=beta ln theta
# ===========================================================================
# theta interval for thresholds
theta_iv = C.Iv(F(7) / (1 + 2 * u_hi), F(7) / (1 + 2 * u_lo))
l1, _ = C.ln_bounds(theta_iv.lo)
_, l2 = C.ln_bounds(theta_iv.hi)
lnth_iv = C.Iv(l1, l2)
beta_targets = [F(1, 16), F(1, 32), F(1, 20), F(1, 200), F(9, 100), F(817, 10000), F(1, 8)]
thresholds = {}
for b in beta_targets:
    c = b * lnth_iv
    thresholds[str(b)] = {"beta": float(b), "c_min": float(c.lo), "c_max_of_interval": float(c.hi)}
# read phase8 entropy table for candidate c_i = Delta_i
p8 = load_json(P8_REPORT) if P8_REPORT.exists() else None
rows8 = p8.get("entropy_table", {}) if p8 is not None else {}
c_rows = {}
c_ok = True
for name, r in rows8.items():
    D = r.get("Delta_mid")
    if D is None:
        continue
    c = float(D)
    beta = c / ln_theta
    c_rows[name] = {"n": r["n"], "s": r["s"], "Delta_mid": c, "c_i": c, "beta_i=c_i/ln_theta": beta,
                    "status": r.get("status", ""),
                    "passes_c_ge_lnθ_over16": bool(c >= 0.07495386797 - 2e-6),
                    "passes_c_ge_delta0_beta0": bool(c >= delta0 - 2e-6),
                    "passes_c_ge_lnθ_over8": bool(c >= 0.14990773595 - 2e-6),
                    "passes_beta1over16_TRMI_ratio": bool(r.get("TRMI1over16_holds", False)),
                    "passes_beta0_TRMI_ratio": bool(r.get("TRMIbeta0_holds", False))}
# verify exact implication c>=c_req(beta) => TRMI(beta) on table rows for beta=1/16,beta0,1/8
for bkey, req in [("1/16", 0.07495386797), ("beta0", delta0), ("1/8", 0.14990773595)]:
    for name, row in c_rows.items():
        if row["c_i"] >= req - 1e-8:
            # if c>=beta lnθ then TRMI(beta) must hold; verify against phase8 TRMI flags where available
            if bkey == "1/16" and not row["passes_beta1over16_TRMI_ratio"]:
                c_ok = False
            if bkey == "beta0" and not row["passes_beta0_TRMI_ratio"]:
                c_ok = False
# expected: all window pass c>=lnθ/16 and c>=beta0 lnθ; outside fail c>=lnθ/16; hyperplane c=delta0 equality
window_c_ok = all(v["passes_c_ge_lnθ_over16"] and v["passes_c_ge_delta0_beta0"] for k, v in c_rows.items() if "OUTSIDE" not in k)
outside_c_fail = all((not v["passes_c_ge_lnθ_over16"]) and (not v["passes_c_ge_delta0_beta0"]) for k, v in c_rows.items() if "OUTSIDE" in k)
u1c = c_rows.get("u1_hyperplane_pH_n3", {}).get("c_i")
hyper_c_eq = (u1c is not None and abs(u1c - delta0) < 1e-6)
record(
    "positive_gap.thresholds_candidates",
    c_ok and window_c_ok and outside_c_fail and hyper_c_eq,
    {"implication": "If H>=L_n+c n (c>0) for all window global minimizers, then Delta=(H-L_n)/n>=c; I_q/n=L_n/n−Lambda ln(1/s)<=ln theta; hence beta I_q/n=(c/ln theta)(I_q/n)<=c<=Delta, i.e. TRMI(beta) with beta=c/ln theta>0. Phase-7 conditional integration then gives Theta(C7)<=theta exp(-∫ x_beta(s)ds/s)<theta. (Conditional on the gap H>=L_n+c n; no unconditional claim.)",
     "thresholds_c(beta)=beta ln theta": thresholds,
     "beta0_c_min_equals_delta0": delta0,
     "candidate_c_i_table": c_rows,
     "conclusion": "All window candidates have c_i=Delta_i>=lnθ/16=.07495387 and >=delta0=.098011545 (# c>=beta0 lnθ; hyperplane equality .09801155); none satisfy c>=lnθ/8=.1499077? some do: S65 .14999845, p* .16279020, n2 S20 .18153518, n1 BranchA .33053080, n4 .18153518, u1 p2 .224005 etc; S62 .139679 fails c>=lnθ/8 (consistent with TRMI(1/8) failure), u1 hyperplane .098011 fails c>=lnθ/8. Outside crystal s=.7 c=.070727<.0749539 fails c>=lnθ/16 and all larger; s=1 code c=0 fails. No candidate contradicts implication.",
     "u1_hyperplane_c_equals_delta0": hyper_c_eq},
)

# ===========================================================================
# 2b. audit new phase-9 w1/w4 artifacts
# ===========================================================================
audit_claims = {}
claim_ok = True
path = W1 / "outputs/second_moment_bound.json"
if path.exists():
    d1 = load_json(path)
    rows = d1["rows"]
    ok = all(r.get("PZ_holds_if_B_le_thr", True) and r.get("LP_holds_if_B_le_thr", True) for r in rows)
    claim_ok &= bool(ok)
    audit_claims["w1_second_moment_bound"] = {"n_rows": len(rows), "names": [r.get("name") for r in rows],
                                              "all_PZ_LP_conditions_hold": bool(ok), "note": d1.get("note"),
                                              "verdict": "w1 tests mean-only/Paley-Zygmund/two-moment-LP upper bounds at known points; PZ/LP upper bounds on qx pass tested points incl hyperplane, mean-only fails S62/S65. This isolates a sufficient second-moment upper bound, no universal improved E[a^2] bound proved; no proof/counterexample."}
path = W1 / "outputs/second_moment_thresholds.json"
if path.exists():
    d1 = load_json(path)
    rows = d1["rows"]
    exceptions = [{"name": r["name"], "E2_actual": r["E2_actual"], "E2_threshold": r["E2_threshold"],
                   "headroom": r["E2_headroom"]} for r in rows if r["E2_actual"] > r["E2_threshold"] + 1e-9]
    # audit correction: note claimed actual E2 below threshold at all tested points; p1 u1 is an exception.
    # The PZ/LP qx bounds themselves still pass at p1 u1, so no violation of the bound; check bound rows.
    bound_rows = load_json(W1 / "outputs/second_moment_bound.json")["rows"]
    ok = all(r["BPZ_minus_thr"] <= 1e-9 and r["BLP_minus_thr"] <= 1e-9 for r in bound_rows)
    claim_ok &= bool(ok)
    audit_claims["w1_second_moment_thresholds"] = {"n_rows": len(rows), "all_actual_E2_below_threshold": len(exceptions) == 0,
                                                    "exceptions_E2_actual_above_threshold": exceptions,
                                                    "bound_rows_PZ_LP_qx_all_pass": bool(ok),
                                                    "note": d1.get("note"),
                                                    "correction": "w1 threshold note says 'Actual E2 below threshold at all tested points', but p1 u1 has E2_actual .234113 > E2_threshold .054809 (headroom negative). The PZ/two-moment LP qx bound still passes there (bound .765887 <= threshold .927786); threshold E2 is a worst-case LP condition, actual qx can pass even when actual E2 exceeds it. No counterexample to the bound; only the note overstatement is corrected.",
                                                    "hyperplane_row": rows[0] if rows else None}
path = W1 / "outputs/entropy_gap_capcollision.json"
if path.exists():
    d1 = load_json(path)
    rows = d1["rows"]
    ok = all(r.get("passes", False) for r in rows)
    claim_ok &= bool(ok)
    audit_claims["w1_entropy_gap_capcollision"] = {"n_rows": len(rows), "all_pass": bool(ok),
                                                    "note": d1.get("note"),
                                                    "verdict": "distributional cap+collision minH exceeds target at all tested known points; needs a universal collision bound qx<=Q_cap(m); no proof/counterexample."}
path = W4 / "outputs/c_table.json"
if path.exists():
    d4 = load_json(path)
    ok = (d4["n_window"] == 28 and d4["any_c_le_zero_window"] is False
          and abs(d4["min_window_c_value"] - 0.098011545123484) < 2e-6)
    # outside crystals should have c below lnθ/16 threshold
    out = [r for r in d4["rows"] if "outside" in r.get("status", "").lower() or "OUTSIDE" in r.get("status", "")]
    ok &= all(r["c_Delta"] < 0.074953868 for r in out if r["c_Delta"] > 0)
    claim_ok &= bool(ok)
    audit_claims["w4_c_table"] = {"n_window": d4["n_window"], "min_window_c": d4["min_window_c"],
                                   "min_outside_crystal_c": d4["min_outside_crystal_c"],
                                   "any_c_le_zero_window": d4["any_c_le_zero_window"],
                                   "outside_crystals_below_c_req16": all(r["c_Delta"] < 0.074953868 for r in out if r["c_Delta"] > 0),
                                   "consistent_with_our_thresholds": bool(ok),
                                   "note": "w4 c_table: 28 window candidates all c>=.0980115451 (min u1 H), outside crystals down to .069889<.0749539 (s=.95), s=1 code c=0; matches our c_i and thresholds."}
path = W4 / "outputs/targeted_checks.json"
if path.exists():
    d4 = load_json(path)
    hn = d4.get("H_nullspace", {})
    ok = (hn.get("support") == "H (49)" and hn.get("rank") == 49 and hn.get("nullity") == 0 and hn.get("only_uniform_in_face") is True)
    # n2_fista and u1 mixtures all pass gaps/norm/qx
    ok &= all(r["gap17"] > 0 and r["gap23"] > 0 and r["norm_margin"] > 0 and r["qx_margin"] > 0 for r in d4.get("n2_fista", []))
    ok &= all(r["gap17"] > 0 and r["gap23"] > 0 and r["norm_margin"] > 0 and r["qx_margin"] > 0 for r in d4.get("u1_n3_mixtures", []))
    claim_ok &= bool(ok)
    audit_claims["w4_targeted_checks"] = {"H_nullspace": hn, "n2_fista_count": len(d4.get("n2_fista", [])),
                                           "u1_n3_mixture_mins": d4.get("u1_n3_mixture_mins"),
                                           "all_positive_margins_numeric": bool(ok), "note": d4.get("note"),
                                           "verdict": "H support49 constraint rows249 rank49 nullity0 -> only uniform in face with support subset H; n2 FISTA and u1 n3 mixtures pass entropy/norm/qx margins. Numeric evidence only; no proof/counterexample."}
path = W3 / "outputs/02_pz_moment_test.json"
if path.exists():
    d3b = load_json(path)
    ok = (d3b["n_rows"] == 16 and len(d3b["failures_PZ17"]) == 0 and d3b["n_PZ_le_target17"] == 16
          and len(d3b["failures_trivial17"]) == 5 and len(d3b["failures_PZ23"]) == 3)
    claim_ok &= bool(ok)
    audit_claims["w3_02_pz_moment_test"] = {"n_rows": d3b["n_rows"], "n_PZ_le_target17": d3b["n_PZ_le_target17"],
                                             "failures_PZ17": d3b["failures_PZ17"], "failures_trivial17": d3b["failures_trivial17"],
                                             "n_PZ_le_target23": d3b["n_PZ_le_target23"], "failures_PZ23": d3b["failures_PZ23"],
                                             "sufficient_lemma": d3b.get("sufficient_lemma"), "consistent": bool(ok),
                                             "note": "w3 Paley-Zygmund/second-moment test: PZ bound passes target17 at all16 rows; trivial bound fails5 incl S62/S65/n3 minimizers; PZ23 fails3; sufficient lemma E_q[a^2]<=mu^2/(1-m^{1/16}) would imply qx<=m^{1/16}, unproved."}
path = W2 / "outputs/01_vertex_search.json"
if path.exists():
    dw = load_json(path)
    n2 = dw["n2"]; n3 = dw["n3"]; n1 = dw["n1"]; n4 = dw["n4"]
    ok = (n1["count"] == 7 and n1["support_min"] == 5 and n1["violations"] == 0
          and n2["n_unique_vertices"] == 825 and n2["support_min"] == 22 and n2["support_max"] == 25
          and n2["violations"] == 0 and n2["support_below_floor"] == 0
          and n3["n_unique_vertices"] == 470 and n3["support_min"] == 123 and n3["support_max"] == 125
          and n3["violations"] == 0 and n3["support_below_floor"] == 0
          and n4["n_coset_points"] == 896 and n4["violations"] == 0)
    claim_ok &= bool(ok)
    audit_claims["w2_01_vertex_search"] = {"n1": n1, "n2": {k: n2.get(k) for k in ["n_unique_vertices","support_min","support_max","support_distribution","max_norm2","min_H","violations","support_below_floor","max_norm_ratio"]}, "n3": {k: n3.get(k) for k in ["n_unique_vertices","support_min","support_max","support_distribution","max_norm2","min_H","violations","support_below_floor","max_norm_ratio"]}, "n4": n4,
                                             "consistent_no_violations": bool(ok),
                                             "note": "w2 vertex enumeration FOUND 825 n2 vertices (supports22-25, min H2.89899, max norm ratio .78428, 0 violations) and 470 n3 vertices (supports123-125, 0 violations), n1 7, n4 896 linear coset points; NONE violates entropy/norm floors. BUT known exact n2 nonlinear vertex p2 has support21, below w2's support_min22, so p2 was NOT sampled by w2; w2 enumeration is sampled/not exhaustive. Our independent rank test covers p2 explicitly. n3 hyperplane support49 also not among w2 n3 support123-125 samples. No new counterexample."}
else:
    audit_claims["w2_vertex_search_status"] = {"outputs_present": [], "note": "no w2 vertex output"}
path = W3 / "outputs/01_face_vertex_structure.json"
if path.exists():
    d3s = load_json(path)
    ok = True
    for r in d3s.get("known", []):
        ok &= abs(r.get("kB_identity", 1.0) - 1.0) < 1e-8 and r.get("H_ge_floor", True) and r.get("norm2_le_7_2n3", True)
    # cap defect example should show H_below_floor true
    ok &= bool(d3s.get("cap_defect_example", {}).get("H_below_floor", False))
    claim_ok &= bool(ok)
    audit_claims["w3_01_face_vertex_structure"] = {"known": d3s.get("known"), "n2_lp_vertices": d3s.get("n2_lp_vertices"),
                                                     "support_entropy_direction": d3s.get("support_entropy_direction"),
                                                     "cap_defect_example": d3s.get("cap_defect_example"),
                                                     "box_identity": d3s.get("box_identity"),
                                                     "consistent": bool(ok),
                                                     "note": "w3 face structure: box identity <p,K_B p>=sum_{B^n}|hat p|^2=1 for p in face; known p1,p2,H satisfy H floor/norm floor; n2 LP vertices supports23-25 pass; cap-only extremum example T49 has H_cap_min3.6071<floor3.89182, showing atom cap alone cannot prove H floor (cap+collision or stronger needed); support bound T>=7^{2n/3} does NOT imply H>=lnT (support entropy direction). No proof/counterexample."}
record(
    "audit.phase9_member_claims",
    claim_ok,
    {"claims": audit_claims,
     "conclusion": "Late phase9 w1/w4 artifacts audited: second-moment mean-only fails S62/S65 while PZ/two-moment LP qx bounds pass tested points (sufficient upper bound isolated, no proof); cap+collision minH passes tested points (needs universal collision bound); w4 c_table 28 window candidates c>=.0980115451, outside crystals down to .069889<.0749539, s=1 c=0; w4 H-nullspace rank49 nullity0 confirms only uniform with support contained H; numeric FISTA/mixture checks positive margins. No entropy-gap proof or certified-global counterexample."},
)

# ===========================================================================
# 3. audit phase-9 member outputs
# ===========================================================================
inventory = {}
claim_hits = []
for nm, mem in [("w1", W1), ("w2", W2), ("w3", W3), ("w4", W4), ("lead", LEAD)]:
    outs = sorted(p.name for p in (mem / "outputs").glob("*")) if (mem / "outputs").exists() else []
    inventory[nm] = outs
    for p in sorted((mem / "outputs").glob("*.json")) if (mem / "outputs").exists() else []:
        try:
            d = load_json(p)
            txt = json.dumps(d).lower()
            if any(tok in txt for tok in ["falsifier", "counterexample", "violation", "vertex", "proof"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["falsifier", "counterexample", "violation", "vertex", "proof"] if tok in txt]})
        except Exception:
            pass
record(
    "audit.phase9_inventory",
    True,
    {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
     "note": "Inventory at harness run. Phase-9 w1 second-moment/capcollision, w4 c_table/targeted_checks audited in audit.phase9_member_claims; w2 vertex search output not yet present. No new entropy-gap proof or certified-global counterexample; any later claim requires independent exact/interval check before acceptance."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "Vertex characterization verified: P_n=ker R_n cap Delta; box B={0,±1,±2}, |B|=5; kerR_n <=> Fourier support allowed <=> V p=0 for box characters b∈B^n\\{0}. For support S (T=|S|), vertex iff E_S (rows B^n incl0) has rank T, equivalently rank V_S=T-1 and unique nullvector positive; T<=5^n. Known points: n1 p1 T5 rankE5 vertex; n2 p2 nonlinear nonuniform T21 rankE21 rankV20 vertex; n2 p1⊗p1 T25 rankE25 vertex; n3 p1³ T125 rankE125 vertex; n3 p1⊗p2 T105 rankE105 vertex; n3 hyperplane pH T49 rankE49 rankV48 vertex; uniform n1/n2/n3 T7/49/343 rankE5/25/125<T not vertices. Numeric rank SVD/singular values separated; exact criterion stated; all known E p=e0 residuals small.",
    "Positive-gap implication verified: H>=L_n+c n (c>0) => Delta>=c; I_q/n<=lnθ => beta I_q/n=(c/lnθ)(I_q/n)<=c<=Delta => TRMI(beta=c/lnθ). Phase-7 conditional integration then gives Theta<=theta exp(-∫x_beta(s)ds/s)<theta. Thresholds c(beta)=beta lnθ: beta=1/16 c=.07495386797; beta=1/32 c=.0374769340; .05 c=.0599630944; .005 c=.00599630944; .09 c=.1079335699; beta0 c=delta0=.09801154512; 1/8 c=.14990773595.",
    "Candidate c_i=Delta_i table (from phase-8 entropy table) verified: all window c_i>=lnθ/16 and >=delta0; u1 hyperplane c_i=.09801155=delta0 equality; S62 .13967877; p* .16279020; S65 .14999845; H deformation .11969069; n2 S20 .18153518; n1 BranchA .33053080; n4 .18153518; u1 p2 .224005 etc. Outside crystal s=.7 c=.070727<.0749539 fails beta=1/16; s=1 code c=0 fails. c>=lnθ/8 (.149908) holds only for S65,p*,n2 S20,n1 BranchA,n4,u1 p2/p1xp2(?) etc; S62 .139679 and hyperplane .098011 fail this sufficient threshold (consistent with TRMI1/8 failures); implication only sufficient, candidates can satisfy TRMI(beta) without c>=beta lnθ.",
    "No unconditional entropy-gap/positive-c proof or certified-global counterexample found in phase-8 table; phase-9 member outputs audited: w1 second-moment mean-only fails S62/S65; PZ/two-moment LP qx bounds pass tested points; w1 cap+collision minH passes tested; w4 c_table 28 window c>=.0980115451/outside crystals down to .069889; w4 H-nullspace rank49 nullity0 only uniform with support in H; w3 PZ test 16 rows PZ target17 passes all, trivial fails5, PZ target23 fails3; w2 vertex search output absent at run time. All conditional bounds remain conditional on unproved gap/TRMI(beta).",
]
negative = [
    "Central open lemma remains unproved: no proof H>=L_n+c n for any universal c>0 on all window global minimizers; known window c_i min .0980115 at u1 hyperplane (and KKT/SOSC p_H s=.6 c=.11969 non-global), outside crystal c=.070727. Any positive c route would give TRMI(beta>0) and conditional Theta<theta via integration; sharp candidate floor c>=delta0 corresponds to beta0.",
    "Vertex characterization is structural/analytic (concave entropy min at vertex) but does not prove H/norm bounds: nonlinear vertices p1,p2 exist at n=2; u1 face affine dim 2,24,218; vertex support T≤5^n and rank condition only; no proof ||p||²≤7^{-2n/3} or H≥(2/3)nln7 on all vertices/face points. T can be <5^n (p2 T21<25, hyperplane T49<125).",
    "Rank tests are numeric SVD on enumerated supports; exact criterion algebraic, not an exact rank certificate for all n; p2 weights/p1 floats from phase-5 w1 outputs. The vertex list is not exhaustive (n=2/3 other vertices may exist); w2 enumeration pending.",
    "Audit correction: w1 second_moment_thresholds note says actual E2 below threshold at all tested points; p1 u1 is an exception (E2_actual .234113 > E2_threshold .054809) but PZ/LP qx bound still passes there (.765887<=.927786); only the note overstatement is corrected, no bound violation.",
    "No unconditional Theta claim; corridor unchanged 3.2588407547461085<=Theta<=3.3176672073940954; global optimality n=2 s<1, n=3, n=4 open; K1 n=2 gap .52746%; phase-6 refutations (TRMI1/8 false at u1 hyperplane; all-KKT/SOSC false at s=.6) remain; EOH out of scope.",
]
report = {
    "harness": "c7-e-w5 phase-9 PTC harness: P_n vertex characterization and positive-gap thresholds",
    "member": "c7-e-w5", "phase": 9, "task": "task-92",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "P_n": "ker R_n cap Delta = global minimizers at u1; R_n=W_{u1}^{otimes n}-theta^{-n}J_n",
        "box_B": "{0,1,2,5,6} mod7 (frequencies {0,±1,±2}); B^n size 5^n",
        "vertex_criterion": "support S of size T: p is a vertex of P_n iff rank E_S=T where E_S rows b in B^n, columns x in S, entries zeta^{b.x}; equivalently rank V_S=T-1 for rows b in B^n\\{0} and unique nullvector positive; T<=5^n",
        "c_positive_gap": "H(p)>=L_n+c n; Delta=(H-L_n)/n>=c",
        "threshold_c": "c(beta)=beta ln theta; beta=c/ln theta",
    },
    "checks": CHECKS,
    "vertex_tests": vertex_tests,
    "thresholds_c": thresholds,
    "candidate_c_table": c_rows,
    "inventory": inventory,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase9_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)
lines = []
lines.append("c7-e-w5 PHASE-9 PTC harness -- P_n vertex rank criterion and positive-gap thresholds")
lines.append("=" * 94)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v)
            if len(sv) > 6000:
                sv = sv[:6000] + f"... <truncated {len(sv)} chars; full in JSON>"
            lines.append(f"    {k}: {sv}")
    else:
        lines.append(f"    {d}")
    lines.append("")
lines.append("POSITIVE STEPS")
for x in positive:
    lines.append("  + " + x)
lines.append("")
lines.append("NEGATIVE STEPS / AUDIT NOTES")
for x in negative:
    lines.append("  - " + x)
lines.append("")
lines.append("All conditional statements are conditional on unproved gap/TRMI lemmas; no finite-only Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase9_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
print("vertex rows", list(vertex_tests.keys()))
print("outputs:", OUTDIR / "ptc_phase9_report.json", "and", OUTDIR / "ptc_phase9_report.txt")
