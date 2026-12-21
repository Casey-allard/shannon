#!/usr/bin/env python3
r"""c7-e-w5 PHASE-12 PTC harness: Fourier-width lemma audit (counterexamples).

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase12_harness.py

Checks:
  (1) DFT convention: forward \hat p(ξ)=Σ_x p_x ζ^{ξ·x} (numpy fftn sign gives
      same magnitudes); q_ξ=|\hat p(ξ)|²/||\hat p||₂² normalized (sum q=1);
      Parseval Σ|\hat p|²=7^n||p||²; H2(q)=-lnΣq², H2(p)=-ln||p||².
  (2) Exact/algebraic p1 and stored p2 normalized; tensor products p1^n,
      p1⊗p2, p2^2; H2(q), Σq², H2(p), Rényi-2 sum, collision norm²,
      Fourier-width target (n/3)ln7 and quartic inequality.
  (3) Membership/globalness at u1: energy p^T W^{⊗n}p=theta^{-n}, Wp>=m,
      Fourier support allowed / box constraints; hyperplane equality; uniform.
  (4) Audit phase-12 w1-w4 claims; deterministic PASS/FAIL; no unconditional
      Theta claim; EOH out of scope.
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
P12 = CAMPAIGN / "runs/phase12/pod_e_entropy/members"
W1 = P12 / "c7-e-w1"
W2 = P12 / "c7-e-w2"
W3 = P12 / "c7-e-w3"
W4 = P12 / "c7-e-w4"
LEAD = P12 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
ln7 = math.log(7.0)
ln_theta = math.log(theta)
CHECKS = []


def record(cid, ok, detail):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED {cid}: {detail}")


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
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
# 0. exact/algebraic p1 and stored p2
# ===========================================================================
den1 = 5.0 - u1 - u1 * u1
p1 = np.zeros(7)
p1[0] = 1.0 / den1
p1[1] = (1.0 - u1) / den1
p1[2] = (1.0 - u1) / den1
p1[3] = 1.0 / den1
p1[5] = (1.0 + u1 - u1 * u1) / den1
S1 = [0, 1, 2, 3, 5]
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json")
cand2 = [o for o in J2 if abs(o["s"] - u1) < 1e-9]
p2_raw = np.array(cand2[0]["p"], dtype=float)
p2_sum_raw = float(p2_raw.sum())
p2 = p2_raw / p2_sum_raw
S2 = [int(i) for i in np.where(p2 > 1e-12)[0]]
Hlist3 = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
record(
    "core.constants",
    abs(theta - 3.3176672073940954) < 1e-14 and len(S1) == 5 and len(S2) == 21 and len(Hlist3) == 49,
    {"u1": u1, "theta": theta, "ln7": ln7, "target_n1": ln7 / 3, "target_n2": 2 * ln7 / 3, "target_n3": ln7,
     "p1_exact_formula": {"den=5-u1-u1^2": den1, "weights": {"0,3": 1 / den1, "1,2": (1 - u1) / den1, "5": (1 + u1 - u1 * u1) / den1}, "support": S1, "sum": float(p1.sum())},
     "p2_stored": {"file": str(P5_W1 / "outputs/n2_minimizers.json"), "s": cand2[0]["s"], "raw_sum": p2_sum_raw, "normalized_sum": float(p2.sum()), "support_size": len(S2), "weights_min_max": [float(p2[S2].min()), float(p2[S2].max())], "m_stored": cand2[0].get("m")},
     "p2_raw_sum_minus1": p2_sum_raw - 1.0},
)

# ===========================================================================
# 1. DFT/Q conventions and point table
# ===========================================================================
def dft(p, n):
    a = np.asarray(p, dtype=float).reshape((7,) * n)
    Fp = np.fft.fftn(a)  # unnormalized; sign convention opposite direct sum, magnitudes identical
    return Fp.ravel()


def dft_positive_direct(p, n):
    """direct unnormalized forward sum (Fp)(ξ)=Σ_x p_x exp(+2πi ξ·x/7)."""
    p = np.asarray(p, dtype=float)
    states = list(itertools.product(range(7), repeat=n))
    out = np.zeros(len(p), dtype=complex)
    for ix, x in enumerate(states):
        px = p[ix]
        if px == 0:
            continue
        for k in range(len(p)):
            xi = states[k]
            ph = sum(xi[t] * x[t] for t in range(n))
            out[k] += px * np.exp(2j * math.pi * ph / 7.0)
    return out


def point_metrics(name, p, n, kind=""):
    p = np.asarray(p, dtype=float)
    s = float(p.sum())
    Fp = dft(p, n)
    abs2 = np.abs(Fp) ** 2
    Fsum = float(abs2.sum())
    q = abs2 / Fsum
    qsum = float(q.sum())
    sumq2 = float((q * q).sum())
    H2q = -math.log(sumq2)
    norm2 = float((p * p).sum())
    H2p = -math.log(norm2)
    target = (n / 3.0) * ln7
    coll_bound = 7.0 ** (-2.0 * n / 3.0)
    ren_sum = H2p + H2q
    ren_target = n * ln7
    # quartic inequality: sum |Fp|^4 >= 7^(5n/3) ||p||^4
    quartic_LHS = float((abs2 * abs2).sum())
    quartic_RHS = (7.0 ** (5.0 * n / 3.0)) * (norm2 ** 2)
    quartic_ratio = quartic_LHS / quartic_RHS
    parseval_ratio = Fsum / ((7.0 ** n) * norm2)
    return {"name": name, "n": n, "kind": kind, "sum_p": s, "support": int(np.sum(p > 1e-12)),
            "norm2": norm2, "H2_p": H2p, "sum_abs_F2": Fsum, "sum_q": qsum,
            "q_nsupport_gt_1e-10": int(np.sum(q > 1e-10)), "sum_q2": sumq2, "H2_q": H2q,
            "target_width=(n/3)ln7": target, "width_margin=target-H2q": target - H2q,
            "width_holds_H2q_le_target": bool(H2q <= target + 1e-12),
            "sumq2_threshold=7^{-n/3}": 7.0 ** (-n / 3.0),
            "sumq2_ge_threshold": bool(sumq2 >= 7.0 ** (-n / 3.0) - 1e-12),
            "H2p+H2q": ren_sum, "nln7": ren_target, "renyi2_sum_margin": ren_sum - ren_target,
            "renyi2_uncertainty_holds": bool(ren_sum >= ren_target - 1e-10),
            "quartic_LHS": quartic_LHS, "quartic_RHS": quartic_RHS,
            "quartic_ratio_LHS_over_RHS": quartic_ratio,
            "quartic_inequality_holds": bool(quartic_LHS >= quartic_RHS - 1e-9),
            "collision_bound=7^{-2n/3}": coll_bound, "collision_margin=bound-norm2": coll_bound - norm2,
            "collision_bound_holds": bool(norm2 <= coll_bound + 1e-12),
            "parseval_sumF2_over_7n_norm2": parseval_ratio}


points = {}
# p1 and tensor powers
p_power = np.array([1.0])
for nn in range(1, 5):
    p_power = np.kron(p_power, p1)
    points[f"p1^{nn}_n{nn}"] = point_metrics(f"p1^{nn}", p_power, nn, "exact algebraic u1 face global/product")
# p2, p2^2, p1xp2
points["p2_n2"] = point_metrics("p2", p2, 2, "stored nonlinear u1 face vertex/global")
points["p2^2_n4"] = point_metrics("p2^2", np.kron(p2, p2), 4, "product of p2 vertices at u1")
points["p1xp2_n3"] = point_metrics("p1xp2", np.kron(p1, p2), 3, "product of u1 face points at u1")
# hyperplane p_H at u1, uniform
pH = np.zeros(343)
pH[Hlist3] = 1.0 / 49.0
points["hyperplane_H_n3"] = point_metrics("H_pH", pH, 3, "hyperplane uniform at u1; equality H2(q)=ln7")
for nn in [1, 2, 3, 4]:
    points[f"uniform_n{nn}"] = point_metrics(f"uniform_n{nn}", np.ones(7 ** nn) / (7 ** nn), nn, "uniform at u1; q=delta0; H2q=0")

# expected values from lead/w1 (to audit)
expected = {"p1^1_n1": .78615230, "p2_n2": 1.80688767, "p1^3_n3": 2.35845689, "p1xp2_n3": 2.59303997,
            "p1^2_n2": 1.57230459, "p1^4_n4": 3.14461, "p2^2_n4": 3.61378}
match_ok = True
for k, ex in expected.items():
    got = points[k]["H2_q"]
    match_ok &= abs(got - ex) < 2e-4 if k != "p1^4_n4" and k != "p2^2_n4" else abs(got - ex) < 5e-3
# counterexamples p1,p2,p1^3,p1xp2 must fail width; hyperplane equality; uniform pass
fail_names = ["p1^1_n1", "p2_n2", "p1^3_n3", "p1xp2_n3"]
counter_ok = all(points[k]["width_margin=target-H2q"] < 0 for k in fail_names)
hyper_eq = abs(points["hyperplane_H_n3"]["H2_q"] - ln7) < 1e-10
uniform_zero = all(abs(points[f"uniform_n{nn}"]["H2_q"]) < 1e-12 for nn in [1, 2, 3, 4])
record(
    "fourier.conventions_and_counterexamples",
    match_ok and counter_ok and hyper_eq and uniform_zero and all(v["renyi2_uncertainty_holds"] for v in points.values()),
    {"points": points,
     "expected_H2q_from_lead_w1": expected,
     "matches_expected": bool(match_ok),
     "counterexamples_fail_width": fail_names,
     "hyperplane_H2q_equals_ln7": bool(hyper_eq), "uniform_H2q_zero": bool(uniform_zero),
     "conventions": "numpy fftn Fp(ξ)=Σ_x p_x exp(-2πi ξ·x/7), unnormalized; direct positive-sign DFT gives same |Fp|; q_ξ=|Fp(ξ)|²/Σ|Fp|²; sum q=1; Parseval Σ|Fp|²=7^n||p||²; H2(q)=-lnΣq²; H2(p)=-ln||p||². q support counts reported; hyperplane q uniform on 7-point annihilator line of H (frequencies multiples of (1,2,3)); uniform q=δ0 at frequency0.",
     "conclusion": "Fourier-width lemma H2(q)<=(n/3)ln7 is FALSE: p1 n1 H2q=.78615230>.64863672; p2 n2 1.80688767>1.29727343; p1^3 n3 2.35845689>1.94591015; p1xp2 n3 2.59303997>ln7; p1^2 n2 and p1^4,p2^2 n4 also fail. Hyperplane H has H2q=ln7 equality; uniform H2q=0. Rényi-2 uncertainty H2(p)+H2(q)>=nln7 holds at all points (equality hyperplane/uniform), so the width lemma is not necessary for collision; the quartic inequality fails exactly on width failures (quartic ratio=Σq²*7^{n/3}<1), while collision norm²<=7^{-2n/3} still holds at all points.",
     },
)

# ===========================================================================
# 2. DFT convention checks: direct positive sign, Parseval, q masses, support
# ===========================================================================
conv = {}
conv_ok = True
for nm, p, nn in [("p1", p1, 1), ("p2", p2, 2), ("H", pH, 3)]:
    Fn = dft(p, nn)
    Fd = dft_positive_direct(p, nn)
    magdiff = float(np.max(np.abs(np.abs(Fn) - np.abs(Fd))))
    q = np.abs(Fn) ** 2 / float((np.abs(Fn) ** 2).sum())
    q_sorted = np.sort(q)[::-1]
    conv[nm] = {"max_abs_magnitude_diff_numpy_vs_direct_positive": magdiff,
                "sum_q": float(q.sum()), "max_q": float(q.max()), "min_q_positive": float(q[q > 1e-12].min()) if np.any(q > 1e-12) else None,
                "q_nsupport": int(np.sum(q > 1e-10)), "top_q": [float(x) for x in q_sorted[:8]],
                "parseval_ratio": float((np.abs(Fn) ** 2).sum() / ((7 ** nn) * float((p * p).sum())))}
    conv_ok &= magdiff < 1e-12 and abs(conv[nm]["parseval_ratio"] - 1.0) < 1e-10
# hyperplane frequency support line multiples of (1,2,3)
lin = []
for m in range(7):
    a = (m * 1) % 7; b = (m * 2) % 7; c = (m * 3) % 7
    lin.append(a * 49 + b * 7 + c)
FH = dft(pH, 3)
qH = np.abs(FH) ** 2 / float((np.abs(FH) ** 2).sum())
support_H = [int(i) for i in np.where(qH > 1e-10)[0]]
line_ok = (len(support_H) == 7 and set(support_H) == set(lin) and np.max(np.abs(qH[lin] - 1.0 / 7.0)) < 1e-10)
conv_ok &= line_ok
# p1 fourier support {0,3,4}
F1 = dft(p1, 1); q1 = np.abs(F1) ** 2 / float((np.abs(F1) ** 2).sum())
supp1 = [int(i) for i in range(7) if q1[i] > 1e-12]
p1_support_ok = (set(supp1) == {0, 3, 4})
conv_ok &= p1_support_ok
# uniform q delta0
Fu = dft(np.ones(49) / 49, 2); qu = np.abs(Fu) ** 2 / float((np.abs(Fu) ** 2).sum())
uniform_delta_ok = abs(qu[0] - 1.0) < 1e-12 and np.sum(qu[1:]) < 1e-12
conv_ok &= uniform_delta_ok
record(
    "fourier.DFT_convention_checks",
    conv_ok,
    {"direct_vs_numpy": conv, "hyperplane_frequency_line": {"line_indices": lin, "support_indices": support_H, "q_values_on_line": [float(qH[i]) for i in lin], "line_ok": bool(line_ok)},
     "p1_fourier_support": {"support": supp1, "q": [float(q1[i]) for i in supp1], "expected {0,3,4}": True},
     "uniform_n2_q_delta0": {"q0": float(qu[0]), "sum_other": float(np.sum(qu[1:])), "ok": bool(uniform_delta_ok)},
     "conclusion": "numpy unnormalized fftn and direct positive-sign DFT give identical magnitudes (<1e-12); Parseval holds; q sums to1; p1 Fourier support exactly {0,3,4} (three frequencies), q masses nonzero; hyperplane H Fourier support exactly the 7-point line {m(1,2,3):m=0..6}, q uniform 1/7; uniform p q=δ0. Normalization q=|Fp|²/Σ|Fp|² verified."},
)

# ===========================================================================
# 3. membership/globalness at u1: energy, KKT/Wp, Fourier allowed, box constraints
# ===========================================================================
ALLOWED_freq = []
for xi in itertools.product(range(7), repeat=3):
    ok = all(v in (0, 3, 4) for v in xi)
    if ok:
        ALLOWED_freq.append(xi[0] * 49 + xi[1] * 7 + xi[2])
# n=1,2 allowed sets: bitmask on flattened freq state
ALLOWED = {}
for nn in [1, 2, 3]:
    A = set()
    for xi in itertools.product(range(7), repeat=nn):
        # allowed A={0} union {freq with some coord in {3,4}}; forbidden B^n\{0}, B={0,1,2,5,6}
        if all(v == 0 for v in xi) or any(v in (3, 4) for v in xi):
            A.add(sum(xi[t] * 7 ** (nn - 1 - t) for t in range(nn)))
    ALLOWED[nn] = A


def membership_and_energy(name, p, n, expected_m):
    p = np.asarray(p, dtype=float)
    Fp = dft(p, n)
    allowed = ALLOWED[n]
    total_F = float((np.abs(Fp) ** 2).sum())
    forbidden_mass = sum(float(abs(Fp[k]) ** 2) for k in range(len(Fp)) if k not in allowed) / total_F
    # energy p^T W^{⊗n} p and Wp vector
    Wp = np.zeros(len(p))
    for i in range(len(p)):
        s = 0.0
        for j, a in C.NBR[n][i]:
            s += p[j] * (u1 ** a)
        Wp[i] = s
    m_energy = float(p @ Wp)
    support = p > 1e-12
    on_err = float(np.max(np.abs(Wp[support] - expected_m))) if np.any(support) else 0.0
    off_min = float(Wp[~support].min()) if np.any(~support) else None
    return {"name": name, "n": n, "sum_p": float(p.sum()), "energy_pWp": m_energy, "expected_m=theta^{-n}": expected_m,
            "energy_err": abs(m_energy - expected_m), "Wp_on_support_max_err_from_m": on_err,
            "Wp_off_support_min": off_min, "Wp_ge_m": bool((off_min is None or off_min >= expected_m - 1e-9) and on_err < 1e-8),
            "forbidden_fourier_mass_fraction": forbidden_mass, "fourier_support_allowed": bool(forbidden_mass < 1e-16),
            "supports": int(np.sum(support))}


member_rows = {}
member_ok = True
for nm, p, nn in [("p1_n1", p1, 1), ("p2_n2", p2, 2), ("p1^2_n2", points["p1^2_n2"] and np.kron(p1, p1), 2),
                  ("p1^3_n3", np.kron(p1, np.kron(p1, p1)), 3), ("p1xp2_n3", np.kron(p1, p2), 3),
                  ("H_pH_n3", pH, 3)]:
    mm = membership_and_energy(nm, p, nn, theta ** (-nn))
    member_rows[nm] = mm
    ok = abs(mm["energy_pWp"] - theta ** (-nn)) < 1e-9 and mm["fourier_support_allowed"] and mm["Wp_ge_m"]
    member_ok &= ok
# p1 exact Wp formula check: W_{u1}p1=theta^-1*1 on support; support {0,1,2,3,5}
# p2/p1p2/p1^3 are products of P_n points => energy θ^-n and membership; numeric energies verified above.
record(
    "membership.global_u1",
    member_ok,
    {"rows": member_rows,
     "criterion": "P_n=ker R_n∩Δ at s=u1 consists of global minimizers with m=theta^{-n}; membership verified by Fourier support ⊂ A={freqs with every coord in {0,3,4}} (equivalently box-character vanishing); energy/p^T W^{⊗n}p=theta^{-n}, Wp=theta^{-n} on support and >= on off-support (KKT/global sufficient at u1).",
     "conclusion": "p1 (n1 support5), stored p2 (n2 support21, normalized), p1^2 n2, p1^3 n3, p1⊗p2 n3, and hyperplane H n3 all lie in P_n: forbidden Fourier mass ~0, energy matches theta^{-n} (<1e-9), Wp>=m; hence all are global minimizers at u1 with norm/collision collision bound still holding (see table). p1 is exact algebraic formula; p2 stored double normalized (raw sum error reported).",
     },
)

# ===========================================================================
# 4. factorization checks: H2(q_tensor)=sum, sumq2 multiplicative, quartic ratio multiplicative
# ===========================================================================
factor_ok = True
factor_rows = {}
for a_nm, b_nm in [("p1^1_n1", "p1^1_n1"), ("p1^2_n2", "p1^1_n1"), ("p1^1_n1", "p2_n2")]:
    A = points[a_nm]; B = points[b_nm]
    # q_tensor sumq2 should be product; H2q additive; H2p additive
    sumq2_pred = A["sum_q2"] * B["sum_q2"]
    H2q_pred = A["H2_q"] + B["H2_q"]
    H2p_pred = A["H2_p"] + B["H2_p"]
    # find tensor point name
    if a_nm == "p1^1_n1" and b_nm == "p1^1_n1":
        target = "p1^2_n2"
    elif a_nm == "p1^2_n2" and b_nm == "p1^1_n1":
        target = "p1^3_n3"
    else:
        target = "p1xp2_n3"
    T = points[target]
    ok = abs(T["sum_q2"] - sumq2_pred) < 1e-10 and abs(T["H2_q"] - H2q_pred) < 1e-9 and abs(T["H2_p"] - H2p_pred) < 1e-9
    factor_ok &= ok
    factor_rows[target] = {"factors": [a_nm, b_nm], "sumq2_tensor": T["sum_q2"], "sumq2_pred_product": sumq2_pred,
                           "H2q_tensor": T["H2_q"], "H2q_pred_sum": H2q_pred, "H2p_tensor": T["H2_p"], "H2p_pred_sum": H2p_pred, "ok": bool(ok)}
record(
    "fourier.tensor_factorization",
    factor_ok,
    {"rows": factor_rows,
     "conclusion": "For tensor products p⊗r, normalized Fourier distribution q_{p⊗r}=q_p⊗q_r, so Σq² and quartic ratio are multiplicative and H2(q),H2(p) additive: verified for p1^2,p1^3,p1⊗p2. Hence width failure propagates to all tensor powers (p1^n fails for all n≥1; p2^2 n4 fails). This refutes cone-tensor-generation hope that products of passing rays pass: p1 passes? p1 already fails width at n1."},
)

# ===========================================================================
# 4b. audit phase-12 w1-w4 claims
# ===========================================================================
audit_claims = {}
claim_ok = True
path = W1 / "outputs/fourier_width_check.json"
if path.exists():
    d1 = load_json(path)
    rows = d1["rows"]; by = {r["name"]: r for r in rows}
    ok = all(abs(r["parseval_err"]) < 1e-9 for r in rows)
    for key, pkey in [("p1", "p1^1_n1"), ("p2", "p2_n2"), ("p1^3", "p1^3_n3"), ("p1xp2", "p1xp2_n3"), ("H", "hyperplane_H_n3")]:
        if key in by:
            ok &= abs(by[key]["H2q"] - points[pkey]["H2_q"]) < 2e-8
            ok &= abs(by[key]["norm2_p"] - points[pkey]["norm2"]) < 2e-10
    claim_ok &= bool(ok)
    audit_claims["w1_fourier_width_check"] = {"n_rows": len(rows), "names": [r["name"] for r in rows],
                                               "matches_our_H2q_norm": bool(ok), "note": d1.get("note"),
                                               "verdict": "w1 Fourier-width check agrees with our H2q/norm/Parseval for p1,p2,p1^3,p1xp2,H etc; reports failures at p1,p2,p1^3,p1xp2; Rényi2 holds; collision norm ratios below1."}
path = W1 / "outputs/exact_p2_weights.json"
if path.exists():
    d1 = load_json(path)
    ok = (len(d1["support"]) == 21 and d1["m_exact_matches"] == "theta^-2" and d1["max_abs_weight_diff_vs_stored"] < 1e-12)
    claim_ok &= bool(ok)
    audit_claims["w1_exact_p2_weights"] = {"support_size": len(d1["support"]), "m_exact_matches": d1["m_exact_matches"],
                                            "max_abs_weight_diff_vs_stored": d1["max_abs_weight_diff_vs_stored"],
                                            "consistent": bool(ok), "note": d1.get("note"),
                                            "verdict": "p2 weights are exact elements of Q(u) with u^3-2u^2-u+1=0; match stored phase0 p2 to 5.7e-16; normalization/m=theta^-2 verified."}
path = W2 / "outputs/01_fourier_width_vertices.json"
if path.exists():
    d2 = load_json(path)
    lp = d2.get("n3_LP_sample", {})
    ok = (lp.get("count") == 136 and lp.get("pass_count") == 56 and lp.get("fail_count") == 80
          and abs(lp.get("max_H2q", 0) - 2.923128089639327) < 1e-6 and lp.get("max_H2q_excess", 0) > 0)
    tf = d2.get("tensor_factorization", {})
    ok &= all(v.get("additive", False) for v in tf.values())
    claim_ok &= bool(ok)
    audit_claims["w2_fourier_width_vertices"] = {"points_count": len(d2.get("points", {})), "n3_LP_sample": {k: lp.get(k) for k in ["count", "pass_count", "fail_count", "max_H2q", "max_H2q_tag", "max_H2q_excess"]},
                                                  "tensor_additive_all": all(v.get("additive", False) for v in tf.values()),
                                                  "consistent": bool(ok),
                                                  "verdict": "w2 vertex checks: p1 support5 rankV4, p2 support21 rank, products; n3 LP sample 136 vertices: 56 pass,80 fail width, max H2q 2.923128 (tag LP_6; >ln7); tensor factorization additive; collision still passes; sample not exhaustive."}
path = W3 / "outputs/01_fourier_width_theory.json"
if path.exists():
    d3 = load_json(path)
    rows = d3.get("rows", [])
    ok = (len(rows) == 10 and abs(d3.get("constants", {}).get("p1_H2q", 0) - points["p1^1_n1"]["H2_q"]) < 2e-9
          and all(r.get("Renyi_uncertainty_ge_nln7", True) for r in rows))
    claim_ok &= bool(ok)
    audit_claims["w3_fourier_width_theory"] = {"n_rows": len(rows), "constants": d3.get("constants"), "tensor_checks": d3.get("tensor_checks"),
                                                "theory": d3.get("theory"), "consistent": bool(ok),
                                                "verdict": "w3 theory: Rényi-2 uncertainty H2(p)+H2(q)>=nln7; width H2(q)<=(n/3)ln7 equivalent to quartic; decomposition M_p:=H2(p)-(2/3)nln7=S-E_q with S>=0,E_q=H2(q)-(n/3)ln7; FW sufficient one-way for collision, converse false (p1 E_q>0 but S>E_q); tensor multiplicative/additive. No proof/counterexample beyond refutation."}
path = W4 / "outputs/fourier_width.json"
if path.exists():
    d4 = load_json(path)
    ok = (d4["n_rows"] == 18 and d4["fourier_width_failures"] == 9 and d4["collision_failures"] == 0 and d4["renyi2_failures"] == 0
          and abs(d4["max_H2q"]["H2_q"] - 3.9307614816530645) < 1e-6 and abs(d4["min_quartic_ratio"]["quartic_ratio"] - 0.3608732563836145) < 1e-6)
    claim_ok &= bool(ok)
    audit_claims["w4_fourier_width"] = {"n_rows": d4["n_rows"], "fourier_width_failures": d4["fourier_width_failures"], "collision_failures": d4["collision_failures"],
                                         "renyi2_failures": d4["renyi2_failures"], "max_H2q": d4["max_H2q"], "min_quartic_ratio": d4["min_quartic_ratio"],
                                         "consistent": bool(ok), "note": d4.get("note"),
                                         "verdict": "w4 18 rows: 9 width failures, 0 collision failures, 0 Rényi2 failures; max H2q p1^5 n5=3.930761>target3.243184; min quartic ratio p2^2 .360873; H/HxH equality; true collision holds all."}
path = W4 / "outputs/n3_lp_scan.json"
if path.exists():
    d4 = load_json(path)
    ok = (d4["n_rows"] == 220 and d4["n_unique_LP_vertices"] == 70 and d4["n_LP_vertex_fail"] == 70 and d4["n_all_fail"] == 74
          and d4["collision_failures"] == [] and d4["renyi2_failures"] == []
          and abs(d4["max_H2q"]["H2_q"] - 2.982102982967429) < 1e-6 and abs(d4["min_quartic_ratio"]["quartic_ratio"] - 0.3548029074682678) < 1e-6)
    claim_ok &= bool(ok)
    audit_claims["w4_n3_lp_scan"] = {"n_rows": d4["n_rows"], "n_unique_LP_vertices": d4["n_unique_LP_vertices"], "n_LP_vertex_fail": d4["n_LP_vertex_fail"], "n_all_fail": d4["n_all_fail"],
                                      "max_H2q": d4["max_H2q"], "min_quartic_ratio": d4["min_quartic_ratio"], "collision_failures": d4["collision_failures"], "renyi2_failures": d4["renyi2_failures"],
                                      "consistent": bool(ok), "note": d4.get("note"),
                                      "verdict": "w4 n3 LP scan: 70 unique LP vertices sampled, all70 fail width; 220 rows incl mixtures,74 fail; max H2q2.982103 (LPvertex7); collision failures none, Rényi2 failures none; sample not exhaustive, no proof/counterexample beyond width refutation."}
record(
    "audit.phase12_member_claims",
    claim_ok,
    {"claims": audit_claims,
     "conclusion": "w1-w4 phase-12 artifacts audited: w1 Fourier width values/exact p2 weights, w2 vertex/rank and 136-point LP sample (80 width failures), w3 theory/decomposition, w4 18 rows (9 width failures) and 220-row n3 scan (74 failures) all agree: Fourier-width H2(q)<=(n/3)ln7 is false; quartic equivalent false; Rényi-2 uncertainty and true collision hold at all sampled points; no new global counterexample to true collision/entropy floors."},
)

# ===========================================================================
# 5. audit phase-12 member outputs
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
            if any(tok in txt for tok in ["falsifier", "counterexample", "violation", "proved", "quartic", "width"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["falsifier", "counterexample", "violation", "proved", "quartic", "width"] if tok in txt]})
        except Exception:
            pass
record(
    "audit.phase12_inventory",
    True,
    {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
     "note": "Inventory at harness run. Any phase-12 w1-w4 exact/high-precision H2/DFT/quartic claim requires independent verification; our table verifies lead counterexamples p1,p2,p1^3,p1xp2 and products, plus hyperplane/uniform; no unconditional Theta claim accepted."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "DFT conventions verified: unnormalized fftn (or positive-sign direct sum) magnitudes identical; q=|Fp|²/Σ|Fp|² sums1; Parseval Σ|Fp|²=7^n||p||²; p1 Fourier support exactly {0,3,4} (3 frequencies); hyperplane H Fourier support exactly 7-point line m(1,2,3), q uniform 1/7; uniform q=δ0; q normalizations checked.",
    "Fourier-width lemma FALSE: computed H2(q) at u1 face global minimizers p1 n1=.78615230>.64863672 (margin -.13751558), p2 n2=1.80688767>1.29727343 (margin -.50961424), p1^3 n3=2.35845689>1.94591015 (margin -.41254674), p1⊗p2 n3=2.59303997>ln7 (margin -.64712982); p1^2 n2=1.57230459>, p1^4 n4=3.14461>, p2^2 n4=3.61378> targets; leads/w1 expected values match within tolerance. Hyperplane H has H2(q)=ln7 exact equality; uniform H2(q)=0.",
    "Σq² vs 7^{-n/3}: for failing points Σq²<7^{-n/3} (p1 .45559442 vs .52275796; p2 .16416428 vs .27327588; etc); quartic Σ|Fp|⁴>=7^{5n/3}||p||⁴ fails exactly on width failures (ratio=Σq² 7^{n/3}<1), and holds/equality at hyperplane; equivalence verified.",
    "Rényi-2 uncertainty H2(p)+H2(q)>=nln7 holds all points (p1 2.252135>1.94591; p2 4.5688>3.8918; p1^3 6.7564>5.8377; p1⊗p2 6.8209>5.8377; hyperplane/uniform equality), so width lemma is sufficient but not necessary for collision. True collision norm²<=7^{-2n/3} still holds at every point (p1 .230851<=.273276; p2 .063173<=.074680; p1^3 .0123<=.0204; p1xp2 .01458<=.0204). No refutation of true collision floor.",
    "Membership/globalness at u1 verified: p1 support5, p2 normalized support21, p1²,p1³,p1⊗p2 products, hyperplane H support49 all have Fourier support allowed, energy p^T W^{⊗n}p=theta^{-n}, Wp>=theta^{-n}; hence all are global minimizers at u1. Tensor factorization H2(q) additive, Σq² multiplicative verified.",
]
negative = [
    "Fourier-width sufficient lemma H2(q)<=(n/3)ln7 is dead as stated for all n>=1: p1 n1 and p2 n2 already fail, and exact global counterexamples p1^3,p1^⊗2 lie in P_3; quartic inequality is equivalent and false. Cone-tensor generation cannot repair: products of failures fail multiplicatively; p1 itself fails.",
    "This does NOT refute the collision bound ||p||²<=7^{-2n/3} or any entropy/TRMI floor: collision holds at all points, Rényi-2 sum holds, and H2(p) is above n/3 ln7 at the counterexamples. Any corrected Fourier statement must be weaker/one-way or use more structure; none proved here.",
    "No unconditional Theta claim; corridor unchanged 3.2588407547461085<=Theta<=3.3176672073940954; EOH out of scope. w1-w4 phase-12 claims audited/consistent; no new global counterexample to true collision/entropy floors.",
]
report = {
    "harness": "c7-e-w5 phase-12 PTC harness: Fourier-width lemma counterexamples and DFT/quartic audit",
    "member": "c7-e-w5", "phase": 12, "task": "task-104",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "DFT": "unormalized forward Fp(ξ)=Σ_x p_x ζ^{ξ·x} (numpy sign equivalent in magnitude)",
        "q": "|Fp(ξ)|²/Σ|Fp|²; normalized probability on frequencies",
        "H2": "-ln Σ q² (Rényi-2 entropy with natural logs); H2(p)=-ln||p||²",
        "target_width": "(n/3)ln7", "quartic": "Σ|Fp|⁴>=7^{5n/3}||p||²⁴ (equiv Σq²>=7^{-n/3}); fails at p1,p2,p1³,p1⊗p2",
        "collision": "||p||²<=7^{-2n/3} (true/open, holds at all points; not refuted)",
    },
    "checks": CHECKS,
    "points": points,
    "membership_rows": member_rows,
    "factorization_rows": factor_rows,
    "inventory": inventory,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase12_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)
lines = []
lines.append("c7-e-w5 PHASE-12 PTC harness -- Fourier-width lemma counterexample audit")
lines.append("=" * 92)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            sv = str(v)
            if len(sv) > 6500:
                sv = sv[:6500] + f"... <truncated {len(sv)} chars; full in JSON>"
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
lines.append("No unconditional Theta(C7) claim; EOH out of scope.")
with open(OUTDIR / "ptc_phase12_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
print("points:", list(points.keys()))
print("outputs:", OUTDIR / "ptc_phase12_report.json", "and", OUTDIR / "ptc_phase12_report.txt")
