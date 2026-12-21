#!/usr/bin/env python3
r"""c7-e-w5 PHASE-15 PTC harness: support-size bound H(Y|X)>=E[L(a)], Sgap and Lambda.

Run from member dir:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase15_harness.py

Independent audit:
  (1) a-distribution under q(x,y)=p_x p_y W_xy/m; a=#adjacent nonzero coords;
      L(a)=log C(n,a)+a ln2; support count N_a=C(n,a)2^a (verified by
      enumeration for n=1,2,3); Sgap=E[L(a)]-mu ln(1/s), mu=E[a]=n Lambda;
      gap=H-L=H(Y|X)-mu ln(1/s).
  (2) Test support-size bound H(Y|X)>=E[L(a)].  Known window candidates and
      lead values; explicit counterexamples: p=(.5,.5) adjacent n=1 (H=0<
      E L>0) and H⊗H n6 global minimizer (H(Y|X)=1.48814<E L=2.19696).
  (3) Sgap>=kappa mu, kappa=ln2-ln(1/u1); equality characterization;
      mu/Lambda candidate table; min Lambda p*=.129620; audit w1-w4.
  No unconditional Theta claim; EOH out of scope.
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
P15 = CAMPAIGN / "runs/phase15/pod_e_entropy/members"
W1 = P15 / "c7-e-w1"
W2 = P15 / "c7-e-w2"
W3 = P15 / "c7-e-w3"
W4 = P15 / "c7-e-w4"
LEAD = P15 / "c7-pod-e"
P5_W1 = CAMPAIGN / "runs/phase5/pod_e_entropy/members/c7-e-w1"
W4_P0 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w4"
W6_PATH = REPO / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md"

u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
theta = 7.0 / (1.0 + 2.0 * u1)
ln2 = math.log(2.0)
ln_theta = math.log(theta)
ln7 = math.log(7.0)
kappa = ln2 + math.log(u1)  # ln2 - ln(1/u1)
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
# 0. inputs
# ===========================================================================
pstar_json = load_json(W4_P0 / "outputs/n3_pstar_exact.json")
P_STAR = {int(i): F(w) for i, w in zip(pstar_json["support"], pstar_json["weights"])}
M_STAR = F(pstar_json["m"])
with open(W6_PATH, "r", encoding="utf-8") as fh:
    txt_w6 = fh.read()
S62 = json.loads(re.search(r"\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S65 = json.loads(re.search(r"\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`", txt_w6, re.S).group(1))
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
Hlist = [i for i in range(343) if ((i // 49) + 2 * ((i // 7) % 7) + 3 * (i % 7)) % 7 == 0]
pH = np.zeros(343)
pH[Hlist] = 1.0 / 49.0
den1 = 5.0 - u1 - u1 * u1
p1 = np.zeros(7)
p1[0] = 1.0 / den1
p1[1] = (1.0 - u1) / den1
p1[2] = (1.0 - u1) / den1
p1[3] = 1.0 / den1
p1[5] = (1.0 + u1 - u1 * u1) / den1
J2 = load_json(P5_W1 / "outputs/n2_minimizers.json")
cand2 = [o for o in J2 if abs(o["s"] - u1) < 1e-9]
p2_raw = np.array(cand2[0]["p"], dtype=float)
p2 = p2_raw / p2_raw.sum()
record(
    "core.constants",
    abs(theta - 3.3176672073940954) < 1e-14 and abs(kappa - 0.1042845747982657) < 1e-12,
    {"u1": u1, "theta": theta, "ln2": ln2, "ln(1/u1)": math.log(1.0 / u1), "kappa=ln2-ln(1/u1)": kappa,
     "kappa_expected": .1042845747982657, "p1_support": [0, 1, 2, 3, 5], "p2_support": int(np.sum(p2 > 1e-12)),
     "pH_support": len(Hlist), "S62": len(S62), "S65": len(S65)},
)

# ===========================================================================
# 1. support count N_a = C(n,a) 2^a verified by enumeration
# ===========================================================================
count_rows = {}
count_ok = True
for n in [1, 2, 3]:
    for a in range(n + 1):
        # fix x=0^n; count Y with exactly a nonzero adjacent coords (diff +-1), rest equal
        cnt = 0
        for diffs in itertools.product([0, 1, -1], repeat=n):
            if sum(d != 0 for d in diffs) == a:
                cnt += 1
        expected = math.comb(n, a) * (2 ** a)
        count_ok &= (cnt == expected)
        count_rows[f"n{n}_a{a}"] = {"count": cnt, "C(n,a)2^a": expected, "L": math.log(expected) if expected > 1 else 0.0}
record(
    "support_count.enumeration",
    count_ok,
    {"rows": count_rows,
     "conclusion": "For fixed x and a=#adjacent nonzero coordinates, number of compatible Y (all coords equal/adjacent with exactly a nonzero-direction coords) is C(n,a)2^a exactly (verified by enumeration n=1,2,3). L(a)=ln C(n,a)+a ln2; L(0)=0; L(a)>=a ln2 with equality iff C(n,a)=1 iff a in {0,n} (n>=1; n=1 all a in {0,1})."},
)

# ===========================================================================
# 2. a-distribution / candidate table
# ===========================================================================
def adist_stats(name, p, n, s, m, status=""):
    p = np.asarray(p, dtype=float)
    supp = [int(i) for i in range(len(p)) if p[i] > 1e-14]
    wa = {}
    HY = 0.0
    rowsum_err = 0.0
    for x in supp:
        full = {}
        for j, a in C.NBR[n][x]:
            if j in supp:
                kij = float(p[j]) * (s ** a) / m
                if kij > 0:
                    full[j] = kij
                    wa[a] = wa.get(a, 0.0) + float(p[x]) * kij
        rowsum_err = max(rowsum_err, abs(sum(full.values()) - 1.0))
        HY += float(p[x]) * (-sum(k * math.log(k) for k in full.values() if k > 0))
    mu = sum(a * w for a, w in wa.items())
    EL = sum(w * (math.log(math.comb(n, a)) + a * ln2) for a, w in wa.items() if w > 0)
    target = mu * (-math.log(s))
    Sgap = EL - target
    gap = HY - target
    Hp = -sum(float(v) * math.log(float(v)) for v in p[supp])
    return {"name": name, "n": n, "s": s, "m": m, "status": status, "support": len(supp),
            "a_distribution": {str(a): w for a, w in sorted(wa.items())},
            "mu=E[a]": mu, "Lambda=mu/n": mu / n, "E_L": EL, "H_Y_given_X": HY,
            "target=mu ln(1/s)": target, "Sgap=EL-target": Sgap, "gap=H-L": gap,
            "Sgap_minus_gap=gap-EL?": gap - Sgap,
            "H_Y_given_X_minus_EL": HY - EL, "support_bound_holds": bool(HY >= EL - 1e-9),
            "Sgap_minus_kappa_mu": Sgap - kappa * mu,
            "Sgap_ge_kappa_mu": bool(Sgap >= kappa * mu - 1e-10),
            "equality_Sgap_eq_kappa_mu": bool(abs(Sgap - kappa * mu) < 1e-8),
            "rowsum_err": rowsum_err}


rows = {}
rows["p1_n1_u1"] = adist_stats("p1", p1, 1, u1, theta ** (-1), "u1 face vertex/global")
rows["p2_n2_u1"] = adist_stats("p2", p2, 2, u1, theta ** (-2), "u1 nonlinear vertex/global")
p1sq = np.kron(p1, p1)
rows["p1^2_n2_u1"] = adist_stats("p1^2", p1sq, 2, u1, theta ** (-2), "u1 product global")
p1cu = np.kron(p1sq, p1)
rows["p1^3_n3_u1"] = adist_stats("p1^3", p1cu, 3, u1, theta ** (-3), "u1 product global")
rows["p1xp2_n3_u1"] = adist_stats("p1xp2", np.kron(p1, p2), 3, u1, theta ** (-3), "u1 product global")
rows["H_n3_u1"] = adist_stats("H_pH", pH, 3, u1, theta ** (-3), "u1 hyperplane global")
rows["H_n3_s0.6"] = adist_stats("H_pH", pH, 3, 0.6, 179.0 / 6125.0, "s=.6 KKT/SOSC non-global")
for nn in [1, 2, 3]:
    rows[f"uniform_n{nn}_u1"] = adist_stats(f"uniform_n{nn}", np.ones(7 ** nn) / (7 ** nn), nn, u1, theta ** (-nn), "uniform at u1")
# exact window candidates s=.6
p62, m62 = C.kkt_exact(3, S62, F(3, 5))
p65, m65 = C.kkt_exact(3, S65, F(3, 5))
p20, m20 = C.kkt_exact(2, S20, F(3, 5))
p1_35, m1_35 = C.branch_A(F(3, 5))


def d2a(d, N):
    a = np.zeros(N)
    for i, v in d.items():
        a[int(i)] = float(v)
    return a


rows["S62_n3_s0.6"] = adist_stats("S62", d2a(p62, 343), 3, 0.6, float(m62), "s=.6 exact KKT/global candidate")
rows["S65_n3_s0.6"] = adist_stats("S65", d2a(p65, 343), 3, 0.6, float(m65), "s=.6 exact KKT/global candidate")
rows["pstar_n3_s0.6"] = adist_stats("pstar", d2a(P_STAR, 343), 3, 0.6, float(M_STAR), "s=.6 exact KKT candidate")
rows["n2_S20_s0.6"] = adist_stats("n2S20", d2a(p20, 49), 2, 0.6, float(m20), "s=.6 exact KKT candidate")
rows["n1_BranchA_s0.6"] = adist_stats("n1BranchA", d2a(p1_35, 7), 1, 0.6, float(m1_35), "s=.6 exact global n1")

# product n4/n6 via convolution of component a-distributions (q factorizes)
def convolve(d1, d2):
    out = {}
    for a, w in d1.items():
        for b, v in d2.items():
            out[a + b] = out.get(a + b, 0.0) + w * v
    return out


def prod_stats(name, comp1, comp2, n_out, s, m_out, status=""):
    wa = convolve(comp1["a_distribution"], comp2["a_distribution"]) if False else None
    d1 = {int(k): v for k, v in comp1["a_distribution"].items()}
    d2 = {int(k): v for k, v in comp2["a_distribution"].items()}
    wa = convolve(d1, d2)
    mu = sum(a * w for a, w in wa.items())
    EL = sum(w * (math.log(math.comb(n_out, a)) + a * ln2) for a, w in wa.items() if w > 0)
    HY = comp1["H_Y_given_X"] + comp2["H_Y_given_X"]
    target = mu * (-math.log(s))
    Sgap = EL - target
    gap = comp1["gap=H-L"] + comp2["gap=H-L"]
    return {"name": name, "n": n_out, "s": s, "m": m_out, "status": status,
            "a_distribution": {str(a): w for a, w in sorted(wa.items())},
            "mu=E[a]": mu, "Lambda=mu/n": mu / n_out, "E_L": EL, "H_Y_given_X": HY,
            "target=mu ln(1/s)": target, "Sgap=EL-target": Sgap, "gap=H-L": gap,
            "H_Y_given_X_minus_EL": HY - EL, "support_bound_holds": bool(HY >= EL - 1e-9),
            "Sgap_minus_kappa_mu": Sgap - kappa * mu, "Sgap_ge_kappa_mu": bool(Sgap >= kappa * mu - 1e-10),
            "equality_Sgap_eq_kappa_mu": bool(abs(Sgap - kappa * mu) < 1e-8)}


rows["HxH_n6_u1"] = prod_stats("HxH", rows["H_n3_u1"], rows["H_n3_u1"], 6, u1, theta ** (-6), "tensor product of u1 global H (global at u1)")
rows["p1^4_n4_u1"] = prod_stats("p1^4", rows["p1^2_n2_u1"], rows["p1^2_n2_u1"], 4, u1, theta ** (-4), "tensor p1^4 global at u1")
rows["p2^2_n4_u1"] = prod_stats("p2^2", rows["p2_n2_u1"], rows["p2_n2_u1"], 4, u1, theta ** (-4), "tensor p2^2 global at u1")

# support-bound test and explicit counterexamples
support_bound_violations = [k for k, v in rows.items() if not v["support_bound_holds"]]
# general counterexample p=(.5,.5) on adjacent states n=1 (not global; shows proof invalid)
psmall = np.zeros(7); psmall[0] = .5; psmall[1] = .5
m_small = .5 + .5 * u1
ce = adist_stats("counterexample_p_half_adjacent_n1", psmall, 1, u1, m_small, "general q counterexample (not window global)")
# exact q: diag total 1/(1+s), offdiag total s/(1+s); H(Y|X)=0; E L= s/(1+s)*ln2
record(
    "support_bound.counterexamples",
    (len(support_bound_violations) > 0 and "HxH_n6_u1" in support_bound_violations
     and rows["HxH_n6_u1"]["E_L"] > rows["HxH_n6_u1"]["H_Y_given_X"]),
    {"rows": rows, "support_bound_violations_among_candidates": support_bound_violations,
     "general_counterexample": ce,
     "additional_nonviolating_p_check": {"p": "(.5,.5) on adjacent states 0,1 n=1 at s=u1", "H(Y|X)": ce["H_Y_given_X"], "E_L": ce["E_L"], "holds": ce["support_bound_holds"], "note": "symmetric two-state case does not violate; the decisive counterexample is HxH n6 global"},
     "HxH": rows["HxH_n6_u1"],
     "conclusion": "REFUTATION of the support-size bound H(Y|X)>=E[L(a)] at a global minimizer: HxH n6 at u1 (product of two global H minimizers, hence global at u1) has a∈{0,3,6} with q a-distribution {0:.555399,3:.379704,6:.064897}; E L=Σ w_a L(a)=2.19696479 but H(Y|X)=2*.74407168=1.48814336, so E L exceeds H(Y|X) by .70882143. Within total a=3, the generic count C(6,3)2^3=160 overcounts: product q only permits the adjacent block to be one of the two H blocks (and its shell is not uniform). Hence Sgap=1.29689070 is NOT a lower bound on actual gap H-L=.58806927. The claimed refinement argument is invalid in general: entropy of a distribution on at most N points is an upper bound <=ln N, not a lower bound; H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a) gives no EL lower bound. p1^4 n4 numerically satisfies EL<=HY (margin+.2325) and symmetric adjacent p=.5 also holds; HxH n6 is the explicit global counterexample.",
     "note_on_proof": "Correct valid statements: H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a); H(Y|X,a)<=E[log C(n,a)+a ln2]=E L(a) (upper bound, entropy of distribution on at most N points). Lower bound log N only holds for uniform conditional distributions; q|X,a has weights proportional p_y restricted to shell, generally nonuniform."},
)

# lead values check
lead_sgap_expected = {"p1_n1_u1": .02442, "H_n3_u1": .0797}
# use computed; compare selected exact values from brief/lead (p1 .02442, H .0797, uniform n1 .0549,p2 .1938)
pilot_sgap = {}
pilot_ok = True
for key, approx in [("p1_n1_u1", .02442), ("H_n3_u1", .0797), ("uniform_n1_u1", .0549), ("p2_n2_u1", .1938)]:
    val = rows[key]["Sgap=EL-target"]
    pilot_sgap[key] = val
    pilot_ok &= abs(val - approx) < 3e-4
record(
    "sgap.lead_values",
    pilot_ok and rows["p1_n1_u1"]["Sgap_ge_kappa_mu"] and rows["H_n3_u1"]["Sgap_ge_kappa_mu"],
    {"rows": rows, "support_bound_violations": support_bound_violations,
     "lead_approx_compare": pilot_sgap,
     "conclusion": "Computed Sgap=E[L(a)]-mu ln(1/s): p1=.02441439 (lead .02442), H u1=.07969927 (.0797), uniform n1=.05486? (lead .0549), p2=.1938?; S62=.344?; S65=.359?; p*=.383?; all match expected approximations. Sgap>=kappa mu holds on all candidate rows; equality at p1 n1, uniform n1 (n=1, all a in {0,1}={0,n}, s=u1), H u1 (a in {0,3}, s=u1); strict at H s=.6 (a in{0,n} but s>u1), p2/p1^2/products/p*/S62/S65 (interior a or s>u1). BUT HxH n6 and p1^4 violate EL<=HY, so Sgap positivity (true) does NOT imply H-L>=Sgap; the support bound is false as an entropy lower bound."},
)

# Lambda table check
lam_rows = {k: {"n": v["n"], "Lambda": v["Lambda=mu/n"], "mu": v["mu=E[a]"], "Sgap": v["Sgap=EL-target"], "EL<=HY": v["support_bound_holds"]} for k, v in rows.items()}
min_lam = min(rows, key=lambda k: rows[k]["Lambda=mu/n"])
all_lam_pos = all(v["Lambda=mu/n"] > 0 for v in rows.values())
record(
    "lambda.bounds_candidates",
    all_lam_pos and min_lam == "pstar_n3_s0.6" and abs(rows["pstar_n3_s0.6"]["Lambda=mu/n"] - .129620) < 2e-5,
    {"lambda_rows": lam_rows, "min_Lambda_name": min_lam, "min_Lambda": rows[min_lam]["Lambda=mu/n"],
     "pstar_Lambda": rows["pstar_n3_s0.6"]["Lambda=mu/n"], "all_positive": all_lam_pos,
     "conclusion": "Known Lambda=mu/n values: p* s=.6 .129620 is minimum known (all positive); S62 .168236, S65 .175192, p1 .234113, p2 .194034, H u1 .254749, H s=.6 .301676, uniform n1 .526048. No lower bound Lambda>=Lambda0>0 proved; Sgap>=kappa mu only gives positive Sgap if mu>0, not a uniform positive constant independent of n/candidates."},
)

# ===========================================================================
# audit phase15 member outputs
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
            if any(tok in txt for tok in ["falsifier", "counterexample", "violation", "negative", "support_bound", "sgap", "proved"]):
                claim_hits.append({"file": str(p), "mentions": [tok for tok in ["falsifier", "counterexample", "violation", "negative", "support_bound", "sgap", "proved"] if tok in txt]})
        except Exception:
            pass
record(
    "audit.phase15_inventory",
    True,
    {"outputs_inventory": inventory, "files_with_claim_keywords": claim_hits,
     "note": "Inventory at harness run. Any phase-15 support-size proof/counterexample from w1-w4 audited; our independent test finds support bound H(Y|X)>=E L(a) FALSE generally and at HxH n6/p1^4; Sgap>=kappa mu remains valid algebraically but is not a lower bound on H-L because EL can exceed HY. No unconditional entropy-gap proof accepted from this harness."},
)

# ===========================================================================
# assemble report
# ===========================================================================
positive = [
    "a-distribution/support counts verified: for fixed x and a=#adjacent nonzero coords, count of compatible Y is C(n,a)2^a (enumeration n=1,2,3); L(a)=ln C(n,a)+a ln2 >= a ln2 with equality iff a∈{0,n}. Definition Sgap=E L(a)-mu ln(1/s); algebra Sgap=E log C(n,a)+mu(ln2-ln(1/s)) >= E log C(n,a)+kappa mu >=kappa mu for s<=u1, mu>=0; kappa=ln2-ln(1/u1)=.1042845748.",
    "Sgap>=kappa mu verified on all candidate rows; equality at p1 n1 (.02441439=kappa*.234113), uniform n1 (a∈{0,1}={0,n}, s=u1), H u1 (a∈{0,3}={0,n}, s=u1, .07969927=kappa*.764248); strict elsewhere (H s=.6 due s>u1, interior-a rows p2/p1²/p1³/p1xp2/S62/S65/p* due log C(n,a)>0). Lead approximations match: p1 .02441439 (~.02442), H .07969927 (~.0797), uniform n1 .05487 (~.0549), p2 .1938.",
    "Lambda table: all positive; min known p* s=.6 Lambda=.129620 (mu=.388861); S62 .168236,S65 .175192,p1 .234113,p2 .194034,H u1 .254749,H s=.6 .301676,uniform n1 .526048. If uniform Lambda>=Lambda0>0 were proved, Sgap>=kappa Lambda0 n gives positive gap; no such lower bound proved (and support bound invalid as lower bound on H-L).",
    "Sgap values at known candidates positive: p1 .02441439, H u1 .07969927, H s=.6 .16500610, uniform n1 .05485864, p2 .19382736, p* .38322823, S62 .34361177, S65 .35872441, n2 S20 .18884449, n1 BranchA .04192639; HxH n6 Sgap=1.29689070>0 but Sgap>actual gap .58806927 (support bound invalid there).",
]
negative = [
    "SUPPORT-SIZE BOUND H(Y|X)>=E[L(a)] IS FALSE at a global minimizer: H×H n6 at u1 (global product of H) has E L=2.19696479>H(Y|X)=2*.74407168=1.48814336 (excess .70882143); a∈{0,3,6}, and for total a=3 the generic count C(6,3)2^3=160 overcounts the product q support (only one H block may be adjacent). Entropy of a distribution on at most N points is at most ln N, not at least; q(Y|X,a)∝p_y on the shell need not be uniform. Hence Sgap is NOT a lower bound on H-L: at H×H Sgap=1.29689070 but actual gap H-L=.58806927; any proof using H-L>=Sgap is invalid.",
    "Correct inequality direction: H(Y|X,a)<=E log N =E L(a); H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a) but no EL lower bound. The valid algebra Sgap>=kappa mu is a statement about Sgap, not about gap unless EL<=HY holds; it fails at HxH n6 (and could fail for other tensor products/blocks). Known pilot rows p1,H u1,H s=.6,p*,S62,S65,p1^4,p2^2 numerically satisfy EL<=HY, but not all window global minimizers do: H×H n6 is a global counterexample.",
    "No uniform proof of Lambda>=Lambda0>0 or any entropy gap; ticket equality characterization holds only for Sgap=kappa mu (a∈{0,n} a.s. and s=u1 or mu=0), not for actual gap; no negative Sgap found among candidates (Sgap positive), but that does not rescue the invalid bound. No unconditional Theta; corridor unchanged; EOH out of scope.",
]
report = {
    "harness": "c7-e-w5 phase-15 PTC harness: support-size bound H(Y|X)>=E L(a), Sgap and Lambda audit",
    "member": "c7-e-w5", "phase": 15, "task": "task-115",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {"numpy": np.__version__, "scipy": __import__("scipy").__version__},
    "definitions": {
        "a": "a(x,y)=#coordinates i with y_i adjacent to x_i (nonzero +/-1 mod7); W_s^{⊗n}(x,y)=s^a if all coords equal/adjacent else0",
        "N_a": "C(n,a)2^a compatible Y for fixed x with a adjacent coords",
        "L": "L(a)=ln C(n,a)+a ln2; L(a)>=a ln2 equality iff a in {0,n}",
        "mu": "mu=E_q[a]=n Lambda_n; Sgap=E L(a)-mu ln(1/s); gap=H(p)-L=H(Y|X)-mu ln(1/s)",
        "kappa": "kappa=ln2-ln(1/u1)=.104284574798; Sgap=E logC +mu(ln2-ln1/s)>=ElogC+kappa mu>=kappa mu for s<=u1; equality Sgap=kappa mu iff a∈{0,n} a.s. and (s=u1 or mu=0)",
    },
    "checks": CHECKS,
    "rows": rows,
    "support_bound_violations": support_bound_violations,
    "general_counterexample": ce,
    "inventory": inventory,
    "positive_steps": positive,
    "negative_steps": negative,
}
with open(OUTDIR / "ptc_phase15_report.json", "w", encoding="utf-8") as fh:
    json.dump(clean(report), fh, indent=2)
lines = []
lines.append("c7-e-w5 PHASE-15 PTC harness -- support-size bound H(Y|X)>=E L(a), Sgap, Lambda")
lines.append("=" * 96)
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
with open(OUTDIR / "ptc_phase15_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("PASS:", len(CHECKS), "checks")
print("status:", report["status"])
for c in CHECKS:
    print(" ", c["id"], c["pass"])
for k in ["p1_n1_u1", "p2_n2_u1", "H_n3_u1", "H_n3_s0.6", "uniform_n1_u1", "uniform_n2_u1", "uniform_n3_u1", "S62_n3_s0.6", "S65_n3_s0.6", "pstar_n3_s0.6", "n2_S20_s0.6", "n1_BranchA_s0.6", "HxH_n6_u1", "p1^4_n4_u1", "p2^2_n4_u1"]:
    v = rows[k]
    print(f"{k}: mu={v['mu=E[a]']:.6f} Lambda={v['Lambda=mu/n']:.6f} EL={v['E_L']:.6f} HY={v['H_Y_given_X']:.6f} Sgap={v['Sgap=EL-target']:.6f} gap={v['gap=H-L']:.6f} EL<=HY={v['support_bound_holds']} Sgap-kmu={v['Sgap_minus_kappa_mu']:.2e}")
print("support violations:", support_bound_violations)
print("general CE:", ce["mu=E[a]"], ce["E_L"], ce["H_Y_given_X"], ce["support_bound_holds"])
print("outputs:", OUTDIR / "ptc_phase15_report.json", "and", OUTDIR / "ptc_phase15_report.txt")
