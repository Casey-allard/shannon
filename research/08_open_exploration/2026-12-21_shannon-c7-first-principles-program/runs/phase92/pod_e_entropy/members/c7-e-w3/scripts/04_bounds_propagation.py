#!/usr/bin/env python3
"""04: cost-table sanity / lower bounds + propagation formulas and thresholds.

Propagation arithmetic is exact Decimal using the brief's pinned product
records; factor R_phi constants are inferred by subtraction and consistency
identities are checked.  (Independent recomputation of every large product's
R_phi is w1/w2's product-validation job; we only propagate a lower n21.)
"""
import json, math, os, sys
from decimal import Decimal, getcontext
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib92 as L
OUT = os.path.join(os.path.dirname(HERE), "outputs")
getcontext().prec = 200

R21 = Decimal("0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405733255882985517")
# brief-pinned current product records (decimal strings verbatim from brief)
CUR = {
 "n30": Decimal("1.3658630973848301868890538556431993969503"),
 "n48": Decimal("2.1860118010448583527468217452165802750968"),
 "n51": Decimal("2.312760907552949395373133759499846783842755"),
 "n57": Decimal("2.581280576387224736359533788862168234480593"),
 "n60": Decimal("2.713944323996266582825927697286675651931207"),
}
# multiplicities of n21 in each product record
MULT = {"n30": 1, "n48": 1, "n51": 2, "n57": 2, "n60": 2}
# known exact factor records
R9 = Decimal("0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907174")
R12 = Decimal("0.559088280289615205663072590188940904292717382151822745416283411446101368182433957127978878894782628513093546614807928571228725158210417298958728600019116093025")
FACT = {}
CHECKS = []
def chk(n, ok, det=None):
    CHECKS.append({"check": n, "ok": bool(ok), "detail": det})
    print(("PASS " if ok else "FAIL ") + n + ("" if det is None else " " + str(det)), flush=True)

# factor inference by subtraction
FACT["R9_from_n30"] = CUR["n30"] - R21
FACT["R27_from_n48"] = CUR["n48"] - R21
FACT["R15_from_n57"] = CUR["n57"] - 2 * R21
FACT["R18_from_n60"] = CUR["n60"] - 2 * R21
FACT["R9_from_n51_2R21"] = CUR["n51"] - 2 * R21
FACT["R9_from_n30"] = CUR["n30"] - R21
chk("n30_factor_equals_R9_from_n51", abs(FACT["R9_from_n30"] - FACT["R9_from_n51_2R21"]) < Decimal("1e-38"))
chk("n30_factor_matches_known_R9_current", abs(FACT["R9_from_n30"] - R9) < Decimal("1e-38"),
    {"n30_minus_R21": str(FACT["R9_from_n30"]), "R9_pinned": str(R9)})
chk("n57_factor_R15_matches_n36_minus_R21",
    abs(FACT["R15_from_n57"] - (Decimal("1.6343827662191055") - R21)) < Decimal("1e-15"),
    {"R15_inferred": str(FACT["R15_from_n57"])})
chk("n60_factor_R18_matches_n39_minus_R21",
    abs(FACT["R18_from_n60"] - (Decimal("1.76704651382814737") - R21)) < Decimal("1e-15"),
    {"R18_inferred": str(FACT["R18_from_n60"])})

# a new n21 value R21' = R21 - Delta (Delta>0) propagates linearly
prop = {}
for name, cur in CUR.items():
    c = MULT[name]
    prop[name] = {
        "current_pinned": str(cur), "multiplicity_of_n21": c,
        "formula": "new = current - %d*Delta" % c,
        "lowering_per_unit_Delta": c,
        "new_generic": "current - %d*Delta" % c,
        "factor_R_phi_inferred": str(cur - c * R21),
    }
# periodic families: n21^k (+) base; R_phi = k*R21 + R_base
periodic = {
 "n21^k": {"base":"empty","coords":"21k","current_formula":"k*R21",
           "new_formula":"k*(R21-Delta)=k*R21-k*Delta","lowering":"k*Delta"},
}
bases = {"empty":Decimal(0), "n9":R9, "n12":R12,
         "n15":FACT["R15_from_n57"], "n18":FACT["R18_from_n60"],
         "n27":FACT["R27_from_n48"]}
for b, Rb in bases.items():
    coeff = {"empty":"k","n9":"k","n12":"k","n15":"k","n18":"k","n27":"k"}[b]
    periodic["n21^k (+) "+b] = {
        "base": b, "coords": "21k" if b == "empty" else "21k+%d" % {"n9":9,"n12":12,"n15":15,"n18":18,"n27":27}[b],
        "R_base": str(Rb), "current_formula": "k*R21 + R_base",
        "new_formula": "k*R21 + R_base - k*Delta",
        "lowering": "k*Delta"}
# thresholds: Delta needed for n21 itself to fall below reference / product values
refs = {"R9_current": R9, "R12_current": R12, "R15_current": bases["n15"],
        "R18_current": bases["n18"], "R27_current": bases["n27"],
        "n30_current": CUR["n30"], "n42_current(2*R21)": 2*R21,
        "n51_current": CUR["n51"]}
thresholds = {}
for name, T in refs.items():
    thresholds["n21_new_below_"+name] = str(R21 - T)
# thresholds for products: Delta needed for product with multiplicity c to fall below target T
prod_thresholds = {}
targets = {"n48_current": CUR["n48"], "n57_current": CUR["n57"],
           "n60_current": CUR["n60"], "R15_current": bases["n15"],
           "R18_current": bases["n18"], "R21_baseline": R21}
for pname, cur in list(CUR.items()) + [("n42_current", 2*R21)]:
    c = MULT.get(pname, 2)
    for tname, T in targets.items():
        if cur > T:
            prod_thresholds["%s_below_%s" % (pname, tname)] = {
                "Delta_threshold": str((cur - T) / c),
                "note": "need Delta > value; lowering coefficient c=%d" % c}
# bounds on the n21 objective
bounds = {
 "order_uniform": "R_phi(pi) >= R2(pi) >= R_J(pi) >= 0 for every order pi",
 "per_transition": "cost_phi(S,j) >= cost_R2(S,j) >= cost_RJ(S,j) >= 0",
 "upper": "R_phi(pi) <= n*ln(3) - target = %s" % (Decimal(21)*Decimal(3).ln() - Decimal("4.41367274430089727356915487530657104123891898182391634055333307437627426928054504875169639934251320077097770040389514660425293743050627745271304083447")),
 "R_full_order_invariant": "-ln(sum_d p_d^2) - target",
}
# numeric hierarchy at sampled prefix masks
num = {}
# load baseline level metrics from 01
with open(os.path.join(OUT, "01_verify_baseline.json")) as fh:
    d1 = json.load(fh)
num["baseline_identity_nodes"] = d1["float64"]["nodes"]
num["baseline_identity_EC"] = d1["float64"]["EC"]
num["baseline_identity_Ephi_levels"] = d1["float64"]["Ephi_levels"]
num["baseline_identity_EL_levels"] = d1["float64"]["EL_levels"]
phi_grid = np.linspace(1.0/3.0, 1.0, 601)
min_phi_minus_neglog = float(min(L.phi_float(float(c)) + math.log(float(c)) for c in phi_grid))
num["min_phi(C)-(-ln C) over [1/3,1]"] = min_phi_minus_neglog
num["phi(1/3)=ln3"] = [L.phi_float(1/3), math.log(3)]
# recompute per-transition hierarchy on 200 random masks/j and sample orders
rng = np.random.default_rng(42)
K = np.array(L.K21, dtype=np.int64)
D, wt = L.mitm_D(K, split=10)
w = L.weights_from_wt(wt); p = w / w.sum()
viol_phi_r2 = 0; viol_r2_rj = 0; neg = 0
cache = {}
for _ in range(200):
    k = int(rng.integers(0, 20))
    S = rng.choice(21, size=k, replace=False)
    mask = sum(1 << int(x) for x in S)
    js = [j for j in range(21) if not (mask >> j) & 1]
    j = int(rng.choice(js))
    a, b, c = L.costs_at_mask(D, p, mask, j, 21, cache)
    if a < b - 1e-12: viol_phi_r2 += 1
    if b < c - 1e-12: viol_r2_rj += 1
    if c < -1e-12: neg += 1
num["per_transition_hierarchy_200_random"] = {"viol_phi_ge_R2": viol_phi_r2,
                                               "viol_R2_ge_RJ": viol_r2_rj,
                                               "viol_RJ_ge_0": neg}
# injectivity structure from 02
with open(os.path.join(OUT, "02_injective_masks.json")) as fh:
    d2 = json.load(fh)
num["noninjective_masks"] = d2["noninjective_mask_count"]
num["noninjective_states_fraction"] = d2["noninjective_mask_count"] / d2["num_masks"]
num["noninjective_transitions_total"] = d2["transitions_from_noninjective"]["total"]
num["noninjective_transitions_fraction"] = d2["transitions_from_noninjective"]["total"] / (21 * (1 << 20))
num["max_agreement_popcount"] = d2["max_agreement_popcount"]

out = {
 "phase": 92, "member": "c7-e-w3", "script": "04_bounds_propagation.py",
 "R21_decimal_work": str(R21),
 "pinned_current_records": {k: str(v) for k, v in CUR.items()},
 "inferred_factor_R_phi": {k: str(v) for k, v in FACT.items()},
 "known_factor_records": {"R9": str(R9), "R12": str(R12),
                          "R15": str(bases["n15"]), "R18": str(bases["n18"]),
                          "R27": str(bases["n27"])},
 "propagation": prop, "periodic_families": periodic,
 "n21_thresholds_Delta_to_beat": thresholds,
 "product_thresholds": prod_thresholds,
 "bounds": bounds, "numeric_sanity": num,
 "checks_total": len(CHECKS), "checks_passed": sum(1 for c in CHECKS if c["ok"]),
 "all_checks_ok": all(c["ok"] for c in CHECKS), "checks": CHECKS,
}
with open(os.path.join(OUT, "04_bounds_propagation.json"), "w") as f:
    json.dump(out, f, indent=1)
print("checks", out["checks_passed"], "/", len(CHECKS), "all_ok", out["all_checks_ok"])
print("factor R9_from_n30", FACT["R9_from_n30"])
print("n21 thresholds", json.dumps(thresholds, indent=1))
if not out["all_checks_ok"]:
    raise SystemExit(1)
