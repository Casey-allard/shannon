#!/usr/bin/env python3
"""00: evidence that the C in [1/3,1/2) branch of the w1 04_cost_dp.cpp phi_val
uses the wrong two-valued extremiser (m=3,k=1) whereas the minimum-entropy
distribution with collision C has m=3,k=2 there.  fast_eval.hpp (m=2,3 full
k loop) is correct."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib92 as L
OUT = os.path.join(os.path.dirname(HERE), "outputs")

def phi_04(C):
    if C >= 1.0 - 1e-15: return 0.0
    if C <= 1.0/3.0 + 1e-14: return math.log(3.0)
    if C >= 0.5:
        s = math.sqrt(2.0*C - 1.0); a = 0.5*(1.0-s); b = 0.5*(1.0+s)
        h = 0.0
        if a > 0: h -= a*math.log(a)
        if b > 0: h -= b*math.log(b)
        return h
    s = math.sqrt((3.0*C - 1.0)*0.5); a = (1.0-s)/3.0; b = (1.0+2.0*s)/3.0
    h = 0.0
    if a > 0: h -= 2.0*a*math.log(a)
    if b > 0: h -= b*math.log(b)
    return h

def phi_fasteval(C):
    # fast_eval.hpp formula: full m=2,3 k-loop
    if C >= 1.0 - 1e-15: return 0.0
    if C <= 1.0/3.0 + 1e-14: return math.log(3.0)
    best = 1e300
    for m in (2, 3):
        for k in range(1, m):
            V = C - 1.0/m
            if V < -1e-13: continue
            Vp = max(V, 0.0)
            db = math.sqrt(Vp*(m-k)/(k*m)); da = math.sqrt(Vp*k/((m-k)*m))
            b = 1.0/m + db; a = 1.0/m - da
            if a < -1e-12: continue
            aa = max(a, 0.0)
            ent = -k*b*math.log(b)
            if aa > 0: ent -= (m-k)*aa*math.log(aa)
            if ent < best: best = ent
    return best

grid = np.linspace(1.0/3.0, 1.0, 40001)
d04 = np.array([phi_04(float(c)) - L.phi_float(float(c)) for c in grid])
dfe = np.array([phi_fasteval(float(c)) - L.phi_float(float(c)) for c in grid])
res = {
 "phi_04_minus_full": {"max_abs": float(np.abs(d04).max()),
                       "max_positive": float(d04.max()),
                       "at_C_0.4": phi_04(0.4) - L.phi_float(0.4),
                       "at_C_1/3": phi_04(1/3) - L.phi_float(1/3),
                       "at_C_0.5": phi_04(0.5) - L.phi_float(0.5)},
 "phi_fasteval_minus_full": {"max_abs": float(np.abs(dfe).max())},
}
# how often does C<0.5 occur in the baseline identity trie?
K = np.array(L.K21, dtype=np.int64)
D, wt = L.mitm_D(K, split=10)
w = L.weights_from_wt(wt); p = w/w.sum()
dig = (D.astype(np.int64) + 1)
parent = np.zeros(len(D), dtype=np.int64); mass = np.array([1.0])
stats = []
for lev in range(21):
    key = parent*3 + dig[:, lev]
    uk, inv = np.unique(key, return_inverse=True)
    mc = np.bincount(inv, weights=p, minlength=len(uk))
    par = uk // 3
    ratio = mc / mass[par]
    C = np.bincount(par, weights=ratio*ratio, minlength=len(mass))
    gm = mass
    low = (C < 0.5) & (gm > 0)
    between = (C < 0.5) & (C > 1/3 + 1e-12) & (gm > 0)
    stats.append({"level": lev, "n_blocks": int(len(C)),
                  "fraction_mass_C_lt_half": float(gm[low].sum()),
                  "fraction_mass_C_in_(1/3,1/2)": float(gm[between].sum()),
                  "sum_gm_times_delta_04": float(np.sum(gm*(np.array([phi_04(float(c)) for c in C]) - np.array([L.phi_float(float(c)) for c in C]))))})
    parent = inv.astype(np.int64); mass = mc
res["baseline_identity_levels"] = stats
res["baseline_identity_Rphi_wrong_branch"] = float(sum(s["sum_gm_times_delta_04"] for s in stats)) + 0.94689781016814223
res["baseline_identity_Rphi_correct_float"] = 0.94689781016814223
with open(os.path.join(OUT, "00_phi_branch_alert.json"), "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "baseline_identity_levels"}, indent=1))
print("per-level mass fraction C in (1/3,1/2):", [round(s["fraction_mass_C_in_(1/3,1/2)"],3) for s in stats])
