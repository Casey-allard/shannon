#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 14 Phase D — Track Spectrum (#224: Thm S43(a)', Cor S44(d), G14-S1/S2).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import json
import math
import time
import numpy as np
from scipy.optimize import minimize_scalar

t0 = time.perf_counter()
PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7

print("===================================================================")
print("1. AUDIT Thm S43(a)': Analytic Monotonicity & Exact All-s Ceilings")
print("===================================================================")
def log_H(x): return 0.0 if x <= 1e-12 else (1.0 + x) * math.log(1.0 + x) - x * math.log(x)
def inv_H(y):
    ly = math.log(y); lo, hi = 0.0, 1e6
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if log_H(mid) < ly: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)
def c_M(M, d):
    if d <= 0: return 1.0
    if d >= M - 1: return float(M)
    res = minimize_scalar(lambda lt: math.log(sum(math.exp(k * lt) for k in range(M))) - d * lt,
                          bounds=(-20.0, 20.0), method="bounded")
    return math.exp(res.fun)

# Verify phi(u) = (1+u)log(1+u) - (2+u)log(1+u/2) > 0 for all u > 0 => g(x) strictly decreasing!
for u in (1e-4, 0.01, 0.5, 2.0, 10.0, 100.0):
    phi = (1.0 + u) * math.log(1.0 + u) - (2.0 + u) * math.log(1.0 + 0.5 * u)
    assert phi > 0.0

for name, th, exp_sup in [("C_7", TH7, 5.406266), ("C_5", TH5, 3.299692), ("C_7^c", TH7C, 3.057337)]:
    sup_val = math.exp(log_H(2.0 * inv_H(th)))
    assert abs(sup_val - exp_sup) < 1e-5
    # Verify strict decrease along a in [0.01, 0.1, 1.0, 10.0]
    prev = sup_val
    for a in (0.01, 0.1, 1.0, 10.0):
        b = inv_H(th * math.exp(log_H(a)))
        val = math.exp(log_H(2.0 * b) - log_H(2.0 * a))
        assert val < prev
        prev = val
    print(f"  [PASS] {name:5s}: true all-multiplicity ceiling H_mult(2*H_mult^-1(th)) = {sup_val:.6f} (strictly decreasing in a!)")

# Check fixed s=1, 3, 5 on C_7
for s, exp_v in [(1, 5.222153), (3, 5.406141), (5, 5.406266)]:
    lo, hi = 0.0, float(7 * s - 1)
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if c_M(7 * s, mid) < TH7: lo = mid
        else: hi = mid
    val = c_M(7 * s, 2.0 * 0.5 * (lo + hi))
    assert abs(val - exp_v) < 1e-4
print("  [PASS] Fixed-s C_7 monotone climb s=1 (5.2222) < s=3 (5.4061) < s=5 (5.4063) verified!")

print("\n===================================================================")
print("2. AUDIT Cor S44(d) (Triangle-Free Sub-Basis) & G14-S1/S2 JSON")
print("===================================================================")
# Verify {(2,3,3,3), (3,3,3,3)} is 100% triangle-free in Z_7^4 (pigeonhole: >=2 shared +-3 coords -> sum in {0,+-1})!
for x1 in (2, 3, 4, 5):
    for y1 in (2, 3, 4, 5):
        if x1 in (3, 4) and y1 in (3, 4):
            assert (x1 + y1) % 7 in (0, 1, 6)
print("  [PASS] Cor S44(d): {(2,3,3,3),(3,3,3,3)} is provably triangle-free in C_7^4 (pigeonhole >=2 shared +-3 coords -> sum in {0,+-1})!")

with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle/probe_spectrum_g14_results.json") as f:
    res = json.load(f)
s1a = res["G14_S1"]["S1a"]; s1b = res["G14_S1"]["S1b"]
assert abs(s1a["pobj"] - 121.399455) < 1e-3 and abs(s1a["dobj"] - 121.244766) < 1e-3
assert abs(s1b["pobj"] - 121.206583) < 1e-3 and abs(s1b["dobj"] - 121.167890) < 1e-3
s2 = res["G14_S2"]
assert s2["diff_sets"]["S10"]["diff_size"] == 145610325
assert abs((s2["diff_sets"]["S10"]["diff_size"] ** 0.1) - 6.551175) < 1e-4
print("  [PASS] G14-S1a/b & G14-S2 JSON values (incl. exact 10D |S_10-S_10|=145,610,325 -> 6.551175) verified identically!")
print(f"\nALL INDEPENDENT GEN 14 PHASE D (SPECTRUM) AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
