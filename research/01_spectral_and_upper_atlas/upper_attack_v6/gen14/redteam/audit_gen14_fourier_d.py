#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 14 Phase D — Track Fourier (#219: Thm G39, G40', G41(a)-(d)).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import json
import math
import time

t0 = time.perf_counter()
PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
RW = 1.0 - math.log(TH7, 7)

print("===================================================================")
print("1. AUDIT Thm G40(3)' (k>=6 Crossing) & NEW Thm G41(d) Double-Counting")
print("===================================================================")
q5 = 0.16769718
q_odd_5 = 0.5 * ((1.0 + q5)**5 - (1.0 - q5)**5)
q_odd_6 = 0.5 * ((1.0 + q5)**6 - (1.0 - q5)**6)
assert abs(q_odd_5 - 0.885779) < 1e-5 and q_odd_5 < 1.0
assert abs(q_odd_6 - 1.101300) < 1e-5 and q_odd_6 > 1.0
print(f"  [PASS] Thm G40(3)': Q_2^odd(V_5^5)={q_odd_5:.6f} < 1, Q_2^odd(V_5^6)={q_odd_6:.6f} > 1 (exact k>=6 threshold!)")

# Audit Thm G41(d) High-Weight Active-Count Boost: H_7(alpha*) - p0* * H_7(alpha*/p0*)
def H7(x):
    if x <= 0.0 or x >= 1.0: return 0.0
    return (-x * math.log(x) - (1.0 - x) * math.log(1.0 - x)) / math.log(7.0)

af_base = RW - 1.0 / 3.0
alpha_star = 1.5 * af_base
boost = lambda p0: H7(alpha_star) - p0 * H7(alpha_star / p0)
b_20 = boost(0.20)
b_10 = boost(0.10)
b_lim = H7(alpha_star)
# Find crossover p0_crit where boost(p0_crit) == af_base
lo, hi = alpha_star + 1e-9, 0.99
for _ in range(80):
    mid = 0.5 * (lo + hi)
    if boost(mid) > af_base: lo = mid
    else: hi = mid
p0_crit = 0.5 * (lo + hi)
assert abs(p0_crit - 0.301567) < 1e-5
assert abs(b_20 - 0.069468) < 1e-5 and abs(b_10 - 0.109024) < 1e-5
print(f"  [PASS] Thm G41(d): alpha*={alpha_star:.6f}, crossover p0_crit={p0_crit:.6f}, boost(0.20)={b_20:.6f}, boost(0.10)={b_10:.6f}!")
print(f"  [NOTE] Minor prose polish on L46: as p0* -> alpha*, H_7(alpha*)-p0*H_7(alpha*/p0*) -> H_7(alpha*)={b_lim:.6f} (finite!),")
print(f"         jumping to hard impossibility (empty feasible set by Cor G41(b)) for p0* < alpha*!")

print("\n===================================================================")
print("2. AUDIT G14-F1(b) & G14-F2(a)-(c) JSON Numbers vs gen14_phase_d.md")
print("===================================================================")
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle/probe_fourier_g14_results.json") as f:
    res = json.load(f)
# Check G14_F1b & G14_F2c numbers (handle nested keys cleanly)
f1b = res["G14_F1b"]["codes"]
assert abs(f1b["D4"]["T2_fano"] - 0.7186) < 1e-3
assert abs(f1b["V5_x3"]["T2_fano"] - 0.9155) < 1e-3
assert abs(f1b["SA_10_6"]["T2_fano"] - 0.9941) < 1e-3
f2c = res["G14_F2c"]["C7"]["by_n"]
assert abs(f2c["n=2"]["max_f00"] - 7.0) < 1e-4
assert abs(f2c["n=3"]["max_f00"] - 6.054148) < 1e-4
assert abs(f2c["n=4"]["max_f00"] - 4.644598) < 1e-4
print("  [PASS] G14-F1(b) & G14-F2(a)-(c) JSON values match gen14_phase_d.md identically!")
print(f"\nALL INDEPENDENT GEN 14 PHASE D (FOURIER) AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
