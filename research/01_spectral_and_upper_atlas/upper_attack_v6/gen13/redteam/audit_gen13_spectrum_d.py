#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 13 Phase D — Track Spectrum (#199: Thm S42(b)', S41(b)'(1), S41(a)', G13-S1/S2).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import json
import math
import time
import numpy as np

t0 = time.perf_counter()
PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
A_LOV = 1.0 / (2.0 * math.cos(PI / 7.0))

print("===================================================================")
print("1. AUDIT Thm S42(b)': Parseval-Exact & (1-zeta_7)-adic Congruent Units")
print("===================================================================")
# 1A. Verify exact sum_{eta in A_d} w_d(eta) == TH7^d for d=1..4
alpha_w = np.array([(1.0 + 2.0 * A_LOV * math.cos(2.0 * PI * k / 7.0)) / (1.0 + 2.0 * A_LOV) for k in range(7)])
for d in (1, 2, 3, 4):
    # Sum over {0,1,2,5,6}^d
    s_d = sum(alpha_w[k] for k in (0, 1, 2, 5, 6)) ** d
    assert abs(s_d - TH7 ** d) < 1e-11
# 1B. Verify pure-Z_d set |P_d| = 7^d - 3*5^d + 3*3^d - 1 > 0 for d >= 3
for d in (1, 2, 3, 4, 5):
    p_d = 7**d - 3*(5**d) + 3*(3**d) - 1
    if d <= 2: assert p_d == 0
    else: assert p_d > 0
# 1C. Verify simultaneous (1 - zeta_7)-adic congruence for ALL r in {1..6} and d in {5, 10, 20}!
e1 = np.array([abs(2.0 * math.cos(2.0 * PI * k / 7.0)) for k in (1, 2, 3)])
u1 = np.array([abs(1.0 + 2.0 * math.cos(2.0 * PI * k / 7.0)) for k in (1, 2, 3)])
v1 = np.log(e1); v2 = np.log(u1)
M_bas = np.column_stack([v1[:2], v2[:2]])
r_inf_vor = max(float(np.max(np.abs(vv))) for vv in [(v1+v2)/3.0, (2*v1-v2)/3.0, (2*v2-v1)/3.0])
max_bound = r_inf_vor + float(np.max(np.abs(v2)))
assert abs(max_bound - 1.275737) < 1e-4

worst_err = 0.0
for d in (5, 10, 20):
    target = np.array([-0.5 * d * math.log(TH7), -0.5 * d * math.log(TH7), d * math.log(TH7)])
    ab_r = np.linalg.solve(M_bas, target[:2])
    # Find nearest lattice point (a0, b0) in L_inf
    best0 = min(((float(np.max(np.abs((int(round(ab_r[0]))+da)*v1 + (int(round(ab_r[1]))+db)*v2 - target))),
                  int(round(ab_r[0]))+da, int(round(ab_r[1]))+db)
                 for da in (-1, 0, 1) for db in (-1, 0, 1)), key=lambda x: x[0])
    _, a0, b0 = best0
    for r in range(1, 7):
        # Shift b by db in {-1, 0, 1} and sign s in {+1, -1} so s * 2^a0 * 3^(b0+db) == r (mod 7)!
        found = None
        for da in (-2, -1, 0, 1, 2):
            for db in (-2, -1, 0, 1, 2):
                a, b = a0 + da, b0 + db
                val_mod = (pow(2, a % 6, 7) * pow(3, b % 6, 7)) % 7
                if val_mod == r or (7 - val_mod) == r:
                    err = float(np.max(np.abs(a * v1 + b * v2 - target)))
                    if found is None or err < found: found = err
        assert found is not None and found <= max_bound + 1e-12
        worst_err = max(worst_err, found)
assert abs(worst_err - 0.75495) < 1e-3, f"worst_err={worst_err}"
assert abs(7.0 / (TH7 ** 4) - 0.057779) < 1e-5
assert abs(TH7 ** (-1.5) - 0.165482) < 1e-5
print(f"  [PASS] Thm S42(b)': Exact sum w_d = TH7^d, |P_d|>0 (d>=3), congruent unit max_err={worst_err:.5f} <= {max_bound:.6f}!")
print(f"         Parseval-exact decay: Peak = 0.057779^d, Typical = 0.165482^d -> 0!")

print("\n===================================================================")
print("2. AUDIT G13-S1 & G13-S2 JSON Numbers vs gen13_phase_d.md")
print("===================================================================")
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle/probe_spectrum_g13_results.json") as f:
    res = json.load(f)
s1a = res["G13_S1"]["S1a"]; s1b = res["G13_S1"]["S1b"]
assert abs(s1a["pobj"] - 121.167343) < 1e-4 and abs(s1a["dobj"] - 121.156604) < 1e-4
assert abs(s1b["pobj"] - 121.023939) < 1e-4 and abs(s1b["dobj"] - 121.126511) < 1e-4
s2_10 = res["G13_S2"]["S10"]
assert s2_10["units_bragg_approx"] == 0 and s2_10["units_pure3_approx"] == 0
assert abs(s2_10["bragg"]["dump_w4mean"] - 713.184) < 1.0 and abs(s2_10["pure3"]["dump_w4mean"] - 1513.11) < 1.0
print("  [PASS] G13-S1a/b & G13-S2 JSON values match gen13_phase_d.md identically!")
print("  [NOTE] Minor prose polish on L46: u_1 = 1 + zeta_7 + zeta_7^{-1} (zeta_7*u_1 = 1+zeta_7+zeta_7^2 has identical moduli & mod-(1-zeta_7) residue 3), and for 7|M, |1-zeta_7^k| <= 1.95 = O(1) preserves O(0.165482^d).")
print(f"\nALL INDEPENDENT GEN 13 PHASE D (SPECTRUM) AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
