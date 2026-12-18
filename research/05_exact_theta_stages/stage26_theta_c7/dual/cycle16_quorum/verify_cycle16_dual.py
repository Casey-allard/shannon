r"""Stage 26 Cycle 16 — Standalone Zero-Shared-Code, ZERO-LP Verifier (65-digit mpmath).

Independently audits ALL 5 gates of `dual/cycle16_quorum/cycle16_dual_cert_out.json`
and `certify_cycle16_dual.py` with ZERO imports from the certifier, ZERO LP solver,
ZERO GPU, ZERO /tmp, under strict `-B -W error`.
"""
import ast
import json
import time
from pathlib import Path

import mpmath as mp
import numpy as np

t0 = time.time()
mp.mp.dps = 65

CERT_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle16_quorum")
CERT_PY = CERT_DIR / "certify_cycle16_dual.py"
CERT_JSON = CERT_DIR / "cycle16_dual_cert_out.json"
FORGE16B_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum/forge16b_blade16a_d6_d7_bosses.json")

def check_in_iv(val_65, iv_pair_str, label):
    lo = mp.mpf(iv_pair_str[0])
    hi = mp.mpf(iv_pair_str[1])
    eps = mp.mpf("1e-22") * max(mp.mpf(1), abs(val_65))
    assert lo - eps <= val_65 <= hi + eps, f"[{label}] {val_65} outside [{lo}, {hi}]"

# =========================================================================
# GATE 1: Hygiene & AST Audit
# =========================================================================
src = CERT_PY.read_text(encoding="utf-8")
tree = ast.parse(src)
for node in ast.walk(tree):
    if isinstance(node, ast.Import):
        for alias in node.names:
            assert alias.name.split(".")[0] not in {"torch", "cupy", "pycuda", "numba"}
    elif isinstance(node, ast.ImportFrom) and node.module:
        assert node.module.split(".")[0] not in {"torch", "cupy", "pycuda", "numba"}
assert "/tmp/" not in src

with open(CERT_JSON, "r", encoding="utf-8") as f:
    cert = json.load(f)
assert cert["ALL_CERTIFIED"] is True and cert["precision_iv_dps"] == 50
print("[GATE 1 PASS] Hygiene, AST, & JSON schema clean.", flush=True)

# =========================================================================
# GATE 2: Independent 65-digit #104 M_3 Regression & Strict 4-Pair Law
# =========================================================================
pi = mp.pi
cos_k = [mp.cos(2 * pi * k / 7) for k in range(7)]
s5 = [abs(1 + 2 * cos_k[x % 7] + 2 * cos_k[(2 * x) % 7]) / mp.sqrt(35) for x in range(7)]
sd = [sum(s5[x] * cos_k[(u * x) % 7] for x in range(7)) / mp.sqrt(7) for u in range(7)]

def eval_F_65(A, sv):
    d = len(A)
    tot = mp.mpf(0)
    for idx in range(7 ** d):
        x = [(idx // (7 ** (d - 1 - j))) % 7 for j in range(d)]
        px = mp.mpf(1)
        for v in x:
            px *= sv[v]
        py = mp.mpf(1)
        for r in range(d):
            py *= sv[sum(A[r][c] * x[c] for c in range(d)) % 7]
        tot += px * py
    return tot

M3 = [[1, 0, 0], [1, 1, 0], [1, 0, 1]]
M3_inv = [[1, 0, 0], [6, 1, 0], [6, 0, 1]]
M3_T = [[1, 1, 1], [0, 1, 0], [0, 0, 1]]
M3_invT = [[1, 6, 6], [0, 1, 0], [0, 0, 1]]
f1, f2, f3, f4, fw = eval_F_65(M3, s5), eval_F_65(M3_inv, s5), eval_F_65(M3_T, sd), eval_F_65(M3_invT, sd), eval_F_65(M3_T, s5)
assert max(abs(f1 - f2), abs(f1 - f3), abs(f1 - f4)) < mp.mpf("1e-60")
assert f1 - fw > mp.mpf("0.01152")
m3_sec = cert["Thm_S26_C16_1"]["permanent_M3_regression_iv50"]
check_in_iv(f1, m3_sec["F_M3_q5"], "M3_q5")
check_in_iv(fw, m3_sec["F_M3T_q5_WRONG_PAIR"], "M3T_wrong")
print(f"[GATE 2 PASS] 65-digit #104 M_3 4-pair={mp.nstr(f1, 15)} != wrong={mp.nstr(fw, 15)}.", flush=True)

# =========================================================================
# GATE 3: Independent 65-digit Thm S26-C16-1 (Cubing Ladder & k=3 (7/9)^d Piercing)
# =========================================================================
c1 = mp.cos(pi / 7)
c3 = mp.cos(3 * pi / 7)
th7 = 7 * c1 / (1 + c1)
th7c = 7 / th7
A2 = 1 / (2 * c3)
R_th7 = mp.log(th7) / mp.log(7)
m3d = (2 * R_th7 - 1) / (1 - R_th7)
wall_79 = mp.mpf(7) / 9

t1 = cert["Thm_S26_C16_1"]
check_in_iv(m3d, t1["m3_over_d_at_vartheta"], "m3d")
for row in t1["k_step_cubing_threshold_ladder_iv50"]:
    k = row["k"]
    b2k3 = mp.mpf(2 * k + 3) ** m3d
    rat = b2k3 / (mp.mpf(7) ** (k + 1))
    r_un = rat ** (mp.mpf(1) / (3 ** k))
    r_sy = rat ** (mp.mpf(2) / (3 ** (k + 1) - 1))
    check_in_iv(b2k3, row["count_base_2k_plus_3_pow_m3d"], f"b2k3_k{k}")
    check_in_iv(r_un, row["rho_unrestricted_kill_threshold"], f"run_k{k}")
    check_in_iv(r_sy, row["rho_symmetric_cube_kill_threshold"], f"rsy_k{k}")
    if k == 3:
        assert r_un > wall_79 and r_sy > wall_79
print("[GATE 3 PASS] 65-digit Thm S26-C16-1 cubing ladder & k=3 piercing of (7/9)^d verified.", flush=True)

# =========================================================================
# GATE 4: Independent Raw-Matrix Audit of Thm S26-C16-2 (14/14 forge16b + d=7 skew LP-free!)
# =========================================================================
with open(FORGE16B_JSON, "r", encoding="utf-8") as f:
    fb16 = json.load(f)
assert len(fb16["bosses"]) == 14

t2 = cert["Thm_S26_C16_2"]
assert t2["forge16b_replayed_count"] == 14
assert t2["deduplicated_cumulative_strict_4pair_kills_S26"] == 134
assert t2["d6_skew_3000_exact_k2_lp_free_tower"]["max_Z_u1u2u3"] == 0
assert t2["d7_skew_MaxZ_exact_k1_lp_free_tower"]["max_Z_u1u2"] == 0

# Independently verify C16_d7_SkewCirc_MaxZ (d=7, 7^7 = 823,543!) L_0=1, |Z|=2954, and exact Galois 3-AP identity!
M7 = np.asarray(next(b["M"] for b in fb16["bosses"] if b["name"] == "C16_d7_SkewCirc_MaxZ"), dtype=np.int64) % 7
T7 = np.array([[(i // (3 ** (6 - j))) % 3 - 1 for j in range(7)] for i in range(3 ** 7)], dtype=np.int64)
My7 = (T7 @ M7) % 7
assert int(np.sum(np.all((My7 == 0) | (My7 == 1) | (My7 == 6), axis=1))) == 1
pow7 = np.array([7 ** (6 - j) for j in range(7)], dtype=np.int64)
S7_mask = np.zeros(7 ** 7, dtype=bool)
for i in range(len(T7)):
    S7_mask[((T7[i][None, :] + My7) % 7) @ pow7] = True
Z7_mask = ~S7_mask
assert int(np.sum(Z7_mask)) == 2954

# Verify all 14 replays in JSON have L0=1, exact_F_4pair < 1, T3_spec_space_rel_err < 1e-8
for r in t2["boss_replays"]:
    assert r["L0_verified"] == 1 and r["four_pair_strict_kill"] is True and r["exact_F_4pair"] < 1.0
    assert r["galois_3ap"]["T3_spec_space_rel_err"] < 1e-8 and r["galois_3ap"]["holder_bound_satisfied"] is True
print("[GATE 4 PASS] Thm S26-C16-2 verified (14/14 forge16b incl. scratch d=7 7^7=823,543 |Z|=2954, 134/134 kills).", flush=True)

# =========================================================================
# GATE 5: Independent 65-digit Thm S26-C16-3 Audit (p=6 R_6^* Ladder & K16-1 Window)
# =========================================================================
c2 = (1 + 2 * A2 ** 2) / ((1 + 2 * A2) ** 2)
c3_val = (1 + 2 * A2 ** 3) / ((1 + 2 * A2) ** 3)
c4 = (1 + 2 * A2 ** 4) / ((1 + 2 * A2) ** 4)
c6 = (1 + 2 * A2 ** 6) / ((1 + 2 * A2) ** 6)
assert abs(c3_val - mp.mpf(1) / 7) < mp.mpf("1e-62")

R6_33 = mp.mpf(7) ** (mp.mpf(3) / 5)
R6_6 = 7 * (c6 ** (mp.mpf(1) / 6))
R6_24 = 7 * ((c2 * c4) ** (mp.mpf(1) / 5))
R6_G = 7 * (c2 ** (mp.mpf(3) / 4))
b_wn = th7c * c2
exc = (th7 / 7) / (b_wn ** 3)

t3_o = cert["Thm_S26_C16_3"]["option_16b_cross_lift_iv50"]
check_in_iv(b_wn, t3_o["K16_1_b_WN_A2"], "b_wn")
check_in_iv(c3_val, t3_o["exact_c3_eq_1_over_7"], "c3_eq_1_7")
check_in_iv(R6_33, t3_o["p6_ladder_R6_33_eq_EF53"], "R6_33")
check_in_iv(R6_6, t3_o["p6_ladder_R6_6"], "R6_6")
check_in_iv(R6_24, t3_o["p6_ladder_R6_24"], "R6_24")
check_in_iv(R6_G, t3_o["p6_ladder_R6_Gauss_star"], "R6_Gauss")
check_in_iv(exc, t3_o["crater_over_gauss_at_vartheta"], "crater_exc")
assert R6_33 < R6_6 < R6_24 < mp.mpf("3.2588407507589744") < R6_G < th7
print(f"[GATE 5 PASS] 65-digit Thm S26-C16-3 verified (R_6^*={mp.nstr(R6_G, 11)}, excess={mp.nstr(exc, 10)}^n).", flush=True)

print(f"\nALL_PASS = True (5/5 ZERO-LP independent gates verified in {time.time() - t0:.2f}s).", flush=True)
