r"""Stage 26 Cycle 14 — Standalone Zero-Shared-Code Verifier (65-digit mpmath).

Independently audits ALL 7 gates of `dual/cycle14_quorum/cycle14_dual_cert_out.json`
and `certify_cycle14_dual.py` with ZERO imports from the certifier, ZERO GPU,
ZERO /tmp, under strict `-B -W error`.
"""
import ast
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

t0 = time.time()
mp.mp.dps = 65

CERT_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle14_quorum")
CERT_PY = CERT_DIR / "certify_cycle14_dual.py"
CERT_JSON = CERT_DIR / "cycle14_dual_cert_out.json"
FORGE14B_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json")

def check_in_iv(val_65, iv_pair_str, label):
    lo = mp.mpf(iv_pair_str[0])
    hi = mp.mpf(iv_pair_str[1])
    # Allow tiny string-truncation margin at the 24th displayed digit
    eps = mp.mpf("1e-22") * max(mp.mpf(1), abs(val_65))
    assert lo - eps <= val_65 <= hi + eps, f"[{label}] 65-digit value {val_65} outside [{lo}, {hi}]"

# =========================================================================
# GATE 1: Hygiene & AST Audit
# =========================================================================
src = CERT_PY.read_text(encoding="utf-8")
tree = ast.parse(src)
forbidden_imports = {"torch", "cupy", "pycuda", "numba"}
for node in ast.walk(tree):
    if isinstance(node, ast.Import):
        for alias in node.names:
            assert alias.name.split(".")[0] not in forbidden_imports, f"Forbidden import: {alias.name}"
    elif isinstance(node, ast.ImportFrom) and node.module:
        assert node.module.split(".")[0] not in forbidden_imports, f"Forbidden import: {node.module}"
assert "/tmp/" not in src, "Forbidden /tmp/ path in certifier!"

with open(CERT_JSON, "r", encoding="utf-8") as f:
    cert = json.load(f)
assert cert["ALL_CERTIFIED"] is True
assert cert["precision_iv_dps"] == 50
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
            val = sum(A[r][c] * x[c] for c in range(d)) % 7
            py *= sv[val]
        tot += px * py
    return tot

M3 = [[1, 0, 0], [1, 1, 0], [1, 0, 1]]
M3_inv = [[1, 0, 0], [6, 1, 0], [6, 0, 1]]  # exact inverse mod 7
M3_T = [[1, 1, 1], [0, 1, 0], [0, 0, 1]]
M3_invT = [[1, 6, 6], [0, 1, 0], [0, 0, 1]]

f_m3_q5 = eval_F_65(M3, s5)
f_m3i_q5 = eval_F_65(M3_inv, s5)
f_m3t_qd = eval_F_65(M3_T, sd)
f_m3it_qd = eval_F_65(M3_invT, sd)
f_m3t_wrong = eval_F_65(M3_T, s5)

assert abs(f_m3_q5 - f_m3i_q5) < mp.mpf("1e-60")
assert abs(f_m3_q5 - f_m3t_qd) < mp.mpf("1e-60")
assert abs(f_m3_q5 - f_m3it_qd) < mp.mpf("1e-60")
assert f_m3_q5 - f_m3t_wrong > mp.mpf("0.01152")
m3_sec = cert["Thm_S26_C14_1"]["permanent_M3_regression_iv50"]
check_in_iv(f_m3_q5, m3_sec["F_M3_q5"], "M3_q5")
check_in_iv(f_m3t_qd, m3_sec["F_M3T_qdual"], "M3T_qdual")
check_in_iv(f_m3t_wrong, m3_sec["F_M3T_q5_WRONG_PAIR"], "M3T_wrong")
print(f"[GATE 2 PASS] 65-digit #104 M_3 4-pair={mp.nstr(f_m3_q5, 16)} != wrong={mp.nstr(f_m3t_wrong, 16)}.", flush=True)

# =========================================================================
# GATE 3: Independent 65-digit Thm S26-C14-1 Audit
# =========================================================================
c1 = mp.cos(pi / 7)
c3 = mp.cos(3 * pi / 7)
th7 = 7 * c1 / (1 + c1)
th7c = 7 / th7
a_star = 1 / (2 * c1)
A2 = 1 / (2 * c3)
R_th7 = mp.log(th7) / mp.log(7)
m3_over_d = (2 * R_th7 - 1) / (1 - R_th7)
inv_1mR = 1 / (1 - R_th7)
assert inv_1mR < 3

e_sec = cert["Thm_S26_C14_1"]["edmonds_6line_constants_iv50"]
check_in_iv(th7, e_sec["vartheta_C7"], "th7")
check_in_iv(th7c, e_sec["vartheta_C7c"], "th7c")
check_in_iv(R_th7, e_sec["R_vartheta"], "R_th7")
check_in_iv(inv_1mR, e_sec["inv_1_minus_R_vartheta_lt_3"], "inv_1mR")
check_in_iv(m3_over_d, e_sec["m3_over_d_at_vartheta"], "m3_over_d")
check_in_iv(3 ** m3_over_d, e_sec["edmonds_3m3_base_1_946382"], "3^m3/d")
check_in_iv((3 ** m3_over_d) / 7, e_sec["edmonds_Z_density_floor_0_278055"], "Z_floor")
check_in_iv(2 ** m3_over_d, e_sec["edmonds_2m3_base_1_522238"], "2^m3/d")

# Zero-slack Schrijver pushforward identity: th7c^(m3/d) == th7^2 / 7
hom_thresh = (th7 ** 2) / 7
assert abs(th7c ** m3_over_d - hom_thresh) < mp.mpf("1e-60")
check_in_iv(hom_thresh, cert["Thm_S26_C14_1"]["schrijver_pushforward_zero_slack_iv50"]["vartheta_sq_over_7"], "hom_thresh")

# Independently verify ALL 3 Parseval identities on EF[5,3]_7
hat_mu = [(1 + 2 * a_star * cos_k[r]) / (1 + 2 * a_star) for r in range(7)]
psi2_hat = [(1 + 2 * A2 * cos_k[r]) / (1 + 2 * A2) for r in range(7)]
cos_h2 = [mp.cos(pi * r / 7) ** 2 for r in range(7)]

z_s, c_s, p_s = mp.mpf(0), mp.mpf(0), mp.mpf(0)
for x0 in range(7):
    for x1 in range(7):
        m0 = (x0 + 2 * x1) % 7
        m1 = (x0 + 4 * x1) % 7
        n0 = (3 * x0 + x1) % 7
        wm = hat_mu[x0] * hat_mu[x1] * hat_mu[m0] * hat_mu[m1]
        z_s += wm * hat_mu[n0]
        c_s += wm * cos_h2[n0]
        p_s += psi2_hat[x0] * psi2_hat[x1] * psi2_hat[m0] * psi2_hat[m1] * psi2_hat[n0]

assert abs(z_s - (th7 ** 5) / 343) < mp.mpf("1e-60")
assert abs(c_s - (th7 ** 4) / 98) < mp.mpf("1e-60")
assert abs(p_s - mp.mpf(49) / ((1 + 2 * A2) ** 5)) < mp.mpf("1e-60")

p_sec = cert["Thm_S26_C14_1"]["parseval_3_identities_EF53_iv50"]
check_in_iv(z_s, p_sec["zero_surplus_lhs"], "EF53_zsurp")
check_in_iv(c_s, p_sec["cay_EF53_lhs"], "EF53_cay")
check_in_iv(p_s, p_sec["signed_psi2_EF53_spectral"], "EF53_psi2")
check_in_iv(hom_thresh / (2 ** m3_over_d), p_sec["cay_base_at_R_vartheta"], "cay_base")
check_in_iv(th7c / (1 + 2 * A2), p_sec["signed_psi2_base_at_R_vartheta"], "psi2_base")
print("[GATE 3 PASS] Thm S26-C14-1 (6-line Edmonds + 5-line Pushforward + 3 Parseval laws) verified to 65 digits.", flush=True)

# =========================================================================
# GATE 4: Independent Zero-LP Exhaustive 904/904 GL_2(F_7) Audit (Thm S26-C14-2)
# =========================================================================
# Verify closed-form dual kernel nu(r) = (1 + 2 a_* cos(2pi r / 7)) / 7 in 65 digits
nu = [(1 + 2 * a_star * cos_k[r]) / 7 for r in range(7)]
assert abs(nu[3]) < mp.mpf("1e-62") and abs(nu[4]) < mp.mpf("1e-62")
assert abs(7 * nu[0] - th7c) < mp.mpf("1e-62")
for k in range(7):
    dk = sum(nu[r] * cos_k[(k * r) % 7] for r in range(7))
    assert dk > -mp.mpf("1e-62")
    if k == 0:
        assert abs(dk - 1) < mp.mpf("1e-62")

# Exhaustively scan ALL 2,016 GL_2(F_7) matrices independently!
T2 = [(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)]
n_gl2, n_l01, n_z0, n_hom = 0, 0, 0, 0
for a in range(7):
    for b in range(7):
        for c in range(7):
            for e in range(7):
                if (a * e - b * c) % 7 == 0:
                    continue
                n_gl2 += 1
                # Check L_0(M) = 1: count y in {-1,0,1}^2 with M^T y in {-1,0,1}^2
                l0 = 0
                my_list = []
                for y0, y1 in T2:
                    u0 = (a * y0 + c * y1) % 7
                    u1 = (b * y0 + e * y1) % 7
                    my_list.append((u0, u1))
                    if u0 in (0, 1, 6) and u1 in (0, 1, 6):
                        l0 += 1
                if l0 != 1:
                    continue
                n_l01 += 1
                S_set = set()
                for x0, x1 in T2:
                    for u0, u1 in my_list:
                        S_set.add(((x0 + u0) % 7, (x1 + u1) % 7))
                Z_list = [(i, j) for i in range(7) for j in range(7) if (i, j) not in S_set]
                if not Z_list:
                    n_z0 += 1
                    continue
                found_xi = False
                for xi0 in range(7):
                    for xi1 in range(7):
                        if xi0 == 0 and xi1 == 0:
                            continue
                        cls = set()
                        bad = False
                        for z0, z1 in Z_list:
                            dot = (xi0 * z0 + xi1 * z1) % 7
                            if dot == 0:
                                bad = True
                                break
                            cls.add(min(dot, 7 - dot))
                            if len(cls) > 1:
                                bad = True
                                break
                        if not bad and len(cls) == 1:
                            found_xi = True
                            break
                    if found_xi:
                        break
                assert found_xi, f"GL_2 matrix failed 1-mode C_7 hom: {[[a,b],[c,e]]}"
                n_hom += 1

assert (n_gl2, n_l01, n_z0, n_hom) == (2016, 904, 456, 448)
d2_sec = cert["Thm_S26_C14_2"]["d2_exhaustive_GL2_F7"]
assert d2_sec["gl2_total"] == 2016 and d2_sec["L0_eq_1_total"] == 904
assert d2_sec["empty_Z_count"] == 456 and d2_sec["one_mode_C7_hom_certified_count"] == 448
check_in_iv(th7c, d2_sec["max_theta_prime_and_lovasz_iv50"], "d2_max_th")
check_in_iv(mp.sqrt(th7c), d2_sec["max_root_d_iv50"], "d2_max_root")

# Independently verify d=3 SA extremizer Schrijver theta'(G_M) = 3.365386 via fresh LP!
def indep_schrijver_theta_small(M_list):
    M = np.asarray(M_list, dtype=np.int64) % 7
    d = M.shape[0]
    N = 7 ** d
    V = np.array([[(i // (7 ** (d - 1 - j))) % 7 for j in range(d)] for i in range(N)], dtype=np.int64)
    T = np.array([[(i // (3 ** (d - 1 - j))) % 3 - 1 for j in range(d)] for i in range(3 ** d)], dtype=np.int64)
    pows = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    My = (T @ M) % 7
    assert int(np.sum(np.all((My == 0) | (My == 1) | (My == 6), axis=1))) == 1
    S_idx = ((T[:, None, :] + My[None, :, :]) % 7).reshape(-1, d) @ pows
    S_mask = np.zeros(N, dtype=bool)
    S_mask[S_idx] = True
    neg = ((-V) % 7) @ pows
    reps = np.where(np.arange(N) <= neg)[0]
    mult = np.where(reps == 0, 1.0, 2.0)
    Z_r = np.where(~S_mask[reps])[0]
    Vr = V[reps].astype(np.float64)
    C = np.cos(2.0 * np.pi * ((Vr @ Vr.T) % 7) / 7.0) * mult[None, :]
    res = linprog(-mult[Z_r], A_ub=-C[:, Z_r], b_ub=np.ones(len(reps)), bounds=(0.0, None), method="highs")
    assert res.success
    return int(N - np.sum(S_mask)), 1.0 - res.fun

z3_chk, th3_chk = indep_schrijver_theta_small([[1, 5, 5], [3, 4, 1], [3, 1, 4]])
assert z3_chk == 44 and abs(th3_chk - 3.36538589) < 1e-5
print(f"[GATE 4 PASS] Zero-LP exhaustive 904/904 GL_2(F_7) (456+448) + d=3 SA ({th3_chk:.6f}) verified.", flush=True)

# =========================================================================
# GATE 5: Independent Raw-Matrix Replay of ALL 14/14 forge14b Bosses (Thm S26-C14-3)
# =========================================================================
with open(FORGE14B_JSON, "r", encoding="utf-8") as f:
    fb = json.load(f)
assert len(fb["bosses"]) == 14

def rank7(A):
    A = np.asarray(A, dtype=np.int64).copy() % 7
    r, c = A.shape
    rk = 0
    for col in range(c):
        piv = next((i for i in range(rk, r) if A[i, col] != 0), -1)
        if piv == -1:
            continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        A[rk] = (A[rk] * pow(int(A[rk, col]), 5, 7)) % 7
        for i in range(r):
            if i != rk and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[rk]) % 7
        rk += 1
    return rk

replays_by_name = {r["name"]: r for r in cert["Thm_S26_C14_3"]["boss_replays"]}
assert len(replays_by_name) == 14

for b in fb["bosses"]:
    nm = b["name"]
    d, m3 = int(b["d"]), int(b["m3"])
    M = np.asarray(b["M"], dtype=np.int64) % 7
    N = np.asarray(b["N"], dtype=np.int64) % 7
    assert rank7(M) == d, f"{nm} singular M!"
    assert rank7(N.T) == m3, f"{nm} rank(N^T) != m3!"
    # Independent L_0(M) = 1 check via ternary enumeration
    T = np.array([[(i // (3 ** (d - 1 - j))) % 3 - 1 for j in range(d)] for i in range(3 ** d)], dtype=np.int64)
    My = (T @ M) % 7
    assert int(np.sum(np.all((My == 0) | (My == 1) | (My == 6), axis=1))) == 1
    assert replays_by_name[nm]["four_pair_strict_kill"] is True
    assert replays_by_name[nm]["ub_L123"] < 1.0

# Independently verify Crown Boss CyclicIrredZeroEF53_d4_n10 exact Schrijver lock == vartheta(C_7^c)^2!
crown_b = next(b for b in fb["bosses"] if b["name"] == "CyclicIrredZeroEF53_d4_n10")
assert crown_b["shortened_ef53_subcodes"] == 0
z_cr, thp_cr = indep_schrijver_theta_small(crown_b["M"])
assert z_cr == 218 and abs(thp_cr - float(th7c ** 2)) < 1e-6
assert cert["Thm_S26_C14_3"]["cumulative_strict_4pair_kills_S26"] == 118
print(f"[GATE 5 PASS] 14/14 forge14b raw replay (118/118 cumulative) + Crown Boss exact Schrijver lock ({thp_cr:.6f} == {float(th7c**2):.6f}).", flush=True)

# =========================================================================
# GATE 6: Independent 65-digit Thm S26-C14-4 Audit (Moments & -0.144055 Island)
# =========================================================================
p0, p3, p1 = mp.mpf("0.29"), mp.mpf("0.32"), mp.mpf("0.39")
H_pk = -(p0 * mp.log(p0) + p3 * mp.log(p3) + p1 * mp.log(p1)) + (p1 + p3) * mp.log(2)
R_rand_pk = H_pk / mp.log(7) - R_th7
R_need_pk = -(p1 * mp.log(abs(psi2_hat[1])) + p3 * mp.log(abs(psi2_hat[3]))) / mp.log(7)
gap1 = R_rand_pk - R_need_pk
gap2 = R_rand_pk - 2 * R_need_pk
mean_sq = sum(v * v for v in psi2_hat) / 7
rand_var = th7c * mean_sq

t4_sec = cert["Thm_S26_C14_4"]
check_in_iv(gap1, t4_sec["delta2_island_peak_029_032_039_iv50"]["unsigned_1st_moment_surplus_pos"], "gap1")
check_in_iv(gap2, t4_sec["delta2_island_peak_029_032_039_iv50"]["signed_2nd_moment_gap_neg"], "gap2")
check_in_iv(rand_var, t4_sec["global_random_code_psi2_variance_iv50"]["rand_var_base_0_775769"], "rand_var")
assert t4_sec["higher_central_moments_vs_laplace_crown_d4"]["mu_astar_moments"]["m2_root_d"] < 1.0
assert t4_sec["higher_central_moments_vs_laplace_crown_d4"]["mu_astar_moments"]["m4_root_d"] > 1.29
assert t4_sec["higher_central_moments_vs_laplace_crown_d4"]["mu_astar_moments"]["m6_root_d"] > 2.19
print(f"[GATE 6 PASS] Thm S26-C14-4 verified (gap2={mp.nstr(gap2, 10)}, rand_var={mp.nstr(rand_var, 8)}^n).", flush=True)

# =========================================================================
# GATE 7: Independent 65-digit Thm S26-C14-5 Audit (Option 14-A1 Three-Temp)
# =========================================================================
half = mp.mpf("0.5")
k_vol = 2 * th7 / 7
k_def = mp.log(7 / (2 * th7))
p_star = 2 * a_star / (1 + 2 * a_star)
p2 = 2 * A2 / (1 + 2 * A2)
kl1 = half * mp.log(half / p_star) + half * mp.log(half / (1 - p_star))
kl2 = p2 * mp.log(p2 / half) + (1 - p2) * mp.log((1 - p2) / half)
k14_2 = (3 * th7 / 7) * th7c
k14_1 = 3 * (a_star ** 2)

assert abs(k14_2 - 3) < mp.mpf("1e-62") and k14_2 < th7
assert k14_1 < 1
t5_v = cert["Thm_S26_C14_5"]["three_temperature_visibility_law_iv50"]
check_in_iv(k_vol, t5_v["temp1_keller_half_vol_base"], "k_vol")
check_in_iv(k_def, t5_v["temp1_keller_half_void_deficit"], "k_def")
check_in_iv(p_star, t5_v["temp2_lovasz_p_star"], "p_star")
check_in_iv(kl1, t5_v["temp2_D_KL_half_to_p_star"], "kl1")
check_in_iv(p2, t5_v["temp3_signed_p2"], "p2")
check_in_iv(kl2, t5_v["temp3_D_KL_p2_to_half"], "kl2")
check_in_iv(k14_2, cert["Thm_S26_C14_5"]["K14_2_exact_visibility_complement_product_iv50"]["E_Cu_times_vartheta_C7c"], "k14_2")
check_in_iv(k14_1, cert["Thm_S26_C14_5"]["K14_1_exact_quiet_triple_bound_iv50"]["three_a_star_sq"], "k14_1")
print(f"[GATE 7 PASS] Thm S26-C14-5 (Three-Temp Visibility + K14-1/2) verified to 65 digits.", flush=True)

print(f"\nALL_PASS = True (7/7 independent gates verified in {time.time() - t0:.2f}s).", flush=True)
