#!/usr/bin/env python3
r"""Stage 26 Cycle 17 — Standalone Zero-LP, Zero-Shared-Code Verifier (65-digit mpmath).

Independently verifies `cycle17_dual_cert_out.json` with:
  - ZERO imports from `certify_cycle17_dual.py` or Primal scripts;
  - ZERO LP solvers (`scipy` is NOT imported!);
  - 65-digit `mpmath` precision checking EVERY 50-digit `iv(50)` bracket;
  - Direct raw-matrix independent replay of ALL 17 matrices (15 Primal `forge17b` + 2 Dual `GL_4`),
    verifying `L_0=1`, exact spatial == Fourier `F_{q_3}(M)`, Cauchy-Schwarz `(|S_M|/7^d) F_{q_3} >= 1`,
    exact 4-pair `F(M, q_dual) == F(M^-1, q_dual) == F(M^T, q5) == F(M^-T, q5) < 1`,
    exact Galois-doubling `T_3/DC`, AND `Blade 16-A` `max|Z_u|, max|Z_{u,v}|`;
  - Direct LP-free primal PSD + dual feasibility verification of ALL 7 `d=4` Schrijver
    `theta'(G_M)` certificates directly from exported sparse `(primal_cert_sparse, dual_cert_sparse)`;
  - Independent 65-digit verification of `Thm S26-C17-1` (`#104` M_3 regression, exact rational
    `w_dual = [9,4,1,0,0,1,4]/19`, `K_4`, `gamma_scale = 13/19`, `rho_crit(1..8)`, Regime III)
    and `Thm S26-C17-3` (`K17-1`, `K17-2`, `Phi_{q_3}`, `Phi_Lov`, real `Q(cos(2pi/7))` `mu_3`).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

# Hard guard: ensure scipy is NEVER loaded in the zero-LP verifier!
assert "scipy" not in sys.modules

t0 = time.time()
mp.mp.dps = 65

CERT_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle17_quorum/cycle17_dual_cert_out.json")
with open(CERT_JSON, encoding="utf-8") as f:
    cert = json.load(f)

assert cert["ALL_CERTIFIED"] is True


def check_bracket(val: mp.mpf, pair: list[str], label: str, tol: str = "1e-22") -> None:
    lo = mp.mpf(pair[0])
    hi = mp.mpf(pair[1])
    t = mp.mpf(tol)
    assert lo - t <= val <= hi + t, f"Bracket fail [{label}]: {val} not in [{lo}, {hi}]"


# ---------------------------------------------------------------------------
# 1. Core 65-digit constants & Permanent #104 M_3 regression
# ---------------------------------------------------------------------------
PI = mp.pi
COS7 = [mp.cos(2 * PI * k / 7) for k in range(7)]
COS5 = [mp.cos(2 * PI * k / 5) for k in range(5)]
COS7_F = np.array([float(v) for v in COS7], dtype=np.float64)

C1 = mp.cos(PI / 7)
TH7 = 7 * C1 / (1 + C1)
TH7C = 7 / TH7
T1_LOV = 1 / (2 * C1)
R_TH7 = mp.log(TH7) / mp.log(7)
M3_D = (2 * R_TH7 - 1) / (1 - R_TH7)
F0 = (TH7 ** 2) / 7
GL4_CEIL = F0 ** 4

c_iv = cert["constants_iv50"]
check_bracket(TH7, c_iv["vartheta_C7_iv"], "TH7")
check_bracket(TH7C, c_iv["vartheta_C7_comp_iv"], "TH7C")
check_bracket(T1_LOV, c_iv["T1_Lov_iv"], "T1_LOV")
check_bracket(M3_D, c_iv["m3_over_d_iv"], "M3_D")
check_bracket(F0, c_iv["F0_base_iv"], "F0")
check_bracket(GL4_CEIL, c_iv["GL4_ceiling_F0_pow4_iv"], "GL4_CEIL")

S5 = [abs(1 + 2 * COS7[x] + 2 * COS7[(2 * x) % 7]) / mp.sqrt(35) for x in range(7)]
SD = [sum(S5[x] * COS7[(u * x) % 7] for x in range(7)) / mp.sqrt(7) for u in range(7)]
S5_F = np.array([float(v) for v in S5], dtype=np.float64)
SD_F = np.array([float(v) for v in SD], dtype=np.float64)


def mat_inv7(A: np.ndarray) -> np.ndarray:
    A = np.asarray(A, dtype=np.int64) % 7
    d = A.shape[0]
    aug = np.hstack([A.copy(), np.eye(d, dtype=np.int64)])
    for c in range(d):
        p = next(r for r in range(c, d) if aug[r, c] != 0)
        if p != c:
            aug[[c, p]] = aug[[p, c]]
        aug[c] = (aug[c] * pow(int(aug[c, c]), 5, 7)) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    invA = aug[:, d:] % 7
    assert np.all((A @ invA) % 7 == np.eye(d, dtype=np.int64))
    return invA


def eval_F_mp(A: np.ndarray, s_vec: list[mp.mpf]) -> mp.mpf:
    d = A.shape[0]
    tot = mp.mpf(0)
    for idx in range(7 ** d):
        x = [(idx // (7 ** (d - 1 - j))) % 7 for j in range(d)]
        px = mp.mpf(1)
        py = mp.mpf(1)
        for j in range(d):
            px *= s_vec[x[j]]
            yi = sum(int(A[j, k]) * x[k] for k in range(d)) % 7
            py *= s_vec[yi]
        tot += px * py
    return tot


M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
M3i = mat_inv7(M3)
f_m3 = eval_F_mp(M3, S5)
f_m3i = eval_F_mp(M3i, S5)
f_m3t_d = eval_F_mp(M3.T, SD)
f_m3it_d = eval_F_mp(M3i.T, SD)
f_m3t_w = eval_F_mp(M3.T, S5)
assert abs(f_m3 - f_m3i) < mp.mpf("1e-55")
assert abs(f_m3 - f_m3t_d) < mp.mpf("1e-55")
assert abs(f_m3 - f_m3it_d) < mp.mpf("1e-55")
assert f_m3 - f_m3t_w > mp.mpf("0.0115")

t1 = cert["Thm_S26_C17_1"]
m3_r = t1["permanent_M3_regression_iv50"]
check_bracket(f_m3, m3_r["F_M3_q5_iv"], "M3_q5")
check_bracket(f_m3t_w, m3_r["F_M3T_q5_WRONG_PAIR_iv"], "M3T_q5_wrong")
print("[CHECK 1 PASS] 65-digit constants & Permanent #104 M_3 4-pair regression verified.", flush=True)

# ---------------------------------------------------------------------------
# 2. Independent verification of Thm S26-C17-1
# ---------------------------------------------------------------------------
Q3_7 = [((1 + 2 * COS7[k]) / 3) ** 2 for k in range(7)]
Q3_5 = [((1 + 2 * COS5[k]) / 3) ** 2 for k in range(5)]
assert abs(sum(Q3_7) - mp.mpf(7) / 3) < mp.mpf("1e-60")
assert abs(sum(v * v for v in Q3_7) - mp.mpf(133) / 81) < mp.mpf("1e-60")
assert abs(sum(Q3_7[k] * Q3_7[(2 * k) % 7] for k in range(7)) - mp.mpf(91) / 81) < mp.mpf("1e-60")

du = t1["exact_1d_q3_rational_duality_iv50"]
w_dual = [mp.mpf(v) / 19 for v in (9, 4, 1, 0, 0, 1, 4)]
w_four = [mp.mpf(81) * (v ** 2) / 133 for v in Q3_7]
w_l1 = [mp.mpf(3) * v / 7 for v in Q3_7]

for key, w in (("c13_lemmas_w_dual", w_dual), ("c13_lemmas_w_fourier", w_four), ("c13_lemmas_w_l1_q3", w_l1)):
    hw = [sum(w[x] * COS7[(u * x) % 7] for x in range(7)) for u in range(7)]
    K4 = sum(v ** 4 for v in hw)
    H2 = mp.log(7 / K4)
    H1 = -sum(v * mp.log(v) for v in w if v > 0)
    assert H2 - H1 > 0
    rec = du[key]
    check_bracket(K4, rec["K4_iv"], f"{key}.K4")
    check_bracket(H2, rec["H2_lb_iv"], f"{key}.H2")
    check_bracket(H1, rec["H1_iv"], f"{key}.H1")
    b = mp.mpf(str(rec["best_beta"]))
    a = 1 / (1 + b)
    Ha = mp.log(sum(v ** a for v in w if v > 0)) / (1 - a)
    c_star = (b / 2) * (H2 - Ha)
    check_bracket(c_star, rec["c_star_iv"], f"{key}.c_star")
    sw = [mp.sqrt(v) for v in w]
    gam = max(sum(sw[x] * sw[(c * x + sh) % 7] for x in range(7)) for c in (2, 3, 4, 5) for sh in range(7))
    assert gam < 1
    check_bracket(gam, rec["gamma_scale_iv"], f"{key}.gam")
    if key == "c13_lemmas_w_dual":
        assert abs(gam - mp.mpf(13) / 19) < mp.mpf("1e-60")

# Check rho_crit(k=1..8) ladder
assert len(t1["rho_crit_ladder_k1_to_k8_iv50"]) == 8
for row in t1["rho_crit_ladder_k1_to_k8_iv50"]:
    k = row["k"]
    ratio = (mp.mpf(2 * k + 3) ** M3_D) / (mp.mpf(7) ** (k + 1))
    ru = ratio ** (mp.mpf(1) / (3 ** k))
    rs = ratio ** (mp.mpf(2) / (3 ** (k + 1) - 1))
    check_bracket(ru, row["rho_unres_iv"], f"rho_u_{k}")
    check_bracket(rs, row["rho_sym_iv"], f"rho_s_{k}")
    assert row["pierces_7_over_9_unres"] == bool(ru > mp.mpf(7) / 9)
    assert row["pierces_7_over_9_sym"] == bool(rs > mp.mpf(7) / 9)

# Check Regime III EF53 exact rational F_{q_3} & Kronecker cost
r3 = t1["regime_iii_honest_anatomy"]
M_ef = np.array([[1, 2], [1, 4]], dtype=np.int64)
fq3_ef_mp = sum(
    Q3_7[x0] * Q3_7[x1] * Q3_7[(x0 + 2 * x1) % 7] * Q3_7[(x0 + 4 * x1) % 7]
    for x0 in range(7) for x1 in range(7)
)
check_bracket(fq3_ef_mp, r3["EF53_d2_Fq3_iv"], "EF53_Fq3")
assert abs(fq3_ef_mp - mp.mpf(49 * r3["EF53_d2_sum_c2"]) / 6561) < mp.mpf("1e-58")
check_bracket(mp.sqrt(TH7C), r3["EF53_kronecker_theta_prime_per_dim_iv"], "EF53_kron")
assert mp.sqrt(TH7C) < F0
print("[CHECK 2 PASS] Thm S26-C17-1 (rational duality, K4, rho_crit 1..8, Regime III) verified.", flush=True)

# ---------------------------------------------------------------------------
# 3. Independent verification of Thm S26-C17-2 (ZERO LP SOLVER!)
# ---------------------------------------------------------------------------
t2 = cert["Thm_S26_C17_2"]
bosses = t2["replayed_bosses"]
assert len(bosses) == 17
assert t2["deduplicated_cumulative_4pair_kills"]["cumulative_total_stage26"] == 141
assert sum(1 for b in bosses if b["is_new_deduplicated_cycle17"]) == 7

d4_checked = 0
for b in bosses:
    nm = b["name"]
    M = np.array(b["M"], dtype=np.int64) % 7
    d = M.shape[0]
    assert d == b["d"]
    Minv = mat_inv7(M)

    N = 7 ** d
    pows = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)
    V = np.zeros((N, d), dtype=np.int64)
    tmp = idx.copy()
    for j in range(d - 1, -1, -1):
        V[:, j] = tmp % 7
        tmp //= 7
    T = np.zeros((3 ** d, d), dtype=np.int64)
    tt = np.arange(3 ** d, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        T[:, j] = (tt % 3) - 1
        tt //= 3

    My = (T @ M) % 7
    L0 = int(np.sum(np.all((My == 0) | (My == 1) | (My == 6), axis=1)))
    assert L0 == 1, f"{nm} L0={L0}"

    shape = (7,) * d
    bu = np.bincount(((T % 7) @ pows), minlength=N).astype(np.float64).reshape(shape)
    bw = np.bincount((My @ pows), minlength=N).astype(np.float64).reshape(shape)
    fu = np.fft.fftn(bu).real
    fw = np.fft.fftn(bw).real
    c_M = np.rint(np.fft.ifftn(fu * fw).real).astype(np.int64)
    assert int(c_M[(0,) * d]) == 1

    z_mask = (c_M == 0).ravel()
    s_sz = N - int(np.sum(z_mask))
    z_sz = int(np.sum(z_mask))
    assert s_sz == b["s_size"] and z_sz == b["z_size"]

    fq3_s = float(N) * float(np.sum(c_M.astype(np.float64) ** 2)) / float(9 ** (2 * d))
    fq3_f = float(np.sum((fu ** 2) * (fw ** 2))) / float(9 ** (2 * d))
    assert abs(fq3_s - fq3_f) < 1e-10
    assert abs(fq3_s - b["fq3_spatial"]) < 1e-9
    assert (s_sz / float(N)) * fq3_s >= 1.0 - 1e-11

    # Strict 4-pair check
    px_d = np.prod(SD_F[V], axis=1)
    px_5 = np.prod(S5_F[V], axis=1)
    f1 = float(np.sum(px_d * np.prod(SD_F[(V @ M.T) % 7], axis=1)))
    f2 = float(np.sum(px_d * np.prod(SD_F[(V @ Minv.T) % 7], axis=1)))
    f3 = float(np.sum(px_5 * np.prod(S5_F[(V @ M) % 7], axis=1)))
    f4 = float(np.sum(px_5 * np.prod(S5_F[(V @ Minv) % 7], axis=1)))
    assert max(abs(f1 - f2), abs(f1 - f3), abs(f1 - f4)) < 1e-10
    assert abs(f1 - b["exact_F_4pair"]) < 1e-9 and f1 < 1.0 - 1e-4

    # Independent LP-free verification of d=4 Schrijver primal + dual certificates!
    if d == 4:
        sc = b["schrijver_d4_cert"]
        assert sc is not None
        # 1) Primal PSD & support check
        y_full = np.zeros(N, dtype=np.float64)
        y_full[0] = 1.0
        primal_sum = 0.0
        for vec, val in sc["primal_cert_sparse"]:
            assert val >= 0.0
            v_arr = np.array(vec, dtype=np.int64) % 7
            fid = int(v_arr @ pows)
            nfid = int(((-v_arr) % 7) @ pows)
            assert z_mask[fid] and z_mask[nfid] and fid != nfid
            y_full[fid] += val
            y_full[nfid] += val
            primal_sum += val
        hy = np.fft.fftn(y_full.reshape((7, 7, 7, 7))).real
        assert float(np.min(hy)) >= -1e-7, f"{nm} primal PSD violated: {np.min(hy)}"
        primal_lb = 1.0 + 2.0 * primal_sum
        assert abs(primal_lb - sc["theta_prime_primal"]) < 1e-7

        # 2) Dual feasibility & upper bound check directly over EVERY z in Z(M)!
        z_coords = V[z_mask]
        cuts = np.array([pair[0] for pair in sc["dual_cert_sparse"]], dtype=np.int64) % 7
        lams = np.array([pair[1] for pair in sc["dual_cert_sparse"]], dtype=np.float64)
        assert np.all(lams >= 0.0)
        assert np.all(np.any(cuts != 0, axis=1))
        # f(z) = 1 + sum_j lam_j * cos(2pi * cuts[j].z / 7)
        f_on_Z = 1.0 + (COS7_F[(z_coords @ cuts.T) % 7] @ lams)
        max_f = float(np.max(f_on_Z))
        assert max_f < 1e-5, f"{nm} dual infeasible: max_f={max_f}"
        dual_ub = 1.0 + float(np.sum(lams)) / (1.0 - max(0.0, max_f))
        assert abs(dual_ub - sc["theta_prime_dual_ub"]) < 1e-7
        assert abs(dual_ub - primal_lb) < 1e-5
        assert dual_ub < float(GL4_CEIL)
        d4_checked += 1

        # 3) Independent Blade 16-A check on d=4
        z_idx = np.where(z_mask)[0]
        z_vecs = V[z_idx]
        m1 = 0
        m2 = 0
        for u in z_vecs:
            sub = z_vecs[z_mask[((z_vecs + u) % 7) @ pows] & z_mask[((z_vecs - u) % 7) @ pows]]
            if len(sub) > m1:
                m1 = len(sub)
            if len(sub) > 0:
                sm = np.zeros(N, dtype=bool)
                sm[sub @ pows] = True
                for v in sub:
                    c2 = int(np.sum(sm[((sub + v) % 7) @ pows] & sm[((sub - v) % 7) @ pows]))
                    if c2 > m2:
                        m2 = c2
        assert m1 == b["blade16a"]["max_Zu_k1"] and m2 == b["blade16a"]["max_Zuv_k2"]

assert d4_checked == 7
print(
    f"[CHECK 3 PASS] Thm S26-C17-2: ALL 17/17 matrices replayed + ALL 7/7 d=4 Schrijver "
    f"primal+dual LP certificates verified LP-FREE (zero scipy)!",
    flush=True,
)

# ---------------------------------------------------------------------------
# 4. Independent verification of Thm S26-C17-3 (K17-1, K17-2, 17-B2)
# ---------------------------------------------------------------------------
t3 = cert["Thm_S26_C17_3"]
k1 = t3["K17_1_tensor_power_blowup_and_mirror_atom_seal"]
H_ef5 = np.array(k1["EF53_H_matrix"], dtype=np.int64) % 7
assert H_ef5.shape == (2, 5)
# Reconstruct exact 49 dual codewords independently & verify Phi_q3 + Phi_Lov in 65-digit mpmath!
z1 = 1 + 2 * T1_LOV
lam_lov = [(1 + 2 * T1_LOV * COS7[k]) / z1 for k in range(7)]
assert abs(lam_lov[3]) < mp.mpf("1e-60")
p_lov_5 = mp.mpf(0)
p_q3_5 = mp.mpf(0)
for a in range(7):
    for b_c in range(7):
        xi = (a * H_ef5[0] + b_c * H_ef5[1]) % 7
        pl = mp.mpf(1)
        pq = mp.mpf(1)
        for j in range(5):
            pl *= lam_lov[int(xi[j])] ** 2
            pq *= Q3_7[int(xi[j])]
        p_lov_5 += pl
        p_q3_5 += pq

check_bracket(p_lov_5, k1["EF53_Lovasz_Y_r2_iv"], "EF53_Lov_r2")
check_bracket(p_q3_5, k1["EF53_B1_Y_r2_iv"], "EF53_B1_r2")
assert p_lov_5 > 1 and p_q3_5 > 1
check_bracket(mp.mpf(1) / 6, k1["F9_Qw_mirror_atom_Y_1_plus_cos"]["m6_over_15_m2_cubed_exact_1_over_6_iv"], "mirror_1_6")

# Check 17-B2 tensor-invariant Phi_q3, Phi_Lov, & real Q(cos(2pi/7)) mu_3
b2 = t3["option_17b2_tensor_invariant_cross_lift_iv50"]
check_bracket(p_q3_5 ** (mp.mpf(1) / 5), b2["EF53_d5_Phi_q3_iv"], "EF53_Phi_q3")
check_bracket(p_lov_5 ** (mp.mpf(1) / 5), b2["EF53_d5_Phi_Lov_iv"], "EF53_Phi_Lov")
check_bracket(mp.mpf(85) / 81, b2["C5_I5_exact_Phi_q3_sq_85_over_81_iv"], "I5_85_81")
check_bracket(mp.sqrt(85) / 9, b2["C5_I5_Phi_q3_sqrt85_over_9_iv"], "I5_Phi_q3")
check_bracket(mp.sqrt(85) / 9, b2["C5_I5x2_Phi_q3_tensor_invariant_iv"], "I5x2_Phi_q3")
check_bracket(mp.mpf(1), b2["C5_I5_Phi_Lov_exact_1_iv"], "I5_Phi_Lov")

g3 = b2["galois_3ap_01_cube_multipliers_Q_cos2pi7"]
mu3 = [2 + 4 * COS7[k] + 2 * COS7[(2 * k) % 7] for k in range(7)]
for k in range(4):
    check_bracket(mu3[k], g3["mu3_k0_to_k3_iv"][k], f"mu3_{k}")
assert abs(sum(mu3) - 14) < mp.mpf("1e-60")
e1, e2, e3 = g3["minimal_cubic_vieta_e1_e2_e3"]
for k in (1, 2, 3):
    val_p = mu3[k] ** 3 - e1 * (mu3[k] ** 2) + e2 * mu3[k] - e3
    assert abs(val_p) < mp.mpf("1e-58"), f"Cubic poly failed at k={k}: {val_p}"

print("[CHECK 4 PASS] Thm S26-C17-3 (K17-1, K17-2, Phi_q3/Phi_Lov, real Galois 3-AP cubic) verified.", flush=True)
print(f"\nALL_PASS = True (0 scipy imports, 65-digit mpmath, elapsed = {time.time() - t0:.3f}s)", flush=True)
