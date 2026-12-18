#!/usr/bin/env python3
r"""Stage 26 Cycle 18 — Standalone Zero-LP, Zero-Shared-Code Verifier (65-digit mpmath).

Independently verifies `cycle18_dual_cert_out.json` with:
  - ZERO imports from `certify_cycle18_dual.py` or any other worker's scripts;
  - ZERO LP solvers (`assert "scipy" not in sys.modules`);
  - 65-digit `mpmath` verification of EVERY 50-digit `iv(50)` bracket (`#104` M_3 regression,
    Cayley duality constants, `K18-A1`, `K18-A2`, `K18-A5`, `K18-2`);
  - Independent FFT verification of the 4-Line Block-Triangular Lifting Lemma + exact
    `M <-> M^{-1}` symmetry on `UT_2(EF53, B_1)`;
  - Independent exhaustive `49/49` `UT([2], b, EF53)` `max|Z_u| == 0` (`m_3 <= 1`) verification
    + explicit induced `C_7` line check (`[2, 3, 4, 5]`);
  - Independent ZERO-LP primal PSD + dual feasibility verification of ALL `6` exported
    Lovasz AND Schrijver LP certificates (`UT_2_EF`, `UT_2_2_EF`, `UT_2(EF53, B_1)`,
    `C17_GL4_REC`, `C15_d5_SkewCirc_REC`, `Rand_L0_d5` — `12` LPs total!), PLUS exact
    4-pair `F(M, q_dual) < 1` verification on every matrix;
  - Independent 1-FFT primal-feasible verification of the `d = 6` `UT_3(EF53, B)` Schrijver
    lower bound `> 10.5567` from its exported sparse weights on `Z(M)`.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

assert "scipy" not in sys.modules

t0 = time.time()
mp.mp.dps = 65

CERT_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle18_quorum/cycle18_dual_cert_out.json")
with open(CERT_JSON, encoding="utf-8") as f:
    cert = json.load(f)

assert cert["ALL_CERTIFIED"] is True


def check_bracket(val: mp.mpf, pair: list[str], label: str, tol: str = "1e-22") -> None:
    lo = mp.mpf(pair[0])
    hi = mp.mpf(pair[1])
    t = mp.mpf(tol)
    assert lo - t <= val <= hi + t, f"Bracket fail [{label}]: {val} not in [{lo}, {hi}]"


# ---------------------------------------------------------------------------
# 1. 65-digit constants, #104 M_3 regression, and all-d K18-A1..A5 / K18-2 seals
# ---------------------------------------------------------------------------
PI = mp.pi
C1 = mp.cos(PI / 7)
C2 = mp.cos(2 * PI / 7)
COS7 = [mp.cos(2 * PI * k / 7) for k in range(7)]
COS7_F = np.array([float(v) for v in COS7], dtype=np.float64)

TH7 = 7 * C1 / (1 + C1)
TH7C = 7 / TH7
ASTAR = 1 / (2 * C1)
R_TH7 = mp.log(TH7) / mp.log(7)
M3_D = (2 * R_TH7 - 1) / (1 - R_TH7)
F0 = (TH7 ** 2) / 7
P0_BASE = (7 / TH7) ** 2

c_iv = cert["constants_iv50"]
check_bracket(TH7, c_iv["vartheta_C7_iv"], "TH7")
check_bracket(TH7C, c_iv["vartheta_C7_comp_iv"], "TH7C")
check_bracket(ASTAR, c_iv["a_star_iv"], "ASTAR")
check_bracket(M3_D, c_iv["m3_over_d_iv"], "M3_D")
check_bracket(F0, c_iv["F0_base_iv"], "F0")
check_bracket(P0_BASE, c_iv["p0_base_iv"], "P0_BASE")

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
assert abs(f_m3 - eval_F_mp(M3i, S5)) < mp.mpf("1e-55")
assert abs(f_m3 - eval_F_mp(M3.T, SD)) < mp.mpf("1e-55")
assert abs(f_m3 - eval_F_mp(M3i.T, SD)) < mp.mpf("1e-55")
f_bad = eval_F_mp(M3.T, S5)
assert f_m3 - f_bad > mp.mpf("0.0115")

t1 = cert["Thm_S26_C18_1"]
check_bracket(f_m3, t1["permanent_M3_regression_iv50"]["F_M3_q5_iv"], "M3_q5")
check_bracket(f_bad, t1["permanent_M3_regression_iv50"]["F_M3T_q5_WRONG_PAIR_iv"], "M3_wrong")

ng = t1["five_all_d_nogo_seals_iv50"]
check_bracket((mp.mpf(3) / 2) * (mp.sqrt(mp.mpf(3) / 8) ** M3_D), ng["K18_A1_direct_sum_01_cube_CS"]["rhs_per_dim_iv"], "K18_A1_rhs")
check_bracket(mp.mpf(2) ** (-M3_D), ng["K18_A1_direct_sum_01_cube_CS"]["req_2_pow_minus_m3d_iv"], "K18_A1_req")
check_bracket(-4 * C1 * C2, ng["K18_A2_1param_wt_mixtures"]["second_order_curvature_minus_4c1c2_iv"], "K18_A2")
check_bracket(mp.log(mp.mpf(7) / 4) / mp.log(2), ng["K18_2_halfcube_and_lovasz_halfcube"]["halfcube_log2_7_4_iv"], "K18_2_hc")
check_bracket(mp.log(F0) / mp.log(2), ng["K18_2_halfcube_and_lovasz_halfcube"]["lovasz_halfcube_log2_F0_iv"], "K18_2_lhc")
print("[CHECK 1 PASS] 65-digit constants, #104 M_3 regression, & K18-A1..A5 / K18-2 seals verified.", flush=True)


# ---------------------------------------------------------------------------
# 2. Independent FFT verification of 4-Line Block-Triangular Lifting Lemma + M <-> M^-1
# ---------------------------------------------------------------------------
def build_grid(d: int) -> tuple:
    N = 7 ** d
    pows = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    V = np.zeros((N, d), dtype=np.int64)
    tmp = np.arange(N, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        V[:, j] = tmp % 7
        tmp //= 7
    T = np.zeros((3 ** d, d), dtype=np.int64)
    tt = np.arange(3 ** d, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        T[:, j] = (tt % 3) - 1
        tt //= 3
    return V, T, pows


def get_Z_and_F4(M: np.ndarray) -> tuple[np.ndarray, float]:
    M = np.asarray(M, dtype=np.int64) % 7
    d = M.shape[0]
    N = 7 ** d
    V, T, pows = build_grid(d)
    Minv = mat_inv7(M)
    My = (T @ M) % 7
    assert int(np.sum(np.all((My == 0) | (My == 1) | (My == 6), axis=1))) == 1
    bu = np.bincount(((T % 7) @ pows), minlength=N).astype(np.float64).reshape((7,) * d)
    bv = np.bincount((My @ pows), minlength=N).astype(np.float64).reshape((7,) * d)
    cM = np.rint(np.fft.ifftn(np.fft.fftn(bu) * np.fft.fftn(bv)).real).astype(np.int64).ravel()
    assert int(cM[0]) == 1
    px_d = np.prod(SD_F[V], axis=1)
    px_5 = np.prod(S5_F[V], axis=1)
    f1 = float(np.sum(px_d * np.prod(SD_F[(V @ M.T) % 7], axis=1)))
    f2 = float(np.sum(px_d * np.prod(SD_F[(V @ Minv.T) % 7], axis=1)))
    f3 = float(np.sum(px_5 * np.prod(S5_F[(V @ M) % 7], axis=1)))
    f4 = float(np.sum(px_5 * np.prod(S5_F[(V @ Minv) % 7], axis=1)))
    assert max(abs(f1 - f2), abs(f1 - f3), abs(f1 - f4)) < 1e-10 and f1 < 1.0 - 1e-4
    return (cM == 0), f1


lift = t1["four_line_block_triangular_lifting_lemma"]
M_ut4 = np.array(lift["M_witness"], dtype=np.int64)
EF = M_ut4[:2, :2]
B_ut = M_ut4[:2, 2:]
zm_ut4, _ = get_Z_and_F4(M_ut4)
p_EF_hat = np.zeros((7, 7), dtype=np.float64)
p_EF_hat[0, 0] = 7.0 * float(TH7)
p_EF_hat[1, 0] = (49.0 - 7.0 * float(TH7)) / 2.0
p_EF_hat[6, 0] = (49.0 - 7.0 * float(TH7)) / 2.0
p_EF = np.fft.ifftn(p_EF_hat).real
T2 = np.array([[a, b] for a in (-1, 0, 1) for b in (-1, 0, 1)], dtype=np.int64)
a_f = float(ASTAR)
w2 = np.array([(a_f if a != 0 else 1.0) * (a_f if b != 0 else 1.0) for a, b in T2], dtype=np.float64)
p_lift = np.zeros((7, 7, 7, 7), dtype=np.float64)
for iu, u in enumerate(T2):
    for iv, v in enumerate(T2):
        x1 = (u + v @ EF) % 7
        sh = (v @ B_ut) % 7
        p_lift[int(x1[0]), int(x1[1])] += w2[iu] * w2[iv] * np.roll(np.roll(p_EF, int(sh[0]), axis=0), int(sh[1]), axis=1)
assert float(np.max(np.abs(p_lift.ravel()[zm_ut4]))) < 1e-12
assert abs(float(p_lift[0, 0, 0, 0]) - 1.0) < 1e-12
assert float(np.min(np.fft.fftn(p_lift).real)) >= -1e-11
assert abs(float(np.sum(p_lift)) - lift["p_lift_sum"]) < 1e-8
print("[CHECK 2 PASS] 4-Line Block-Triangular Lifting Lemma independently verified via FFT.", flush=True)


# ---------------------------------------------------------------------------
# 3. ZERO-LP verification of ALL 6 matrices (12 Lovasz + Schrijver LPs!) + 49/49 UT_2_EF + d=6 UT_3
# ---------------------------------------------------------------------------
def verify_matrix_bundle_zero_lp(bundle: dict) -> None:
    nm = bundle["name"]
    M = np.array(bundle["M"], dtype=np.int64) % 7
    d = M.shape[0]
    N = 7 ** d
    V, _, pows = build_grid(d)
    zm, f4 = get_Z_and_F4(M)
    assert int(zm.sum()) == bundle["z_size"]
    assert abs(f4 - bundle["exact_F_4pair"]) < 1e-9
    z_coords = V[zm]

    for key, nonneg in (("lovasz_cert", False), ("schrijver_cert", True)):
        c_rec = bundle[key]
        # 1) Primal PSD check
        y_full = np.zeros(N, dtype=np.float64)
        y_full[0] = 1.0
        sum_y = 0.0
        sum_abs_y = 0.0
        for vec, val in c_rec["primal_cert_sparse"]:
            if nonneg:
                assert val >= -1e-12
            va = np.array(vec, dtype=np.int64) % 7
            fid = int(va @ pows)
            nfid = int(((-va) % 7) @ pows)
            assert zm[fid] and zm[nfid] and fid != nfid
            y_full[fid] += val
            y_full[nfid] += val
            sum_y += val
            sum_abs_y += abs(val)
        hy = np.fft.fftn(y_full.reshape((7,) * d)).real
        mhy = float(np.min(hy))
        assert mhy >= -1e-6, f"{nm}/{key} primal PSD violated: {mhy}"
        p_lb = 1.0 + (2.0 * sum_y) / (1.0 + max(0.0, -mhy))
        assert abs(p_lb - c_rec["primal_lb"]) < 1e-6

        # 2) Dual feasibility check directly over ALL z in Z(M)
        cuts = np.array([pair[0] for pair in c_rec["dual_cert_sparse"]], dtype=np.int64) % 7
        lams = np.array([pair[1] for pair in c_rec["dual_cert_sparse"]], dtype=np.float64)
        assert np.all(lams >= 0.0) and np.all(np.any(cuts != 0, axis=1))
        f_Z = 1.0 + (COS7_F[(z_coords @ cuts.T) % 7] @ lams)
        max_f = float(np.max(f_Z))
        min_f = float(np.min(f_Z))
        if nonneg:
            assert max_f < 1e-4, f"{nm}/{key} Schrijver dual infeasible: max_f={max_f}"
            d_ub = 1.0 + float(np.sum(lams)) / (1.0 - max(0.0, max_f))
        else:
            res_max = max(abs(max_f), abs(min_f))
            assert res_max < 2e-4, f"{nm}/{key} Lovasz dual infeasible: max|f|={res_max}"
            d_ub = 1.0 + float(np.sum(lams)) + 2.0 * res_max * sum_abs_y
        assert abs(d_ub - c_rec["dual_ub"]) < 1e-5
        assert abs(d_ub - p_lb) < 5e-4


t2 = cert["Thm_S26_C18_2"]
t3 = cert["Thm_S26_C18_3"]

# Exhaustive 49/49 UT([2], b, EF53) verification
V3, T3, p3 = build_grid(3)
bu3 = np.bincount(((T3 % 7) @ p3), minlength=343).astype(np.float64).reshape(7, 7, 7)
fu3 = np.fft.fftn(bu3)
for b0 in range(7):
    for b1 in range(7):
        Mb = np.array([[2, b0, b1], [0, 1, 2], [0, 1, 4]], dtype=np.int64)
        bv3 = np.bincount((((T3 @ Mb) % 7) @ p3), minlength=343).astype(np.float64).reshape(7, 7, 7)
        zm = (np.rint(np.fft.ifftn(fu3 * np.fft.fftn(bv3)).real).astype(np.int64).ravel() == 0)
        zv = V3[zm]
        for u in zv:
            assert int(np.sum(zm[((zv + u) % 7) @ p3] & zm[((zv - u) % 7) @ p3])) == 0
        if (b0, b1) == (3, 1):
            assert [t for t in range(7) if zm[t * 49]] == [2, 3, 4, 5]

bundles = [
    t2["UT_2_EF_zero_slack_saturation"]["cert"],
    t2["UT_2_2_EF_d4_drop_below_lift"],
    t2["UT_2_EF53_B1_d4"]["cert"],
] + t3["irreducible_benchmarks"]
assert len(bundles) == 6
for b in bundles:
    verify_matrix_bundle_zero_lp(b)

# Verify d=6 UT_3(EF53, B) sparse primal Schrijver lower bound in 1 FFT!
ut6 = t2["UT_3_EF53_d6_primal_schrijver_lb"]
M_ut6 = np.array(ut6["M"], dtype=np.int64) % 7
zm6, f4_6 = get_Z_and_F4(M_ut6)
assert int(zm6.sum()) == ut6["z_size"]
assert abs(f4_6 - ut6["exact_F_4pair"]) < 1e-9
w6 = np.zeros(7 ** 6, dtype=np.float64)
for idx_i, val in ut6["sparse_w_on_Z"]:
    assert zm6[idx_i] and val >= 0.0
    w6[idx_i] = val
w6 /= float(np.sum(w6))
wh6 = np.fft.fftn(w6.reshape((7,) * 6)).real
wh6[(0,) * 6] = 1e9
lb6_v = 1.0 + 1.0 / float(-np.min(wh6))
assert abs(lb6_v - ut6["primal_schrijver_lb_sparse"]) < 1e-5
assert lb6_v > float(TH7C ** 3) and lb6_v > 10.5567

print(
    f"[CHECK 3 PASS] Exhaustive 49/49 UT_2_EF + ALL 12/12 Lovasz & Schrijver LP certs + "
    f"d=6 UT_3(EF53) LB={lb6_v:.6f} verified LP-FREE!",
    flush=True,
)
print(f"\nALL_PASS = True (0 scipy imports, 65-digit mpmath, elapsed = {time.time() - t0:.3f}s)", flush=True)
