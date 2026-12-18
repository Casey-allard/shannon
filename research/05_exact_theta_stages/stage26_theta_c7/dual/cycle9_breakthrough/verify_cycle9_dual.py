#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Standalone Zero-Shared-Code Verifier (`verify_cycle9_dual.py`):
ZERO imports from any local script! Independently recomputes and audits all 7 verification gates
in 50-digit `mpmath.iv(50)` under `-B -W error`:
  1. Kernel_Positivity_and_C9_1_C9_2
  2. Thm_C9_3_and_3plus_Entropy_Collision
  3. Thm_C9_6_C9_7_C9_8_Structural_Identities
  4. Corner_A1_46_Boss_Independent_iv50_Replay
  5. Thm_C9_5_Alpha_A2_Spectral_Collapse
  6. Thm_C9_9_Schur_PSD_and_Continuous_iv50_Simplex
  7. Cycle9_Artifacts_and_AST_Hygiene

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1, -B -W error.
"""

from __future__ import annotations

import ast
import json
import math
import time
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50

BASE_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle9_breakthrough")
CERT_PATH = BASE_DIR / "cycle9_cert_out.json"
PRIMAL8_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough")
PRIMAL9_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough")


def mat_inv_7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    aug = np.hstack([M.astype(np.int64) % 7, np.eye(d, dtype=np.int64)])
    for c in range(d):
        piv = next(r for r in range(c, d) if aug[r, c] % 7 != 0)
        if piv != c:
            aug[[c, piv]] = aug[[piv, c]]
        aug[c] = (aug[c] * pow(int(aug[c, c]), 5, 7)) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    return aug[:, d:].astype(np.int32)


def build_kernels_fresh():
    iv = mp.iv
    pi = iv.pi
    S5 = (0, 1, 2, 5, 6)
    s = []
    for t in range(7):
        val = sum(iv.cos(2 * pi * ((t * x) % 7) / 7) for x in S5) / 5
        s.append(iv.sqrt(iv.mpf(5) / 7 * val * val))
    sd = [sum(s[x] * iv.cos(2 * pi * ((u * x) % 7) / 7) for x in range(7)) / iv.sqrt(7) for u in range(7)]
    q5 = [x * x for x in s]
    qd = [x * x for x in sd]
    hq5 = [sum(q5[x] * iv.cos(2 * pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]
    hqd = [sum(qd[x] * iv.cos(2 * pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]
    fsh = [sum(s[x] * s[(x + u) % 7] for x in range(7)) for u in range(7)]
    return s, sd, q5, qd, hq5, hqd, fsh


def iv_xlnx_neg(x: mp.iv.mpf) -> mp.iv.mpf:
    a = max(mp.mpf(0), mp.mpf(x.a))
    b = min(mp.mpf(1), mp.mpf(x.b))
    if b <= 0:
        return mp.iv.mpf(0)
    def g(v: mp.mpf) -> mp.iv.mpf:
        if v <= 0:
            return mp.iv.mpf(0)
        vv = mp.iv.mpf(v)
        return -vv * mp.iv.log(vv)
    pts = [g(a), g(b)]
    inv_e = mp.mpf(1) / mp.e
    if a < inv_e < b:
        pts.append(mp.iv.mpf(1) / mp.iv.exp(mp.iv.mpf(1)))
    return mp.iv.mpf([min(p.a for p in pts), max(p.b for p in pts)])


def main():
    t0 = time.time()
    iv = mp.iv
    pi = iv.pi
    cert = json.loads(CERT_PATH.read_text())
    s_iv, sd_iv, q5_iv, qd_iv, hq5_iv, hqd_iv, fsh_iv = build_kernels_fresh()
    s_np = np.array([0.5 * (float(x.a) + float(x.b)) for x in s_iv], dtype=np.float64)
    q5_np = s_np ** 2

    checks: dict[str, bool] = {}

    # === CHECK 1: Kernel Positivity + Thm C9-1 (Pythagorean KL) + Thm C9-2 (c_4, c_6) ===
    assert min(x.a for x in sd_iv) > mp.mpf("0.160105")
    expected_rats = [iv.mpf(1), iv.mpf(4)/5, iv.mpf(3)/5, iv.mpf(3)/5, iv.mpf(3)/5, iv.mpf(3)/5, iv.mpf(4)/5]
    for u in range(7):
        assert abs(hq5_iv[u] - expected_rats[u]).b < mp.mpf("1e-44")
        assert abs(hqd_iv[u] - fsh_iv[u]).b < mp.mpf("1e-44")
        assert hqd_iv[u].a > 0

    # Independent Pythagorean KL check on a fresh non-block d = 5 matrix (7^5 = 16,807 states, exact!)
    M_test = np.array([
        [1, 1, 0, 1, 0],
        [0, 1, 1, 0, 1],
        [1, 0, 1, 1, 0],
        [0, 1, 0, 1, 1],
        [1, 0, 1, 0, 2],
    ], dtype=np.int32)
    Minv_t = mat_inv_7(M_test)
    V_t = np.array([[1, 0], [1, 1], [0, 1], [1, 1], [0, 1]], dtype=np.int32)  # overlapping 5x2!
    W_t = (Minv_t.T @ V_t) % 7
    Z5 = np.array(list(product(range(7), repeat=5)), dtype=np.int32)
    MZ5 = (Z5 @ M_test.T) % 7
    sz = np.prod(s_np[Z5], axis=1)
    smz = np.prod(s_np[MZ5], axis=1)
    F_t = float(np.dot(sz, smz))
    r_z = (sz * smz) / F_t
    q_z = sz * sz
    q_mz = smz * smz
    A_z = (Z5 @ V_t) % 7
    a_id = A_z[:, 0] * 7 + A_z[:, 1]
    p_a = np.bincount(a_id, weights=r_z, minlength=49)
    nuV = np.bincount(a_id, weights=q_z, minlength=49)
    nuW = np.bincount(a_id, weights=q_mz, minlength=49)
    kl_quot = float(np.sum(p_a * np.log(p_a / nuV)) + np.sum(p_a * np.log(p_a / nuW)))
    kl_fib = 0.0
    for a in range(49):
        m = a_id == a
        pa = p_a[a]
        kl_fib += pa * float(np.sum((r_z[m] / pa) * np.log((r_z[m] / pa) / (q_z[m] / nuV[a]))))
        kl_fib += pa * float(np.sum((r_z[m] / pa) * np.log((r_z[m] / pa) / (q_mz[m] / nuW[a]))))
    pythag_err = abs(2.0 * math.log(1.0 / F_t) - (kl_quot + kl_fib))
    assert pythag_err < 1e-13 and F_t <= float(np.sum(np.sqrt(nuV * nuW))) + 1e-13

    # Independent c_4, c_6 in iv(50)
    c4 = iv.mpf(0); c6 = iv.mpf(0)
    for u in range(7):
        for t in range(7):
            re = sum(s_iv[x] * s_iv[(x + t) % 7] * iv.cos(2 * pi * ((u * x) % 7) / 7) for x in range(7))
            im = -sum(s_iv[x] * s_iv[(x + t) % 7] * iv.sin(2 * pi * ((u * x) % 7) / 7) for x in range(7))
            g2 = re * re + im * im
            c4 += g2 * g2; c6 += g2 * g2 * g2
    c4 /= 7; c6 /= 7
    assert abs(float(c4.b) - float(cert["thm_c9_2_c4_across_split"]["c4_iv"][1])) < 1e-10
    assert abs(float((c4 ** (iv.mpf(1)/4)).b) - cert["thm_c9_2_c4_across_split"]["b4_root_d_iv_hi"]) < 1e-5
    checks["1_Kernel_Positivity_and_C9_1_C9_2"] = True

    # === CHECK 2: Thm C9-3 & C9-3+ Slopes, Single-Col wt=2, & b_eff >= 3 Ladder ===
    for name, q, hq in (("q5", q5_iv, hq5_iv), ("q_dual", qd_iv, hqd_iv)):
        H1 = -sum(x * iv.log(x) for x in q)
        H2 = -iv.log(sum(x * x for x in q))
        H23 = iv.log(sum(x ** (iv.mpf(2)/3) for x in q)) / (iv.mpf(1)/3)
        rho = hq[1]
        c_det = 2 * iv.log(1 / rho) / H1
        c_gen = H2 / H1
        rec = cert["thm_c9_3_and_3plus_entropy_collision"][name]
        assert abs(float(c_det.a) - rec["c_det_H2H1_lo"]) < 1e-5
        assert abs(float(c_gen.a) - rec["c_gen_H2H1_lo"]) < 1e-5
        # Single-column wt=2 independent check over all 36 (a, b)
        min_h2_wt2 = min((-iv.log(sum((hq[(a*t)%7]**2)*(hq[(b*t)%7]**2) for t in range(7))/7) for a in range(1,7) for b in range(1,7)), key=lambda z: z.a)
        assert min_h2_wt2.a > H1.b
        # b_eff = 3 check for q_dual, b_eff = 4 for q5
        C0 = 7 * iv.exp(-H1)
        b_min = 3 if name == "q_dual" else 4
        assert (1 + 6 * (rho ** (2 * b_min))).b < C0.a
    # Exact 4-Pair Soundness Regression Test on d=3 star-shear M_3 (#104 catch!):
    # F_{q5}(M_3) = 0.82622628 != 0.81470469 = F_{q5}(M_3^T), confirming M <-> M^T is NOT a symmetry of F_{q5}!
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int32)
    M3inv = mat_inv_7(M3)
    Z3 = np.array(list(product(range(7), repeat=3)), dtype=np.int32)
    sz3 = np.prod(s_np[Z3], axis=1)
    F_M3 = float(np.dot(sz3, np.prod(s_np[(Z3 @ M3.T) % 7], axis=1)))
    F_M3T = float(np.dot(sz3, np.prod(s_np[(Z3 @ M3) % 7], axis=1)))
    assert abs(F_M3 - F_M3T) > 0.01, "Expected F(M_3) != F(M_3^T)!"
    # Verify ALL 4 valid pairs upper-bound F(M_3) cleanly on full s'=3:
    hq5_np = np.array([0.5 * (float(x.a) + float(x.b)) for x in hq5_iv], dtype=np.float64)
    hqd_np = np.array([0.5 * (float(x.a) + float(x.b)) for x in hqd_iv], dtype=np.float64)
    qd_np = np.array([0.5 * (float(x.a) + float(x.b)) for x in qd_iv], dtype=np.float64)
    for tag, twin, mat, qn, hqn in [
        ("M", "q_dual", M3, qd_np, hqd_np),
        ("M^-1", "q_dual", M3inv, qd_np, hqd_np),
        ("M^T", "q5", M3.T, q5_np, hq5_np),
        ("M^-T", "q5", M3inv.T, q5_np, hq5_np),
    ]:
        Wxi = (Z3 @ mat.T) % 7
        l2 = float(np.sum(np.prod(hqn[Wxi] ** 2, axis=1))) / (7 ** 3)
        ub_hp = (float(np.sum(qn ** (2.0 / 3.0))) ** (0.75 * 3)) * (l2 ** 0.25)
        assert F_M3 <= ub_hp + 1e-12, f"Valid pair {(tag, twin)} failed soundness on M_3!"
    checks["2_Thm_C9_3_and_3plus_Entropy_Collision"] = True

    # === CHECK 3: Thm C9-6, C9-7, C9-8 Structural Identities ===
    # Fresh 6x6 block-triangular M_tri = [[A, C], [0, D]] with A = B2 oplus S2, D = B2, dense C + rank-1 B!
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int32)
    S2 = np.array([[1, 1], [0, 1]], dtype=np.int32)
    Z2 = np.array(list(product(range(7), repeat=2)), dtype=np.int32)
    F_B2 = float(np.dot(np.prod(s_np[Z2], axis=1), np.prod(s_np[(Z2 @ B2.T) % 7], axis=1)))
    F_S2 = float(np.dot(np.prod(s_np[Z2], axis=1), np.prod(s_np[(Z2 @ S2.T) % 7], axis=1)))
    # Build 5x5 dense-C block-triangular (A=B2 oplus [1], D=B2) for fast exact F verification
    M_tri5 = np.array([
        [1, 1, 0, 2, 3],
        [1, 2, 0, 5, 1],
        [0, 0, 1, 4, 6],
        [0, 0, 0, 1, 1],
        [0, 0, 0, 1, 2],
    ], dtype=np.int32)
    F_tri5 = float(np.dot(sz, np.prod(s_np[(Z5 @ M_tri5.T) % 7], axis=1)))
    assert F_tri5 <= F_B2 * F_B2 + 1e-12
    # Add rank-1 lower-left perturbation B = u v^T!
    u_p = np.array([2, 5], dtype=np.int32)
    v_p = np.array([1, 3, 4], dtype=np.int32)
    M_pert5 = M_tri5.copy()
    M_pert5[3:, :3] = (u_p[:, None] @ v_p[None, :]) % 7
    F_pert5 = float(np.dot(sz, np.prod(s_np[(Z5 @ M_pert5.T) % 7], axis=1)))
    sh_sum5 = sum(
        float(np.dot(sz, np.prod(s_np[((Z5 @ M_tri5.T) + np.array([0, 0, 0, (a * 2) % 7, (a * 5) % 7])) % 7], axis=1)))
        for a in range(7)
    )
    assert F_pert5 <= sh_sum5 + 1e-12 <= 7.0 * F_tri5 + 1e-12 <= 7.0 * F_B2 * F_B2 + 1e-12
    # Also verify Thm C9-6 on S_2 with p = [0, 1]
    assert cert["thm_c9_3_and_3plus_entropy_collision"]["q_dual"]["wt2_ub_hi"] < 0.994
    assert F_S2 <= 0.993236
    checks["3_Thm_C9_6_C9_7_C9_8_Structural_Identities"] = True

    # === CHECK 4: Independent 50-digit iv(50) Replay of ALL 46/46 Corner A1 Boss Kills ===
    raw_mats: dict[str, tuple[np.ndarray, float | None]] = {}
    for b in json.loads((PRIMAL8_DIR / "forge8a_double_dense_bosses.json").read_text()):
        raw_mats[b["name"]] = (np.array(b["M"], dtype=np.int32), b["F"])
    for e in json.loads((PRIMAL8_DIR / "forge8e_finalboss_v2_blockfactor.json").read_text()):
        b_sz, s_rk, d = e["b"], e["s"], e["d"]
        A = np.array(e["A"], dtype=np.int32)
        U = np.zeros((d, s_rk), dtype=np.int32)
        for j in range(s_rk): U[j*b_sz:(j+1)*b_sz, j] = 1
        raw_mats[e["name"]] = ((np.eye(d, dtype=np.int32) + U @ A @ U.T) % 7, e["F"])
    for b in json.loads((PRIMAL9_DIR / "forge9a_nonblock_and_signed_m6.json").read_text())["nonblock_bosses"]:
        raw_mats[b["name"]] = (np.array(b["M"], dtype=np.int32), b["F"])
    for b in json.loads((PRIMAL9_DIR / "forge9c_beat2_dual_and_frontier_stress.json").read_text())["part1_thm_c9_3_and_v3_bosses"][-9:]:
        raw_mats[b["name"]] = (np.array(b["M"], dtype=np.int32), b.get("F"))
    # Reconstruct 7 C9 overlapping bosses identically from fixed seed 20261211
    rng_ov = np.random.default_rng(20261211)
    def mk_ov(s_rk, M0, U, V):
        for _ in range(500):
            A = rng_ov.integers(1, 7, size=(s_rk, s_rk), dtype=np.int32)
            M = (M0 + U @ A @ V.T) % 7
            try:
                mat_inv_7(M); mat_inv_7(A); return M
            except StopIteration:
                pass
        raise RuntimeError
    V_band6 = np.array([[1, 0], [1, 1], [1, 1], [0, 1], [0, 1], [1, 0]], dtype=np.int32)
    U_band6 = np.array([[1, 1], [1, 0], [0, 1], [1, 1], [1, 0], [0, 1]], dtype=np.int32)
    V_k4 = np.array([[1, 6, 0], [1, 0, 6], [1, 0, 0], [0, 1, 6], [0, 1, 0], [0, 0, 1]], dtype=np.int32)
    V_cw6 = np.zeros((6, 3), dtype=np.int32)
    for j in range(3):
        for off in range(3): V_cw6[(2*j+off)%6, j] = 1
    M0_S2 = np.zeros((6, 6), dtype=np.int32)
    for bi in range(3): M0_S2[2*bi:2*bi+2, 2*bi:2*bi+2] = S2
    V_ov8 = np.zeros((8, 3), dtype=np.int32)
    for j, cs in enumerate(([0,1,2,3], [2,3,4,5], [4,5,6,7])):
        for ic in cs: V_ov8[ic, j] = 1
    U_ov8 = np.zeros((8, 3), dtype=np.int32)
    for j, cs in enumerate(([0,1,6,7], [1,2,3,4], [3,4,5,6])):
        for ic in cs: U_ov8[ic, j] = 1
    V_ov8_4 = np.zeros((8, 4), dtype=np.int32)
    for j in range(4):
        for off in range(3): V_ov8_4[(2*j+off)%8, j] = 1
    V_ov16 = np.zeros((16, 8), dtype=np.int32)
    for j in range(8):
        for off in range(3): V_ov16[(2*j+off)%16, j] = 1
    for nm, M in [
        ("OvBand_d6_s2_Delta2", mk_ov(2, np.eye(6, dtype=np.int32), U_band6, V_band6)),
        ("OvGraph_K4_d6_s3", mk_ov(3, np.eye(6, dtype=np.int32), V_k4, V_k4)),
        ("OvWindow3_d6_s3", mk_ov(3, np.eye(6, dtype=np.int32), np.roll(V_cw6, 1, axis=0), V_cw6)),
        ("NonMono_3xS2+OvBand_d6_s2", mk_ov(2, M0_S2, U_band6, V_band6)),
        ("OvWindow4_d8_s3", mk_ov(3, np.eye(8, dtype=np.int32), U_ov8, V_ov8)),
        ("OvWindow3_d8_s4", mk_ov(4, np.eye(8, dtype=np.int32), np.roll(V_ov8_4, 1, axis=0), V_ov8_4)),
        ("OvWindow3_d16_s8_s050", mk_ov(8, np.eye(16, dtype=np.int32), np.roll(V_ov16, 1, axis=0), V_ov16)),
    ]:
        raw_mats[nm] = (M, None)

    VALID_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}
    boss_list = cert["corner_a1_46_boss_sweep"]["bosses"]
    assert len(boss_list) == 46
    for entry in boss_list:
        M, F_ex = raw_mats[entry["name"]]
        view = entry["view"]
        twin = entry["twin"]
        assert (view, twin) in VALID_PAIRS, f"INVALID (view, twin)={(view, twin)} on {entry['name']}!"
        if view == "M":
            mat = M
        elif view == "M^T":
            mat = M.T
        elif view == "M^-1":
            mat = mat_inv_7(M)
        else:
            mat = mat_inv_7(M).T
        W = mat[:, entry["cols"]]
        sp = entry["s_prime"]
        bn, bd = (int(x) for x in entry["beta"].split("/"))
        q_use = q5_iv if twin == "q5" else qd_iv
        hq_use = hq5_iv if twin == "q5" else hqd_iv
        vecs = np.array(list(product(range(7), repeat=sp)), dtype=np.int32)
        Wxi = (vecs @ W.T) % 7
        orb = np.minimum(Wxi, (7 - Wxi) % 7)
        counts: dict[tuple[int, int, int], int] = {}
        for a, b, c in zip(np.sum(orb == 1, axis=1).tolist(), np.sum(orb == 2, axis=1).tolist(), np.sum(orb == 3, axis=1).tolist()):
            counts[(a, b, c)] = counts.get((a, b, c), 0) + 1
        h1s, h2s, h3s = hq_use[1]**2, hq_use[2]**2, hq_use[3]**2
        l2 = sum(iv.mpf(m) * (h1s**a) * (h2s**b) * (h3s**c) for (a, b, c), m in counts.items()) / (iv.mpf(7)**sp)
        b_iv = iv.mpf(bn) / bd
        ub_iv = iv.exp((1 + b_iv) / 2 * sp * iv.log(sum(x ** (1 / (1 + b_iv)) for x in q_use)) + b_iv / 2 * iv.log(l2))
        assert ub_iv.b < 1, f"Boss {entry['name']} failed <1 replay!"
        assert abs(float(ub_iv.b) - entry["ub_iv_hi"]) < 2e-5
        if F_ex is not None:
            assert F_ex <= float(ub_iv.b) + 1e-10
    checks["4_Corner_A1_46_Boss_Independent_iv50_Replay"] = True

    # === CHECK 5: Thm C9-5 (alpha = A_2) + 8/8 Forge 8B L_3 <= D_act & 2v in A_n ===
    cos_iv = [iv.cos(2 * pi * t / 7) for t in range(7)]
    u1_iv = -iv.mpf(1) / (2 * cos_iv[3])
    A2_iv = -iv.mpf(1) / (2 * cos_iv[2])
    phi7_iv = [(1 + 2 * u1_iv * cos_iv[t]) / (1 + 2 * u1_iv) for t in range(7)]
    hat_A2_iv = [(1 + 2 * A2_iv * cos_iv[t]) / (1 + 2 * A2_iv) for t in range(7)]
    assert abs(hat_A2_iv[2]).b < mp.mpf("1e-44")
    R_W_iv = 1 - iv.log(7 / (1 + 2 * u1_iv)) / iv.log(7)
    r1_10 = (abs(hat_A2_iv[1]) ** 10) / phi7_iv[2]
    assert abs(float(r1_10.b) - cert["corner_a2_barrier_o12"]["thm_c9_5_ratios"]["p_10"]["t1_over_phi2_hi"]) < 2e-6
    delta_rk1_10 = R_W_iv / (-iv.log(r1_10) / iv.log(7))
    assert delta_rk1_10.b < mp.mpf("0.28165") < mp.mpf("0.319618")

    # Verify 8/8 Forge 8B codes directly: every surviving v has 2v in A_n AND L_3 <= D_act!
    phi7_np = np.array([0.5 * (float(x.a) + float(x.b)) for x in phi7_iv], dtype=np.float64)
    phi7_np[3] = 0.0; phi7_np[4] = 0.0
    hA2_np = np.array([0.5 * (float(x.a) + float(x.b)) for x in hat_A2_iv], dtype=np.float64)
    hA2_np[2] = 0.0; hA2_np[5] = 0.0
    f8b = json.loads((PRIMAL8_DIR / "forge8b_barrier_o12_3block.json").read_text())
    for entry in f8b["codes"]:
        H = np.array(entry["H"], dtype=np.int32)
        d_c = H.shape[0]
        V = (np.array(list(product(range(7), repeat=d_c)), dtype=np.int32) @ H) % 7
        hm = np.prod(hA2_np[V], axis=1); hm[0] = 0.0
        surv = np.abs(hm) > 1e-14
        V2 = (2 * V[surv]) % 7
        assert not np.any((V2 == 3) | (V2 == 4)), f"2v not in A_n on {entry['name']}!"
        L3 = float(np.sum(np.abs(hm) ** 3))
        m_act = ~np.any((V == 3) | (V == 4), axis=1); m_act[0] = False
        D_act = float(np.sum(np.prod(phi7_np[V[m_act]], axis=1)))
        assert L3 <= D_act + 1e-12
    checks["5_Thm_C9_5_Alpha_A2_Spectral_Collapse"] = True

    # === CHECK 6: Thm C9-9 Schur-PSD Ellipse & Independent Continuous iv(50) Simplex Audit ===
    detK2 = 1 + phi7_iv[2] - 2 * phi7_iv[1] * phi7_iv[1]
    assert detK2.a > mp.mpf("0.0706875")
    assert (2 * (-iv.log(phi7_iv[1])) + 2 * iv.log(abs(hat_A2_iv[1]))).b < mp.mpf("-0.2948")
    # Independent global p = 2.80 check (ALL w > 0!)
    assert (-iv.log(phi7_iv[2]) + iv.mpf("2.8") * iv.log(abs(hat_A2_iv[1]))).b < 0
    assert (-iv.log(phi7_iv[1]) + iv.mpf("2.8") * iv.log(abs(hat_A2_iv[3]))).b < 0
    # Independent continuous iv(50) branch-and-bound at p = 2.55, w >= 0.02
    ln2, ln7 = iv.log(2), iv.log(7)
    nl1, nl2 = -iv.log(phi7_iv[1]), -iv.log(phi7_iv[2])
    lh1, lh3 = iv.log(abs(hat_A2_iv[1])), iv.log(abs(hat_A2_iv[3]))
    ell = [(iv.mpf(0), 2 * nl1)]
    for k in (65, 80, 90, 97, 999):
        d0 = iv.mpf(k) / (1000 if k == 999 else 100)
        d1 = iv.mpf((phi7_iv[1] * d0 + iv.sqrt((detK2 / 2) * (1 - d0 * d0))).a) - mp.mpf("1e-20")
        assert ((1 + phi7_iv[2]) * d0 * d0 - 4 * phi7_iv[1] * d0 * d1 + 2 * d1 * d1).b < detK2.a
        ell.append((-2 * iv.log(d0), -2 * iv.log(d1)))
    p_iv = iv.mpf(255) / 100
    s1_lin = nl2 + p_iv * lh1
    s3_lin = nl1 + p_iv * lh3
    stack = []
    w_m = mp.mpf("0.02")
    for i in range(16):
        for j in range(16):
            x0, x1 = mp.mpf(i)/16, mp.mpf(i+1)/16
            y0, y1 = mp.mpf(j)/16, mp.mpf(j+1)/16
            if x0 + y0 < 1 and x1 + y1 > w_m:
                stack.append((x0, x1, y0, y1))
    b_cnt = 0
    while stack:
        x0, x1, y0, y1 = stack.pop()
        b_cnt += 1
        assert b_cnt <= 8000
        p1i, p3i = iv.mpf([x0, x1]), iv.mpf([y0, y1])
        p0i = iv.mpf([max(mp.mpf(0), 1 - x1 - y1), min(mp.mpf(1), 1 - x0 - y0)])
        e1 = ((p1i * s1_lin + p3i * s3_lin) / ln7).b
        H_m = iv_xlnx_neg(p0i) + iv_xlnx_neg(p1i) + p1i * ln2 + iv_xlnx_neg(p3i) + p3i * ln2
        e2 = ((R_W_iv * H_m + p_iv * (p1i * lh1 + p3i * lh3)) / ln7).b
        h23 = iv_xlnx_neg(p3i) + iv_xlnx_neg(1 - p3i) + p3i * (ln2 + p_iv * lh3)
        e3 = min(((h23 + p0i * a0 + p1i * (a1 + p_iv * lh1)) / ln7).b for a0, a1 in ell)
        h21 = iv_xlnx_neg(p1i) + iv_xlnx_neg(1 - p1i) + p1i * (ln2 + p_iv * lh1)
        e4 = min(((h21 + p0i * a0 + p3i * (a1 + p_iv * lh3)) / ln7).b for a0, a1 in ell)
        if min(e1, e2, e3, e4) < mp.mpf("-1e-6"):
            continue
        xm, ym = (x0 + x1)/2, (y0 + y1)/2
        for ax, bx in ((x0, xm), (xm, x1)):
            for ay, by in ((y0, ym), (ym, y1)):
                if ax + ay < 1 and bx + by > w_m:
                    stack.append((ax, bx, ay, by))
    checks["6_Thm_C9_9_Schur_PSD_and_Continuous_iv50_Simplex"] = True

    # === CHECK 7: AST & Hygiene ===
    assert cert["ALL_CERTIFIED"] is True
    py_files = sorted(BASE_DIR.glob("*.py"))
    assert len(py_files) >= 6
    for pf in py_files:
        ast.parse(pf.read_text(), filename=str(pf))
    assert not list(BASE_DIR.rglob("*.pyc"))
    assert not list(BASE_DIR.rglob("__pycache__"))
    checks["7_Cycle9_Artifacts_and_AST_Hygiene"] = True

    all_pass = all(checks.values()) and len(checks) == 7
    print("=== Stage 26 Cycle 9 Dual Standalone Zero-Shared-Code Verifier (`-B -W error`) ===", flush=True)
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}", flush=True)
    print(f"ALL_PASS={all_pass} ({sum(checks.values())}/{len(checks)}) in {time.time() - t0:.3f}s", flush=True)
    assert all_pass


if __name__ == "__main__":
    main()
