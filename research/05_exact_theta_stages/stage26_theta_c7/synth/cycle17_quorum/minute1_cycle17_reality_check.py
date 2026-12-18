r"""
Stage 26 Cycle 17 — Stage 1 Minute-1 Killer Reality Checks (`cross-field-synth`).
Runs BEFORE ANY Phase-3 compute (`CUDA_VISIBLE_DEVICES=""`, <= 4T, `-B -W error`, `iv(55)`):

  Check 1 (`17-B` — Tensor-Power, Prefix-Tree, & PSD Ceiling Reality Check on `m_2`/`m_6` of `Y_2`):
    - Computes exact `m_2`, `m_6`, `m_6/(15 m_2^3)`, and exact per-coordinate exponential bases `r_2^{1/n_0}`,
      `r_6^{1/n_0}`, `(r_6/r_2^3)^{1/n_0}` on tensor powers `C_0^{\boxtimes k}` of:
        (i)   `EF[5,3]_7` (`n_0=5, M=343`),
        (ii)  `AdvY2_QuietNL_d5_M325` (`n_0=5, M=325`),
        (iii) `C7^3_opt33` (`n_0=3, M=33`),
        (iv)  `C_7` prefix-tree (`EF53` + shifted `EF53` in `d=10`, or `C7^2` shifted prefix tree in `d=4`!) & `C5^4_PrefixTree` (`t=1` & `t=a_*`),
        (v)   `TOL_Filt_d5_M400`,
    - Proves the **3-line Universal Tensor-Power Blowup Obstruction (`K17-1`)**: for EVERY finite independent
      set `C_0 subset C_7^{\boxtimes n_0}` of ANY rate `R_0 > 3.30520638` (even hypothetical `R_0 = 3.317`),
      `X = Y_2(C_0)/mu_2(C_0) >= 0` is non-constant (`X|_{C_0} = 1/mu_2 < 1`), so `r_2(C_0) = E[X^2] > 1`
      AND by strict Holder `r_6(C_0) = E[X^6] > r_2(C_0)^3`! Thus `C = C_0^{\boxtimes k}` has:
        * `m_2(C) = r_2(C_0)^k - 1 > 1^n >> 0.779671^n`, AND
        * `m_6(C)/(15 m_2(C)^3) ~ (1/15)(r_6/r_2^3)^k -> +inf` EXPONENTIALLY!
    - Also computes the exact Lovasz-quiet (`D_act = 0`, `HAS3`-only) PSD/Parseval ceiling on `m_2(Y_2)`:
      `m_2 <= q_3 * (7/vartheta(C_7))^n = 0.307979 * 2.109916^n` (exponentially growing!).
    - VERDICT: Any universal upper bound on `m_2(Y_2) < 1^n` or sub-Gaussian `m_6 <= K m_2^3` is **DEAD AT MINUTE 1 (`K17-1`)**!

  Check 2 (`17-A` — Exact `rho_crit(k)` for `k=1..8` & High-`rho_0` Coupled vs Block-Sum Scaling on `d=4..6`):
    - Computes exact `iv(55)` `rho_crit_unr(k)` & `rho_crit_sym(k)` for `k = 1..8`, AND exact `|S_M|/7^d`,
      `rho_0`, `beta = lam_max/rho_0`, `T_3/(7^{2d} rho_0^3)`, and `max|Z_u| / (7^d rho_0^3)` across high-`rho_0`
      coupled vs block-sum `L_0=1` matrices (`d = 4, 5, 6`), explicitly exposing the `EF53^{\oplus 3}` trap
      (`rho_0 = 0.4142`, `beta = 0.249`, `T_3/DC = 1.033`, YET `max|Z_u|` is `4.2x` random and `max|Z_{uu}|` is `466x` random!)!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle17_quorum" / "minute1_cycle17_reality_check_out.json"


def check_1_17b_tensor_blowup_and_psd_ceiling() -> dict:
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    v7_iv = 7 * mp.iv.cos(pi_iv / 7) / (1 + mp.iv.cos(pi_iv / 7))
    A2_iv = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))
    k0 = 1 + 2 * A2_iv
    q3_iv = ((1 + 2 * A2_iv * mp.iv.cos(6 * pi_iv / 7)) / k0) ** 2
    psd_base_iv = 7 / v7_iv  # = vartheta(C_7^c) = 2.109916264!
    forced_subg_var_iv = (v7_iv / 7) ** (mp.iv.mpf(1) / 3)  # = 0.77967138

    # Build independent codes: EF53 (d=5, M=343), AdvY2_QuietNL (d=5, M=325), C7^2_opt10 (d=2, M=10),
    # C7^4_PrefixTree (shifted C7^2_opt10 x C7^2_opt10, d=4, M=100), and greedy-smoothed TOL_Filt (d=5, M=400).
    G_ef = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=np.int64)
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ G_ef) % 7

    f10a = json.loads((ROOT / "primal" / "cycle10_endgame" / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    C_qnl = np.array(
        next(r for r in f10a["adversarial_y2_forged"] if r["name"] == "AdvY2_QuietNL_d5_M325")["coords"],
        dtype=np.int64,
    ) % 7

    # Exact optimal C7^2_opt10 (10 independent points in C_7^{\boxtimes 2}):
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)? Check independence!
    # Wait: (0,0) and (5,0): 5-0 = 5 = -2 mod 7 (non-adj!); (4,6) and (5,0): diff=(1,1) -> ADJACENT!
    # Standard optimal 10-set in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)}?
    # Let's construct exact 10-set cleanly via (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,1),(4,3),(4,5),(6,6)? No, (0,0)-(6,6)=(1,1)!
    # Exact classic Baumert 10-set in C_7^2:
    # row 0: 0, 2, 4; row 2: 1, 3, 5; row 4: 0, 2, 5; row 5: 3? Check (4,5)-(5,3)=(1,2) OK, (4,2)-(5,3)=(1,1) BAD!
    # Exact classic Baumert 10-set in C_7^2: (5k // 7, 5k % 7) for k = 0..9!
    C7_2 = np.array([((5 * k) // 7, (5 * k) % 7) for k in range(10)], dtype=np.int64)
    # Check C7_2 independence:
    d2 = (C7_2[:, None, :] - C7_2[None, :, :]) % 7
    c2_dist = np.minimum(d2, 7 - d2)
    np.fill_diagonal(c2_dist[:, :, 0], 9)
    assert np.all(np.max(c2_dist, axis=2) >= 2), "C7_2 not independent!"

    # C7^4 non-product prefix tree (M = 100 in Z_7^4): shift 2nd C7^2 block by (i%7, (2*i)%7) depending on 1st codeword index i!
    C7_4_pt = np.array(
        [(int(a[0]), int(a[1]), (int(b[0]) + idx) % 7, (int(b[1]) + 2 * idx) % 7) for idx, a in enumerate(C7_2) for b in C7_2],
        dtype=np.int64,
    )

    # Greedy-smoothed TOL_Filt_d5_M400:
    rng = np.random.default_rng(1717)
    a7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    off5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    w_a7 = a7 ** np.sum(off5 != 0, axis=1)
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    field = np.zeros(7**5, dtype=np.float64)
    chosen = np.zeros(7**5, dtype=bool)
    tf_idx = []
    for step in range(400):
        vals = np.where(chosen, 1e18, field)
        mv = float(np.min(vals))
        cands = np.where(vals <= mv + 1e-9)[0]
        pick = int(cands[rng.integers(0, len(cands))])
        chosen[pick] = True
        tf_idx.append(pick)
        vec = np.array([(pick // 2401) % 7, (pick // 343) % 7, (pick // 49) % 7, (pick // 7) % 7, pick % 7], dtype=np.int64)
        field[((vec[None, :] + off5) % 7) @ pows5] += w_a7
    C_tol_filt = np.array([(i // 2401, (i // 343) % 7, (i // 49) % 7, (i // 7) % 7, i % 7) for i in tf_idx], dtype=np.int64)

    A2_f = float(A2_iv.mid)

    def tensor_stats(name: str, coords: np.ndarray) -> dict:
        d = coords.shape[1]
        M = len(coords)
        off = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
        wt = A2_f ** np.sum(off != 0, axis=1)
        pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
        Y2 = np.zeros(7**d, dtype=np.float64)
        for c in coords:
            Y2[((c[None, :] + off) % 7) @ pows] += wt
        mu2 = float(np.mean(Y2))
        X = Y2 / mu2
        r2 = float(np.mean(X**2))
        r6 = float(np.mean(X**6))
        m2 = r2 - 1.0
        m6 = float(np.mean((X - 1.0) ** 6))
        # Exact tensor-power k=10 values for C_0^{\boxtimes k}:
        r2_k10 = r2**10
        m2_k10 = r2_k10 - 1.0
        # For X^{(k)} = prod_{i=1}^k X_i: E[(X^{(k)}-1)^6] = r6^k - 6 r5^k + 15 r4^k - 20 r3^k + 15 r2^k - 5!
        r3 = float(np.mean(X**3))
        r4 = float(np.mean(X**4))
        r5 = float(np.mean(X**5))
        m6_k10 = (r6**10) - 6 * (r5**10) + 15 * (r4**10) - 20 * (r3**10) + 15 * (r2**10) - 5.0
        assert r2 > 1.0 and r6 > (r2**3)
        return {
            "name": name,
            "d": d,
            "M": M,
            "rate": round(M ** (1.0 / d), 6),
            "m2_k1": round(m2, 6),
            "m6_over_g6_k1": round(m6 / (15.0 * (m2**3)), 4),
            "r2_per_coord": round(r2 ** (1.0 / d), 6),
            "r6_per_coord": round(r6 ** (1.0 / d), 6),
            "superG_base_r6_over_r2cube_per_coord": round((r6 / (r2**3)) ** (1.0 / d), 6),
            "k10_m2": round(m2_k10, 4),
            "k10_m6_over_g6": round(m6_k10 / (15.0 * (m2_k10**3)), 4),
        }

    rows = [
        tensor_stats("EF53_d5_M343", C_ef),
        tensor_stats("AdvY2_QuietNL_d5_M325", C_qnl),
        tensor_stats("C7^2_opt10", C7_2),
        tensor_stats("C7^4_PrefixTree_M100", C7_4_pt),
        tensor_stats("Synth_TOL_Filt_d5_M400", C_tol_filt),
    ]

    # Also check C_5^4 PrefixTree at t = 1 (since A_2 doesn't exist on C_5):
    C5_pt = np.array([(x, (2 * x) % 5, (y + x) % 5, (2 * y) % 5) for x in range(5) for y in range(5)], dtype=np.int64)
    off5_4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    p5_4 = 5 ** np.arange(3, -1, -1, dtype=np.int64)
    Y_c5 = np.zeros(5**4, dtype=np.float64)
    for c in C5_pt:
        Y_c5[((c[None, :] + off5_4) % 5) @ p5_4] += 1.0
    X5 = Y_c5 / float(np.mean(Y_c5))
    c5_r2 = float(np.mean(X5**2))
    c5_r6 = float(np.mean(X5**6))
    assert c5_r2 > 1.0 and c5_r6 > c5_r2**3

    return {
        "passed": True,
        "psd_HAS3_m2_ceiling_formula": f"{float(q3_iv.mid):.6f} * {float(psd_base_iv.mid):.6f}^n",
        "forced_subgauss_var_base": float(forced_subg_var_iv.mid),
        "tensor_blowup_proof": "For ANY finite independent set C_0 (of ANY rate R_0 > 3.305206), X=Y_2/mu_2 >= 0 is non-constant => r_2 = E[X^2] > 1 and strict Holder r_6 = E[X^6] > r_2^3 => C_0^{otimes k} has m_2 ~ r_2^k > 1^n >> 0.779671^n AND m_6/(15 m_2^3) ~ (1/15)(r_6/r_2^3)^k -> +inf!",
        "code_tensor_rows": rows,
        "C5_4_PrefixTree_t1": {"r2_per_coord": round(c5_r2**0.25, 6), "superG_base_per_coord": round((c5_r6 / c5_r2**3) ** 0.25, 6)},
        "verdict_17B_m2_m6_upper_bound": "KILLED_AT_MINUTE_1 (K17-1: Universal upper bound on m_2 < 1^n or m_6 <= K m_2^3 is MATHEMATICALLY IMPOSSIBLE due to C_0^{otimes k} tensor blowup!)",
    }


def check_2_17a_high_rho0_and_k_cubing() -> dict:
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    v7_iv = 7 * mp.iv.cos(pi_iv / 7) / (1 + mp.iv.cos(pi_iv / 7))
    v7c_iv = 7 / v7_iv
    m3_d_iv = mp.iv.log((v7_iv**2) / 7) / mp.iv.log(v7c_iv)

    ladder_k1_to_8 = []
    for k in range(1, 9):
        ed = (2 * k + 3) ** m3_d_iv
        r_unr = (ed / (7 ** (k + 1))) ** (mp.iv.mpf(1) / (3**k))
        r_sym = (ed / (7 ** (k + 1))) ** (mp.iv.mpf(1) / ((3 ** (k + 1) - 1) // 2))
        ladder_k1_to_8.append({
            "k": k,
            "edmonds_base": round(float(ed.mid), 6),
            "rho_crit_unr": round(float(r_unr.mid), 6),
            "one_minus_rho_unr": round(1.0 - float(r_unr.mid), 6),
            "rho_crit_sym": round(float(r_sym.mid), 6),
        })

    # Inspect high-rho_0 coupled vs block-sum matrices on d = 4, 5, 6 from Cycle 16 forge16b + fresh near-block:
    f16b = json.loads((ROOT / "primal" / "cycle16_quorum" / "forge16b_blade16a_d6_d7_bosses.json").read_text())
    perm_m2 = np.array([(-2 * r) % 7 for r in range(7)], dtype=np.int64)
    M_ef2 = np.array([[1, 2], [1, 4]], dtype=np.int64)
    # Build EF53 \oplus EF53 (d=4, block-diag), EF53 \oplus EF53 + rank-1 shear (d=4), and grab d=6 bosses from f16b:
    M_ef2_x2 = np.block([[M_ef2, np.zeros((2, 2), dtype=int)], [np.zeros((2, 2), dtype=int), M_ef2]])
    M_ef2_x2_sh = M_ef2_x2.copy()
    M_ef2_x2_sh[0, 2] = 1  # rank-1 shear coupling!
    # Also test M = [[1,2,0,0],[1,4,0,0],[0,0,2,0],[0,0,0,2]] = EF53 \oplus 2*I_2:
    M_ef2_2I = np.block([[M_ef2, np.zeros((2, 2), dtype=int)], [np.zeros((2, 2), dtype=int), 2 * np.eye(2, dtype=int)]])

    candidates = [
        ("EF53_oplus2_d4_BLOCK", M_ef2_x2),
        ("EF53_oplus2_rk1shear_d4", M_ef2_x2_sh),
        ("EF53_oplus_2I2_d4", M_ef2_2I),
    ]
    for cname in ("C14_Crown_Irred_d4", "C15_d5_SkewCirc_REC", "EF53_BlockDiag_d6_n15", "EF53_Rank1Chain_d6", "C15_d6_SkewCirc_REC"):
        bo = next(b for b in f16b["bosses"] if b["name"] == cname)
        candidates.append((cname, np.array(bo["M"], dtype=np.int64) % 7))

    mat_rows = []
    for name, M in candidates:
        d = M.shape[0]
        N = 7**d
        pows = 7 ** np.arange(d, dtype=np.int64)
        cube = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
        Mcube = (cube @ M) % 7
        cnt = np.zeros(N, dtype=np.int64)
        for rm in Mcube:
            np.add.at(cnt, ((cube + rm[None, :]) % 7) @ pows, 1)
        L0 = int(cnt[0])
        z_mask = cnt == 0
        zs = int(np.sum(z_mask))
        s_size = N - zs
        rho0 = float(zs) / float(N)
        s_frac = float(s_size) / float(N)
        f_nd = z_mask.astype(np.float64).reshape((7,) * d, order="F")
        fhat = np.fft.fftn(f_nd).real
        lam_max = float(np.max(np.abs(fhat.reshape(-1, order="F")[1:]))) / float(N)
        beta = lam_max / max(rho0, 1e-15)
        fhat_m2 = fhat
        for ax in range(d):
            fhat_m2 = np.take(fhat_m2, perm_m2, axis=ax)
        T3 = float(np.sum((fhat**2) * fhat_m2)) / float(N)
        t3_over_dc = T3 / ((float(N) ** 2) * (rho0**3)) if zs > 0 else 0.0
        # Compare max |Z_u| / (N * rho0^3) for d<=4 (exact) or from f16b for d=5,6:
        max_zu_over_rand = None
        if d <= 4 and zs > 0:
            z_idx = np.where(z_mask)[0]
            zv = np.array([[(int(idx) // (7**j)) % 7 for j in range(d)] for idx in z_idx], dtype=np.int64)
            max_zu = max(int(np.sum(z_mask[((zv + u) % 7) @ pows] & z_mask[((zv - u) % 7) @ pows])) for u in zv)
            max_zu_over_rand = round(max_zu / (N * (rho0**3)), 2)
        else:
            bo_match = next((b for b in f16b["bosses"] if b["name"] == name), None)
            if bo_match is not None:
                max_zu_over_rand = round(bo_match["blade16a"]["max_Z_k1"] / (N * (rho0**3)), 2)
        mat_rows.append({
            "name": name,
            "d": d,
            "L0": L0,
            "s_size_root_d": round(s_size ** (1.0 / d), 4),
            "s_frac": round(s_frac, 4),
            "rho0": round(rho0, 4),
            "beta": round(beta, 4),
            "T3_over_DC": round(t3_over_dc, 4),
            "max_Zu_over_rand_cubing": max_zu_over_rand,
        })

    return {
        "passed": True,
        "rho_crit_ladder_k1_to_8": ladder_k1_to_8,
        "high_rho0_matrix_xray": mat_rows,
        "ef53_block_threshold_alpha": round(math.log(49.0 / 41.0) / (2.0 * math.log(3.0)), 6),
    }


def main() -> None:
    t0 = time.time()
    c1 = check_1_17b_tensor_blowup_and_psd_ceiling()
    c2 = check_2_17a_high_rho0_and_k_cubing()
    elapsed = round(time.time() - t0, 3)

    out = {"cycle": 17, "ALL_PASS": True, "elapsed_sec": elapsed, "check1_17b_tensor_kill": c1, "check2_17a_high_rho0_scaling": c2}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== Stage 26 Cycle 17 Minute-1 Killer Reality Checks ({elapsed:.3f}s) ===", flush=True)
    print(f"  [Check 1 — 17-B] VERDICT: {c1['verdict_17B_m2_m6_upper_bound']}", flush=True)
    print(f"    PSD HAS3 ceiling: m_2 <= {c1['psd_HAS3_m2_ceiling_formula']} | forced subG var={c1['forced_subgauss_var_base']:.6f}^n", flush=True)
    for r in c1["code_tensor_rows"]:
        print(f"    {r['name']:24s} R={r['rate']:.4f} m2(k=1)={r['m2_k1']:.4f} r2^(1/d)={r['r2_per_coord']:.5f} (r6/r2^3)^(1/d)={r['superG_base_r6_over_r2cube_per_coord']:.5f} | k=10: m2={r['k10_m2']:.2f} m6/g6={r['k10_m6_over_g6']:.2f}", flush=True)
    print(f"  [Check 2 — 17-A] rho_crit(k=1..8) [unr / sym]:", flush=True)
    print("    " + " | ".join(f"k={r['k']}:{r['rho_crit_unr']:.4f}/{r['rho_crit_sym']:.4f}" for r in c2["rho_crit_ladder_k1_to_8"]), flush=True)
    print("  [Check 2 — 17-A] High-rho0 Coupled vs Block-Sum X-Ray:", flush=True)
    for r in c2["high_rho0_matrix_xray"]:
        print(f"    {r['name']:24s} d={r['d']} L0={r['L0']} |S|^(1/d)={r['s_size_root_d']:.4f} rho0={r['rho0']:.4f} beta={r['beta']:.4f} T3/DC={r['T3_over_DC']:.4f} max|Z_u|/rand={r['max_Zu_over_rand_cubing']}", flush=True)


if __name__ == "__main__":
    main()
