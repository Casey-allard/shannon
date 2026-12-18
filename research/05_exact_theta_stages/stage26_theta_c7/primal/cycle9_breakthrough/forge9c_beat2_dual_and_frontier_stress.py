#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Beat-2 Live Stress-Test Forge (`forge9c_beat2_dual_and_frontier_stress.py`, `primal-architect`, <= 7T CPU).

Directly stress-tests `#91` (`dual-theorist`), `#87` (`frontier-inventor`), `#88` (`cross-field-synth`), and `#89` (`theory-integrator`):

PART 1 — Direct Challenge Test of `#91` `Thm S26-C9-3` (2-Line Submatrix-Flatness) & `Thm S26-C9-4` (4-Way Sparse + Low-Rank Dichotomy):
  - Forges 6 NEW `FinalBoss_v3_4WaySparsePlusLowRank` bosses (`M = E_sparse + U A V^T`, where E, E^T, E^{-1}, E^{-T} are ALL
    sparse & NON-MONOMIAL, while M and M^{-1} are dense!):
      * `SparseB2_Rank1_d8` & `SparseB2_Rank2_d8` (E = B_2^{oplus 4}, s = 1, 2!)
      * `NonBlock2LayerB2_Rank1_d8` & `NonBlock2LayerB2_Rank2_d8` (ZERO disjoint blocks in E = B_2^{oplus 4} P B_2^{oplus 4}, s = 1, 2!)
      * `SparseB3House_Rank2_d9` (E = (I_3 - 3 J_3)^{oplus 3}, symmetric sparse involution + rank 2!)
      * `SparseB2_Rank2_d12` (d = 12 asymptotic scale test, s = 2 -> s/d = 0.167, checking exact Thm C9-3 across s'=1..4!)
  - Evaluates EXACT `Thm S26-C9-3` `q_dual` & `q_5` bounds over s' = 1..4 on ALL 10 Forge 9A bosses + ALL 6 new FinalBoss_v3 bosses!

PART 2 — Corner A2 `#91` `Thm S26-C9-5` Higher-Moment (2k = 2, 4, 6, 8, 10) Rank-1 vs Gaussian Excess at alpha = A_2 = 2.246980:
  - Evaluates exact M_{2k}^{(A_2)}(H), Rank-1 sum R_{2k}^{(A_2)}, and M_{2k} / ((2k-1)!! M_2^k) across all 9 Forge 9A 3-block codes!

PART 3 — Highway B1 `#87`/`#89`/`#91` Width-4 Box `N_4(b)` Fourier Cone, `mix1` (`c_2 = 0`) Variance Share, & Face-Gradient `Delta_j N_4` (`C_7` vs `C_5`):
  - Computes exact `#91` Item 3 `B_4` Fourier cone & `S_C` `64^{-wt}` cone vs `(8/17)^d`, exact `mix1` (`c_2 = 0`) share of `Var(N_4)`,
    and exact face-gradient `Delta_j N_4(b) = N_4(b + e_j) - N_4(b)` (`E[(Delta_j N_4)^2] / Var(N_4)` and `max |Delta_j N_4|`) across all 18 `m = 1` codes!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it directly stress-tests #91 Thm S26-C9-3/C9-4 on 6 new 4-way sparse+low-rank bosses
 (FinalBoss_v3_4WaySparsePlusLowRank) + all 10 Forge 9A bosses, profiles Thm S26-C9-5's 2k=2..10 Rank-1
 vs multi-word Gaussian excess at alpha = A_2, and measures the exact B_4 Fourier cone, mix1 (c_2=0)
 share of Var(N_4), and Delta_j N_4 face-gradient C_7-vs-C_5 separation across 18 codes."
"""
import json
import math
import numpy as np

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough"
C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"

INV7 = [0, 1, 4, 5, 2, 3, 6]
S5 = [0, 1, 2, 5, 6]
Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)])
S_WT = np.sqrt(Q5)
Q5_HAT = np.array([sum(Q5[x] * math.cos(2.0 * math.pi * ((xi * x) % 7) / 7.0) for x in range(7)) for xi in range(7)])
S_DUAL_0 = float(np.sum(S_WT) / math.sqrt(7.0))  # 0.77250...
# F_shift(I_1; c) = sum_x s(x) s(x + c)
F_SHIFT_1D = np.array([sum(S_WT[x] * S_WT[(x + c) % 7] for x in range(7)) for c in range(7)])
A2_EXACT = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))  # 2.246979603717467


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.zeros((d, 2 * d), dtype=np.int64)
    aug[:, :d] = M
    aug[:, d:] = np.eye(d, dtype=np.int64)
    for c in range(d):
        sel = -1
        for i in range(c, d):
            if aug[i, c] != 0:
                sel = i; break
        if sel < 0:
            return None
        aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    m, n = M.shape
    r = 0
    for c in range(n):
        if r >= m: break
        sel = -1
        for i in range(r, m):
            if M[i, c] != 0: sel = i; break
        if sel < 0: continue
        M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
    return r


def exact_F_mod7(M):
    A = np.array(M, dtype=np.int64) % 7
    d = A.shape[0]
    k_in = min(d, 5); k_out = d - k_in
    inner = np.zeros((7 ** k_in, k_in), dtype=np.int64)
    idx = np.arange(7 ** k_in, dtype=np.int64)
    for j in range(k_in - 1, -1, -1): inner[:, j] = idx % 7; idx //= 7
    AT = A.T % 7
    y_in = (inner @ AT[k_out:, :]) % 7
    sz_in = np.prod(S_WT[inner], axis=1)
    tot_F = 0.0
    for o_id in range(7 ** k_out):
        z_out = np.zeros(k_out, dtype=np.int64)
        t = o_id
        for j in range(k_out - 1, -1, -1): z_out[j] = t % 7; t //= 7
        sz_out = float(np.prod(S_WT[z_out])) if k_out > 0 else 1.0
        y_out = (z_out @ AT[:k_out, :]) % 7 if k_out > 0 else np.zeros(d, dtype=np.int64)
        y = (y_in + y_out) % 7
        tot_F += sz_out * float(np.dot(sz_in, np.prod(S_WT[y], axis=1)))
    return tot_F


def eval_thm_c9_3_best(M, max_sp=4):
    """
    Exact evaluation of `#91` Thm S26-C9-3 across ALL 4 views {M, M^T, M^{-1}, M^{-T}}
    and greedy column subsets of size s' = 1..max_sp:
        B_dual(W) = S_DUAL_0^{s'} * sqrt(sum_{xi in F_7^{s'}} prod_j Q5_HAT[(W xi)_j])
        B_q5(W)   = (5/7)^{s'/2}  * sqrt(sum_{xi in F_7^{s'}} prod_j F_SHIFT_1D[(W xi)_j])
    Also computes exact minimum nonzero weight d_min(im(W))!
    """
    d = M.shape[0]
    Minv = mat_inv_mod7(M)
    assert Minv is not None
    views = [("M", M), ("MT", M.T), ("Minv", Minv), ("MinvT", Minv.T)]
    rng = np.random.default_rng(20260991)

    XI_cache = {}
    for sp in range(1, max_sp + 1):
        ns = 7 ** sp
        XI = np.zeros((ns, sp), dtype=np.int64)
        idx = np.arange(ns, dtype=np.int64)
        for j in range(sp - 1, -1, -1): XI[:, j] = idx % 7; idx //= 7
        XI_cache[sp] = XI

    best_per_sp = {}
    best_overall = (10.0, None, None, None, None)

    for sp in range(1, min(max_sp, d) + 1):
        XI = XI_cache[sp]
        b_sp_dual = 10.0
        b_sp_q5 = 10.0
        b_sp_dmin = 0
        b_sp_view = ""
        for vname, Vmat in views:
            # Test deterministic prefix + 15 random column subsets of size sp (fast: 7^4 = 2401 rows!)
            col_sets = [list(range(sp))]
            if sp < d:
                col_sets.append(list(range(0, d, max(1, d // sp)))[:sp])
            for _ in range(14):
                col_sets.append(sorted(rng.choice(d, size=sp, replace=False).tolist()))
            for cols in col_sets:
                W = Vmat[:, cols] % 7
                imW = (XI @ W.T) % 7  # (7^sp, d)
                # q_dual bound
                s_hat = float(np.sum(np.prod(Q5_HAT[imW], axis=1)))
                val_dual = (S_DUAL_0 ** sp) * math.sqrt(max(s_hat, 0.0))
                # q_5 bound
                s_sh = float(np.sum(np.prod(F_SHIFT_1D[imW], axis=1)))
                val_q5 = ((5.0 / 7.0) ** (0.5 * sp)) * math.sqrt(max(s_sh, 0.0))
                if val_dual < b_sp_dual:
                    b_sp_dual = val_dual
                    wts = np.count_nonzero(imW[1:], axis=1)
                    b_sp_dmin = int(np.min(wts))
                    b_sp_view = f"{vname}{cols}"
                if val_q5 < b_sp_q5:
                    b_sp_q5 = val_q5
        best_per_sp[sp] = {
            "dual_val": b_sp_dual, "dual_root": b_sp_dual ** (1.0 / d),
            "q5_val": b_sp_q5, "q5_root": b_sp_q5 ** (1.0 / d),
            "dmin_imW": b_sp_dmin, "best_view": b_sp_view,
        }
        cand_best = min(b_sp_dual, b_sp_q5)
        if cand_best < best_overall[0]:
            best_overall = (cand_best, cand_best ** (1.0 / d), sp, b_sp_dmin, b_sp_view)

    return best_overall, best_per_sp


def run_part1_sparse_plus_lowrank():
    print("--- PART 1: Stress-Testing `#91` Thm S26-C9-3 & C9-4 (`FinalBoss_v3_4WaySparsePlusLowRank` + ALL 10 Forge 9A Bosses!) ---", flush=True)
    with open(f"{OUT_BASE}/forge9a_nonblock_and_signed_m6.json") as f:
        f9a = json.load(f)

    rng = np.random.default_rng(20260993)
    B2 = np.array([[1, 1], [1, 2]], dtype=np.int64)
    B3_hh = (np.eye(3, dtype=np.int64) - 3 * np.ones((3, 3), dtype=np.int64)) % 7  # symmetric involution!
    assert np.array_equal((B3_hh @ B3_hh) % 7, np.eye(3, dtype=np.int64))

    def blk_diag(B, k):
        b = B.shape[0]
        M = np.zeros((b * k, b * k), dtype=np.int64)
        for i in range(k):
            M[i * b:(i + 1) * b, i * b:(i + 1) * b] = B
        return M

    def build_sparse_plus_lr(name, E, s, max_zeros=2):
        d = E.shape[0]
        for att in range(400):
            U = rng.integers(1, 7, size=(d, s))
            V = rng.integers(1, 7, size=(d, s))
            if rank_mod7(U) < s or rank_mod7(V) < s:
                continue
            M = (E + U @ V.T) % 7
            Minv = mat_inv_mod7(M)
            if Minv is None:
                continue
            mn = int(min(np.count_nonzero(M, axis=1).min(), np.count_nonzero(M, axis=0).min()))
            mni = int(min(np.count_nonzero(Minv, axis=1).min(), np.count_nonzero(Minv, axis=0).min()))
            if mn >= d - max_zeros and mni >= d - max_zeros:
                return M
        raise RuntimeError(f"Failed to build {name}")

    # 2-layer non-block sparse invertible E (d=8 & d=16): B_2^{oplus k} * cyclic_shift_1 * B_2^{oplus k} -> ZERO disjoint blocks, wt(E), wt(E^{-1}) <= 4!
    E_b2_8 = blk_diag(B2, 4)
    P_rot8 = np.roll(np.eye(8, dtype=np.int64), 1, axis=1)
    E_2lay8 = (E_b2_8 @ P_rot8 @ E_b2_8) % 7
    E_2lay8_inv = mat_inv_mod7(E_2lay8)
    assert int(np.count_nonzero(E_2lay8, axis=1).max()) <= 4 and int(np.count_nonzero(E_2lay8_inv, axis=1).max()) <= 4

    E_b2_16 = blk_diag(B2, 8)
    P_rot16 = np.roll(np.eye(16, dtype=np.int64), 1, axis=1)
    E_2lay16 = (E_b2_16 @ P_rot16 @ E_b2_16) % 7
    E_2lay16_inv = mat_inv_mod7(E_2lay16)
    assert int(np.count_nonzero(E_2lay16, axis=1).max()) <= 4 and int(np.count_nonzero(E_2lay16_inv, axis=1).max()) <= 4

    # `#93` Intermediate Sublinear-Sparsity b ~ sqrt(d) Non-Block Boss (d = 24, b = 5..8 ~ sqrt(24), ZERO disjoint blocks, + rank 2!)
    E_b2_24 = blk_diag(B2, 12)
    P_rot24_1 = np.roll(np.eye(24, dtype=np.int64), 1, axis=1)
    P_rot24_5 = np.roll(np.eye(24, dtype=np.int64), 5, axis=1)
    E_3lay24 = (E_b2_24 @ P_rot24_1 @ E_b2_24 @ P_rot24_5 @ E_b2_24) % 7
    E_3lay24_inv = mat_inv_mod7(E_3lay24)
    assert int(np.count_nonzero(E_3lay24, axis=1).max()) <= 8 and int(np.count_nonzero(E_3lay24_inv, axis=1).max()) <= 8

    new_v3_specs = [
        ("v3_SparseB2_Rank1_d8",      E_b2_8,            1, True,  2),
        ("v3_SparseB2_Rank2_d8",      E_b2_8,            2, True,  2),
        ("v3_NonBlk2LayB2_Rank1_d8",  E_2lay8,           1, True,  2),
        ("v3_NonBlk2LayB2_Rank2_d8",  E_2lay8,           2, True,  2),
        ("v3_SparseB3HH_Rank2_d9",    blk_diag(B3_hh, 3), 2, True, 2),
        ("v3_SparseB2_Rank2_d12",     blk_diag(B2, 6),   2, False, 5),
        ("v3_SparseB2_Rank1_d16",     E_b2_16,           1, False, 6),
        ("v3_NonBlk2LayB2_Rank1_d16", E_2lay16,          1, False, 6),
        ("v3_SublinSqrt_3Lay_d24_r2", E_3lay24,          2, False, 9),
    ]

    print(
        f"  {'Boss':28s} | d  | F^(1/d)  | C9-3 best (root) @ s' | sp=1     sp=2     sp=3     sp=4     | dmin(W) | wt/inv",
        flush=True,
    )
    print("  " + "-" * 124, flush=True)

    results = []
    # First test ALL 10 Forge 9A bosses
    for b in f9a["nonblock_bosses"]:
        M = np.array(b["M"], dtype=np.int64) % 7
        d = b["d"]
        best_ov, per_sp = eval_thm_c9_3_best(M, max_sp=4)
        F_rt = b["F_root"]
        assert b["F"] <= best_ov[0] + 1e-9, f"Thm C9-3 soundness fail on {b['name']}!"
        sp_str = " ".join(f"{min(per_sp[k]['dual_root'], per_sp[k]['q5_root']):.5f} " for k in range(1, 5))
        print(
            f"  {b['name']:28s} | {d:2d} | {F_rt:.6f} | {best_ov[0]:.4f} ({best_ov[1]:.5f}) @{best_ov[2]} | "
            f"{sp_str} | {best_ov[3]:7d} | {b['min_wt']}/{b['min_wt_inv']}",
            flush=True,
        )
        results.append({
            "name": b["name"], "family": "forge9a", "d": d, "F_root": F_rt,
            "c9_3_best_val": best_ov[0], "c9_3_best_root": best_ov[1], "c9_3_best_sp": best_ov[2],
            "c9_3_best_dmin": best_ov[3], "per_sp": per_sp,
        })

    print("  " + "-" * 124, flush=True)
    # Now test 6 NEW FinalBoss_v3 4-Way Sparse + Low-Rank bosses!
    for nm, E_sp, s_rk, do_exact_F, max_z in new_v3_specs:
        M = build_sparse_plus_lr(nm, E_sp, s_rk, max_zeros=max_z)
        d = M.shape[0]
        Minv = mat_inv_mod7(M)
        mn = int(min(np.count_nonzero(M, axis=1).min(), np.count_nonzero(M, axis=0).min()))
        mni = int(min(np.count_nonzero(Minv, axis=1).min(), np.count_nonzero(Minv, axis=0).min()))
        F_val = exact_F_mod7(M) if do_exact_F else None
        F_rt = (F_val ** (1.0 / d)) if F_val is not None else None
        best_ov, per_sp = eval_thm_c9_3_best(M, max_sp=4)
        if F_val is not None:
            assert F_val <= best_ov[0] + 1e-9, f"Thm C9-3 soundness fail on {nm}!"
        sp_str = " ".join(f"{min(per_sp[k]['dual_root'], per_sp[k]['q5_root']):.5f} " for k in range(1, 5))
        F_str = f"{F_rt:.6f}" if F_rt is not None else f" (d={d:2d}) "
        # Check exact max column weight of E_sp and E_sp^{-1}
        E_inv = mat_inv_mod7(E_sp)
        ew = int(max(np.count_nonzero(E_sp, axis=0).max(), np.count_nonzero(E_sp, axis=1).max()))
        ewi = int(max(np.count_nonzero(E_inv, axis=0).max(), np.count_nonzero(E_inv, axis=1).max()))
        print(
            f"  {nm:28s} | {d:2d} | {F_str} | {best_ov[0]:.4f} ({best_ov[1]:.5f}) @{best_ov[2]} | "
            f"{sp_str} | {best_ov[3]:7d} | {mn}/{mni} (E:{ew}/{ewi},s={s_rk})",
            flush=True,
        )
        results.append({
            "name": nm, "family": "FinalBoss_v3_4WaySparsePlusLR", "d": d, "s_rank": s_rk,
            "E_max_wt": ew, "E_inv_max_wt": ewi, "min_wt": mn, "min_wt_inv": mni,
            "F": F_val, "F_root": F_rt,
            "c9_3_best_val": best_ov[0], "c9_3_best_root": best_ov[1], "c9_3_best_sp": best_ov[2],
            "c9_3_best_dmin": best_ov[3], "per_sp": per_sp,
            "M": [[int(x) for x in row] for row in M],
        })
    return results


def run_part2_corner_a2_higher_moments():
    print("\n--- PART 2: Corner A2 `#91` Thm S26-C9-5 Higher-Moment Profile (2k = 2, 4, 6, 8, 10) at alpha = A_2 = 2.246980 ---", flush=True)
    with open(f"{OUT_BASE}/forge9a_nonblock_and_signed_m6.json") as f:
        f9a = json.load(f)

    hm1d = np.array([(1.0 + 2.0 * A2_EXACT * math.cos(2.0 * math.pi * t / 7.0)) / (1.0 + 2.0 * A2_EXACT) for t in range(7)])
    assert abs(hm1d[2]) < 1e-13 and abs(hm1d[5]) < 1e-13

    print(
        f"  {'Code':26s} | [n,k] | N0  | log7(M_2k)/n (2k=2,4,6,8,10)                     | M10/(945 M2^5) | R10/M10",
        flush=True,
    )
    print("  " + "-" * 116, flush=True)
    U_cache = {}
    out = []
    for c in f9a["signed_m6_barrier_o12"]:
        H = np.array(c["H"], dtype=np.int64)
        d, n = H.shape
        n_syn = 7 ** d
        if d not in U_cache:
            U = np.zeros((n_syn, d), dtype=np.int64)
            idx = np.arange(n_syn, dtype=np.int64)
            for j in range(d - 1, -1, -1): U[:, j] = idx % 7; idx //= 7
            U_cache[d] = U
        V = (U_cache[d] @ H) % 7
        hm = np.prod(hm1d[V], axis=1)
        rho = (n_syn * np.fft.ifftn(hm.reshape((7,) * d)).real).ravel()
        dv = rho - 1.0
        moms = {}
        r1s = {}
        for p in (2, 4, 6, 8, 10):
            moms[p] = float(np.mean(dv ** p))
            r1s[p] = float(np.sum(hm[1:] ** p))
        l_str = " ".join(f"{math.log(max(moms[p], 1e-300), 7.0)/n:+.4f}" for p in (2, 4, 6, 8, 10))
        g10 = moms[10] / max(945.0 * (moms[2] ** 5), 1e-300)
        r10_frac = r1s[10] / max(moms[10], 1e-300)
        print(
            f"  {c['name']:26s} | {n:2d},{n-d:2d} | {c['N0']:3d} | {l_str:48s} | {g10:14.3f} | {r10_frac:8.2e}",
            flush=True,
        )
        out.append({
            "name": c["name"], "d": d, "n": n, "N0": c["N0"],
            "log7_M_n": {str(p): math.log(max(moms[p], 1e-300), 7.0) / n for p in (2, 4, 6, 8, 10)},
            "log7_R1_n": {str(p): math.log(max(r1s[p], 1e-300), 7.0) / n for p in (2, 4, 6, 8, 10)},
            "gauss_ratio_M10": g10, "R10_over_M10": r10_frac,
        })
    return out


def run_part3_n4_fourier_cone_and_face_grad():
    print("\n--- PART 3: Highway B1 `#87`/`#89`/`#91` `N_4(b)` Fourier Cone, `mix1` (`c_2=0`) Share, & Face-Gradient `Delta_j N_4` (18 `m=1` Codes) ---", flush=True)
    with open(f"{OUT_BASE}/forge9b_circ7m_hypercube_discrepancy.json") as f:
        f9b = json.load(f)
    with open(f"{C7_BASE}/forge2_c5_quiet58_witnesses.json") as f:
        c5_w = json.load(f)
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f:
        c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f:
        q4_79 = json.load(f)

    # Reconstruct coordinates for the 12 library + 6 direct N_4-quiet codes (stored in f9b['direct_n4_quiet_forged']!)
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    def build_I5k(k, p0=False):
        res = []
        for idx in range(5 ** k):
            t = idx; ts = [0] * k
            for j in range(k - 1, -1, -1): ts[j] = t % 5; t //= 5
            if p0 and (sum(ts) % 5 != 0): continue
            c = []
            for j in range(k): c.extend(I5[ts[j]])
            res.append(c)
        return res

    def dec(ids, q, d):
        out = []
        for v in ids:
            t = int(v); c = [0] * d
            for j in range(d - 1, -1, -1): c[j] = t % q; t //= q
            out.append(c)
        return out

    # EF[5,3]_7
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1): grid5[:, j] = idx5 % 7; idx5 //= 7
    ef5 = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cw = grid5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
                    if int(np.sum(np.all(np.minimum(cw, 7 - cw) <= 1, axis=1))) == 1:
                        ef5 = cw.tolist(); break
                if ef5: break
            if ef5: break
        if ef5: break

    # Lin_C7_916_[7,4]_7
    H74 = np.array(c7_w["linear_codes"][0]["H"], dtype=np.int64) % 7
    grid7 = np.zeros((7 ** 7, 7), dtype=np.int64)
    idx7 = np.arange(7 ** 7, dtype=np.int64)
    for j in range(6, -1, -1): grid7[:, j] = idx7 % 7; idx7 //= 7
    lin74 = grid7[np.all((grid7 @ H74.T) % 7 == 0, axis=1)].tolist()

    codes = [
        ("I5_d2_M5 (opt)",        5, 2, build_I5k(1, False)),
        ("I5_pow2_d4_M25 (opt)",  5, 4, build_I5k(2, False)),
        ("C0_I5k_d4_M5 (5/8)",    5, 4, build_I5k(2, True)),
        ("C0_I5k_d6_M25 (5/8)",   5, 6, build_I5k(3, True)),
        ("C5_ILS_d4_M14 (5/8)",   5, 4, dec(c5_w["nonlinear_ils"][0]["code_ids"], 5, 4)),
        ("C5_ILS_d5_M29 (5/8)",   5, 5, dec(c5_w["nonlinear_ils"][1]["code_ids"], 5, 5)),
        ("C7_ILS_d3_M26 (9/16)",  7, 3, dec(c7_w["nonlinear_ils"][0]["code_ids"], 7, 3)),
        ("C7_C6cert_d4_M79",      7, 4, dec(q4_79["labels_base7"], 7, 4)),
        ("C7_ILS_d5_M227 (9/16)", 7, 5, dec(c7_w["nonlinear_ils"][2]["code_ids"], 7, 5)),
        ("C7_ILS_d6_M675 (9/16)", 7, 6, dec(c7_w["nonlinear_ils"][3]["code_ids"], 7, 6)),
        ("EF_5_3_7_astar (d=5)",  7, 5, ef5),
        ("Lin_C7_916_[7,4]_7",    7, 7, lin74),
    ]
    for r in f9b["direct_n4_quiet_forged"]:
        codes.append((r["name"], r["q"], r["d"], r["coords"]))

    print(
        f"  {'Code':24s} | q d |   M  (rate) | B4_cone^1/d | SC_cone^1/d | mix1(c2=0)% | E[dN4^2]/Var | max|dN4|/mn",
        flush=True,
    )
    print("  " + "-" * 116, flush=True)

    out = []
    for nm, q, d, coords_list in codes:
        M = len(coords_list)
        coords = np.array(coords_list, dtype=np.int64) % q
        ind = np.zeros((q,) * d, dtype=np.float64)
        ind[tuple(coords[:, j] for j in range(d))] = 1.0
        F_ind = np.fft.fftn(ind)
        nu_C = (np.abs(F_ind) ** 2) / float(M)  # Parseval: sum_xi nu_C(xi) = q^d, nu_C(0) = M!
        # Wait: in `#91` Item 3: nu_C(xi) = |hat{1}_C(xi)|^2 / |C|^2 * (7/4)^d? Check Parseval of N_4(b)!!
        # Var(N_4) / E[N_4]^2 = sum_{xi != 0} (|hat{B}_4(xi)|^2 / 16^d) * (|hat{1}_C(xi)|^2 / |C|^2)!
        # Let's check exact Parseval of Var(N_4):
        # N_4 = ind * box4 -> hat(N_4)(xi) = F_ind(xi) * hat(box4)(xi).
        # E[N_4^2] - E[N_4]^2 = (1 / q^{2d}) * sum_{xi != 0} |F_ind(xi)|^2 |hat(box4)(xi)|^2!
        # Since E[N_4] = M * (4/q)^d, we have:
        # Var(N_4) / E[N_4]^2 = sum_{xi != 0} (|hat(box4)(xi)|^2 / 4^{2d}) * (|F_ind(xi)|^2 / M^2)!
        # And `#91`'s cone sum with nu_C(xi) = |F_ind(xi)|^2 / M (normalized to sum = q^d) is:
        # sum_{xi != 0} (|hat(B4)(xi)|^2 / 16^d) * (|F_ind(xi)|^2 / M) = (M / (4/q)^d) * (Var(N_4) / E[N_4]^2) ... wait:
        # Check `#91`: E[N_4^2] = E[N_4] * ... <= max N_4 * E[N_4] => (1/7^d) sum_xi |F_ind|^2 (|B4|/4)^2 <= max_N4 * (M / 7^d) * ...
        # Wait: exact Parseval: (1/q^d) sum_{b} N_4(b)^2 = (1/q^{2d}) sum_xi |F_ind(xi)|^2 |hat(B4)(xi)|^2!
        # Divide BOTH sides by E[N_4] = M * (4/q)^d:
        # E[N_4^2] / E[N_4] = (4/q)^d * sum_xi (|hat(B4)(xi)|^2 / 16^d) * (|F_ind(xi)|^2 / M) <= max_b N_4(b)!
        # Wait: at xi = 0, (|F_ind(0)|^2 / M) * 1 = M, giving M * (4/q)^d = E[N_4]!
        # Subtracting xi = 0 gives:
        # sum_{xi != 0} (|hat(B4)(xi)|^2 / 16^d) * (|F_ind(xi)|^2 / M) = (Var(N_4) / E[N_4]) * (q/4)^d <= (max_N4 - E[N_4]) * (q/4)^d!
        # WAIT: if we divide by (|F_ind(0)|^2/M) = M, no, `#91` had nu_C(xi) = |F_ind(xi)|^2 / M^2 * (q^d/M)? Let's check exact normalized B4_cone:
        # Using nu_norm(xi) = |F_ind(xi)|^2 / M: sum_{xi != 0} w_B4(xi) * (|F_ind(xi)|^2 / (M * (q/4)^d)) = Var(N_4) / E[N_4]!
        # Let's compute exact `#91` rhs: at |C| = (7/(4a))^d, max_N4 <= (1/a)^d => (max_N4 - E[N_4]) / (4/q)^d -> wait: (1/a) * (4/7)... wait!
        # Check `(8/17)^n` in `#91`: (32/17) / 4 = 8/17!! YES!
        # Because (1/7^d) sum_{xi != 0} |hat(B4)(xi)/4|^2 * (|F_ind(xi)|^2 / M) = (Var(N_4)/E[N_4]) * (1/4)^d * 7^d / 7^d = (Var(N_4)/E[N_4]) / 4^d!!
        # CHECK: E[N_4^2] / E[N_4] = (1/(q^d * M * (4/q)^d)) * sum_xi |F_ind|^2 |B4|^2 / q^d = (1/q^d) * 4^d * sum_xi (|B4|/4)^2 * (|F_ind|^2 / (M * q^d))?
        # Wait: E[N_4^2] = (1/q^{2d}) sum_xi |F_ind|^2 |B4|^2. Divide by E[N_4] = M * 4^d / q^d:
        # E[N_4^2] / E[N_4] = (4^d / q^d) * sum_xi (|B4|/4)^2 * (|F_ind|^2 / M)!!
        # Wait: at xi = 0: (4^d / q^d) * 1 * M = E[N_4]! EXACT!!
        # So sum_{xi != 0} (|B4|/4)^2 * (|F_ind|^2 / (M * q^d)) = (Var(N_4) / E[N_4]) / 4^d <= (max_N4 / 4^d) = (32/17 / 4)^d = (8/17)^d!!
        # BINGO!! nu_C(xi) := |F_ind(xi)|^2 / (M * q^d) (which is a PROBABILITY DISTRIBUTION on Z_q^d: sum_xi nu_C(xi) = 1!!)!

        box_1d = np.zeros(q, dtype=np.float64)
        for t in range(-2, 2): box_1d[t % q] = 1.0
        fb4_1d = np.abs(np.fft.fft(box_1d)) ** 2 / 16.0  # [1, 0.3156, 0.0192, 0.0402, ...] on Z_7!
        w_B4 = fb4_1d
        for _ in range(d - 1): w_B4 = np.multiply.outer(w_B4, fb4_1d)

        ham_1d = np.ones(q, dtype=np.float64); ham_1d[0] = 2.0
        fsc_1d = np.abs(np.fft.fft(ham_1d)) ** 2 / float((q + 1) ** 2)  # [1, 1/64, ...] on Z_7!
        w_SC = fsc_1d
        for _ in range(d - 1): w_SC = np.multiply.outer(w_SC, fsc_1d)

        nu_prob = (np.abs(F_ind) ** 2) / (float(M) * float(q ** d))
        assert abs(float(np.sum(nu_prob)) - 1.0) < 1e-9

        # Exact `#91` Item 3 cones (strictly xi != 0):
        b4_terms = w_B4 * nu_prob
        b4_terms.ravel()[0] = 0.0
        b4_cone = float(np.sum(b4_terms))

        sc_terms = w_SC * nu_prob
        sc_terms.ravel()[0] = 0.0
        sc_cone = float(np.sum(sc_terms))

        # Exact mix1 (c_2 = 0) share of Var(N_4)! On Z_7, c_2=0 means NO coord in {2, 5}; on Z_5, no coord in {2, 3}!
        mix1_1d = np.ones(q, dtype=np.float64)
        mix1_1d[2] = 0.0; mix1_1d[q - 2] = 0.0
        mix1_mask = mix1_1d
        for _ in range(d - 1): mix1_mask = np.multiply.outer(mix1_mask, mix1_1d)
        mix1_share = float(np.sum(b4_terms * mix1_mask) / max(b4_cone, 1e-30))

        # Exact N_4(b) field and face-gradient Delta_j N_4(b) = N_4(b + e_j) - N_4(b) (averaged over all d coords)!
        f_b = np.fft.fft(box_1d)
        fb_nd = f_b
        for _ in range(d - 1): fb_nd = np.multiply.outer(fb_nd, f_b)
        N4 = np.rint(np.fft.ifftn(F_ind * fb_nd).real).astype(np.int64)
        var_N4 = float(np.var(N4))
        mean_N4 = float(np.mean(N4))
        # Check exact `#91` identity: b4_cone == (var_N4 / mean_N4) / 4^d? Wait:
        # sum_{xi != 0} (|B4|/4)^2 * |F_ind|^2 / (M * q^d) = (q^d / (M * 16^d)) * Var(N_4) = (Var(N_4) / E[N_4]) / 4^d!
        assert abs(b4_cone - (var_N4 / mean_N4) / (4.0 ** d)) < 1e-10

        grad_sq_sum = 0.0
        max_abs_grad = 0
        for ax in range(d):
            diff = np.roll(N4, -1, axis=ax) - N4
            grad_sq_sum += float(np.mean(diff.astype(np.float64) ** 2))
            max_abs_grad = max(max_abs_grad, int(np.max(np.abs(diff))))
        avg_grad_sq_over_var = (grad_sq_sum / d) / max(var_N4, 1e-30)

        print(
            f"  {nm:24s} | {q} {d} | {M:4d} ({M**(1.0/d):.3f}) | "
            f"{b4_cone**(1.0/d):.5f}     | {sc_cone**(1.0/d):.5f}     | {100*mix1_share:9.2f}% | "
            f"{avg_grad_sq_over_var:12.4f} | {max_abs_grad/mean_N4:10.4f}",
            flush=True,
        )
        out.append({
            "name": nm, "q": q, "d": d, "M": M, "rate": M ** (1.0 / d),
            "b4_cone_root": b4_cone ** (1.0 / d), "sc_cone_root": sc_cone ** (1.0 / d),
            "mix1_var_N4_share": mix1_share,
            "avg_face_grad_sq_over_var": avg_grad_sq_over_var,
            "max_abs_face_grad": max_abs_grad,
            "max_abs_face_grad_over_mean": max_abs_grad / mean_N4,
        })
    return out


def main():
    print("=== Stage 26 Cycle 9 — Beat-2 Live Stress-Test Forge (`#91` Thm C9-3/4/5 + `#87`/`#89` N_4 Cone & Face Gradients) ===\n", flush=True)
    p1 = run_part1_sparse_plus_lowrank()
    p2 = run_part2_corner_a2_higher_moments()
    p3 = run_part3_n4_fourier_cone_and_face_grad()

    out_path = f"{OUT_BASE}/forge9c_beat2_dual_and_frontier_stress.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "part1_thm_c9_3_and_v3_bosses": p1,
                "part2_corner_a2_moments_2k": p2,
                "part3_n4_fourier_cone_face_grad": p3,
            },
            f,
            indent=2,
        )
    print(f"\nExported Beat-2 stress-test results ({len(p1)} bosses, {len(p2)} A_2 codes, {len(p3)} N_4 codes) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
