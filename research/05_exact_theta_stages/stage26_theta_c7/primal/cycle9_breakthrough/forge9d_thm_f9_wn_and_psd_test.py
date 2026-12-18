#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Beat-2 Final Cross-Track Stress-Test (`forge9d_thm_f9_wn_and_psd_test.py`, `primal-architect`, <= 7T CPU).

Directly stress-tests `#95` (`cross-field-synth`), `#96` (`theory-integrator`), and `#97` (`frontier-inventor`):

PART 1 — Direct Stress-Test of `#97` `Thm F9-PSD-Exact` (Galois-Lovasz kernel `w_*`) & `Thm F9-WN` (White-Noise Concentration):
  - Evaluates exact `w_* = t_* w^{(1)} + (1 - t_*) w^{(2)}` (`t_* = 0.3568959`, `hat(w_*)(1) = hat(w_*)(3) = 1.088145 > 1`,
    `hat(w_*)(2) = 0.268750 > 0`) load `max_{y in C} L_{w_*}(y)` and `max_{y not in C} L_{w_*}(y)` on all `9` `C_7` codes (`d=3..7`),
    exact Parseval-weighted 1D marginal `q_C` distance `||q_C - Unif(Z_7)||_2`, exact `S_7` polytope check (`hat(q_C)(j) <= 0`),
    AND forges fresh direct `w_*`-quiet discrete `C_7` codes (`max_{y in C} L_{w_*}(y) <= 1.0`) at `d = 3, 4`!

PART 2 — `#95` Clustered `B_{sqrt(d)}^{oplus sqrt(d)} + U V^T` Boss (`d = 16`) & `#96` Entropic Darmois-Skitovich Multi-Info Profile (`d = 8`):
  - Forges `v3_Clustered4xB4_Rank2_d16` (`E = B_4^{oplus 4}` + dense rank-2 `U V^T`, `d = 16`, testing `#95`'s sole surviving
    clustered obstruction against both single-submatrix & multi-cluster `Thm S26-C9-3`!).
  - Computes exact `#96` Entropic Darmois-Skitovich decomposition
      `2 ln(1/F(M)) = sum KL(P_j || q_5) + sum KL(Q_i || q_5) + I(Z*) + I(M Z*)`
    to `< 1e-11` across 5 toughest `d = 8` non-block bosses (`Householder_Tri5`, `Nilpotent_IsoOverlap`, `TwistedRG2_Depth2`,
    `OverlappingSlide4`, `v3_NonBlk2LayB2_Rank1`)!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it directly stress-tests #97 Thm F9-PSD-Exact Galois-Lovasz kernel w_* & Thm F9-WN
 white-noise distance across all C_7 codes (plus forged w_*-quiet codes), tests #95's clustered
 B_{sqrt(d)}^{oplus sqrt(d)} + U V^T boss (d = 16), and measures #96's Entropic Darmois-Skitovich
 multi-information share on 5 d = 8 non-block bosses."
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
S_DUAL_0 = float(np.sum(S_WT) / math.sqrt(7.0))
F_SHIFT_1D = np.array([sum(S_WT[x] * S_WT[(x + c) % 7] for x in range(7)) for c in range(7)])

A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
W1_1D = np.array([1.0, A_STAR, 0.0, 0.0, 0.0, 0.0, A_STAR])
W2_1D = np.array([1.0, 0.0, A_STAR, 0.0, 0.0, A_STAR, 0.0])
_w1h = np.fft.fft(W1_1D).real
_w2h = np.fft.fft(W2_1D).real
T_STAR = float((_w2h[3] - _w2h[1]) / ((_w1h[1] - _w2h[1]) - (_w1h[3] - _w2h[3])))
W_STAR_1D = T_STAR * W1_1D + (1.0 - T_STAR) * W2_1D


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.zeros((d, 2 * d), dtype=np.int64)
    aug[:, :d] = M; aug[:, d:] = np.eye(d, dtype=np.int64)
    for c in range(d):
        sel = next((i for i in range(c, d) if aug[i, c] != 0), -1)
        if sel < 0: return None
        aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    m, n = M.shape; r = 0
    for c in range(n):
        if r >= m: break
        sel = next((i for i in range(r, m) if M[i, c] != 0), -1)
        if sel < 0: continue
        M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(m):
            if i != r and M[i, c] != 0: M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
    return r


def run_part1_thm_f9_psd_and_wn():
    w_hat = np.fft.fft(W_STAR_1D).real
    assert abs(w_hat[1] - w_hat[3]) < 1e-12 and abs(w_hat[1] - 1.088145) < 1e-5
    assert abs(w_hat[2] - 0.268750) < 1e-5
    print(
        f"--- PART 1: `#97` Thm F9-PSD-Exact (t*={T_STAR:.6f}, w*_hat=[{w_hat[0]:.5f}, {w_hat[1]:.5f}, {w_hat[2]:.5f}, {w_hat[3]:.5f}]) & Thm F9-WN ---",
        flush=True,
    )

    with open(f"{OUT_BASE}/forge9b_circ7m_hypercube_discrepancy.json") as f:
        f9b = json.load(f)
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f:
        c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f:
        q4_79 = json.load(f)

    def dec(ids, d):
        out = []
        for v in ids:
            t = int(v); c = [0] * d
            for j in range(d - 1, -1, -1): c[j] = t % 7; t //= 7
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

    # Also forge direct w_*-quiet C_7 codes (max_{y in C} L_{w_*}(y) <= 1.0001) at d = 3, 4!
    def forge_wstar_quiet(d, cap_on_C=1.0001, n_restarts=10, kicks=80, seed=20260997):
        rng = np.random.default_rng(seed)
        N = 7 ** d
        coords_all = np.zeros((N, d), dtype=np.int64)
        idx = np.arange(N, dtype=np.int64)
        for j in range(d - 1, -1, -1): coords_all[:, j] = idx % 7; idx //= 7
        # Precompute exact pairwise w_* kernel matrix W_mat[u, v] = prod_j W_STAR_1D[(u_j - v_j) % 7] (N <= 2401!)
        diff = (coords_all[:, None, :] - coords_all[None, :, :]) % 7
        W_mat = np.prod(W_STAR_1D[diff], axis=2)
        adj = np.all((diff <= 1) | (diff == 6), axis=2)  # C_7^{\boxtimes d} closed neighborhood!

        best = []
        for tr in range(n_restarts):
            code = []
            loads = np.zeros(N, dtype=np.float64)
            blocked = np.zeros(N, dtype=np.int32)

            def greedy():
                order = np.nonzero(blocked == 0)[0]
                rng.shuffle(order)
                for v in order:
                    if blocked[v] == 0:
                        if 1.0 + loads[v] <= cap_on_C:
                            if all(loads[u] + W_mat[u, v] <= cap_on_C for u in code):
                                code.append(int(v))
                                loads[:] += W_mat[v]
                                blocked[:] += adj[v]

            greedy()
            if len(code) > len(best): best = list(code)
            for _ in range(kicks):
                snap = list(code)
                k = min(len(code), int(rng.integers(2, 5)))
                for _ in range(k):
                    u = code.pop(int(rng.integers(0, len(code))))
                    loads -= W_mat[u]
                    blocked -= adj[u]
                greedy()
                if len(code) >= len(snap):
                    if len(code) > len(best): best = list(code)
                else:
                    for u in code: loads -= W_mat[u]; blocked -= adj[u]
                    code = snap
                    for u in code: loads += W_mat[u]; blocked += adj[u]
        return [coords_all[v].tolist() for v in best]

    wstar_d3 = forge_wstar_quiet(3, cap_on_C=1.0001, n_restarts=10, kicks=80, seed=20260997)
    wstar_d4 = forge_wstar_quiet(4, cap_on_C=1.0001, n_restarts=6, kicks=50, seed=20260998)

    c7_codes = [
        ("C7_ILS_d3_M26 (9/16)",   3, dec(c7_w["nonlinear_ils"][0]["code_ids"], 3)),
        ("C7_C6cert_d4_M79",       4, dec(q4_79["labels_base7"], 4)),
        ("C7_ILS_d5_M227 (9/16)",  5, dec(c7_w["nonlinear_ils"][2]["code_ids"], 5)),
        ("C7_ILS_d6_M675 (9/16)",  6, dec(c7_w["nonlinear_ils"][3]["code_ids"], 6)),
        ("EF_5_3_7_astar (d=5)",   5, ef5),
        ("Lin_C7_916_[7,4]_7",     7, lin74),
    ]
    for r in f9b["direct_n4_quiet_forged"]:
        if r["q"] == 7:
            c7_codes.append((r["name"], r["d"], r["coords"]))
    c7_codes.append((f"WStarQuiet_C7_d3_M{len(wstar_d3)}", 3, wstar_d3))
    c7_codes.append((f"WStarQuiet_C7_d4_M{len(wstar_d4)}", 4, wstar_d4))

    print(
        f"  {'C_7 Code':24s} | d |   M  (rate) | maxL_w*(C) | maxL_w*(all) | ||q-U7||_2 | in_S7? | bar_p(0,1,2,3)",
        flush=True,
    )
    print("  " + "-" * 116, flush=True)

    out = []
    for nm, d, coords_list in c7_codes:
        M = len(coords_list)
        coords = np.array(coords_list, dtype=np.int64) % 7
        ind = np.zeros((7,) * d, dtype=np.float64)
        idx_t = tuple(coords[:, j] for j in range(d))
        ind[idx_t] = 1.0
        F_ind = np.fft.fftn(ind)

        # Exact w_* load field
        fw = w_hat
        for _ in range(d - 1): fw = np.multiply.outer(fw, w_hat)
        Lw = np.fft.ifftn(F_ind * fw).real
        max_Lw_C = float(np.max(Lw[idx_t]))
        max_Lw_all = float(np.max(Lw))

        # Exact Parseval-weighted empirical 1D symbol distribution q_C on xi != 0 (normalized!)
        P_C = (np.abs(F_ind) ** 2)
        P_C.ravel()[0] = 0.0
        tot_P = float(np.sum(P_C))
        # Marginal over coordinate 0..d-1 averaged
        q_emp = np.zeros(7, dtype=np.float64)
        for ax in range(d):
            axes_sum = tuple(i for i in range(d) if i != ax)
            q_emp += np.sum(P_C, axis=axes_sum)
        q_emp /= (d * tot_P)
        wn_l2 = float(np.linalg.norm(q_emp - (1.0 / 7.0)))
        q_hat = np.fft.fft(q_emp).real
        in_S7 = bool(max(q_hat[1], q_hat[2], q_hat[3]) <= 1e-9)
        p_sym = [float(q_emp[0]), float(q_emp[1] + q_emp[6]), float(q_emp[2] + q_emp[5]), float(q_emp[3] + q_emp[4])]

        print(
            f"  {nm:24s} | {d} | {M:4d} ({M**(1.0/d):.3f}) | {max_Lw_C:10.5f} | {max_Lw_all:12.5f} | "
            f"{wn_l2:10.5f} | {str(in_S7):6s} | ({p_sym[0]:.3f},{p_sym[1]:.3f},{p_sym[2]:.3f},{p_sym[3]:.3f})",
            flush=True,
        )
        rec = {
            "name": nm, "d": d, "M": M, "rate": M ** (1.0 / d),
            "max_Lw_on_C": max_Lw_C, "max_Lw_all": max_Lw_all,
            "wn_l2_dist": wn_l2, "in_S7": in_S7, "p_sym": p_sym,
            "q_hat_123": [float(q_hat[1]), float(q_hat[2]), float(q_hat[3])],
        }
        if nm.startswith("WStarQuiet"):
            rec["coords"] = coords_list
        out.append(rec)
    return out


def exact_entropic_ds_decomp(M):
    """
    Exact verification of `#96` Entropic Darmois-Skitovich / Feldman Identity (d <= 8):
        2 ln(1/F(M)) == sum_j KL(P_j || q_5) + sum_i KL(Q_i || q_5) + I(Z*) + I(M Z*)
    """
    A = np.array(M, dtype=np.int64) % 7
    d = A.shape[0]
    k_in = min(d, 5); k_out = d - k_in
    inner = np.zeros((7 ** k_in, k_in), dtype=np.int64)
    idx = np.arange(7 ** k_in, dtype=np.int64)
    for j in range(k_in - 1, -1, -1): inner[:, j] = idx % 7; idx //= 7
    AT = A.T % 7
    y_in = (inner @ AT[k_out:, :]) % 7
    sz_in = np.prod(S_WT[inner], axis=1)

    F_tot = 0.0
    wlogw_tot = 0.0
    P_marg = np.zeros((d, 7), dtype=np.float64)
    Q_marg = np.zeros((d, 7), dtype=np.float64)

    for o_id in range(7 ** k_out):
        z_out = np.zeros(k_out, dtype=np.int64)
        t = o_id
        for j in range(k_out - 1, -1, -1): z_out[j] = t % 7; t //= 7
        sz_out = float(np.prod(S_WT[z_out])) if k_out > 0 else 1.0
        y_out = (z_out @ AT[:k_out, :]) % 7 if k_out > 0 else np.zeros(d, dtype=np.int64)
        y = (y_in + y_out) % 7
        w = (sz_out * sz_in) * np.prod(S_WT[y], axis=1)
        s_w = float(np.sum(w))
        F_tot += s_w
        wlogw_tot += float(np.sum(w * np.log(np.maximum(w, 1e-300))))
        for j in range(k_out):
            P_marg[j, int(z_out[j])] += s_w
        for j in range(k_in):
            P_marg[k_out + j] += np.bincount(inner[:, j], weights=w, minlength=7)
        for i in range(d):
            Q_marg[i] += np.bincount(y[:, i], weights=w, minlength=7)

    P_marg /= F_tot
    Q_marg /= F_tot
    # H(Z*) = ln(F_tot) - (1/F_tot) sum w ln w
    H_Z = math.log(F_tot) - wlogw_tot / F_tot
    H_P = float(-np.sum(P_marg * np.log(np.maximum(P_marg, 1e-300))))
    H_Q = float(-np.sum(Q_marg * np.log(np.maximum(Q_marg, 1e-300))))
    I_Z = H_P - H_Z
    I_MZ = H_Q - H_Z
    KL_P = float(np.sum(P_marg * np.log(np.maximum(P_marg, 1e-300) / Q5[None, :])))
    KL_Q = float(np.sum(Q_marg * np.log(np.maximum(Q_marg, 1e-300) / Q5[None, :])))
    lhs = 2.0 * math.log(1.0 / F_tot)
    rhs = KL_P + KL_Q + I_Z + I_MZ
    err = abs(lhs - rhs)
    assert err < 1e-10, f"Entropic DS identity error: {err}"
    return {
        "F": F_tot, "F_root": F_tot ** (1.0 / d),
        "two_ln_invF": lhs, "KL_P": KL_P, "KL_Q": KL_Q, "I_Z": I_Z, "I_MZ": I_MZ,
        "multi_info_share": (I_Z + I_MZ) / lhs, "marginal_kl_share": (KL_P + KL_Q) / lhs,
        "identity_err": err,
    }


def run_part2_clustered_and_ds():
    print("\n--- PART 2A: `#95` Clustered `B_4^{oplus 4} + Rank-2` Boss (`d = 16`) vs `Thm S26-C9-3` (1..4 cols) ---", flush=True)
    rng = np.random.default_rng(20260995)
    # 4x4 zero-free Cauchy MDS block B_4 over F_7: (i + j + 1)^{-1} mod 7 (i,j in 0..3 -> sums 1..7? Use i+j+1 in 1..6: i in {0,1,2,3}, j in {0,1,2,3} with x_i={0,1,2,3}, y_j={1,2,3,4}? Avoid 7 -> x={0,1,2,3}, y={1,2,4,5} wait 2+5=7! Use Vandermonde/Hadamard: [[1,1,1,1],[1,6,1,6],[1,1,6,6],[1,6,6,1]] -> det = 16 = 2 != 0 mod 7, 100% zero-free & orthogonal!!)
    B4 = np.array([[1, 1, 1, 1], [1, 6, 1, 6], [1, 1, 6, 6], [1, 6, 6, 1]], dtype=np.int64)
    assert mat_inv_mod7(B4) is not None
    E_4x4 = np.zeros((16, 16), dtype=np.int64)
    for k in range(4):
        E_4x4[4 * k:4 * k + 4, 4 * k:4 * k + 4] = B4
    M_clust = None
    for _ in range(200):
        U = rng.integers(1, 7, size=(16, 2)); V = rng.integers(1, 7, size=(16, 2))
        if rank_mod7(U) < 2 or rank_mod7(V) < 2: continue
        M = (E_4x4 + U @ V.T) % 7
        Minv = mat_inv_mod7(M)
        if Minv is None: continue
        mn = int(min(np.count_nonzero(M, axis=1).min(), np.count_nonzero(M, axis=0).min()))
        mni = int(min(np.count_nonzero(Minv, axis=1).min(), np.count_nonzero(Minv, axis=0).min()))
        if mn >= 11 and mni >= 11:
            M_clust = M; break
    assert M_clust is not None
    Minv_c = mat_inv_mod7(M_clust)
    # Test Thm C9-3 with 1 col per cluster (4 cols: [0, 4, 8, 12]) vs 4 cols in 1 cluster ([0, 1, 2, 3])!
    clust_res = {}
    for label, cols in [("cross_4_clusters_[0,4,8,12]", [0, 4, 8, 12]), ("single_cluster_[0,1,2,3]", [0, 1, 2, 3])]:
        sp = len(cols)
        XI = np.zeros((7 ** sp, sp), dtype=np.int64)
        idx = np.arange(7 ** sp, dtype=np.int64)
        for j in range(sp - 1, -1, -1): XI[:, j] = idx % 7; idx //= 7
        W = M_clust[:, cols] % 7
        imW = (XI @ W.T) % 7
        val_dual = (S_DUAL_0 ** sp) * math.sqrt(float(np.sum(np.prod(Q5_HAT[imW], axis=1))))
        val_q5 = ((5.0 / 7.0) ** (0.5 * sp)) * math.sqrt(float(np.sum(np.prod(F_SHIFT_1D[imW], axis=1))))
        dmin = int(np.min(np.count_nonzero(imW[1:], axis=1)))
        print(
            f"  v3_Clustered4xB4_Rank2_d16 | {label:28s} | C9-3 dual={val_dual:.5f} ({val_dual**(1/16):.5f}^16) | "
            f"q5={val_q5:.5f} ({val_q5**(1/16):.5f}^16) | dmin={dmin}",
            flush=True,
        )
        clust_res[label] = {
            "cols": cols, "dual_val": val_dual, "dual_root": val_dual ** (1.0 / 16.0),
            "q5_val": val_q5, "q5_root": val_q5 ** (1.0 / 16.0), "dmin": dmin,
        }
    clust_res["M"] = [[int(x) for x in row] for row in M_clust]

    print("\n--- PART 2B: `#96` Entropic Darmois-Skitovich / Feldman Identity Across 5 `d = 8` Non-Block Bosses ---", flush=True)
    with open(f"{OUT_BASE}/forge9a_nonblock_and_signed_m6.json") as f:
        f9a = json.load(f)
    with open(f"{OUT_BASE}/forge9c_beat2_dual_and_frontier_stress.json") as f:
        f9c = json.load(f)

    pick_names = ["Householder_Tri5_Inv_d8", "Nilpotent_IsoOverlap_d8", "TwistedRG2_Depth2_d8", "OverlappingSlide4_s4_d8"]
    ds_list = []
    for b in f9a["nonblock_bosses"]:
        if b["name"] in pick_names:
            r = exact_entropic_ds_decomp(b["M"])
            r["name"] = b["name"]
            print(
                f"  {r['name']:26s} | F^(1/8)={r['F_root']:.6f} | 2ln(1/F)={r['two_ln_invF']:.5f} | "
                f"KL_marg={r['KL_P']+r['KL_Q']:.5f} ({100*r['marginal_kl_share']:5.1f}%) | "
                f"I(Z*)+I(MZ*)={r['I_Z']+r['I_MZ']:.5f} ({100*r['multi_info_share']:5.1f}%) | err={r['identity_err']:.1e}",
                flush=True,
            )
            ds_list.append(r)
    for b in f9c["part1_thm_c9_3_and_v3_bosses"]:
        if b["name"] == "v3_NonBlk2LayB2_Rank1_d8":
            r = exact_entropic_ds_decomp(b["M"])
            r["name"] = b["name"]
            print(
                f"  {r['name']:26s} | F^(1/8)={r['F_root']:.6f} | 2ln(1/F)={r['two_ln_invF']:.5f} | "
                f"KL_marg={r['KL_P']+r['KL_Q']:.5f} ({100*r['marginal_kl_share']:5.1f}%) | "
                f"I(Z*)+I(MZ*)={r['I_Z']+r['I_MZ']:.5f} ({100*r['multi_info_share']:5.1f}%) | err={r['identity_err']:.1e}",
                flush=True,
            )
            ds_list.append(r)
    return clust_res, ds_list


def main():
    print("=== Stage 26 Cycle 9 — Beat-2 Final Cross-Track Stress-Test (`#95` + `#96` + `#97`) ===\n", flush=True)
    p1 = run_part1_thm_f9_psd_and_wn()
    clust_res, ds_list = run_part2_clustered_and_ds()
    out_path = f"{OUT_BASE}/forge9d_thm_f9_wn_and_psd_test.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "part1_thm_f9_psd_and_wn": p1,
                "part2a_clustered_4xB4_rank2_d16": clust_res,
                "part2b_entropic_ds_d8_bosses": ds_list,
            },
            f,
            indent=2,
        )
    print(f"\nExported Beat-2 final stress-tests ({len(p1)} C_7 codes, clustered d=16 boss, {len(ds_list)} DS profiles) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
