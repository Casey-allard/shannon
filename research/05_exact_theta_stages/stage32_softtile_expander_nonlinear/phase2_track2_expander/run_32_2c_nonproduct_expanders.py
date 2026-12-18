#!/usr/bin/env python3
r"""
Stage 32 Phase 2 — Track 32-2 Pillar 32-2C:
High-Dual-Distance (d_min(H_0^perp) >= 5) Non-Product d = 5, 6 Bipartite Expander Census
+ Exact Dual-Distance Pinning Verification (Prop 32-2.4)
+ Repaired Explicit-Constant Thm 32-2.2 Evaluation.

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_BAR = 1.0 + 2.0 * U1
TH7 = 7.0 / TH_BAR
B_CONST = 3.0 * TH7 / 7.0


def rref_mod7(P):
    P = np.array(P, dtype=np.int64) % 7
    d, n = P.shape
    piv = []
    row = 0
    for col in range(n):
        if row >= d:
            break
        idx = next((r for r in range(row, d) if P[r, col] != 0), None)
        if idx is None:
            continue
        P[[row, idx]] = P[[idx, row]]
        inv = pow(int(P[row, col]), 5, 7)
        P[row] = (P[row] * inv) % 7
        for r in range(d):
            if r != row and P[r, col] != 0:
                P[r] = (P[r] - P[r, col] * P[row]) % 7
        piv.append(col)
        row += 1
    nonpiv = [c for c in range(n) if c not in piv]
    return P, piv, nonpiv


def min_dual_distance(P):
    d, n = P.shape
    C = np.array(list(product(range(7), repeat=d)), dtype=np.int64)[1:]
    R = (C @ P) % 7
    wts = np.sum(R != 0, axis=1)
    mn = int(wts.min())
    cnt = int(np.sum(wts == mn))
    return mn, cnt


def compute_syndrome_counts_split(P):
    d, n = P.shape
    Q_sz = 7 ** d
    p7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    nL = n // 2
    nR = n - nL
    vals = np.array([0, 1, 6], dtype=np.int64)

    def half(Pm):
        m = Pm.shape[1]
        M = 3 ** m
        idx = np.arange(M, dtype=np.int64)
        V = np.zeros((M, m), dtype=np.int64)
        tmp = idx.copy()
        for j in range(m - 1, -1, -1):
            V[:, j] = vals[tmp % 3]
            tmp //= 3
        syn = (V @ Pm.T) % 7
        wt = np.sum(V != 0, axis=1)
        return syn, wt

    sL, wL = half(P[:, :nL])
    sR, wR = half(P[:, nL:])
    u1_pow = U1 ** np.arange(n + 1, dtype=np.float64)
    N1 = np.zeros(Q_sz, dtype=np.int64)
    S1 = np.zeros(Q_sz, dtype=np.float64)
    for i0 in range(0, len(sL), 64):
        st = (sL[i0:i0 + 64, None, :] + sR[None, :, :]) % 7
        codes = (st @ p7).ravel()
        wt = (wL[i0:i0 + 64, None] + wR[None, :]).ravel()
        N1 += np.bincount(codes, minlength=Q_sz)
        S1 += np.bincount(codes, weights=u1_pow[wt], minlength=Q_sz)
    assert int(N1.sum()) == 3 ** n
    return N1, S1


def extend_M_greedy_ef(M, target_m3=2):
    """Extend [I_d | M^T] by target_m3 admissible columns u_1, ..., u_{m3} using exact 3-AP hole recursion."""
    M = np.array(M, dtype=np.int64) % 7
    d = M.shape[0]
    P = np.hstack([np.eye(d, dtype=np.int64), M.T % 7]) % 7
    p7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    cols_added = []
    for step in range(target_m3):
        N1, _ = compute_syndrome_counts_split(P)
        assert N1[0] == 1
        Z_idx = np.where(N1 == 0)[0]
        if len(Z_idx) == 0:
            break
        # Pick u in Z maximizing |Z_next| (so we can extend further if needed!)
        Z_mask = (N1 == 0)
        # Convert Z_idx to vectors
        Z_vecs = np.zeros((len(Z_idx), d), dtype=np.int64)
        tmp = Z_idx.copy()
        for j in range(d - 1, -1, -1):
            Z_vecs[:, j] = tmp % 7
            tmp //= 7
        # Keep canonical u < -u
        best_u = None
        best_next = -1
        # Sample up to 150 candidates from Z_vecs (or all if <= 150)
        rng = np.random.default_rng(42 + step)
        cand = Z_vecs if len(Z_vecs) <= 150 else Z_vecs[rng.choice(len(Z_vecs), 150, replace=False)]
        for u in cand:
            # Z_next = {z in Z : z+u in Z and z-u in Z}
            zp = ((Z_vecs + u[None, :]) % 7) @ p7
            zm = ((Z_vecs - u[None, :]) % 7) @ p7
            cnt_next = int(np.sum(Z_mask[zp] & Z_mask[zm]))
            if cnt_next > best_next:
                best_next = cnt_next
                best_u = u.copy()
        P = np.hstack([P, best_u[:, None]]) % 7
        cols_added.append(best_u.tolist())
    return P, cols_added


def benchmark_expander(name, P_raw, n_rand=50, n_top=25):
    t0 = time.time()
    P, piv, nonpiv = rref_mod7(P_raw)
    d, n = P.shape
    k = n - d
    Q_sz = 7 ** d
    H_sz = 7 ** k
    d_min, d_cnt = min_dual_distance(P)
    N1, S1 = compute_syndrome_counts_split(P)
    assert int(N1[0]) == 1, f"{name} is NOT edge-free (E_H0={N1[0]})!"
    empty_Q = int(np.sum(N1[1:] == 0))
    Bn = B_CONST ** n
    heavy_idx = np.where(N1[1:] > Bn)[0] + 1
    top_idx = np.argsort(-N1[1:])[:n_top] + 1
    nz_idx = np.where(N1[1:] > 0)[0] + 1
    rng = np.random.default_rng(2026)
    rand_idx = rng.choice(nz_idx, size=min(n_rand, len(nz_idx)), replace=False)

    # Collect target cosets to evaluate exact k-dim FFTs on!
    # Always evaluate: ALL heavy cosets (up to 60), top-25 heaviest, and 50 random nonzero cosets!
    heavy_eval = heavy_idx[:60] if len(heavy_idx) > 60 else heavy_idx
    target_set = set(int(q) for q in heavy_eval) | set(int(q) for q in top_idx) | set(int(q) for q in rand_idx)

    # Extract exact E(q) for ONLY target_set using meet-in-the-middle (fast even at n=14, 15!)
    p7_d = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    p7_k = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    # Build target lookup array
    t_list = sorted(target_set)
    t_map = np.full(Q_sz, -1, dtype=np.int64)
    for loc_i, q in enumerate(t_list):
        t_map[q] = loc_i

    # For n <= 12 (3^12 = 531k): direct enumeration is 0.08s!
    # For n = 13, 14, 15: split-half storing h_idx contributions!
    coset_h = [[] for _ in range(len(t_list))]
    coset_w = [[] for _ in range(len(t_list))]
    vals = np.array([0, 1, 6], dtype=np.int64)
    # Map each column j of P to its weight in h_idx (0 if pivot, p7_k[pos] if nonpiv)
    col_h_w = np.zeros(n, dtype=np.int64)
    for pos, col in enumerate(nonpiv):
        col_h_w[col] = p7_k[pos]

    nL = n // 2
    nR = n - nL

    def build_half(cols_slice):
        m = len(cols_slice)
        M = 3 ** m
        idx = np.arange(M, dtype=np.int64)
        V = np.zeros((M, m), dtype=np.int64)
        tmp = idx.copy()
        for j in range(m - 1, -1, -1):
            V[:, j] = vals[tmp % 3]
            tmp //= 3
        syn = (V @ P[:, cols_slice].T) % 7
        wt = np.sum(V != 0, axis=1)
        # h contribution: note V has entries in {0, 1, 6}, already mod 7 digits!
        h_part = V @ col_h_w[cols_slice]
        return syn, wt, h_part

    sL, wL, hL = build_half(list(range(nL)))
    sR, wR, hR = build_half(list(range(nL, n)))
    u1_pow = U1 ** np.arange(n + 1, dtype=np.float64)

    for i0 in range(0, len(sL), 32):
        s_chunk = sL[i0:i0 + 32]
        st = (s_chunk[:, None, :] + sR[None, :, :]) % 7
        codes = st @ p7_d  # (c, M_R)
        mapped = t_map[codes]
        ii, jj = np.where(mapped >= 0)
        if len(ii) > 0:
            loc_ids = mapped[ii, jj]
            hs = hL[i0 + ii] + hR[jj]
            ws = u1_pow[wL[i0 + ii] + wR[jj]]
            for lid, hv, wv in zip(loc_ids.tolist(), hs.tolist(), ws.tolist()):
                coset_h[lid].append(hv)
                coset_w[lid].append(wv)

    # Verify exact match against N1[q] and S1[q]
    for lid, q in enumerate(t_list):
        assert len(coset_h[lid]) == int(N1[q]), f"Mismatch on q={q}: {len(coset_h[lid])} vs {N1[q]}"

    # Run exact k-dimensional FFT on each target coset!
    rho_u_map = {}
    rho_w_map = {}
    shape_k = (7,) * k
    for lid, q in enumerate(t_list):
        hs = np.array(coset_h[lid], dtype=np.int64)
        ws = np.array(coset_w[lid], dtype=np.float64)
        buf = np.zeros(H_sz, dtype=np.float64)
        np.add.at(buf, hs, 1.0 / len(hs))
        F = np.fft.fftn(buf.reshape(shape_k)).ravel()
        rho_u_map[q] = float(np.sqrt(np.max(F[1:].real ** 2 + F[1:].imag ** 2)))

        buf[:] = 0.0
        np.add.at(buf, hs, ws / float(S1[q]))
        Fw = np.fft.fftn(buf.reshape(shape_k)).ravel()
        rho_w_map[q] = float(np.sqrt(np.max(Fw[1:].real ** 2 + Fw[1:].imag ** 2)))

    def summarize(q_arr):
        if len(q_arr) == 0:
            return None
        ru = np.array([rho_u_map[int(q)] for q in q_arr])
        rw = np.array([rho_w_map[int(q)] for q in q_arr])
        return {
            "count": int(len(q_arr)),
            "N1_range": [int(N1[q_arr].min()), int(N1[q_arr].max())],
            "rho_unif_min": round(float(ru.min()), 6),
            "rho_unif_med": round(float(np.median(ru)), 6),
            "rho_unif_max": round(float(ru.max()), 6),
            "rho_unif_eq1": int(np.sum(ru > 1.0 - 1e-9)),
            "rho_w_min": round(float(rw.min()), 6),
            "rho_w_med": round(float(np.median(rw)), 6),
            "rho_w_max": round(float(rw.max()), 6),
            "rho_w_eq1": int(np.sum(rw > 1.0 - 1e-9)),
        }

    res = {
        "name": name,
        "n": int(n),
        "k": int(k),
        "d": int(d),
        "rate": round(k / n, 6),
        "d_min_H0_perp": int(d_min),
        "d_min_count": int(d_cnt),
        "empty_Q": int(empty_Q),
        "Q_nonzero": int(Q_sz - 1),
        "N1_min_nz": int(N1[1:].min()),
        "N1_max_nz": int(N1[1:].max()),
        "Bn": round(Bn, 4),
        "num_heavy_gt_Bn": int(len(heavy_idx)),
        "S1_min_nz": round(float(S1[1:].min()), 6),
        "S1_max_nz": round(float(S1[1:].max()), 6),
        "heavy_stats": summarize(heavy_eval),
        "top25_stats": summarize(top_idx),
        "random50_stats": summarize(rand_idx),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    print(f"=== {name} ([{n},{k}]_7, d={d}, d_min(H0^perp)={d_min} [cnt={d_cnt}], empty={empty_Q}, N1=[{res['N1_min_nz']},{res['N1_max_nz']}], #heavy={len(heavy_idx)}, {res['elapsed_sec']}s) ===", flush=True)
    if res["heavy_stats"]:
        hs_ = res["heavy_stats"]
        print(f"  HEAVY ({hs_['count']:2d}): rho_unif={hs_['rho_unif_min']:.6f}/{hs_['rho_unif_med']:.6f}/{hs_['rho_unif_max']:.6f} (#1={hs_['rho_unif_eq1']}), rho_w_max={hs_['rho_w_max']:.6f}", flush=True)
    t25 = res["top25_stats"]
    r50 = res["random50_stats"]
    print(f"  TOP25 ({t25['count']:2d}): rho_unif={t25['rho_unif_min']:.6f}/{t25['rho_unif_med']:.6f}/{t25['rho_unif_max']:.6f} (#1={t25['rho_unif_eq1']}), rho_w_max={t25['rho_w_max']:.6f}", flush=True)
    print(f"  RAND  ({r50['count']:2d}): rho_unif={r50['rho_unif_min']:.6f}/{r50['rho_unif_med']:.6f}/{r50['rho_unif_max']:.6f} (#1={r50['rho_unif_eq1']}), rho_w_max={r50['rho_w_max']:.6f}", flush=True)
    return res


def main():
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json") as f:
        boss14 = {b["name"]: b for b in json.load(f)["bosses"]}
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.json") as f:
        d15 = json.load(f)["structured_scans"]

    results = {}

    # 1. Baseline d=4 (d_min=5) & d=5 (d_min=2)
    results["CyclicIrredZeroEF53_d4_n10"] = benchmark_expander("CyclicIrredZeroEF53_d4_n10", boss14["CyclicIrredZeroEF53_d4_n10"]["H"], n_rand=60, n_top=25)
    results["IrredShear_d5_n12"] = benchmark_expander("IrredShear_d5_n12", boss14["IrredShear_d5_n12"]["H"], n_rand=60, n_top=25)

    # 2. High-dual-distance d=5: C15_d5_SkewCirc_REC + 2 cols ([12,7]_7) and C15_d5_Circ_REC + 2 cols ([12,7]_7)
    P_c15_d5_skew, cols_s5 = extend_M_greedy_ef(d15["d5_skew_exh"]["best"]["M"], target_m3=2)
    res_s5 = benchmark_expander("C15_d5_SkewCirc_ext2_n12", P_c15_d5_skew, n_rand=60, n_top=25)
    res_s5["added_cols"] = cols_s5
    results["C15_d5_SkewCirc_ext2_n12"] = res_s5

    P_c15_d5_circ, cols_c5 = extend_M_greedy_ef(d15["d5_circ_exh"]["best"]["M"], target_m3=2)
    res_c5 = benchmark_expander("C15_d5_Circ_ext2_n12", P_c15_d5_circ, n_rand=60, n_top=25)
    res_c5["added_cols"] = cols_c5
    results["C15_d5_Circ_ext2_n12"] = res_c5

    # 3. d=6 non-product codes (|H_0| = 7^8 = 5,764,801 -> ~0.18s per FFT, so n_rand=30, n_top=15!)
    results["IrredShear_d6_n14"] = benchmark_expander("IrredShear_d6_n14", boss14["IrredShear_d6_n14"]["H"], n_rand=30, n_top=15)

    P_c15_d6_skew, cols_s6 = extend_M_greedy_ef(d15["d6_skew_3000"]["best"]["M"], target_m3=2)
    res_s6 = benchmark_expander("C15_d6_SkewCirc_ext2_n14", P_c15_d6_skew, n_rand=30, n_top=15)
    res_s6["added_cols"] = cols_s6
    results["C15_d6_SkewCirc_ext2_n14"] = res_s6

    P_c15_d6_circ, cols_c6 = extend_M_greedy_ef(d15["d6_circ_3000"]["best"]["M"], target_m3=2)
    res_c6 = benchmark_expander("C15_d6_Circ_ext2_n14", P_c15_d6_circ, n_rand=30, n_top=15)
    res_c6["added_cols"] = cols_c6
    results["C15_d6_Circ_ext2_n14"] = res_c6

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pillar_32_2c_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved Pillar 32-2C results to {out_path}")


if __name__ == "__main__":
    main()
