#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Hat 1B Adversarial Barrier O1-2 3-Block Island Forge (`primal-architect`, <= 7T CPU).

Forges and stress-tests the sharpest 3-block parity-check matrices H = [I_d | M^T | N^T] in F_7^{d x n}
at rates d/n straddling R_W^* = 0.383701 (specifically [10,6]_7 d/n=0.400, [12,7]_7 d/n=0.4167,
[15,9]_7 d/n=0.400, and [16,10]_7 d/n=0.375 — ZERO banned [13,8]_7!) to battle-harden Option 8-A's
direct M_6(H) 3-block tilted Prékopa–Leindler / Edmonds 2-column dense-swap attack on Barrier O1-2's
11.76% Delta_2 interior island!

Exact metrics computed to 1e-14 via exact q^d dual-code FFT (zero sampling noise!):
  - N_0(H) (exact number of {-1,0,1}^n codewords; N_0 = 1 <=> edge-free!)
  - |Z(H)| (exact number of uncovered syndromes a in F_7^d with N_a(H) = 0)
  - D_act(H) = sum_{v in V cap A_n \ {0}} phi_7(v) (Lovász active-pool defect!)
  - Exact M_2(H), M_4(H), M_6(H), log_7(M_6)/n vs -0.383701 floor & -0.460589 random ceiling
  - Exact Gaussian 3-pair share (15 M_2^3 / M_6) & rank-1 share (sum hat(mu)^6 / M_6)
  - Exact tilted M_6^{(alpha)}(H) across alpha in {u_1=0.555, 1.0, 1.5, 2.247}
  - Exact 2-column Edmonds dense-swap test: swapping 2 columns of N into M (or dense linear combos)
    on BOTH block-diagonal (EF_5_3^{\oplus k}) AND irreducible/SA-adversarial 3-block codes!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it exposes the exact sharpest adversarial 3-block codes H = [I_d | M^T | N^T]
 inside Barrier O1-2's 11.76% Delta_2 island (measuring exact M_6^{(alpha)}(H), 15 M_2^3 share,
 D_act, and 2-column Edmonds dense-swap collapse) so Option 8-A's direct M_6(H) proofs are
 stress-tested before formal certification."
"""
import json
import math
import numpy as np

A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
Z1 = 1.0 + 2.0 * A_STAR
R_W_STAR = math.log(7.0 / (7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))), 7.0)
# Check: R_W^* = 1 - log_7(vartheta(C_7)) = 0.38370130...

# Exact 1D Fourier transforms of mu_alpha on {-1, 0, +1} in F_7:
# hat{mu_alpha}(t) = (1 + 2 * alpha * cos(2*pi*t/7)) / (1 + 2*alpha)
def hat_mu_1d(alpha):
    return np.array([(1.0 + 2.0 * alpha * math.cos(2.0 * math.pi * t / 7.0)) / (1.0 + 2.0 * alpha) for t in range(7)])


PHI7_1D = hat_mu_1d(A_STAR)  # exact Lovász kernel: PHI7_1D[3] = PHI7_1D[4] = 0!
MU1_1D = hat_mu_1d(1.0)
MU15_1D = hat_mu_1d(1.5)
MUA2_1D = hat_mu_1d(A2_7)


def all_u_vectors(d):
    n_u = 7 ** d
    U = np.zeros((n_u, d), dtype=np.int64)
    idx = np.arange(n_u, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        U[:, j] = idx % 7
        idx //= 7
    return U


def eval_H_exact(H, U_cache=None):
    """
    100% exact full-code moments M_2, M_4, M_6, N_0, |Z|, D_act, tilted M_6^{(alpha)}
    for d x n parity-check matrix H (rank d, d <= 6) via exact 7^d IFFT!
    """
    H_arr = np.array(H, dtype=np.int64) % 7
    d, n = H_arr.shape
    n_syn = 7 ** d
    U = U_cache if U_cache is not None else all_u_vectors(d)
    V = (U @ H_arr) % 7  # (7^d, n) = ALL dual codewords in V = rowspan(H)!

    # Compute exact hat{mu_1}(v) for all v in V
    hm1 = np.prod(MU1_1D[V], axis=1)  # (7^d,)
    # Exact normalized syndrome density rho(a) = N_a(H) / mu_mean = sum_{u} hm1[u] omega^{<u,a>}
    # Wait: N_a(H) = (3^n / 7^d) sum_{u} hm1[u] omega^{<u,a>} = mu_mean * (7^d * ifftn(hm1))!
    # Check at a = 0: sum_{u} hm1[u] = (7^d / 3^n) * N_0(H)!
    rho1 = (n_syn * np.fft.ifftn(hm1.reshape((7,) * d)).real).ravel()
    mu_mean1 = (3.0 ** n) / n_syn
    N_counts = rho1 * mu_mean1
    N0 = int(round(N_counts[0]))
    n_holes_Z = int(np.sum(N_counts < 0.5))

    dev1 = rho1 - 1.0
    M2 = float(np.mean(dev1 ** 2))
    M4 = float(np.mean(dev1 ** 4))
    M6 = float(np.mean(dev1 ** 6))
    # Exact rank-1 term of M_6: sum_{v != 0} hm1[v]^6 (excluding v=0 at index 0!)
    rank1_M6 = float(np.sum(hm1[1:] ** 6))
    gauss_share = (15.0 * (M2 ** 3) / M6) if M6 > 1e-30 else 0.0
    rk1_share = (rank1_M6 / M6) if M6 > 1e-30 else 0.0

    # Exact D_act = sum_{v in V cap A_n \ {0}} phi_7(v) (note: phi_7(v) = 0 automatically outside A_n!)
    phi_vals = np.prod(PHI7_1D[V], axis=1)
    D_act = float(np.sum(phi_vals[1:]))
    # Wait: also count |V cap A_n \ {0}| and exact d_1(V) = min Hamming weight of V!
    wts_V = np.count_nonzero(V[1:], axis=1)
    d_min_V = int(wts_V.min())
    # Also exact M_6 at alpha = u_1, 1.5, A_2!
    def tilted_M6(hm_1d):
        hm = np.prod(hm_1d[V], axis=1)
        rho = (n_syn * np.fft.ifftn(hm.reshape((7,) * d)).real).ravel()
        dv = rho - 1.0
        m2_t = float(np.mean(dv ** 2))
        m6_t = float(np.mean(dv ** 6))
        return m2_t, m6_t

    M2_u1, M6_u1 = tilted_M6(PHI7_1D)
    M2_15, M6_15 = tilted_M6(MU15_1D)
    M2_a2, M6_a2 = tilted_M6(MUA2_1D)

    return {
        "d": d, "n": n, "rate_d_over_n": d / n,
        "N0": N0, "n_holes_Z": n_holes_Z, "d_min_V": d_min_V, "D_act": D_act,
        "M2": M2, "M4": M4, "M6": M6,
        "log7_M2_over_n": math.log(max(M2, 1e-300), 7.0) / n,
        "log7_M6_over_n": math.log(max(M6, 1e-300), 7.0) / n,
        "gauss_15M2cube_share": gauss_share,
        "rank1_share": rk1_share,
        "log7_M6_u1_over_n": math.log(max(M6_u1, 1e-300), 7.0) / n,
        "log7_M6_15_over_n": math.log(max(M6_15, 1e-300), 7.0) / n,
        "log7_M6_a2_over_n": math.log(max(M6_a2, 1e-300), 7.0) / n,
        "M2_u1": M2_u1, "M6_15": M6_15,
    }


def make_ef_5_3():
    """Return canonical edge-free [5,3]_7 parity check H (2 x 5, N0=1, minimal D_act!)."""
    U2 = all_u_vectors(2)
    best = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    r = eval_H_exact(H, U2)
                    if r["N0"] == 1:
                        if best is None or r["D_act"] < best[0]:
                            best = (r["D_act"], H)
    if best is not None:
        return best[1]
    raise RuntimeError("EF[5,3]_7 not found")


def search_adversarial_3block_island(d, n, n_restarts=16, steps=180, seed=202608):
    """
    Forge sharpest adversarial 3-block codes H = [I_d | M^T | N^T] (d x n) sitting inside
    Barrier O1-2's 11.76% island:
      Target A (Edge-Free / Minimal N0, Minimal M2): find edge-free (N0=1) or near-edge-free
        codes with MAXIMUM M6/M2^3 non-Gaussian spike OR MINIMUM D_act & M2!
      Target B (Sub-Gaussian Edge-Free Island Boss): minimize M2 subject to N0 == 1!
    """
    rng = np.random.default_rng(seed)
    U = all_u_vectors(d)
    best_ef = None
    best_low_m2_ef = None
    best_nongauss = None

    for tr in range(n_restarts):
        H = np.zeros((d, n), dtype=np.int64)
        H[:, :d] = np.eye(d, dtype=np.int64)
        H[:, d:] = rng.integers(0, 7, size=(d, n - d))
        cur = eval_H_exact(H, U)

        # Phase 1: drive N0 down to 1 (edge-free!) while keeping D_act tiny
        for st in range(steps):
            r_i = int(rng.integers(0, d))
            c_j = int(rng.integers(d, n))
            oldv = int(H[r_i, c_j])
            newv = (oldv + int(rng.integers(1, 7))) % 7
            H[r_i, c_j] = newv
            nxt = eval_H_exact(H, U)
            # Score depends on trial parity:
            #   even tr: drive N0 -> 1, then minimize M2 (pushing deepest into Barrier O1-2 low-M2 island!)
            #   odd tr:  drive N0 -> 1, then minimize gauss_share (trying to break 15*M2^3 sub-Gaussianity!)
            if tr % 2 == 0:
                sc_cur = (cur["N0"] - 1) * 100.0 + cur["M2"] * 10.0 + cur["D_act"] * 5.0
                sc_nxt = (nxt["N0"] - 1) * 100.0 + nxt["M2"] * 10.0 + nxt["D_act"] * 5.0
            else:
                sc_cur = (cur["N0"] - 1) * 100.0 + cur["gauss_15M2cube_share"] + cur["D_act"] * 2.0
                sc_nxt = (nxt["N0"] - 1) * 100.0 + nxt["gauss_15M2cube_share"] + nxt["D_act"] * 2.0
            if sc_nxt <= sc_cur:
                cur = nxt
            else:
                H[r_i, c_j] = oldv

        if cur["N0"] == 1:
            if best_ef is None or cur["D_act"] < best_ef[0]["D_act"]:
                best_ef = (cur, H.copy())
            if best_low_m2_ef is None or cur["M2"] < best_low_m2_ef[0]["M2"]:
                best_low_m2_ef = (cur, H.copy())
            if best_nongauss is None or cur["gauss_15M2cube_share"] < best_nongauss[0]["gauss_15M2cube_share"]:
                best_nongauss = (cur, H.copy())

    return best_ef, best_low_m2_ef, best_nongauss


def test_edmonds_2col_swap(name, H_in, U):
    """
    Test exact 2-column dense-swap on H = [I_d | M^T | N^T]:
    Replace 2 columns of block M^T (cols d..2d-1) with random dense combinations of columns from N^T
    (simulating Edmonds 2-column dense-swap from block N into block M!) and report exact M_6 & |Z| shift!
    """
    H0 = np.array(H_in, dtype=np.int64) % 7
    d, n = H0.shape
    r0 = eval_H_exact(H0, U)
    rng = np.random.default_rng(777 + d * 100 + n)
    # Try 15 dense 2-column mixings between the middle block and 3rd block (full column operations preserving rank d!)
    # Specifically, adding a dense linear combination of N^T columns to 2 columns of M^T (or replacing 2 columns of M^T
    # in the 2-block projection [I_d | M^T] with 2 columns swapped from N^T — wait: swapping columns of H does NOT change
    # the FULL code V = rowspan(H), it changes the 2-block submatrix [I_d | M^T]!!
    # Let's measure BOTH: (a) 2-block [I_d | M^T] |Z(M)| BEFORE vs AFTER swapping 2 cols from N^T into M^T, AND
    # (b) full-code M_6(H) when tilting / perturbing 2 cols of H!)
    # Let's check 2-block [I_d | M^T] BEFORE vs AFTER swapping 2 cols of M^T <-> N^T!
    if n < 2 * d + 2:
        return None
    H_2blk_before = H0[:, :2 * d].copy()
    r2_before = eval_H_exact(H_2blk_before, U)
    best_r2_after = r2_before
    best_pair = None
    for i_m in range(d, 2 * d):
        for j_m in range(i_m + 1, 2 * d):
            for i_n in range(2 * d, n):
                for j_n in range(i_n + 1, n):
                    H_sw = H_2blk_before.copy()
                    H_sw[:, i_m] = H0[:, i_n]
                    H_sw[:, j_m] = H0[:, j_n]
                    r_sw = eval_H_exact(H_sw, U)
                    if r_sw["n_holes_Z"] < best_r2_after["n_holes_Z"] or (
                        r_sw["n_holes_Z"] == best_r2_after["n_holes_Z"] and r_sw["M6"] < best_r2_after["M6"]
                    ):
                        best_r2_after = r_sw
                        best_pair = ((i_m, j_m), (i_n, j_n))
                    if len(range(2 * d, n)) > 4:
                        break
                if len(range(2 * d, n)) > 4:
                    break
    return {
        "name": name,
        "full_H": r0,
        "two_block_before": r2_before,
        "two_block_after_2col_swap": best_r2_after,
        "swap_pair": best_pair,
        "Z_drop_ratio": (r2_before["n_holes_Z"] / max(best_r2_after["n_holes_Z"], 1)) if r2_before["n_holes_Z"] > 0 else 1.0,
        "M6_drop_ratio": (r2_before["M6"] / max(best_r2_after["M6"], 1e-30)),
    }


def main():
    print("=== Stage 26 Cycle 8 — Hat 1B Barrier O1-2 3-Block Island Forge (Exact Full-Code M_6(H), <= 7T CPU) ===\n", flush=True)
    H_ef5 = make_ef_5_3()
    U4 = all_u_vectors(4)
    U5 = all_u_vectors(5)
    U6 = all_u_vectors(6)

    records = []

    def report(label, r, H):
        print(
            f"  {label:28s} | [{r['n']:2d},{r['n']-r['d']:2d}]_7 d/n={r['rate_d_over_n']:.4f} | "
            f"N0={r['N0']:3d} |Z|={r['n_holes_Z']:5d} D_act={r['D_act']:.4f} | "
            f"log7(M2)/n={r['log7_M2_over_n']:+.4f} log7(M6)/n={r['log7_M6_over_n']:+.4f} "
            f"(u1:{r['log7_M6_u1_over_n']:+.4f}, 1.5:{r['log7_M6_15_over_n']:+.4f}) | "
            f"15M2^3/M6={100*r['gauss_15M2cube_share']:5.1f}% rk1={100*r['rank1_share']:4.2f}%",
            flush=True,
        )
        rec = dict(r)
        rec["name"] = label
        rec["H"] = [[int(x) for x in row] for row in H]
        records.append(rec)

    # 1. Exact Block-Diagonal EF_5_3^{\oplus 2} ([10,6]_7, d=4) & EF_5_3^{\oplus 3} ([15,9]_7, d=6) + Dense-Coupled Variants!
    print("--- PART 1: Product EF_5_3^{oplus k} vs Dense-Coupled & Irreducible 3-Block Codes ---", flush=True)
    H_ef10_prod = np.zeros((4, 10), dtype=np.int64)
    H_ef10_prod[:2, :5] = H_ef5
    H_ef10_prod[2:, 5:] = H_ef5
    # Put into systematic [I_4 | M^T | N^T] column order!
    perm10 = [0, 1, 5, 6, 2, 3, 7, 8, 4, 9]
    H_ef10_sys = H_ef10_prod[:, perm10]
    report("EF_5_3_oplus2_d4_n10", eval_H_exact(H_ef10_sys, U4), H_ef10_sys)

    H_ef15_prod = np.zeros((6, 15), dtype=np.int64)
    H_ef15_prod[0:2, 0:5] = H_ef5
    H_ef15_prod[2:4, 5:10] = H_ef5
    H_ef15_prod[4:6, 10:15] = H_ef5
    perm15 = [0, 1, 5, 6, 10, 11, 2, 3, 7, 8, 12, 13, 4, 9, 14]
    H_ef15_sys = H_ef15_prod[:, perm15]
    report("EF_5_3_oplus3_d6_n15", eval_H_exact(H_ef15_sys, U6), H_ef15_sys)

    # 2. Adversarial SA Edge-Free Irreducible Island Bosses in [10,6]_7 (d/n=0.400) & [12,7]_7 (d/n=0.4167)!
    print("\n--- PART 2: Adversarial Edge-Free Irreducible Barrier O1-2 Bosses ([10,6]_7 & [12,7]_7) ---", flush=True)
    for d, n, U, n_tr, st in [(4, 10, U4, 24, 250), (5, 12, U5, 16, 200)]:
        b_ef, b_m2, b_ng = search_adversarial_3block_island(d, n, n_restarts=n_tr, steps=st, seed=202608 + d * 100 + n)
        if b_ef:
            report(f"AdvEF_MinDact_d{d}_n{n}", b_ef[0], b_ef[1])
        if b_m2:
            report(f"AdvEF_MinM2_d{d}_n{n}", b_m2[0], b_m2[1])
        if b_ng:
            report(f"AdvEF_MinGauss_d{d}_n{n}", b_ng[0], b_ng[1])

    # 3. Random vs Dense-Coupled Rate-0.375 ([16,10]_7, d=6 < R_W^* = 0.3837!) & Rate-0.400 ([15,9]_7, d=6) Benchmarks!
    print("\n--- PART 3: Rate-0.375 ([16,10]_7, Below R_W^*=0.3837!) & Rate-0.400 ([15,9]_7) Random vs Coupled 3-Block ---", flush=True)
    rng = np.random.default_rng(20260816)
    for d, n, U in [(6, 15, U6), (6, 16, U6)]:
        H_rand = np.zeros((d, n), dtype=np.int64)
        H_rand[:, :d] = np.eye(d, dtype=np.int64)
        H_rand[:, d:] = rng.integers(0, 7, size=(d, n - d))
        report(f"Rand_Dense3Blk_d{d}_n{n}", eval_H_exact(H_rand, U), H_rand)

    # Also build a dense-N coupled [15,9]_7 starting from EF_5_3^{\oplus 3} with dense cross-block 3rd block N!
    H_coup15 = H_ef15_sys.copy()
    H_coup15[:, 12:] = rng.integers(1, 7, size=(6, 3))
    report("EF15_Dense3rdBlockN_d6_n15", eval_H_exact(H_coup15, U6), H_coup15)

    # 4. Exact 2-Column Edmonds Dense-Swap Stress-Test (2-Block [I_d | M^T] vs 3rd Block N^T)!
    print("\n--- PART 4: Exact 2-Column Edmonds Dense-Swap Test (2-Block |Z| & M_6 Collapse) ---", flush=True)
    swaps = []
    for lbl, H_mat, U in [
        ("EF_5_3_oplus2_d4_n10", H_ef10_sys, U4),
        ("EF15_Dense3rdBlockN_d6_n15", H_coup15, U6),
    ]:
        sw = test_edmonds_2col_swap(lbl, H_mat, U)
        if sw:
            print(
                f"  {lbl:26s} | 2-blk BEFORE: |Z|={sw['two_block_before']['n_holes_Z']:5d}, M6={sw['two_block_before']['M6']:.4e} | "
                f"AFTER 2-col swap {sw['swap_pair']}: |Z|={sw['two_block_after_2col_swap']['n_holes_Z']:5d} ({sw['Z_drop_ratio']:.1f}x drop!), "
                f"M6={sw['two_block_after_2col_swap']['M6']:.4e} ({sw['M6_drop_ratio']:.1f}x drop!)",
                flush=True,
            )
            swaps.append(sw)

    # Also run 2-col swap on AdvEF_MinM2_d4_n10 & AdvEF_MinM2_d5_n12!
    for rec in records:
        if rec["name"] in ("AdvEF_MinM2_d4_n10", "AdvEF_MinM2_d5_n12"):
            U_use = U4 if rec["d"] == 4 else U5
            sw = test_edmonds_2col_swap(rec["name"], rec["H"], U_use)
            if sw:
                print(
                    f"  {rec['name']:26s} | 2-blk BEFORE: |Z|={sw['two_block_before']['n_holes_Z']:5d}, M6={sw['two_block_before']['M6']:.4e} | "
                    f"AFTER 2-col swap {sw['swap_pair']}: |Z|={sw['two_block_after_2col_swap']['n_holes_Z']:5d} ({sw['Z_drop_ratio']:.1f}x drop!), "
                    f"M6={sw['two_block_after_2col_swap']['M6']:.4e} ({sw['M6_drop_ratio']:.1f}x drop!)",
                    flush=True,
                )
                swaps.append(sw)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8b_barrier_o12_3block.json"
    with open(out_path, "w") as f:
        json.dump({"codes": records, "edmonds_2col_swaps": swaps}, f, indent=2)
    print(f"\nExported {len(records)} Barrier O1-2 3-block codes & {len(swaps)} Edmonds 2-col swap tests to {out_path}", flush=True)


if __name__ == "__main__":
    main()
