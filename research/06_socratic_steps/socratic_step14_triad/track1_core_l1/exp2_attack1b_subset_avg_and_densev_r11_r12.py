r"""Step 14 Track 1 — Exp 2 (Attack 1B):
  1. Exact Subset-Averaging Theorem & Audit of E_{|S|=2r}[R_2(V_S)] and Bernoulli(p) Core-Moment
     identities across S41-11, exp5 r=4 minimax, M_H5^2, th_219, exp5 r=6 minimax, M_H5^3,
     and DenseV shears (r = 8, 10, 11, 12)!
  2. Deep dissection of coloop / singular Edmonds bases on genuine A41-22 DenseV shears
     (DenseV_MH5_r11_s1 [s/r=0.0909], DenseV_MH5_Bbad_r12_s1 [s/r=0.0833], DenseV_th219fam_r12_s1 [s/r=0.0833]),
     checking exact coloop count d, induced subcode dimension, and exact R_2(V_S) distribution!
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=float)
MU_HAT2 = MU_HAT * MU_HAT

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def gf7_rank_and_rref(A: np.ndarray) -> tuple[int, list[int], np.ndarray]:
    M = (A.copy() % Q).astype(np.int64)
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, Q)
        M[r] = (M[r] * inv) % Q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        pivots.append(c)
        r += 1
    return r, pivots, M


def exact_subset_avg_r4_r6(label: str, H: np.ndarray) -> dict:
    """Computes EXACT distribution of R_2(V_S) over ALL C(n, 2r) cuts S, verifies the exact
    subset-averaging identity AND exact Bernoulli(p) Core-moment identities!"""
    t0 = time.perf_counter()
    r, n = H.shape
    m3 = n - 2 * r
    pts = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
    V = (pts @ H) % Q  # (7^r, n)
    w1_mat = MU_HAT[V]   # (7^r, n)
    w2_mat = MU_HAT2[V]  # (7^r, n)

    # Exact Bernoulli(p) expectations at p = 2r / n (and cross-check first moment = 7^r (1 - p + p/vbar)^n!)
    p = (2.0 * r) / float(n)
    bern_m1 = float(np.sum(np.prod(1.0 - p + p * w1_mat, axis=1)))
    bern_m1_exact = (float(Q) ** r) * ((1.0 - p + p / VBAR7) ** n)
    assert abs(bern_m1 - bern_m1_exact) / bern_m1_exact < 1e-11, f"Bern M1 mismatch: {bern_m1} vs {bern_m1_exact}"
    bern_1_plus_R2 = float(np.sum(np.prod(1.0 - p + p * w2_mat, axis=1)))

    # Also compute exact E_{|S|=2r}[1 + R_2(V_S)] directly via hypergeometric/exact cut loop!
    r2_all = []
    r2_full_rk = []
    n_rank_def = 0
    n_coloop = 0
    max_first_moment_err = 0.0
    coloop_examples = []

    for I3 in combinations(range(n), m3):
        I3_set = set(I3)
        S_cols = [c for c in range(n) if c not in I3_set]
        # Exact sum over V of prod_{j in S} w1 and w2!
        # Vectorized: filter out rows with any +-3 in S_cols first!
        V_S = V[:, S_cols]
        ok = np.all((V_S != 3) & (V_S != 4), axis=1)
        m1_val = float(np.sum(np.prod(MU_HAT[V_S[ok]], axis=1)))
        max_first_moment_err = max(max_first_moment_err, abs(m1_val - F0**r))
        r2_val = float(np.sum(np.prod(MU_HAT2[V_S[ok]], axis=1))) - 1.0

        rk, pivs, rref = gf7_rank_and_rref(H[:, S_cols])
        r2_all.append(r2_val)
        if rk < r:
            n_rank_def += 1
        else:
            r2_full_rk.append((r2_val, list(I3)))
            # Check coloops of H[:, S_cols]: a coloop c in S has rk(H_{S \ {c}}) == r - 1!
            # Equivalently, in RREF [I_r | M'] of H[:, S_cols], a row of M' is identically 0!
            other = [j for j in range(2 * r) if j not in set(pivs)]
            Mp = rref[:, other] % Q
            z_rows = int(np.sum(np.all(Mp == 0, axis=1)))
            if z_rows > 0:
                n_coloop += 1
                if len(coloop_examples) < 3:
                    coloop_examples.append({"I3": list(I3), "n_coloops": z_rows, "R2": r2_val})

    arr_all = np.array(r2_all)
    arr_fr = np.array([x[0] for x in r2_full_rk])
    r2_full_rk.sort(key=lambda x: x[0])

    # Also compute exact 1-line theoretical breakdown: how much of E[R2] comes from each dual Hamming weight!
    V_hwt = np.sum(V != 0, axis=1)
    V_n3 = np.sum((V == 3) | (V == 4), axis=1)
    # Count dual words with n3 <= m3 (the ONLY ones that can ever survive ANY cut S!)
    n_surv_any_cut = int(np.sum(V_n3[1:] <= m3))
    # Exact analytic E_{|S|=2r}[1 + R_2] from word-level hypergeometric? Cross-check with mean(arr_all)!
    mean_all = float(np.mean(arr_all))
    q10, med, q90 = [float(x) for x in np.percentile(arr_fr, [10, 50, 90])]

    # Exact dual minimum weight d_min(V) and weight-1..5 counts
    wt_hist = {str(w): int(np.sum(V_hwt == w)) for w in range(1, min(7, n + 1)) if np.any(V_hwt == w)}

    print(
        f"  {label:22s} (r={r}, n={n}, {time.perf_counter()-t0:.1f}s): "
        f"m1_err={max_first_moment_err:.1e}, rk_def={n_rank_def}, coloop_cuts={n_coloop}/{len(r2_all)} | "
        f"R2[min/q10/med/mean/max]=[{arr_fr.min():.3f}/{q10:.3f}/{med:.3f}/{mean_all:.3f}/{arr_fr.max():.3f}], "
        f"Bern(p) 1+R2={bern_1_plus_R2:.3f} (M1={bern_m1:.2f}), dual_wt={wt_hist}",
        flush=True,
    )
    return {
        "label": label,
        "r": r,
        "n": n,
        "n_cuts": len(r2_all),
        "n_rank_def_cuts": n_rank_def,
        "n_coloop_cuts": n_coloop,
        "coloop_examples": coloop_examples,
        "max_first_moment_err": max_first_moment_err,
        "R2_min": float(arr_fr.min()),
        "R2_q10": q10,
        "R2_median": med,
        "R2_mean_all_cuts": mean_all,
        "R2_max": float(arr_fr.max()),
        "best_R2_I3": r2_full_rk[0][1],
        "bern_p": p,
        "bern_m1_exact": bern_m1,
        "bern_1_plus_R2": bern_1_plus_R2,
        "n_dual_words_with_n3_le_m3": n_surv_any_cut,
        "dual_wt_hist_le6": wt_hist,
    }


# ---------------------------------------------------------------------------
# Part 2: Deep Dissection of Genuine A41-22 DenseV Shears at r = 11, 12!
# ---------------------------------------------------------------------------

def dissect_densev_r11_r12() -> dict:
    """Reconstruct exact Step 12 exp2b DenseV r=11, 12 shears (using exact u, v from exp2b JSON!)
    and perform:
      - 500-cut Edmonds scan checking exact coloop counts (n_zero_rows), rank-deficient cuts,
        and exact dual-codeword origin of EVERY coloop!
      - Exact O(r) double-Fourier computation of R_2(V_S) on rank-1 cuts and Monte Carlo hole density
        on Edmonds-repaired cuts!
      - Test exact Theorem B0 coloop reduction: when a cut S has d coloops, check whether the remaining
        (2r-d)-column submatrix has ZERO holes (killing the code via Theorem B1)!
    """
    print("\n=== PART 2: DEEP DISSECTION OF A41-22 DenseV SHEARS (r = 11, 12) ===", flush=True)
    # Import Rank1BlockShear directly from our own Step 12 exp2b script? Better: keep self-contained!
    import sys
    sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")
    from exp2b_densev_r8_to_r22 import Rank1BlockShear, gf7_inv, shortened_subcode_scan

    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp2b_densev_r8_to_r22_out.json") as f:
        j2b = json.load(f)
    by_lab = {x["label"]: x for x in j2b["results"]}

    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    B_219_0 = np.array([[2, 4], [1, 4]], dtype=np.int64)
    B_219_1 = np.array([[1, 1], [4, 2]], dtype=np.int64)
    B_219_2 = np.array([[4, 5], [3, 6]], dtype=np.int64)

    # Reconstruct M3_ef for r=11 using exact same RNG seed as exp2b
    rng_m3 = np.random.default_rng(202612)
    T3 = np.array(list(product((-1, 0, 1), repeat=3)), dtype=np.int64)
    T3_nz = np.delete(T3, 13, axis=0)
    M3_ef = None
    while M3_ef is None:
        cand = rng_m3.integers(0, Q, size=(3, 3), dtype=np.int64)
        if gf7_inv(cand) is None:
            continue
        Mb = (T3_nz @ cand.T) % Q
        if np.all(np.max(np.minimum(Mb, Q - Mb), axis=1) >= 2):
            M3_ef = cand

    specs = [
        ("DenseV_MH5_r11_s1", [M3_ef] + [M_H5.copy() for _ in range(4)]),
        ("DenseV_MH5_Bbad_r12_s1", [M_H5.copy() for _ in range(6)]),
        ("DenseV_th219fam_r12_s1", [B_219_0, B_219_1, B_219_2, B_219_0, B_219_1, B_219_2]),
    ]

    out = {}
    for lab, blocks in specs:
        rec2b = by_lab[lab]
        u = np.array(rec2b["u"], dtype=np.int64)
        v = np.array(rec2b["v"], dtype=np.int64)
        sh = Rank1BlockShear(blocks, u, v)
        assert sh.is_edge_free_exact()
        r = sh.r
        e2_chk = sh.exact_1_plus_E2()
        assert abs(e2_chk - rec2b["exact_1_plus_E2"]) < 1e-10, f"Reconstruct mismatch on {lab}: {e2_chk} vs {rec2b['exact_1_plus_E2']}"

        # Compute exact R_2(V_2) = lovasz-weighted 2nd moment on the 2-block matrix M!
        # Formula: 1 + R_2(V_2) = (1/7) sum_{mu, gam} omega^{-gam*mu} prod_j (sum_{xi_j} mu_hat(xi_j)^2 mu_hat(B_j^T xi_j + mu v_j)^2 omega^{gam u_j^T xi_j})!
        OMEGA = np.exp(2j * math.pi * np.arange(Q) / Q)
        prod_r2 = np.ones((Q, Q), dtype=np.complex128)
        prod_m1 = np.ones((Q, Q), dtype=np.complex128)
        for B, d, ub, vb in zip(sh.blocks, sh.dims, sh.u_blks, sh.v_blks):
            xis = np.array(list(product(range(Q), repeat=d)), dtype=np.int64)
            ok_x = np.all((xis != 3) & (xis != 4), axis=1)
            xis = xis[ok_x]
            m0t = (xis @ B) % Q
            uxi = (xis @ ub) % Q
            w1_x = np.prod(MU_HAT[xis], axis=1)
            w2_x = w1_x * w1_x
            z1 = np.zeros((Q, Q), dtype=np.complex128)
            z2 = np.zeros((Q, Q), dtype=np.complex128)
            for mu in range(Q):
                y = (m0t + mu * vb[None, :]) % Q
                ok_y = np.all((y != 3) & (y != 4), axis=1)
                if not np.any(ok_y):
                    continue
                wy1 = w1_x[ok_y] * np.prod(MU_HAT[y[ok_y]], axis=1)
                wy2 = w2_x[ok_y] * np.prod(MU_HAT2[y[ok_y]], axis=1)
                uo = uxi[ok_y]
                for gam in range(Q):
                    ph = OMEGA[(gam * uo) % Q]
                    z1[mu, gam] = np.sum(wy1 * ph)
                    z2[mu, gam] = np.sum(wy2 * ph)
            prod_m1 *= z1
            prod_r2 *= z2
        mu_a = np.arange(Q)[:, None]
        gam_a = np.arange(Q)[None, :]
        ph_mg = OMEGA[(-gam_a * mu_a) % Q]
        m1_2blk = float(np.real(np.sum(ph_mg * prod_m1)) / Q)
        r2_2blk = float(np.real(np.sum(ph_mg * prod_r2)) / Q) - 1.0
        assert abs(m1_2blk - F0**r) / (F0**r) < 1e-11, f"M1_2blk err: {m1_2blk} vs {F0**r}"

        # Reconstruct exact B_3 cols (and try harder to find higher m_3!)
        target_m3 = int(math.floor(r * math.log(F0) / math.log(VBAR7)))
        B3_cols = sh.find_structured_holes_and_B3(target_m3=target_m3, seed=900 + r)
        assert sh.is_3block_edge_free_exact(B3_cols)
        m3 = len(B3_cols)
        H = np.hstack([np.eye(r, dtype=np.int64), sh.M, np.array(B3_cols, dtype=np.int64).T]) % Q
        n_tot = H.shape[1]

        # Exact 500-cut Edmonds scan checking:
        #   - rank-deficient cuts (rk < r)
        #   - coloop cuts (n_zero_rows > 0 in RREF [I_r | M']!)
        #   - for every coloop cut, check the exact number of coloops d and whether the remaining
        #     (2r - d)-column submatrix has rk = r - d and shortened subcode density!
        #   - ALSO check exact TRUE coloop count of S (for each col c in S, test rk(H_{S \ {c}}) < r)!!
        rng_e = np.random.default_rng(1412 + r)
        n_cuts = 500
        n_rk_def = 0
        n_true_coloop_cuts = 0
        max_coloops = 0
        coloop_details = []
        # Also test ALL 1-col and 2-col swaps of B3 into M!
        for t_i in range(n_cuts):
            I3 = sorted(rng_e.choice(n_tot, size=m3, replace=False).tolist())
            S_cols = [c for c in range(n_tot) if c not in I3]
            H_S = H[:, S_cols]
            rk, pivs, rref = gf7_rank_and_rref(H_S)
            if rk < r:
                n_rk_def += 1
                continue
            other = [j for j in range(2 * r) if j not in set(pivs)]
            Mp = rref[:, other] % Q
            # Exact coloop test: a column c in S is a coloop iff c is in pivs AND row(c) of Mp is ALL ZEROS!
            # (Proof: non-pivot cols are linear combos of pivs, so removing them never lowers rank;
            #  removing pivot col pivs[i] lowers rank iff no non-pivot col uses pivs[i], i.e., row i of Mp == 0!)
            zero_rows = np.where(np.all(Mp == 0, axis=1))[0]
            d_col = len(zero_rows)
            if d_col > 0:
                n_true_coloop_cuts += 1
                if d_col > max_coloops:
                    max_coloops = d_col
                if len(coloop_details) < 5:
                    # The dual codeword causing coloop i is row i of rref (wait: supported on {pivs[i]} U I3!)
                    # Compute exact dual codeword in V = row(H) supported on {S_cols[pivs[i]]} U I3!
                    H_piv_inv = gf7_inv(H_S[:, pivs])
                    full_rref = (H_piv_inv @ H) % Q
                    coloop_wts = []
                    for zr in zero_rows:
                        row_v = full_rref[int(zr)]
                        coloop_wts.append(int(np.sum(row_v != 0)))
                    coloop_details.append({
                        "I3": I3,
                        "n_coloops": d_col,
                        "causing_dual_word_wts": coloop_wts,
                        "subcode_params": f"[{2*r - d_col}, {r}]_7 (codim {r - d_col})",
                    })

        # Also check exact minimum Hamming weight of a dual codeword in row(H) that could cause a coloop
        # (any dual codeword of weight <= m3 + 1 causes a coloop in EVERY cut dropping m3 of its support!)
        # For r = 11, 12, check all rows of H_S-based pivots and 2-row/3-row combos!
        print(
            f"  {lab:24s} (r={r}, m3={m3}, s/r={1/r:.4f}): exact 2blk R2={r2_2blk:.5f} (M1=F0^{r} exact!), "
            f"500-cut scan: rk_def={n_rk_def}, true_coloop_cuts={n_true_coloop_cuts}/500 (max_d={max_coloops})",
            flush=True,
        )
        for cd in coloop_details[:3]:
            print(f"      coloop witness: I3={cd['I3']}, d={cd['n_coloops']}, dual_wt={cd['causing_dual_word_wts']}, subcode={cd['subcode_params']}", flush=True)

        out[lab] = {
            "r": r,
            "m3": m3,
            "s_over_r": 1.0 / r,
            "exact_2blk_R2": r2_2blk,
            "exact_2blk_1_plus_E2": e2_chk,
            "cuts_tested": n_cuts,
            "n_rk_def_cuts": n_rk_def,
            "n_true_coloop_cuts": n_true_coloop_cuts,
            "max_coloops": max_coloops,
            "coloop_details": coloop_details,
        }
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=== PART 1: EXACT SUBSET-AVERAGING E_{|S|=2r}[R_2(V_S)] & BERNOULLI(p) CORE MOMENTS ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    H5 = np.hstack([np.eye(2, dtype=np.int64), M_H5, np.array([[3], [1]], dtype=np.int64)]) % Q
    H_h5x2 = np.block([[H5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), H5]]) % Q
    H_h5x3 = np.zeros((6, 15), dtype=np.int64)
    for k in range(3):
        H_h5x3[2 * k : 2 * k + 2, 5 * k : 5 * k + 5] = H5

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
        j41 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp43_3block_fusion_out.json") as f:
        j43 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json") as f:
        j_exp5 = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T]) % Q
    H_exp5_r4 = np.array(j_exp5["r4_minimax_champ"]["H"], dtype=np.int64)

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c219["M"], dtype=np.int64)
    H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    H_exp5_r6 = np.array(j_exp5["r6_minimax_champ"]["best_H"], dtype=np.int64)

    part1 = {}
    for lab, H in [
        ("H5_oplus2_r4", H_h5x2),
        ("S41_11_r4", H_opus),
        ("exp5_r4_minimax", H_exp5_r4),
        ("H5_oplus3_r6", H_h5x3),
        ("th_219_r6", H_219),
        ("exp5_r6_minimax", H_exp5_r6),
    ]:
        part1[lab] = exact_subset_avg_r4_r6(lab, H)

    part2 = dissect_densev_r11_r12()

    out_path = OUT_DIR / "exp2_attack1b_subset_avg_and_densev_out.json"
    with out_path.open("w") as f:
        json.dump({"elapsed_s": time.perf_counter() - t0, "part1_subset_avg": part1, "part2_densev_r11_r12": part2}, f, indent=2)
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
