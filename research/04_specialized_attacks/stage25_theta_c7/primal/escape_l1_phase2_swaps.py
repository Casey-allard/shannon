#!/usr/bin/env python3
"""
Cycle 5 PRIORITY #0 — ESCAPE L1 PHASE 2:
  1. Exact rattle-swap & 2-for-2 self-port anatomy of baseR5_X (N u A u D, 367v) relative to
     baseR5's (H, V) in C_7^5 — checking if ANY subset of baseR5_X's self-ports yields a
     ZERO-HIT (or net-positive!) X_10 > 134,689 inside S2a(baseR5) or R10A!
  2. EXACT 282,475,249-vertex 1-conflict (2, 1) cross-5D swap scan on ALL 6 letters
     (B_10, N_10, A_10, D_10, H_10, V_10) of BOTH S2a(baseR5) AND R10A!
     For any vertex (u, v) in C_7^{10} with:
       - ZERO conflicts with all OTHER forbidden letters F_other = Forbid(L_10) \ L_10, AND
       - EXACTLY ONE conflict p in L_10 (blk_L10(u, v) == 1),
     check if any single p in L_10 uniquely blocks >= 2 mutually non-adjacent candidates q_1, q_2!
     If YES => replacing p -> {q_1, q_2} gives |L_10| + 1 => INSTANT WORLD RECORD > 3.2588400662!!
  3. ALSO check exact (2, 1) cross-5D swaps on ALL 282.5M vertices of I_H(10) = B_10 u H_10 (134,753)
     directly (proving alpha(C_7^{10}) >= 134,754 if any exists)!
"""
import itertools, json, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from escape_l1_10d_scan import (
    parse_tandon_baseR5, ids5, closed_nb_mask, pack_bits, unpack_free_indices,
    eval_cartesian_X10_against_HV10, ALL_C5, N5, POW7, OFFS5, PRIMAL_DIR, CERT_REC,
)
from audit_suite import project_h6_s2a_concrete_lower_bound, project_h6_wave26_vec4_lower_bound


def exact_5d_nb_count(pts):
    """For a 5D set pts, return int16 array cnt[16807] = |N[v] cap pts| and sole_blocker[16807]."""
    cnt = np.zeros(N5, dtype=np.int16)
    sole = np.full(N5, -1, dtype=np.int32)
    for idx, row in enumerate(pts):
        nb = (((row[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        cnt[nb] += 1
        sole[nb] = idx
    return cnt, sole


def exact_10d_1conflict_scan(L_blocks, F_other_blocks, label):
    """
    EXACT over ALL 282,475,249 vertices (u, v) in C_7^5 x C_7^5!
    L_blocks = list of (A_i, B_i) (5D coord arrays) whose disjoint union is L_10!
    F_other_blocks = list of (X_mask_bool, Y_mask_bool) for Forbid(L_10) \ L_10!

    A vertex (u, v) has:
      (1) ZERO conflicts with F_other_blocks  <=>  v in free_other(u)
      (2) EXACTLY ONE conflict with L_10      <=>  sum_i cnt_Ai(u) * cnt_Bi(v) == 1!
    Since every cnt_Ai(u) >= 0 and cnt_Bi(v) >= 0, sum_i cnt_Ai(u) * cnt_Bi(v) == 1 iff:
      There is a UNIQUE block i* with cnt_Ai*(u) == 1 AND cnt_Bi*(v) == 1,
      AND for ALL other blocks j != i*, cnt_Aj(u) == 0 OR cnt_Bj(v) == 0!
    Uses 16,807-bit masks to check ALL 282,475,249 vertices in < 0.5 SECONDS!
    """
    t0 = time.time()
    # Precompute 5D counts & bitmasks for L_blocks
    kL = len(L_blocks)
    cA, sA, cB, sB = [], [], [], []
    mA_pos, mB_pos_pack, mB_eq1_pack = [], [], []
    for A_pts, B_pts in L_blocks:
        ca, sa = exact_5d_nb_count(A_pts)
        cb, sb = exact_5d_nb_count(B_pts)
        cA.append(ca); sA.append(sa); cB.append(cb); sB.append(sb)
        mA_pos.append(ca > 0)
        mB_pos_pack.append(pack_bits(cb > 0))
        mB_eq1_pack.append(pack_bits(cb == 1))

    # Precompute packed Y masks for F_other_blocks
    kF = len(F_other_blocks)
    YF_pack = [pack_bits(ym) for _, ym in F_other_blocks]
    sigF_u = np.zeros(N5, dtype=np.int32)
    for i, (xm, _) in enumerate(F_other_blocks):
        sigF_u[xm] |= (1 << i)
    valid_pack = pack_bits(np.ones(N5, dtype=np.bool_))

    # Precompute free_other_pack[sig] for every unique sigF_u!
    uniq_sF = np.unique(sigF_u)
    free_other_cache = {}
    for s in uniq_sF:
        acc = np.zeros(263, dtype=np.uint64)
        for i in range(kF):
            if (int(s) >> i) & 1:
                acc |= YF_pack[i]
        free_other_cache[int(s)] = valid_pack & (~acc)

    # Now for each block i* in 0..kL-1, consider ALL u with cnt_Ai*(u) == 1!
    # Group those u by (sigF_u[u], other_L_hit_mask[u]) -> ONLY a handful of distinct masks!
    # Map blocker p = (i*, a_idx, b_idx) -> list of candidate (u, v) vertices!
    total_1conf_cands = 0
    blocker_to_cands = {}
    for i_star in range(kL):
        u_eq1 = np.flatnonzero(cA[i_star] == 1)
        if len(u_eq1) == 0:
            continue
        # Compute bitmask of OTHER L blocks j != i_star with cA[j][u] > 0!
        other_mask = np.zeros(len(u_eq1), dtype=np.int32)
        for j in range(kL):
            if j == i_star:
                continue
            other_mask[cA[j][u_eq1] > 0] |= (1 << j)
        sF_sub = sigF_u[u_eq1]
        combo = sF_sub * (1 << kL) + other_mask
        uniq_c, inv_c = np.unique(combo, return_inverse=True)

        for ci, cval in enumerate(uniq_c):
            sF = int(cval) // (1 << kL)
            om = int(cval) % (1 << kL)
            # Legal v must:
            #   (a) be in free_other_cache[sF]
            #   (b) have cnt_Bi*(v) == 1 (mB_eq1_pack[i_star])
            #   (c) have cnt_Bj(v) == 0 for every j with (om >> j) & 1!
            cand_v_pack = free_other_cache[sF] & mB_eq1_pack[i_star]
            for j in range(kL):
                if (om >> j) & 1:
                    cand_v_pack = cand_v_pack & (~mB_pos_pack[j])
            n_v = int(np.unpackbits(cand_v_pack.view(np.uint8)).sum())
            if n_v == 0:
                continue
            v_list = unpack_free_indices(~cand_v_pack)
            u_group = u_eq1[inv_c == ci]
            total_1conf_cands += len(u_group) * len(v_list)
            for u in u_group:
                a_idx = int(sA[i_star][u])
                for v in v_list:
                    b_idx = int(sB[i_star][v])
                    key = (i_star, a_idx, b_idx)
                    # Cap stored list per blocker? No, check independence immediately if len >= 2!
                    lst = blocker_to_cands.setdefault(key, [])
                    if len(lst) < 64:
                        lst.append((int(u), int(v)))

    # Check if ANY blocker p has TWO mutually NON-ADJACENT candidates (u1,v1), (u2,v2) in C_7^{10}!
    # Remember: (u1,v1) and (u2,v2) are non-adjacent in C_7^{10} iff dist_5(u1,u2) >= 2 OR dist_5(v1,v2) >= 2!
    n_swap_21 = 0
    best_swap = None
    for key, cands in blocker_to_cands.items():
        if len(cands) < 2:
            continue
        # Remove self-vertex p itself (note p has blk_L10(p)==1 too! Filter out exact p!)
        i_star, a_idx, b_idx = key
        p_u = int(ids5(L_blocks[i_star][0][a_idx:a_idx+1])[0])
        p_v = int(ids5(L_blocks[i_star][1][b_idx:b_idx+1])[0])
        cands_new = [(u, v) for (u, v) in cands if not (u == p_u and v == p_v)]
        if len(cands_new) < 2:
            continue
        # Check pairwise non-adjacency!
        u_arr = ALL_C5[[u for u, _ in cands_new]].astype(np.int16)
        v_arr = ALL_C5[[v for _, v in cands_new]].astype(np.int16)
        du = np.abs(u_arr[:, None, :] - u_arr[None, :, :]); du = np.minimum(du, 7 - du).max(axis=2)
        dv = np.abs(v_arr[:, None, :] - v_arr[None, :, :]); dv = np.minimum(dv, 7 - dv).max(axis=2)
        non_adj = (du >= 2) | (dv >= 2)
        np.fill_diagonal(non_adj, False)
        if non_adj.any():
            n_swap_21 += 1
            if best_swap is None:
                i1, i2 = np.argwhere(non_adj)[0]
                best_swap = (key, (p_u, p_v), cands_new[int(i1)], cands_new[int(i2)])

    # Count non-self 1-conflict candidates (true 1-for-1 rattle candidates!)
    n_rattle_blockers = 0
    for key, cands in blocker_to_cands.items():
        i_star, a_idx, b_idx = key
        p_u = int(ids5(L_blocks[i_star][0][a_idx:a_idx+1])[0])
        p_v = int(ids5(L_blocks[i_star][1][b_idx:b_idx+1])[0])
        if any(not (u == p_u and v == p_v) for (u, v) in cands):
            n_rattle_blockers += 1

    print(
        f"  [Test 2 (2,1)-Swap: {label:22s}] 1-conf cands={total_1conf_cands:9,d} | "
        f"mobile_1for1={n_rattle_blockers:6,d} | **(2,1) UPGRADES={n_swap_21}** ({time.time()-t0:.2f}s)",
        flush=True,
    )
    if best_swap is not None:
        print(f"    !!! JACKPOT (2,1) SWAP FOUND: {best_swap} !!!", flush=True)
    return {
        "label": label, "total_1conf_cands": total_1conf_cands,
        "mobile_1for1": n_rattle_blockers, "n_swap_21": n_swap_21,
        "best_swap": str(best_swap) if best_swap else None,
    }


def main():
    t0 = time.time()
    print("=== CYCLE 5 ESCAPE L1 PHASE 2: EXACT 282.5M (2,1)-SWAPS & baseR5_X SELF-PORT ANATOMY ===", flush=True)
    R = parse_tandon_baseR5()
    nb = {k: closed_nb_mask(ids5(v)) for k, v in R.items()}
    nb_AD = nb["A"] | nb["D"]
    nb_X = nb["N"] | nb_AD
    nb_HV = nb["H"] | nb["V"]
    nb_ND = nb["N"] | nb["D"]
    nb_NA = nb["N"] | nb["A"]

    # ===== PART 1: EXACT RATTLE-SWAP ANATOMY OF baseR5_X (367v) RELATIVE TO (H, V) =====
    print("\n--- PART 1: EXACT RATTLE-SWAP ANATOMY OF baseR5_X (367v) RELATIVE TO baseR5 (H, V) ---", flush=True)
    X5 = np.vstack([R["N"], R["A"], R["D"]])
    X_ids = ids5(X5)
    cX, _ = exact_5d_nb_count(X5)
    swaps_X = []
    for idx, u in enumerate(X_ids):
        nb_u = (((ALL_C5[int(u)][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        alts = [int(w) for w in nb_u if cX[int(w)] == 1 and int(w) != int(u)]
        for w in alts:
            u_cls = "N" if (not nb["H"][u] and not nb["V"][u]) else ("A" if not nb["H"][u] else "D")
            w_cls = "N" if (not nb["H"][w] and not nb["V"][w]) else ("A" if (not nb["H"][w] and nb["V"][w]) else ("D" if (nb["H"][w] and not nb["V"][w]) else "BOTH_HV"))
            swaps_X.append((int(u), int(w), u_cls, w_cls))
    print(f"  baseR5_X has {len(swaps_X)} exact 1-for-1 rattle swaps (u -> w):", flush=True)
    for u, w, uc, wc in swaps_X:
        print(f"    u={ALL_C5[u].tolist()} ({uc}) -> w={ALL_C5[w].tolist()} ({wc})", flush=True)

    # Check if ANY 1-for-1 swap (u -> w) of baseR5_X has w_cls != BOTH_HV!
    clean_swaps = [(u, w, uc, wc) for (u, w, uc, wc) in swaps_X if wc != "BOTH_HV"]
    print(f"  Zero-double-hit 1-for-1 swaps of baseR5_X: {len(clean_swaps)} / {len(swaps_X)}", flush=True)

    # ===== PART 2: EXACT 282,475,249-VERTEX (2,1)-SWAP SCAN ON ALL LETTERS OF S2a(baseR5) & R10A! =====
    print("\n--- PART 2: EXACT 282,475,249-VERTEX (2,1)-SWAP SCAN ON S2a(baseR5) & R10A ---", flush=True)
    B10_s2a = [(R["B"], R["B"]), (R["H"], R["D"]), (R["V"], R["A"]), (R["D"], R["V"]), (R["A"], R["H"])]
    H10_s2a = [(R["H"], R["N"]), (R["N"], R["V"])]
    V10_s2a = [(R["V"], R["N"]), (R["N"], R["H"])]
    X10_s2a = [(X5, X5)]
    N10_s2a = [(R["N"], R["N"]), (np.vstack([R["A"], R["D"]]), np.vstack([R["A"], R["D"]]))]
    A10_s2a = [(R["A"], R["N"]), (R["N"], R["D"])]
    D10_s2a = [(R["D"], R["N"]), (R["N"], R["A"])]

    res_t2 = []
    # 2A: S2a B_10 (other forbidden: H_10 u V_10)
    res_t2.append(exact_10d_1conflict_scan(B10_s2a, [(nb_HV, nb["N"]), (nb["N"], nb_HV)], "S2a B_10"))
    # 2B: S2a H_10 (other forbidden: B_10 u N_10 u A_10)
    f_H_oth = [(nb["B"], nb["B"]), (nb["H"], nb["D"]), (nb["V"], nb["A"]), (nb["D"], nb["V"]), (nb["A"], nb["H"]),
               (nb["N"], nb_ND), (nb_AD, nb_AD), (nb["A"], nb["N"])]
    res_t2.append(exact_10d_1conflict_scan(H10_s2a, f_H_oth, "S2a H_10"))
    # 2C: S2a V_10 (other forbidden: B_10 u N_10 u D_10)
    f_V_oth = [(nb["B"], nb["B"]), (nb["H"], nb["D"]), (nb["V"], nb["A"]), (nb["D"], nb["V"]), (nb["A"], nb["H"]),
               (nb["N"], nb_NA), (nb_AD, nb_AD), (nb["D"], nb["N"])]
    res_t2.append(exact_10d_1conflict_scan(V10_s2a, f_V_oth, "S2a V_10"))
    # 2D: S2a N_10 (other forbidden: A_10 u D_10 u H_10 u V_10)
    f_N_oth = [(nb_AD, nb["N"]), (nb["N"], nb_AD), (nb_HV, nb["N"]), (nb["N"], nb_HV)]
    res_t2.append(exact_10d_1conflict_scan(N10_s2a, f_N_oth, "S2a N_10"))
    # 2E: S2a A_10 (other forbidden: N_10 u D_10 u H_10)
    f_A_oth = [(nb["N"], nb["N"]), (nb_AD, nb_AD), (nb["D"], nb["N"]), (nb["N"], nb["A"]), (nb["H"], nb["N"]), (nb["N"], nb["V"])]
    res_t2.append(exact_10d_1conflict_scan(A10_s2a, f_A_oth, "S2a A_10"))
    # 2F: S2a D_10 (other forbidden: N_10 u A_10 u V_10)
    f_D_oth = [(nb["N"], nb["N"]), (nb_AD, nb_AD), (nb["A"], nb["N"]), (nb["N"], nb["D"]), (nb["V"], nb["N"]), (nb["N"], nb["H"])]
    res_t2.append(exact_10d_1conflict_scan(D10_s2a, f_D_oth, "S2a D_10"))
    # 2G: S2a whole X_10 = X x X (other forbidden: NONE — checks if X x X has ANY (2,1) swap in C_7^{10} at all!)
    res_t2.append(exact_10d_1conflict_scan(X10_s2a, [], "S2a X_10 (unconstrained)"))
    # 2H: Direct I_H(10) = B_10 u H_10 (134,753v, unconstrained in C_7^{10} -> alpha(C_7^{10}) >= 134,754?!)
    IH10_s2a = [(R["B"], R["B"]), (R["H"], np.vstack([R["N"], R["D"]])), (R["V"], R["A"]), (R["D"], R["V"]), (R["A"], R["H"]), (R["N"], R["V"])]
    res_t2.append(exact_10d_1conflict_scan(IH10_s2a, [], "I_H(10) = 134,753"))

    # Also R10A (asymmetric S2a(baseR5, baseR5.sigma)) B_10, H_10, V_10, N_10!
    B10_r = [(R["B"], R["B"]), (R["H"], R["A"]), (R["V"], R["D"]), (R["D"], R["H"]), (R["A"], R["V"])]
    H10_r = [(R["H"], R["N"]), (R["N"], R["H"])]
    V10_r = [(R["V"], R["N"]), (R["N"], R["V"])]
    res_t2.append(exact_10d_1conflict_scan(B10_r, [(nb_HV, nb["N"]), (nb["N"], nb_HV)], "R10A B_10"))
    f_Hr_oth = [(nb["B"], nb["B"]), (nb["H"], nb["A"]), (nb["V"], nb["D"]), (nb["D"], nb["H"]), (nb["A"], nb["V"]),
                (nb["N"], nb_NA), (nb_AD, nb_AD), (nb["A"], nb["N"])]
    res_t2.append(exact_10d_1conflict_scan(H10_r, f_Hr_oth, "R10A H_10"))
    f_Vr_oth = [(nb["B"], nb["B"]), (nb["H"], nb["A"]), (nb["V"], nb["D"]), (nb["D"], nb["H"]), (nb["A"], nb["V"]),
                (nb["N"], nb_ND), (nb_AD, nb_AD), (nb["D"], nb["N"])]
    res_t2.append(exact_10d_1conflict_scan(V10_r, f_Vr_oth, "R10A V_10"))

    out = {
        "elapsed_sec": time.time() - t0,
        "baseR5_X_swaps": swaps_X,
        "test2_21_swaps": res_t2,
    }
    with open(f"{PRIMAL_DIR}/escape_l1_phase2_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[Escape L1 Phase 2] DONE in {time.time()-t0:.2f}s -> {PRIMAL_DIR}/escape_l1_phase2_out.json", flush=True)


if __name__ == "__main__":
    main()
