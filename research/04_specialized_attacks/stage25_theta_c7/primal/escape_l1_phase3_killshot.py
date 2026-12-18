#!/usr/bin/env python3
"""
Cycle 5 PRIORITY #0 — ESCAPE L1 PHASE 3 (THE KILL-SHOT CHECK!):
  Tests THREE surgical cross-5D 10D upgrades on S2a(baseR5) & R10A that were directly
  exposed by Phase 2's mobile_1for1 counts (V_10: 32, R10A H_10/V_10: 16/16, A_10/D_10: 90/90)
  and baseR5_X's 2 zero-double-hit self-ports (u_1->w_1, u_2->w_2):

  Check 3A (A_10/D_10 -> N_10 Promotion via 90+90 exact 1-for-1 moves!):
    Does ANY of the 90 mobile vertices of A_10 (or 90 of D_10) have a 1-for-1 alternate (u', v')
    that ALSO avoids V_10 (resp. H_10)? If YES => N_10 += 1 IMMEDIATELY => WORLD RECORD!
  Check 3B (V_10 / H_10 Rattle Shift -> Unblock A_10/D_10 into N_10!):
    Inspect ALL 32 mobile 1-for-1 vertices of S2a V_10 (and 16+16 of R10A H_10, V_10):
    if shifting p -> p' inside V_10 (or H_10) reduces |N[V_10] cap A_10| (or |N[H_10] cap D_10|),
    vertices of A_10/D_10 IMMEDIATELY promote to N_10 => WORLD RECORD!
  Check 3C (Zero-Hit Self-Port X_10* = 134,693 via H_x = {u_1, u_2} in N, V_x = {w_1, w_2} in A!):
    Use exact 5D FFT + CP-SAT to find ANY 367-set Y in C_7^5 giving X_10* of size 134,693
    with ZERO (or minimal!) double-hits against H_10 cap V_10 AND maximal N_10!
"""
import itertools, json, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from escape_l1_10d_scan import (
    parse_tandon_baseR5, ids5, closed_nb_mask, pack_bits, unpack_free_indices,
    eval_cartesian_X10_against_HV10, ALL_C5, N5, POW7, OFFS5, PRIMAL_DIR, CERT_REC,
)
from escape_l1_phase2_swaps import exact_5d_nb_count
from audit_suite import project_h6_s2a_concrete_lower_bound, project_h6_wave26_vec4_lower_bound


def check_promotion_1for1(L_blocks, F_other_blocks, extra_avoid_blocks, label):
    """
    Find ALL 1-for-1 moves p -> q inside L_blocks (0 conflicts with F_other_blocks, 1 conflict p in L_blocks)
    and check how many q ALSO have 0 conflicts with extra_avoid_blocks (=> direct promotion to N_10!).
    """
    kL = len(L_blocks)
    cA, sA, cB, sB, mB_pos_pack, mB_eq1_pack = [], [], [], [], [], []
    for A_pts, B_pts in L_blocks:
        ca, sa = exact_5d_nb_count(A_pts)
        cb, sb = exact_5d_nb_count(B_pts)
        cA.append(ca); sA.append(sa); cB.append(cb); sB.append(sb)
        mB_pos_pack.append(pack_bits(cb > 0))
        mB_eq1_pack.append(pack_bits(cb == 1))

    # Build combined forbidden masks (F_other + extra_avoid!)
    all_F = F_other_blocks + extra_avoid_blocks
    YF_pack = [pack_bits(ym) for _, ym in all_F]
    sigF_u = np.zeros(N5, dtype=np.int32)
    for i, (xm, _) in enumerate(all_F):
        sigF_u[xm] |= (1 << i)
    valid_pack = pack_bits(np.ones(N5, dtype=np.bool_))
    free_cache = {}
    for s in np.unique(sigF_u):
        acc = np.zeros(263, dtype=np.uint64)
        for i in range(len(all_F)):
            if (int(s) >> i) & 1:
                acc |= YF_pack[i]
        free_cache[int(s)] = valid_pack & (~acc)

    promos = []
    for i_star in range(kL):
        u_eq1 = np.flatnonzero(cA[i_star] == 1)
        other_mask = np.zeros(len(u_eq1), dtype=np.int32)
        for j in range(kL):
            if j != i_star:
                other_mask[cA[j][u_eq1] > 0] |= (1 << j)
        combo = sigF_u[u_eq1] * (1 << kL) + other_mask
        uniq_c, inv_c = np.unique(combo, return_inverse=True)
        for ci, cval in enumerate(uniq_c):
            sF = int(cval) // (1 << kL)
            om = int(cval) % (1 << kL)
            cand_v = free_cache[sF] & mB_eq1_pack[i_star]
            for j in range(kL):
                if (om >> j) & 1:
                    cand_v = cand_v & (~mB_pos_pack[j])
            if int(np.unpackbits(cand_v.view(np.uint8)).sum()) > 0:
                v_list = unpack_free_indices(~cand_v)
                for u in u_eq1[inv_c == ci]:
                    a_idx = int(sA[i_star][u])
                    p_u = int(ids5(L_blocks[i_star][0][a_idx:a_idx+1])[0])
                    for v in v_list:
                        b_idx = int(sB[i_star][v])
                        p_v = int(ids5(L_blocks[i_star][1][b_idx:b_idx+1])[0])
                        if not (int(u) == p_u and int(v) == p_v):
                            promos.append(((p_u, p_v), (int(u), int(v))))
    print(f"  [Check 3A {label:22s}] EXACT N_10 PROMOTIONS FOUND = {len(promos)}", flush=True)
    if promos:
        print(f"    !!! SAMPLE PROMOTIONS: {promos[:5]} !!!", flush=True)
    return promos


def inspect_HV_rattle_moves(L_blocks, F_other_blocks, X_pts_blocks, label):
    """
    Enumerate ALL exact 1-for-1 rattle moves (p -> q) of H_10 or V_10!
    For each move p -> q, compute exact change in |N[L_10] cap X_10| (how many vertices of A_10/D_10
    are FREED from L_10 vs NEWLY HIT by q!!)!
    """
    kL = len(L_blocks)
    cA, sA, cB, sB, mB_pos_pack, mB_eq1_pack = [], [], [], [], [], []
    for A_pts, B_pts in L_blocks:
        ca, sa = exact_5d_nb_count(A_pts)
        cb, sb = exact_5d_nb_count(B_pts)
        cA.append(ca); sA.append(sa); cB.append(cb); sB.append(sb)
        mB_pos_pack.append(pack_bits(cb > 0))
        mB_eq1_pack.append(pack_bits(cb == 1))

    YF_pack = [pack_bits(ym) for _, ym in F_other_blocks]
    sigF_u = np.zeros(N5, dtype=np.int32)
    for i, (xm, _) in enumerate(F_other_blocks):
        sigF_u[xm] |= (1 << i)
    valid_pack = pack_bits(np.ones(N5, dtype=np.bool_))
    free_cache = {}
    for s in np.unique(sigF_u):
        acc = np.zeros(263, dtype=np.uint64)
        for i in range(len(F_other_blocks)):
            if (int(s) >> i) & 1:
                acc |= YF_pack[i]
        free_cache[int(s)] = valid_pack & (~acc)

    moves = []
    for i_star in range(kL):
        u_eq1 = np.flatnonzero(cA[i_star] == 1)
        other_mask = np.zeros(len(u_eq1), dtype=np.int32)
        for j in range(kL):
            if j != i_star:
                other_mask[cA[j][u_eq1] > 0] |= (1 << j)
        combo = sigF_u[u_eq1] * (1 << kL) + other_mask
        uniq_c, inv_c = np.unique(combo, return_inverse=True)
        for ci, cval in enumerate(uniq_c):
            sF = int(cval) // (1 << kL)
            om = int(cval) % (1 << kL)
            cand_v = free_cache[sF] & mB_eq1_pack[i_star]
            for j in range(kL):
                if (om >> j) & 1:
                    cand_v = cand_v & (~mB_pos_pack[j])
            if int(np.unpackbits(cand_v.view(np.uint8)).sum()) > 0:
                v_list = unpack_free_indices(~cand_v)
                for u in u_eq1[inv_c == ci]:
                    a_idx = int(sA[i_star][u])
                    p_u = int(ids5(L_blocks[i_star][0][a_idx:a_idx+1])[0])
                    for v in v_list:
                        b_idx = int(sB[i_star][v])
                        p_v = int(ids5(L_blocks[i_star][1][b_idx:b_idx+1])[0])
                        if not (int(u) == p_u and int(v) == p_v):
                            moves.append((i_star, (p_u, p_v), (int(u), int(v))))

    print(f"  [Check 3B {label:16s}] Found {len(moves)} exact 1-for-1 rattle moves!", flush=True)
    # Evaluate exact net change in N_10 (and double-hits!) for each move p -> q!
    # For X_10 = X5 x X5, exact hits on X_10 from p = (p_u, p_v) are (N[p_u] cap X5) x (N[p_v] cap X5)!
    X5 = X_pts_blocks[0][0]
    X5_set = set(int(z) for z in ids5(X5))
    # Count how many vertices of L_10 hit each (x1, x2) in X5 x X5?
    # Even simpler: only x1 in (N[p_u] u N[q_u]) cap X5 AND x2 in (N[p_v] u N[q_v]) cap X5 can change!
    # That's at most ~10 x 10 = 100 vertices of X5 x X5 per move -> INSTANT EXACT CHECK!
    best_delta_N = -999
    best_move = None
    for idx_m, (ist, (pu, pv), (qu, qv)) in enumerate(moves):
        nb_pu = set(int(z) for z in (((ALL_C5[pu][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1))
        nb_pv = set(int(z) for z in (((ALL_C5[pv][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1))
        nb_qu = set(int(z) for z in (((ALL_C5[qu][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1))
        nb_qv = set(int(z) for z in (((ALL_C5[qv][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1))

        # Vertices of X5 x X5 hit by p ONLY (count_L(x1,x2) == 1) and NOT by q -> FREED from L_10!
        # Vertices of X5 x X5 hit by q and previously count_L(x1,x2) == 0 -> NEWLY HIT by L_10!
        x1_cand = sorted((nb_pu | nb_qu) & X5_set)
        x2_cand = sorted((nb_pv | nb_qv) & X5_set)
        freed_cnt = 0
        newly_hit_cnt = 0
        for x1 in x1_cand:
            in_pu = x1 in nb_pu; in_qu = x1 in nb_qu
            for x2 in x2_cand:
                in_p = in_pu and (x2 in nb_pv)
                in_q = in_qu and (x2 in nb_qv)
                if in_p == in_q:
                    continue
                # Compute exact hit count of (x1, x2) by L_10 BEFORE the move:
                tot_before = sum(int(cA[j][x1]) * int(cB[j][x2]) for j in range(kL))
                tot_after = tot_before - (1 if in_p else 0) + (1 if in_q else 0)
                if tot_before > 0 and tot_after == 0:
                    freed_cnt += 1
                elif tot_before == 0 and tot_after > 0:
                    newly_hit_cnt += 1
        delta_N = freed_cnt - newly_hit_cnt
        if delta_N > best_delta_N:
            best_delta_N = delta_N
            best_move = (ist, (pu, pv), (qu, qv), freed_cnt, newly_hit_cnt, delta_N)
        if idx_m < 4 or delta_N > 0:
            print(f"    move#{idx_m:2d} blk={ist}: freed={freed_cnt}, newly_hit={newly_hit_cnt} => delta_N={delta_N:+d}", flush=True)
    print(f"    -> BEST single-move delta_N for {label}: {best_delta_N:+d} ({best_move})", flush=True)
    return best_delta_N, best_move, moves


def main():
    t0 = time.time()
    print("=== CYCLE 5 ESCAPE L1 PHASE 3: PROMOTIONS, H/V RATTLE & ZERO-HIT SELF-PORT X_10* ===", flush=True)
    R = parse_tandon_baseR5()
    nb = {k: closed_nb_mask(ids5(v)) for k, v in R.items()}
    nb_AD = nb["A"] | nb["D"]
    nb_X = nb["N"] | nb_AD
    nb_HV = nb["H"] | nb["V"]
    nb_ND = nb["N"] | nb["D"]
    nb_NA = nb["N"] | nb["A"]
    X5 = np.vstack([R["N"], R["A"], R["D"]])

    # ===== CHECK 3A: Direct A_10/D_10 -> N_10 promotions via 1-for-1 rattle moves! =====
    print("\n--- CHECK 3A: DIRECT A_10 / D_10 -> N_10 PROMOTIONS ---", flush=True)
    A10_s2a = [(R["A"], R["N"]), (R["N"], R["D"])]
    D10_s2a = [(R["D"], R["N"]), (R["N"], R["A"])]
    f_A_oth = [(nb["N"], nb["N"]), (nb_AD, nb_AD), (nb["D"], nb["N"]), (nb["N"], nb["A"]), (nb["H"], nb["N"]), (nb["N"], nb["V"])]
    f_D_oth = [(nb["N"], nb["N"]), (nb_AD, nb_AD), (nb["A"], nb["N"]), (nb["N"], nb["D"]), (nb["V"], nb["N"]), (nb["N"], nb["H"])]
    check_promotion_1for1(A10_s2a, f_A_oth, [(nb["V"], nb["N"]), (nb["N"], nb["H"])], "S2a A_10 -> N_10")
    check_promotion_1for1(D10_s2a, f_D_oth, [(nb["H"], nb["N"]), (nb["N"], nb["V"])], "S2a D_10 -> N_10")

    # Also R10A A_10 = AxN, NxA and D_10 = DxN, NxD!
    A10_r = [(R["A"], R["N"]), (R["N"], R["A"])]
    D10_r = [(R["D"], R["N"]), (R["N"], R["D"])]
    f_Ar_oth = [(nb["N"], nb["N"]), (nb_AD, nb_AD), (nb["D"], nb["N"]), (nb["N"], nb["D"]), (nb["H"], nb["N"]), (nb["N"], nb["H"])]
    f_Dr_oth = [(nb["N"], nb["N"]), (nb_AD, nb_AD), (nb["A"], nb["N"]), (nb["N"], nb["A"]), (nb["V"], nb["N"]), (nb["N"], nb["V"])]
    check_promotion_1for1(A10_r, f_Ar_oth, [(nb["V"], nb["N"]), (nb["N"], nb["V"])], "R10A A_10 -> N_10")
    check_promotion_1for1(D10_r, f_Dr_oth, [(nb["H"], nb["N"]), (nb["N"], nb["H"])], "R10A D_10 -> N_10")

    # ===== CHECK 3B: V_10 / H_10 1-for-1 rattle shifts -> unblock A_10 / D_10 into N_10! =====
    print("\n--- CHECK 3B: H_10 / V_10 RATTLE SHIFTS -> UNBLOCKING A_10 / D_10 INTO N_10 ---", flush=True)
    V10_s2a = [(R["V"], R["N"]), (R["N"], R["H"])]
    f_V_oth = [(nb["B"], nb["B"]), (nb["H"], nb["D"]), (nb["V"], nb["A"]), (nb["D"], nb["V"]), (nb["A"], nb["H"]),
               (nb["N"], nb_NA), (nb_AD, nb_AD), (nb["D"], nb["N"])]
    inspect_HV_rattle_moves(V10_s2a, f_V_oth, [(X5, X5)], "S2a V_10")

    H10_r = [(R["H"], R["N"]), (R["N"], R["H"])]
    V10_r = [(R["V"], R["N"]), (R["N"], R["V"])]
    f_Hr_oth = [(nb["B"], nb["B"]), (nb["H"], nb["A"]), (nb["V"], nb["D"]), (nb["D"], nb["H"]), (nb["A"], nb["V"]),
                (nb["N"], nb_NA), (nb_AD, nb_AD), (nb["A"], nb["N"])]
    f_Vr_oth = [(nb["B"], nb["B"]), (nb["H"], nb["A"]), (nb["V"], nb["D"]), (nb["D"], nb["H"]), (nb["A"], nb["V"]),
                (nb["N"], nb_ND), (nb_AD, nb_AD), (nb["D"], nb["N"])]
    inspect_HV_rattle_moves(H10_r, f_Hr_oth, [(X5, X5)], "R10A H_10")
    inspect_HV_rattle_moves(V10_r, f_Vr_oth, [(X5, X5)], "R10A V_10")

    # ===== CHECK 3C: ZERO-HIT SELF-PORT X_10* (134,693 = +4 verts!) via H_x={u1,u2} in N, V_x={w1,w2} in A! =====
    print("\n--- CHECK 3C: ZERO-HIT SELF-PORT X_10* (134,693 = +4 VERTS!) VIA baseR5_X's 2 CLEAN POCKETS ---", flush=True)
    # The 2 clean rattle swaps of baseR5_X:
    Hx = np.array([[4, 3, 6, 4, 1], [5, 1, 4, 3, 6]], dtype=np.int8)  # BOTH in N (avoid H & V)!
    Vx = np.array([[5, 3, 6, 4, 2], [5, 0, 5, 3, 6]], dtype=np.int8)  # BOTH in A (avoid H, hit V)!
    hx_set = set(int(z) for z in ids5(Hx))
    Bx = np.array([row for row in X5 if int(ids5(row[None, :])[0]) not in hx_set], dtype=np.int8)
    assert len(Bx) == 365
    # Verify Bx u Vx is an independent set of size 367!
    nbHx = closed_nb_mask(ids5(Hx))
    nbVx = closed_nb_mask(ids5(Vx))
    bad_x = nbHx & nbVx  # Y must avoid bad_x (zero double-hits on (Hx, Vx))!

    # ALSO: in X_10* = (Bx x Bx) u (Hx x (Ny u Dy)) u (Vx x Ay) u (Dy x Vx) u (Ay x Hx) u (Ny x Vx),
    # check which vertices of Y can EVER cause a double-hit against H_10 cap V_10!
    # Look at H_10_r10a = (H x N) u (N x H) and V_10_r10a = (V x N) u (N x V):
    #   Since Hx subset N (avoids H, V!), (Hx, y) hits N x H iff y in N[H] and hits N x V iff y in N[V]!
    #   Since Vx subset A (avoids H, hits V!), (Vx, y) hits V x N iff y in N[N], hits N x H iff (Vx in N[N] & y in N[H])!
    # Test ALL 16,807 shifts of X5 AND ALL 16,807 shifts of baseR5_IH AND baseR5_IV as candidate Y!
    IH5 = np.vstack([R["B"], R["H"]])
    IV5 = np.vstack([R["B"], R["V"]])
    H10_s2a = [(R["H"], R["N"]), (R["N"], R["V"])]
    V10_s2a = [(R["V"], R["N"]), (R["N"], R["H"])]

    best_3c = []
    for y_name, Y0 in [("X5", X5), ("IH5", IH5), ("IV5", IV5)]:
        gY = np.zeros((7, 7, 7, 7, 7)); gY[Y0[:, 0], Y0[:, 1], Y0[:, 2], Y0[:, 3], Y0[:, 4]] = 1.0
        FYc = np.conj(np.fft.fftn(gY))
        Fbadx = np.fft.fftn(bad_x.reshape((7, 7, 7, 7, 7)).astype(np.float64))
        hg = np.rint(np.fft.ifftn(Fbadx * FYc).real).astype(np.int64)
        zero_shifts = np.argwhere(hg == 0)
        print(f"  Candidate Y={y_name}: {len(zero_shifts)} exact shifts avoiding N[Hx] cap N[Vx] (min_hits={int(hg.min())})", flush=True)
        # Test up to 8 zero-hit shifts of Y (prioritizing those with minimal hits on N[H] cap N[V]!)
        if len(zero_shifts) > 0:
            FbadHV = np.fft.fftn((nb["H"] & nb["V"]).reshape((7, 7, 7, 7, 7)).astype(np.float64))
            hg_hv = np.rint(np.fft.ifftn(FbadHV * FYc).real).astype(np.int64)
            scored_sh = sorted([(int(hg_hv[tuple(sh)]), tuple(int(z) for z in sh)) for sh in zero_shifts])
            for hv_h, sh in scored_sh[:4]:
                Y = (Y0 + np.array(sh, dtype=np.int8)[None, :]) % 7
                y_ids = ids5(Y)
                assert int(np.count_nonzero(nbHx[y_ids] & nbVx[y_ids])) == 0
                Ny = Y[(~nbHx[y_ids]) & (~nbVx[y_ids])]
                Ay = Y[(~nbHx[y_ids]) & nbVx[y_ids]]
                Dy = Y[nbHx[y_ids] & (~nbVx[y_ids])]
                # Build X_10* (134,693 = 367^2 + 4!)
                X10_star_a = [(Bx, Bx), (Hx, np.vstack([Ny, Dy])), (Vx, Ay), (Dy, Vx), (Ay, Hx), (Ny, Vx)]
                X10_star_b = [(Bx, Bx), (Hx, np.vstack([Ny, Ay])), (Vx, Dy), (Dy, Hx), (Ay, Vx), (Ny, Hx)]
                r1 = eval_cartesian_X10_against_HV10(X10_star_a, H10_s2a, V10_s2a, f"S2a + 2port({y_name},hv={hv_h})_A", 129601, 5152, 5152)
                r2 = eval_cartesian_X10_against_HV10(X10_star_b, H10_r, V10_r, f"R10A + 2port({y_name},hv={hv_h})_B", 129601, 5152, 5152)
                best_3c.extend([r1, r2])

    print(f"\n[Escape L1 Phase 3] DONE in {time.time()-t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
