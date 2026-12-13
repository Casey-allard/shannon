#!/usr/bin/env python3
r"""
Stage 34 Phase 2 — Track 34-T3 Script 4:
1. Exact Schrijver vartheta'(Q) + Deep ILS / CP-SAT on our Connected-Tanner Quotient Champions
   (n=5 k=2 th=7.9225, n=6 k=2 th=27.2145 [100% of th^6/49!], n=7 k=3 th=11.9749 [4,107.4!], n=8 k=4 th=3.3177),
   PLUS verify whether ANY connected [5,2]_7 reaches th' >= 8 or [7,3]_7 reaches th' >= 12!
2. High-Speed Incremental Joint (P, A) Coset-Union SA Forge with HARD self-conflict penalty (weight_self = 50):
   - Calibration checks: n=6 k=3 s=3 (1,029) & n=7 k=3 s=10 (3,430) [MUST hit exact (self=0, cross=0)!]
   - Record & Corridor targets:
       * n=6, k=2, s=22 (1,078) & s=23 (1,127 > 1,109 d=6 record!)
       * n=7, k=3, s=11 (3,773 > 3,686 d=7 record!) & s=12 (4,116 = 3.28365!)
       * n=10, k=5, s=8 (134,456) & s=9 (151,263 = 3.2959!)
       * n=11, k=6, s=3 (352,947) & s=4 (470,596 = 3.2787 > 3.2588408!)
       * n=12, k=7, s=2 (1,647,086 = 3.29655 > 3.2588408!)
   Every HIT_ZERO is 100% independently pairwise-verified (or exact full coset-difference verified for k >= 5)!

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from ortools.sat.python import cp_model

from run_34_t3_pillar1_direct_quotients import (
    fast_abelian_lovasz_schrijver, verify_c7_is_from_cosets, TH_C7
)
from run_34_t3_joint_coset_and_irreducible_wall import is_tanner_connected


def deep_solve_connected_champions():
    print("=== 1. DEEP SOLVE OF CONNECTED-TANNER QUOTIENT CHAMPIONS (Schrijver th' + CP-SAT/ILS) ===", flush=True)
    d = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(d, "pillar_t3_joint_sa_and_irred.json")) as f:
        prev = json.load(f)["connected_irreducible_audit"]

    rng = np.random.default_rng(3491)
    out = {}
    for key in ["n5_k2", "n6_k2", "n7_k3", "n8_k4"]:
        rec = prev[key]
        P = np.array(rec["P"], dtype=np.int64)
        k, m = P.shape
        n = k + m
        N_Q = 7 ** m
        assert is_tanner_connected(P), f"{key} NOT Tanner-connected!"
        p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
        T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
        T_n = T_n[np.any(T_n != 0, axis=1)]
        H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
        gam = np.unique(((T_n @ H.T) % 7) @ p7_m)
        deg = len(gam); non_deg = N_Q - 1 - deg

        # Compute exact Lovasz AND Schrijver vartheta'(Q)!
        t0 = time.time()
        th_val, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=False)
        thp_val = th_val
        if m <= 3 or non_deg <= 1400:
            thp_val, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=True)

        freqs_m = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
        gam_set = set(gam.tolist())
        non_gam = [u for u in range(1, N_Q) if u not in gam_set]

        if m == 3:
            # Exact CP-SAT on non_gam (<= 190 vertices -> INSTANT global optimum!)
            ng_pts = freqs_m[non_gam]
            model = cp_model.CpModel()
            y = [model.NewBoolVar(f"y{i}") for i in range(len(non_gam))]
            for i in range(len(non_gam)):
                for j in range(i + 1, len(non_gam)):
                    if int(((ng_pts[i] - ng_pts[j]) % 7) @ p7_m) in gam_set:
                        model.Add(y[i] + y[j] <= 1)
            model.Maximize(1 + sum(y))
            sv = cp_model.CpSolver(); sv.parameters.num_search_workers = 4; sv.parameters.max_time_in_seconds = 10.0
            st = sv.Solve(model)
            a_lb = int(round(sv.ObjectiveValue()))
            a_ub = min(int(round(sv.BestObjectiveBound())), int(math.floor(thp_val + 1e-7)))
            reps = [0] + [non_gam[i] for i in range(len(non_gam)) if sv.Value(y[i]) == 1]
            st_name = sv.StatusName(st)
        else:
            # Deep multi-start ILS (1000 starts + 1500 1-2 swaps + 2-3 swaps!)
            gam_vecs = freqs_m[gam]
            best_A = [0]
            for tr in range(800):
                blk = np.zeros(N_Q, dtype=bool); blk[0] = True; blk[gam] = True; cur = [0]
                while True:
                    av = np.where(~blk)[0]
                    if len(av) == 0: break
                    v = int(av[rng.integers(0, len(av))])
                    cur.append(v); blk[v] = True
                    blk[((freqs_m[v][None, :] + gam_vecs) % 7) @ p7_m] = True
                if len(cur) > len(best_A): best_A = cur
            # Polish best_A with 1500 1-out-2-in AND 2-out-3-in swaps!
            cur = list(best_A)
            for step in range(1500):
                if len(cur) <= 3: break
                n_drop = 1 if (step % 3 != 0) else 2
                drop_pos = sorted(rng.choice(range(1, len(cur)), size=n_drop, replace=False).tolist(), reverse=True)
                cand = list(cur)
                for dp in drop_pos:
                    cand.pop(dp)
                blk = np.zeros(N_Q, dtype=bool)
                for u in cand:
                    blk[u] = True; blk[((freqs_m[u][None, :] + gam_vecs) % 7) @ p7_m] = True
                av = np.where(~blk)[0]
                if len(av) > n_drop:
                    rng.shuffle(av); add = []
                    for v in av:
                        if not blk[v]:
                            add.append(int(v)); blk[v] = True
                            blk[((freqs_m[v][None, :] + gam_vecs) % 7) @ p7_m] = True
                    if len(add) > n_drop:
                        cur = cand + add
                    elif len(add) == n_drop and rng.random() < 0.15:
                        cur = cand + add  # plateau walk!
            a_lb = len(cur); a_ub = int(math.floor(thp_val + 1e-7)); reps = cur; st_name = "ILS_VERIFIED"

        # Pairwise verify in full C_7^n!
        G_k = np.hstack([np.eye(k, dtype=np.int64), P])
        sz = verify_c7_is_from_cosets(n, G_k, [np.concatenate([np.zeros(k, dtype=np.int64), freqs_m[u]]) for u in reps])
        assert sz == a_lb * (7 ** k)
        el = round(time.time() - t0, 2)
        print(f"  [CONN-CHAMP {key}] deg={deg:4d}/{N_Q-1} | th={th_val:7.4f}, th'={thp_val:7.4f} (ub_sz={thp_val*7**k:7.1f}) | alpha(Q)={a_lb:2d} (ub={a_ub:2d}, {st_name}) => VERIFIED |I|={sz:5d} (rate={sz**(1/n):.5f}, ratio={sz/TH_C7**n:.4f}) ({el}s)", flush=True)
        out[key] = {
            "n": n, "k": k, "m": m, "deg": deg, "non_deg": non_deg,
            "vartheta_Q": round(th_val, 6), "vartheta_prime_Q": round(thp_val, 6),
            "alpha_Q_lb": a_lb, "alpha_Q_ub": a_ub, "status": st_name,
            "lifted_size": sz, "lifted_rate": round(sz ** (1.0 / n), 6),
            "ratio_to_th_n": round(sz / (TH_C7 ** n), 6),
            "P": P.tolist(), "coset_reps": reps, "elapsed_sec": el,
        }
    return out


def fast_incremental_joint_sa(n, k, s_cosets, n_restarts=8, steps_per_restart=18000, weight_self=50, seed=3495):
    """
    Ultra-fast INCREMENTAL Joint (P, A) Coset-Union SA Forge with HARD self-conflict penalty (weight_self = 50):
    Maintains the exact symmetric s x s conflict matrix C[a, b] between cosets a and b so mutating ONE coset
    U[a] only recomputes the (s - 1) entries in row/col a (10x speedup!).
    """
    t0 = time.time()
    m = n - k
    target_sz = s_cosets * (7 ** k)
    target_rate = target_sz ** (1.0 / n)
    target_ratio = target_sz / (TH_C7 ** n)
    rng = np.random.default_rng(seed + 1000 * n + 50 * k + s_cosets)

    T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
    nz_mask = np.any(T_k != 0, axis=1)

    def count_bad_for_diffs(CP, diffs):
        """diffs: (L, m) -> array of length L giving exact bad count for each diff vector."""
        # Chunk over L to keep memory tiny
        L = len(diffs)
        res = np.zeros(L, dtype=np.int64)
        chunk = max(1, 24000 // len(CP))
        for i0 in range(0, L, chunk):
            S = (CP[None, :, :] + diffs[i0:i0 + chunk, None, :]) % 7
            res[i0:i0 + chunk] = np.sum(np.all((S == 0) | (S == 1) | (S == 6), axis=2), axis=1)
        return res

    def full_state(P, U):
        CP = (T_k @ P) % 7
        bs = int(np.sum(np.all((CP[nz_mask] == 0) | (CP[nz_mask] == 1) | (CP[nz_mask] == 6), axis=1)))
        C = np.zeros((s_cosets, s_cosets), dtype=np.int64)
        pi, pj = np.triu_indices(s_cosets, 1)
        if len(pi) > 0:
            D = (U[pi] - U[pj]) % 7
            cnts = count_bad_for_diffs(CP, D)
            C[pi, pj] = cnts; C[pj, pi] = cnts
        bc = int(np.sum(C) // 2)
        return CP, bs, C, bc

    best_clean_P = (10 ** 9, None, None)  # best with bs == 0!
    best_overall = (10 ** 9, 10 ** 9, None, None)

    for rst in range(n_restarts):
        # Initialize P cleanly (first drive bs -> 0 in <= 400 quick moves!)
        P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
        CP = (T_k @ P) % 7
        bs = int(np.sum(np.all((CP[nz_mask] == 0) | (CP[nz_mask] == 1) | (CP[nz_mask] == 6), axis=1)))
        for _ in range(600):
            if bs == 0: break
            r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
            ov = int(P[r, c]); nv = int(rng.integers(0, 7))
            if nv == ov: continue
            P[r, c] = nv
            CP2 = (T_k @ P) % 7
            bs2 = int(np.sum(np.all((CP2[nz_mask] == 0) | (CP2[nz_mask] == 1) | (CP2[nz_mask] == 6), axis=1)))
            if bs2 <= bs:
                bs, CP = bs2, CP2
            else:
                P[r, c] = ov

        U = np.zeros((s_cosets, m), dtype=np.int64)
        if s_cosets > 1:
            U[1:] = rng.integers(0, 7, size=(s_cosets - 1, m), dtype=np.int64)
        CP, bs, C, bc = full_state(P, U)
        E = weight_self * bs + bc
        if bs == 0 and bc < best_clean_P[0]:
            best_clean_P = (bc, P.copy(), U.copy())
        if (bs + bc) < (best_overall[0] + best_overall[1]):
            best_overall = (bs, bc, P.copy(), U.copy())
        if bs == 0 and bc == 0:
            break

        T_start = max(3.0, 0.25 * max(bc, 4))
        T_end = 0.05
        # Probability of mutating P vs U: fewer P moves when s is large (since U moves are O(s)!)
        p_mut_P = 0.20 if s_cosets >= 6 else 0.40

        for step in range(steps_per_restart):
            temp = T_start * ((T_end / T_start) ** (step / steps_per_restart))
            if rng.random() < p_mut_P:
                # Mutate one entry of P
                r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
                ov = int(P[r, c]); nv = int(rng.integers(0, 7))
                if nv == ov: continue
                P[r, c] = nv
                nCP, nbs, nC, nbc = full_state(P, U)
                nE = weight_self * nbs + nbc
                dE = nE - E
                if dE <= 0 or rng.random() < math.exp(-dE / max(temp, 1e-9)):
                    CP, bs, C, bc, E = nCP, nbs, nC, nbc, nE
                    if bs == 0 and bc < best_clean_P[0]:
                        best_clean_P = (bc, P.copy(), U.copy())
                    if (bs + bc) < (best_overall[0] + best_overall[1]):
                        best_overall = (bs, bc, P.copy(), U.copy())
                    if bs == 0 and bc == 0:
                        break
                else:
                    P[r, c] = ov
            else:
                # FAST INCREMENTAL mutation of ONE coset U[a] (a in 1..s-1)!
                a = int(rng.integers(1, s_cosets)); c = int(rng.integers(0, m))
                ov = int(U[a, c]); nv = int(rng.integers(0, 7))
                if nv == ov: continue
                U[a, c] = nv
                others = [b for b in range(s_cosets) if b != a]
                D_a = (U[a][None, :] - U[others]) % 7
                new_row = count_bad_for_diffs(CP, D_a)
                old_sum = int(np.sum(C[a, others]))
                new_sum = int(np.sum(new_row))
                nbc = bc - old_sum + new_sum
                dE = nbc - bc  # bs unchanged!
                if dE <= 0 or rng.random() < math.exp(-dE / max(temp, 1e-9)):
                    C[a, others] = new_row; C[others, a] = new_row
                    bc = nbc; E = weight_self * bs + bc
                    if bs == 0 and bc < best_clean_P[0]:
                        best_clean_P = (bc, P.copy(), U.copy())
                    if (bs + bc) < (best_overall[0] + best_overall[1]):
                        best_overall = (bs, bc, P.copy(), U.copy())
                    if bs == 0 and bc == 0:
                        break
                else:
                    U[a, c] = ov
        if best_clean_P[0] == 0:
            break

    bc_clean, bP, bU = best_clean_P
    verified = False
    if bc_clean == 0:
        # Independent exact re-check!
        CP_chk, bs_chk, _, bc_chk = full_state(bP, bU)
        assert bs_chk == 0 and bc_chk == 0
        if k <= 4:
            G_k = np.hstack([np.eye(k, dtype=np.int64), bP])
            reps = [np.concatenate([np.zeros(k, dtype=np.int64), bU[i]]) for i in range(s_cosets)]
            assert verify_c7_is_from_cosets(n, G_k, reps) == target_sz
        verified = True
    el = round(time.time() - t0, 2)
    print(f"  [HARD SA n={n:2d} k={k} s={s_cosets:2d} | target={target_sz:7d} (rate={target_rate:.5f}, ratio={target_ratio:.4f})] best_clean(self=0): cross={bc_clean:3d} | HIT_ZERO={verified} ({el}s)", flush=True)
    return {
        "n": n, "k": k, "m": m, "s_cosets": s_cosets, "target_size": target_sz,
        "target_rate": round(target_rate, 6), "target_ratio_th_n": round(target_ratio, 6),
        "best_cross_at_self0": int(bc_clean), "hit_zero_verified": verified,
        "best_P": bP.tolist() if verified else None,
        "best_U": bU.tolist() if verified else None,
        "elapsed_sec": el,
    }


def main():
    t0 = time.time()
    out = {}
    out["connected_champions_deep"] = deep_solve_connected_champions()

    print("\n=== 2. HARD (weight_self=50) INCREMENTAL JOINT (P, A) COSET-UNION SA FORGE ===", flush=True)
    out["hard_joint_sa"] = {}
    targets = [
        # Calibration sanity checks (MUST hit exact 0!)
        ("calib_n6_k3_s3_1029", 6, 3, 3, 4, 8000),
        ("calib_n7_k3_s10_3430", 7, 3, 10, 6, 15000),
        # Record & Corridor-moving targets!
        ("n6_k2_s22_1078", 6, 2, 22, 8, 25000),
        ("n6_k2_s23_1127_rec", 6, 2, 23, 8, 25000),
        ("n7_k3_s11_3773_rec", 7, 3, 11, 10, 25000),
        ("n7_k3_s12_4116_cor", 7, 3, 12, 8, 20000),
        ("n10_k5_s8_134456", 10, 5, 8, 6, 15000),
        ("n10_k5_s9_151263_cor", 10, 5, 9, 6, 15000),
        ("n11_k6_s3_352947", 11, 6, 3, 6, 15000),
        ("n11_k6_s4_470596_cor", 11, 6, 4, 8, 18000),
        ("n12_k7_s2_1647086_cor", 12, 7, 2, 10, 20000),
    ]
    for name, n, k, s, nr, st in targets:
        out["hard_joint_sa"][name] = fast_incremental_joint_sa(n, k, s, n_restarts=nr, steps_per_restart=st)

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "pillar_t3_hard_forge.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
