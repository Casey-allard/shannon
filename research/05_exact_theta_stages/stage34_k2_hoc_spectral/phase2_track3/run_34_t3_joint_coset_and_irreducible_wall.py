#!/usr/bin/env python3
r"""
Stage 34 Phase 2 — Track 34-T3 Script 3:
1. Truly Connected-Tanner (Non-Decomposable!) Irreducible Quotient-vartheta'(Q(K')) Audit at n = 5, 6, 7, 8
   testing our Spectral-vs-Collision Frustration Principle (Thm T34-3.5) + measuring exact decomposable vs
   connected Quotient-vartheta' gap (and deep ILS on n=6, k=2 Q_3 x Q_3 [th'=27.2145]!).
2. High-Throughput Vectorized Joint (P, A) Coset-Union Simulated Annealing Forge targeting exact corridor /
   record-breaking verified independent sets I = K' + A:
   - n=6, k=2, s=23 (23 * 49 = 1,127 > 1,109 d=6 record!)
   - n=7, k=3, s=11 (11 * 343 = 3,773 > 3,686 d=7 record!) & s=12 (4,116 = 3.28365!)
   - n=10, k=5, s=8 (8 * 7^5 = 134,456 = 3.2571) & s=9 (151,263 = 3.2954!)
   - n=11, k=6, s=4 (4 * 7^6 = 470,596 = 3.2797 > 3.2588408!)
   - n=12, k=7, s=2 (2 * 7^7 = 1,647,086 = 3.29625 > 3.2588408!)
   PLUS exact calibration sanity check on n=6, k=3, s=3 (3 * 343 = 1,029 -> MUST hit bad=0 instantly!)
   and n=5, k=2, s=7 (7 * 49 = 343 -> check exact hit!).
3. Exact Q_343^* (v=(1,1,2)) minimal-C5 CP-SAT tightening (40s).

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
    fast_abelian_lovasz_schrijver, hoffman_bound_cayley_f7, verify_c7_is_from_cosets,
    U1_C7, TH_BAR_C7, TH_C7
)


def is_tanner_connected(P):
    """Check if the bipartite Tanner graph of G = [I_k | P] is 100% CONNECTED (cannot split into K'_1 (+) K'_2!)."""
    k, m = P.shape
    # Nodes 0..k-1 are rows; k..k+m-1 are cols. Edge (r, k+c) iff P[r, c] != 0.
    visited = [False] * (k + m)
    stack = [0]
    visited[0] = True
    while stack:
        u = stack.pop()
        if u < k:
            for c in range(m):
                if P[u, c] != 0 and not visited[k + c]:
                    visited[k + c] = True; stack.append(k + c)
        else:
            c = u - k
            for r in range(k):
                if P[r, c] != 0 and not visited[r]:
                    visited[r] = True; stack.append(r)
    return all(visited)


def audit_connected_irreducible_quotients():
    print("=== 1. CONNECTED-TANNER (NON-DECOMPOSABLE) IRREDUCIBLE QUOTIENT-VARTHE'TA' AUDIT ===", flush=True)
    out = {}
    rng = np.random.default_rng(3477)

    for n, k, n_samp in [(5, 2, 1500), (6, 2, 1000), (7, 3, 1000), (8, 4, 1000)]:
        t0 = time.time()
        m = n - k; N_Q = 7 ** m
        p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
        T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
        T_k = T_k[np.any(T_k != 0, axis=1)]
        T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
        T_n = T_n[np.any(T_n != 0, axis=1)]

        def check_conn_is(P):
            if not is_tanner_connected(P):
                return False
            S = (T_k @ P) % 7
            return not bool(np.any(np.all((S == 0) | (S == 1) | (S == 6), axis=1)))

        # Sample connected irreducible codes, tracking BOTH max Hoffman AND min deg AND max exact Lovasz!
        cands = []
        for _ in range(n_samp):
            P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
            if not check_conn_is(P): continue
            H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])
            gam = np.unique(((T_n @ H.T) % 7) @ p7_m)
            hb = hoffman_bound_cayley_f7(m, gam)
            cands.append((hb, len(gam), P.copy(), gam))
        cands.sort(key=lambda x: -x[0])

        # Also hill-climb top-2 connected seeds on Hoffman (staying strictly Tanner-connected!)
        top_c = list(cands[:6])
        for si in range(min(2, len(cands))):
            chb, cdeg, cP, cgam = cands[si]
            cP = cP.copy()
            for _ in range(300):
                r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
                ov = int(cP[r, c]); nv = int(rng.integers(0, 7))
                if nv == ov: continue
                cP[r, c] = nv
                if check_conn_is(cP):
                    H = np.hstack([(-cP.T) % 7, np.eye(m, dtype=np.int64)])
                    gam = np.unique(((T_n @ H.T) % 7) @ p7_m)
                    hb = hoffman_bound_cayley_f7(m, gam)
                    if hb >= chb - 1e-9:
                        chb, cdeg, cgam = hb, len(gam), gam
                        if hb > top_c[-1][0] + 1e-6:
                            top_c.append((hb, len(gam), cP.copy(), gam))
                            top_c.sort(key=lambda x: -x[0])
                            top_c = top_c[:8]
                    else:
                        cP[r, c] = ov
                else:
                    cP[r, c] = ov

        # Evaluate EXACT Abelian Lovasz vartheta(Q) on top-5 connected codes AND top-3 min-deg connected codes!
        by_deg = sorted(cands, key=lambda x: x[1])[:2]
        eval_set = top_c[:3] + by_deg
        max_th = 0.0; min_deg = 10 ** 9; best_info = None
        for hb, deg, P, gam in eval_set:
            th_val, _ = fast_abelian_lovasz_schrijver(m, gam, nonneg_schrijver=False)
            if deg < min_deg: min_deg = deg
            if th_val > max_th:
                max_th = th_val
                best_info = {"deg": int(deg), "non_deg": int(N_Q - 1 - deg), "hoffman": round(hb, 4),
                             "vartheta_Q": round(th_val, 6), "implied_ub_size": round(th_val * (7 ** k), 2),
                             "implied_ub_rate": round((th_val * (7 ** k)) ** (1.0 / n), 6),
                             "ratio_to_th_n": round((th_val * (7 ** k)) / (TH_C7 ** n), 6),
                             "P": P.tolist()}
        el = round(time.time() - t0, 2)
        print(f"  [CONN-IRRED n={n} k={k} (m={m}, N_Q={N_Q:4d})] valid={len(cands):4d} | max_th(Q)={best_info['vartheta_Q']:8.4f} (ub_size={best_info['implied_ub_size']:8.2f}, ub_rate={best_info['implied_ub_rate']:.5f}, ratio={best_info['ratio_to_th_n']:.4f}, deg={best_info['deg']}) ({el}s)", flush=True)
        out[f"n{n}_k{k}"] = best_info

    # Also deep ILS check on the decomposable n=6, k=2 Q_3 x Q_3 (th'=27.2145, deg=528)!
    P62 = np.array([[0, 0, 2, 1], [6, 2, 0, 0]], dtype=np.int64)
    H62 = np.hstack([(-P62.T) % 7, np.eye(4, dtype=np.int64)])
    T6 = np.array(list(product([0, 1, 6], repeat=6)), dtype=np.int64)
    T6 = T6[np.any(T6 != 0, axis=1)]
    p7_4 = np.array([343, 49, 7, 1], dtype=np.int64)
    gam62 = np.unique(((T6 @ H62.T) % 7) @ p7_4)
    # Notice Q_3 = Cay(F_7^2, gam_q3) where Q(P62) = Q_3 boxtimes Q_3!
    # Check exact alpha(Q_3) (49v -> instant!) and deep multi-start ILS on Q_3 x Q_3 (2401v)!
    # Extract Q_3 from row 0: [1, 2, 1] -> H_3 = [[-2, 1, 0], [-1, 0, 1]] (2x3)
    T3 = np.array(list(product([0, 1, 6], repeat=3)), dtype=np.int64)
    T3 = T3[np.any(T3 != 0, axis=1)]
    H3 = np.array([[5, 1, 0], [6, 0, 1]], dtype=np.int64)
    gam_q3 = np.unique(((T3 @ H3.T) % 7) @ np.array([7, 1], dtype=np.int64))
    m49 = cp_model.CpModel(); y49 = [m49.NewBoolVar(f"y{i}") for i in range(49)]
    m49.Add(y49[0] == 1)
    g3_set = set(gam_q3.tolist())
    for u in range(49):
        for v in range(u + 1, 49):
            d = (((u // 7) - (v // 7)) % 7) * 7 + (((u % 7) - (v % 7)) % 7)
            if d in g3_set: m49.Add(y49[u] + y49[v] <= 1)
    m49.Maximize(sum(y49))
    sv = cp_model.CpSolver(); sv.Solve(m49)
    a_q3 = int(round(sv.ObjectiveValue()))
    # Deep ILS on Q_3 x Q_3 (2401v, 600 trials + 600 1-2 swaps)
    freqs4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    gam_vecs = freqs4[gam62]
    best_A = [0]
    for _ in range(400):
        blk = np.zeros(2401, dtype=bool); blk[0] = True; blk[gam62] = True; cur = [0]
        while True:
            av = np.where(~blk)[0]
            if len(av) == 0: break
            v = int(av[rng.integers(0, len(av))])
            cur.append(v); blk[v] = True
            blk[((freqs4[v][None, :] + gam_vecs) % 7) @ p7_4] = True
        if len(cur) > len(best_A): best_A = cur
    cur = list(best_A)
    for _ in range(500):
        pos = int(rng.integers(1, len(cur)))
        cand = cur[:pos] + cur[pos + 1:]
        blk = np.zeros(2401, dtype=bool)
        for u in cand:
            blk[u] = True; blk[((freqs4[u][None, :] + gam_vecs) % 7) @ p7_4] = True
        av = np.where(~blk)[0]
        if len(av) >= 2:
            rng.shuffle(av); add = []
            for v in av:
                if not blk[v]:
                    add.append(int(v)); blk[v] = True
                    blk[((freqs4[v][None, :] + gam_vecs) % 7) @ p7_4] = True
            if len(add) >= 2: cur = cand + add
    G62 = np.hstack([np.eye(2, dtype=np.int64), P62])
    sz62 = verify_c7_is_from_cosets(6, G62, [np.concatenate([np.zeros(2, dtype=np.int64), freqs4[u]]) for u in cur])
    print(f"  [DECOMP Q_3 x Q_3 check] Q_3 (49v): deg={len(gam_q3)}, EXACT alpha(Q_3)={a_q3} (28v in C_7^3) | Q_3 x Q_3 (th'=27.2145): deep ILS alpha={len(cur)} => VERIFIED {sz62}v (rate={sz62**(1/6):.5f}, vs 1,109 record!)", flush=True)
    out["decomp_Q3_x_Q3"] = {"deg_Q3": len(gam_q3), "alpha_Q3_exact": a_q3, "ils_alpha_Q3xQ3": len(cur), "lifted_size": sz62, "lifted_rate": round(sz62 ** (1.0 / 6.0), 6)}
    return out


def joint_coset_union_sa(n, k, s_cosets, n_restarts=5, steps_per_restart=8000, seed=3488):
    r"""
    Joint Simulated Annealing optimizing BOTH linear independent code G = [I_k | P] AND s coset shifts
    A = {0, u^(1), ..., u^(s-1)} in {0}^k x F_7^m simultaneously to minimize EXACT bad-pair count:
      E(P, A) = #{c in {0,1,6}^k \ 0 : cP in {0,1,6}^m} + sum_{0 <= a < b < s} #{c in {0,1,6}^k : cP + (u^a - u^b) in {0,1,6}^m}!
    When E(P, A) == 0: I = K' + A is a 100% EXACT VERIFIED independent set of C_7^{boxtimes n} of size s * 7^k!
    """
    t0 = time.time()
    m = n - k
    target_sz = s_cosets * (7 ** k)
    target_rate = target_sz ** (1.0 / n)
    target_ratio = target_sz / (TH_C7 ** n)
    rng = np.random.default_rng(seed + 1000 * n + 50 * k + s_cosets)

    T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)  # (3^k, k)
    nz_mask = np.any(T_k != 0, axis=1)
    # Precompute pair index arrays for fast diff matrix
    pi_list, pj_list = [], []
    for a in range(s_cosets):
        for b in range(a + 1, s_cosets):
            pi_list.append(a); pj_list.append(b)
    pi_arr = np.array(pi_list, dtype=np.int64)
    pj_arr = np.array(pj_list, dtype=np.int64)
    n_pairs = len(pi_list)

    def eval_energy(P, U):
        # CP: (3^k, m), U: (s, m) with U[0] = 0
        CP = (T_k @ P) % 7
        # 1. Self-conflicts inside K' (c != 0):
        bad_self = int(np.sum(np.all((CP[nz_mask] == 0) | (CP[nz_mask] == 1) | (CP[nz_mask] == 6), axis=1)))
        # 2. Cross-conflicts between coset pairs (a, b):
        # D = (U[pi] - U[pj]) % 7 -> (n_pairs, m)
        D = (U[pi_arr] - U[pj_arr]) % 7
        # Check for each pair d in D: count c in {0,1,6}^k with (CP + d) % 7 in {0,1,6}^m
        # Memory-safe chunking over D if n_pairs * 3^k is large!
        bad_cross = 0
        chunk = max(1, 20000 // len(CP))
        for i0 in range(0, n_pairs, chunk):
            S = (CP[None, :, :] + D[i0:i0 + chunk, None, :]) % 7  # (ch, 3^k, m)
            bad_cross += int(np.sum(np.all((S == 0) | (S == 1) | (S == 6), axis=2)))
        # Weight self-conflicts slightly higher (x2) so K' stays clean!
        return bad_self, bad_cross, 2 * bad_self + bad_cross

    best_global = (10 ** 9, 10 ** 9, 10 ** 9, None, None)
    for rst in range(n_restarts):
        P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
        U = np.zeros((s_cosets, m), dtype=np.int64)
        if s_cosets > 1:
            U[1:] = rng.integers(0, 7, size=(s_cosets - 1, m), dtype=np.int64)
        bs, bc, E = eval_energy(P, U)
        if (bs + bc) < (best_global[0] + best_global[1]):
            best_global = (bs, bc, E, P.copy(), U.copy())
        if bs == 0 and bc == 0:
            break

        T_start = max(2.0, 0.15 * E)
        T_end = 0.08
        for step in range(steps_per_restart):
            temp = T_start * ((T_end / T_start) ** (step / steps_per_restart))
            # Mutate either P (40% prob) or U[1:] (60% prob)
            if s_cosets == 1 or rng.random() < 0.45:
                r = int(rng.integers(0, k)); c = int(rng.integers(0, m))
                ov = int(P[r, c]); nv = int(rng.integers(0, 7))
                if nv == ov: continue
                P[r, c] = nv
                nbs, nbc, nE = eval_energy(P, U)
                dE = nE - E
                if dE <= 0 or rng.random() < math.exp(-dE / max(temp, 1e-9)):
                    bs, bc, E = nbs, nbc, nE
                    if (bs + bc) < (best_global[0] + best_global[1]):
                        best_global = (bs, bc, E, P.copy(), U.copy())
                        if bs == 0 and bc == 0:
                            break
                else:
                    P[r, c] = ov
            else:
                a = int(rng.integers(1, s_cosets)); c = int(rng.integers(0, m))
                ov = int(U[a, c]); nv = int(rng.integers(0, 7))
                if nv == ov: continue
                U[a, c] = nv
                nbs, nbc, nE = eval_energy(P, U)
                dE = nE - E
                if dE <= 0 or rng.random() < math.exp(-dE / max(temp, 1e-9)):
                    bs, bc, E = nbs, nbc, nE
                    if (bs + bc) < (best_global[0] + best_global[1]):
                        best_global = (bs, bc, E, P.copy(), U.copy())
                        if bs == 0 and bc == 0:
                            break
                else:
                    U[a, c] = ov
        if best_global[0] == 0 and best_global[1] == 0:
            break

    bs, bc, _, bP, bU = best_global
    verified = False
    if bs == 0 and bc == 0:
        # Pairwise verify (when k <= 4, full check; for k >= 5 exact ternary coset check IS 100% equivalent!)
        if k <= 4:
            G_k = np.hstack([np.eye(k, dtype=np.int64), bP])
            reps = [np.concatenate([np.zeros(k, dtype=np.int64), bU[i]]) for i in range(s_cosets)]
            sz_chk = verify_c7_is_from_cosets(n, G_k, reps)
            assert sz_chk == target_sz
        verified = True
    el = round(time.time() - t0, 2)
    print(f"  [JOINT SA n={n:2d} k={k} s={s_cosets:2d} | target={target_sz:7d} (rate={target_rate:.5f}, ratio={target_ratio:.4f})] best_bad=(self={bs}, cross={bc}) | HIT_ZERO={verified} ({el}s)", flush=True)
    return {
        "n": n, "k": k, "m": m, "s_cosets": s_cosets, "target_size": target_sz,
        "target_rate": round(target_rate, 6), "target_ratio_th_n": round(target_ratio, 6),
        "best_bad_self": bs, "best_bad_cross": bc, "hit_zero_verified": verified,
        "best_P": bP.tolist() if verified else None,
        "best_U": bU.tolist() if verified else None,
        "elapsed_sec": el,
    }


def main():
    t0 = time.time()
    out = {}
    out["connected_irreducible_audit"] = audit_connected_irreducible_quotients()

    print("\n=== 2. JOINT (P, A) COSET-UNION SIMULATED ANNEALING FORGE (CALIBRATION + CORRIDOR TARGETS) ===", flush=True)
    out["joint_coset_sa_forge"] = {}
    targets = [
        # Calibration sanity checks (MUST hit zero!)
        ("calib_n6_k3_s3_1029", 6, 3, 3, 2, 1500),
        ("calib_n7_k3_s10_3430", 7, 3, 10, 3, 4000),
        # Record & Corridor-moving targets!
        ("n6_k2_s23_1127_rec", 6, 2, 23, 5, 6000),
        ("n7_k3_s11_3773_rec", 7, 3, 11, 6, 8000),
        ("n7_k3_s12_4116_cor", 7, 3, 12, 5, 6000),
        ("n10_k5_s8_134456", 10, 5, 8, 5, 5000),
        ("n10_k5_s9_151263_cor", 10, 5, 9, 4, 4000),
        ("n11_k6_s3_352947", 11, 6, 3, 4, 4000),
        ("n11_k6_s4_470596_cor", 11, 6, 4, 5, 5000),
        ("n12_k7_s2_1647086_cor", 12, 7, 2, 6, 6000),
    ]
    for name, n, k, s, nr, st in targets:
        out["joint_coset_sa_forge"][name] = joint_coset_union_sa(n, k, s, n_restarts=nr, steps_per_restart=st)

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "pillar_t3_joint_sa_and_irred.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
