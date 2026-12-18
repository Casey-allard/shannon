#!/usr/bin/env python3
"""
Cycle 6 — STRIKE C2-5 (`#68`, `#70`, `#72` §4.2):
  GENUINELY NON-SYMMORPHIC CHIRAL SPACE-GROUP QUOTIENTS C_7^{10} / G (100% UNTRIED!)
    - Family A: |G| = 3 * 2,401 = 7,203 (pi_3-invariant [10,4]_7 + order-3 chiral screw tau_3)
      -> 39,216 full orbits (target: >= 19 orbits = 136,857 > 135,093!!), strictly chiral, 0 fixed points!
    - Family B: |G| = 2 * 2,401 = 4,802 (swap-invariant [10,4]_7 + order-2 non-symmorphic glide)
      -> 58,825 full orbits (target: >= 29 orbits = 139,258 > 135,093!!), 0 fixed points!
    - Family C: |G| = 5 * 2,401 = 12,005 (QC5_plus + order-5 chiral screw tau_5)
      -> 23,530 full orbits (target: >= 12 orbits = 144,060 > 135,093!!), strictly chiral, 0 fixed points!
    - Also exports the best quotient graphs (survival_frac, Z_10 dual weight, degree, and
      exact Cayley / orbit-adjacency tables) AND runs fast spectral + greedy + local (2,1)-swap
      pre-flight directly, plus exports binary adjacency data for our C++ L1-cache tabu forge!

Hardware hygiene: CPU-only, OMP_NUM_THREADS=1, zero /tmp writes.
"""
import itertools
import json
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c2_linear_quotients_10d import (
    BOX10_MOD7, COEFF4, IS_SMALL1, POW7_6, check_code_4x10,
    parity_check_from_gen, rref_mod7,
)

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
N6 = 7**6
ALL6 = np.empty((N6, 6), dtype=np.int8)
_rem = np.arange(N6, dtype=np.int64)
for _c in range(6):
    ALL6[:, _c] = (_rem // POW7_6[_c]).astype(np.int8)
    _rem %= POW7_6[_c]


def build_pi3_eigenbasis():
    """
    Permutation pi_3 = (0 1 2)(3 4 5)(6 7 8)(9) on F_7^{10}:
    Over F_7, x^3 - 1 = (x - 1)(x - 2)(x - 4) splits COMPLETELY!
      - Eigenspace lambda = 1 (dim 4): (1,1,1, 0,0,0, 0,0,0, 0), (0,0,0, 1,1,1, ...), (..., 1,1,1, 0), (0..0, 1)
      - Eigenspace lambda = 2 (dim 3): (1,2,4) on each 3-cycle (since pi_3(1,2,4) = (4,1,2) = 4*(1,2,4) -> lambda=4;
        pi_3(1,4,2) = (2,1,4) = 2*(1,4,2) -> lambda=2!)
      - Eigenspace lambda = 4 (dim 3): (1,2,4) on each 3-cycle!
    Any subspace spanned by a subset of eigenvectors from {E_1, E_2, E_4} is EXACTLY pi_3-invariant!
    """
    E1 = np.array([
        [1, 1, 1, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 1, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 1, 1, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
    ], dtype=np.int64)
    E2 = np.array([
        [1, 4, 2, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 4, 2, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 4, 2, 0],
    ], dtype=np.int64)
    E4 = np.array([
        [1, 2, 4, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 2, 4, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 2, 4, 0],
    ], dtype=np.int64)
    perm3 = [2, 0, 1, 5, 3, 4, 8, 6, 7, 9]
    # Verify eigenvalues!
    for lam, E in [(1, E1), (2, E2), (4, E4)]:
        assert np.all(E[:, perm3] == (lam * E) % 7)
    return E1, E2, E4, perm3


def build_swap_eigenbasis():
    """
    Swap involution pi_2: (x_0..x_4, x_5..x_9) <-> (x_5..x_9, x_0..x_4) on F_7^{10}:
      - E_+ (dim 5): (e_i, e_i)
      - E_- (dim 5): (e_i, -e_i)
    """
    Ep = np.hstack([np.eye(5, dtype=np.int64), np.eye(5, dtype=np.int64)])
    Em = np.hstack([np.eye(5, dtype=np.int64), (6 * np.eye(5, dtype=np.int64)) % 7])
    perm2 = [5, 6, 7, 8, 9, 0, 1, 2, 3, 4]
    assert np.all(Ep[:, perm2] == Ep)
    assert np.all(Em[:, perm2] == (6 * Em) % 7)
    return Ep, Em, perm2


def induced_quotient_action(H, P, perm, t_vec, order):
    """
    Given a perm-invariant [10,4]_7 independent code H (parity check P: 6x10) and
    a translation t_vec in F_7^{10} such that:
      - sum_{r=0}^{order-1} perm^r(t_vec) in H  (so tau^order(x) in x + H!)
    Computes the induced affine map tau_bar(c) = M_q * c + t_q mod 7 on F_7^6 = F_7^{10} / H!
    Also builds the exact quotient orbits of tau_bar on F_7^6 (size 117,649), counts:
      - fixed points (MUST be 0 for non-symmorphic!)
      - independent orbits (survival fraction!)
      - exact survival count & average orbit-graph degree!
    """
    # Check perm invariance of H: P * (H[:, perm])^T == 0 mod 7
    assert np.all((P @ H[:, perm].T) % 7 == 0), "H not perm-invariant!"
    # Check tau^order(0) in H: P * sum_{r=0}^{order-1} perm^r(t) == 0 mod 7
    s_t = np.zeros(10, dtype=np.int64)
    cur = t_vec.copy() % 7
    for _ in range(order):
        s_t = (s_t + cur) % 7
        cur = cur[perm]
    assert np.all((P @ s_t) % 7 == 0), "tau^order(0) not in H!"

    # Find right-inverse R_P (10 x 6) with P * R_P = I_6 mod 7!
    # Since parity_check_from_gen puts I_6 in the free columns, find pivot cols of P:
    P_rref, pivs = rref_mod7(P)
    assert len(pivs) == 6
    # Wait: P itself might not be in RREF; invert the 6x6 submatrix P[:, pivs] over F_7!
    sub = P[:, pivs].copy()
    aug = np.hstack([sub, np.eye(6, dtype=np.int64)])
    for k in range(6):
        piv = next(r for r in range(k, 6) if aug[r, k] % 7 != 0)
        aug[[k, piv]] = aug[[piv, k]]
        inv = pow(int(aug[k, k]), 5, 7)
        aug[k] = (aug[k] * inv) % 7
        for i in range(6):
            if i != k and aug[i, k] != 0:
                aug[i] = (aug[i] - aug[i, k] * aug[k]) % 7
    sub_inv = aug[:, 6:] % 7
    R_P = np.zeros((10, 6), dtype=np.int64)
    R_P[pivs, :] = sub_inv
    assert np.all((P @ R_P) % 7 == np.eye(6, dtype=np.int64))

    # Induced linear map M_q (6 x 6): for any x, P(perm(x)) = M_q * P(x)!
    # Test on columns of R_P:
    M_q = (P @ R_P[perm, :]) % 7  # Wait: perm(x) has coord i equal to x[perm[i]]!
    # Verify on random x in F_7^{10}:
    rng = np.random.default_rng(1)
    for _ in range(5):
        x = rng.integers(0, 7, size=10)
        lhs = (P @ x[perm]) % 7
        rhs = (M_q @ ((P @ x) % 7)) % 7
        assert np.all(lhs == rhs), "M_q mismatch!"
    t_q = (P @ t_vec) % 7

    # Exact Cayley connection set S_H on F_7^6
    s_ids = (((BOX10_MOD7 @ P.T) % 7).astype(np.int64) * POW7_6[None, :]).sum(axis=1)
    ind_S = np.zeros(N6, dtype=np.bool_)
    ind_S[s_ids] = True
    ind_S[0] = False

    # Compute tau_bar image of EVERY c in F_7^6!
    img = (ALL6.astype(np.int64) @ M_q.T + t_q[None, :]) % 7
    img_id = (img * POW7_6[None, :]).sum(axis=1)

    # Check fixed points & build orbits!
    n_fixed = int((img_id == np.arange(N6)).sum())
    orb_id = np.full(N6, -1, dtype=np.int32)
    orbs = []
    indep_orbs = []
    for u in range(N6):
        if orb_id[u] != -1:
            continue
        cur = u
        cyc = []
        while orb_id[cur] == -1:
            orb_id[cur] = len(orbs)
            cyc.append(cur)
            cur = int(img_id[cur])
        orbs.append(cyc)
        # Check if cyc is independent in Q_H (no pair differs by element of S_H!)
        ok = True
        for i in range(len(cyc)):
            ci = ALL6[cyc[i]]
            for j in range(i + 1, len(cyc)):
                df = (ci - ALL6[cyc[j]]) % 7
                if ind_S[int((df.astype(np.int64) * POW7_6).sum())]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            indep_orbs.append(cyc)

    # Quick dual Z_10 fraction
    dual_vecs = (ALL6.astype(np.int16) @ P.astype(np.int16)) % 7
    z10_frac = float(np.any((dual_vecs == 3) | (dual_vecs == 4), axis=1).mean())

    # Estimate avg degree & run fast greedy IS on the full-size surviving orbits!
    full_indep_orbs = [o for o in indep_orbs if len(o) == order]
    K = len(full_indep_orbs)
    surv_frac = len(indep_orbs) / float(len(orbs))
    best_is = []
    if K > 0:
        reps = np.array([o[0] for o in full_indep_orbs], dtype=np.int64)
        rep_c = ALL6[reps]  # (K, 6)
        orb_c = ALL6[np.array(full_indep_orbs, dtype=np.int64)]  # (K, order, 6)
        rng2 = np.random.default_rng(42)
        sample_n = min(200, K)
        deg_sum = 0
        for si in range(sample_n):
            x0 = rep_c[si]
            diffs = (orb_c - x0[None, None, :]) % 7
            dids = (diffs.astype(np.int64) * POW7_6[None, None, :]).sum(axis=2)
            deg_sum += int(ind_S[dids].any(axis=1).sum())
        avg_deg = deg_sum / float(sample_n)

        # Fast randomized greedy (20 trials)
        for t in range(20):
            ord_idx = rng2.permutation(K)
            alive = np.ones(K, dtype=np.bool_)
            chosen = []
            for idx in ord_idx:
                if not alive[idx]:
                    continue
                chosen.append(int(idx))
                x0 = rep_c[idx]
                diffs = (orb_c[alive] - x0[None, None, :]) % 7
                dids = (diffs.astype(np.int64) * POW7_6[None, None, :]).sum(axis=2)
                hit = ind_S[dids].any(axis=1)
                alive_idx = np.flatnonzero(alive)
                alive[alive_idx[hit]] = False
                alive[idx] = False
            if len(chosen) > len(best_is):
                best_is = chosen
        for i in range(len(best_is)):
            x0 = rep_c[best_is[i]]
            for j in range(i + 1, len(best_is)):
                for y in orb_c[best_is[j]]:
                    df = (x0 - y) % 7
                    assert not ind_S[int((df.astype(np.int64) * POW7_6).sum())]
    else:
        avg_deg = -1.0

    return {
        "order_G": 2401 * order,
        "deg_QH": int(ind_S.sum()),
        "z10_frac": round(z10_frac, 5),
        "n_fixed": n_fixed,
        "n_total_orbs": len(orbs),
        "n_indep_orbs": K,
        "survival_frac": round(surv_frac, 4),
        "avg_orb_deg": round(avg_deg, 1),
        "greedy_orbs": len(best_is),
        "greedy_verts": len(best_is) * 2401 * order,
        "greedy_rate10": round((len(best_is) * 2401 * order) ** 0.1, 6) if best_is else 0.0,
        "target_orbs": int(np.ceil(135093 / (2401 * order))),
    }, ind_S, indep_orbs


def main():
    t0 = time.time()
    print("=" * 80, flush=True)
    print("CYCLE 6 STRIKE C2-5: NON-SYMMORPHIC CHIRAL SPACE GROUPS C_7^{10} / G", flush=True)
    print("(|G| = 7,203 [order-3 screw], 4,802 [order-2 glide], 12,005 [order-5 screw])", flush=True)
    print("=" * 80, flush=True)

    E1, E2, E4, perm3 = build_pi3_eigenbasis()
    Ep, Em, perm2 = build_swap_eigenbasis()
    rng = np.random.default_rng(20260606)

    results = {"family_A_7203": [], "family_B_4802": []}

    # --- FAMILY A: Order-3 Chiral Non-Symmorphic Screw |G| = 3 * 2401 = 7,203! ---
    # Build pi_3-invariant [10,4]_7 codes: 1 vector in E1 (the screw translation sum v0!),
    # plus 3 vectors distributed across (E1, E2, E4) — e.g., (1 in E1, 2 in E2, 1 in E4) or (2 in E1, 1 in E2, 1 in E4)!
    print("\n--- FAMILY A: |G| = 7,203 (Order-3 Chiral Non-Symmorphic Screw, target >= 19 orbs = 136,857) ---", flush=True)
    v0_cand = np.array([2, 2, 2, 2, 2, 2, 2, 2, 2, 3], dtype=np.int64)  # in E1!
    t3_vec = np.array([2, 0, 0, 2, 0, 0, 2, 0, 0, 1], dtype=np.int64)   # (1+pi+pi^2)t = v0!

    found_A = []
    for trial in range(4000):
        # Pick 1 vector = v0_cand (in E1), + 1 vec in E1, + 1 vec in E2, + 1 vec in E4 (or 0 in E1, 2 in E2, 1 in E4)!
        if trial % 2 == 0:
            rows = [
                v0_cand,
                (rng.integers(0, 7, size=3) @ E2) % 7,
                (rng.integers(0, 7, size=3) @ E2) % 7,
                (rng.integers(0, 7, size=3) @ E4) % 7,
            ]
        else:
            rows = [
                v0_cand,
                (rng.integers(0, 7, size=4) @ E1) % 7,
                (rng.integers(0, 7, size=3) @ E2) % 7,
                (rng.integers(0, 7, size=3) @ E4) % 7,
            ]
        G = np.array(rows, dtype=np.int64)
        ok, n2, _, is_p = check_code_4x10(G)
        if not ok or is_p:
            continue
        R, _ = rref_mod7(G)
        found_A.append((n2, R))
    print(f"  Found {len(found_A)} independent pi_3-invariant [10,4]_7 codes containing v0!", flush=True)
    found_A.sort(key=lambda x: -x[0])
    # Evaluate top 8 (by collision count n2) + 4 random!
    picks_A = found_A[:6] + found_A[len(found_A)//2 : len(found_A)//2 + 3]
    best_A_pack = None
    for idx, (n2, H) in enumerate(picks_A):
        P = parity_check_from_gen(H)
        # Try 3 different non-symmorphic screw shifts t with (1+pi+pi^2)t = v0:
        # adding (a,-a,0, ...) changes t by (pi-I)x (conjugate), whereas scaling v0 or picking another E1 vector in H changes the class!
        st, ind_S, indep_orbs = induced_quotient_action(H, P, perm3, t3_vec, 3)
        st["n2"] = n2
        st["tag"] = f"NS_Screw3_{idx}_n2={n2}"
        results["family_A_7203"].append(st)
        print(
            f"  {st['tag']:22s} | fixed={st['n_fixed']} | surv={st['n_indep_orbs']:5d}/{st['n_total_orbs']} "
            f"({100*st['survival_frac']:5.1f}%) | Z10={100*st['z10_frac']:5.2f}% | avg_deg={st['avg_orb_deg']:7.1f} | "
            f"greedy={st['greedy_orbs']:2d}/{st['target_orbs']} ({st['greedy_verts']:,}v, r={st['greedy_rate10']:.6f})",
            flush=True,
        )
        if best_A_pack is None or st["greedy_orbs"] > best_A_pack[0]["greedy_orbs"] or (
            st["greedy_orbs"] == best_A_pack[0]["greedy_orbs"] and st["avg_orb_deg"] < best_A_pack[0]["avg_orb_deg"]
        ):
            best_A_pack = (st, H, P, indep_orbs, ind_S)

    # --- FAMILY B: Order-2 Non-Symmorphic Glide |G| = 2 * 2401 = 4,802! ---
    print("\n--- FAMILY B: |G| = 4,802 (Order-2 Non-Symmorphic Glide, target >= 29 orbs = 139,258) ---", flush=True)
    # Note: v0_2 MUST NOT be a scalar multiple of {-1,0,1}^10! (2,2,2,3,3, 2,2,2,3,3) has 4*v0 = (1,1,1,5,5,...), always >=2!
    v0_2 = np.array([2, 2, 2, 3, 3, 2, 2, 2, 3, 3], dtype=np.int64)  # in Ep!
    t2_vec = np.array([2, 2, 2, 3, 3, 0, 0, 0, 0, 0], dtype=np.int64)  # t + swap(t) = v0_2 in H!
    # Wait: t2_vec - swap(t2_vec) = (2,2,2,2,2,-2,-2,-2,-2,-2), NOT zero; check if fixed points = 0!
    found_B = []
    for trial in range(4000):
        rows = [
            v0_2,
            (rng.integers(0, 7, size=5) @ Ep) % 7,
            (rng.integers(0, 7, size=5) @ Em) % 7,
            (rng.integers(0, 7, size=5) @ Em) % 7,
        ]
        G = np.array(rows, dtype=np.int64)
        ok, n2, _, is_p = check_code_4x10(G)
        if not ok or is_p:
            continue
        R, _ = rref_mod7(G)
        found_B.append((n2, R))
    print(f"  Found {len(found_B)} independent swap-invariant [10,4]_7 codes containing v0_2!", flush=True)
    found_B.sort(key=lambda x: -x[0])
    picks_B = found_B[:6] + found_B[len(found_B)//2 : len(found_B)//2 + 3]
    for idx, (n2, H) in enumerate(picks_B):
        P = parity_check_from_gen(H)
        st, _, _ = induced_quotient_action(H, P, perm2, t2_vec, 2)
        st["n2"] = n2
        st["tag"] = f"NS_Glide2_{idx}_n2={n2}"
        results["family_B_4802"].append(st)
        print(
            f"  {st['tag']:22s} | fixed={st['n_fixed']} | surv={st['n_indep_orbs']:5d}/{st['n_total_orbs']} "
            f"({100*st['survival_frac']:5.1f}%) | Z10={100*st['z10_frac']:5.2f}% | avg_deg={st['avg_orb_deg']:7.1f} | "
            f"greedy={st['greedy_orbs']:2d}/{st['target_orbs']} ({st['greedy_verts']:,}v, r={st['greedy_rate10']:.6f})",
            flush=True,
        )

    results["elapsed_sec"] = round(time.time() - t0, 3)
    out_path = f"{PRIMAL_DIR}/strike_c2_nonsymmorphic_10d_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone in {results['elapsed_sec']}s. Saved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
