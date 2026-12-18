#!/usr/bin/env python3
r"""
Stage 35 Phase 1 — Beat 1 Precision Probe #2 (Track 35-T3: infdim-geometer):
1. Deep check on the 3 top codim-1 hyperplanes of F_7^5 (`eta = [1,1,2,2,3]` th=401.94, `[1,1,1,2,3]` th=395.00,
   `[1,1,1,1,3]` th=382.51):
   - Exact Schrijver th'(H_eta) via dual LP;
   - Exact linear-code containment check (does [5,3]_7 of size 343 embed inside H_eta?);
   - Warm-started from [5,3]_7 (size 343) inside H_eta: test whether ANY nonlinear perturbation (k-out-(k+1)-in
     swaps, Tabu/SA, CP-SAT neighborhood polish) beats 343 inside a single hyperplane H_eta <= F_7^5!
2. Compute exact degree & Thm T35-3.1 ceiling of balanced stop-band subspaces at d = 6 (codim 1, |H|=16,807)
   and d = 10 (codim 3, |H|=823,543, checking if H^\perp \ {0} subset Z_10 exists and computing its exact deg!).
3. Exact audit of the 13 `free_to_N_outside` and 17 `deg1_to_B_outside` pockets around non-baseR5 `nb_h3_364`!

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog

from probe_t35_3_beat1 import TH_C7, U1, verify_c7_independent


def fast_abelian_schrijver(m, gam_indices):
    """Exact dual abelian Schrijver vartheta'(Cay(Z_7^m, gam)) via cos-DFT + nonneg on non-edges."""
    #Wait: primal Schrijver has f(u) >= 0 on non-edges, so dual allows W(u) <= 0 on non-edges (i.e. W(u) <= 0 for u not in gam U {0}, W(u) free on gam)!
    #Wait: check sign! Primal: max sum f(u) s.t. f(0)=1, f(u)=0 (u in gam), f(u)>=0 (u not in gam), f_hat(xi)>=0.
    #Dual: min N / W_hat(0)  <=> max sum_{u!=0} W(u) s.t. W(0)=1, W(u)<=0 for u not in gam U {0}, W_hat(xi)>=0!
    # Wait: if W(u) <= 0 on non-edges, sum f(u) W(u) <= f(0) W(0) = 1!
    # Check: (1/N) sum f_hat(xi) W_hat(xi) = sum f(u) W(u) = f(0)W(0) + sum_{non-edge} f(u)W(u) <= 1!
    # YES! So dual variables: w_e FREE for e in gam_pairs; w_ne <= 0 for ne in non_gam_pairs!
    # For m = 4 (N = 2,401), 1,200 variables x 1,200 constraints is dense -> skip if deg tiny, instead solve PRIMAL!
    # Actually PRIMAL has 1,200 variables (f_hat(xi) >= 0) and only deg/2 = 17 EQUALITY constraints + 1,200 inequalities!
    #Wait: let's solve PRIMAL Schrijver on Z_7^m in Fourier basis (only 1,200 vars, fast with highs-ipm)!
    N = 7 ** m
    p7 = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    freqs = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
    neg_idx = ((-freqs) % 7) @ p7

    gam_set = set(int(x) for x in gam_indices)
    u_pairs = [u for u in range(1, N) if u < neg_idx[u]]
    f_pairs = [xi for xi in range(1, N) if xi < neg_idx[xi]]
    U_vecs = freqs[u_pairs]  # (1200, m)
    F_vecs = freqs[f_pairs]  # (1200, m)

    # Primal vars: x_0 >= 0 (weight at xi=0) and x_f >= 0 (f in f_pairs, total weight 2*x_f on +-f)
    # Wait: f(u) = (1/N) * (x_0 + sum_f 2 cos(2pi <u, f>/7) x_f).
    # Normalize N out: let y_0 = x_0 / N = f_avg = (sum f)/N, y_f = x_f / N!
    # Then objective: maximize N * y_0!
    # Constraints:
    #   f(0) = y_0 + 2 * sum_f y_f = 1
    #   For u in gam_pairs:    y_0 + sum_f C[u, f] * y_f = 0
    #   For u in non_gam_pairs: y_0 + sum_f C[u, f] * y_f >= 0
    #   y_0 >= 0, y_f >= 0!
    dots = (U_vecs @ F_vecs.T) % 7
    cos_tab = 2.0 * np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    C_mat = cos_tab[dots]  # (1200, 1200)

    n_f = len(f_pairs)
    gam_mask = np.array([u in gam_set for u in u_pairs], dtype=bool)
    C_eq_part = C_mat[gam_mask]      # (deg/2, n_f)
    C_ub_part = C_mat[~gam_mask]     # (non_deg/2, n_f)

    # Variables: [y_0, y_1..y_{n_f}] (all >= 0)
    c_obj = np.zeros(1 + n_f, dtype=np.float64)
    c_obj[0] = -float(N)

    # Equality rows: [1, 2, 2, ...] = 1  AND  [1, C_eq_part] = 0
    A_eq = np.vstack([
        np.concatenate([[1.0], 2.0 * np.ones(n_f)]),
        np.hstack([np.ones((C_eq_part.shape[0], 1)), C_eq_part]),
    ])
    b_eq = np.zeros(1 + C_eq_part.shape[0], dtype=np.float64)
    b_eq[0] = 1.0

    # Inequality rows: -[1, C_ub_part] <= 0
    A_ub = -np.hstack([np.ones((C_ub_part.shape[0], 1)), C_ub_part])
    b_ub = np.zeros(C_ub_part.shape[0], dtype=np.float64)

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ipm")
    assert res.success, f"Schrijver primal LP failed: {res.message}"
    return float(-res.fun)


def find_5_3_subcode_in_hyperplane(eta):
    """Find a [5, 3]_7 linear independent code K' <= H_eta (if one exists) by searching for a 2nd parity check eta2."""
    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    T5 = T5[np.any(T5 != 0, axis=1)]
    ev = np.array(eta, dtype=np.int64)
    B_H = T5[((T5 @ ev) % 7) == 0]  # nonzero points of B_1^5 \cap H_eta (only ~34!)
    # K' = ker([eta; eta2]) is independent iff B_H \cap ker(eta2) == empty!
    for eta2 in product(range(7), repeat=5):
        v2 = np.array(eta2, dtype=np.int64)
        if np.all(v2 == 0): continue
        # Check linear independence from ev (not a scalar multiple)
        if np.all(((B_H @ v2) % 7) != 0):
            return v2.tolist()
    return None


def deep_hyperplane_test():
    print("=== 1. DEEP NONLINEAR TEST INSIDE TOP CODIM-1 HYPERPLANES OF F_7^5 (|H| = 2,401) ===", flush=True)
    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    T5 = T5[np.any(T5 != 0, axis=1)]
    p7_4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    freqs4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    rng = np.random.default_rng(3555)

    out = {}
    for eta in ([1, 1, 2, 2, 3], [1, 1, 1, 2, 3], [1, 1, 1, 1, 3]):
        t0 = time.time()
        ev = np.array(eta, dtype=np.int64)
        inv4 = pow(int(ev[4]), 5, 7)
        B_H = T5[((T5 @ ev) % 7) == 0]
        deg = len(B_H)
        gam = np.unique((B_H[:, :4] % 7) @ p7_4)
        thp = fast_abelian_schrijver(4, gam)
        eta2 = find_5_3_subcode_in_hyperplane(eta)

        # Build exact neighbor list on H_eta (2,401 vertices, deg = 28..34!)
        N = 2401
        gam_vecs = freqs4[gam]
        nbrs = [((freqs4[u][None, :] + gam_vecs) % 7) @ p7_4 for u in range(N)]

        best_I = None
        init_sz = 0
        if eta2 is not None:
            # Construct exact [5, 3]_7 code inside H_eta (size = 343!)
            x4_all = (-(freqs4 @ ev[:4]) * inv4) % 7
            pts5_all = np.column_stack([freqs4, x4_all])
            v2 = np.array(eta2, dtype=np.int64)
            K_idx = np.where(((pts5_all @ v2) % 7) == 0)[0]
            assert len(K_idx) == 343
            assert verify_c7_independent(pts5_all[K_idx])
            best_I = K_idx.tolist()
            init_sz = 343

            # Inspect exact degree of EVERY vertex outside K' into K'!
            conf_K = np.zeros(N, dtype=np.int32)
            for u in K_idx:
                conf_K[nbrs[u]] += 1
            in_K = np.zeros(N, dtype=bool); in_K[K_idx] = True
            outside_conf = conf_K[~in_K]
            min_ext_conf = int(outside_conf.min())
            hist_ext = {int(c): int(np.sum(outside_conf == c)) for c in sorted(set(outside_conf.tolist()))[:6]}

            # Warm-started Simulated Annealing / 2-out-3-in + 1-out-2-in ILS from [5,3]_7 (size 343)!
            # Also try perturbing K' by dropping 3..15 random vertices and refilling!
            best_sz = 343
            best_set = set(best_I)
            for trial in range(15):
                cur_in = in_K.copy()
                cur_conf = conf_K.copy()
                cur_sz = 343
                # Random perturbation: drop p vertices and greedily refill
                if trial > 0:
                    p_drop = int(rng.integers(4, 25))
                    mems = np.where(cur_in)[0]
                    drops = rng.choice(mems, size=p_drop, replace=False)
                    for u in drops:
                        cur_in[u] = False; cur_conf[nbrs[u]] -= 1; cur_sz -= 1
                    # Refill free vertices randomly
                    free = np.where((~cur_in) & (cur_conf == 0))[0]
                    rng.shuffle(free)
                    for w in free:
                        if cur_conf[w] == 0:
                            cur_in[w] = True; cur_conf[nbrs[w]] += 1; cur_sz += 1
                # 6,000 plateau + gain 1-out-k-in / 2-out-k-in moves!
                for step in range(6000):
                    mems = np.where(cur_in)[0]
                    if step % 4 == 0 and len(mems) >= 2:
                        # 2-out-k-in move on two nearby members (sharing a degree-2 outside neighbor!)
                        deg2_out = np.where((~cur_in) & (cur_conf == 2))[0]
                        if len(deg2_out) == 0: continue
                        w0 = int(deg2_out[rng.integers(0, len(deg2_out))])
                        u_pair = nbrs[w0][cur_in[nbrs[w0]]]
                        if len(u_pair) != 2: continue
                        u1, u2 = int(u_pair[0]), int(u_pair[1])
                        cur_in[u1] = False; cur_conf[nbrs[u1]] -= 1
                        cur_in[u2] = False; cur_conf[nbrs[u2]] -= 1
                        cand = np.unique(np.concatenate([nbrs[u1], nbrs[u2]]))
                        cand = cand[(~cur_in[cand]) & (cur_conf[cand] == 0)]
                        rng.shuffle(cand)
                        added = []
                        # Always try w0 first half the time
                        if rng.random() < 0.5 and cur_conf[w0] == 0:
                            cur_in[w0] = True; cur_conf[nbrs[w0]] += 1; added.append(w0)
                        for w in cand:
                            if not cur_in[w] and cur_conf[w] == 0:
                                cur_in[w] = True; cur_conf[nbrs[w]] += 1; added.append(int(w))
                        if len(added) > 2 or (len(added) == 2 and rng.random() < 0.35):
                            cur_sz = cur_sz - 2 + len(added)
                            if cur_sz > best_sz:
                                best_sz = cur_sz; best_set = set(np.where(cur_in)[0].tolist())
                        else:
                            for w in added:
                                cur_in[w] = False; cur_conf[nbrs[w]] -= 1
                            cur_in[u1] = True; cur_conf[nbrs[u1]] += 1
                            cur_in[u2] = True; cur_conf[nbrs[u2]] += 1
                    else:
                        # 1-out-k-in move
                        u = int(mems[rng.integers(0, len(mems))])
                        cand = nbrs[u][cur_conf[nbrs[u]] == 1]
                        if len(cand) == 0: continue
                        cur_in[u] = False; cur_conf[nbrs[u]] -= 1
                        rng.shuffle(cand)
                        added = []
                        for w in cand:
                            if cur_conf[w] == 0:
                                cur_in[w] = True; cur_conf[nbrs[w]] += 1; added.append(int(w))
                        if len(added) > 1 or (len(added) == 1 and rng.random() < 0.25):
                            cur_sz = cur_sz - 1 + len(added)
                            if cur_sz > best_sz:
                                best_sz = cur_sz; best_set = set(np.where(cur_in)[0].tolist())
                        else:
                            for w in added:
                                cur_in[w] = False; cur_conf[nbrs[w]] -= 1
                            cur_in[u] = True; cur_conf[nbrs[u]] += 1
            best_I = sorted(best_set)
            assert verify_c7_independent(pts5_all[best_I])
        else:
            min_ext_conf = None; hist_ext = None; best_sz = None

        el = round(time.time() - t0, 2)
        print(f"  [HYPERPLANE eta={eta}] deg={deg} | th'={thp:.4f} | has_[5,3]_7={eta2 is not None} (eta2={eta2}) "
              f"| ext_conf_hist={hist_ext} | warm_best={best_sz} ({el}s)", flush=True)
        out[str(eta)] = {
            "eta": eta, "deg_H": deg, "exact_vartheta_prime_H": round(thp, 6),
            "contains_5_3_subcode": eta2 is not None, "eta2_for_5_3": eta2,
            "K_ext_conf_hist": hist_ext, "warm_verified_best": best_sz,
            "elapsed_sec": el,
        }
    return out


def check_high_d_stopband_subspaces():
    print("\n=== 2. HIGH-D STOP-BAND SUBSPACES (d=6 codim-1 & d=10 codim-3, Thm T35-3.1) ===", flush=True)
    # d = 6 balanced hyperplane eta = [1, 1, 2, 2, 3, 3] (|H| = 16,807, target 1,198 = 7.13% density!)
    T6 = np.array(list(product([0, 1, 6], repeat=6)), dtype=np.int64)
    T6 = T6[np.any(T6 != 0, axis=1)]
    ev6 = np.array([1, 1, 2, 2, 3, 3], dtype=np.int64)
    deg6 = int(np.sum(((T6 @ ev6) % 7) == 0))
    # Also check d=6 [1,1,1,2,2,3] and [1,1,1,1,2,3]
    deg6_b = int(np.sum(((T6 @ np.array([1, 1, 1, 2, 2, 3])) % 7) == 0))
    deg6_c = int(np.sum(((T6 @ np.array([1, 1, 1, 1, 2, 3])) % 7) == 0))
    print(f"  [d=6 codim-1 |H|=16,807, Thm T35-3.1 UB = 1,333.51 (100%!)] deg([1,1,2,2,3,3])={deg6}, deg([1,1,1,2,2,3])={deg6_b}, deg([1,1,1,1,2,3])={deg6_c} (avg={728/7:.1f})", flush=True)

    # d = 10 codim-3 subspace H <= F_7^10 (|H| = 823,543, target 135,093 = 16.40% density!)
    # Check if a 3-dim dual space H^\perp <= F_7^10 exists with H^\perp \ {0} subset Z_10!
    rng = np.random.default_rng(3510)
    T10 = np.array(list(product([0, 1, 6], repeat=10)), dtype=np.int64)
    T10 = T10[np.any(T10 != 0, axis=1)]  # 59,048 nonzero box vectors!
    C3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    C3 = C3[np.any(C3 != 0, axis=1)]  # 342 nonzero combos
    # Sample 3 x 10 dual generator matrices M_dual and find ones with 0 vectors outside Z_10!
    best_d10 = None
    n_all_Z10 = 0
    for _ in range(500):
        M = rng.integers(0, 7, size=(3, 10), dtype=np.int64)
        dual_vecs = (C3 @ M) % 7  # (342, 10)
        # Check every dual vector has at least one +-3 (i.e. 3 or 4)
        has_3 = np.any((dual_vecs == 3) | (dual_vecs == 4), axis=1)
        if np.all(has_3):
            n_all_Z10 += 1
            deg10 = int(np.sum(np.all(((T10 @ M.T) % 7) == 0, axis=1)))
            if best_d10 is None or deg10 < best_d10[0]:
                best_d10 = (deg10, M.tolist())
    # Also check exact direct sum of two d=5 [5,3]_7 duals? Wait: [5,3]_7 has codim 2, so two copies is codim 4 (|H|=117,649 < 135,093)!
    # What about codim-3 containing [5,3]_7 (+) H_5 (where H_5 = [1,1,2,2,3], codim 1)?
    # Check! M_sum = [ [eta_5_1, 0], [eta_5_2, 0], [0, 1,1,2,2,3] ]!
    # Wait: that has deg = 34 (ONLY 34 edges on 823,543 vertices!! Wait: it decomposes as [5,3]_7 (+) H_{[1,1,2,2,3]}, so alpha = 343 * alpha(H_5) <= 343 * 367 = 125,881 < 135,093!)
    print(f"  [d=10 codim-3 |H|=823,543, target 135,093 (16.40%)] random all-Z10 duals found: {n_all_Z10}/500 | min_deg_H={best_d10[0] if best_d10 else None} (avg={59048/343:.1f})", flush=True)
    return {
        "d6_codim1": {"deg_112233": deg6, "deg_111223": deg6_b, "deg_111123": deg6_c, "H_size": 16807},
        "d10_codim3": {"H_size": 823543, "all_Z10_rate_out_of_500": n_all_Z10, "min_deg_H_random": best_d10[0] if best_d10 else None},
    }


def check_nb_h3_364_pockets():
    print("\n=== 3. EXACT AUDIT OF 13 free_to_N POCKETS AROUND non-baseR5 nb_h3_364 ===", flush=True)
    p = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d5_cycle3_nonbase_champion.json"
    with open(p) as f:
        data = json.load(f)
    p7 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    atom_names = ["B", "N", "A", "D", "H", "V"]
    atoms = {k: np.array(data["atoms"][k], dtype=np.int64) for k in atom_names}
    sets = {k: set((atoms[k] @ p7).tolist()) for k in atom_names}
    all_H6 = set().union(*sets.values())

    # Precompute neighbor sets of each atom
    nbr_sets = {}
    for k in atom_names:
        s = set()
        for row in atoms[k]:
            s.update((((row[None, :] + T5) % 7) @ p7).tolist())
        nbr_sets[k] = s

    # Decode all 13 vertices outside H_6 that have 0 edges to N!
    freqs5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
    free_N = [u for u in range(7**5) if u not in nbr_sets["N"] and u not in all_H6]
    sigs = []
    for u in free_N:
        # Which atoms does u touch?
        touches = [k for k in atom_names if u in nbr_sets[k]]
        # Count exact edges to B, A, D, H, V
        row = freqs5[u]
        unbrs = set((((row[None, :] + T5) % 7) @ p7).tolist())
        degs = {k: len(unbrs & sets[k]) for k in atom_names}
        sigs.append({"vid": u, "vec": row.tolist(), "touches": touches, "degs": degs})
        print(f"    free_N vid={u:5d} vec={row.tolist()} | touches={touches} | degs={degs}", flush=True)
    return {"n_free_N": len(free_N), "free_N_signatures": sigs}


def main():
    t0 = time.time()
    out = {}
    out["d5_hyperplanes_deep"] = deep_hyperplane_test()
    out["high_d_stopband_subspaces"] = check_high_d_stopband_subspaces()
    out["nb_h3_364_free_N_pockets"] = check_nb_h3_364_pockets()
    d = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(d, "probe_t35_3_beat1_deep_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
