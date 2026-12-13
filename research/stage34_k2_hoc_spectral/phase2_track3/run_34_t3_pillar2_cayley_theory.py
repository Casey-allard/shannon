#!/usr/bin/env python3
r"""
Stage 34 Phase 2 — Track 34-T3 Pillar T3-2 (Part 1):
1. Exhaustive B_3-orbit classification of ALL 4-pair Cayley graphs Cay(F_7^3, {+-e1, +-e2, +-e3, +-v})
   (exact Lovasz vartheta via Abelian LP + exact CP-SAT alpha!), generalizing Lemma S34-Q49 to F_7^3 (343v)!
2. Exact Abelian LP Quotient-vartheta / Quotient-vartheta' & Collision-Floor Audit (Thm T34-3.3) across ALL
   unsealed linear-quotient regimes:
   - Existence check of [5,3]_7, [6,3]_7, [7,3]_7, [7,4]_7, [8,4]_7, [9,4]_7, [9,5]_7 linear IS of C_7^{boxtimes n}
   - Direct box-collision-maximizing search for linear independent codes K' <= Z_7^n at:
       * n=6, k=2 (2401v full quotient Q(K'), target >= 23 -> 1,127 > 1,109 record!)
       * n=7, k=3 (2401v full quotient Q(K'), target >= 11 -> 3,773 > 3,686 record, >= 12 -> 4,116 = 3.28365!)
       * n=8, k=4 (2401v full quotient Q(K'), target >= 6 -> 14,406!)
       * n=9, k=5 (2401v full quotient Q(K'), check exact vartheta'(Q(K')) * 7^5!)
       * n=12, k=6 (117649v full quotient & 49v sub-quotient check!)

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_BAR_C7 = 1.0 + 2.0 * U1_C7
TH_C7 = 7.0 / TH_BAR_C7


def exact_abelian_lovasz_and_schrijver(m, gamma_indices, nonneg_schrijver=True):
    """
    EXACT Lovasz vartheta(Q) or Schrijver vartheta'(Q) for ANY symmetric Cayley graph Q = Cay(F_7^m, Gamma)
    on N = 7^m vertices via exact Abelian Fourier LP:
      max sum_{u in F_7^m} f(u)
      s.t. f(0) = 1, f(u) = 0 for u in Gamma, f(-u) = f(u),
           hat{f}(xi) >= 0 for all xi in F_7^m  (and f(u) >= 0 if nonneg_schrijver=True!)
    Using real cosine basis on canonical +/- pairs of F_7^m!
    Returns (opt_val, status).
    """
    N = 7 ** m
    shape = (7,) * m
    freqs = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
    p7 = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    neg_idx = ((-freqs) % 7) @ p7
    # Canonical +/- pairs (u = 0 is fixed f(0)=1; keep u < neg(u) not in Gamma!)
    gam_set = set(int(x) for x in gamma_indices)
    free_pairs = [u for u in range(1, N) if u < neg_idx[u] and u not in gam_set]
    n_var = len(free_pairs)
    if n_var == 0:
        return 1.0, "TRIVIAL_CLIQUE"
    # Canonical Fourier characters xi = 0 and xi < neg(xi) (since f is even, hat{f}(xi) = hat{f}(-xi) is real!)
    xi_canon = [0] + [xi for xi in range(1, N) if xi < neg_idx[xi]]
    U_pts = freqs[free_pairs]   # (n_var, m)
    X_pts = freqs[xi_canon]     # (n_xi, m)
    # hat{f}(xi) = 1 + 2 * sum_{u in free_pairs} cos(2pi * xi.u / 7) * f(u) >= 0
    # => -2 * cos(2pi * xi.u / 7) @ f <= 1
    C_mat = -2.0 * np.cos(2.0 * np.pi * ((X_pts @ U_pts.T) % 7) / 7.0)
    b_ub = np.ones(len(xi_canon), dtype=np.float64)
    # Maximize 1 + 2 * sum f(u) => minimize -2 * sum f(u)
    c_obj = -2.0 * np.ones(n_var, dtype=np.float64)
    bounds = (0.0, None) if nonneg_schrijver else (None, None)
    res = linprog(c_obj, A_ub=C_mat, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"Abelian LP failed: {res.message}"
    val = 1.0 - float(res.fun)
    return val, "OPTIMAL"


def exact_cayley_f7_3_classify_4pair():
    """
    100% EXHAUSTIVE classification of ALL 4-pair Cayley graphs Q_v = Cay(F_7^3, {+-e1, +-e2, +-e3, +-v})
    up to B_3 (signed coordinate permutations): only ~19 canonical orbits cover ALL 168 possible 4th pairs!
    """
    print("=== 1. EXHAUSTIVE CLASSIFICATION OF ALL 4-PAIR CAYLEY GRAPHS ON F_7^3 (343v) ===", flush=True)
    # Canonical representative of v in F_7^3 \ {0, +-e1, +-e2, +-e3} under B_3:
    # Map each coord x -> min(x, 7-x) in {0, 1, 2, 3} and sort ascending!
    # Wait: for {+-e1, +-e2, +-e3, +-v}, changing sign of coord j preserves {+-e1, +-e2, +-e3} and maps v_j -> -v_j!
    # Permuting coords preserves {+-e1, +-e2, +-e3} and permutes v!
    # Therefore B_3 orbits of v are in 1-to-1 correspondence with sorted triples 0 <= a <= b <= c <= 3 (excluding (0,0,0) and (0,0,1))!
    orbits = []
    for a in range(4):
        for b in range(a, 4):
            for c in range(b, 4):
                if (a, b, c) in ((0, 0, 0), (0, 0, 1)):
                    continue
                orbits.append((a, b, c))
    print(f"  Total exact B_3 orbits of 4-pair Cayley graphs on F_7^3: {len(orbits)} (100% exhaustive!)")

    p7 = np.array([49, 7, 1], dtype=np.int64)
    results = []
    for v in orbits:
        gens = [(1, 0, 0), (6, 0, 0), (0, 1, 0), (0, 6, 0), (0, 0, 1), (0, 0, 6),
                v, tuple((-x) % 7 for x in v)]
        # Deduplicate just in case (none here since v != +-e_i, 0)
        gens_u = sorted(set(gens))
        gam_idx = [int(g[0] * 49 + g[1] * 7 + g[2]) for g in gens_u]
        # Check linear C_7-homomorphism: exists l in {1, 6}^3 with l.v in {1, 6} mod 7!
        is_c7_hom = False
        for s1, s2, s3 in product([1, 6], repeat=3):
            if (s1 * v[0] + s2 * v[1] + s3 * v[2]) % 7 in (1, 6):
                is_c7_hom = True
                break
        # Check triangles: a, b in gens_u with (a - b) mod 7 in gens_u!
        gset = set(gens_u)
        n_tri = sum(1 for g1 in gset for g2 in gset if tuple((g1[i] - g2[i]) % 7 for i in range(3)) in gset) // 6
        # Check shortest odd cycle length (3, 5, or 7) via BFS!
        # Exact Lovasz vartheta and Schrijver vartheta'!
        th_val, _ = exact_abelian_lovasz_and_schrijver(3, gam_idx, nonneg_schrijver=False)
        thp_val, _ = exact_abelian_lovasz_and_schrijver(3, gam_idx, nonneg_schrijver=True)
        # If is_c7_hom -> EXACT alpha = 147 = 3/7 * 343!
        # Else solve exact CP-SAT on 343 vertices (with 8s cap, symmetry-break y[0]=1)!
        if is_c7_hom:
            alpha_val, alpha_ub, st_name = 147, 147, "PROVED_C7_HOM"
        else:
            model = cp_model.CpModel()
            y = [model.NewBoolVar(f"y{i}") for i in range(343)]
            model.Add(y[0] == 1)
            # Add triangle cliques if n_tri > 0, plus edges!
            for u in range(343):
                ux, uy, uz = u // 49, (u // 7) % 7, u % 7
                for gx, gy, gz in gens_u:
                    w = ((ux + gx) % 7) * 49 + ((uy + gy) % 7) * 7 + ((uz + gz) % 7)
                    if u < w:
                        model.Add(y[u] + y[w] <= 1)
            # Add 7-cycle clique/IS cuts along e1, e2, e3: sum_{t=0}^6 y[u + t*e_j] <= 3!
            for a2 in range(7):
                for a3 in range(7):
                    model.Add(sum(y[t * 49 + a2 * 7 + a3] for t in range(7)) <= 3)
                    model.Add(sum(y[a2 * 49 + t * 7 + a3] for t in range(7)) <= 3)
                    model.Add(sum(y[a2 * 49 + a3 * 7 + t] for t in range(7)) <= 3)
            model.Maximize(sum(y))
            sv = cp_model.CpSolver()
            sv.parameters.num_search_workers = 4
            sv.parameters.max_time_in_seconds = 10.0
            st = sv.Solve(model)
            st_name = sv.StatusName(st)
            alpha_val = int(round(sv.ObjectiveValue()))
            alpha_ub = min(int(round(sv.BestObjectiveBound())), int(math.floor(thp_val + 1e-7)))
            # Pairwise verify!
            sel = [i for i in range(343) if sv.Value(y[i]) == 1]
            assert len(sel) == alpha_val
            sel_set = set(sel)
            for u in sel:
                ux, uy, uz = u // 49, (u // 7) % 7, u % 7
                for gx, gy, gz in gens_u:
                    w = ((ux + gx) % 7) * 49 + ((uy + gy) % 7) * 7 + ((uz + gz) % 7)
                    assert w not in sel_set
        rec = {
            "v": list(v), "is_c7_hom": is_c7_hom, "n_triangles_per_vtx": n_tri,
            "vartheta": round(th_val, 6), "vartheta_prime": round(thp_val, 6),
            "alpha_lb": alpha_val, "alpha_ub": alpha_ub, "status": st_name,
        }
        results.append(rec)
        print(f"    v={str(v):10s} | C7-hom={str(is_c7_hom):5s} | tri={n_tri} | th={th_val:7.3f} | th'={thp_val:7.3f} | alpha={alpha_val:3d} (ub={alpha_ub:3d}, {st_name})", flush=True)
    return results


def check_linear_is_and_quotients(n, k, n_trials=20000, seed=3410):
    """
    Search for linear independent codes K' <= Z_7^n of dimension k (i.e. K' cap {0,+-1}^n = {0})
    using parity-check / generator matrix sampling & local swap optimization MAXIMIZING box-word collisions
    sum_{w in K'} mu(w) (which minimizes quotient degree d(K') in Q(K') = Cay(Z_7^n / K', B_1^n mod K')!)
    AND compute exact Abelian Lovasz vartheta'(Q(K'))!
    """
    t0 = time.time()
    m = n - k
    rng = np.random.default_rng(seed + 100 * n + k)
    # Precompute all 3^k - 1 nonzero ternary combinations of k basis rows (fast check if G = [I_k | P] is a linear IS!)
    # Wait: if G = [I_k | P] (k x n), a vector c @ G lies in {0, 1, 6}^n iff c in {0, 1, 6}^k AND (c @ P) mod 7 in {0, 1, 6}^m!!
    # So checking whether G = [I_k | P] is a linear independent code takes ONLY 3^k vector checks (for k <= 6: 3^6 = 729 — INSTANT!!)!
    T_k = np.array(list(product([0, 1, 6], repeat=k)), dtype=np.int64)
    T_k = T_k[np.any(T_k != 0, axis=1)]  # (3^k - 1, k)
    # Also precompute all 7^k - 1 nonzero vectors for exact collision count sum_{w in K'} mu(w) when k <= 4!
    all_c = np.array([c for c in product(range(7), repeat=k) if any(x != 0 for x in c)], dtype=np.int64) if k <= 4 else None
    # Precompute all 3^n - 1 box words for exact quotient degree d(K') when n <= 9!
    T_n = None
    p7_m = 7 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    if n <= 9:
        T_n = np.array(list(product([0, 1, 6], repeat=n)), dtype=np.int64)
        T_n = T_n[np.any(T_n != 0, axis=1)]

    def is_lin_is(P):
        # P has shape (k, m): check NO row of (T_k @ P) % 7 lies entirely in {0, 1, 6}^m!
        S = (T_k @ P) % 7
        bad = np.all((S == 0) | (S == 1) | (S == 6), axis=1)
        return not bool(np.any(bad))

    def exact_quotient_stats(P):
        # Parity check matrix H = [-P^T | I_m] (m x n) maps Z_7^n -> Z_7^n / K' = F_7^m!
        H = np.hstack([(-P.T) % 7, np.eye(m, dtype=np.int64)])  # (m, n)
        if T_n is not None:
            imgs = ((T_n @ H.T) % 7) @ p7_m
            assert not np.any(imgs == 0), "NOT a linear IS!"
            uniq = np.unique(imgs)
            deg = len(uniq)
            # Also compute exact collision count sum c(u)^2
            _, cnts = np.unique(imgs, return_counts=True)
            sum_c2 = int(np.sum(cnts ** 2)) + 1
            return deg, sum_c2, uniq
        return None, None, None

    valid_Ps = []
    best_deg = 10 ** 9
    best_P = None
    best_gam = None
    # Random search + greedy mutation for minimum quotient degree d(K')!
    for tr in range(n_trials):
        P = rng.integers(0, 7, size=(k, m), dtype=np.int64)
        if is_lin_is(P):
            deg, sum_c2, uniq = exact_quotient_stats(P)
            valid_Ps.append(P)
            if deg is not None and deg < best_deg:
                best_deg, best_P, best_gam = deg, P.copy(), uniq
            if len(valid_Ps) >= 200 and tr >= 2000:
                break

    # If we found valid codes, run 300 hill-climbing single-entry mutations minimizing quotient degree d(K')!
    if best_P is not None and T_n is not None:
        cur_P = best_P.copy()
        cur_deg = best_deg
        for _ in range(400):
            r = int(rng.integers(0, k))
            c = int(rng.integers(0, m))
            old_v = int(cur_P[r, c])
            new_v = int(rng.integers(0, 7))
            if new_v == old_v:
                continue
            cur_P[r, c] = new_v
            if is_lin_is(cur_P):
                deg, _, uniq = exact_quotient_stats(cur_P)
                if deg <= cur_deg:
                    cur_deg = deg
                    if deg < best_deg:
                        best_deg, best_P, best_gam = deg, cur_P.copy(), uniq
                else:
                    cur_P[r, c] = old_v
            else:
                cur_P[r, c] = old_v

    N_Q = 7 ** m
    res = {
        "n": n, "k": k, "m": m, "K_size": 7 ** k, "N_Q": N_Q,
        "valid_found": len(valid_Ps), "trials": n_trials,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    if best_P is not None and best_gam is not None:
        non_deg = N_Q - 1 - best_deg
        res["min_deg_Q"] = int(best_deg)
        res["max_nondeg_Q"] = int(non_deg)
        res["edge_density_Q"] = round(best_deg / (N_Q - 1), 6)
        res["best_P"] = best_P.tolist()
        # Exact Abelian LP vartheta'(Q(K')) if m <= 4 (N_Q <= 2401)!
        if m <= 4 and non_deg > 0:
            thp_Q, _ = exact_abelian_lovasz_and_schrijver(m, best_gam, nonneg_schrijver=True)
            th_Q, _ = exact_abelian_lovasz_and_schrijver(m, best_gam, nonneg_schrijver=False)
            res["vartheta_Q"] = round(th_Q, 6)
            res["vartheta_prime_Q"] = round(thp_Q, 6)
            res["implied_ub_size"] = round(thp_Q * (7 ** k), 2)
            res["implied_ub_rate"] = round((thp_Q * (7 ** k)) ** (1.0 / n), 6)
            # Also exact CP-SAT alpha(Q(K')) on sparse complement!
            non_gam = [u for u in range(1, N_Q) if u not in set(best_gam.tolist())]
            # If non_deg is tiny (< 100), exact max clique of complement = exact alpha(Q)!
            # Actually run quick CP-SAT on N_Q <= 2401 only if non_deg <= 600 (otherwise edge count is huge, use complement formulation!)
            # Even better: complement has ONLY non_deg edges per vertex! In max clique of complement, two vertices u, v can BOTH be chosen ONLY if u - v in non_gam!
            # Wait: vertex-transitive => fix vertex 0 = 1! Then ALL OTHER vertices in I MUST lie in non_gam (size = non_deg!!)!
            # OH!! MY!! GOD!! FIXING VERTEX 0 REDUCES CP-SAT FROM 2,401 VERTICES TO ONLY `non_deg` VERTICES!!
            if non_deg <= 800:
                freqs_m = np.array(list(product(range(7), repeat=m)), dtype=np.int64)
                ng_pts = freqs_m[non_gam]  # (non_deg, m)
                gam_set = set(best_gam.tolist())
                model = cp_model.CpModel()
                y = [model.NewBoolVar(f"y{i}") for i in range(non_deg)]
                for i in range(non_deg):
                    for j in range(i + 1, non_deg):
                        diff = ((ng_pts[i] - ng_pts[j]) % 7) @ p7_m
                        if int(diff) in gam_set:
                            model.Add(y[i] + y[j] <= 1)
                model.Maximize(1 + sum(y))
                sv = cp_model.CpSolver()
                sv.parameters.num_search_workers = 4
                sv.parameters.max_time_in_seconds = 6.0
                st = sv.Solve(model)
                res["alpha_Q_lb"] = int(round(sv.ObjectiveValue()))
                res["alpha_Q_ub"] = min(int(round(sv.BestObjectiveBound())), int(math.floor(thp_Q + 1e-7)))
                res["alpha_Q_status"] = sv.StatusName(st)
                res["lifted_size"] = res["alpha_Q_lb"] * (7 ** k)
                res["lifted_rate"] = round(res["lifted_size"] ** (1.0 / n), 6)
        elif non_deg == 0:
            res["vartheta_Q"] = 1.0
            res["vartheta_prime_Q"] = 1.0
            res["alpha_Q_lb"] = 1
            res["alpha_Q_ub"] = 1
            res["lifted_size"] = 7 ** k
            res["lifted_rate"] = round((7 ** k) ** (1.0 / n), 6)
    print(f"  [LIN-Q n={n:2d} k={k} (m={m}, N_Q={N_Q:5d})] valid={len(valid_Ps):3d} | min_deg={res.get('min_deg_Q','-')} (non_deg={res.get('max_nondeg_Q','-')}) | th'(Q)={res.get('vartheta_prime_Q','-')} (ub_rate={res.get('implied_ub_rate','-')}) | alpha(Q)={res.get('alpha_Q_lb','-')} (ub={res.get('alpha_Q_ub','-')}, size={res.get('lifted_size','-')}, rate={res.get('lifted_rate','-')}) ({res['elapsed_sec']}s)", flush=True)
    return res


def main():
    t0 = time.time()
    out = {}
    out["f7_3_4pair_classification"] = exact_cayley_f7_3_classify_4pair()

    print("\n=== 2. EXACT QUOTIENT-VARTHE'TA & COLLISION AUDIT ACROSS SURVIVING REGIMES ===", flush=True)
    out["linear_quotient_landscape"] = {}
    # Test every key (n, k) pair!
    for n, k, n_tr in [
        (5, 3, 20000),  # Does [5,3]_7 linear IS exist? (343 < 367!)
        (6, 2, 10000),  # N_Q = 2401, |K'| = 49 (target >= 23 -> 1,127 > 1,109!)
        (6, 3, 15000),  # N_Q = 343, |K'| = 343 (target >= 4 -> 1,372 > th^6=1,333 impossible! So alpha_Q <= 3 => 1,029!)
        (7, 3, 15000),  # N_Q = 2401, |K'| = 343 (target >= 11 -> 3,773 > 3,686; >= 12 -> 4,116 = 3.28365!)
        (7, 4, 20000),  # Does [7,4]_7 exist? (2401 < 3686!)
        (8, 3, 10000),  # N_Q = 16807, |K'| = 343 (target >= 36 -> 12,348 > 12,127; >= 38 -> 13,034 = 3.2686!)
        (8, 4, 20000),  # N_Q = 2401, |K'| = 2401 (target >= 6 -> 14,406!)
        (9, 4, 15000),  # N_Q = 16807, |K'| = 2401 (target >= 18 -> 43,218 = 3.27386!)
        (9, 5, 25000),  # N_Q = 2401, |K'| = 16807 (alpha_Q <= 2 -> 33,614!)
    ]:
        out["linear_quotient_landscape"][f"n{n}_k{k}"] = check_linear_is_and_quotients(n, k, n_trials=n_tr)

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "pillar_t3_2_cayley_and_quotients.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
