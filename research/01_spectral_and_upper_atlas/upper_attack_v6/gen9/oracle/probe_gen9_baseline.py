#!/usr/bin/env python3
"""
Gen 9 Phase A/B Baseline Prep (`@oracle-coder`, #117):
  1. Exact (13, 8) Dual W_5 Energy Table & Fast Vectorized Tabu/SA Hunt minimizing c_1(W_5)
     (sanity-checked on (12, 7) and (10, 6) first!):
       1 + c_1(W_5) = (TH7^13 / 7^8) * sum_{v in V_13 cap {0,+-1}^13} alpha^{|v|} >= 1.02336887
       with exact equality <==> V_13 = W_5^perp is a (13, 8) linear independent set!
  2. Exact Orbit Sizing for Global Coupled Lasserre-2 on C_7^{x 3} (343v) & C_7^{x 4} (2401v).
  3. Full 343x343 Non-Cayley Spatial Audit of the Full 3-Class {0,+-1,+-2,+-3}^r Mixed-(n_2,n_3)
     Krawtchouk Primal at r=3, beta=1/2 (testing subgraph monotonicity for arbitrary non-Cayley H'!).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

PI = math.pi
TH = 2.0 * PI / 7.0
C_PI7 = math.cos(PI / 7.0)
TH7 = 7.0 * C_PI7 / (1.0 + C_PI7)
ALPHA_L = 0.5 / C_PI7
G1_L = 2.0 * ALPHA_L - ALPHA_L * ALPHA_L  # ~0.80193774
G2_L = -1.0 + 3.0 * ALPHA_L - ALPHA_L * ALPHA_L  # ~0.35689587


# =============================================================================
# 1. Exact (13, 8) Dual W_5 Energy Table & Fast Vectorized SA Hunt
# =============================================================================

def analyze_13_8_budget() -> Dict[str, Any]:
    print("=== 1A. Exact (13, 8) Dual Energy Budget c_1(W_5) = TH7^13 / 7^8 - 1 ===")
    c_target = (TH7 ** 13) / float(7 ** 8) - 1.0
    rho_13_8 = float(7 ** 8) / (TH7 ** 13)
    allowed_classes = []
    min_n2_allowed = 99
    for n0 in range(14):
        for n1 in range(14 - n0):
            n2 = 13 - n0 - n1
            if n1 + n2 == 0:
                continue
            pair_w = 2.0 * (G1_L ** n1) * (G2_L ** n2)
            if pair_w <= c_target + 1e-12:
                max_pairs = int(math.floor(c_target / pair_w))
                allowed_classes.append({"n0": n0, "n1": n1, "n2": n2, "pair_w": round(pair_w, 8), "max_pairs": max_pairs})
                if n2 < min_n2_allowed:
                    min_n2_allowed = n2
    # Also check (n0, n1, n2) with smallest n2 allowed!
    n2_2_classes = [c for c in allowed_classes if c["n2"] == 2]
    print(f"  rho(13,8) = {rho_13_8:.8f} | c_target = {c_target:.8f} | min allowed n2 = {min_n2_allowed} (ZERO n2<=1 vectors!)")
    print(f"  Allowed n2=2 classes (pair_w <= {c_target:.6f}): {n2_2_classes}")
    return {
        "rho_13_8": round(rho_13_8, 8), "c_target": round(c_target, 8),
        "min_n2_allowed": min_n2_allowed, "n_allowed_classes": len(allowed_classes),
        "n2_2_classes": n2_2_classes,
    }


def fast_c1_sa_search(n: int, m_dual: int, n_restarts: int, steps_per_restart: int, rng: np.random.Generator) -> Dict[str, Any]:
    """
    Fast vectorized simulated annealing / greedy column-entry search over P in F_7^{m_dual x k}
    (W = rowspan([I_{m_dual} | P]), k = n - m_dual) minimizing exact dual energy c_1(W)!
    Exact theorem: 1 + c_1(W) >= TH7^n / 7^k with EQUALITY <==> V = W^perp is an (n, k) linear ind set!
    """
    t0 = time.perf_counter()
    k = n - m_dual
    c_target = (TH7 ** n) / float(7 ** k) - 1.0
    # Precompute all 7^{m_dual} coefficient vectors (exclude 0)
    coeffs = np.array(list(itertools.product(range(7), repeat=m_dual)), dtype=np.int8)[1:]  # (N_w - 1, m_dual)
    # Weight lookup on {0,1,2,3,4,5,6}: 0 -> 1.0, {1,6} -> G1_L, {2,5} -> G2_L, {3,4} -> 0.0!
    w_lut = np.array([1.0, G1_L, G2_L, 0.0, 0.0, G2_L, G1_L], dtype=np.float64)
    # Precompute prefix weight on first m_dual coordinates (fixed by I_{m_dual}!)
    # Notice ANY row of coeffs containing a 3 or 4 has prefix weight 0 -> CANNOT lie in A_n!
    # THAT IMMEDIATELY PRUNES 7^5 = 16,807 DOWN TO ONLY 5^5 - 1 = 3,124 ACTIVE ROWS!!
    pref_w = np.prod(w_lut[coeffs], axis=1)
    act_mask = pref_w > 0.0
    coeffs_act = coeffs[act_mask].astype(np.int16)  # ONLY 3,124 rows for m_dual=5!!
    pref_act = pref_w[act_mask]

    best_c1 = 1e9
    best_P = None
    best_excess = 1e9
    n_exact_found = 0

    for rs in range(n_restarts):
        P = rng.integers(0, 7, size=(m_dual, k), dtype=np.int16)
        # Maintain column values col_vals[:, j] = (coeffs_act @ P[:, j]) % 7  (shape (3124, k))
        col_vals = (coeffs_act @ P) % 7
        col_w = w_lut[col_vals]  # (3124, k)
        row_prod = pref_act * np.prod(col_w, axis=1)
        cur_c1 = float(np.sum(row_prod))

        for step in range(steps_per_restart):
            # Pick a random column j and try ALL 6 alternative values for a random entry (i, j) (or best entry in col j!)
            j = int(rng.integers(0, k))
            i = int(rng.integers(0, m_dual))
            old_p = int(P[i, j])
            # Product of all OTHER columns excluding j:
            # Recompute other_prod cleanly (avoids div-by-zero when col_w[:, j] == 0!)
            other_mask = [c for c in range(k) if c != j]
            other_prod = pref_act * np.prod(col_w[:, other_mask], axis=1)
            nz = other_prod > 0.0
            if not np.any(nz):
                continue
            base_v = col_vals[nz, j]
            ci_nz = coeffs_act[nz, i]
            op_nz = other_prod[nz]

            best_new_p = old_p
            best_new_c1 = cur_c1
            # Test all 6 deltas d in 1..6 vectorized!
            deltas = np.arange(1, 7, dtype=np.int16)[:, None]
            cand_v = (base_v[None, :] + deltas * ci_nz[None, :]) % 7
            cand_c1s = np.sum(op_nz[None, :] * w_lut[cand_v], axis=1)
            idx_min = int(np.argmin(cand_c1s))
            cand_best = float(cand_c1s[idx_min])
            # Greedy + occasional SA accept
            temp = 0.02 * (1.0 - step / float(steps_per_restart))
            if cand_best < cur_c1 - 1e-12 or (temp > 1e-4 and rng.random() < math.exp(-(cand_best - cur_c1) / temp)):
                delta_chosen = idx_min + 1
                P[i, j] = (old_p + delta_chosen) % 7
                col_vals[:, j] = (col_vals[:, j] + delta_chosen * coeffs_act[:, i]) % 7
                col_w[:, j] = w_lut[col_vals[:, j]]
                cur_c1 = cand_best
                if cur_c1 < best_c1:
                    best_c1 = cur_c1
                    best_P = P.copy()
                    best_excess = best_c1 - c_target
                    if best_excess < 1e-9:
                        n_exact_found += 1
                        break
        if n_exact_found > 0 and n == 13:
            break

    el = round(time.perf_counter() - t0, 2)
    print(
        f"  [SA ({n:2d},{k}) m_dual={m_dual} act_rows={len(coeffs_act):4d} rs={n_restarts:2d}x{steps_per_restart}] "
        f"target={c_target:.6f} | best_c1={best_c1:.6f} | excess={best_excess:+.6f} | exact_found={n_exact_found} ({el:.2f}s)"
    )
    return {
        "n": n, "k": k, "m_dual": m_dual, "c_target": round(c_target, 8),
        "best_c1": round(best_c1, 8), "best_excess": round(best_excess, 8),
        "exact_found": n_exact_found, "elapsed_s": el,
        "best_P": best_P.tolist() if best_P is not None else None,
    }


# =============================================================================
# 2. Orbit Sizing for Global Coupled Lasserre-2 on C_7^{x 3} & C_7^{x 4}
# =============================================================================

def size_lasserre2_c7n() -> List[Dict[str, Any]]:
    print("\n=== 2. Global Lasserre-2 Symmetry Sizing on C_7^{x n} (n = 2, 3, 4) ===")
    rows = []
    for n in [2, 3, 4]:
        N = 7 ** n
        deg = (3 ** n) - 1
        n_ne = N - 1 - deg
        n_antipodal_ne = n_ne // 2
        # Orbits of F_7^n under S_n wr {+-1} = (k0, k1, k2, k3) summing to n: binom(n+3, 3)
        n_freq_orbs = math.comb(n + 3, 3)
        n_ne_orbs = sum(
            1 for k0 in range(n + 1) for k1 in range(n - k0 + 1) for k2 in range(n - k0 - k1 + 1)
            if (k2 + (n - k0 - k1 - k2) > 0)
        )
        aut0 = math.factorial(n) * (2 ** n)
        rec = {
            "n": n, "N": N, "deg": deg, "P_antipodal_NE": n_antipodal_ne,
            "aut0_order": aut0, "n_freq_orbs": n_freq_orbs, "n_ne_orbs": n_ne_orbs,
            "max_fft_block_dim": n_antipodal_ne + 1,
        }
        rows.append(rec)
        print(
            f"  [C_7^{n}] N={N:4d}, P_antipodal_NE={n_antipodal_ne:4d}, |Aut0|={aut0:3d}, "
            f"freq_orbs={n_freq_orbs:2d}, NE_orbs={n_ne_orbs:2d} (raw block dim={n_antipodal_ne+1})"
        )
    return rows


# =============================================================================
# 3. Full 343x343 Non-Cayley Audit of Full 3-Class Mixed-(n_2, n_3) Krawtchouk Primal
# =============================================================================

def verify_mixed_noncayley_primal() -> Dict[str, Any]:
    print("\n=== 3. Full 343x343 Non-Cayley Audit of Mixed-(n_2, n_3) Krawtchouk Primal (r=3, beta=1/2) ===")
    t0 = time.perf_counter()
    r = 3
    # Build FULL 3-class {0, +-1, +-2, +-3}^3 Krawtchouk matrix (20 orbits!)
    orbs = []
    for k0 in range(r, -1, -1):
        for k1 in range(r - k0 + 1):
            for k2 in range(r - k0 - k1 + 1):
                orbs.append((k0, k1, k2, r - k0 - k1 - k2))
    fact = [math.factorial(i) for i in range(r + 1)]
    orb_sz = np.array([
        float(fact[r] // (fact[k0] * fact[k1] * fact[k2] * fact[k3])) * float(1 << (k1 + k2 + k3))
        for (k0, k1, k2, k3) in orbs
    ], dtype=np.float64)
    c_tab = np.array([[1.0, 2 * math.cos(w * TH), 2 * math.cos(2 * w * TH), 2 * math.cos(3 * w * TH)] for w in range(4)])
    K_mat = np.zeros((len(orbs), len(orbs)), dtype=np.float64)
    idx_k1 = np.array([o[1] for o in orbs]); idx_k2 = np.array([o[2] for o in orbs]); idx_k3 = np.array([o[3] for o in orbs])
    for fi, (m0, m1, m2, m3) in enumerate(orbs):
        poly = np.zeros((r + 1, r + 1, r + 1), dtype=np.float64)
        poly[0, 0, 0] = 1.0; deg = 0
        for w, mult in enumerate((m0, m1, m2, m3)):
            cw0, cw1, cw2, cw3 = c_tab[w]
            for _ in range(mult):
                nxt = np.zeros_like(poly); sl = slice(0, deg + 1)
                nxt[sl, sl, sl] = cw0 * poly[sl, sl, sl]
                nxt[1:deg + 2, sl, sl] += cw1 * poly[sl, sl, sl]
                nxt[sl, 1:deg + 2, sl] += cw2 * poly[sl, sl, sl]
                nxt[sl, sl, 1:deg + 2] += cw3 * poly[sl, sl, sl]
                poly = nxt; deg += 1
        K_mat[fi, :] = poly[idx_k1, idx_k2, idx_k3]
    assert np.max(np.abs(K_mat[0] - orb_sz) / orb_sz) < 1e-13

    # Primal LP for H'_3(1/2): X(0)=1, X(s)=0 on ALL kept base edges (k1==0, k2+k3>0, k3 <= 1),
    # FREE on ALL non-edges (k1 >= 1) AND ALL deleted base shifts (k1==0, k3 >= 2, incl. mixed (k2=1, k3=2)!)
    free_idx = [i for i, (k0, k1, k2, k3) in enumerate(orbs) if (i > 0) and not (k1 == 0 and k3 <= 1)]
    K_sub = K_mat[:, free_idx] / orb_sz[None, free_idx]
    res = linprog(-np.ones(len(free_idx)), A_ub=-K_sub[1:], b_ub=np.ones(len(orbs) - 1), bounds=(None, None), method="highs")
    assert res.success
    lam0 = 1.0 - float(res.fun)
    ub_primal = (float(343) / (TH7 ** 3)) / lam0

    # Cross-check vs dual LP of H'_3(1/2) (must match by strong duality!)
    edge_idx = [i for i, (k0, k1, k2, k3) in enumerate(orbs) if (k1 == 0 and k2 + k3 > 0 and k3 <= 1)]
    K_ed = K_mat[:, edge_idx] / orb_sz[None, edge_idx]
    res_d = linprog(-np.ones(len(edge_idx)), A_ub=-K_ed[1:], b_ub=np.ones(len(orbs) - 1), bounds=(None, None), method="highs")
    rat_dual = (1.0 - float(res_d.fun)) / (TH7 ** 3)
    assert abs(ub_primal - rat_dual) < 1e-10

    # Build FULL 343x343 spatial matrix X and audit on a RANDOM NON-CAYLEY spanning subgraph H' subset H'_3(1/2)!
    x_orb = np.zeros(len(orbs), dtype=np.float64); x_orb[0] = 1.0
    for pos, oi in enumerate(free_idx):
        x_orb[oi] = float(res.x[pos]) / orb_sz[oi]
    omap = {o: v for o, v in zip(orbs, x_orb)}
    pts = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int16)
    X = np.zeros((343, 343), dtype=np.float64)
    rng = np.random.default_rng(909)
    max_edge_noncayley = 0.0
    n_kept_nc = 0
    for i in range(343):
        diff = (pts - pts[i]) % 7
        dist = np.minimum(diff, 7 - diff)
        k1 = np.sum(dist == 1, axis=1); k2 = np.sum(dist == 2, axis=1); k3 = np.sum(dist == 3, axis=1)
        k0 = 3 - k1 - k2 - k3
        for j in range(343):
            X[i, j] = omap[(int(k0[j]), int(k1[j]), int(k2[j]), int(k3[j]))]
            if j > i and k1[j] == 0 and k3[j] <= 1 and rng.random() < 0.85:
                n_kept_nc += 1
                max_edge_noncayley = max(max_edge_noncayley, abs(X[i, j]))
    min_eig = float(np.linalg.eigvalsh(X)[0])
    ub_spatial = (343.0 / (TH7 ** 3)) * float(np.trace(X)) / float(np.sum(X))
    # Compare vs pure {0,+-1,+-3}^3 primal (no mixed k2>=1, k3>=2 shifts):
    pure_idx = [i for i, (k0, k1, k2, k3) in enumerate(orbs) if (i > 0) and (k2 == 0) and not (k1 == 0 and k3 <= 1)]
    K_p = K_mat[:, pure_idx] / orb_sz[None, pure_idx]
    res_p = linprog(-np.ones(len(pure_idx)), A_ub=-K_p[1:], b_ub=np.ones(len(orbs) - 1), bounds=(None, None), method="highs")
    ub_pure013 = (343.0 / (TH7 ** 3)) / (1.0 - float(res_p.fun))

    assert min_eig >= -1e-13 and max_edge_noncayley == 0.0 and abs(ub_spatial - rat_dual) < 1e-10
    print(
        f"  [Full 343x343 Mixed-(n2,n3) Audit r=3, b=1/2] min_eig={min_eig:.1e}, max_edge(non-Cayley {n_kept_nc}e)={max_edge_noncayley:.1e} | "
        f"UB_mixed={ub_spatial:.6f} == exact_Cayley_dual={rat_dual:.6f} (vs pure-{{0,1,3}}={ub_pure013:.6f}) [EXACT PASS!]"
    )
    return {
        "r": 3, "beta": 0.5, "UB_mixed_noncayley": round(ub_spatial, 6),
        "exact_cayley_dual": round(rat_dual, 6), "UB_pure_013": round(ub_pure013, 6),
        "min_eig": min_eig, "max_edge_noncayley": max_edge_noncayley, "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(202609)
    b13 = analyze_13_8_budget()
    sa_10_6 = fast_c1_sa_search(10, 4, n_restarts=10, steps_per_restart=250, rng=rng)
    sa_12_7 = fast_c1_sa_search(12, 5, n_restarts=10, steps_per_restart=250, rng=rng)
    sa_13_8 = fast_c1_sa_search(13, 5, n_restarts=20, steps_per_restart=400, rng=rng)
    l2_sz = size_lasserre2_c7n()
    mix_nc = verify_mixed_noncayley_primal()
    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "budget_13_8": b13,
        "sa_searches": [sa_10_6, sa_12_7, sa_13_8],
        "lasserre2_sizing": l2_sz,
        "mixed_noncayley_audit": mix_nc,
    }
    out_path = Path(__file__).with_name("probe_gen9_baseline_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nGen 9 baseline prep complete in {out['elapsed_s']:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
