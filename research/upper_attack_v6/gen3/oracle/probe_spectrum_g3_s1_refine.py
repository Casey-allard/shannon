#!/usr/bin/env python3
"""
Targeted 25s refinement for Probe G3-S1(a):
Directly hunts for MAXIMUM exact theta(G_U) / theta(C_7)^n across pure-kernel subspaces at:
  (6, 2), (7, 2), (8, 2)
with steepest-ascent exact-LP hill-climbing to check whether (8, 2, kappa=0.25) or
(7, 2, kappa=0.2857) hits exact ratio = 1.000000!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import probe_spectrum_g3_s1 as s1


def steepest_ascent_lp(n: int, r: int, start_Ps: List[np.ndarray], max_time_s: float) -> Dict[str, Any]:
    t0 = time.perf_counter()
    k = n - r
    th_n = s1.THETA7 ** n
    c_act, w_c, phi_k, lines_need_p = s1.build_base_tables(r, k)
    phi_k_nd = phi_k.reshape((7,) * k)

    best_overall = None
    seen = set()

    for idx_s, P0 in enumerate(start_Ps):
        if time.perf_counter() - t0 > max_time_s:
            break
        cur_P = P0.copy()
        th_cur, deg_cur = s1.exact_cayley_theta_subspace(cur_P)
        rat_cur = th_cur / th_n
        seen.add(cur_P.tobytes())

        improved = True
        while improved and (time.perf_counter() - t0 < max_time_s):
            improved = False
            # Scan ALL single-entry neighbors (r * k * 6 neighbors = 60 for (7,2), 72 for (8,2))
            for ri in range(r):
                for ci in range(k):
                    orig = cur_P[ri, ci]
                    for val in range(7):
                        if val == orig:
                            continue
                        if time.perf_counter() - t0 > max_time_s:
                            break
                        P_try = cur_P.copy()
                        P_try[ri, ci] = val
                        key = P_try.tobytes()
                        if key in seen:
                            continue
                        seen.add(key)
                        if not s1.is_nondegenerate_P(P_try) or not s1.is_pure_kernel(P_try, lines_need_p):
                            continue
                        th_t, deg_t = s1.exact_cayley_theta_subspace(P_try)
                        rat_t = th_t / th_n
                        if rat_t > rat_cur + 1e-7:
                            cur_P, th_cur, deg_cur, rat_cur = P_try, th_t, deg_t, rat_t
                            improved = True
                            if rat_cur >= 1.0 - 1e-6:
                                break
                    if improved and rat_cur >= 1.0 - 1e-6:
                        break
                if improved and rat_cur >= 1.0 - 1e-6:
                    break

        l0, nz, lmin = s1.eval_coset_spectrum(cur_P, c_act, w_c, phi_k_nd)
        rec = {
            "P": cur_P.tolist(),
            "deg_U": int(deg_cur),
            "n_zero_cosets": int(nz),
            "lmin_perp": float(lmin),
            "theta_exact": float(th_cur),
            "ratio_exact": float(rat_cur),
            "s4_ratio": float(s1.s4_formula(n, r, lmin) / th_n),
            "seed_idx": idx_s,
        }
        if best_overall is None or rec["ratio_exact"] > best_overall["ratio_exact"]:
            best_overall = rec
        if best_overall["ratio_exact"] >= 1.0 - 1e-6:
            break

    dt = time.perf_counter() - t0
    print(
        f"  ASCENT (n={n}, r={r}, kappa={r/n:.4f}): BEST ratio={best_overall['ratio_exact']:.8f} "
        f"(th={best_overall['theta_exact']:.4f}/{th_n:.4f}, deg={best_overall['deg_U']}, "
        f"|Z|={best_overall['n_zero_cosets']}, lmin={best_overall['lmin_perp']:.5f}, "
        f"P={best_overall['P']}) ({dt:.2f}s, evals={len(seen)})"
    )
    return {"n": n, "r": r, "k": k, "kappa": round(r / n, 6), "best": best_overall, "evals": len(seen), "elapsed_s": dt}


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026)

    # Seed (6,2), (7,2), (8,2) with our best witnesses + fresh random pure-kernel restarts!
    def make_seeds(n, r, explicit_list, n_rand):
        k = n - r
        _, _, _, lines_need_p = s1.build_base_tables(r, k)
        out = [np.array(p, dtype=np.int64) for p in explicit_list]
        while len(out) < len(explicit_list) + n_rand:
            P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
            if s1.is_nondegenerate_P(P) and s1.is_pure_kernel(P, lines_need_p):
                out.append(P)
        return out

    seeds_6_2 = make_seeds(6, 2, [[[5, 5, 4, 5], [1, 1, 3, 5]]], 8)
    seeds_7_2 = make_seeds(7, 2, [[[4, 4, 2, 5, 4], [6, 1, 3, 6, 6]]], 6)
    seeds_8_2 = make_seeds(8, 2, [[[5, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]]], 4)

    print("=== G3-S1(a) Steepest-Ascent Exact-LP Hunt on (6,2), (7,2), (8,2) ===")
    res = [
        steepest_ascent_lp(6, 2, seeds_6_2, max_time_s=6.0),
        steepest_ascent_lp(7, 2, seeds_7_2, max_time_s=15.0),
        steepest_ascent_lp(8, 2, seeds_8_2, max_time_s=30.0),
    ]
    out_path = Path(__file__).with_name("probe_spectrum_g3_s1_refine_results.json")
    out_path.write_text(json.dumps({"elapsed_s": time.perf_counter() - t0, "results": res}, indent=2))
    print(f"Saved steepest-ascent results to {out_path} in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
