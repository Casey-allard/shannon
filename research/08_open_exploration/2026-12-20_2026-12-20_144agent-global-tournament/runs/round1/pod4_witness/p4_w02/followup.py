#!/usr/bin/env python3
"""Follow-up convergence, jamming, and Pareto frontier probe for p4_w02.

1. Continues flattening W_M320, W_M330, W_M340 (starting from output.json / fresh
   thinned W55555) to test whether their elevated max|xhat| was only incomplete
   SA convergence or a genuine barrier.
2. Tests upward growth from flat scratch_M310_min_max (no W55555 seed) to M=320, 325, 330.
3. Measures 1-swap mobility (free vertices & 1-conflict swaps) at M=260..367 to
   distinguish 1-swap jamming from global spectral obstruction.
4. Sweeps joint (max|xhat| + lam * b1_share) at M=300 to map the flat-spectrum
   vs b=1 Parseval Pareto curve.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(AGENT_DIR))
import script as S  # noqa: E402


def mobility_stats(verts: np.ndarray, neigh: np.ndarray) -> dict:
    idx = S.coords_to_idx(verts)
    st = S.ISState(neigh, idx)
    n_free = int(np.sum(st.occ == 0))
    n_c1 = int(np.sum((st.occ == 1) & (~st.in_set)))
    n_c2 = int(np.sum((st.occ == 2) & (~st.in_set)))
    # How many members have at least one 1-conflict neighbor?
    c1_v = np.flatnonzero((st.occ == 1) & (~st.in_set))
    active_u = int(len(np.unique(st.id_sum[c1_v]))) if c1_v.size > 0 else 0
    return {
        "M": len(st.members),
        "n_free": n_free,
        "n_1conflict_swaps": n_c1,
        "n_2conflict_verts": n_c2,
        "n_swappable_members": active_u,
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261221)
    coords = S.build_coords()
    neigh = S.build_neighbors(coords)
    tables = S.build_rfft_tables()

    base_out = json.loads((AGENT_DIR / "output.json").read_text(encoding="utf-8"))
    saved = base_out["saved_witnesses"]
    w367 = np.array(json.loads(S.W55555_PATH.read_text(encoding="utf-8"))["vertices"], dtype=np.int8)

    results = {"mobility": {}, "deep_flatten": [], "grow_from_310": [], "pareto_M300": [], "saved_witnesses": {}}

    # 1. Mobility / jamming diagnostics
    print("=== 1. 1-swap mobility / jamming diagnostics ===", flush=True)
    for label, v in [
        ("scratch_M260_min_max", np.array(saved["scratch_M260_min_max"]["vertices"], dtype=np.int8)),
        ("scratch_M300_min_max", np.array(saved["scratch_M300_min_max"]["vertices"], dtype=np.int8)),
        ("scratch_M310_min_max", np.array(saved["scratch_M310_min_max"]["vertices"], dtype=np.int8)),
        ("keyed330_min_max", np.array(saved["keyed330_min_max"]["vertices"], dtype=np.int8)),
        ("W_M340_min_max", np.array(saved["W_M340_min_max"]["vertices"], dtype=np.int8)),
        ("W_M350_min_max", np.array(saved["W_M350_min_max"]["vertices"], dtype=np.int8)),
        ("W_M360_min_max", np.array(saved["W_M360_min_max"]["vertices"], dtype=np.int8)),
        ("W55555_M367", w367),
    ]:
        ms = mobility_stats(v, neigh)
        results["mobility"][label] = ms
        print(f"  {label}: M={ms['M']} free={ms['n_free']} c1_swaps={ms['n_1conflict_swaps']} "
              f"swappable_u={ms['n_swappable_members']}/{ms['M']} c2={ms['n_2conflict_verts']}", flush=True)

    # 2. Deep convergence push at M=320, 330, 340 (continue until flat or plateau!)
    print("\n=== 2. Deep flattening convergence test at M=320, 330, 340 ===", flush=True)
    for target_M, n_stages, it_per_stage in [(320, 3, 600), (330, 3, 700), (340, 3, 700)]:
        if target_M == 340:
            cur = np.array(saved["W_M340_min_max"]["vertices"], dtype=np.int8)
        else:
            perm = rng.permutation(len(w367))[:target_M]
            cur = w367[perm]
        traj = []
        for stg in range(n_stages):
            t_hi = 0.008 * (0.5 ** stg)
            t_lo = 0.0001 * (0.5 ** stg)
            cur, meta = S.optimize_spectral_sa(
                cur, coords, neigh, tables, rng,
                n_iters=it_per_stage, mode="max", top_k_eval=10,
                temp_start=t_hi, temp_end=t_lo,
                beta_start=40.0 + 60.0 * stg, beta_end=150.0 + 100.0 * stg,
                kick_every=200 if stg < n_stages - 1 else 0,
                track_best_metric="max",
            )
            prof = S.profile_witness(cur, neigh, f"deep_W_M{target_M}_s{stg+1}")
            traj.append({"stage": stg + 1, "max_abs_xhat": prof["max_abs_xhat"],
                         "b1_share_ndc": prof["b1_share_ndc"], "L4_non_dc": prof["L4_non_dc"],
                         "rank_b1_025": prof["heavy_b1_ranks"]["0.25"],
                         "accepts": meta["accepts"]})
            print(f"  [M={target_M} s{stg+1}] max={prof['max_abs_xhat']:.5f} "
                  f"({prof['ratio_max_to_rms']:.2f}x rms, {prof['ratio_max_to_gauss_est']:.2f}x gauss) "
                  f"b1={prof['b1_share_ndc']:.4f} b0={prof['b0_share_ndc']:.4f} "
                  f"L4={prof['L4_non_dc']:.4f} rank_b1@0.25={prof['heavy_b1_ranks']['0.25']} "
                  f"acc={meta['accepts']}/{it_per_stage}", flush=True)
        results["deep_flatten"].append({"M": target_M, "trajectory": traj, "final_profile": prof})
        results["saved_witnesses"][f"deep_W_M{target_M}"] = {
            "M": int(cur.shape[0]),
            "vertices": [[int(c) for c in row] for row in cur],
        }

    # 3. Grow flat scratch_M310_min_max upward (no W55555 seed!)
    print("\n=== 3. Upward growth from flat scratch_M310_min_max ===", flush=True)
    cur_idx = S.coords_to_idx(np.array(saved["scratch_M310_min_max"]["vertices"], dtype=np.int8))
    for target_M in (315, 320, 325, 330):
        grown = S.grow_is_to_target(cur_idx, target_M, neigh, rng, max_swaps=25000)
        print(f"  [grow -> {target_M}] achieved M={len(grown)}", flush=True)
        if len(grown) < target_M:
            results["grow_from_310"].append({"target_M": target_M, "achieved_M": len(grown)})
            break
        cur_idx = grown[:target_M]
        v_flat, meta = S.optimize_spectral_sa(
            coords[cur_idx], coords, neigh, tables, rng,
            n_iters=700, mode="max", top_k_eval=10,
            temp_start=0.005, temp_end=0.0001,
            beta_start=50.0, beta_end=250.0, track_best_metric="max"
        )
        prof = S.profile_witness(v_flat, neigh, f"flat_grown_M{target_M}")
        cur_idx = S.coords_to_idx(v_flat)
        results["grow_from_310"].append({"target_M": target_M, "achieved_M": target_M, "profile": prof, "opt_meta": meta})
        results["saved_witnesses"][f"flat_grown_M{target_M}"] = {
            "M": int(v_flat.shape[0]),
            "vertices": [[int(c) for c in row] for row in v_flat],
        }
        print(f"  [flat_grown_M{target_M}] max={prof['max_abs_xhat']:.5f} "
              f"({prof['ratio_max_to_rms']:.2f}x rms, {prof['ratio_max_to_gauss_est']:.2f}x gauss) "
              f"b1={prof['b1_share_ndc']:.4f} b0={prof['b0_share_ndc']:.4f} "
              f"L4={prof['L4_non_dc']:.4f} rank_b1@0.25={prof['heavy_b1_ranks']['0.25']} "
              f"3cos_top={prof['max_3coset_topmode']:.3f}", flush=True)

    # 4. Joint Pareto frontier at M=300 (starting from flat scratch_M300_min_max)
    print("\n=== 4. Flat-spectrum vs b=1 Parseval Pareto frontier at M=300 ===", flush=True)
    v300 = np.array(saved["scratch_M300_min_max"]["vertices"], dtype=np.int8)
    for lam in (0.0, 0.25, 0.5, 1.0, 2.0, 5.0):
        vf, meta = S.optimize_spectral_sa(
            v300, coords, neigh, tables, rng,
            n_iters=450, mode="joint" if lam > 0 else "max", b1_weight=lam,
            top_k_eval=10, temp_start=0.003, temp_end=0.00005,
            beta_start=60.0, beta_end=250.0, track_best_metric="joint" if lam > 0 else "max"
        )
        prof = S.profile_witness(vf, neigh, f"pareto_M300_lam{lam}")
        results["pareto_M300"].append({"lambda": lam, "profile": prof, "opt_meta": meta})
        print(f"  [lam={lam:.2f}] max={prof['max_abs_xhat']:.5f} "
              f"b1={prof['b1_share_ndc']:.4f} (B>=1:{prof['b1_share_Bge1']:.4f}) "
              f"b0={prof['b0_share_ndc']:.4f} L4={prof['L4_non_dc']:.4f}", flush=True)

    results["elapsed_seconds"] = round(time.perf_counter() - t0, 3)
    out_path = AGENT_DIR / "followup_output.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nFollow-up done in {results['elapsed_seconds']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
