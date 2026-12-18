#!/usr/bin/env python3
"""
Gen 6 Phase B — Probes G6-F1 & G6-F2 for `@theorist-fourier` (#73):
  - G6-F1: Measure F_7^*-line-averaged spectral floor bar_lambda_line_min^perp,
           lin_S4, lin_SuperLov (t_line*), lin_WF(c1), and projective-line zero multiplicities
           (# lines with 0, 1, 2, 3 pairs in Z(W)) across:
             * U_5 (5,1), (7,2) #39, U_{8,2} (8,2)  [sanity + exact reproduction of #73]
             * pk(10,3) d>=5 (30 samples), pk(11,3) d>=5 (12 samples)
             * rand(11,4) (20), rand(12,4) (10), rand(13,5) (10)
           AND exact algebraic check of t_max(Z(W)) on U_{8,2}^{x 2} (n=16, r=4) and U_{8,2}^{x 3}!
  - G6-F2: Test fused Thm S10 Schrijver water-filling on bar_lambda_line^{(t)} at BOTH
           t = c_1 AND t > t_line* across U_{8,2}, pk(10,3), pk(11,3), rand(11,4), (12,4), (13,5)!
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.fft as sfft

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/oracle")
import probe_phase_d_gen4 as pd4
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle")
import probe_phase_d_aniso as pd5a

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))


def build_mul_perm(k: int, mult: int) -> np.ndarray:
    """
    Build exact flat-index permutation arr[idx(xi)] = idx((mult * xi) mod 7) on Z_7^k.
    Memory: 4 * 7^k bytes (23 MB at k=8) via iterative Kronecker construction!
    """
    perm = np.array([0], dtype=np.int32)
    m_1d = np.array([(mult * d) % 7 for d in range(7)], dtype=np.int32)
    for _ in range(k):
        perm = (perm[:, None] * 7 + m_1d[None, :]).ravel()
    return perm


_PERM_CACHE: Dict[Tuple[int, int], np.ndarray] = {}


def get_mul_perms(k: int) -> Tuple[np.ndarray, np.ndarray]:
    if (k, 2) not in _PERM_CACHE:
        _PERM_CACHE[(k, 2)] = build_mul_perm(k, 2)
        _PERM_CACHE[(k, 3)] = build_mul_perm(k, 3)
    return _PERM_CACHE[(k, 2)], _PERM_CACHE[(k, 3)]


def eval_line_avg_subspace(
    P: np.ndarray,
    do_wf_sweep: bool = True,
    assert_pk: bool = False,
) -> Dict[str, Any]:
    r, k = P.shape
    n = r + k
    N = 7 ** k
    th_n = THETA7 ** n
    use_f32 = (k >= 8)

    # Fast edge enumeration: {0, 1, 6}^k has only 3^k rows!
    G_edge = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)
    Y_edge = (-G_edge @ P.T) % 7
    ok = np.all((Y_edge <= 1) | (Y_edge == 6), axis=1)
    G_ok = G_edge[ok]
    Y_ok = Y_edge[ok]
    U_full = np.hstack([Y_ok, G_ok])
    wt = np.sum(U_full != 0, axis=1)
    idx_flat = np.zeros(len(G_ok), dtype=np.int64)
    for col in range(k):
        idx_flat = idx_flat * 7 + G_ok[:, col]

    p2, p3 = get_mul_perms(k)

    def eval_t(t_val: float) -> Tuple[np.ndarray, float, float]:
        w_t = (t_val ** wt)
        if use_f32:
            arr = np.zeros(N, dtype=np.float32)
            np.add.at(arr, idx_flat, w_t.astype(np.float32))
            ev = sfft.fftn(arr.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32)
            del arr
            ev_line = (ev + ev[p2] + ev[p3]) * np.float32(1.0 / 3.0)
            del ev
            l0 = float(ev_line[0])
            lmin = float(np.min(ev_line[1:]))
            return ev_line, l0, lmin
        arr = np.zeros(N, dtype=np.float64)
        np.add.at(arr, idx_flat, w_t)
        ev = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
        del arr
        ev_line = (ev + ev[p2] + ev[p3]) / 3.0
        l0 = float(ev_line[0])
        lmin = float(np.min(ev_line[1:]))
        return ev_line, l0, lmin

    # 1. Baseline t = c_1: raw ev and line-averaged ev_line
    w_c1 = C1 ** wt
    if use_f32:
        arr0 = np.zeros(N, dtype=np.float32)
        np.add.at(arr0, idx_flat, w_c1.astype(np.float32))
        ev0 = sfft.fftn(arr0.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32)
        del arr0
        z_mask = (ev0 < 1e-4)
        z_mask[0] = False
        nz_raw = int(np.sum(z_mask))
        # Count projective-line zero multiplicities (each projective line has 6 nonzero pts = 3 +- pairs)
        z_mult = z_mask.astype(np.int8) + z_mask[p2].astype(np.int8) + z_mask[p3].astype(np.int8)
        z_mult[0] = -1
        lines_with_2 = int(np.sum(z_mult == 2)) // 6
        lines_with_3 = int(np.sum(z_mult == 3)) // 6
        del z_mask, z_mult
        ev_line0 = (ev0 + ev0[p2] + ev0[p3]) * np.float32(1.0 / 3.0)
        del ev0
    else:
        arr0 = np.zeros(N, dtype=np.float64)
        np.add.at(arr0, idx_flat, w_c1)
        ev0 = np.fft.fftn(arr0.reshape((7,) * k)).real.ravel()
        del arr0
        z_mask = (ev0 < 1e-8)
        z_mask[0] = False
        nz_raw = int(np.sum(z_mask))
        z_mult = z_mask.astype(np.int8) + z_mask[p2].astype(np.int8) + z_mask[p3].astype(np.int8)
        z_mult[0] = -1
        lines_with_2 = int(np.sum(z_mult == 2)) // 6
        lines_with_3 = int(np.sum(z_mult == 3)) // 6
        ev_line0 = (ev0 + ev0[p2] + ev0[p3]) / 3.0
        del ev0

    l0_c1 = float(ev_line0[0])
    if assert_pk:
        tol_pk = 1e-4 if use_f32 else 1e-8
        assert abs((float(N) / l0_c1) / th_n - 1.0) < tol_pk, f"PK failed: {(N/l0_c1)/th_n}"
    lmin_c1 = float(np.min(ev_line0[1:]))
    # Thm S4(3) shift on line-averaged c_1:
    if lmin_c1 > 0.0:
        lin_s4_rat = ((float(N) * (1.0 - lmin_c1)) / (l0_c1 - lmin_c1)) / th_n
    else:
        lin_s4_rat = (float(N) / l0_c1) / th_n

    # Exact Schrijver water-filling on bar_lambda_line^{(c_1)}
    wf_c1_rat, _, _ = pd4.exact_schrijver_waterfill(l0_c1, ev_line0[1:].astype(np.float64), N, th_n)
    del ev_line0

    # 2. Bisection for t_line* >= c_1 where bar_lambda_line_min^perp(t) >= 0
    t_lo = C1
    l0_best = l0_c1
    if lmin_c1 > (2e-4 if use_f32 else 1e-9):
        # Bracket upper end
        t_hi = C1 + 0.02
        while t_hi < 1.5:
            ev_t, l0_t, lm_t = eval_t(t_hi)
            del ev_t
            if lm_t < 0.0:
                break
            t_lo, l0_best = t_hi, l0_t
            t_hi = min(1.5, t_hi + (t_hi - C1) * 1.5 + 0.02)
        # Bisection (12 steps for k<=7, 8 steps for k=8)
        n_bis = 8 if use_f32 else 12
        for _ in range(n_bis):
            t_mid = 0.5 * (t_lo + t_hi)
            ev_t, l0_t, lm_t = eval_t(t_mid)
            del ev_t
            if lm_t >= (1e-4 if use_f32 else 0.0):
                t_lo, l0_best = t_mid, l0_t
            else:
                t_hi = t_mid
    t_star = t_lo
    lin_superlov_rat = (float(N) / l0_best) / th_n

    # 3. G6-F2: Fused Thm S10 water-filling on bar_lambda_line^{(t)} at t = t_star and t > t_star!
    wf_best = min(wf_c1_rat, lin_superlov_rat)
    t_wf_best = C1 if wf_c1_rat <= lin_superlov_rat else t_star
    if do_wf_sweep:
        # Test t_star and 4 steps above t_star (where lmin dips negative -> water-filling absorbs it!)
        dt_grid = [0.0, 0.005, 0.015, 0.035, 0.07] if (t_star - C1) < 0.05 else [0.0, 0.02, 0.05, 0.10, 0.16]
        for dt in dt_grid:
            t_try = t_star + dt
            ev_t, l0_t, lm_t = eval_t(t_try)
            rat_wf, _, _ = pd4.exact_schrijver_waterfill(l0_t, ev_t[1:].astype(np.float64), N, th_n)
            del ev_t
            if rat_wf < wf_best:
                wf_best = rat_wf
                t_wf_best = t_try

    return {
        "n": n, "r": r, "k": k, "nz_raw": nz_raw,
        "lines_2_zeros": lines_with_2, "lines_3_zeros": lines_with_3,
        "line_min_c1": lmin_c1,
        "lin_S4_rat": lin_s4_rat,
        "t_line_star": t_star,
        "lin_SuperLov_rat": lin_superlov_rat,
        "lin_WF_c1_rat": wf_c1_rat,
        "lin_WF_best_rat": wf_best,
        "t_wf_best": t_wf_best,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Probe G6-F1 & G6-F2: F_7^*-Line-Averaged Spectral Floor + Fused S10 Water-Filling ===")

    # 1. Exact benchmark subspaces (reproducing #73 + checking U_{8,2}^{x 2}!)
    bench_cases = [
        ("U_5 (5,1)", np.array([[1, 2, 3, 5]], dtype=np.int64), True),
        ("(7,2) #39", np.array([[1, 3, 0, 3, 5], [2, 3, 2, 0, 3]], dtype=np.int64), True),
        ("U_{8,2} (8,2)", np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64), True),
    ]
    bench_out = []
    for name, P, pk in bench_cases:
        rec = eval_line_avg_subspace(P, do_wf_sweep=True, assert_pk=pk)
        rec["name"] = name
        bench_out.append(rec)
        print(
            f"  [{name:13s}] |Z|={rec['nz_raw']:4d} (lines w/ 2,3 zeros={rec['lines_2_zeros']},{rec['lines_3_zeros']}) | "
            f"LINE_min={rec['line_min_c1']:.6f} | t_line*={rec['t_line_star']:.6f} | "
            f"lin_S4={rec['lin_S4_rat']:.6f}, lin_SL={rec['lin_SuperLov_rat']:.6f}, "
            f"lin_WF(c1)={rec['lin_WF_c1_rat']:.6f}, lin_WF(t>{rec['t_line_star']:.3f})={rec['lin_WF_best_rat']:.6f} (at t={rec['t_wf_best']:.4f})"
        )

    # Exact U_{8,2}^{x 2} (n=16, r=4) check:
    # A line L = F_7*(xi_1, xi_2) lies in Z(W_{8,2} + W_{8,2}) iff for each c in {1,2,3}, c*xi_1 in Z OR c*xi_2 in Z!
    # That exists iff EITHER U_{8,2} has a line with 3 zeros, OR U_{8,2} has a line with >= 2 zeros (pick xi_1 on that line,
    # missing say c=3, and pick xi_2 so 3*xi_2 in Z)!
    u82_rec = bench_out[-1]
    u82_sq_tmax = 1 if (u82_rec["lines_3_zeros"] > 0 or (u82_rec["lines_2_zeros"] > 0 and u82_rec["nz_raw"] > 0)) else 0
    # Even better: check if U_{8,2}^{x 2} has a 2D zero subspace? For t=1, check explicitly!
    # Also compute exact LINE_min of U_{8,2}^{x 2}:
    # min_{(xi1, xi2) != (0,0)} (1/3) sum_{c=1}^3 lam(c xi1) * lam(c xi2)!
    # By minimizing over all pairs of sorted 3-tuples (a1,a2,a3) = (lam(xi1), lam(2xi1), lam(3xi1))!
    # Wait: if lines_2_zeros > 0, then (0, 0, x) paired with (y, z, 0) gives (0*y + 0*z + x*0)/3 == 0.0 EXACTLY!!
    print(
        f"  [U_{{8,2}}^{{x 2}} (n=16,r=4) EXACT]: U_{{8,2}} has {u82_rec['lines_2_zeros']} lines with 2/3 zeros & "
        f"{u82_rec['lines_3_zeros']} with 3/3 zeros => t_max(Z(W_{{8,2}}^{{+2}})) >= {u82_sq_tmax} "
        f"({'LINE_min == 0.000000 EXACTLY!' if u82_sq_tmax >= 1 else 'LINE_min > 0!'})"
    )

    # 2. Subspace families (G6-F1 & G6-F2)
    rng = np.random.default_rng(6262)
    fams = []
    for label, n, r, n_want, pk_only, enf_d5 in [
        ("pk(10,3) d>=5", 10, 3, 25, True, True),
        ("pk(11,3) d>=5", 11, 3, 8, True, True),
        ("rand(11,4)", 11, 4, 20, False, False),
        ("rand(12,4)", 12, 4, 8, False, False),
        ("rand(13,5)", 13, 5, 8, False, False),
    ]:
        tc = time.perf_counter()
        k = n - r
        if pk_only:
            Ps = pd5a.sample_3color_pk(r, k, n_want, rng, enforce_d5=enf_d5)
        else:
            Ps = [rng.integers(0, 7, size=(r, k), dtype=np.int64) for _ in range(n_want)]
        recs = [eval_line_avg_subspace(P, do_wf_sweep=True, assert_pk=pk_only) for P in Ps]
        n_ev = len(recs)
        entry = {
            "label": label, "n": n, "r": r, "k": k, "n_eval": n_ev,
            "n_Zpos": sum(1 for x in recs if x["nz_raw"] > 0),
            "n_line_pos": sum(1 for x in recs if x["line_min_c1"] > (1e-4 if k >= 8 else 1e-8)),
            "any_line_3z": sum(1 for x in recs if x["lines_3_zeros"] > 0),
            "frac_has_2z_line": sum(1 for x in recs if x["lines_2_zeros"] > 0) / max(1, n_ev),
            "line_min_med_min_max": [float(np.median([x["line_min_c1"] for x in recs])),
                                     float(np.min([x["line_min_c1"] for x in recs])),
                                     float(np.max([x["line_min_c1"] for x in recs]))],
            "t_star_med_min_max": [float(np.median([x["t_line_star"] for x in recs])),
                                   float(np.min([x["t_line_star"] for x in recs])),
                                   float(np.max([x["t_line_star"] for x in recs]))],
            "lin_S4_med_max": [float(np.median([x["lin_S4_rat"] for x in recs])),
                               float(np.max([x["lin_S4_rat"] for x in recs]))],
            "lin_SL_med_max": [float(np.median([x["lin_SuperLov_rat"] for x in recs])),
                               float(np.max([x["lin_SuperLov_rat"] for x in recs]))],
            "lin_WF_c1_med_max": [float(np.median([x["lin_WF_c1_rat"] for x in recs])),
                                  float(np.max([x["lin_WF_c1_rat"] for x in recs]))],
            "lin_WF_best_med_min_max": [float(np.median([x["lin_WF_best_rat"] for x in recs])),
                                        float(np.min([x["lin_WF_best_rat"] for x in recs])),
                                        float(np.max([x["lin_WF_best_rat"] for x in recs]))],
            "elapsed_s": time.perf_counter() - tc,
        }
        fams.append(entry)
        print(
            f"  {label:14s} (n={n_ev:2d}, Z>0:{entry['n_Zpos']:2d}, LINE>0:{entry['n_line_pos']:2d}, 3z:{entry['any_line_3z']}, 2z:{100*entry['frac_has_2z_line']:4.0f}%) | "
            f"LINE_min={entry['line_min_med_min_max'][0]:.4f} | t*={entry['t_star_med_min_max'][0]:.4f} | "
            f"S4={entry['lin_S4_med_max'][0]:.4f}, SL={entry['lin_SL_med_max'][0]:.4f}, "
            f"WF(c1)={entry['lin_WF_c1_med_max'][0]:.4f}, WF(t>t*)={entry['lin_WF_best_med_min_max'][0]:.4f} "
            f"(max={entry['lin_WF_best_med_min_max'][2]:.4f}) ({entry['elapsed_s']:.2f}s)"
        )
        # Clear permutation cache when leaving k=8? No, keep it small (only k=7,8 -> 26 MB total)
        gc.collect()

    out = {
        "elapsed_s": time.perf_counter() - t0,
        "benchmarks": bench_out,
        "u82_sq_tmax_ge": u82_sq_tmax,
        "families": fams,
    }
    out_path = Path(__file__).with_name("probe_fourier_g6_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved G6-F1/F2 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
