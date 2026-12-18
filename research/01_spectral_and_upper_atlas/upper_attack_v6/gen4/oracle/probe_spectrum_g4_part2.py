#!/usr/bin/env python3
"""Finish Spectrum Gen 4 Phase B: (12,4) scaling + G4-S2(b) anisotropic S4/S5 + G4-S3 borderline (10,3) S8(c)."""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import probe_spectrum_g4 as sg4
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20265)

    # 1. (12, 4) scaling (k=8, 12 random non-deg subspaces, ~15s)
    print("=== G4-S2(a) Finish: (12, 4, k=8, kappa=1/3) Super-Lovasz FFT ===")
    tc = time.perf_counter()
    Ps_12_4 = []
    while len(Ps_12_4) < 12:
        P = rng.integers(0, 7, size=(4, 8), dtype=np.int64)
        if s1.is_nondegenerate_P(P):
            Ps_12_4.append(P)
    recs_12 = [sg4.super_lovasz_fft_P(P, bisect_iters=12, assert_pure_kernel=False) for P in Ps_12_4]
    tstars = [x["t_star"] for x in recs_12]
    pcs = [x["per_coord_ratio"] for x in recs_12]
    cws = [x["c_W"] for x in recs_12]
    n_pos = sum(1 for ts in tstars if ts > sg4.C1_7 + 1e-6)
    tv = math.sqrt((7.0 ** (1 / 3) - 1.0) / 2.0)
    res_12_4 = {
        "n": 12, "r": 4, "k": 8, "kappa": round(1 / 3, 6), "n_eval": len(recs_12), "n_t_gt_c1": n_pos,
        "t_var": tv, "c_W_med": float(np.median(cws)),
        "tstar_min_med_max": [float(min(tstars)), float(np.median(tstars)), float(max(tstars))],
        "per_coord_min_med_max": [float(min(pcs)), float(np.median(pcs)), float(max(pcs))],
        "elapsed_s": time.perf_counter() - tc,
    }
    print(
        f"  (12,4, k=8, kappa=0.3333, rand): t*>c1={n_pos}/{len(recs_12)} | "
        f"t*=[{min(tstars):.5f}, med={np.median(tstars):.5f}, max={max(tstars):.5f}] (t_var={tv:.5f}) | "
        f"pc=[{min(pcs):.5f}, med={np.median(pcs):.5f}, max={max(pcs):.5f}] (c_W_med={np.median(cws):.4f}, {res_12_4['elapsed_s']:.2f}s)"
    )

    # 2. G4-S2(b): Anisotropic t_vec coordinate ascent on S4 (k=3) & S5 (k=4)
    print("\n=== G4-S2(b): Anisotropic t_vec Super-Lovasz on S4(k=3) & S5(k=4) ===")
    wits = lh.load_witnesses(verify=False)
    aniso_res = []
    for name, k in [("S4", 3), ("S5", 4)]:
        ta = time.perf_counter()
        U = np.unique(wits[name][:, :k], axis=0)
        nU = len(U)
        diff = np.abs(U[:, None, :] - U[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        is_close = np.all(diff <= 1, axis=2)
        eq1 = (diff == 1)

        def eval_tvec(tvec: np.ndarray):
            M = np.ones((nU, nU), dtype=np.float64)
            for j in range(k):
                M *= np.where(eq1[:, :, j], tvec[j], 1.0)
            M = np.where(is_close, M, 0.0)
            ev, vec = np.linalg.eigh(M)
            if ev[0] <= 1e-9:
                return float(ev[0]), float("inf")
            proj2 = (vec.T @ np.ones(nU)) ** 2
            return float(ev[0]), float(np.sum(proj2 / ev))

        _, ub_c1 = eval_tvec(np.full(k, sg4.C1_7))
        lo, hi = sg4.C1_7, 0.65
        for _ in range(20):
            mid = 0.5 * (lo + hi)
            if eval_tvec(np.full(k, mid))[0] > 1e-8:
                lo = mid
            else:
                hi = mid
        best_iso_ub, best_iso_t = ub_c1, sg4.C1_7
        for t in np.linspace(sg4.C1_7, lo, 15):
            ev0, ub = eval_tvec(np.full(k, t))
            if ev0 > 1e-8 and ub < best_iso_ub:
                best_iso_ub, best_iso_t = ub, t

        tvec = np.full(k, best_iso_t)
        cur_ub = best_iso_ub
        for step_sz in [0.015, 0.005, 0.0015]:
            for _ in range(2):
                improved = False
                for j in range(k):
                    for sgn in (+1.0, -1.0):
                        tv_try = tvec.copy()
                        tv_try[j] += sgn * step_sz
                        if tv_try[j] < 0.40:
                            continue
                        ev0, ub_t = eval_tvec(tv_try)
                        if ev0 > 1e-8 and ub_t < cur_ub - 1e-5:
                            tvec, cur_ub = tv_try, ub_t
                            improved = True
                if not improved:
                    break

        rec = {
            "name": name, "k": k, "U_size": nU, "th7_pow_k": sg4.THETA7 ** k,
            "schur_c1_ub": ub_c1, "iso_best_t": best_iso_t, "iso_best_ub": best_iso_ub,
            "aniso_best_tvec": [round(float(x), 6) for x in tvec], "aniso_best_ub": cur_ub,
            "gain_over_iso": best_iso_ub - cur_ub, "elapsed_s": time.perf_counter() - ta,
        }
        aniso_res.append(rec)
        print(
            f"  [{name} k={k}, |U|={nU:3d}] Schur(c1)={ub_c1:.4f} | Iso(t={best_iso_t:.5f})={best_iso_ub:.4f} | "
            f"Aniso(t={rec['aniso_best_tvec']})={cur_ub:.4f} (gain={rec['gain_over_iso']:.4f}, {rec['elapsed_s']:.2f}s)"
        )

    # 3. G4-S3: Borderline 3-color pure-kernel (10, 3) with 1 <= |Z| <= 20
    Ps_10 = sg4.sample_3color_pk(3, 7, 30, rng, max_trials=4000, enforce_d5=True)
    border = []
    for P in Ps_10:
        rf = sg4.super_lovasz_fft_P(P, bisect_iters=1, assert_pure_kernel=True)
        if 1 <= rf["n_zero"] <= 20:
            border.append(P)
        if len(border) >= 3:
            break
    r_s3 = sg4.run_g4_s3(border)

    out = {"elapsed_s": time.perf_counter() - t0, "scaling_12_4": res_12_4, "anisotropic_nonvt": aniso_res, "G4_S3": r_s3}
    out_path = Path(__file__).with_name("probe_spectrum_g4_part2_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Spectrum G4 Part 2 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
