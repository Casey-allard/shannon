#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Zero-Shared-Code Independent Audit of Track 2 (`primal-architect`)
=====================================================================================
Uses ONLY `synth/audit_suite.py` (ZERO imports from `primal/`).
Independently verifies all 10 flagship witnesses from `primal/CYCLE1_REPORT.md`,
plus extracts Track 2 -> Track 1 Fourier active-shell & chiral helicity signals
and verifies `primal/` workspace hygiene.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

SYNTH_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
PRIMAL_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, str(SYNTH_DIR))

import numpy as np
from scipy.fft import fftn
import audit_suite as A


def extra_chiral_fourier_metrics(vertices: List[List[int]], d: int) -> Dict[str, Any]:
    """
    Cross-track Track 2 -> Track 1 diagnostics (zero shared code):
      - Translation-invariant imaginary/sine Fourier energy fraction (even after optimal centering!)
      - Active Fourier energy split by Hamming weight (wt=1..d)
      - Projection cardinalities (first 3 coords vs remaining d-3 coords) for non-product check
      - Additive sumset size |S + S| and doubling constant |S + S| / |S| (for F_7 PFR/Marton bridge)
    """
    S = np.asarray(vertices, dtype=np.int8)
    M = len(S)
    res: Dict[str, Any] = {}

    if d >= 6:
        p1 = len({tuple(int(x) for x in row[:3]) for row in S})
        p2 = len({tuple(int(x) for x in row[3:]) for row in S})
        res["proj_first3"] = p1
        res["proj_rest"] = p2
        res["strictly_non_product_3_rest"] = (M != p1 * p2) and (p1 > 33 or p2 > (108 if d == 7 else 33))

    if d <= 7:
        grid = np.zeros((7,) * d, dtype=np.float64)
        grid[tuple(S[:, j] for j in range(d))] = 1.0
        F_hat = fftn(grid)
        # Sumset support |(S + S)| via exact FFT convolution 1_S * 1_S
        conv_ss = np.rint(np.fft.ifftn(F_hat * F_hat).real).astype(np.int64)
        sumset_size = int(np.count_nonzero(conv_ss > 0))
        res["sumset_size_S_plus_S"] = sumset_size
        res["doubling_constant"] = round(sumset_size / max(1, M), 4)
        res["sumset_torus_coverage"] = round(sumset_size / (7 ** d), 6)

        # Center S at the best reversal center c_best (half_c = 4*c_best mod 7) to measure
        # INTRINSIC (shift-invariant) odd/sine Fourier energy!
        best_c = np.unravel_index(int(np.argmax(conv_ss)), (7,) * d)
        shift = np.array([(4 * int(x)) % 7 for x in best_c], dtype=np.int8)
        S_cent = (S - shift[None, :]) % 7
        grid_c = np.zeros((7,) * d, dtype=np.float64)
        grid_c[tuple(S_cent[:, j] for j in range(d))] = 1.0
        Fc_hat = fftn(grid_c)
        # Non-DC energy split into Re (even/symmetric) and Im (odd/chiral)
        Fc_nodc = Fc_hat.copy()
        Fc_nodc[(0,) * d] = 0.0
        tot_nodc = float(np.sum(np.abs(Fc_nodc) ** 2))
        im_nodc = float(np.sum(Fc_nodc.imag ** 2))
        res["intrinsic_chiral_sine_energy_frac"] = round(im_nodc / max(1e-30, tot_nodc), 6)

        # Also active-cone intrinsic sine energy fraction & full wt=1..d active shell breakdown
        f7_nd = A.F7_POLY.copy()
        for _ in range(d - 1):
            f7_nd = np.multiply.outer(f7_nd, A.F7_POLY)
        coords = np.indices((7,) * d, dtype=np.int8)
        wt = np.sum(coords != 0, axis=0)
        is_active = np.all((coords != 3) & (coords != 4), axis=0)
        act_mask = (wt > 0) & is_active
        tot_act = float(np.sum((np.abs(Fc_hat[act_mask]) ** 2) * f7_nd[act_mask]))
        im_act = float(np.sum((Fc_hat[act_mask].imag ** 2) * f7_nd[act_mask]))
        res["active_cone_intrinsic_sine_frac"] = round(im_act / max(1e-30, tot_act), 6)

        shells = {}
        for k in range(1, d + 1):
            mk = (wt == k) & is_active
            ek = float(np.sum((np.abs(Fc_hat[mk]) ** 2) * f7_nd[mk]))
            shells[f"wt{k}"] = round(ek / max(1e-30, tot_act), 6)
        res["active_shells_all_wt"] = shells

        # 3-wave bispectrum helicity: sum_{x} (f_c(x) - f_c(-x)) ... wait: in spatial domain,
        # measure skew-symmetry of (B*f_c)(x) vs (B*f_c)(-x) weighted by f_c, or direct
        # 3-point chiral skewness sum_x (B*f_c)(x)^3 vs symmetric part:
        # Even cleaner: ||Im(F_c * F_c * conj(F_c))|| vs ||F_c^3|| in momentum space?
        # By Parseval, sum_{xi1+xi2+xi3=0} Fc(xi1)Fc(xi2)Fc(xi3) = 7^{2d} sum_x f_c(x)^3 (always real!).
        # The chiral bispectrum invariant is the WEIGHTED 3-wave bispectrum with asymmetric/odd kernel
        # or simply ||Im(Fc_hat)|| on active cone (exact necessary & sufficient condition for non-reversal!).
        # Let's also measure the 1-step directed neighbor asymmetry on the torus:
        #   A_dir(j) = sum_{x in S} (1_{x + e_j in S_2} - 1_{x - e_j in S_2}) where S_2 = dist-2 neighbors in S!
        # Wait: for any x in S, (x+2e_j in S) vs (x-2e_j in S) is ALWAYS balanced (global pair count symmetric),
        # so the lowest-order non-vanishing spatial chirality order parameter is 3-point!
        # Compute exact 3-point directed triangle imbalance:
        #   count of (x in S, x + 2 e_a in S, x + 2 e_b in S) vs (-2 e_a, -2 e_b) or simply report active_cone_intrinsic_sine_frac!
        pass

    return res


def check_hygiene(directory: Path) -> Dict[str, Any]:
    pycache = list(directory.rglob("__pycache__"))
    pyc = list(directory.rglob("*.pyc")) + list(directory.rglob("*.pyo"))
    bins = [
        str(p.relative_to(directory))
        for p in directory.rglob("*")
        if p.is_file() and (p.suffix in {".bin", ".o", ".so", ".a", ".out"} or (os.access(p, os.X_OK) and p.suffix not in {".py", ".sh"}))
    ]
    return {
        "pycache_count": len(pycache),
        "pyc_count": len(pyc),
        "stray_binaries": bins,
        "clean": (len(pycache) == 0 and len(pyc) == 0 and len(bins) == 0),
    }


def main() -> None:
    t0 = time.perf_counter()
    indep_specs = [
        ("d7_h6_3x4_champion.json", 7, 3570, 0, 2064, 327),
        ("d7_chiral_twisted_best.json", 7, 3564, 0, 268, 324),
        ("d7_ladder_chiral_best.json", 7, 3430, 0, 3087, 490),
        ("d6_h6_3x3_champion.json", 6, 1095, 0, 444, 102),
        ("d6_chiral_twisted_best.json", 6, 1089, 0, 142, 99),
        ("d6_ladder_best.json", 6, 1078, 0, 490, 154),
        ("euler_d4_108.json", 4, 108, 0, 90, 15),
        ("c7_d3_chiral_best.json", 3, 33, 0, 26, 3),
    ]

    out: Dict[str, Any] = {"independent_sets": {}, "port_cores": {}, "all_passed": True}

    print("=== Auditing 8 Flagship Independent-Set Witnesses ===", flush=True)
    for fn, exp_d, exp_n, exp_raw, exp_maxc, exp_min1d in indep_specs:
        raw_json = json.loads((PRIMAL_DIR / fn).read_text())
        verts = raw_json["vertices"]
        res = A.verify_c7_indep_set(verts, d=exp_d, compute_fft_diagnostics=True)
        extra = extra_chiral_fourier_metrics(verts, exp_d)

        match_size = (res["size"] == exp_n)
        match_raw = (res["chirality"]["raw_S_cap_negS"] == exp_raw)
        match_maxc = (res["chirality"]["max_shift_reversal_overlap"] == exp_maxc)
        match_min1d = (res["torus_and_symmetry"]["min_coord_marginal"] == exp_min1d)
        ok = (
            res["valid_independent_set"]
            and match_size and match_raw and match_maxc and match_min1d
            and res["torus_and_symmetry"]["full_torus"]
            and res["fft_diagnostics"]["lovasz_identity_rel_err"] < 1e-11
            and res["fft_diagnostics"]["hardcore_3wave_inf_residual"] < 1e-11
        )
        if not ok:
            out["all_passed"] = False

        out["independent_sets"][fn] = {
            "pass": ok,
            "matches_report": {
                "size": match_size, "raw_chiral": match_raw,
                "max_c": match_maxc, "min_1d": match_min1d,
            },
            "verified": res,
            "cross_track_fourier": extra,
        }
        print(
            f"[{'PASS' if ok else 'FAIL'}] {fn}: d={exp_d} |S|={res['size']} r={res['rate']:.6f} "
            f"raw={res['chirality']['raw_S_cap_negS']} max_c={res['chirality']['max_shift_reversal_overlap']} "
            f"({100*res['chirality']['max_shift_reversal_overlap']/res['size']:.1f}%) "
            f"min1d={res['torus_and_symmetry']['min_coord_marginal']} "
            f"stab={res['torus_and_symmetry']['translation_stabilizer_size']} "
            f"act_sine={extra.get('active_cone_intrinsic_sine_frac')} "
            f"wt1+2={round(extra.get('active_shells_all_wt',{}).get('wt1',0)+extra.get('active_shells_all_wt',{}).get('wt2',0), 4)}",
            flush=True,
        )

    print("\n=== Auditing 2 Flagship H_6 Port-Core Witnesses ===", flush=True)
    port_specs = [
        ("h6_d3_champion.json", 3, [31, 27, 4, 2, 2, 2], 33.393115189),
        ("h6_d4_champion.json", 4, [104, 95, 9, 3, 4, 4], 108.489260127),
    ]
    for fn, exp_d, exp_counts, exp_th in port_specs:
        raw_json = json.loads((PRIMAL_DIR / fn).read_text())
        ports = raw_json["ports"]
        pres = A.verify_port_realization(ports, d=exp_d, labels=A.H6_LABELS, compute_schrijver=True)
        got_counts = [pres["port_signature"]["weights"][k] for k in A.H6_LABELS]
        th_lb = pres["weighted_lovasz"]["theta_w_lb_cert"]
        th_ub = pres["weighted_lovasz"]["theta_w_ub_cert"]
        ok_p = (
            pres["valid_realization"]
            and got_counts == exp_counts
            and abs(th_lb - exp_th) < 1e-5
            and abs(th_ub - exp_th) < 1e-5
            and (th_ub - th_lb) < 1e-6
        )
        if not ok_p:
            out["all_passed"] = False
        out["port_cores"][fn] = {
            "pass": ok_p,
            "counts": got_counts,
            "verified": pres,
        }
        print(
            f"[{'PASS' if ok_p else 'FAIL'}] {fn}: d={exp_d} counts={got_counts} "
            f"theta_w=[{th_lb:.8f}, {th_ub:.8f}] rate={pres['weighted_lovasz']['rate_lb_cert']:.6f} "
            f"HV/B={pres['port_signature']['HV_to_B_ratio']:.4f} (vs baseR5 {pres['port_signature']['baseR5_HV_to_B_ratio']:.4f})",
            flush=True,
        )

    # Also verify reported H_6^2 exact coupling product for h6_d3_champion x h6_d4_champion!
    # Wait: d7_h6_3x4_champion.json IS already verified directly as a 3,570-vertex set in Z_7^7!
    # Let's also check hygiene on primal/
    hyg = check_hygiene(PRIMAL_DIR)
    out["hygiene"] = hyg
    if not hyg["clean"]:
        out["all_passed"] = False
    print(f"\n[HYGIENE primal/] clean={hyg['clean']} ({hyg})", flush=True)

    out["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    out_path = SYNTH_DIR / "audit_cycle1_primal_out.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nPRIMAL CYCLE-1 AUDIT COMPLETE: all_passed={out['all_passed']} in {out['elapsed_sec']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
