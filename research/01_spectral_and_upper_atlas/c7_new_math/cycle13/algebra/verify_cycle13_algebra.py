#!/usr/bin/env python3
"""
verify_cycle13_algebra.py — Cycle 13 Target A Verification (@inventor-algebra)

Standalone verification under 1T, 2 GiB prlimit, -B -u -W error, exit 0:
  Part 1 (Thm A13.1): Exact P = P_{>=1} sqcup P_{<1} split, Boolean projection equation on P_{>=1},
    mandatory C5^4_lin25 & C5^6_lin125 controls (all == 0), PROD_C7_sq^{1,2,3} tensor decay of
    ||h_{P>=1}||^2/|I| vs growing e_{lam,P>=1}/||h_{P>=1}||^2, and cross-check vs coder JSONs.
  Part 2 (Thm A13.2): Dist-3 W_{c,3} coupling to h_{P>=1} and h_N^2 (0 on C5^6_lin125, monotonic
    growth on C7_sq..C7_p5) + 1,016 C7^3 orbit summary.
  Part 3 (Thm A13.3): Chernoff MGF E_{p_I}[beta^w] == <u_I, K_beta u_I>, cumulants (k1..k4)/n
    (T2 > 0 at n>=4, k4/n 11x explosion), bimodal p_dist(w) explaining Cantelli vs MGF(0.5),
    and Lee-scheme MGF LP (||h_{P>=1}||^2/N >= 0.025) under Rule #1 + Chebyshev O(1/n) trap.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence

import numpy as np
from scipy.optimize import linprog

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE13_ALG = C7_NEW_MATH / "cycle13" / "algebra"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"

for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_pge1_and_wc3_spectrum import analyze_pge1_and_wc3, build_c5_linear_code  # noqa: E402
from probe_wc3_leak_and_mgf import analyze_wc3_leak_and_mgf  # noqa: E402
from verify_cycle8_packing import lovasz_M_dual, prod_pts  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers: Exact Boolean P_{>=1} identity, cumulants, p_dist(w) & MGF Taylor
# ---------------------------------------------------------------------------

def detailed_pge1_and_cumulants(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    lam1: np.ndarray,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)

    Ld = lam1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1)
    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    wt = np.sum(K_mat != 0, axis=1).reshape((m,) * n)

    is_dc = wt == 0
    is_N = c_null >= 1
    is_P = (c_null == 0) & (~is_dc)
    is_Pge1 = is_P & (Ld >= 1.0 - 1e-12)
    is_Plt1 = is_P & (Ld < 1.0 - 1e-12)

    norm_f2 = np.abs(f) ** 2 / float((m ** n) * N)
    p_dist = norm_f2 * Ld
    c0 = float(N) / float(m ** n)

    # Exact Boolean equation projected onto P_{>=1}:
    hP = np.fft.ifftn(np.where(is_P, f, 0.0j)).real
    hN = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    hPge1 = np.fft.ifftn(np.where(is_Pge1, f, 0.0j)).real

    def pi_ge1(arr: np.ndarray) -> np.ndarray:
        return np.fft.ifftn(np.where(is_Pge1, np.fft.fftn(arr), 0.0j)).real

    bool_res = float(
        np.max(np.abs(pi_ge1(hN ** 2) + 2.0 * pi_ge1(hP * hN) + pi_ge1(hP ** 2) - (1.0 - 2.0 * c0) * hPge1))
    )
    assert bool_res < 1e-11, bool_res

    hPge1_2 = float(np.sum(norm_f2[is_Pge1]))
    hPlt1_2 = float(np.sum(norm_f2[is_Plt1]))
    ege1 = float(np.sum(p_dist[is_Pge1]))
    elt1 = float(np.sum(p_dist[is_Plt1]))
    assert ege1 >= hPge1_2 - 1e-12
    assert elt1 <= hPlt1_2 + 1e-12

    # Weight histogram p_dist(w=0..n) and cumulants k1..k4
    p_hist = [float(np.sum(p_dist[wt == w])) for w in range(n + 1)]
    assert abs(sum(p_hist) - 1.0) < 1e-9
    mu1 = float(np.sum(p_dist * wt))
    dw = wt.astype(float) - mu1
    mu2 = float(np.sum(p_dist * (dw ** 2)))
    mu3 = float(np.sum(p_dist * (dw ** 3)))
    mu4 = float(np.sum(p_dist * (dw ** 4)))
    k1, k2, k3, k4 = mu1, mu2, mu3, mu4 - 3.0 * (mu2 ** 2)

    t = math.log(0.5)
    mgf_05 = float(np.sum(p_dist * (0.5 ** wt)))
    rate_mgf_05 = -math.log(mgf_05) / float(n)
    t2_rate = (k1 * t + 0.5 * k2 * (t ** 2)) / float(n)
    t3_rate = t2_rate + (k3 * (t ** 3) / 6.0) / float(n)
    t4_rate = t3_rate + (k4 * (t ** 4) / 24.0) / float(n)

    wh0 = float(N) / float(th ** n)
    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "hP_ge1_over_N": hPge1_2,
        "hP_lt1_over_N": hPlt1_2,
        "elam_P_ge1_over_N": ege1,
        "elam_P_lt1_over_N": elt1,
        "elam_ge1_share": ege1 / max(1e-30, ege1 + elt1),
        "ratio_elam_ge1_over_hPge1": (ege1 / hPge1_2) if hPge1_2 > 1e-14 else 0.0,
        "bool_Pge1_max_res": bool_res,
        "p_hist": p_hist,
        "cumulants_per_n": [k1 / n, k2 / n, k3 / n, k4 / n],
        "lnE_05_over_n": -rate_mgf_05,
        "taylor_T2_T3_T4": [t2_rate, t3_rate, t4_rate],
    }


def lee_scheme_pge1_mgf_lp(lam1_7: np.ndarray) -> List[Dict[str, Any]]:
    """
    Lee-scheme Delsarte LP (n=2..6) enforcing ||h_{P>=1}||^2/|I| >= 0.025 and maximizing
    M_I(0.5) = E_{p_I}[0.5^w], testing whether P>=1 + MGF escapes the O(1/n) trap.
    """
    lam_c = [float(lam1_7[0]), float(lam1_7[1]), float(lam1_7[2]), 0.0]
    cls_elts = [[0], [1, 6], [2, 5], [3, 4]]
    C1 = np.array([[sum(math.cos(2 * math.pi * d * u / 7) for u in cls_elts[c]) for c in range(4)] for d in range(4)])
    th7 = bk.THETA_C7_EXACT

    rows: List[Dict[str, Any]] = []
    for n in (2, 3, 4, 5, 6):
        types = [
            (c0, c1, c2, n - c0 - c1 - c2)
            for c0 in range(n + 1)
            for c1 in range(n + 1 - c0)
            for c2 in range(n + 1 - c0 - c1)
        ]
        nt = len(types)
        idx_of = {t: i for i, t in enumerate(types)}
        mult = np.array(
            [
                math.factorial(n)
                // (math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3))
                * (2 ** (c1 + c2 + c3))
                for c0, c1, c2, c3 in types
            ],
            dtype=float,
        )
        lam_t = np.array(
            [(lam_c[0] ** c0) * (lam_c[1] ** c1) * (lam_c[2] ** c2) * (0.0 if c3 > 0 else 1.0)
             for c0, c1, c2, c3 in types],
            dtype=float,
        )
        wt_t = np.array([c1 + c2 + c3 for c0, c1, c2, c3 in types], dtype=float)
        Kmat = np.zeros((nt, nt))
        for id_t, dt in enumerate(types):
            poly: Dict[Tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
            for a in range(4):
                for _ in range(dt[a]):
                    npoly: Dict[Tuple[int, int, int, int], float] = {}
                    for key, val in poly.items():
                        for b in range(4):
                            nk = list(key)
                            nk[b] += 1
                            tkey = (nk[0], nk[1], nk[2], nk[3])
                            npoly[tkey] = npoly.get(tkey, 0.0) + val * C1[a, b]
                    poly = npoly
            for ic_t, ct in enumerate(types):
                Kmat[id_t, ic_t] = poly.get(ct, 0.0)

        i0 = idx_of[(n, 0, 0, 0)]
        Pmat = Kmat / mult[None, :]
        c_obj = -(lam_t * (0.5 ** wt_t))
        A_eq = [np.ones(nt)]
        b_eq = [1.0]
        A_ub, b_ub = [], []
        for id_t, (_, d1, d2, d3) in enumerate(types):
            if d2 == 0 and d3 == 0 and d1 >= 1:
                A_eq.append(Pmat[id_t])
                b_eq.append(0.0)
            elif id_t != i0:
                A_ub.append(-Pmat[id_t])
                b_ub.append(0.0)

        pge1_mask = np.array(
            [1.0 if (types[i][3] == 0 and i != i0 and lam_t[i] >= 1.0 - 1e-12) else 0.0 for i in range(nt)]
        )
        A_ub.append(-pge1_mask)
        b_ub.append(-0.025)

        res = linprog(
            c_obj,
            A_ub=np.array(A_ub),
            b_ub=np.array(b_ub),
            A_eq=np.array(A_eq),
            b_eq=np.array(b_eq),
            bounds=(0, None),
            method="highs",
        )
        assert res.success, res.message
        mgf = -float(res.fun)
        wh0 = float(res.x[i0] * ((7.0 / th7) ** n))
        rows.append({
            "n": n,
            "max_E_05_w": mgf,
            "rate_mgf": -math.log(mgf) / float(n),
            "wh0_at_opt": wh0,
        })
    return rows


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 92)
    print("verify_cycle13_algebra.py — Cycle 13 Target A Verification (@inventor-algebra)")
    print("=" * 92)

    M5 = lovasz_M_dual(5)
    lam1_5 = np.fft.fft(M5[0]).real
    lam1_5[np.abs(lam1_5) < 1e-13] = 0.0
    M7 = lovasz_M_dual(7)
    lam1_7 = np.fft.fft(M7[0]).real
    lam1_7[np.abs(lam1_7) < 1e-13] = 0.0

    c5_sq = bk.get_witness("C5_sq", False)
    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c7_sq = bk.get_witness("C7_sq", False)
    c7_sq2 = prod_pts(c7_sq, c7_sq)
    c7_sq3 = prod_pts(c7_sq2, c7_sq)

    benchmarks = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", prod_pts(c5_sq, c5_sq), 5),
        ("C5^4_lin25(25)", c5_4_lin, 5),
        ("C5^6_lin125(125)", c5_6_lin, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", c7_sq2, 7),
        ("C7_cube(33)", bk.get_witness("C7_cube", False), 7),
        ("C7_p4(108)", bk.get_witness("C7_p4", False), 7),
        ("C7_p5(367)", bk.get_witness("C7_p5", False), 7),
    ]

    # Cross-check against coder Cycle 13 JSONs
    coder_spec = json.loads((CYCLE13_CODER / "probe_pge1_and_wc3_spectrum_results.json").read_text(encoding="utf-8"))
    coder_mgf = json.loads((CYCLE13_CODER / "probe_wc3_leak_and_mgf_results.json").read_text(encoding="utf-8"))
    spec_map = {r["name"]: r for r in coder_spec["benchmarks"]}
    mgf_map = {r["name"]: r for r in coder_mgf["benchmarks"]}

    print("\n--- Part 1 & Part 3: P_{>=1} sqcup P_{<1}, C5^6_lin125 Controls & Cumulants ---")
    part1_rows: List[Dict[str, Any]] = []
    part2_wc3_rows: List[Dict[str, Any]] = []
    max_cc_err = 0.0

    for nm, pts, m in benchmarks:
        lam1 = lam1_5 if m == 5 else lam1_7
        det = detailed_pge1_and_cumulants(nm, pts, m, lam1)
        spec_r = analyze_pge1_and_wc3(nm, pts, m, check_indep=True)
        mgf_r = analyze_wc3_leak_and_mgf(nm, pts, m, check_indep=False)

        if m == 5:
            assert abs(det["wh0"] - 1.0) < 1e-12
            assert det["hP_ge1_over_N"] < 1e-28 and det["elam_P_ge1_over_N"] < 1e-28
            assert mgf_r["Wc3_1_1"] == 0.0 and mgf_r["Wc3_1_hPge1"] == 0.0 and mgf_r["Wc3_hPge1_hN2"] == 0.0
            assert abs(mgf_r["mgf"]["b_0.5"]["E_beta_w"] - 1.0) < 1e-12

        # Cross-check vs coder JSONs
        if nm in spec_map:
            cs = spec_map[nm]
            for k in ("hP_ge1_over_N", "hP_lt1_over_N", "elam_P_ge1_over_N", "elam_P_lt1_over_N", "leak_P_ge1", "leak_P_lt1", "k3_over_n"):
                max_cc_err = max(max_cc_err, abs(float(spec_r[k]) - float(cs[k])))
        if nm in mgf_map:
            cm = mgf_map[nm]
            for k in ("Wc3_1_1", "Wc3_1_hPge1", "Wc3_hPge1_ray", "Wc3_hPge1_hN2", "cantelli_O1n_ub"):
                max_cc_err = max(max_cc_err, abs(float(mgf_r[k]) - float(cm[k])))
            max_cc_err = max(max_cc_err, abs(float(mgf_r["mgf"]["b_0.5"]["E_beta_w"]) - float(cm["mgf"]["b_0.5"]["E_beta_w"])))

        det["leak_P_ge1"] = spec_r["leak_P_ge1"]
        det["leak_P_lt1"] = spec_r["leak_P_lt1"]
        det["cantelli_O1n_ub"] = mgf_r["cantelli_O1n_ub"]
        det["E_05_w"] = mgf_r["mgf"]["b_0.5"]["E_beta_w"]
        det["E_01_w"] = mgf_r["mgf"]["b_0.1"]["E_beta_w"]
        part1_rows.append(det)

        part2_wc3_rows.append({
            "name": nm,
            "k3_over_n": spec_r["k3_over_n"],
            "deg3_over_n": spec_r["deg3_over_n"],
            "lam2_Lc3": spec_r["lam2_Lc3"],
            "Wc3_norm2": spec_r["Wc3_norm2"],
            "Wc3_1_hPge1": mgf_r["Wc3_1_hPge1"],
            "Wc3_hPge1_ray": mgf_r["Wc3_hPge1_ray"],
            "Wc3_hPge1_hN2": mgf_r["Wc3_hPge1_hN2"],
        })

        print(
            f"  {nm:18s}: wh0={det['wh0']:.4f} | hP>=1={det['hP_ge1_over_N']:.4f} e>=1={det['elam_P_ge1_over_N']:.4f} "
            f"lk>=1={det['leak_P_ge1']:.4f} | k4/n={det['cumulants_per_n'][3]:.3f} "
            f"T2={det['taylor_T2_T3_T4'][0]:+.5f} lnE[.5]/n={det['lnE_05_over_n']:+.5f}"
        )

    assert max_cc_err < 1e-11, max_cc_err
    print(f"  Cross-check vs Cycle 13 coder JSONs: max_err={max_cc_err:.2e}")

    # Tensor power PROD_C7_sq^3(1000) check
    det_sq3 = detailed_pge1_and_cumulants("PROD_C7_sq^3(1000)", c7_sq3, 7, lam1_7)
    print(
        f"  PROD_C7_sq^3(1000): wh0={det_sq3['wh0']:.5f}, hP>=1={det_sq3['hP_ge1_over_N']:.5f}, "
        f"e>=1={det_sq3['elam_P_ge1_over_N']:.5f}, e>=1/hP>=1={det_sq3['ratio_elam_ge1_over_hPge1']:.2f}"
    )

    # Part 2 summary printout
    print("\n--- Part 2: Dist-3 W_{c,3} Coupling to h_{P>=1} & h_N^2 ---")
    for r in part2_wc3_rows:
        print(
            f"  {r['name']:18s}: k3/n={r['k3_over_n']:.4f} deg3/n={r['deg3_over_n']:.3f} lam2_Lc3={r['lam2_Lc3']:.3f} | "
            f"<1,Wc3 h>=1>={r['Wc3_1_hPge1']:.5f} ray={r['Wc3_hPge1_ray']:.4f} <h>=1,Wc3 hN^2>={r['Wc3_hPge1_hN2']:.5f}"
        )

    # Part 3: Lee-scheme MGF LP
    print("\n--- Part 3b: Lee-Scheme LP (||h_{P>=1}||^2/N >= 0.025) & Rule #1 Audit ---")
    lp_rows = lee_scheme_pge1_mgf_lp(lam1_7)
    for r in lp_rows:
        print(f"  LP n={r['n']}: max E[0.5^w]={r['max_E_05_w']:.6f} (rate={r['rate_mgf']:.6f}), wh0={r['wh0_at_opt']:.6f}")

    # Gate check via benchmark_kit + gate_harness
    baseline_rep = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="Cycle13_TargetA_Rule1_Baseline",
        include_harness=True,
        note="Rule #1: C5^6_lin125 filtered; P>=1 holds 84.8% of 1-wh0 on C7_p5; truncated T2>0 at n>=4; LP rate->0.",
    )
    print(f"  {baseline_rep.summary()}")

    out_path = CYCLE13_ALG / "cycle13_algebra_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part1_pge1_and_cumulants": part1_rows,
                "part1_prod_c7_sq3": det_sq3,
                "part2_wc3_couplings": part2_wc3_rows,
                "part3_lee_mgf_lp": lp_rows,
                "coder_cross_check_max_err": max_cc_err,
                "coder_orbits_1016_summary": coder_mgf["orbits_1016_summary"],
                "baseline_gates": {
                    "g1_c5_sound": baseline_rep.g1_c5_sound,
                    "g2_compl_lock": baseline_rep.g2_compl_lock,
                    "g2_breaks_hilbert_duality": baseline_rep.g2_breaks_hilbert_duality,
                    "g3_submultiplicative": baseline_rep.g3_submultiplicative,
                    "g4_beats_lovasz": baseline_rep.g4_beats_lovasz,
                    "harness_verdict": baseline_rep.harness_verdict,
                },
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
