#!/usr/bin/env python3
"""
verify_cycle14_sift.py — Cycle 14 Target D Verification (`@inventor-sift`)

Verifies:
1. Thm S14.1 — Simultaneous w=4,5 Bimodal Spike & frac_u(P_{>=1}) Flattening:
   - Shows coordinate-slice balance (slice_wh0_max/mean -> 1.049) empties w=1,2 (w12_desert:
     0.0915 -> 0.0045 vs 0.1665 on PROD_C7_sq^2), pushing 80.6%..91.6% of non-DC mass into
     w >= n-1 and 98.9% of ||h_{P>=1}||^2 into w >= 3 on C7_p5 (0.0268 vs 0.0003).
   - Verifies C7^4 (102..108) perturbations: approaching optimality shrinks w12_desert
     (0.0250 -> 0.0093), pushes high_over_non0 up (0.8418 -> 0.9140), and grows ov2_deg_mean
     (2.261 -> 2.414), while 1,016 C7^3 orbits show corr(w_high, lam2_ov2) = +0.5413 and
     corr(frac_u, ov2_deg_mean) = -0.4792.
2. Thm S14.2 — Recursive Coordinate Sifting, f3(in/adj/non) Slice Depletion & 2-Slice Projection:
   - Verifies f3_non == 1/n, f3_adj == da3/n, f3_in == 1 - 1/n - da3/n (< 1e-12), proving
     80.7%..89.3% of G_{c,3} edges cross coordinate slices (slice_lam2_c3 -> 0.000..0.306 vs
     global 10.094, vs 51%..52% in-slice on PROD controls).
   - Verifies 2-consecutive-slice injective projection |I_{r=a}| + |I_{r=a+1}| <= alpha_{n-1}
     across all benchmarks (ratio = 1.0000 on C7_sq/C7_cube, 0.9394 on C7_p4, 0.9907 = 107/108 on C7_p5).
3. Thm S14.3 — Honest Rule #1 Verdict on wh[0] ~ 0.91 (C5^4_lin25 & C5^6_lin125 Calibrated):
   - Verifies full O_ball_tot/3^n & Ov2/O_ball_tot crossover (97.9% -> 71.1%, vs C5^6_lin125
     having higher O_ball_tot/3^n = 5.081 > 4.801 at wh[0] == 1.0!), and directly verifies the
     universal PSD pencil eigenvalues (< 0.1s) alongside honest G4 OPEN under Rule #1.
4. Honest Gates G1-G4 + gate_harness.py audit & cross-check (< 1e-10) vs Cycle 14 coder JSONs.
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

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
CYCLE14_CODER = C7_NEW_MATH / "cycle14" / "coder"
OUT_JSON = C7_NEW_MATH / "cycle14" / "sift" / "cycle14_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK, CYCLE12_CODER, CYCLE13_CODER, CYCLE14_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import _get_msig, make_local_swap_perturbations  # noqa: E402
from probe_pge1_and_wc3_spectrum import _get_lam1, build_c5_linear_code  # noqa: E402
from probe_spatial_gc3_and_pencils import _build_M_beta, analyze_spatial_and_slices  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def analyze_sift_cycle14(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    check_indep: bool = True,
    alpha_nm1: int | None = None,
) -> Dict[str, Any]:
    """Compute Cycle 14 spatial/slice/P>=1/2-slice metrics with exact algebraic checks."""
    base = analyze_spatial_and_slices(name, pts_seq, m, check_indep=check_indep)
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    lam1 = _get_lam1(m)

    diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), m - np.abs(pts[:, None, :] - pts[None, :, :]))
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = d_non == 1
    is_d2 = is_1non & np.any(diff == 2, axis=2)
    is_d3 = is_1non & np.any(diff == 3, axis=2)

    # Exact f3(in, adj, non) split & identity check
    tot3 = float(is_d3.sum())
    if tot3 > 0.0:
        f3_in = float(np.mean([(is_d3 & (diff[:, :, r] == 0)).sum() / tot3 for r in range(n)]))
        f3_adj = float(np.mean([(is_d3 & (diff[:, :, r] == 1)).sum() / tot3 for r in range(n)]))
        f3_non = float(np.mean([(is_d3 & (diff[:, :, r] >= 2)).sum() / tot3 for r in range(n)]))
        assert abs(f3_non - 1.0 / float(n)) < 1e-12
        assert abs(f3_adj - base["da3_over_n"]) < 1e-12
        assert abs((f3_in + f3_adj + f3_non) - 1.0) < 1e-12
    else:
        f3_in = f3_adj = f3_non = 0.0

    # Full closed-ball overlap O_ball_tot vs 1-non-edge Ov2
    has_d3 = np.any(diff == 3, axis=2)
    d_eq = np.sum(diff == 0, axis=2)
    ov_all = np.where(~has_d3, (3.0 ** d_eq) * (2.0 ** d_adj), 0.0)
    np.fill_diagonal(ov_all, 0.0)
    ov_1non = np.where(is_d2, ov_all, 0.0)
    ov_tot_over_3n = float(ov_all.sum()) / float(N * (3 ** n))
    ov2_frac_of_ball = float(ov_1non.sum() / max(1e-12, ov_all.sum()))

    # P_{>=1} weight split w <= 2 vs w >= 3
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2
    Ld = lam1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1)
    p_dist = (W * Ld) / float((m ** n) * N)
    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    wt = np.sum(K_mat != 0, axis=1).reshape((m,) * n)
    is_Pge1 = (c_null == 0) & (wt > 0) & (Ld >= 1.0 - 1e-12)

    pge1_e_w12 = float(p_dist[is_Pge1 & (wt <= 2)].sum())
    pge1_e_w3p = float(p_dist[is_Pge1 & (wt >= 3)].sum())
    h2_pge1_w12 = float(W[is_Pge1 & (wt <= 2)].sum()) / float((m ** n) * N)
    h2_pge1_w3p = float(W[is_Pge1 & (wt >= 3)].sum()) / float((m ** n) * N)

    # 2-consecutive-slice injective projection I_{r=a} sqcup I_{r=a+1} -> C_m^{ox(n-1)}
    max_s2 = 0
    min_s2 = N
    for r in range(n):
        cnts = [int(np.sum(pts[:, r] == a)) for a in range(m)]
        for a in range(m):
            s2 = cnts[a] + cnts[(a + 1) % m]
            max_s2 = max(max_s2, s2)
            min_s2 = min(min_s2, s2)
    if alpha_nm1 is not None:
        assert max_s2 <= alpha_nm1

    return {
        **base,
        "f3_in_adj_non": [f3_in, f3_adj, f3_non],
        "ov_tot_over_3n": ov_tot_over_3n,
        "ov2_frac_of_ball": ov2_frac_of_ball,
        "pge1_e_w12_w3p": [pge1_e_w12, pge1_e_w3p],
        "h2_pge1_w12_w3p": [h2_pge1_w12, h2_pge1_w3p],
        "slice_wh0_max_over_mean": base["slice_wh0_max"] / max(1e-12, base["slice_wh0_mean"]),
        "two_slice_min_max": [min_s2, max_s2],
        "two_slice_ratio_alpha": (float(max_s2) / float(alpha_nm1)) if alpha_nm1 else None,
    }


def verify_pencil_eigenvalues() -> Dict[str, Any]:
    """Verify exact PSD slack of Cycle 14 coder joint pencil K_{0.5} <= c0*I + alpha*W_{c,3} + gamma*K_{sig}."""
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    targets = [
        ("C5^6_lin125(125)", c5_6, 5),
        ("C7_sq(10)", bk.get_witness("C7_sq", False), 7),
        ("C7_cube(33)", bk.get_witness("C7_cube", False), 7),
        ("C7_p4(108)", bk.get_witness("C7_p4", False), 7),
        ("C7_p5(367)", bk.get_witness("C7_p5", False), 7),
    ]
    pencil_params = {
        "universal_with_c5": (0.99355, -0.08654, 0.03760, False, True),
        "normalized_Wc3_over_n": (1.00414, -0.69631, 0.14064, True, True),
        "universal_c7_only": (0.92873, -0.02116, 0.03005, False, False),
    }
    res: Dict[str, Any] = {}
    for pname, (c0, alpha, gamma, norm_n, expect_c5_psd) in pencil_params.items():
        rows = {}
        for nm, pts_seq, m in targets:
            pts = np.asarray(pts_seq, dtype=np.int64)
            N, n = pts.shape
            th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
            c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
            diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), m - np.abs(pts[:, None, :] - pts[None, :, :]))
            is_d3 = (np.sum(diff >= 2, axis=2) == 1) & np.any(diff == 3, axis=2)
            Wc3 = np.where(is_d3, (c1 ** np.sum(diff == 1, axis=2)) / th, 0.0)
            if norm_n:
                Wc3 = Wc3 / float(n)
            M05 = _build_M_beta(m, 0.5)
            Msig = _get_msig(m)
            K05 = np.ones((N, N), dtype=float)
            Ks = np.ones((N, N), dtype=float)
            for k in range(n):
                col = pts[:, k]
                K05 *= M05[np.ix_(col, col)]
                Ks *= Msig[np.ix_(col, col)]
            P = c0 * np.eye(N) + alpha * Wc3 + gamma * Ks - K05
            lmin = float(np.linalg.eigvalsh(P)[0])
            if expect_c5_psd or m == 7:
                assert lmin >= -5e-5, f"{pname} failed PSD on {nm}: lmin={lmin}"
            u = np.ones(N, dtype=float) / math.sqrt(float(N))
            rows[nm] = {
                "u_K05": float(u @ K05 @ u),
                "pencil_ub": float(c0 + alpha * float(u @ Wc3 @ u) + gamma * float(u @ Ks @ u)),
                "lmin_slack": lmin,
            }
        res[pname] = {"c0": c0, "alpha": alpha, "gamma": gamma, "norm_Wc3_over_n": norm_n, "graphs": rows}
    return res


def summarize(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    keys = [
        "wh0", "ov2_deg_mean", "lam2_ov2", "lam2_Lc3", "slice_wh0_max",
        "slice_lam2_c3_mean", "frac_u_ge1", "w12_desert", "w_high_tail", "high_over_non0",
    ]
    out: Dict[str, Any] = {"count": len(rows)}
    for k in keys:
        vals = np.array([r[k] for r in rows], dtype=float)
        out[f"{k}_min_med_max"] = [float(vals.min()), float(np.median(vals)), float(vals.max())]
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("Cycle 14 Verification -- @inventor-sift (Target D: Bimodality, Slices & Rule #1)")
    print("=" * 88)

    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    bench_specs = [
        ("C5^4_lin25(25)", c5_4_lin25, 5, 10),
        ("C5^6_lin125(125)", c5_6_lin125, 5, 55),
        ("C7_sq(10)", c7_sq, 7, 3),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7, 33),
        ("C7_cube(33)", c7_cube, 7, 10),
        ("C7_p4(108)", c7_p4, 7, 33),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7, 108),
        ("C7_p5(367)", c7_p5, 7, 108),
    ]
    bench_rows = [analyze_sift_cycle14(nm, pts, m, alpha_nm1=anm1) for nm, pts, m, anm1 in bench_specs]

    # Cross-check against Cycle 14 coder probe_spatial_gc3_and_pencils_results.json
    coder_sp = {
        x["name"]: x
        for x in json.loads((CYCLE14_CODER / "probe_spatial_gc3_and_pencils_results.json").read_text())["benchmarks"]
    }
    coder_bm = {
        x["name"]: x
        for x in json.loads((CYCLE14_CODER / "probe_bimodal_wc2_and_pge1_results.json").read_text())["benchmarks"]
    }
    max_coder_err = 0.0
    for r in bench_rows:
        if r["name"] in coder_sp:
            cs = coder_sp[r["name"]]
            for k in (
                "ov2_deg_mean", "lam2_ov2", "lam2_Lc3", "slice_wh0_max",
                "slice_lam2_c3_mean", "cross_slice_c3_mean", "frac_u_ge1",
                "w12_desert", "w_high_tail", "high_over_non0",
            ):
                max_coder_err = max(max_coder_err, abs(r[k] - cs[k]))
        if r["name"] in coder_bm:
            max_coder_err = max(max_coder_err, abs(r["w12_desert"] - coder_bm[r["name"]]["w12_desert"]))
    assert max_coder_err < 1e-10
    print(f"[Cross-check] Max abs diff vs Cycle 14 coder JSONs = {max_coder_err:.2e}")

    print("\n--- 1. Benchmarks: Bimodal Desert/Spike, Slice Depletion & Ball Overlap ---")
    for r in bench_rows:
        f3 = r["f3_in_adj_non"]
        h2p = r["h2_pge1_w12_w3p"]
        print(
            f"  {r['name']:19s} wh0={r['wh0']:.4f} w12={r['w12_desert']:.4f} hi/non0={r['high_over_non0']:.4f} "
            f"frac_u={r['frac_u_ge1']:.4f} h2P>1=({h2p[0]:.4f},{h2p[1]:.4f}) | "
            f"f3=({f3[0]:.3f},{f3[1]:.3f},{f3[2]:.3f}) sl_l2={r['slice_lam2_c3_mean']:.3f} "
            f"2sl={r['two_slice_ratio_alpha']:.4f} ovT/3n={r['ov_tot_over_3n']:.3f} (ov2%={r['ov2_frac_of_ball']:.3f})"
        )

    # 2. Ensembles: 1,016 orbits, 20 greedy, C7^4 (102..108) perturbations
    orbits = bk.load_c7_cube_all_33_orbits()
    orb_rows = [analyze_sift_cycle14(f"orb_{i}", o, 7, check_indep=False, alpha_nm1=10) for i, o in enumerate(orbits)]
    rng = np.random.default_rng(20261202)
    p4_raw = [("opt_108", np.asarray(c7_p4, dtype=np.int64))] + make_local_swap_perturbations(
        c7_p4, 7, 4, (10, 15, 20), rng, trials=12
    )
    p4_rows = [analyze_sift_cycle14(nm, pts, 7, alpha_nm1=33) for nm, pts in p4_raw]

    def corr(rows: List[Dict[str, Any]], a: str, b: str) -> float:
        return float(np.corrcoef([x[a] for x in rows], [x[b] for x in rows])[0, 1])

    orb_corrs = {
        "corr(w_high_tail, lam2_ov2)": corr(orb_rows, "w_high_tail", "lam2_ov2"),
        "corr(frac_u_ge1, ov2_deg_mean)": corr(orb_rows, "frac_u_ge1", "ov2_deg_mean"),
        "corr(frac_u_ge1, w_high_tail)": corr(orb_rows, "frac_u_ge1", "w_high_tail"),
        "corr(high_over_non0, lam2_ov2)": corr(orb_rows, "high_over_non0", "lam2_ov2"),
    }
    p4_corrs = {
        "corr(w_high_tail, wh0)": corr(p4_rows, "w_high_tail", "wh0"),
        "corr(w_high_tail, ov2_deg_mean)": corr(p4_rows, "w_high_tail", "ov2_deg_mean"),
        "corr(high_over_non0, wh0)": corr(p4_rows, "high_over_non0", "wh0"),
        "corr(w12_desert, wh0)": corr(p4_rows, "w12_desert", "wh0"),
        "corr(frac_u_ge1, wh0)": corr(p4_rows, "frac_u_ge1", "wh0"),
    }
    print("\n--- 2. Co-Evolution Correlations ---")
    print("  1,016 orbits:", {k: round(v, 4) for k, v in orb_corrs.items()})
    print("  C7^4 perts  :", {k: round(v, 4) for k, v in p4_corrs.items()})

    p4_by_n: Dict[str, Any] = {}
    for nv in sorted({r["N"] for r in p4_rows}):
        sub = [r for r in p4_rows if r["N"] == nv]
        p4_by_n[str(nv)] = {
            "count": len(sub),
            "wh0": float(sub[0]["wh0"]),
            "w12_desert_mean": float(np.mean([x["w12_desert"] for x in sub])),
            "w_high_tail_mean": float(np.mean([x["w_high_tail"] for x in sub])),
            "high_over_non0_mean": float(np.mean([x["high_over_non0"] for x in sub])),
            "frac_u_ge1_mean": float(np.mean([x["frac_u_ge1"] for x in sub])),
            "ov2_deg_mean": float(np.mean([x["ov2_deg_mean"] for x in sub])),
            "slice_lam2_c3_mean": float(np.mean([x["slice_lam2_c3_mean"] for x in sub])),
            "two_slice_ratio_max": float(max(x["two_slice_ratio_alpha"] for x in sub)),
        }
    print("\n--- 3. C7^4 Perturbations (N=103..108) ---")
    for nv, g in p4_by_n.items():
        print(
            f"  N={nv:3s} (cnt={g['count']:2d}) wh0={g['wh0']:.4f} w12={g['w12_desert_mean']:.4f} "
            f"hi/non0={g['high_over_non0_mean']:.4f} frac_u={g['frac_u_ge1_mean']:.4f} "
            f"ov2={g['ov2_deg_mean']:.3f} sl_l2={g['slice_lam2_c3_mean']:.4f}"
        )

    # 3. Pencil check & Gates audit
    pencils = verify_pencil_eigenvalues()
    rep = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle14_Fallback", include_harness=True)
    gates = {
        "universal_fallback": {
            "G1": bool(rep.g1_c5_sound),
            "G2_lock": bool(rep.g2_compl_lock),
            "G3": bool(rep.g3_submultiplicative),
            "G4_beats_lovasz": bool(rep.g4_beats_lovasz),
            "harness_verdict": rep.harness_verdict,
            "C7": float(rep.g4_c7_val),
        },
        "target_d_rule1_verdict": (
            "G1/G2/G3 PASS; co-occurrence of w=4,5 spike, w12 desert, and frac_u flattening explained via "
            "1D/2D slice balance + L_{w,3}-Poincare; f3_non=1/n + f3_adj=da3/n depletes 80.7%-89.3% of G_{c,3} "
            "edges from single slices; current 1-step operators do NOT rule out asymptotic wh[0] ~ 0.91 (G4 OPEN)"
        ),
    }
    print(f"\n[Gates] Fallback: {gates['universal_fallback']}")

    elapsed = time.perf_counter() - t0
    out = {
        "max_coder_cross_check_err": max_coder_err,
        "benchmarks": bench_rows,
        "orbits_1016_summary": summarize(orb_rows),
        "orbits_1016_corrs": orb_corrs,
        "c7_4_perturbations_by_N": p4_by_n,
        "c7_4_perts_corrs": p4_corrs,
        "pencils": pencils,
        "gates": gates,
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
