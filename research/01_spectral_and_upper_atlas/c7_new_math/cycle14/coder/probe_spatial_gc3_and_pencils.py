#!/usr/bin/env python3
"""
probe_spatial_gc3_and_pencils.py — Cycle 14 Targets C & D Probe (`@lab-coder`)

Computes:
  1. Spatial (2/3)^{d_adj} Dist-2 overlap graph Ov2 vs Dist-3 G_{c,3} across
     C5^4_lin25, C5^6_lin125, C7_sq..C7_p5, PROD_C7_sq^2, 1,016 orbits, & C7^4(103..108).
  2. Induced coordinate-restricted slices I_{r=a} and G_{c,3}^{(r)} (deg3_slice, lam2_slice,
     cross_slice_c3_frac, wh0_slice) across C5^4_lin25, C5^6_lin125, C7_sq..C7_p5,
     1,016 orbits, and C7^4(103..108).
  3. Co-evolution & correlations of frac_u(P_{>=1}), bimodal w >= n-1 spike, Ov2, and G_{c,3}.
  4. Joint PSD pencil test: universal & per-graph K_{0.5} << c0*I + alpha*W_{c,3} + gamma*K_{sig}
     simultaneously across C5^6_lin125, C7_sq, C7_cube, C7_p4, C7_p5!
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

import cvxpy as cp
import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE12_CODER, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import _get_msig, make_local_swap_perturbations, verify_edge_free_cycle_pow  # noqa: E402
from probe_pge1_and_wc3_spectrum import _get_lam1, build_c5_linear_code  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def _build_M_beta(m: int, beta: float) -> np.ndarray:
    c_pi = math.cos(math.pi / float(m))
    th = (float(m) * c_pi) / (1.0 + c_pi)
    A = bk.adj_cycle(m).astype(float)
    M_dual = np.eye(m) + (1.0 / (2.0 * c_pi)) * A
    return beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m))


def analyze_spatial_and_slices(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    check_indep: bool = True,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    if check_indep:
        verify_edge_free_cycle_pow(pts, m)

    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    lam1 = _get_lam1(m)

    # 1. Pairwise distances, Ov2 (2/3)^{d_adj}, and Dist-3 G_{c,3}
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = d_non == 1
    is_dist2 = is_1non & np.any(diff == 2, axis=2)
    is_dist3 = is_1non & np.any(diff == 3, axis=2)

    Ov2 = np.where(is_dist2, (1.0 / 3.0) * ((2.0 / 3.0) ** d_adj.astype(float)), 0.0)
    ov2_deg = np.sum(Ov2, axis=1)
    L_ov2 = np.diag(ov2_deg) - Ov2
    lam2_ov2 = float(np.linalg.eigvalsh(L_ov2)[1]) if N >= 2 else 0.0
    ov2_lmax = float(np.linalg.eigvalsh(Ov2)[-1])

    da2_vals = d_adj[is_dist2]
    da3_vals = d_adj[is_dist3]
    da2_over_n = float(np.mean(da2_vals)) / float(n) if len(da2_vals) > 0 else 0.0
    da3_over_n = float(np.mean(da3_vals)) / float(n) if len(da3_vals) > 0 else 0.0

    Wc3 = np.where(is_dist3, (c1 ** d_adj.astype(float)) / th, 0.0)
    A3 = is_dist3.astype(float)
    deg3 = np.sum(A3, axis=1)
    k3 = np.sum(Wc3, axis=1)
    lam2_Lc3 = float(np.linalg.eigvalsh(np.diag(deg3) - A3)[1]) if N >= 2 else 0.0
    lam2_Lw3 = float(np.linalg.eigvalsh(np.diag(k3) - Wc3)[1]) if N >= 2 else 0.0

    # 2. Induced coordinate slices I_{r=a} & G_{c,3}^{(r)}
    slice_wh0s: List[float] = []
    slice_deg3_nm1: List[float] = []
    slice_lam2_c3: List[float] = []
    cross_fracs: List[float] = []
    total_c3_edges = float(np.sum(A3))
    th_nm1 = th ** (n - 1)

    for r in range(n):
        cross_edges_r = float(np.sum(is_dist3 & (diff[:, :, r] == 3)))
        if total_c3_edges > 0:
            cross_fracs.append(cross_edges_r / total_c3_edges)
        for a in range(m):
            mask = pts[:, r] == a
            sz = int(np.sum(mask))
            slice_wh0s.append(float(sz) / th_nm1)
            if sz >= 2 and n >= 2:
                A3_sub = A3[np.ix_(mask, mask)]
                deg_sub = np.sum(A3_sub, axis=1)
                slice_deg3_nm1.append(float(np.mean(deg_sub)) / float(n - 1))
                lam2_sub = float(np.linalg.eigvalsh(np.diag(deg_sub) - A3_sub)[1])
                slice_lam2_c3.append(lam2_sub)

    # 3. Co-evolving Fourier metrics: frac_u(P_{>=1}), w12_desert, w_ge_nm1 spike
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2
    norm_fac = float((m ** n) * N)

    Ld = lam1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1)
    p_dist = (W * Ld) / norm_fac

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    wt_arr = np.sum(K_mat != 0, axis=1).reshape((m,) * n).astype(float)
    is_dc = wt_arr == 0
    is_P = (c_null == 0) & (~is_dc)
    is_P_ge1 = is_P & (Ld >= 1.0 - 1e-12)

    hP_ge1_I = np.fft.ifftn(np.where(is_P_ge1, f, 0.0j)).real[tuple(pts.T)]
    nv_ge1_sq = float(np.dot(hP_ge1_I, hP_ge1_I)) / float(N)
    u_ge1 = float(np.mean(hP_ge1_I))  # == ||h_{P>=1}||^2 / N
    frac_u_ge1 = (u_ge1 * u_ge1) / nv_ge1_sq if nv_ge1_sq > 1e-14 else 0.0

    wh0 = float(p_dist[(0,) * n])
    w12_desert = float(np.sum(p_dist[(wt_arr >= 1) & (wt_arr <= 2)]))
    w_high_tail = float(np.sum(p_dist[wt_arr >= max(n - 1, 1)]))
    high_over_non0 = (w_high_tail / (1.0 - wh0)) if (1.0 - wh0) > 1e-12 else 0.0

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "ov2_deg_mean": float(np.mean(ov2_deg)),
        "ov2_lmax": ov2_lmax,
        "lam2_ov2": lam2_ov2,
        "da2_over_n": da2_over_n,
        "da3_over_n": da3_over_n,
        "deg3_over_n": float(np.mean(deg3)) / float(n),
        "lam2_Lc3": lam2_Lc3,
        "lam2_Lw3": lam2_Lw3,
        "slice_wh0_mean": float(np.mean(slice_wh0s)),
        "slice_wh0_max": float(np.max(slice_wh0s)),
        "slice_deg3_nm1_mean": float(np.mean(slice_deg3_nm1)) if slice_deg3_nm1 else 0.0,
        "slice_lam2_c3_mean": float(np.mean(slice_lam2_c3)) if slice_lam2_c3 else 0.0,
        "cross_slice_c3_mean": float(np.mean(cross_fracs)) if cross_fracs else 0.0,
        "frac_u_ge1": frac_u_ge1,
        "w12_desert": w12_desert,
        "w_high_tail": w_high_tail,
        "high_over_non0": high_over_non0,
    }


def optimize_joint_pencils(specs: List[tuple]) -> Dict[str, Any]:
    """
    Test joint PSD operator inequality:
        K_{0.5} << c0 * I + alpha * W_{c,3} + gamma * K_{sig}
    both jointly (universal constants across C5^6_lin125, C7_sq, C7_cube, C7_p4, C7_p5)
    and per-graph (to see best possible u_I bound achievable from {I, W_{c,3}, K_{sig}}).
    """
    mats = []
    for nm, pts_seq, m in specs:
        pts = np.asarray(pts_seq, dtype=np.int64)
        N, n = pts.shape
        th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
        diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), m - np.abs(pts[:, None, :] - pts[None, :, :]))
        d_adj = np.sum(diff == 1, axis=2)
        d_non = np.sum(diff >= 2, axis=2)
        is_dist3 = (d_non == 1) & np.any(diff == 3, axis=2)
        Wc3 = np.where(is_dist3, (c1 ** d_adj.astype(float)) / th, 0.0)

        Msig = _get_msig(m)
        M05 = _build_M_beta(m, 0.5)
        Ks = np.ones((N, N), dtype=float)
        K05 = np.ones((N, N), dtype=float)
        for k in range(n):
            col = pts[:, k]
            Ks *= Msig[np.ix_(col, col)]
            K05 *= M05[np.ix_(col, col)]
        u = np.ones(N, dtype=float) / math.sqrt(float(N))
        mats.append({
            "name": nm,
            "N": N,
            "Wc3": Wc3,
            "Ks": Ks,
            "K05": K05,
            "u_Wc3": float(u @ Wc3 @ u),
            "u_Ks": float(u @ Ks @ u),
            "u_K05": float(u @ K05 @ u),
        })

    # 1. Per-graph optimal pencil bound on u_I^T K_{0.5} u_I (SCS keeps mem << 2 GiB)
    per_graph: Dict[str, Any] = {}
    for md in mats:
        N = md["N"]
        c0 = cp.Variable()
        alpha = cp.Variable()
        gamma = cp.Variable()
        I_N = np.eye(N, dtype=float)
        cons = [c0 * I_N + alpha * md["Wc3"] + gamma * md["Ks"] - md["K05"] >> 0]
        obj = c0 + alpha * md["u_Wc3"] + gamma * md["u_Ks"]
        prob = cp.Problem(cp.Minimize(obj), cons)
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=15000)
        c0v, alv, gav = float(c0.value), float(alpha.value), float(gamma.value)
        min_ev = float(np.linalg.eigvalsh(c0v * I_N + alv * md["Wc3"] + gav * md["Ks"] - md["K05"])[0])
        per_graph[md["name"]] = {
            "u_K05_exact": round(md["u_K05"], 5),
            "pencil_ub": round(float(prob.value), 5),
            "c0": round(c0v, 5),
            "alpha": round(alv, 5),
            "gamma": round(gav, 5),
            "min_eig_slack": round(min_ev, 7),
        }
        del prob

    def solve_univ(sub_mats: List[Dict[str, Any]]) -> Dict[str, Any]:
        c0_u = cp.Variable()
        al_u = cp.Variable()
        ga_u = cp.Variable()
        cons_u = [
            c0_u * np.eye(md["N"], dtype=float) + al_u * md["Wc3"] + ga_u * md["Ks"] - md["K05"] >> 0
            for md in sub_mats
        ]
        target_md = sub_mats[-1]  # C7_p5
        prob_u = cp.Problem(cp.Minimize(c0_u + al_u * target_md["u_Wc3"] + ga_u * target_md["u_Ks"]), cons_u)
        prob_u.solve(solver=cp.SCS, eps=1e-5, max_iters=15000)
        c0v, alv, gav = float(c0_u.value), float(al_u.value), float(ga_u.value)
        vals = {}
        for md in mats:
            vals[md["name"]] = round(float(c0v + alv * md["u_Wc3"] + gav * md["u_Ks"]), 5)
        del prob_u
        return {"c0": round(c0v, 5), "alpha": round(alv, 5), "gamma": round(gav, 5), "vals_by_graph": vals}

    univ_all = solve_univ(mats)
    univ_c7 = solve_univ(mats[1:])
    return {"per_graph": per_graph, "universal_with_c5": univ_all, "universal_c7_only": univ_c7}


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261204)
    print("=" * 108)
    print("probe_spatial_gc3_and_pencils.py — Cycle 14 Targets C & D")
    print("=" * 108)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    specs = [
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    print("\n--- 1. Spatial (2/3)^{d_adj} Ov2 vs Induced Slices G_{c,3}^{(r)} & Co-Evolution ---")
    bench_rows: List[Dict[str, Any]] = []
    for nm, pts, m in specs:
        r = analyze_spatial_and_slices(nm, pts, m)
        bench_rows.append(r)
        print(
            f"  {nm:19s} | Ov2: deg={r['ov2_deg_mean']:.4f} lmax={r['ov2_lmax']:.4f} lam2={r['lam2_ov2']:.4f} da2/n={r['da2_over_n']:.3f} | "
            f"Slices: wh0_max={r['slice_wh0_max']:.4f} lam2_sl={r['slice_lam2_c3_mean']:.3f} cross={r['cross_slice_c3_mean']:.3f} | "
            f"frac_u={r['frac_u_ge1']:.4f} whigh={r['w_high_tail']:.4f}"
        )

    # 2. Ensembles: 1,016 C7^3 orbits + C7^4(103..107) perturbations
    orb_rows = [analyze_spatial_and_slices(f"orb_{i}", orb, 7, check_indep=False) for i, orb in enumerate(orbits)]
    c7_4_perts = make_local_swap_perturbations(c7_p4, 7, 4, drop_counts=(8, 12, 16, 20), rng=rng, trials=12)
    c7_4_rows = [analyze_spatial_and_slices(f"c7_4_{nm}", pset, 7) for nm, pset in c7_4_perts if 103 <= len(pset) <= 107]

    def corrs(rows: List[Dict[str, Any]], keys: Sequence[str]) -> Dict[str, float]:
        out: Dict[str, float] = {}
        fu = np.array([r["frac_u_ge1"] for r in rows])
        whi = np.array([r["w_high_tail"] for r in rows])
        for k in keys:
            arr = np.array([r[k] for r in rows])
            if np.std(arr) > 1e-12:
                out[f"corr(frac_u, {k})"] = round(float(np.corrcoef(fu, arr)[0, 1]), 4)
                out[f"corr(w_high, {k})"] = round(float(np.corrcoef(whi, arr)[0, 1]), 4)
        return out

    orb_corrs = corrs(orb_rows, ("lam2_Lc3", "ov2_deg_mean", "lam2_ov2", "slice_lam2_c3_mean", "w_high_tail"))
    c7_4_corrs = corrs(c7_4_rows, ("wh0", "lam2_Lc3", "ov2_deg_mean", "lam2_ov2", "slice_lam2_c3_mean"))
    print(f"\n  1,016 C7^3 Orbits Co-evol Corrs: {orb_corrs}")
    print(f"  C7^4 Pert ({len(c7_4_rows):2d}, 103..107) Corrs  : {c7_4_corrs}")

    # 3. Joint PSD Pencils
    print("\n--- 2. Joint PSD Pencil: K_{0.5} << c0*I + alpha*W_{c,3} + gamma*K_{sig} ---")
    pencil_specs = [
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]
    pencils = optimize_joint_pencils(pencil_specs)
    print(f"  Per-graph tightest pencils: {pencils['per_graph']}")
    print(f"  Universal (incl C5^6)     : {pencils['universal_with_c5']}")
    print(f"  Universal (C7 family only): {pencils['universal_c7_only']}")

    out_path = C7_NEW_MATH / "cycle14" / "coder" / "probe_spatial_gc3_and_pencils_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmarks": bench_rows,
                "orbits_1016_coevolution_corrs": orb_corrs,
                "c7_4_perts_coevolution_corrs": c7_4_corrs,
                "pencils": pencils,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
