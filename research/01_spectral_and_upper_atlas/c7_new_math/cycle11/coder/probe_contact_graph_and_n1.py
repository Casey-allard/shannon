#!/usr/bin/env python3
"""
probe_contact_graph_and_n1.py — Cycle 11 Targets C & D Probe (`@lab-coder`)

Verifies the Exact 1-Non-Edge Contact Identity (< 1e-12) and 2nd-derivative d_non=2 identity (< 1e-11)
across C5_sq, C5_p4, {0}xC5_sq, C7_sq, PROD_C7_sq^2, {0}xC7_sq, C7_cube (all 1,016 orbits + 20 greedy),
C7_p4(108), and C7_p5(367):
  - kappa(x), kappa_i(x), Distance-2 vs Distance-3 split (kappa_2, kappa_3), Var_I(kappa), max degree
  - Exact d_non=2 weight (2nd derivative of E[beta^w] at beta=1^-)
  - N_1 + N_1 -> P_1 bilinear leakage on h_N^2 and e_lam_P / |I|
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
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE7_PACK = C7_NEW_MATH / "cycle7" / "packing"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE7_PACK, CYCLE8_PACK):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from verify_cycle7_packing import e_lam_P_for_sub  # noqa: E402
from verify_cycle8_packing import lovasz_M_dual, prod_pts  # noqa: E402


def analyze_contacts_and_leakage(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    alpha = 1.0 - 1.0 / th
    gamma = c1 - 1.0 / th

    # 1. Fourier E[w] and E[w(w-1)] + N1+N1 -> P1 leakage
    M_dual = lovasz_M_dual(m)
    lam1_d = np.fft.fft(M_dual[0]).real
    lam1_d[np.abs(lam1_d) < 1e-13] = 0.0

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    W = np.abs(f) ** 2
    Ld = lam1_d
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1_d)
    p_dist = (W / float(m ** n) * Ld) / float(N)
    assert abs(float(np.sum(p_dist)) - 1.0) < 1e-7

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    wt_arr = np.sum(K_mat != 0, axis=1).reshape((m,) * n).astype(float)
    ew_four = float(np.sum(p_dist * wt_arr)) / float(n)
    ew2_four = float(np.sum(p_dist * wt_arr * (wt_arr - 1.0)))

    # Leakage: h_N, h_P, h_{N1} (only null coords, c_null >= 1 & wt == c_null? Actually N_1 in C_7 is {wt=1, c3=1}!)
    cls = np.minimum(K_mat, m - K_mat)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = (c_null >= 1)
    is_P = (c_null == 0) & (~is_dc)
    is_N1 = is_N & (np.sum(K_mat != 0, axis=1).reshape((m,) * n) == 1)
    is_P1 = is_P & (np.sum(K_mat != 0, axis=1).reshape((m,) * n) == 1)

    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
    h_N1 = np.fft.ifftn(np.where(is_N1, f, 0.0j)).real
    F_NN = np.fft.fftn(h_N ** 2)
    F_N1N1 = np.fft.fftn(h_N1 ** 2)
    leak_P_over_N = float(np.sum(np.abs(F_NN[is_P]) ** 2)) / float((m ** n) * N)
    leak_N1_to_P_over_N = float(np.sum(np.abs(F_N1N1[is_P]) ** 2)) / float((m ** n) * N)
    leak_N1_to_P1_over_N = float(np.sum(np.abs(F_N1N1[is_P1]) ** 2)) / float((m ** n) * N)
    elam_N, _, _ = e_lam_P_for_sub(pts, m, lam1_d, th)

    # 2. Exact 1-Non-Edge and 2-Non-Edge Pairwise Coordinate Distances
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)  # (N, N, n), values in {0, 1, 2, 3}
    d_eq = np.sum(diff == 0, axis=2)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)

    is_1non = (d_non == 1)
    is_2non = (d_non == 2)
    c1_pow = c1 ** d_adj.astype(float)

    # Per-vertex kappa(x), per-coordinate kappa_i(x), and Dist-2 vs Dist-3 split
    w_1non = np.where(is_1non, c1_pow / th, 0.0)
    kappa_x = np.sum(w_1non, axis=1)  # (N,)
    deg1_x = np.sum(is_1non, axis=1)  # (N,)

    kappa_i = np.zeros((N, n), dtype=float)
    kappa_i2 = np.zeros((N, n), dtype=float)
    kappa_i3 = np.zeros((N, n), dtype=float)
    deg_i2 = np.zeros((N, n), dtype=int)
    deg_i3 = np.zeros((N, n), dtype=int)
    for i in range(n):
        m_i = is_1non & (diff[:, :, i] >= 2)
        m_i2 = is_1non & (diff[:, :, i] == 2)
        m_i3 = is_1non & (diff[:, :, i] == 3)
        kappa_i[:, i] = np.sum(np.where(m_i, c1_pow / th, 0.0), axis=1)
        kappa_i2[:, i] = np.sum(np.where(m_i2, c1_pow / th, 0.0), axis=1)
        kappa_i3[:, i] = np.sum(np.where(m_i3, c1_pow / th, 0.0), axis=1)
        deg_i2[:, i] = np.sum(m_i2, axis=1)
        deg_i3[:, i] = np.sum(m_i3, axis=1)

    assert np.allclose(np.sum(kappa_i, axis=1), kappa_x, atol=1e-12)
    assert np.allclose(kappa_i2 + kappa_i3, kappa_i, atol=1e-12)

    ew_contact = alpha - float(np.mean(kappa_x)) / float(n)
    assert abs(ew_four - ew_contact) < 1e-12, f"1st deriv mismatch on {name}: {ew_four} vs {ew_contact}"

    # 2nd derivative exact identity at beta = 1^-
    term_0 = float(n * (n - 1) * (alpha ** 2))
    d_adj_m1 = np.maximum(0, d_adj - 1)
    c1_m1 = np.where(d_adj >= 1, c1 ** d_adj_m1.astype(float), 0.0)
    term_1_arr = np.where(
        is_1non,
        -(2.0 / th) * (d_eq.astype(float) * alpha * c1_pow + d_adj.astype(float) * gamma * c1_m1),
        0.0,
    )
    term_1 = float(np.sum(term_1_arr)) / float(N)
    term_2_dnon2 = float(np.sum(np.where(is_2non, (2.0 / (th * th)) * c1_pow, 0.0))) / float(N)
    ew2_contact = term_0 + term_1 + term_2_dnon2
    assert abs(ew2_four - ew2_contact) < 1e-11, f"2nd deriv mismatch on {name}: {ew2_four} vs {ew2_contact}"

    mean_k2 = float(np.mean(np.sum(kappa_i2, axis=1)))
    mean_k3 = float(np.mean(np.sum(kappa_i3, axis=1)))
    mean_k = float(np.mean(kappa_x))
    mean_deg2 = float(np.mean(np.sum(deg_i2, axis=1)))
    mean_deg3 = float(np.mean(np.sum(deg_i3, axis=1)))

    # Contact graph degree / Laplacian gap
    A_cont = is_1non.astype(float)
    L_cont = np.diag(np.sum(A_cont, axis=1)) - A_cont
    ev_L = np.linalg.eigvalsh(L_cont)
    lam2_L = float(ev_L[1]) if N >= 2 else 0.0

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "E_w_over_n": ew_contact,
        "mean_kappa": mean_k,
        "mean_kappa_per_coord": mean_k / float(n),
        "mean_kappa2_per_coord": mean_k2 / float(n),
        "mean_kappa3_per_coord": mean_k3 / float(n),
        "k2_share": (mean_k2 / mean_k) if mean_k > 1e-12 else 0.0,
        "var_kappa": float(np.var(kappa_x)),
        "min_kappa": float(np.min(kappa_x)),
        "max_kappa": float(np.max(kappa_x)),
        "max_deg1": int(np.max(deg1_x)),
        "mean_deg2": mean_deg2,
        "mean_deg3": mean_deg3,
        "contact_laplacian_lam2": lam2_L,
        "kappa_2_dnon2": term_2_dnon2,
        "E_w_w_m1": ew2_contact,
        "leak_P_over_N": leak_P_over_N,
        "leak_N1_to_P_over_N": leak_N1_to_P_over_N,
        "leak_N1_to_P1_over_N": leak_N1_to_P1_over_N,
        "e_lam_P_over_N": elam_N,
        "mean_kappa_i_by_coord": [float(round(x, 6)) for x in np.mean(kappa_i, axis=0)],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("probe_contact_graph_and_n1.py — Cycle 11 Targets C & D: 1-Non-Edge Contact & N1+N1->P1")
    print("=" * 94)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    pinned_c5 = [(0, a, b) for a, b in c5_sq]
    c7_sq = bk.get_witness("C7_sq", False)
    pinned_c7 = [(0, a, b) for a, b in c7_sq]
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    targets = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("{0}xC5_sq(5)", pinned_c5, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("{0}xC7_sq(10)", pinned_c7, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    print("\n--- 1. Exact 1-Non-Edge Contact Identity (< 1e-12) & Dist-2 vs Dist-3 Split ---")
    rows: List[Dict[str, Any]] = []
    for nm, pts, m in targets:
        r = analyze_contacts_and_leakage(nm, pts, m)
        rows.append(r)
        print(
            f"  {nm:20s}: E[w]/n={r['E_w_over_n']:.5f} | k/n={r['mean_kappa_per_coord']:.5f} "
            f"(k2={r['mean_kappa2_per_coord']:.5f}, k3={r['mean_kappa3_per_coord']:.5f}, "
            f"k2_sh={100*r['k2_share']:4.1f}%) | var_k={r['var_kappa']:.4f} | "
            f"deg1_max={r['max_deg1']:2d} | lam2_L={r['contact_laplacian_lam2']:.4f}"
        )
        print(
            f"    2nd-deriv E[w(w-1)]={r['E_w_w_m1']:.5f} (dnon2={r['kappa_2_dnon2']:.5f}) | "
            f"leak_P={r['leak_P_over_N']:.5f} (N1->P={r['leak_N1_to_P_over_N']:.5f}, "
            f"N1->P1={r['leak_N1_to_P1_over_N']:.5f}), e_lam_P={r['e_lam_P_over_N']:.5f}"
        )

    # 2. All 1,016 Aut(C7^3) Orbits & 20 Greedy Maximal Sets
    print("\n--- 2. Contact Graph Survey: ALL 1,016 C7_cube(33) Orbits vs 20 Greedy Maximal Sets ---")
    orb_stats: List[Dict[str, float]] = []
    for oid, orb in enumerate(orbits):
        ro = analyze_contacts_and_leakage(f"orb_{oid}", orb, 7)
        orb_stats.append({
            "oid": oid,
            "E_w_over_n": ro["E_w_over_n"],
            "k2_share": ro["k2_share"],
            "var_kappa": ro["var_kappa"],
            "max_deg1": float(ro["max_deg1"]),
            "lam2_L": ro["contact_laplacian_lam2"],
            "kappa_2_dnon2": ro["kappa_2_dnon2"],
            "e_lam_P_over_N": ro["e_lam_P_over_N"],
            "leak_N1_to_P1": ro["leak_N1_to_P1_over_N"],
        })

    greedy_stats: List[Dict[str, float]] = []
    for seed in range(20):
        gset = greedy_maximal_c7_cube(seed=100 + seed)
        rg = analyze_contacts_and_leakage(f"greedy_{seed}", gset, 7)
        greedy_stats.append({
            "seed": seed,
            "N": float(rg["N"]),
            "E_w_over_n": rg["E_w_over_n"],
            "k2_share": rg["k2_share"],
            "var_kappa": rg["var_kappa"],
            "max_deg1": float(rg["max_deg1"]),
            "lam2_L": rg["contact_laplacian_lam2"],
            "kappa_2_dnon2": rg["kappa_2_dnon2"],
            "e_lam_P_over_N": rg["e_lam_P_over_N"],
            "leak_N1_to_P1": rg["leak_N1_to_P1_over_N"],
        })

    def summarize(lst: List[Dict[str, float]], key: str) -> List[float]:
        arr = [d[key] for d in lst]
        return [round(float(min(arr)), 5), round(float(np.mean(arr)), 5), round(float(max(arr)), 5)]

    summary_orb = {k: summarize(orb_stats, k) for k in ("E_w_over_n", "k2_share", "var_kappa", "max_deg1", "lam2_L", "kappa_2_dnon2", "e_lam_P_over_N", "leak_N1_to_P1")}
    summary_greedy = {k: summarize(greedy_stats, k) for k in ("N", "E_w_over_n", "k2_share", "var_kappa", "max_deg1", "lam2_L", "kappa_2_dnon2", "e_lam_P_over_N", "leak_N1_to_P1")}
    print(f"  1,016 C7^3(33) orbits [min, mean, max]: {summary_orb}")
    print(f"  20 Greedy maximal C7^3 [min, mean, max]: {summary_greedy}")

    out_path = C7_NEW_MATH / "cycle11" / "coder" / "probe_contact_graph_and_n1_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmark_targets": rows,
                "c7_cube_1016_orbits_summary": summary_orb,
                "c7_cube_20_greedy_summary": summary_greedy,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
