#!/usr/bin/env python3
"""
probe_wc3_leak_and_mgf.py — Cycle 13 Targets A, B, C Probe (`@lab-coder`)

Computes:
  1. Couplings of Dist-3 W_{c,3} (and W_{c,2} comparison) to h_P, h_{P>=1}, h_N^2, and 1_I:
       <1_I, Wc3 1_I>/N (= k3), <1_I, Wc3 h_{P>=1}>/N, <h_{P>=1}, Wc3 h_{P>=1}>/N,
       Rayleigh <h_{P>=1}, Wc3 h_{P>=1}> / ||h_{P>=1}|_I||^2,
       <h_{P>=1}|_I, Wc3 (h_N^2)|_I>/N, <h_P|_I, Wc3 h_P|_I>/N,
       plus M_sig-weighted <1_I, (Wc3 * Msig^{ox n}) 1_I> / (n N).
  2. Exact <u_I, K_beta u_I> == E_{p_I}[beta^w] across beta in {0.1, 0.25, 0.5, 0.75, 0.9},
     Chernoff rate -ln(E[beta^w])/n vs true -ln(wh[0])/n, and Cantelli/Chebyshev
     Pr[w==0] <= Var(w)/(Var(w) + E[w]^2) (O(1/n) trap) vs E[beta^w] vs wh[0].

Mandatory controls: C5_sq(5), C5^4_lin25(25), C5^6_lin125(125), C7_sq(10), PROD_C7_sq^2(100),
SKEW024_C7_cube(99), C7_cube(33), C7_p4(108), PROD_C7_sqx3(330), C7_p5(367), plus 1,016 orbits.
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
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE12_CODER, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import _get_msig, verify_edge_free_cycle_pow  # noqa: E402
from probe_pge1_and_wc3_spectrum import _get_lam1, build_c5_linear_code  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def _build_M_beta(m: int, beta: float) -> np.ndarray:
    c_pi = math.cos(math.pi / float(m))
    th = (float(m) * c_pi) / (1.0 + c_pi)
    A = bk.adj_cycle(m).astype(float)
    M_dual = np.eye(m) + (1.0 / (2.0 * c_pi)) * A
    return beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m))


def analyze_wc3_leak_and_mgf(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    betas: Sequence[float] = (0.1, 0.25, 0.5, 0.75, 0.9),
    check_indep: bool = True,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    if check_indep:
        verify_edge_free_cycle_pow(pts, m)

    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    lam1 = _get_lam1(m)

    # 1. Fourier decomposition restricted to I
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

    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = c_null >= 1
    is_P = (c_null == 0) & (~is_dc)
    is_P_ge1 = is_P & (Ld >= 1.0 - 1e-12)
    is_P_lt1 = is_P & (Ld < 1.0 - 1e-12)

    idx_t = tuple(pts.T)
    hP_full = np.fft.ifftn(np.where(is_P, f, 0.0j)).real
    hP_ge1_full = np.fft.ifftn(np.where(is_P_ge1, f, 0.0j)).real
    hP_lt1_full = np.fft.ifftn(np.where(is_P_lt1, f, 0.0j)).real
    hN_full = np.fft.ifftn(np.where(is_N, f, 0.0j)).real

    hP_I = hP_full[idx_t]
    hP_ge1_I = hP_ge1_full[idx_t]
    hP_lt1_I = hP_lt1_full[idx_t]
    hN2_I = (hN_full ** 2)[idx_t]
    ones_I = np.ones(N, dtype=float)

    # Sanity identity: sum(hP_I) == ||hP||^2 (Parseval on Z_m^n)
    assert abs(float(np.sum(hP_I)) - float(np.sum(W[is_P])) / float(m ** n)) < 1e-10
    assert abs(float(np.sum(hP_ge1_I)) - float(np.sum(W[is_P_ge1])) / float(m ** n)) < 1e-10

    # 2. Contact operators W_{c,2}, W_{c,3}, and M_sig^{ox n}
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = d_non == 1
    is_dist2 = is_1non & np.any(diff == 2, axis=2)
    is_dist3 = is_1non & np.any(diff == 3, axis=2)

    w_base = (c1 ** d_adj.astype(float)) / th
    Wc2 = np.where(is_dist2, w_base, 0.0)
    Wc3 = np.where(is_dist3, w_base, 0.0)

    def quad(v: np.ndarray, M: np.ndarray, w: np.ndarray) -> float:
        return float(v @ (M @ w)) / float(N)

    def rayleigh(v: np.ndarray, M: np.ndarray) -> float:
        nv = float(np.dot(v, v))
        return float(v @ (M @ v)) / nv if nv > 1e-12 else 0.0

    # M_sig^{ox n} on I x I
    Msig = _get_msig(m)
    Msig_pow = np.ones((N, N), dtype=float)
    for k in range(n):
        col = pts[:, k]
        Msig_pow *= Msig[np.ix_(col, col)]

    u_Msig_u = float(np.sum(Msig_pow)) / float(N)
    msig_dist2 = float(-np.sum(Wc2 * Msig_pow)) / float(n * N)
    msig_dist3 = float(-np.sum(Wc3 * Msig_pow)) / float(n * N)

    # 3. Chernoff MGF <u_I, K_beta u_I> == E_{p_I}[beta^w] vs Chebyshev/Cantelli O(1/n)
    wh0 = float(p_dist[(0,) * n])
    mu_w = float(np.sum(p_dist * wt_arr))
    var_w = float(np.sum(p_dist * ((wt_arr - mu_w) ** 2)))
    cantelli_ub = var_w / (var_w + mu_w * mu_w) if (var_w + mu_w * mu_w) > 1e-12 else 1.0

    mgf_dict: Dict[str, Any] = {}
    for b in betas:
        Mb = _build_M_beta(m, float(b))
        Kb = np.ones((N, N), dtype=float)
        for k in range(n):
            col = pts[:, k]
            Kb *= Mb[np.ix_(col, col)]
        u_Kb_u = float(np.sum(Kb)) / float(N)
        mgf_four = float(np.sum(p_dist * (float(b) ** wt_arr)))
        assert abs(u_Kb_u - mgf_four) < 1e-10
        ev_Kb = np.linalg.eigvalsh(Kb)
        mgf_dict[f"b_{b}"] = {
            "E_beta_w": u_Kb_u,
            "rate_mgf": -math.log(max(u_Kb_u, 1e-300)) / float(n),
            "Kb_lmax_over_N": float(ev_Kb[-1]) / float(N),
        }

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "true_rate": -math.log(max(wh0, 1e-300)) / float(n),
        "E_w": mu_w,
        "Var_w": var_w,
        "cantelli_O1n_ub": cantelli_ub,
        "Wc3_1_1": quad(ones_I, Wc3, ones_I),
        "Wc3_1_hP": quad(ones_I, Wc3, hP_I),
        "Wc3_1_hPge1": quad(ones_I, Wc3, hP_ge1_I),
        "Wc3_hP_hP": quad(hP_I, Wc3, hP_I),
        "Wc3_hP_ray": rayleigh(hP_I, Wc3),
        "Wc3_hPge1_hPge1": quad(hP_ge1_I, Wc3, hP_ge1_I),
        "Wc3_hPge1_ray": rayleigh(hP_ge1_I, Wc3),
        "Wc3_hPlt1_ray": rayleigh(hP_lt1_I, Wc3),
        "Wc3_hP_hN2": quad(hP_I, Wc3, hN2_I),
        "Wc3_hPge1_hN2": quad(hP_ge1_I, Wc3, hN2_I),
        "Wc2_1_1": quad(ones_I, Wc2, ones_I),
        "Wc2_1_hPge1": quad(ones_I, Wc2, hP_ge1_I),
        "Wc2_hPge1_ray": rayleigh(hP_ge1_I, Wc2),
        "Wc2_hPge1_hN2": quad(hP_ge1_I, Wc2, hN2_I),
        "u_Msig_u": u_Msig_u,
        "msig_dD2_dist2": msig_dist2,
        "msig_dD2_dist3": msig_dist3,
        "msig_dD2_tot": msig_dist2 + msig_dist3,
        "mgf": mgf_dict,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_wc3_leak_and_mgf.py — Cycle 13 Targets A, B, C: W_{c,3} Coupling, M_sig & MGF vs Chebyshev")
    print("=" * 108)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    skew_99 = [(x0, w[0], w[1], w[2]) for x0 in (0, 2, 4) for w in c7_cube]

    specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("SKEW024_C7_cube(99)", skew_99, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    rows: List[Dict[str, Any]] = []
    print("\n--- 1. W_{c,3} Coupling to 1_I, h_{P>=1}, h_P, (h_N^2)|_I & M_sig ---")
    for nm, pts, m in specs:
        r = analyze_wc3_leak_and_mgf(nm, pts, m)
        rows.append(r)
        print(
            f"  {nm:19s} | Wc3<1,1>={r['Wc3_1_1']:.4f} <1,P>=1>={r['Wc3_1_hPge1']:.4f} "
            f"ray(P>=1)={r['Wc3_hPge1_ray']:+.4f} ray(P<1)={r['Wc3_hPlt1_ray']:+.4f} | "
            f"<P>=1,Wc3 hN2>={r['Wc3_hPge1_hN2']:+.5f} | "
            f"Msig<u,u>={r['u_Msig_u']:.4f} dD2=(2:{r['msig_dD2_dist2']:+.5f}, 3:{r['msig_dD2_dist3']:+.5f})"
        )

    print("\n--- 2. Chernoff MGF E[beta^w] = <u_I, K_beta u_I> vs Cantelli O(1/n) vs True wh[0] ---")
    for r in rows:
        m5 = r["mgf"]["b_0.5"]
        m25 = r["mgf"]["b_0.25"]
        m1 = r["mgf"]["b_0.1"]
        print(
            f"  {r['name']:19s} | wh0={r['wh0']:.4f} (r={r['true_rate']:.4f}) | "
            f"Cantelli={r['cantelli_O1n_ub']:.4f} | "
            f"b=0.5:{m5['E_beta_w']:.4f}(r={m5['rate_mgf']:.4f}) "
            f"b=0.25:{m25['E_beta_w']:.4f}(r={m25['rate_mgf']:.4f}) "
            f"b=0.1:{m1['E_beta_w']:.4f}(r={m1['rate_mgf']:.4f})"
        )

    # Also summarize Wc3<1, h_{P>=1}> and mgf(0.5) across 1,016 C7^3 orbits
    orb_rows = [analyze_wc3_leak_and_mgf(f"orb_{i}", orb, 7, betas=(0.25, 0.5), check_indep=False) for i, orb in enumerate(orbits)]
    orb_sum = {}
    for k in ("Wc3_1_1", "Wc3_1_hPge1", "Wc3_hPge1_ray", "Wc3_hPge1_hN2", "cantelli_O1n_ub", "msig_dD2_dist3"):
        vals = [x[k] for x in orb_rows]
        orb_sum[k] = [round(float(min(vals)), 5), round(float(np.mean(vals)), 5), round(float(max(vals)), 5)]
    for bk_str in ("b_0.25", "b_0.5"):
        vals = [x["mgf"][bk_str]["E_beta_w"] for x in orb_rows]
        orb_sum[f"E_w_{bk_str}"] = [round(float(min(vals)), 5), round(float(np.mean(vals)), 5), round(float(max(vals)), 5)]
    print(f"\n  1,016 C7^3 Orbits Summary: {orb_sum}")

    out_path = C7_NEW_MATH / "cycle13" / "coder" / "probe_wc3_leak_and_mgf_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmarks": rows,
                "orbits_1016_summary": orb_sum,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
