#!/usr/bin/env python3
"""
probe_bimodal_wc2_and_pge1.py — Cycle 14 Targets A & B Probe (`@lab-coder`)

Part (a): Exact 2D (w, c2) & weight-by-weight p_dist(w) and ||h_P||^2(w, c2)/|I| joint spectrum
  across C5^6_lin125(125), C7_sq(10), PROD_C7_sq^2(100), C7_cube(33) (+ orbits #0,#91,#419,#928),
  C7_p4(108), C7_p5(367), and 20 greedy sets.

Part (b): Isolate P_{>=1} vs P_{<1} inside P_I and K_P in vertex space I x I:
  ||v_{P>=1}||^2, Var_I(h_{P>=1}), cos(u_I, v_{P>=1}), <v_{P>=1}, L_{w,3} v_{P>=1}>,
  Poincare bound via lam2_Lw3, lmax(K_{P>=1}) vs lmax(K_{P<1}), and spectral range of
  alpha * W_{c,3} + gamma * K_{sig} across C5^6_lin125 vs C7_sq..C7_p5.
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
for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK, CYCLE12_CODER, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import _get_msig, verify_edge_free_cycle_pow  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from probe_pge1_and_wc3_spectrum import _get_lam1, build_c5_linear_code  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def _build_M_beta(m: int, beta: float) -> np.ndarray:
    c_pi = math.cos(math.pi / float(m))
    th = (float(m) * c_pi) / (1.0 + c_pi)
    A = bk.adj_cycle(m).astype(float)
    M_dual = np.eye(m) + (1.0 / (2.0 * c_pi)) * A
    return beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m))


def analyze_bimodal_and_pge1(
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
    r_dim = m - 2
    lam1 = _get_lam1(m)

    # 1. Exact 2D (w, c2) and weight-by-weight p_dist(w) & ||h||^2(w, c2) / |I|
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
    c0_arr = np.sum(cls == 0, axis=1).reshape((m,) * n)
    c1_arr = np.sum(cls == 1, axis=1).reshape((m,) * n)
    c2_arr = np.sum(cls == 2, axis=1).reshape((m,) * n)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    wt_arr = (n - c0_arr)

    is_dc = (wt_arr == 0)
    is_N = (c_null >= 1)
    is_P = (c_null == 0) & (~is_dc)
    is_P_ge1 = is_P & (Ld >= 1.0 - 1e-12)
    is_P_lt1 = is_P & (Ld < 1.0 - 1e-12)

    p_by_w = [float(np.sum(p_dist[wt_arr == w])) for w in range(n + 1)]
    h2_P_by_w = [float(np.sum(W[(wt_arr == w) & is_P])) / norm_fac for w in range(n + 1)]
    h2_N_by_w = [float(np.sum(W[(wt_arr == w) & is_N])) / norm_fac for w in range(n + 1)]

    # 2D (w, c2) table for P union {0}
    wc2_p: Dict[str, float] = {}
    wc2_h2: Dict[str, float] = {}
    wc2_lam: Dict[str, float] = {}
    for w in range(n + 1):
        for c2v in range(w + 1):
            mask = (wt_arr == w) & (c2_arr == c2v) & (is_P | is_dc)
            if np.any(mask):
                pv = float(np.sum(p_dist[mask]))
                hv = float(np.sum(W[mask])) / norm_fac
                key = f"({w},{c2v})"
                wc2_p[key] = round(pv, 6)
                wc2_h2[key] = round(hv, 6)
                wc2_lam[key] = round(float(np.mean(Ld[mask])), 5)

    # 2. Vertex-space P_{>=1} vs P_{<1} decomposition of P_I and K_P
    # Build real Fourier projector on I x I for P_{>=1} and P_{<1}
    # For each xi in P_{>=1}, (1/m^n) Re(exp(2pi i (x-y).xi / m)) summed over xi is real symmetric!
    xi_ge1 = K_mat[is_P_ge1.ravel()]
    xi_lt1 = K_mat[is_P_lt1.ravel()]

    def proj_from_freqs(xi_arr: np.ndarray) -> np.ndarray:
        if len(xi_arr) == 0:
            return np.zeros((N, N), dtype=float)
        ang = (2.0 * math.pi / float(m)) * (pts @ xi_arr.T)  # (N, |S|)
        c = np.cos(ang)
        s = np.sin(ang)
        return (c @ c.T + s @ s.T) / float(m ** n)

    KP_ge1 = proj_from_freqs(xi_ge1)
    KP_lt1 = proj_from_freqs(xi_lt1)

    Msig = _get_msig(m)
    Ks = np.ones((N, N), dtype=float)
    for col_idx in range(n):
        col = pts[:, col_idx]
        Ks *= Msig[np.ix_(col, col)]
    PI = ((float(r_dim) / float(m)) ** n) * Ks
    u = np.ones(N, dtype=float) / math.sqrt(float(N))
    KP_ref = PI - (float(N) / float(m ** n)) * np.outer(u, u)
    assert float(np.max(np.abs((KP_ge1 + KP_lt1) - KP_ref))) < 1e-10

    v_ge1 = KP_ge1 @ u
    v_lt1 = KP_lt1 @ u
    v_P = KP_ref @ u

    # Verify against FFT restricted to I
    hP_ge1_I = np.fft.ifftn(np.where(is_P_ge1, f, 0.0j)).real[tuple(pts.T)]
    assert float(np.max(np.abs(v_ge1 * math.sqrt(float(N)) - hP_ge1_I))) < 1e-10

    nv_ge1_sq = float(np.dot(v_ge1, v_ge1))
    u_ge1 = float(np.dot(u, v_ge1))  # == ||h_{P>=1}||^2 / |I|
    var_ge1 = max(0.0, nv_ge1_sq - u_ge1 * u_ge1)
    cos_u_ge1 = (u_ge1 / math.sqrt(nv_ge1_sq)) if nv_ge1_sq > 1e-14 else 0.0

    nv_lt1_sq = float(np.dot(v_lt1, v_lt1))
    u_lt1 = float(np.dot(u, v_lt1))
    var_lt1 = max(0.0, nv_lt1_sq - u_lt1 * u_lt1)
    cos_u_lt1 = (u_lt1 / math.sqrt(nv_lt1_sq)) if nv_lt1_sq > 1e-14 else 0.0

    # 3. Dist-3 W_{c,3}, L_{w,3}, Poincare on v_{P>=1}, and pencil W_{c,3} vs K_sig
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_dist3 = (d_non == 1) & np.any(diff == 3, axis=2)
    Wc3 = np.where(is_dist3, (c1 ** d_adj.astype(float)) / th, 0.0)
    k3 = np.sum(Wc3, axis=1)
    Lw3 = np.diag(k3) - Wc3
    ev_Lw3 = np.linalg.eigvalsh(Lw3)
    lam2_Lw3 = float(ev_Lw3[1]) if N >= 2 else 0.0

    vge1_Lw3_vge1 = float(v_ge1 @ Lw3 @ v_ge1)
    poincare_ge1 = (vge1_Lw3_vge1 / lam2_Lw3) if lam2_Lw3 > 1e-12 else 0.0
    if lam2_Lw3 > 1e-12:
        assert var_ge1 <= poincare_ge1 + 1e-11

    ray_ge1_Wc3 = float(v_ge1 @ Wc3 @ v_ge1) / nv_ge1_sq if nv_ge1_sq > 1e-14 else 0.0
    ray_lt1_Wc3 = float(v_lt1 @ Wc3 @ v_lt1) / nv_lt1_sq if nv_lt1_sq > 1e-14 else 0.0

    lmax_KP_ge1 = float(np.linalg.eigvalsh(KP_ge1)[-1])
    lmax_KP_lt1 = float(np.linalg.eigvalsh(KP_lt1)[-1])
    lmax_Ks = float(np.linalg.eigvalsh(Ks)[-1])
    lmin_Wc3 = float(np.linalg.eigvalsh(Wc3)[0])
    lmax_Wc3 = float(np.linalg.eigvalsh(Wc3)[-1])

    # Spectral scan of Wc3 - gamma * Ks vs <u, (Wc3 - gamma * Ks) u>
    u_Wc3_u = float(u @ Wc3 @ u)
    u_Ks_u = float(u @ Ks @ u)
    pencil_scan = {}
    for gam in (0.25, 0.5, 1.0, 2.0):
        ev_p = np.linalg.eigvalsh(Wc3 - gam * Ks)
        pencil_scan[f"g_{gam}"] = {
            "lmin": round(float(ev_p[0]), 5),
            "lmax": round(float(ev_p[-1]), 5),
            "u_val": round(u_Wc3_u - gam * u_Ks_u, 5),
        }

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": p_by_w[0],
        "p_by_w": [round(x, 6) for x in p_by_w],
        "h2_P_by_w": [round(x, 6) for x in h2_P_by_w],
        "h2_N_by_w": [round(x, 6) for x in h2_N_by_w],
        "w12_desert": sum(p_by_w[1 : min(3, n + 1)]),
        "w45_spike": sum(p_by_w[4:]) if n >= 4 else 0.0,
        "wc2_p": wc2_p,
        "wc2_h2": wc2_h2,
        "wc2_lam": wc2_lam,
        "u_ge1": u_ge1,
        "nv_ge1_sq": nv_ge1_sq,
        "var_ge1": var_ge1,
        "poincare_ge1": poincare_ge1,
        "cos_u_ge1": cos_u_ge1,
        "u_lt1": u_lt1,
        "var_lt1": var_lt1,
        "cos_u_lt1": cos_u_lt1,
        "lam2_Lw3": lam2_Lw3,
        "vge1_Lw3_vge1": vge1_Lw3_vge1,
        "ray_ge1_Wc3": ray_ge1_Wc3,
        "ray_lt1_Wc3": ray_lt1_Wc3,
        "lmax_KP_ge1": lmax_KP_ge1,
        "lmax_KP_lt1": lmax_KP_lt1,
        "lmax_Ks": lmax_Ks,
        "u_Wc3_u": u_Wc3_u,
        "u_Ks_u": u_Ks_u,
        "Wc3_lmin": lmin_Wc3,
        "Wc3_lmax": lmax_Wc3,
        "pencil_scan": pencil_scan,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_bimodal_wc2_and_pge1.py — Cycle 14 Targets A & B")
    print("=" * 108)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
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
        ("C7_cube_orb0(33)", orbits[0], 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    rows: List[Dict[str, Any]] = []
    print("\n--- Part (a): Weight-by-Weight p_dist(w) & 2D (w, c2) Desert vs Spike ---")
    for nm, pts, m in specs:
        r = analyze_bimodal_and_pge1(nm, pts, m)
        rows.append(r)
        print(
            f"  {nm:19s} | p(w)={r['p_by_w']} | w12={r['w12_desert']:.4f} w45={r['w45_spike']:.4f}"
        )
        if m == 7 and nm in ("C7_sq(10)", "PROD_C7_sq^2(100)", "C7_cube(33)", "C7_p4(108)", "C7_p5(367)"):
            nonzero_wc2 = {k: v for k, v in r["wc2_p"].items() if v >= 0.0005}
            print(f"    2D (w,c2) p_dist>=5e-4: {nonzero_wc2}")
            print(f"    h2_P(w)={r['h2_P_by_w']} | h2_N(w)={r['h2_N_by_w']}")

    print("\n--- Part (b): P_{>=1} vs P_{<1} Inside P_I / K_P + W_{c,3}-K_{sig} Pencil ---")
    for r in rows:
        print(
            f"  {r['name']:19s} | u_ge1={r['u_ge1']:.4f} nv2={r['nv_ge1_sq']:.4f} var={r['var_ge1']:.5f} "
            f"(Poinc<={r['poincare_ge1']:.5f}) cos={r['cos_u_ge1']:.4f} | "
            f"lmax(KP>=1)={r['lmax_KP_ge1']:.4f} lmax(KP<1)={r['lmax_KP_lt1']:.4f} | "
            f"g=0.5:[{r['pencil_scan']['g_0.5']['lmin']:+.3f},{r['pencil_scan']['g_0.5']['lmax']:+.3f}](u={r['pencil_scan']['g_0.5']['u_val']:+.3f})"
        )

    # Also summarize 20 greedy C7^3 sets for Part (a)/(b)
    grd_rows = [analyze_bimodal_and_pge1(f"greedy_{s}", greedy_maximal_c7_cube(100 + s), 7) for s in range(20)]
    grd_pw = np.mean([r["p_by_w"] for r in grd_rows], axis=0)
    print(
        f"\n  20 Greedy C7^3 mean p(w)={[round(float(x),5) for x in grd_pw]}, "
        f"cos(u,v_ge1) mean={np.mean([r['cos_u_ge1'] for r in grd_rows]):.4f}, "
        f"var_ge1 mean={np.mean([r['var_ge1'] for r in grd_rows]):.5f}"
    )

    out_path = C7_NEW_MATH / "cycle14" / "coder" / "probe_bimodal_wc2_and_pge1_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmarks": rows,
                "greedy_20_mean_p_by_w": [round(float(x), 6) for x in grd_pw],
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
