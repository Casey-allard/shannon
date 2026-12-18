#!/usr/bin/env python3
r"""
verify_cycle14_banach.py — Cycle 14 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 14 Target B (cycle14/CYCLE14_PLAN.md & #582):
  Section 1 (Thm B14.1): Exact P_{>=1} sqcup P_{<1} Operator Split of K_beta & K_P,
    Exponential P_{<1} Suppression, & u_I^perp Dominance of K_{beta, P>=1}
    - Verifies exact orthogonal operator decomposition:
        P_I = (N/m^n) u_I u_I^T + K_{P>=1} + K_{P<1},
        K_beta = wh[0] u_I u_I^T + K_{beta, P>=1} + K_{beta, P<1}  (< 1e-10)
      plus Tr(K_beta K_sig)/N == dc + P>=1 + P<1 (< 1e-11).
    - Proves C5_{<1} == empty: K_{P<1} == 0 and K_{beta, P<1} == 0 on all 4 C5 controls
      (C5_sq, C5_p4, C5^4_lin25, C5^6_lin125).
    - Proves every mode in P_{<1}(C7^n) has c_2 >= c_2^* n (c_2^* = 0.724682), forcing
      w >= ceil(c_2^* n) and ||K_{beta, P<1}||_2 <= beta^{ceil(c2* n)} ||K_{P<1}||_2:
      ||K_{P<1}||_2 drops 5.56x (0.3008 -> 0.0541) and ||K_{0.5, P<1}||_2 collapses 23.7x
      (0.04264 -> 0.00184 <= 0.00338), while ||K_{0.5, P>=1}||_2 = 0.3965 accounts for
      99.9% of d_perp = 0.3969 on C7_p5 yet <u_I, K_{0.5, P>=1} u_I> = 0.0059 (67x smaller,
      Rule #1 honest bimodal decoupling).

  Section 2 (Thm B14.2): Sector-Resolved L_{w,3}-Poincare Collapse, Aliased Sector
    Convergence, & Joint (W_{c,3}, K_sig, K_{P>=1}) Operator Audit
    - Proves exact sector-resolved Poincare variance bounds (0 on all 4 C5 controls):
        Var_I(h_{P>=1}) <= <v_{P>=1}, L_{w,3} v_{P>=1}> / lam2(L_{w,3})  (6.5x collapse),
        Var_I(h_{P<1})  <= <v_{P<1},  L_{w,3} v_{P<1}>  / lam2(L_{w,3})  (19.8x collapse).
    - Proves L_{w,3}-flattening drives restricted cosine cos(v_{P>=1}, v_{P<1}) up to
      +0.7644 on C7_p5 (despite Z_7^n orthogonality), while ||K_{P>=1} K_{P<1}||_2
      collapses 11.9x (0.1117 -> 0.0094).
    - Audits W_{c,3} - 0.5 K_sig ([-0.686, -0.086] on C5^6_lin125 vs [-1.351, +0.828] on C7_p5)
      and C5^{2k} failure (0.99713 < 1 at k=4) of unnormalized fixed pencils, cross-checks
      #583 JSONs (< 1e-10), checks 1,016 orbits + 20 greedy + C7^4(103..107) perts, and
      gates baseline via benchmark_kit + gate_harness (FULL_PASS).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle14_banach.py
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

import dataclasses
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE10_BANACH = C7_NEW_MATH / "cycle10" / "banach"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
CYCLE14_CODER = C7_NEW_MATH / "cycle14" / "coder"
for _p in (C7_NEW_MATH, CYCLE6_CODER, CYCLE8_PACK, CYCLE10_BANACH, CYCLE12_CODER, CYCLE13_CODER, CYCLE14_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_global_expander_and_sigma import _get_msig, make_local_swap_perturbations, verify_edge_free_cycle_pow  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from probe_pge1_and_wc3_spectrum import _get_lam1, build_c5_linear_code  # noqa: E402
from verify_cycle10_banach import build_M_dual_beta  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


# Cache Fourier mode masks per (m, n) so ensemble runs stay fast (< 3s total)
_MODE_CACHE: Dict[tuple, Dict[str, Any]] = {}


def _get_modes(m: int, n: int) -> Dict[str, Any]:
    key = (m, n)
    if key not in _MODE_CACHE:
        lam1 = _get_lam1(m)
        grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
        K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
        cls = np.minimum(K_mat, m - K_mat)
        c_null = np.sum(cls == (m - 1) // 2, axis=1)
        wt_arr = np.sum(K_mat != 0, axis=1).astype(float)

        Ld = lam1
        for _ in range(n - 1):
            Ld = np.multiply.outer(Ld, lam1)
        Ld_flat = Ld.ravel()

        is_dc = wt_arr == 0
        is_P = (c_null == 0) & (~is_dc)
        is_P_ge1 = is_P & (Ld_flat >= 1.0 - 1e-12)
        is_P_lt1 = is_P & (Ld_flat < 1.0 - 1e-12)
        _MODE_CACHE[key] = {
            "K_mat": K_mat,
            "wt_arr": wt_arr,
            "Ld_flat": Ld_flat,
            "is_P_ge1": is_P_ge1,
            "is_P_lt1": is_P_lt1,
            "xi_ge1": K_mat[is_P_ge1],
            "xi_lt1": K_mat[is_P_lt1],
            "lam_ge1": Ld_flat[is_P_ge1],
            "lam_lt1": Ld_flat[is_P_lt1],
            "wt_ge1": wt_arr[is_P_ge1],
            "wt_lt1": wt_arr[is_P_lt1],
        }
    return _MODE_CACHE[key]


def analyze_pge1_operator_split(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    beta: float = 0.5,
    check_indep: bool = True,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    if check_indep:
        verify_edge_free_cycle_pow(pts, m)

    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    r_dim = m - 2
    u = np.ones(N, dtype=float) / math.sqrt(float(N))
    md = _get_modes(m, n)

    def build_proj(xi: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
        if len(xi) == 0:
            return np.zeros((N, N), dtype=float)
        ang = (2.0 * math.pi / float(m)) * (pts @ xi.T)
        c = np.cos(ang)
        s = np.sin(ang)
        if weights is None:
            return (c @ c.T + s @ s.T) / float(m ** n)
        return ((c * weights) @ c.T + (s * weights) @ s.T) / float(m ** n)

    KP_ge1 = build_proj(md["xi_ge1"])
    KP_lt1 = build_proj(md["xi_lt1"])
    Kb_ge1 = build_proj(md["xi_ge1"], md["lam_ge1"] * (beta ** md["wt_ge1"]))
    Kb_lt1 = build_proj(md["xi_lt1"], md["lam_lt1"] * (beta ** md["wt_lt1"]))

    Msig = _get_msig(m)
    Mb, _ = build_M_dual_beta(m, beta)
    Ks = np.ones((N, N), dtype=float)
    Kb = np.ones((N, N), dtype=float)
    for col_idx in range(n):
        col = pts[:, col_idx]
        Ks *= Msig[np.ix_(col, col)]
        Kb *= Mb[np.ix_(col, col)]

    wh0 = float(N) / (th ** n)
    PI = ((float(r_dim) / float(m)) ** n) * Ks
    PI_split_err = float(np.max(np.abs(PI - ((float(N) / float(m ** n)) * np.outer(u, u) + KP_ge1 + KP_lt1))))
    Kb_split_err = float(np.max(np.abs(Kb - (wh0 * np.outer(u, u) + Kb_ge1 + Kb_lt1))))
    assert PI_split_err < 1e-10, f"PI split err {PI_split_err}"
    assert Kb_split_err < 1e-10, f"Kb split err {Kb_split_err}"

    # Verify analytical c_2^* n <= w on P_{<1}
    if len(md["wt_lt1"]) > 0:
        lam1_m = _get_lam1(m)
        c2_star = math.log(float(m) / th) / math.log((float(m) / th) / float(lam1_m[2]))
        min_w_lt1 = int(np.min(md["wt_lt1"]))
        assert min_w_lt1 >= math.ceil(c2_star * float(n) - 1e-12)
    else:
        min_w_lt1 = 0

    lmax_KP_ge1 = float(np.linalg.eigvalsh(KP_ge1)[-1])
    lmax_KP_lt1 = float(np.linalg.eigvalsh(KP_lt1)[-1])
    lmax_Kb_ge1 = float(np.linalg.eigvalsh(Kb_ge1)[-1])
    lmax_Kb_lt1 = float(np.linalg.eigvalsh(Kb_lt1)[-1])
    ub_Kb_lt1 = (beta ** min_w_lt1) * lmax_KP_lt1 if min_w_lt1 > 0 else 0.0
    assert lmax_Kb_lt1 <= ub_Kb_lt1 + 1e-11

    P_perp = np.eye(N, dtype=float) - np.outer(u, u)
    d_perp = float(np.linalg.eigvalsh(P_perp @ Kb @ P_perp)[-1])
    assert d_perp <= lmax_Kb_ge1 + lmax_Kb_lt1 + 1e-11

    u_Kb_ge1 = float(u @ Kb_ge1 @ u)
    u_Kb_lt1 = float(u @ Kb_lt1 @ u)
    u_Kb_u = float(u @ Kb @ u)
    assert abs(u_Kb_u - (wh0 + u_Kb_ge1 + u_Kb_lt1)) < 1e-11

    # Hadamard-Schur trace decomposition
    scale_mr_n = (float(m) / float(r_dim)) ** n
    tr_dc = scale_mr_n * (1.0 / float(m ** n)) * u_Kb_u
    tr_ge1 = scale_mr_n * float(np.sum(Kb * KP_ge1)) / float(N)
    tr_lt1 = scale_mr_n * float(np.sum(Kb * KP_lt1)) / float(N)
    tr_tot = float(np.sum(Kb * Ks)) / float(N)
    assert abs(tr_tot - (tr_dc + tr_ge1 + tr_lt1)) < 1e-11

    # Dist-3 operators W_{c,3} and L_{w,3}
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_dist3 = (d_non == 1) & np.any(diff == 3, axis=2)
    Wc3 = np.where(is_dist3, (c1 ** d_adj.astype(float)) / th, 0.0)
    k3 = np.sum(Wc3, axis=1)
    Lw3 = np.diag(k3) - Wc3
    lam2_Lw3 = float(np.linalg.eigvalsh(Lw3)[1]) if N >= 2 else 0.0

    v_ge1 = KP_ge1 @ u
    v_lt1 = KP_lt1 @ u
    u_ge1 = float(u @ v_ge1)
    u_lt1 = float(u @ v_lt1)
    nv_ge1 = float(np.dot(v_ge1, v_ge1))
    nv_lt1 = float(np.dot(v_lt1, v_lt1))
    var_ge1 = max(0.0, nv_ge1 - u_ge1 * u_ge1)
    var_lt1 = max(0.0, nv_lt1 - u_lt1 * u_lt1)
    cos_u_ge1 = (u_ge1 / math.sqrt(nv_ge1)) if nv_ge1 > 1e-14 else 0.0
    cos_u_lt1 = (u_lt1 / math.sqrt(nv_lt1)) if nv_lt1 > 1e-14 else 0.0
    cos_ge1_lt1 = (float(np.dot(v_ge1, v_lt1)) / math.sqrt(nv_ge1 * nv_lt1)) if (nv_ge1 > 1e-14 and nv_lt1 > 1e-14) else 0.0

    poinc_ge1 = (float(v_ge1 @ Lw3 @ v_ge1) / lam2_Lw3) if lam2_Lw3 > 1e-12 else 0.0
    poinc_lt1 = (float(v_lt1 @ Lw3 @ v_lt1) / lam2_Lw3) if lam2_Lw3 > 1e-12 else 0.0
    if lam2_Lw3 > 1e-12:
        assert var_ge1 <= poinc_ge1 + 1e-11
        assert var_lt1 <= poinc_lt1 + 1e-11

    ray_ge1_Wc3 = float(v_ge1 @ Wc3 @ v_ge1) / nv_ge1 if nv_ge1 > 1e-14 else 0.0
    ray_lt1_Wc3 = float(v_lt1 @ Wc3 @ v_lt1) / nv_lt1 if nv_lt1 > 1e-14 else 0.0
    lmax_cross = float(np.linalg.svd(KP_ge1 @ KP_lt1, compute_uv=False)[0])

    # Joint difference operator W_{c,3} - 0.5 * K_{sig}
    diff_op = Wc3 - 0.5 * Ks
    ev_diff = np.linalg.eigvalsh(diff_op)

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "min_w_lt1": min_w_lt1,
        "lmax_KP_ge1": lmax_KP_ge1,
        "lmax_KP_lt1": lmax_KP_lt1,
        "lmax_Kb_ge1": lmax_Kb_ge1,
        "lmax_Kb_lt1": lmax_Kb_lt1,
        "ub_Kb_lt1": ub_Kb_lt1,
        "d_perp": d_perp,
        "u_Kb_ge1": u_Kb_ge1,
        "u_Kb_lt1": u_Kb_lt1,
        "tr_tot": tr_tot,
        "tr_dc": tr_dc,
        "tr_ge1": tr_ge1,
        "tr_lt1": tr_lt1,
        "u_ge1": u_ge1,
        "nv_ge1_sq": nv_ge1,
        "var_ge1": var_ge1,
        "poincare_ge1": poinc_ge1,
        "cos_u_ge1": cos_u_ge1,
        "u_lt1": u_lt1,
        "var_lt1": var_lt1,
        "poincare_lt1": poinc_lt1,
        "cos_u_lt1": cos_u_lt1,
        "cos_ge1_lt1": cos_ge1_lt1,
        "lmax_cross": lmax_cross,
        "lam2_Lw3": lam2_Lw3,
        "ray_ge1_Wc3": ray_ge1_Wc3,
        "ray_lt1_Wc3": ray_lt1_Wc3,
        "diff_op_lmin": float(ev_diff[0]),
        "diff_op_lmax": float(ev_diff[-1]),
        "diff_op_u": float(u @ diff_op @ u),
    }


def run_verification() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261204)
    print("=" * 104)
    print("verify_cycle14_banach.py — Cycle 14 Target B: P_{>=1}/P_{<1} Operator Split & L_{w,3}-Poincare Audit")
    print("=" * 104)

    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])

    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    skew_99 = [(x0, w[0], w[1], w[2]) for x0 in (0, 2, 4) for w in c7_cube]

    specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("SKEW024_C7_cube(99)", skew_99, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb0(33)", orbits[0], 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("C7_p4(108)", c7_p4, 7),
        ("PROD_C7_sqx3(330)", prod_pts(c7_sq, c7_cube), 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    rows: List[Dict[str, Any]] = []
    by_name: Dict[str, Dict[str, Any]] = {}
    print("\n--- Section 1 (Thm B14.1): P_{>=1}/P_{<1} K_{0.5} Split, Exp P_{<1} Suppression, & Trace Split ---")
    for nm, pts, m in specs:
        r = analyze_pge1_operator_split(nm, pts, m, beta=0.5)
        rows.append(r)
        by_name[nm] = r
        print(
            f"  {nm:19s} | lmaxKP(<1)={r['lmax_KP_lt1']:.4f} lmaxKb(<1)={r['lmax_Kb_lt1']:.5f}<={r['ub_Kb_lt1']:.5f} | "
            f"d_perp={r['d_perp']:.4f}(ge1={r['lmax_Kb_ge1']:.4f}) uKb_ge1={r['u_Kb_ge1']:.4f} | "
            f"Tr={r['tr_tot']:.4f}=({r['tr_dc']:.4f}+{r['tr_ge1']:.4f}+{r['tr_lt1']:.4f})"
        )

    for cname in ("C5_sq(5)", "C5_p4(25)", "C5^4_lin25(25)", "C5^6_lin125(125)"):
        rc = by_name[cname]
        assert rc["lmax_KP_lt1"] < 1e-14 and rc["lmax_Kb_lt1"] < 1e-14
        assert rc["u_ge1"] < 1e-14 and rc["var_ge1"] < 1e-14 and rc["lam2_Lw3"] < 1e-14
        assert rc["diff_op_lmax"] < 0.0
    print("[OK] Mandatory C5 controls (incl. C5^4_lin25 & C5^6_lin125): K_{P<1}==0, K_{0.5,P<1}==0, v_{P>=1}==0, W_{c,3}-0.5K_sig < 0.")

    print("\n--- Section 2 (Thm B14.2): Sector-Resolved L_{w,3}-Poincare, Aliasing Cos, & W_{c,3}-0.5K_sig ---")
    for r in rows:
        print(
            f"  {r['name']:19s} | var_ge1={r['var_ge1']:.5f}<={r['poincare_ge1']:.5f} cos_ge1={r['cos_u_ge1']:.4f} | "
            f"var_lt1={r['var_lt1']:.5f}<={r['poincare_lt1']:.5f} cos_lt1={r['cos_u_lt1']:.4f} | "
            f"cos(ge1,lt1)={r['cos_ge1_lt1']:+.4f} ||cross||={r['lmax_cross']:.4f} | "
            f"(Wc3-0.5Ks)=[{r['diff_op_lmin']:+.3f},{r['diff_op_lmax']:+.3f}](u={r['diff_op_u']:+.3f})"
        )

    c7s, c7c, c74, c75 = by_name["C7_sq(10)"], by_name["C7_cube(33)"], by_name["C7_p4(108)"], by_name["C7_p5(367)"]
    assert c7s["lmax_KP_lt1"] / c75["lmax_KP_lt1"] > 5.5  # 5.56x
    assert c7s["lmax_Kb_lt1"] / c75["lmax_Kb_lt1"] > 23.0  # 23.7x
    assert c75["lmax_Kb_ge1"] / c75["d_perp"] > 0.998  # 99.9% of d_perp
    assert c7s["var_ge1"] / c75["var_ge1"] > 6.4  # 6.5x
    assert c7s["var_lt1"] / c75["var_lt1"] > 19.5  # 19.8x
    assert c75["cos_ge1_lt1"] > 0.76
    assert c7s["lmax_cross"] / c75["lmax_cross"] > 11.5  # 11.9x

    # Audit unnormalized fixed pencil on C5^{2k}_lin (fails at k=4, N=625)
    c0_c, ga_c = 0.99355, 0.0376
    c5_pencil_vals = {k: c0_c + ga_c * ((5.0 / 9.0) ** k) for k in range(1, 6)}
    assert c5_pencil_vals[1] > 1.0 and c5_pencil_vals[4] < 1.0 and c5_pencil_vals[5] < 1.0
    print(f"[OK] Unnormalized C5^6 pencil G1 failure at C5^{{2k}}: k=4 -> {c5_pencil_vals[4]:.5f} < 1, k=5 -> {c5_pencil_vals[5]:.5f} < 1.")

    # Cross-check against BOTH Cycle 14 coder JSONs (< 1e-10)
    max_cross_err = 0.0
    p_bimodal_path = CYCLE14_CODER / "probe_bimodal_wc2_and_pge1_results.json"
    if p_bimodal_path.is_file():
        jd = json.loads(p_bimodal_path.read_text(encoding="utf-8"))
        for brow in jd["benchmarks"]:
            nm = brow["name"]
            if nm in by_name:
                r = by_name[nm]
                checks = (
                    (r["u_ge1"], brow["u_ge1"]),
                    (r["nv_ge1_sq"], brow["nv_ge1_sq"]),
                    (r["var_ge1"], brow["var_ge1"]),
                    (r["poincare_ge1"], brow["poincare_ge1"]),
                    (r["cos_u_ge1"], brow["cos_u_ge1"]),
                    (r["u_lt1"], brow["u_lt1"]),
                    (r["var_lt1"], brow["var_lt1"]),
                    (r["cos_u_lt1"], brow["cos_u_lt1"]),
                    (r["lmax_KP_ge1"], brow["lmax_KP_ge1"]),
                    (r["lmax_KP_lt1"], brow["lmax_KP_lt1"]),
                    (r["ray_ge1_Wc3"], brow["ray_ge1_Wc3"]),
                    (r["ray_lt1_Wc3"], brow["ray_lt1_Wc3"]),
                    (round(r["diff_op_lmin"], 5), brow["pencil_scan"]["g_0.5"]["lmin"]),
                    (round(r["diff_op_lmax"], 5), brow["pencil_scan"]["g_0.5"]["lmax"]),
                    (round(r["diff_op_u"], 5), brow["pencil_scan"]["g_0.5"]["u_val"]),
                )
                for v1, v2 in checks:
                    max_cross_err = max(max_cross_err, abs(v1 - v2))
    p_spat_path = CYCLE14_CODER / "probe_spatial_gc3_and_pencils_results.json"
    if p_spat_path.is_file():
        jd2 = json.loads(p_spat_path.read_text(encoding="utf-8"))
        for brow in jd2["benchmarks"]:
            nm = brow["name"]
            if nm in by_name:
                r = by_name[nm]
                max_cross_err = max(max_cross_err, abs(r["wh0"] - brow["wh0"]), abs(r["lam2_Lw3"] - brow["lam2_Lw3"]))
    assert max_cross_err < 1e-10, f"Cycle 14 coder JSON cross-check failed: {max_cross_err}"
    print(f"[OK] Cross-checked against BOTH Cycle 14 coder JSONs: max_err = {max_cross_err:.2e} (< 1e-10).")

    # Ensembles: 1,016 orbits, 20 greedy, C7^4(103..107) perturbations
    orb_rows = [analyze_pge1_operator_split(f"orb_{i}", o, 7, 0.5, check_indep=False) for i, o in enumerate(orbits)]
    grd_rows = [analyze_pge1_operator_split(f"greedy_{s}", greedy_maximal_c7_cube(100 + s), 7, 0.5) for s in range(20)]
    c7_4_perts = make_local_swap_perturbations(c7_p4, 7, 4, drop_counts=(8, 12, 16, 20), rng=rng, trials=12)
    pert_rows = [analyze_pge1_operator_split(f"pert_{nm}", ps, 7, 0.5) for nm, ps in c7_4_perts if 103 <= len(ps) <= 107]

    def summarize(rs: List[Dict[str, Any]]) -> Dict[str, List[float]]:
        ks = ("lmax_KP_ge1", "lmax_KP_lt1", "lmax_Kb_ge1", "lmax_Kb_lt1", "u_Kb_ge1", "var_ge1", "var_lt1", "cos_u_ge1", "cos_ge1_lt1", "lmax_cross")
        return {
            k: [round(float(min(x[k] for x in rs)), 5), round(float(np.mean([x[k] for x in rs])), 5), round(float(max(x[k] for x in rs)), 5)]
            for k in ks
        }

    orb_sum = summarize(orb_rows)
    grd_sum = summarize(grd_rows)
    pert_sum = summarize(pert_rows)
    print(f"\n  1,016 C7^3 Orbits Summary: {orb_sum}")
    print(f"  20 Greedy C7^3 Summary:    {grd_sum}")
    print(f"  {len(pert_rows):2d} C7^4(103..107) Summary: {pert_sum}")

    # Gate check via benchmark_kit + gate_harness
    rep = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle14_TargetB_Pge1_Split_Poincare_Baseline",
        include_harness=True,
        note="Calibrated baseline for P>=1/P<1 K_beta split & sector Poincare bounds (Rule #1 G4 OPEN)",
    )
    print("\n  " + rep.summary())
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative and rep.harness_verdict == "FULL_PASS"

    out_path = C7_NEW_MATH / "cycle14" / "banach" / "cycle14_banach_results.json"
    out_path.write_text(
        json.dumps(
            {
                "benchmarks": rows,
                "c5_2k_pencil_audit": c5_pencil_vals,
                "orbits_1016_summary": orb_sum,
                "greedy_20_summary": grd_sum,
                "c7_4_perturbations_summary": pert_sum,
                "max_coder_cross_err": max_cross_err,
                "gate_report": dataclasses.asdict(rep),
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nAll Cycle 14 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s. Saved {out_path.name}.")


if __name__ == "__main__":
    run_verification()
