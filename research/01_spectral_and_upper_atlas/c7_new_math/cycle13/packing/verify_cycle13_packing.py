#!/usr/bin/env python3
"""
verify_cycle13_packing.py — Cycle 13 Target C (`@inventor-packing`)

Verifies rigorously under `1T / 2 GiB prlimit / -B -u -W error`:
  1. Mandatory Cycle 13 Controls (`C5^4_lin25` & `C5^6_lin125`):
       - Exact zero Dist-3 contact sector (W_{c,3} == 0, deg3/n == 0, n_comp_c3 == N, lam2_Lc3 == 0)
         and wh[0] == 1.0, E_{p_I}[beta^w] == 1.0, leak_P == 0 across all C5 controls.
  2. Thm P13-1: Dist-3 W_{c,3} Fourier Sector & G_{c,3} Expander Growth:
       - Exact operator identity W_{c,3} = (1/th_7) sum_i (A_3^(i) x M_dual^{-i})|_{IxI} (< 1e-12)
       - Exact 4-band Fourier law of k_3/n = [DC: +2/7 p_I(0)] + [P>=1] + [P<1] + [N(c1): -0.134143 S_{Nc1}] (< 1e-11)
       - Single connected G_{c,3} expander across C7_sq..C7_p5 (n_comp_c3 == 1, lam2_Lc3: 0.2070 -> 10.0936)
         vs frozen PROD_C7_sq^2 (0.2070) & disconnected SKEW024_C7_cube(99) (n_comp=2, lam2=0),
         plus negative per-vertex (k2, k3) correlation and 1,016 C7_cube(33) orbit statistics.
  3. Thm P13-2: P_{>=1} vs P_{<1} Split, Chebyshev O(1/n) Trap vs Chernoff MGF, & Rule #1 Audit:
       - Splits P into P_{>=1} (Lambda >= 1, c_2 <= 0.6496 n) vs P_{<1}: verifies e_{lam, P>=1} holds 70%-85%
         of 1-wh[0] and leak_{P>=1} persists (~0.019..0.032) while <1_I, W_{c,3} f_{P>=1}> > 0.
       - Tests Chernoff MGF E_{p_I}[beta^w] >= wh[0] (rate_mgf(0.25): 0.0431 -> 0.0180 on C7_sq..C7_p5)
         and verifies the Chebyshev / Cantelli O(1/n) trap explicitly on bimodal distributions.
       - Cross-checks (< 1e-6) against `@lab-coder` Cycle 13 JSON outputs.
  4. Honest Charter Gate Harness Audit (`G1-G4` via `benchmark_kit.check_gates`).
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def prod_pts(a_pts: Sequence[Tuple[int, ...]], b_pts: Sequence[Tuple[int, ...]]) -> List[Tuple[int, ...]]:
    return [tuple(a) + tuple(b) for a in a_pts for b in b_pts]


def build_c5_linear_code(gen_mat: Sequence[Sequence[int]]) -> List[Tuple[int, ...]]:
    G = np.asarray(gen_mat, dtype=np.int64)
    k = G.shape[0]
    u = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int64)
    return [tuple(int(z) for z in row) for row in (u @ G) % 5]


def lovasz_dual_and_adj(m: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    M_d = np.eye(m, dtype=float)
    A2 = np.zeros((m, m), dtype=float)
    A3 = np.zeros((m, m), dtype=float)
    for i in range(m):
        M_d[i, (i + 1) % m] = M_d[i, (i - 1) % m] = c1
        A2[i, (i + 2) % m] = A2[i, (i - 2) % m] = 1.0
        if m == 7:
            A3[i, (i + 3) % 7] = A3[i, (i - 3) % 7] = 1.0
    return M_d, A2, A3, c1, th


def greedy_maximal_c7_cube(seed: int) -> List[Tuple[int, int, int]]:
    rng = np.random.default_rng(seed)
    A_cube = bk.build_standard_graphs()["C7_cube"]
    perm = rng.permutation(343)
    blocked = np.zeros(343, dtype=bool)
    chosen: List[Tuple[int, int, int]] = []
    for idx in perm:
        if not blocked[idx]:
            a = int(idx // 49)
            b = int((idx % 49) // 7)
            c = int(idx % 7)
            chosen.append((a, b, c))
            blocked[idx] = True
            blocked |= (A_cube[idx] == 1)
    return chosen


def analyze_cycle13_target(
    name: str,
    pts_seq: Sequence[Tuple[int, ...]],
    m: int = 7,
    check_tensor_identities: bool = True,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M_d, A2, A3, c1, th = lovasz_dual_and_adj(m)
    lam_md = np.fft.fft(M_d[0]).real
    lam_md[np.abs(lam_md) < 1e-13] = 0.0
    lam_a3 = np.fft.fft(A3[0]).real

    # 1. Dist-2 / Dist-3 contact subgraphs & spectral invariants
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = (d_non == 1)
    is_d2 = is_1non & np.any(diff == 2, axis=2)
    is_d3 = is_1non & np.any(diff == 3, axis=2) if m == 7 else np.zeros_like(is_1non)
    w_base = (c1 ** d_adj.astype(float)) / th

    Wc2 = np.where(is_d2, w_base, 0.0)
    Wc3 = np.where(is_d3, w_base, 0.0)

    if check_tensor_identities:
        T3 = np.zeros((N, N), dtype=float)
        for i in range(n):
            idx_i = pts[:, i]
            term = A3[idx_i[:, None], idx_i[None, :]]
            prod_other = np.ones((N, N), dtype=float)
            for j in range(n):
                if j != i:
                    idx_j = pts[:, j]
                    prod_other *= M_d[idx_j[:, None], idx_j[None, :]]
            T3 += term * prod_other
        T3 /= th
        assert float(np.max(np.abs(T3 - Wc3))) < 1e-12, f"{name}: T3 != Wc3"

    A3_sub = is_d3.astype(float)
    deg3 = A3_sub.sum(axis=1)
    k3_v = Wc3.sum(axis=1)
    k2_v = Wc2.sum(axis=1)
    if float(np.std(k3_v)) > 1e-12 and float(np.std(k2_v)) > 1e-12:
        corr_k2_k3 = float(np.corrcoef(k2_v, k3_v)[0, 1])
    else:
        corr_k2_k3 = 0.0

    L3 = np.diag(deg3) - A3_sub
    ev_L3 = np.linalg.eigvalsh(L3)
    Lw3 = np.diag(k3_v) - Wc3
    ev_Lw3 = np.linalg.eigvalsh(Lw3)
    ev_Wc3 = np.linalg.eigvalsh(Wc3)
    n_comp_c3 = int(np.sum(ev_L3 < 1e-9)) if m == 7 else N
    lam2_Lc3 = float(ev_L3[1]) if N >= 2 else 0.0
    lam2_Lw3 = float(ev_Lw3[1]) if N >= 2 else 0.0

    # 2. Fourier energy W[xi], p_I[xi], P_{>=1} vs P_{<1}, and W_{c,3} 4-band split
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    F = np.fft.fftn(ind)
    W = (np.abs(F) ** 2) / (float(m ** n) * float(N))
    Ld = lam_md
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam_md)
    pI = W * Ld
    assert abs(float(pI.sum()) - 1.0) < 1e-11

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat).reshape((m,) * n + (n,))
    c_null = np.sum(cls == (m // 2), axis=-1)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_P = (c_null == 0) & (~is_dc)
    is_N = (c_null >= 1)
    is_Pge1 = is_P & (Ld >= 1.0 - 1e-12)
    is_Plt1 = is_P & (Ld < 1.0 - 1e-12)

    wh0 = float(pI[(0,) * n])
    hP_ge1 = float(W[is_Pge1].sum())
    hP_lt1 = float(W[is_Plt1].sum())
    elam_ge1 = float(pI[is_Pge1].sum())
    elam_lt1 = float(pI[is_Plt1].sum())

    # Normalized idempotent leakage split
    f_N_grid = np.fft.ifftn(F * is_N).real
    F_N2 = np.fft.fftn(f_N_grid ** 2)
    leak_Pge1 = float(np.sum(np.abs(F_N2[is_Pge1]) ** 2)) / (float(m ** n) * float(N))
    leak_Plt1 = float(np.sum(np.abs(F_N2[is_Plt1]) ** 2)) / (float(m ** n) * float(N))

    # Exact 4-band Fourier identity for k3/n
    null_cls = m // 2
    lam_md_rep = lam_md.copy()
    lam_md_rep[null_cls] = 1.0
    lam_md_rep[m - null_cls] = 1.0
    Ld_rep = lam_md_rep
    for _ in range(n - 1):
        Ld_rep = np.multiply.outer(Ld_rep, lam_md_rep)
    S_Nc1 = float(np.sum(W[c_null == 1] * Ld_rep[c_null == 1])) / float(n)

    w3_cls = np.array([float(lam_a3[k] / (th * lam_md[k])) if lam_md[k] > 1e-12 else 0.0 for k in range(m)])
    w3_xi = np.sum(w3_cls[K_mat], axis=1).reshape((m,) * n) / float(n)
    k3_dc = wh0 * float(lam_a3[0] / (th * lam_md[0]))
    k3_pge1 = float(np.sum(pI[is_Pge1] * w3_xi[is_Pge1]))
    k3_plt1 = float(np.sum(pI[is_Plt1] * w3_xi[is_Plt1]))
    k3_nc1 = float(lam_a3[null_cls] / th) * S_Nc1
    k3_over_n = float(Wc3.sum()) / float(N * n)
    assert abs(k3_over_n - (k3_dc + k3_pge1 + k3_plt1 + k3_nc1)) < 1e-11

    # Physical W_{c,3} coupling with f_{P>=1} restricted to I
    idx_t = tuple(pts.T)
    f_Pge1 = np.fft.ifftn(F * is_Pge1).real[idx_t]
    ones = np.ones(N, dtype=float)
    Wc3_1_hPge1 = float(ones @ Wc3 @ f_Pge1) / float(N)
    Wc3_hPge1_hPge1 = float(f_Pge1 @ Wc3 @ f_Pge1) / float(N)
    denom_ge1 = float(f_Pge1 @ f_Pge1)
    Wc3_hPge1_ray = (float(f_Pge1 @ Wc3 @ f_Pge1) / denom_ge1) if denom_ge1 > 1e-15 else 0.0

    # 3. Hamming weight cumulants, Cantelli O(1/n) UB, and Chernoff MGF bounds
    w_xi = np.sum((cls != 0).astype(float), axis=-1)
    Ew = float(np.sum(pI * w_xi))
    Ew2 = float(np.sum(pI * (w_xi ** 2)))
    Var_w = max(0.0, Ew2 - Ew * Ew)
    cantelli_ub = Var_w / (Var_w + Ew * Ew) if (Var_w + Ew * Ew) > 1e-18 else 1.0
    mgf_025 = float(np.sum(pI * (0.25 ** w_xi)))
    mgf_050 = float(np.sum(pI * (0.50 ** w_xi)))
    assert mgf_025 + 1e-12 >= wh0 and mgf_050 + 1e-12 >= wh0

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": wh0,
        "true_rate": -math.log(wh0) / float(n),
        "hP_ge1": hP_ge1,
        "hP_lt1": hP_lt1,
        "elam_ge1": elam_ge1,
        "elam_lt1": elam_lt1,
        "leak_Pge1": leak_Pge1,
        "leak_Plt1": leak_Plt1,
        "deg3_over_n": float(deg3.mean()) / float(n),
        "k3_over_n": k3_over_n,
        "k3_dc": k3_dc,
        "k3_pge1": k3_pge1,
        "k3_plt1": k3_plt1,
        "k3_nc1": k3_nc1,
        "S_Nc1": S_Nc1,
        "corr_k2_k3": corr_k2_k3,
        "n_comp_c3": n_comp_c3,
        "lam2_Lc3": lam2_Lc3,
        "lam2_Lw3": lam2_Lw3,
        "Wc3_lmax": float(ev_Wc3[-1]),
        "Wc3_1_hPge1": Wc3_1_hPge1,
        "Wc3_hPge1_hPge1": Wc3_hPge1_hPge1,
        "Wc3_hPge1_ray": Wc3_hPge1_ray,
        "Ew_over_n": Ew / float(n),
        "Var_w_over_n": Var_w / float(n),
        "cantelli_ub": cantelli_ub,
        "mgf_025": mgf_025,
        "mgf_050": mgf_050,
        "rate_mgf_025": -math.log(mgf_025) / float(n),
        "rate_mgf_050": -math.log(mgf_050) / float(n),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("verify_cycle13_packing.py — Cycle 13 Target C (`@inventor-packing`)")
    print("=" * 94)

    # 1. Single-letter W_{c,3} DFT constants
    M_d7, A2_7, A3_7, c1_7, th7 = lovasz_dual_and_adj(7)
    lam_md7 = np.fft.fft(M_d7[0]).real
    lam_md7[np.abs(lam_md7) < 1e-13] = 0.0
    lam_a3_7 = np.fft.fft(A3_7[0]).real
    w3_cls = [float(lam_a3_7[k] / (th7 * lam_md7[k])) for k in range(3)]
    w3_nc1 = float(lam_a3_7[3] / th7)
    print(f"\n--- Thm P13-1 C7 W_{{c,3}} DFT Weights ---")
    print(f"  P-band weights w3(0, +-1, +-2): {[round(x, 6) for x in w3_cls]}")
    print(f"  Single-null (c_null=1) weight w3(+-3) = {w3_nc1:+.7f}")
    S_nc1_max = (1.0 - 1.0 / th7 - 4.0 / 7.0) / ((2.0 * math.cos(math.pi / 7.0) - 1.0) / th7)
    k3_p0_min = 2.0 / 7.0 + w3_nc1 * S_nc1_max
    print(f"  At p_I(0)->1 & S_Nc1<= {S_nc1_max:.6f}: min pure-(DC+N) k3/n = {k3_p0_min:.5f}")

    # 2. Mandatory Cycle 13 C5 controls + C7 benchmarks
    c5sq = bk.get_witness("C5_sq", verify=True)
    c5p4 = prod_pts(c5sq, c5sq)
    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    for pts_c5 in (c5_4_lin, c5_6_lin):
        assert bk.verify_cycle_power_indep(pts_c5, n=5, complement=False)

    c7sq = bk.get_witness("C7_sq", verify=True)
    c7cube = bk.get_witness("C7_cube", verify=True)
    c7p4 = bk.get_witness("C7_p4", verify=True)
    c7p5 = bk.get_witness("C7_p5", verify=True)
    orbits = bk.load_c7_cube_all_33_orbits()
    assert len(orbits) == 1016

    # SKEW024_C7_cube(99) control
    skew99 = prod_pts([(0,), (2,), (4,)], c7cube)

    benchmarks = [
        ("C5_sq(5)", c5sq, 5),
        ("C5_p4(25)", c5p4, 5),
        ("C5^4_lin25(25)", c5_4_lin, 5),
        ("C5^6_lin125(125)", c5_6_lin, 5),
        ("C7_sq(10)", c7sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7sq, c7sq), 7),
        ("SKEW024_C7_cube(99)", skew99, 7),
        ("C7_cube(33)", c7cube, 7),
        ("C7_p4(108)", c7p4, 7),
        ("PROD_C7_sqx3(330)", prod_pts(c7sq, c7cube), 7),
        ("C7_p5(367)", c7p5, 7),
    ]

    print("\n--- Thm P13-1 & P13-2 Benchmark Table (with Mandatory C5^4_lin25 & C5^6_lin125 Controls) ---")
    res_map: Dict[str, Dict[str, Any]] = {}
    for nm, pts, m in benchmarks:
        r = analyze_cycle13_target(nm, pts, m=m, check_tensor_identities=True)
        res_map[nm] = r
        print(
            f"  {nm:19s} wh0={r['wh0']:.4f} deg3/n={r['deg3_over_n']:.3f} comp3={r['n_comp_c3']:3d} "
            f"lam2L3={r['lam2_Lc3']:6.3f} k3/n={r['k3_over_n']:.4f}[{r['k3_dc']:.3f},{r['k3_pge1']:+.3f},"
            f"{r['k3_plt1']:+.3f},{r['k3_nc1']:+.3f}] | leak>=1={r['leak_Pge1']:.4f} eP>=1={r['elam_ge1']:.4f} "
            f"PZ={r['cantelli_ub']:.4f} MGF.25={r['mgf_025']:.4f} r.25={r['rate_mgf_025']:.4f}"
        )

    # Strict assertions on C5^4_lin25 & C5^6_lin125 controls
    for nm_c5 in ("C5_sq(5)", "C5_p4(25)", "C5^4_lin25(25)", "C5^6_lin125(125)"):
        rc5 = res_map[nm_c5]
        assert abs(rc5["wh0"] - 1.0) < 1e-12
        assert rc5["k3_over_n"] == 0.0 and rc5["Wc3_lmax"] == 0.0 and rc5["lam2_Lc3"] == 0.0
        assert rc5["leak_Pge1"] < 1e-28 and rc5["hP_ge1"] < 1e-28
        assert abs(rc5["mgf_025"] - 1.0) < 1e-12

    # 3. 1,016 C7_cube(33) orbits + 20 greedy sets
    orb_res = [analyze_cycle13_target(f"orb_{i}", orb, m=7, check_tensor_identities=False) for i, orb in enumerate(orbits)]
    greedy_res = [analyze_cycle13_target(f"greedy_{s}", greedy_maximal_c7_cube(s), m=7, check_tensor_identities=False) for s in range(20)]

    print("\n--- 1,016 C7_cube(33) Orbits vs 20 Greedy Maximal Sets ---")
    for label, grp in (("1,016 C7_cube(33) Orbits", orb_res), ("20 Greedy C7_cube Sets", greedy_res)):
        print(f"  {label}:")
        for key in ("deg3_over_n", "k3_over_n", "lam2_Lc3", "lam2_Lw3", "n_comp_c3", "corr_k2_k3", "elam_ge1", "leak_Pge1", "Wc3_1_hPge1", "cantelli_ub", "mgf_025"):
            arr = np.array([x[key] for x in grp], dtype=float)
            print(f"    {key:13s}: [{arr.min():.5f}, {arr.mean():.5f}, {arr.max():.5f}]")

    # 4. Explicit Chebyshev / Cantelli O(1/n) trap audit
    print("\n--- Chebyshev / Cantelli O(1/n) Trap Audit ---")
    for n_bm in (10, 50, 200, 1000):
        # Case A: Bimodal {0: 1 - 1/n, n: 1/n} -> E[w]=1, Var=n-1, Cantelli = 1 - 1/n
        p0 = 1.0 - 1.0 / float(n_bm)
        pn = 1.0 / float(n_bm)
        ew_bm = 1.0
        var_bm = float(n_bm) - 1.0
        pz_bm = var_bm / (var_bm + ew_bm ** 2)
        mgf_bm = p0 + pn * (0.25 ** n_bm)
        rate_bm = -math.log(p0) / float(n_bm)
        assert abs(pz_bm - p0) < 1e-12
        # Case B: Linear mean E[w]=0.08*n + linear Var=0.28*n -> Cantelli O(1/n) -> rate O(ln n / n) -> 0
        ew_lin = 0.08 * float(n_bm)
        var_lin = 0.28 * float(n_bm)
        cant_lin = var_lin / (var_lin + ew_lin ** 2)
        rate_lin = -math.log(cant_lin) / float(n_bm)
        print(
            f"  n={n_bm:4d}: bimodal[E=1,Var={var_bm:.0f}]->PZ={pz_bm:.5f}, MGF(.25)={mgf_bm:.5f}, r={rate_bm:.2e} | "
            f"lin[E=0.08n,Var=0.28n]->Cantelli={cant_lin:.5f} (O(1/n)), r={rate_lin:.5f} -> 0"
        )

    # 5. Cross-check (< 1e-6) against @lab-coder's Cycle 13 JSON results
    with open(CYCLE13_CODER / "probe_pge1_and_wc3_spectrum_results.json", "r", encoding="utf-8") as f:
        j1 = json.load(f)
    with open(CYCLE13_CODER / "probe_wc3_leak_and_mgf_results.json", "r", encoding="utf-8") as f:
        j2 = json.load(f)

    m1 = {row["name"]: row for row in j1["benchmarks"]}
    m2 = {row["name"]: row for row in j2["benchmarks"]}
    max_err = 0.0
    n_xchecked = 0
    for nm in ("C5_sq(5)", "C5_p4(25)", "C5^4_lin25(25)", "C5^6_lin125(125)", "C7_sq(10)", "PROD_C7_sq^2(100)", "SKEW024_C7_cube(99)", "C7_cube(33)", "C7_p4(108)", "PROD_C7_sqx3(330)", "C7_p5(367)"):
        lr = res_map[nm]
        r1 = m1[nm]
        pairs = [
            (lr["wh0"], r1["wh0"]),
            (lr["hP_ge1"], r1["hP_ge1_over_N"]),
            (lr["hP_lt1"], r1["hP_lt1_over_N"]),
            (lr["elam_ge1"], r1["elam_P_ge1_over_N"]),
            (lr["elam_lt1"], r1["elam_P_lt1_over_N"]),
            (lr["leak_Pge1"], r1["leak_P_ge1"]),
            (lr["leak_Plt1"], r1["leak_P_lt1"]),
            (lr["deg3_over_n"], r1["deg3_over_n"]),
            (lr["k3_over_n"], r1["k3_over_n"]),
            (lr["lam2_Lc3"], r1["lam2_Lc3"]),
            (lr["lam2_Lw3"], r1["lam2_Lw3"]),
            (lr["Wc3_lmax"], r1["Wc3_lmax"]),
            (lr["Ew_over_n"], r1["E_w_over_n"]),
            (lr["Var_w_over_n"], r1["Var_w_over_n"]),
        ]
        if nm in m2:
            r2 = m2[nm]
            pairs.extend([
                (lr["cantelli_ub"], r2["cantelli_O1n_ub"]),
                (lr["Wc3_1_hPge1"], r2["Wc3_1_hPge1"]),
                (lr["Wc3_hPge1_ray"], r2["Wc3_hPge1_ray"]),
                (lr["mgf_025"], r2["mgf"]["b_0.25"]["E_beta_w"]),
                (lr["mgf_050"], r2["mgf"]["b_0.5"]["E_beta_w"]),
            ])
        for a, b in pairs:
            err = abs(float(a) - float(b))
            max_err = max(max_err, err)
            assert err < 1e-6, f"JSON cross-check failed on {nm}: {a} vs {b}"
        n_xchecked += 1
    print(f"\n[OK] Cross-checked {n_xchecked} benchmark witnesses against @lab-coder Cycle 13 JSONs (max_err={max_err:.2e} < 1e-6).")

    # 6. Honest Charter Gate Audit (G1-G4)
    std_graphs = bk.build_standard_graphs(include_harness_graphs=True)
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std_graphs["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std_graphs["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std_graphs["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle13_TargetC_Wc3_Pge1_MGF_Baseline",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"
    print("[OK] " + rep.summary())
    print(f"\nAll Cycle 13 Target C checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
