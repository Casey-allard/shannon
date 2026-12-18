#!/usr/bin/env python3
"""
verify_cycle12_packing.py — Cycle 12 Target C (`@inventor-packing`)

Verifies rigorously under `1T / 2 GiB prlimit / -B -u -W error`:
  1. Thm P12-1: Exact `(A_2 - A_3)` Contact Asymmetry & `c_null = 1` Mode Coupling:
       - Operator identity W_{c,2} - W_{c,3} = (1/th_7) sum_i ((A2-A3)^(i) x M_dual^{-i})|_{IxI} (< 1e-12)
       - Exact Fourier decompositions of k_c/n and (k_2 - k_3)/n into [DC] + [P] + [N(c1)] (< 1e-11)
       - S_{N(c1)} locking across C7_sq..C7_p5 and all 1,016 C7_cube(33) orbits -> ~2/3 Dist-2 share
       - W_{c,2}/W_{c,3} spectral scaling, monotonic Frobenius flattening vs frozen PROD_C7_sq^2 & C5_sq==C5_p4
       - M_asym(s, beta) signed audit (mode +-3 positivity vs PSD violation)
  2. Thm P12-2: `(c_0, c_1, c_2)` Spectral Shift, Multi-Coordinate `leak_P`, & Sharp Rule #1 Obstruction:
       - Exact cross-check (< 1e-6) against `@lab-coder` Cycle 12 JSON results
       - (c_0, c_1, c_2) weight profile of h_P vs p_I across C5_sq..C7_p5, 1,016 orbits, 20 greedy, & products
       - Exponential-tail decoupling: E_{h_P}[ln Lambda(xi)]/n flips negative (-0.0085 C7_p4, -0.0339 C7_p5)
         above delta_12^* = 0.64962 while Jensen tail keeps E_{h_P}[Lambda] ~ 1.49 (p_I(0) ~ 0.91)
       - Exact L_contact >= 0 + S_{N(c1)} slack: S_{N(c1)} ~ 0.49 < 0.5260 threshold
  3. Honest Charter Gate Harness Audit (`G1-G4` via `benchmark_kit.check_gates`).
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
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def prod_pts(a_pts: Sequence[Tuple[int, ...]], b_pts: Sequence[Tuple[int, ...]]) -> List[Tuple[int, ...]]:
    return [tuple(a) + tuple(b) for a in a_pts for b in b_pts]


def lovasz_dual_and_adj(m: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Return (M_dual, A2, A3, c1, theta_m) for C_m (m in {5, 7})."""
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))
    M_d = np.eye(m, dtype=float)
    A2 = np.zeros((m, m), dtype=float)
    A3 = np.zeros((m, m), dtype=float)
    for i in range(m):
        M_d[i, (i + 1) % m] = c1
        M_d[i, (i - 1) % m] = c1
        A2[i, (i + 2) % m] = 1.0
        A2[i, (i - 2) % m] = 1.0
        if m == 7:
            A3[i, (i + 3) % 7] = 1.0
            A3[i, (i - 3) % 7] = 1.0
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


def analyze_cycle12_target(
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
    lam_a23 = np.fft.fft((A2 + A3)[0]).real
    lam_d23 = np.fft.fft((A2 - A3)[0]).real

    # 1. Physical contact matrices W_{c,2}, W_{c,3}, W_c, L_contact
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = (d_non == 1)
    w_base = (c1 ** d_adj.astype(float)) / th

    Wc2 = np.where(is_1non & np.any(diff == 2, axis=2), w_base, 0.0)
    if m == 7:
        Wc3 = np.where(is_1non & np.any(diff == 3, axis=2), w_base, 0.0)
    else:
        Wc3 = np.zeros_like(Wc2)
    Wc = Wc2 + Wc3
    assert np.allclose(Wc2 * Wc3, 0.0, atol=1e-15)

    Lc = float(n) * (1.0 - 1.0 / th) * np.eye(N, dtype=float) - Wc
    ev_lc = np.linalg.eigvalsh(Lc)
    assert float(ev_lc[0]) >= -1e-11, f"{name}: L_contact PSD check failed: {ev_lc[0]}"

    ev_wc = np.linalg.eigvalsh(Wc)
    ev_wc2 = np.linalg.eigvalsh(Wc2)
    ev_wc3 = np.linalg.eigvalsh(Wc3)
    ev_diff = np.linalg.eigvalsh(Wc2 - Wc3)

    # Exact Kronecker physical matrix identity check for T_{2+3} and T_{2-3}
    if check_tensor_identities:
        D23 = A2 - A3
        S23 = A2 + A3
        T_sum = np.zeros((N, N), dtype=float)
        T_diff = np.zeros((N, N), dtype=float)
        for i in range(n):
            idx_i = pts[:, i]
            term_s = S23[idx_i[:, None], idx_i[None, :]]
            term_d = D23[idx_i[:, None], idx_i[None, :]]
            prod_other = np.ones((N, N), dtype=float)
            for j in range(n):
                if j != i:
                    idx_j = pts[:, j]
                    prod_other *= M_d[idx_j[:, None], idx_j[None, :]]
            T_sum += term_s * prod_other
            T_diff += term_d * prod_other
        T_sum /= th
        T_diff /= th
        err_sum = float(np.max(np.abs(T_sum - Wc)))
        err_diff = float(np.max(np.abs(T_diff - (Wc2 - Wc3))))
        assert err_sum < 1e-12, f"{name}: T_sum mismatch {err_sum}"
        assert err_diff < 1e-12, f"{name}: T_diff mismatch {err_diff}"
    else:
        err_sum = err_diff = 0.0

    # 2. Fourier energy W[xi], p_I[xi], (c0, c1, c2) profile, leak_P, and N(c1) coupling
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
    c0_arr = np.sum(cls == 0, axis=-1).astype(float)
    c1_arr = np.sum(cls == 1, axis=-1).astype(float)
    c2_arr = np.sum(cls == 2, axis=-1).astype(float)
    c_null = np.sum(cls == (m // 2), axis=-1)

    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_P = (c_null == 0) & (~is_dc)
    is_N = (c_null >= 1)

    pI0 = float(pI[(0,) * n])
    hP = float(W[is_P].sum())
    if hP > 1e-12:
        wp = W[is_P] / hP
        c0_P = float(np.sum(wp * c0_arr[is_P])) / float(n)
        c1_P = float(np.sum(wp * c1_arr[is_P])) / float(n)
        c2_P = float(np.sum(wp * c2_arr[is_P])) / float(n)
        mean_log_lam = float(np.sum(wp * np.log(np.maximum(Ld[is_P], 1e-30)))) / float(n)
        frac_sub1_hP = float(np.sum(W[is_P & (Ld < 1.0)])) / hP
    else:
        c0_P = c1_P = c2_P = mean_log_lam = frac_sub1_hP = 0.0

    pI_P = 1.0 - pI0
    if pI_P > 1e-12:
        frac_sub1_pI = float(np.sum(pI[is_P & (Ld < 1.0)])) / pI_P
        E_Lam_hP = pI_P / hP if hP > 1e-12 else 0.0
    else:
        frac_sub1_pI = 0.0
        E_Lam_hP = 0.0

    # Exact Fourier identities for kc/n and (k2 - k3)/n
    null_cls = m // 2
    # Single-null c_null == 1 spectral weight S_{N(c1)}
    S_Nc1 = 0.0
    if np.any(c_null == 1):
        # Product of lam_md over non-null coordinates:
        # Since lam_md[null_cls] == 0, replace null_cls entry with 1.0 in a helper table!
        lam_md_rep = lam_md.copy()
        lam_md_rep[null_cls] = 1.0
        lam_md_rep[m - null_cls] = 1.0
        Ld_rep = lam_md_rep
        for _ in range(n - 1):
            Ld_rep = np.multiply.outer(Ld_rep, lam_md_rep)
        mask_c1 = (c_null == 1)
        S_Nc1 = float(np.sum(W[mask_c1] * Ld_rep[mask_c1])) / float(n)

    # P-mode sums for kc/n and (k2-k3)/n via per-class exact weights
    w_kc_cls = np.array([float(lam_a23[k] / (th * lam_md[k])) if lam_md[k] > 1e-12 else 0.0 for k in range(m)])
    w_d23_cls = np.array([float(lam_d23[k] / (th * lam_md[k])) if lam_md[k] > 1e-12 else 0.0 for k in range(m)])
    w_kc_xi = np.sum(w_kc_cls[K_mat], axis=1).reshape((m,) * n) / float(n)
    w_d23_xi = np.sum(w_d23_cls[K_mat], axis=1).reshape((m,) * n) / float(n)

    dc_kc = pI0 * float(lam_a23[0] / (th * lam_md[0]))
    p_kc = float(np.sum(pI[is_P] * w_kc_xi[is_P]))
    nc1_kc = float(lam_a23[null_cls] / th) * S_Nc1

    dc_d23 = pI0 * float(lam_d23[0] / (th * lam_md[0]))
    p_d23 = float(np.sum(pI[is_P] * w_d23_xi[is_P]))
    nc1_d23 = float(lam_d23[null_cls] / th) * S_Nc1

    k2 = float(Wc2.sum()) / float(N * n)
    k3 = float(Wc3.sum()) / float(N * n)
    kc = k2 + k3
    assert abs(kc - (dc_kc + p_kc + nc1_kc)) < 1e-11, f"{name}: kc Fourier identity failed"
    assert abs((k2 - k3) - (dc_d23 + p_d23 + nc1_d23)) < 1e-11, f"{name}: (k2-k3) Fourier identity failed"

    # Normalized idempotent leakage leak_P = || Pi_P(f_N^2) ||_2^2 / N
    f_N = np.fft.ifftn(F * is_N).real
    F_N2 = np.fft.fftn(f_N ** 2)
    leak_P = float(np.sum(np.abs(F_N2[is_P]) ** 2)) / (float(m ** n) * float(N))

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "wh0": pI0,
        "hP": hP,
        "leak_P": leak_P,
        "c0_P": c0_P,
        "c1_P": c1_P,
        "c2_P": c2_P,
        "mean_log_lam": mean_log_lam,
        "frac_sub1_hP": frac_sub1_hP,
        "frac_sub1_pI": frac_sub1_pI,
        "E_Lam_hP": E_Lam_hP,
        "k2": k2,
        "k3": k3,
        "kc": kc,
        "k2_share": (k2 / kc) if kc > 1e-15 else 0.0,
        "dc_kc": dc_kc,
        "p_kc": p_kc,
        "nc1_kc": nc1_kc,
        "S_Nc1": S_Nc1,
        "p_d23": p_d23,
        "nc1_d23": nc1_d23,
        "Wc_lmax": float(ev_wc[-1]),
        "Wc2_lmax": float(ev_wc2[-1]),
        "Wc3_lmax": float(ev_wc3[-1]),
        "Wc2_minus_Wc3_minmax": [float(ev_diff[0]), float(ev_diff[-1])],
        "lmin_Lc_over_n": float(ev_lc[0]) / float(n),
        "frob_Wc2": float(np.sum(Wc2 ** 2)) / float(N * n),
        "frob_Wc3": float(np.sum(Wc3 ** 2)) / float(N * n),
        "tensor_err_max": max(err_sum, err_diff),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 92)
    print("verify_cycle12_packing.py — Cycle 12 Target C (`@inventor-packing`)")
    print("=" * 92)

    # 1. Exact Thm P12-1 single-letter DFT constants & M_asym(s, beta) audit
    M_d7, A2_7, A3_7, c1_7, th7 = lovasz_dual_and_adj(7)
    lam_md7 = np.fft.fft(M_d7[0]).real
    lam_md7[np.abs(lam_md7) < 1e-13] = 0.0
    lam_a23_7 = np.fft.fft((A2_7 + A3_7)[0]).real
    lam_d23_7 = np.fft.fft((A2_7 - A3_7)[0]).real
    w_nc1_sum = float(lam_a23_7[3] / th7)
    w_nc1_diff = float(lam_d23_7[3] / th7)
    delta_12_star = math.log(float(lam_md7[1])) / (math.log(float(lam_md7[1])) - math.log(float(lam_md7[2])))
    S_nc1_max_lc = (1.0 - 1.0 / th7 - 4.0 / 7.0) / w_nc1_sum

    print("\n--- Thm P12-1 Single-Letter Fourier Weights & M_asym(s, beta) Audit ---")
    print(f"  C7 eigenvalues lam_Md   [0..3]: {[round(float(lam_md7[k]), 6) for k in range(4)]}")
    print(f"  C7 eigenvalues (A2+A3)  [0..3]: {[round(float(lam_a23_7[k]), 6) for k in range(4)]}")
    print(f"  C7 eigenvalues (A2-A3)  [0..3]: {[round(float(lam_d23_7[k]), 6) for k in range(4)]}")
    print(f"  Single-null (c_null=1) weights: Wc={w_nc1_sum:+.7f}, (Wc2-Wc3)={w_nc1_diff:+.7f}")
    print(f"  Lambda(xi)<1 boundary delta_12^* = {delta_12_star:.6f}; L_c>=0 threshold S_Nc1_max = {S_nc1_max_lc:.6f}")

    # M_asym(s, beta) mode audit
    A1_7 = bk.build_standard_graphs()["C7"].astype(float)
    for s in (-0.2, 0.0, 0.2, 1.0):
        J_asym = np.eye(7) + A1_7 + (1.0 + s) * A2_7 + (1.0 - s) * A3_7
        ev = np.fft.fft(J_asym[0]).real / th7
        if s < 0:
            assert float(ev[3]) < 0.0 and float(ev[1]) < 0.0
        elif s > 0:
            assert float(ev[3]) > 0.0 and float(ev[2]) < 0.0
        print(f"  M_asym_shift s={s:+.1f} eigs/th7 [0..3]: {[round(float(ev[k]), 6) for k in range(4)]}")

    # 2. Full benchmark evaluation
    c5sq = bk.get_witness("C5_sq", verify=True)
    c5p4 = prod_pts(c5sq, c5sq)
    c7sq = bk.get_witness("C7_sq", verify=True)
    c7cube = bk.get_witness("C7_cube", verify=True)
    c7p4 = bk.get_witness("C7_p4", verify=True)
    c7p5 = bk.get_witness("C7_p5", verify=True)
    orbits = bk.load_c7_cube_all_33_orbits()
    assert len(orbits) == 1016

    benchmarks = [
        ("C5_sq(5)", c5sq, 5),
        ("C5_p4(25)", c5p4, 5),
        ("{0}xC5_sq(5)", [(0,) + x for x in c5sq], 5),
        ("C7_sq(10)", c7sq, 7),
        ("{0}xC7_sq(10)", [(0,) + x for x in c7sq], 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7sq, c7sq), 7),
        ("C7_cube#0(33)", c7cube, 7),
        ("C7_cube#91(33)", orbits[91], 7),
        ("C7_p4(108)", c7p4, 7),
        ("C7_p5(367)", c7p5, 7),
        ("{0}xC7_p4(108)", [(0,) + x for x in c7p4], 7),
    ]

    print("\n--- Thm P12-1 & P12-2 Benchmark Table ---")
    res_map: Dict[str, Dict[str, Any]] = {}
    for nm, pts, m in benchmarks:
        r = analyze_cycle12_target(nm, pts, m=m, check_tensor_identities=True)
        res_map[nm] = r
        print(
            f"  {nm:18s} wh0={r['wh0']:.4f} hP={r['hP']:.4f} leakP={r['leak_P']:.5f} "
            f"cP=({r['c0_P']:.3f},{r['c1_P']:.3f},{r['c2_P']:.3f}) | "
            f"E[lnL]/n={r['mean_log_lam']:+.5f} Nc1={r['nc1_d23']:+.4f} SNc1={r['S_Nc1']:.4f} "
            f"k2sh={r['k2_share']:.4f} lminLc={r['lmin_Lc_over_n']:.4f} "
            f"F2=({r['frob_Wc2']:.4f},{r['frob_Wc3']:.4f})"
        )

    # 3. Verify all 1,016 C7_cube(33) orbits + 20 greedy sets
    orb_res = [analyze_cycle12_target(f"orb_{i}", orb, m=7, check_tensor_identities=False) for i, orb in enumerate(orbits)]
    greedy_res = [analyze_cycle12_target(f"greedy_{s}", greedy_maximal_c7_cube(s), m=7, check_tensor_identities=False) for s in range(20)]

    print("\n--- 1,016 C7_cube(33) Orbits vs 20 Greedy Maximal Sets ---")
    for label, group in (("1,016 C7_cube(33) Orbits", orb_res), ("20 Greedy C7_cube Sets", greedy_res)):
        print(f"  {label}:")
        for key in ("c0_P", "c1_P", "c2_P", "S_Nc1", "nc1_d23", "k2_share", "leak_P", "Wc_lmax", "Wc2_lmax", "Wc3_lmax", "lmin_Lc_over_n"):
            arr = np.array([x[key] for x in group], dtype=float)
            print(f"    {key:14s}: [{arr.min():.5f}, {arr.mean():.5f}, {arr.max():.5f}]")

    # Assert key monotonicity & structural invariants
    assert res_map["C5_sq(5)"]["hP"] < 1e-15 and res_map["C5_sq(5)"]["leak_P"] < 1e-15
    assert res_map["C5_p4(25)"]["hP"] < 1e-15 and res_map["C5_p4(25)"]["leak_P"] < 1e-15
    assert res_map["C7_p4(108)"]["mean_log_lam"] < 0.0 and res_map["C7_p5(367)"]["mean_log_lam"] < -0.03
    assert res_map["C7_p5(367)"]["frob_Wc2"] < res_map["C7_p4(108)"]["frob_Wc2"] < res_map["C7_cube#0(33)"]["frob_Wc2"] < res_map["C7_sq(10)"]["frob_Wc2"]
    assert res_map["C7_p5(367)"]["frob_Wc3"] < res_map["C7_p4(108)"]["frob_Wc3"] < res_map["C7_cube#0(33)"]["frob_Wc3"] < res_map["C7_sq(10)"]["frob_Wc3"]
    assert abs(res_map["PROD_C7_sq^2(100)"]["frob_Wc2"] - res_map["C7_sq(10)"]["frob_Wc2"]) < 1e-12
    assert all(x["S_Nc1"] < S_nc1_max_lc for x in orb_res)
    assert res_map["C7_p5(367)"]["S_Nc1"] < S_nc1_max_lc

    # 4. Cross-check (< 1e-6) against @lab-coder's Cycle 12 JSON outputs
    p1_json_path = CYCLE12_CODER / "probe_triple_fourier_and_c2p_results.json"
    p2_json_path = CYCLE12_CODER / "probe_global_expander_and_sigma_results.json"
    with open(p1_json_path, "r", encoding="utf-8") as f:
        p1_data = json.load(f)
    with open(p2_json_path, "r", encoding="utf-8") as f:
        p2_data = json.load(f)

    p1_map = {row["name"]: row for row in p1_data["part_b_benchmarks"]}
    p2_map = {row["name"]: row for row in p2_data["benchmarks"]}
    pairs = [
        ("C5_sq(5)", "C5_sq(5)"),
        ("C5_p4(25)", "C5_p4(25)"),
        ("C7_sq(10)", "C7_sq(10)"),
        ("PROD_C7_sq^2(100)", "PROD_C7_sq^2(100)"),
        ("C7_cube#0(33)", "C7_cube(33)"),
        ("C7_p4(108)", "C7_p4(108)"),
        ("C7_p5(367)", "C7_p5(367)"),
    ]
    max_xcheck_err = 0.0
    for local_k, coder_k in pairs:
        lr = res_map[local_k]
        r1 = p1_map[coder_k]
        r2 = p2_map[coder_k]
        checks = [
            (lr["hP"], r1["hP2_over_N"]),
            (lr["c0_P"], r1["c0_P_over_n"]),
            (lr["c1_P"], r1["c1_P_over_n"]),
            (lr["c2_P"], r1["c2_P_over_n"]),
            (lr["Wc_lmax"], r1["Wc_lmax"]),
            (lr["Wc2_lmax"], r1["Wc2_lmax"]),
            (lr["Wc3_lmax"], r1["Wc3_lmax"]),
            (lr["k2_share"], r1["k2_share"]),
            (lr["wh0"], r2["wh0"]),
            (lr["kc"], r2["kappa_over_n"]),
            (lr["leak_P"], r2["leak_P"]),
        ]
        for a, b in checks:
            err = abs(float(a) - float(b))
            max_xcheck_err = max(max_xcheck_err, err)
            assert err < 1e-6, f"Cross-check failed for {local_k}: {a} vs {b}"
    print(f"\n[OK] Cross-checked all 7 benchmark witnesses against @lab-coder Cycle 12 JSONs (max_err={max_xcheck_err:.2e} < 1e-6).")

    # 5. Honest G1-G4 Charter Gate Harness Audit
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
        name="Cycle12_TargetC_Dist23_LeakP_Lcontact_Baseline",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"
    print("[OK] " + rep.summary())
    print(f"\nAll Cycle 12 Target C checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
