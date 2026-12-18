#!/usr/bin/env python3
"""
probe_linf_peak_and_galois.py — Cycle 17 Targets B & D Probe (`@lab-coder`)

1. Target B (F119 L_inf Peak & Renyi D_alpha Audit on 7 | |I| & Shift-Symmetric Sets):
   - Computes ||m^n P_Lov^{ox n}(mu_I)||_inf, D_alpha(P_Y || U_n) (alpha in {2, 4, 8, inf}),
     character-vanishing fraction, and Galois norm statistics across:
     C5_sq, C5^4_lin25, C5^6_lin125, C7_sq..C7_p5, C7_p6_best(1109), PROD_C7_sq^2,
     truncated 7-divisible sets (7, 28, 105, 364), AND explicit 7-shift-symmetric unions
     of cosets in C7^3 (28), C7^4 (>=98), C7^5 (>=336).
2. Target D (Exact 3^n Galois-Conjugate Umbrella Kernels in Q(cos(2pi/7))):
   - Verifies exact cubic minimal polynomials for c_j and theta_7^{(j)}, computes 1D Fourier
     spectra lam_hat^{(j)}(k), verifies ALL 3^n Kronecker identities
     (M_umb^{(j_1)} ox ... ox M_umb^{(j_n)})|_{I x I} == I_{|I|} (< 1e-10) on C7_sq (9),
     C7_cube (27), C7_p4 (81), and 7-divisible / shift-symmetric sets, and measures the
     exact positive vs negative Fourier energy cancellation in each Galois sector.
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
from ortools.sat.python import cp_model

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")
for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_pge1_and_wc3_spectrum import build_c5_linear_code  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def p_lov_eigs(m: int) -> np.ndarray:
    A = bk.adj_cycle(m)
    eigs_A = np.fft.fft(A[0]).real
    lam_min = float(np.min(eigs_A))
    M = 1.0 + eigs_A / (-lam_min)
    return M / float(M[0])


def build_shift_symmetric_set(n: int, shift_vec: Sequence[int], seed: int = 77) -> List[Tuple[int, ...]]:
    """
    Build a 7-shift-symmetric independent set in C_7^{ox n} = union of cosets of <shift_vec> mod 7.
    Requires shift_vec to have at least one coordinate in {2, 3, 4, 5} so each single coset is independent.
    """
    sv = np.array(shift_vec, dtype=np.int64) % 7
    assert any(int(c) in (2, 3, 4, 5) for c in sv), "Shift coset itself must be independent!"
    # Quotient representatives: fix first nonzero coord == 0 -> 7^{n-1} cosets!
    piv = next(i for i, c in enumerate(sv) if c != 0)
    other_coords = [i for i in range(n) if i != piv]
    reps = np.zeros((7 ** (n - 1), n), dtype=np.int64)
    grid = np.array(list(itertools.product(range(7), repeat=n - 1)), dtype=np.int64)
    reps[:, other_coords] = grid
    M_cos = len(reps)

    # Two cosets r_1 + <sv> and r_2 + <sv> are adjacent iff there exists c in Z_7 s.t. r_1 - r_2 + c*sv in {-1,0,1}^n!
    shifts = np.arange(7, dtype=np.int64)[:, None] * sv[None, :]  # (7, n)

    def cosets_conflict(r1: np.ndarray, r2_arr: np.ndarray) -> np.ndarray:
        # r1: (n,), r2_arr: (K, n) -> bool (K,)
        diff_base = (r1[None, :] - r2_arr) % 7  # (K, n)
        # Check for each c in 0..6 whether (diff_base + shifts[c]) % 7 <= {0, 1, 6} in all coords
        bad = np.zeros(len(r2_arr), dtype=bool)
        for c in range(7):
            d = (diff_base + shifts[c][None, :]) % 7
            adj_c = np.all((d <= 1) | (d == 6), axis=1)
            bad |= adj_c
        return bad

    if n <= 4:
        # Exact CP-SAT max independent set of cosets for n=3 (49 cosets) or n=4 (343 cosets)!
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"c_{i}") for i in range(M_cos)]
        for i in range(M_cos):
            conf = cosets_conflict(reps[i], reps[i + 1 :])
            for off in np.flatnonzero(conf):
                model.Add(x[i] + x[i + 1 + int(off)] <= 1)
        model.Maximize(sum(x))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        solver.parameters.max_time_in_seconds = 5.0
        st = solver.Solve(model)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        chosen = [i for i in range(M_cos) if solver.Value(x[i]) == 1]
    else:
        # Multi-start greedy on n=5 (2,401 cosets)
        rng = np.random.default_rng(seed + n)
        best_chosen: List[int] = []
        for _ in range(12):
            order = rng.permutation(M_cos)
            cur: List[int] = []
            for idx in order:
                if not cur:
                    cur.append(int(idx))
                else:
                    if not np.any(cosets_conflict(reps[idx], reps[cur])):
                        cur.append(int(idx))
            if len(cur) > len(best_chosen):
                best_chosen = cur
        chosen = best_chosen

    pts: List[Tuple[int, ...]] = []
    for ci in chosen:
        for t in range(7):
            w = (reps[ci] + t * sv) % 7
            pts.append(tuple(int(z) for z in w))
    pts = sorted(set(pts))
    assert bk.verify_cycle_power_indep(pts, n=7, complement=False)
    return pts


def analyze_linf_and_renyi(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    sz, n = pts.shape
    N = m ** n
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)
    mags = np.abs(f) / float(sz)

    ev1 = p_lov_eigs(m)
    ev_n = ev1
    for _ in range(n - 1):
        ev_n = np.multiply.outer(ev_n, ev1)
    P_Y_raw = np.fft.ifftn(f * ev_n).real.ravel() / float(sz)
    assert np.min(P_Y_raw) >= -1e-12
    P_Y = np.maximum(P_Y_raw, 1e-300)

    ratio = float(N) * P_Y  # N * P_Y(y), mean == 1.0
    linf_peak = float(np.max(ratio))
    linf_min = float(np.min(ratio))
    d_inf = math.log(linf_peak)
    renyi = {}
    for alpha in (2, 4, 8):
        d_a = math.log(float(np.mean(ratio ** alpha))) / float(alpha - 1)
        renyi[f"D_{alpha}"] = round(d_a, 6)
        renyi[f"D_{alpha}_per_n"] = round(d_a / float(n), 6)

    # Character vanishing fraction
    mags_flat = mags.ravel()
    nz_mask = np.ones(N, dtype=bool)
    nz_mask[0] = False
    zero_chars = int(np.sum((mags_flat < 1e-9) & nz_mask))
    zero_frac = float(zero_chars) / float(N - 1)

    return {
        "name": name,
        "m": m,
        "n": n,
        "size": sz,
        "size_mod_m": int(sz % m),
        "linf_peak": round(linf_peak, 6),
        "linf_min": round(linf_min, 6),
        "D_inf": round(d_inf, 6),
        "D_inf_per_n": round(d_inf / float(n), 6),
        "zero_chars": zero_chars,
        "zero_frac": round(zero_frac, 6),
        **renyi,
    }


def analyze_3n_galois_kernels(sets: Sequence[Tuple[str, Sequence[Sequence[int]]]]) -> Dict[str, Any]:
    """
    Analyze exact 3^n Galois-conjugate umbrella kernels M_umb^{(j)} = I_7 + c_j A_7 (j=0,1,2)
    in Q(cos(2pi/7)):
      - Minimal cubic of c_j and theta_7^{(j)}
      - ALL 3^n Kronecker identities M^{(j1)} ox ... ox M^{(jn)} |_{I x I} == I_{|I|}
      - Fourier cancellation ratio (positive vs negative spectral energy) across Galois sectors.
    """
    A7 = bk.adj_cycle(7).astype(float)
    c_vals = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    thetas = [7.0 * math.cos((2 * j + 1) * math.pi / 7.0) / (1.0 + math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    # Verify exact minimal polynomial c^3 - 2 c^2 - c + 1 == 0
    min_poly_c_err = max(abs(c ** 3 - 2.0 * (c ** 2) - c + 1.0) for c in c_vals)
    assert min_poly_c_err < 1e-12
    # Minimal polynomial of theta_7^{(j)}: sum theta = 7, prod pair = ..., check exact cubic coeffs!
    # th = 7x/(1+x), 8x^3 - 4x^2 - 4x + 1 = 0 -> x = th/(7-th):
    # 8 th^3 - 4 th^2 (7-th) - 4 th (7-th)^2 + (7-th)^3 = 0
    # = (8+4-4-1) th^3 + (-28+56+21) th^2 + (-196-147) th + 343? Let's evaluate numerically via np.poly!
    poly_th = np.round(np.poly(thetas), 6).tolist()
    M_umb = [np.eye(7) + cj * A7 for cj in c_vals]
    lam_1d = [np.fft.fft(M_umb[j][0]).real for j in (0, 1, 2)]

    set_results: Dict[str, Any] = {}
    for nm, pts_seq in sets:
        pts = np.asarray(pts_seq, dtype=np.int64)
        N, n = pts.shape
        ind = np.zeros((7,) * n, dtype=float)
        ind[tuple(pts.T)] = 1.0
        W = np.abs(np.fft.fftn(ind)) ** 2

        max_vertex_err = 0.0
        max_fourier_err = 0.0
        worst_neg_ratio = 0.0
        min_pos_energy = 1e9

        for tup in itertools.product((0, 1, 2), repeat=n):
            # 1. Exact vertex-space Kronecker restriction check
            K = np.ones((N, N), dtype=float)
            L_four = np.ones((7,) * n, dtype=float)
            for r, jr in enumerate(tup):
                col = pts[:, r]
                K *= M_umb[jr][np.ix_(col, col)]
                # Multiply along axis r
                shp = [1] * n
                shp[r] = 7
                L_four = L_four * lam_1d[jr].reshape(shp)
            v_err = float(np.max(np.abs(K - np.eye(N))))
            max_vertex_err = max(max_vertex_err, v_err)

            # 2. Exact Fourier identity: (1/(7^n * N)) sum W(xi) * prod lam^{(jr)}(xi_r) == 1.0
            terms = (W * L_four) / float((7 ** n) * N)
            f_val = float(np.sum(terms))
            max_fourier_err = max(max_fourier_err, abs(f_val - 1.0))

            pos_sum = float(np.sum(terms[terms > 0]))
            neg_sum = float(-np.sum(terms[terms < 0]))
            worst_neg_ratio = max(worst_neg_ratio, neg_sum)
            min_pos_energy = min(min_pos_energy, pos_sum)

        assert max_vertex_err < 1e-10 and max_fourier_err < 1e-10
        set_results[nm] = {
            "n": n,
            "N": N,
            "num_3n_kernels": 3 ** n,
            "max_vertex_err": max_vertex_err,
            "max_fourier_err": max_fourier_err,
            "max_neg_cancellation_mass": round(worst_neg_ratio, 5),
            "min_pos_mass": round(min_pos_energy, 5),
        }

    return {
        "c_vals": [round(x, 8) for x in c_vals],
        "c_cubic_max_err": min_poly_c_err,
        "theta_conjugates": [round(x, 8) for x in thetas],
        "theta_cubic_poly": poly_th,
        "lam_1d_by_j": [[round(float(v), 6) for v in lam_1d[j][:4]] for j in (0, 1, 2)],
        "per_set": set_results,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_linf_peak_and_galois.py — Cycle 17 Targets B & D")
    print("=" * 108)

    c5_sq = bk.get_witness("C5_sq", False)
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])

    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    with open(D6_WITNESS_PATH, "r", encoding="utf-8") as f:
        d6_1109 = sorted({tuple(int(c) for c in w) for w in json.load(f)["words"]})

    # Explicit 7-shift-symmetric independent sets
    shift_3_28 = build_shift_symmetric_set(3, (1, 2, 3))
    shift_4 = build_shift_symmetric_set(4, (1, 2, 3, 1))
    shift_5 = build_shift_symmetric_set(5, (1, 2, 3, 1, 2))
    print(f"  Built 7-shift-symmetric IS: C7^3={len(shift_3_28)}, C7^4={len(shift_4)}, C7^5={len(shift_5)}")

    # 1. F119 L_inf Peak & Renyi Divergences across ALL sets incl 7 | |I| & shift-symmetric
    print("\n--- 1. F119 ||m^n P_Lov(mu_I)||_inf, Renyi D_alpha, & Character Vanishing ---")
    linf_specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("C7_p6_best(1109)", d6_1109, 7),
        ("C7^2_del3(7)", c7_sq[:7], 7),
        ("C7^3_del5(28)", c7_cube[:28], 7),
        ("C7^4_del3(105)", c7_p4[:105], 7),
        ("C7^5_del3(364)", c7_p5[:364], 7),
        (f"C7^3_shift({len(shift_3_28)})", shift_3_28, 7),
        (f"C7^4_shift({len(shift_4)})", shift_4, 7),
        (f"C7^5_shift({len(shift_5)})", shift_5, 7),
    ]
    linf_rows: List[Dict[str, Any]] = []
    for nm, pts, m in linf_specs:
        r = analyze_linf_and_renyi(nm, pts, m)
        linf_rows.append(r)
        print(
            f"  {nm:19s} | N={r['size']:4d}(mod{m}={r['size_mod_m']}) | "
            f"Linf={r['linf_peak']:.4f} (min={r['linf_min']:.4f}) | Dinf/n={r['D_inf_per_n']:.5f} "
            f"D2/n={r['D_2_per_n']:.5f} D8/n={r['D_8_per_n']:.5f} | z_frac={r['zero_frac']:.4f}"
        )

    # 2. Exact 3^n Galois-Conjugate Umbrella Kernels
    print("\n--- 2. Exact 3^n Galois-Conjugate Umbrella Kernels in Q(cos(2pi/7)) ---")
    galois_sets = [
        ("C7_sq(10)", c7_sq),
        ("C7_cube(33)", c7_cube),
        ("C7_p4(108)", c7_p4),
        ("C7^3_del5(28)", c7_cube[:28]),
        ("C7^4_del3(105)", c7_p4[:105]),
        (f"C7^3_shift({len(shift_3_28)})", shift_3_28),
        (f"C7^4_shift({len(shift_4)})", shift_4),
    ]
    galois_res = analyze_3n_galois_kernels(galois_sets)
    print(f"  c_cubic_max_err={galois_res['c_cubic_max_err']:.2e}, theta_cubic={galois_res['theta_cubic_poly']}")
    print(f"  lam_1d(j=0,1,2) [0..3]: {galois_res['lam_1d_by_j']}")
    for nm, gr in galois_res["per_set"].items():
        print(
            f"  {nm:19s} (3^n={gr['num_3n_kernels']:2d}): max_vtx_err={gr['max_vertex_err']:.2e}, "
            f"max_four_err={gr['max_fourier_err']:.2e}, max_neg_cancel={gr['max_neg_cancellation_mass']:.4f}"
        )

    out_path = C7_NEW_MATH / "cycle17" / "coder" / "probe_linf_peak_and_galois_results.json"
    out_path.write_text(
        json.dumps(
            {
                "linf_and_renyi": linf_rows,
                "galois_3n_kernels": galois_res,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
