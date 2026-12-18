#!/usr/bin/env python3
"""
probe_local_pockets_and_entropic_dual.py — Cycle 19 `@lab-coder` Probe 2 (Targets B & D)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Localized Bounded-Degree Exterior Pockets (`m(x) = |N(x) cap I|`) across:
   - C5 family controls: C5_sq(5), C5^4_lin25(25), C5^6_lin125(125),
   - C7 family: C7_sq(10), C7_cube(33), C7_p4(108), C7_p5(367), C7_p6_best(1109),
     C7^4_shift(105), C7^5_del3(364).
   Computes exact integer double-counting checksum sum_{I^c} m(x) = |I|(3^n - 1),
   shell fractions |S_m|/|I^c| (m=0, 1, 2, <=4, <=n), Galois conjugate potentials
   Phi_I^{(0,1,2)}(x), exact integers (e1,e2,e3) in Z^3, |e3|=1 unit fractions,
   bounded-|Phi^{(1)}| pocket densities, and shell decomposition of F172 exterior Gram
   G_11 = sum_{I^c} (Phi_I^{(1)})^2 / |I| and odd-{3,4} negative mass.
2. Exact Convex Sawin-Tao Support Functional rho_supp(Phi) Catalog:
   - Simplicial degree supports Phi_{d,k,D} in [d]^3, [d]^4 (d=5, 7) vs EG bound,
   - Z_7-DFT 37/49 (unweighted C7 closed-clique 3-tensor), 35/49 (weighted [0.555,0,0]),
     49/343 zero-sum triples, pruned DFT pockets, and Lovasz-basis C5/C7 3-tensors,
   - Cross-supports & sub-theta_7 (< 3.317667) target thresholds in [d]^3, [d]^4.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITEBYTECODE"] = "1"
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
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE12_SIFT = ROOT / "cycle12" / "sift"
CYCLE17_CODER = ROOT / "cycle17" / "coder"
CYCLE19_CODER = ROOT / "cycle19" / "coder"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")
OUT_JSON = CYCLE19_CODER / "probe_local_pockets_and_entropic_dual_results.json"

for _p in (ROOT, CYCLE12_SIFT, CYCLE17_CODER, CYCLE19_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_linf_peak_and_galois import build_shift_symmetric_set  # noqa: E402
from probe_slicetensor_and_blowup_m2 import (  # noqa: E402
    build_bases_for_graph,
    closed_clique_masks,
    eg_bound,
    solve_rho_supp,
)
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Exact Degree-Shell m(x) = |N(x) cap I| & F172 Pocket Decomposition
# ---------------------------------------------------------------------------

def analyze_local_pockets(name: str, pts_seq: Sequence[Tuple[int, ...]], m_base: int) -> Dict[str, Any]:
    """
    Partition I^c by local degree m(x) = |N(x) cap I| via exact FFT convolution,
    compute Galois conjugate potentials Phi_I^{(j)}, exact integers (e1,e2,e3) on C7,
    and F172 exterior Gram / odd-{3,4} negative mass across degree pockets.
    """
    W = np.array(pts_seq, dtype=int)
    sz, n = W.shape
    N = m_base ** n
    M = N - sz

    ind = np.zeros([m_base] * n, dtype=np.float64)
    ind[tuple(W.T)] = 1.0
    f = np.fft.fftn(ind)
    out_mask = ind < 0.5

    # Exact m(x) = |N(x) cap I| on I^c via closed-neighborhood FFT convolution
    cnb_1d = np.zeros(m_base, dtype=np.float64)
    cnb_1d[0] = 1.0
    cnb_1d[1] = 1.0
    cnb_1d[-1] = 1.0
    ev_cnb_1d = np.fft.fft(cnb_1d).real
    ev_cnb = ev_cnb_1d
    for _ in range(n - 1):
        ev_cnb = np.multiply.outer(ev_cnb, ev_cnb_1d)
    deg_float = np.fft.ifftn(f * ev_cnb).real[out_mask]
    m_out = np.round(deg_float).astype(np.int64)
    assert float(np.max(np.abs(deg_float - m_out))) < 1e-8
    assert int(np.sum(m_out)) == sz * (3 ** n - 1), "Double counting checksum failed"

    # Galois conjugate umbrella matrices M_j = I + c_j A_{m_base}
    A_m = bk.adj_cycle(m_base).astype(np.float64)
    if m_base == 5:
        c_vals = [1.0 / (2.0 * math.cos(math.pi / 5.0)), 1.0 / (2.0 * math.cos(3.0 * math.pi / 5.0))]
    else:
        c_vals = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]

    lam_1d = [np.fft.fft((np.eye(m_base) + cj * A_m)[0]).real for cj in c_vals]
    phis_out: List[np.ndarray] = []
    ev1_n = None
    for j in range(len(c_vals)):
        ev_n = lam_1d[j]
        for _ in range(n - 1):
            ev_n = np.multiply.outer(ev_n, lam_1d[j])
        if j == 1:
            ev1_n = ev_n
        phi_full = np.fft.ifftn(f * ev_n).real
        assert float(np.max(np.abs(phi_full[tuple(W.T)] - 1.0))) < 1e-8
        phis_out.append(phi_full[out_mask])

    # F172 odd-{3,4} negative mass on j=1 (global Fourier spectrum)
    assert ev1_n is not None
    terms_j1 = (np.abs(f) ** 2 * ev1_n) / float(N * sz)
    neg_mass_j1 = float(-np.sum(terms_j1[terms_j1 < 0.0]))
    g11_tot = float(np.sum(phis_out[1] ** 2)) / float(sz)

    # Elementary symmetric integers on Delta_j = Phi^{(j)} - 1
    deltas = [ph - 1.0 for ph in phis_out]
    if m_base == 7:
        e1 = deltas[0] + deltas[1] + deltas[2]
        e2 = deltas[0] * deltas[1] + deltas[1] * deltas[2] + deltas[2] * deltas[0]
        e3 = deltas[0] * deltas[1] * deltas[2]
        e1_i = np.round(e1).astype(np.int64)
        e2_i = np.round(e2).astype(np.int64)
        e3_i = np.round(e3).astype(np.int64)
        max_e_err = max(
            float(np.max(np.abs(e1 - e1_i))),
            float(np.max(np.abs(e2 - e2_i))),
            float(np.max(np.abs(e3 - e3_i))),
        )
        assert max_e_err < 1e-8
    else:
        e1 = deltas[0] + deltas[1]
        e2 = deltas[0] * deltas[1]
        e1_i = np.round(e1).astype(np.int64)
        e2_i = np.round(e2).astype(np.int64)
        e3_i = np.zeros_like(e1_i)
        max_e_err = max(float(np.max(np.abs(e1 - e1_i))), float(np.max(np.abs(e2 - e2_i))))
        assert max_e_err < 1e-8

    # Degree shell stats & bounded-Phi^{(1)} pockets
    pockets: Dict[str, Any] = {}
    pocket_masks = {
        "m=0": m_out == 0,
        "m=1": m_out == 1,
        "m=2": m_out == 2,
        "m<=2": m_out <= 2,
        "m<=4": m_out <= 4,
        "m<=n": m_out <= n,
        "|Phi1|<=5": np.abs(phis_out[1]) <= 5.0,
        "|Phi1|<=10": np.abs(phis_out[1]) <= 10.0,
        "all_Ic": np.ones(M, dtype=bool),
    }
    for pname, mask in pocket_masks.items():
        cnt = int(np.sum(mask))
        if cnt == 0:
            pockets[pname] = {"count": 0, "frac_Ic": 0.0, "frac_V": 0.0}
            continue
        rec: Dict[str, Any] = {
            "count": cnt,
            "frac_Ic": round(float(cnt) / float(M), 6),
            "frac_V": round(float(cnt) / float(N), 6),
            "mean_m": round(float(np.mean(m_out[mask])), 4),
            "mean_phi0": round(float(np.mean(phis_out[0][mask])), 5),
            "mean_abs_phi1": round(float(np.mean(np.abs(phis_out[1][mask]))), 5),
            "max_abs_phi1": round(float(np.max(np.abs(phis_out[1][mask]))), 4),
            "g11_share": round(float(np.sum(phis_out[1][mask] ** 2)) / max(1e-12, float(sz) * g11_tot), 6),
            "mean_e1": round(float(np.mean(e1_i[mask])), 4),
            "mean_e2": round(float(np.mean(e2_i[mask])), 4),
        }
        if m_base == 7:
            rec["mean_e3"] = round(float(np.mean(e3_i[mask])), 4)
            rec["frac_unit_e3"] = round(float(np.mean(np.abs(e3_i[mask]) == 1)), 5)
            rec["mean_phi2"] = round(float(np.mean(phis_out[2][mask])), 5)
        pockets[pname] = rec

    return {
        "name": name,
        "m_base": int(m_base),
        "n": int(n),
        "size": int(sz),
        "M_ext": int(M),
        "min_m": int(np.min(m_out)),
        "median_m": float(np.median(m_out)),
        "max_m": int(np.max(m_out)),
        "mean_m": round(float(np.mean(m_out)), 5),
        "g11_tot": round(g11_tot, 5),
        "neg_mass_j1": round(neg_mass_j1, 5),
        "max_e_err": float(max_e_err),
        "pockets": pockets,
    }


# ---------------------------------------------------------------------------
# 2. Convex Sawin-Tao Support Functional Catalog
# ---------------------------------------------------------------------------

def build_c7_dft_37_49_support() -> Tuple[np.ndarray, np.ndarray]:
    """
    Construct the exact Z_7-DFT 37/49 support of unweighted closed-clique C7 3-tensor,
    and 35/49 support of weighted [0.555, 0, 0] C7 3-tensor (Cycle 7).
    """
    A7 = bk.adj_cycle(7)
    _, diag_idx, valid_off_idx, _ = closed_clique_masks(A7, 3)
    tuples = np.array(list(product(range(7), repeat=3)), dtype=np.int64)

    # Unweighted indicator on all closed cliques
    T_unw = np.zeros((7, 7, 7), dtype=np.float64)
    for idx in np.concatenate([diag_idx, valid_off_idx]):
        x, y, z = tuples[idx]
        T_unw[x, y, z] = 1.0
    T_unw_hat = np.fft.fftn(T_unw) / (7.0 ** 1.5)
    supp_37 = np.argwhere(np.abs(T_unw_hat) > 1e-9)

    # Weighted closed-clique 3-tensor with w = 0.555 on {0,0,1} type edges (from Cycle 7)
    T_w = np.zeros((7, 7, 7), dtype=np.float64)
    for idx in diag_idx:
        x, y, z = tuples[idx]
        T_w[x, y, z] = 1.0
    for idx in valid_off_idx:
        x, y, z = tuples[idx]
        T_w[x, y, z] = 0.555
    T_w_hat = np.fft.fftn(T_w) / (7.0 ** 1.5)
    supp_35 = np.argwhere(np.abs(T_w_hat) > 1e-9)
    return supp_37, supp_35


def run_sawin_tao_catalog() -> Dict[str, Any]:
    """Evaluate exact rho_supp(Phi) across simplicial, DFT, and structured supports."""
    rows: List[Dict[str, Any]] = []

    # 2A. Simplicial degree supports in [d]^k
    simplicial_specs = [
        (5, 3, [2, 3, 4, 5, 6]),
        (5, 4, [3, 4, 5, 6, 7, 8]),
        (7, 3, [3, 4, 5, 6, 7, 8, 9]),
        (7, 4, [3, 4, 5, 6, 7, 8, 9, 10, 12]),
    ]
    for d, k, degs in simplicial_specs:
        tuples = np.array(list(product(range(d), repeat=k)), dtype=np.int64)
        sums = np.sum(tuples, axis=1)
        for D in degs:
            phi = tuples[sums <= D]
            st = solve_rho_supp(phi, k, d)
            eg = eg_bound(d, k, D)
            rows.append({
                "family": f"simplicial_d{d}_k{k}_D{D}",
                "d": int(d),
                "k": int(k),
                "D": int(D),
                "M": st["M"],
                "rho_supp": round(st["rho_supp"], 6),
                "dual_ub": round(st["dual_ub"], 6),
                "eg_formula": round(eg, 6),
                "below_theta7": bool(st["dual_ub"] < 3.317667),
            })

    # 2B. Z_7-DFT supports (49/343 zero-sum, 37/49 unweighted, 35/49 weighted, plus corner cuts)
    supp_37, supp_35 = build_c7_dft_37_49_support()
    supp_49 = np.array([(a, b, (-a - b) % 7) for a in range(7) for b in range(7)], dtype=np.int64)
    # Remove high-frequency triples a,b,c in {3,4} or weight > threshold to probe geometric gap
    rows_dft: List[Tuple[str, np.ndarray, int, int]] = [
        ("Z7_DFT_49_zerosum", supp_49, 3, 7),
        ("Z7_DFT_37_unw_clique", supp_37, 3, 7),
        ("Z7_DFT_35_w0555_clique", supp_35, 3, 7),
        ("Z7_DFT_37_drop34", supp_37[np.sum((supp_37 == 3) | (supp_37 == 4), axis=1) <= 1], 3, 7),
        ("Z7_DFT_37_band012", supp_37[np.all(np.isin(supp_37, [0, 1, 2, 5, 6]), axis=1)], 3, 7),
    ]
    # Test cross-supports in [d]^3 and [d]^4 (slice union vs non-slice cross)
    for d in (4, 5, 6, 7):
        # Corner cross in [d]^3: a+b+c <= d-1 or max(a,b,c) <= 1
        t3 = np.array(list(product(range(d), repeat=3)), dtype=np.int64)
        rows_dft.append((f"tri_sum_le_{d-1}_d{d}_k3", t3[np.sum(t3, axis=1) <= d - 1], 3, d))
        # Balanced slice-free diagonal band in [d]^3: #{j : a_j >= d//2} <= 1
        rows_dft.append((f"atmost1_high_d{d}_k3", t3[np.sum(t3 >= (d // 2), axis=1) <= 1], 3, d))

    for nm, phi, k, d in rows_dft:
        st = solve_rho_supp(phi, k, d)
        rows.append({
            "family": nm,
            "d": int(d),
            "k": int(k),
            "M": st["M"],
            "rho_supp": round(st["rho_supp"], 6),
            "dual_ub": round(st["dual_ub"], 6),
            "below_theta7": bool(st["dual_ub"] < 3.317667),
        })

    # 2C. Lovasz-basis & DFT unweighted closed-clique 3-tensors on C5 and C7
    std = bk.build_standard_graphs()
    for gname, A_g in [("C5", std["C5"]), ("C7", std["C7"])]:
        m = A_g.shape[0]
        bases = build_bases_for_graph(A_g)
        tuples, diag_idx, valid_off_idx, _ = closed_clique_masks(A_g, 3)
        T0 = np.zeros(m ** 3, dtype=np.float64)
        T0[diag_idx] = 1.0
        T0[valid_off_idx] = 1.0
        for bname, U_b in bases.items():
            U_inv = np.conj(U_b).T
            K3 = np.kron(np.kron(U_inv, U_inv), U_inv)
            coeffs = K3 @ T0
            phi = tuples[np.abs(coeffs) > 1e-8]
            st = solve_rho_supp(phi, 3, m)
            rows.append({
                "family": f"{gname}_clq3_{bname}",
                "d": int(m),
                "k": 3,
                "M": st["M"],
                "rho_supp": round(st["rho_supp"], 6),
                "dual_ub": round(st["dual_ub"], 6),
                "below_theta7": bool(st["dual_ub"] < 3.317667),
            })

    return {"catalog": rows}


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_local_pockets_and_entropic_dual.py — Cycle 19 Probe 2 (Targets B & D)")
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
    shift_4_105 = build_shift_symmetric_set(4, (1, 2, 3, 1))

    specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("C7_p6_best(1109)", d6_1109, 7),
        ("C7^4_shift(105)", shift_4_105, 7),
        ("C7^5_del3(364)", c7_p5[:364], 7),
    ]

    print("\n--- 1. Degree-Shell m(x) = |N(x) cap I| & Local Pocket F172 / (e1,e2,e3) Decomposition ---")
    pocket_rows: List[Dict[str, Any]] = []
    for nm, pts, mb in specs:
        r = analyze_local_pockets(nm, pts, mb)
        pocket_rows.append(r)
        p1 = r["pockets"]["m=1"]
        p2 = r["pockets"]["m<=2"]
        pn = r["pockets"]["m<=n"]
        pb = r["pockets"]["|Phi1|<=5"]
        print(
            f"  {nm:18s} | m in [{r['min_m']},{r['max_m']:3d}] mean={r['mean_m']:6.2f} | "
            f"m=1:{p1['frac_Ic']:.4f} m<=2:{p2['frac_Ic']:.4f} m<=n:{pn['frac_Ic']:.4f} | "
            f"|Phi1|<=5:{pb['frac_Ic']:.4f} (g11_sh={pb.get('g11_share', 0.0):.4f}) | neg_j1={r['neg_mass_j1']:.3f}"
        )

    print("\n--- 2. Sawin-Tao Support Functional rho_supp(Phi) Convex Minimax Catalog ---")
    st_res = run_sawin_tao_catalog()
    for row in st_res["catalog"]:
        tag = "<3.318!" if row["below_theta7"] else ""
        eg_s = f" EG={row['eg_formula']:.6f}" if "eg_formula" in row else ""
        print(
            f"  {row['family']:26s} (d={row['d']},k={row['k']},M={row['M']:4d}) | "
            f"rho={row['rho_supp']:.6f} ub={row['dual_ub']:.6f}{eg_s} {tag}"
        )

    out = {
        "local_pockets": pocket_rows,
        "sawin_tao_catalog": st_res["catalog"],
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} cleanly in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
