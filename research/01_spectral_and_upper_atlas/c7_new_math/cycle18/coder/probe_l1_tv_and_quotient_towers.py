#!/usr/bin/env python3
"""
probe_l1_tv_and_quotient_towers.py — Cycle 18 Targets B & D Probe (`@lab-coder`)

1. Multi-point L1/TV & Superlevel Spectra of P_Y = P_Lov^{ox n}(mu_I):
   ||P_Y - U_n||_1, TV, L2_rel, L4_rel, superlevel fractions |{y: m^n P_Y(y) >= tau}|/m^n
   for tau in {0.5, 0.75, 1.0, 1.25} across C5^{2,4,6} and C7_sq..C7_p6_best(1109) + 7||I| sets.
2. k-dim Subgroup Quotients Q_H = C_7^{ox n} / H (k=1,2 on n=3,4 & sampled n=5):
   Orbit-reduced enumeration of k=1 lines and k=2 planes, computing exact alpha(Q_H)*7^k,
   theta(Q_H)*7^k, intra-coset alpha(H), and actual I-projection coset profiles.
3. Non-linear O_K Norm-1 Product Diagnostics on I^c:
   Exact integer norm |N_{K/Q}(Phi_I^{(0)}(x) - 1)| across x not in I (mean log-norm,
   geometric-mean norm, fraction of norm-1 units, norm=7, norm>7) across 11 C7 sets.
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
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
CYCLE15_CODER = C7_NEW_MATH / "cycle15" / "coder"
CYCLE17_CODER = C7_NEW_MATH / "cycle17" / "coder"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")
for _p in (C7_NEW_MATH, CYCLE8_PACK, CYCLE13_CODER, CYCLE15_CODER, CYCLE17_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_linf_peak_and_galois import build_shift_symmetric_set, p_lov_eigs  # noqa: E402
from probe_pge1_and_wc3_spectrum import build_c5_linear_code  # noqa: E402
from probe_subset_haemers_and_blowup import exact_alpha_cpsat  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402


def analyze_l1_tv_superlevel(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    sz, n = pts.shape
    N = m ** n
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)

    ev1 = p_lov_eigs(m)
    ev_n = ev1
    for _ in range(n - 1):
        ev_n = np.multiply.outer(ev_n, ev1)
    P_Y_raw = np.fft.ifftn(f * ev_n).real.ravel() / float(sz)
    assert np.min(P_Y_raw) >= -1e-12
    P_Y = np.maximum(P_Y_raw, 0.0)

    ratio = float(N) * P_Y  # m^n * P_Y(y), mean == 1.0
    l1_dist = float(np.mean(np.abs(ratio - 1.0)))  # == sum |P_Y - 1/N|
    tv_dist = 0.5 * l1_dist
    l2_rel = math.sqrt(float(np.mean((ratio - 1.0) ** 2)))
    l4_rel = float(np.mean((ratio - 1.0) ** 4)) ** 0.25

    sup = {}
    for tau in (0.5, 0.75, 1.0, 1.25):
        sup[f"tau_{tau}"] = round(float(np.mean(ratio >= tau)), 6)

    return {
        "name": name,
        "m": m,
        "n": n,
        "size": sz,
        "L1_dist": round(l1_dist, 6),
        "TV_dist": round(tv_dist, 6),
        "L2_rel": round(l2_rel, 6),
        "L4_rel": round(l4_rel, 6),
        "linf_peak": round(float(np.max(ratio)), 6),
        "sub1_frac": round(float(np.mean(ratio < 1.0 - 1e-12)), 6),
        "superlevel": sup,
    }


def analyze_ok_norm1_products(name: str, pts_seq: Sequence[Sequence[int]]) -> Dict[str, Any]:
    """
    Compute exact Phi_I^{(j)}(x) (j=0,1,2) across ALL x not in I in Z_7^n (n <= 6)
    via fast 7^n FFT convolution with (1 + c_j A_7)^{ox n}, verifying integer norm
    |N_{K/Q}(Phi_I^{(0)}(x) - 1)| >= 1 on I^c and computing product/log-mean stats!
    """
    pts = np.asarray(pts_seq, dtype=np.int64)
    sz, n = pts.shape
    N = 7 ** n
    A7 = bk.adj_cycle(7).astype(float)
    c_vals = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]

    ind = np.zeros((7,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)

    phis = []
    for cj in c_vals:
        lam1 = np.fft.fft((np.eye(7) + cj * A7)[0]).real
        lam_n = lam1
        for _ in range(n - 1):
            lam_n = np.multiply.outer(lam_n, lam1)
        phi_j = np.fft.ifftn(f * lam_n).real.ravel()
        phis.append(phi_j)

    in_I = ind.ravel() > 0.5
    out_mask = ~in_I
    n_out = int(np.sum(out_mask))

    # Cross-check Phi^{(0)}|_I == 1.0
    assert float(np.max(np.abs(phis[0][in_I] - 1.0))) < 1e-10

    # Integer norm |prod_{j=0}^2 (Phi^{(j)}(x) - 1)| on x not in I
    norm_flt = np.abs((phis[0][out_mask] - 1.0) * (phis[1][out_mask] - 1.0) * (phis[2][out_mask] - 1.0))
    norm_int = np.rint(norm_flt).astype(np.int64)
    max_int_err = float(np.max(np.abs(norm_flt - norm_int)))
    assert max_int_err < 1e-7, f"Non-integer norm on {name}: max_err={max_int_err}"

    # Verify all norms >= 1 (if any == 0 on I^c -> flat!)
    min_norm = int(np.min(norm_int))
    max_norm = int(np.max(norm_int))
    mean_log_norm = float(np.mean(np.log(np.maximum(norm_int.astype(float), 1.0))))
    geom_mean_norm = math.exp(mean_log_norm)
    frac_unit_1 = float(np.mean(norm_int == 1))
    frac_7 = float(np.mean(norm_int == 7))
    frac_div7 = float(np.mean((norm_int % 7) == 0))

    return {
        "name": name,
        "n": n,
        "size": sz,
        "n_out": n_out,
        "max_int_err": round(max_int_err, 11),
        "min_norm": min_norm,
        "max_norm": max_norm,
        "mean_log_norm": round(mean_log_norm, 6),
        "geom_mean_norm": round(geom_mean_norm, 5),
        "frac_unit_1": round(frac_unit_1, 6),
        "frac_eq_7": round(frac_7, 6),
        "frac_div_7": round(frac_div7, 6),
    }


def canonical_b_n_line(v: Tuple[int, ...]) -> Tuple[int, ...]:
    """Canonical representative of 1-dim line <v> under B_n = Z_2^n wr S_n."""
    # Map coordinates to min(x, 7-x), sort ascending, and rescale so smallest nonzero == 1 if possible?
    # Note under scalar multiplication c in {1..6} AND sign flip, {+-c} has 3 classes {1,2,3};
    # take min over c in {1,2,3} of sorted(min(c*x%7, 7-c*x%7))!
    best = None
    for c in (1, 2, 3):
        cand = tuple(sorted(min((c * x) % 7, (7 - ((c * x) % 7)) % 7) for x in v))
        if best is None or cand < best:
            best = cand
    assert best is not None
    return best


def quotient_graph_from_basis(n: int, basis_rows: np.ndarray) -> Tuple[np.ndarray, int]:
    """
    Build exact Cayley quotient graph Q_H = C_7^{ox n} / H (where H = rowspace(basis_rows) mod 7)
    AND exact intra-coset independence number alpha(H) inside 0 + H!
    """
    k = basis_rows.shape[0]
    # All elements of H (7^k vectors in Z_7^n)
    coeffs_H = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    H_vecs = (coeffs_H @ basis_rows) % 7  # (7^k, n)

    # Intra-coset adjacency in C_7^{ox n} on H
    diff_H = np.minimum(np.abs(H_vecs[:, None, :] - H_vecs[None, :, :]), 7 - np.abs(H_vecs[:, None, :] - H_vecs[None, :, :]))
    A_H_sub = np.all(diff_H <= 1, axis=2).astype(int)
    np.fill_diagonal(A_H_sub, 0)
    alpha_H, _ = exact_alpha_cpsat(A_H_sub)

    # Quotient space Z_7^n / H: pick pivot columns from RREF of basis_rows!
    B = basis_rows.copy() % 7
    pivs: List[int] = []
    r = 0
    for col in range(n):
        piv = next((i for i in range(r, k) if B[i, col] != 0), -1)
        if piv < 0:
            continue
        B[[r, piv]] = B[[piv, r]]
        inv = pow(int(B[r, col]), 5, 7)
        B[r] = (B[r] * inv) % 7
        for i in range(k):
            if i != r and B[i, col] != 0:
                B[i] = (B[i] - B[i, col] * B[r]) % 7
        pivs.append(col)
        r += 1
    free_cols = [c for c in range(n) if c not in pivs]
    M_Q = 7 ** (n - k)
    reps = np.zeros((M_Q, n), dtype=np.int64)
    reps[:, free_cols] = np.array(list(itertools.product(range(7), repeat=n - k)), dtype=np.int64)

    # Conflict: reps[i] and reps[j] conflict iff there exists h in H with (reps[i]-reps[j]+h) in {-1,0,1}^n
    A_Q = np.zeros((M_Q, M_Q), dtype=int)
    if M_Q <= 343:
        # Use row-0 circulant! Since Q_H is an additive Cayley graph on Z_7^{n-k},
        # row 0 determines the entire adjacency matrix!
        r0 = reps[0]
        bad0 = np.zeros(M_Q, dtype=bool)
        for h in H_vecs:
            d = (r0[None, :] - reps + h[None, :]) % 7
            bad0 |= np.all((d <= 1) | (d == 6), axis=1)
        bad0[0] = False
        # Map free_cols coords to integer index
        pows = np.array([7 ** (len(free_cols) - 1 - j) for j in range(len(free_cols))], dtype=np.int64)
        bad_idx = set(int(z) for z in np.flatnonzero(bad0))
        q_coords = reps[:, free_cols]
        for i in range(M_Q):
            diffs_i = (q_coords - q_coords[i][None, :]) % 7
            idx_i = diffs_i @ pows
            for j in range(M_Q):
                if int(idx_i[j]) in bad_idx:
                    A_Q[i, j] = 1
        np.fill_diagonal(A_Q, 0)
    return A_Q, alpha_H


def analyze_quotient_towers(witnesses: Dict[str, List[Tuple[int, ...]]]) -> Dict[str, Any]:
    """Enumerate B_n-canonical k=1,2 subgroups for n=3,4 and sampled k=1,2 for n=5."""
    out: Dict[str, Any] = {}

    # 1. n=3, k=1: all B_3-canonical 1-dim lines
    lines_3 = {}
    for v in itertools.product(range(7), repeat=3):
        if any(c != 0 for c in v):
            canon = canonical_b_n_line(v)
            if canon not in lines_3:
                lines_3[canon] = v
    n3_k1 = []
    for canon, v in sorted(lines_3.items()):
        AQ, aH = quotient_graph_from_basis(3, np.array([v], dtype=np.int64))
        aQ, _ = exact_alpha_cpsat(AQ)
        thQ = bk.solve_lovasz_sdp_fast(AQ)
        n3_k1.append({
            "line": list(canon),
            "alpha_H": aH,
            "alpha_Q": aQ,
            "alpha_Q_x7": 7 * aQ,
            "theta_Q_x7": round(7.0 * thQ, 5),
        })
    out["n3_k1_orbits"] = n3_k1

    # 2. n=3, k=2: sample/enumerate distinct 2-planes via orthogonal normal line v^perp (57 planes -> 10 B_3-orbits!)
    n3_k2 = []
    for canon, v in sorted(lines_3.items()):
        # Build 2D orthogonal subspace to v mod 7
        nz = next(i for i, c in enumerate(v) if c != 0)
        inv_nz = pow(int(v[nz]), 5, 7)
        basis = []
        for col in range(3):
            if col != nz:
                row = [0, 0, 0]
                row[col] = 1
                row[nz] = (-v[col] * inv_nz) % 7
                basis.append(row)
        AQ, aH = quotient_graph_from_basis(3, np.array(basis, dtype=np.int64))
        aQ, _ = exact_alpha_cpsat(AQ)
        thQ = bk.solve_lovasz_sdp_fast(AQ)
        n3_k2.append({
            "perp_line": list(canon),
            "alpha_H": aH,
            "alpha_Q": aQ,
            "alpha_Q_x49": 49 * aQ,
            "theta_Q_x49": round(49.0 * thQ, 5),
        })
    out["n3_k2_orbits"] = n3_k2

    # 3. n=4, k=1: all B_4-canonical 1-dim lines
    lines_4 = {}
    for v in itertools.product(range(7), repeat=4):
        if any(c != 0 for c in v):
            canon = canonical_b_n_line(v)
            if canon not in lines_4:
                lines_4[canon] = v
    from scipy.optimize import linprog
    coords_3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    pows3 = np.array([49, 7, 1], dtype=np.int64)
    neg_idx3 = ((-coords_3) % 7) @ pows3
    F3 = np.cos(2.0 * math.pi * (coords_3 @ coords_3.T) / 7.0)  # (343, 343)

    n4_k1 = []
    for canon, v in sorted(lines_4.items()):
        AQ, aH = quotient_graph_from_basis(4, np.array([v], dtype=np.int64))
        edge0 = AQ[0] == 1
        sym_pairs = []
        seen_j = {0}
        for j in range(1, 343):
            if j in seen_j or edge0[j]:
                continue
            nj = int(neg_idx3[j])
            seen_j.add(j)
            seen_j.add(nj)
            sym_pairs.append((j, nj))
        if not sym_pairs:
            thQ = 1.0
        else:
            cols = []
            w_obj = []
            for j, nj in sym_pairs:
                if j == nj:
                    cols.append(F3[:, j])
                    w_obj.append(-1.0)
                else:
                    cols.append(F3[:, j] + F3[:, nj])
                    w_obj.append(-2.0)
            A_ub = -np.column_stack(cols)
            b_ub = F3[:, 0]
            lp_res = linprog(c=np.array(w_obj), A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
            assert lp_res.success
            thQ = 1.0 - float(lp_res.fun)
        n4_k1.append({
            "line": list(canon),
            "alpha_H": aH,
            "theta_Q_x7": round(7.0 * thQ, 5),
        })
    out["n4_k1_summary"] = {
        "n_orbits": len(n4_k1),
        "min_theta_Q_x7": min(x["theta_Q_x7"] for x in n4_k1),
        "max_theta_Q_x7": max(x["theta_Q_x7"] for x in n4_k1),
        "n_below_th7_p4": sum(1 for x in n4_k1 if x["theta_Q_x7"] < bk.THETA_C7_EXACT ** 4 - 1e-4),
        "sample_rows": n4_k1[:8] + [x for x in n4_k1 if x["alpha_H"] == 1][:4],
    }

    # 4. Also inspect actual coset occupancies |I cap (x + H)| on C7_cube(33) and C7_p4(108) for key lines!
    coset_proj = {}
    for wname, line in (("C7_cube", (1, 2, 3)), ("C7_cube", (0, 0, 1)), ("C7_p4", (1, 2, 3, 1)), ("C7_p4", (0, 0, 0, 1))):
        pts = np.asarray(witnesses[wname], dtype=np.int64)
        n = pts.shape[1]
        lv = np.array(line, dtype=np.int64)
        piv = next(i for i, c in enumerate(lv) if c != 0)
        # Project out coordinate piv using x - x[piv] * inv * lv
        inv_p = pow(int(lv[piv]), 5, 7)
        proj = (pts - ((pts[:, piv] * inv_p)[:, None] * lv[None, :])) % 7
        other = [i for i in range(n) if i != piv]
        pows_o = np.array([7 ** (len(other) - 1 - j) for j in range(len(other))], dtype=np.int64)
        cnts = np.bincount(proj[:, other] @ pows_o, minlength=7 ** (n - 1))
        coset_proj[f"{wname}_{list(line)}"] = {
            "nonzero_cosets": int(np.sum(cnts > 0)),
            "max_per_coset": int(np.max(cnts)),
            "hist": {str(v): int(np.sum(cnts == v)) for v in sorted(set(int(x) for x in cnts))},
        }
    out["actual_I_coset_projections"] = coset_proj
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_l1_tv_and_quotient_towers.py — Cycle 18 Targets B & D")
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

    shift_3_28 = build_shift_symmetric_set(3, (1, 2, 3))
    shift_4_105 = build_shift_symmetric_set(4, (1, 2, 3, 1))

    # 1. Multi-point L1/TV & superlevel spectra
    print("\n--- 1. Multi-Point L1/TV & Superlevel Spectra of P_Y = P_Lov^{ox n}(mu_I) ---")
    l1_specs = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("C7_p6_best(1109)", d6_1109, 7),
        ("C7^4_shift(105)", shift_4_105, 7),
        ("C7^5_del3(364)", c7_p5[:364], 7),
    ]
    l1_rows: List[Dict[str, Any]] = []
    for nm, pts, m in l1_specs:
        r = analyze_l1_tv_superlevel(nm, pts, m)
        l1_rows.append(r)
        print(
            f"  {nm:19s} | L1={r['L1_dist']:.5f} TV={r['TV_dist']:.5f} L2={r['L2_rel']:.5f} L4={r['L4_rel']:.5f} | "
            f"sub1={r['sub1_frac']:.4f} | sup={r['superlevel']}"
        )

    # 2. Non-linear O_K norm-1 products on I^c
    print("\n--- 2. Non-Linear O_K Norm-1 Product Diagnostics |N_{K/Q}(Phi_I^{(0)}(x) - 1)| ---")
    ok_specs = [
        ("C7_sq(10)", c7_sq),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq)),
        ("C7_cube(33)", c7_cube),
        ("C7_p4(108)", c7_p4),
        ("C7_p5(367)", c7_p5),
        ("C7_p6_best(1109)", d6_1109),
        ("C7^2_del3(7)", c7_sq[:7]),
        ("C7^3_del5(28)", c7_cube[:28]),
        ("C7^4_del3(105)", c7_p4[:105]),
        ("C7^5_del3(364)", c7_p5[:364]),
        ("C7^3_shift(28)", shift_3_28),
        ("C7^4_shift(105)", shift_4_105),
    ]
    ok_rows: List[Dict[str, Any]] = []
    for nm, pts in ok_specs:
        r = analyze_ok_norm1_products(nm, pts)
        ok_rows.append(r)
        print(
            f"  {nm:19s} | norm=[{r['min_norm']},{r['max_norm']:4d}] gmean={r['geom_mean_norm']:.4f} "
            f"mean_ln={r['mean_log_norm']:.4f} | u1={r['frac_unit_1']:.4f} eq7={r['frac_eq_7']:.4f} div7={r['frac_div_7']:.4f}"
        )

    # 3. k-dim subgroup quotients Q_H = C_7^{ox n} / H
    print("\n--- 3. k-Dim Subgroup Quotients Q_H = C_7^{ox n}/H (n=3,4) & Coset Projections ---")
    qt_res = analyze_quotient_towers({"C7_cube": c7_cube, "C7_p4": c7_p4})
    print(f"  n=3 k=1 ({len(qt_res['n3_k1_orbits'])} orbits): alpha_Q*7 range={[x['alpha_Q_x7'] for x in qt_res['n3_k1_orbits']]}, theta_Q*7={[x['theta_Q_x7'] for x in qt_res['n3_k1_orbits']]}")
    print(f"  n=3 k=2 ({len(qt_res['n3_k2_orbits'])} orbits): alpha_Q*49={[x['alpha_Q_x49'] for x in qt_res['n3_k2_orbits']]}, theta_Q*49={[x['theta_Q_x49'] for x in qt_res['n3_k2_orbits']]}")
    print(f"  n=4 k=1 summary: {qt_res['n4_k1_summary']}")
    print(f"  Actual I coset projections: {qt_res['actual_I_coset_projections']}")

    out_path = C7_NEW_MATH / "cycle18" / "coder" / "probe_l1_tv_and_quotient_towers_results.json"
    out_path.write_text(
        json.dumps(
            {
                "l1_tv_superlevel": l1_rows,
                "ok_norm1_products": ok_rows,
                "quotient_towers": qt_res,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
