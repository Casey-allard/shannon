#!/usr/bin/env python3
"""Independent verification and exact Z_7^8 FFT Fourier/chirality profiler for p4_w14.

Usage:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[5]
Q = 7
D = 8
N4 = Q ** 4  # 2401
N8 = Q ** 8  # 5,764,801

BENCHMARKS_D8 = {
    "Pow8Lower_lean_12119": 12119,
    "product_33x367_12111": 12111,
    "product_108x108_11664": 11664,
    "product_10x1109_11090": 11090,
    "product_3x3686_11058": 11058,
    "block_33x33x10_10890": 10890,
    "archived_H49_10633": 10633,
    "chiral_r2_d8_10290": 10290,
}


def load_txt_code(path: Path) -> np.ndarray:
    rows = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                rows.append([int(x) for x in s.split()])
    return np.array(rows, dtype=np.int8)


def build_adj4() -> np.ndarray:
    coords = np.zeros((N4, 4), dtype=np.int8)
    idx = np.arange(N4, dtype=np.int32)
    tmp = idx.copy()
    for k in range(3, -1, -1):
        coords[:, k] = tmp % Q
        tmp //= Q
    pow4 = np.array([343, 49, 7, 1], dtype=np.int32)
    offs = np.array(
        [[d0, d1, d2, d3]
         for d0 in (-1, 0, 1)
         for d1 in (-1, 0, 1)
         for d2 in (-1, 0, 1)
         for d3 in (-1, 0, 1)],
        dtype=np.int16,
    )
    # (N4, 81, 4) -> (N4, 81)
    adj4 = ((coords[:, None, :] + offs[None, :, :]) % Q) @ pow4
    return adj4.astype(np.int32)


def verify_independent_and_maximal(V: np.ndarray) -> dict:
    M, d = V.shape
    assert d == D, f"Expected d={D}, got {d}"
    assert np.all((V >= 0) & (V < Q)), "Coordinates out of range 0..6"
    pow4 = np.array([343, 49, 7, 1], dtype=np.int64)
    hi = (V[:, :4].astype(np.int64) @ pow4).astype(np.int32)
    lo = (V[:, 4:].astype(np.int64) @ pow4).astype(np.int32)
    flat = hi.astype(np.int64) * N4 + lo.astype(np.int64)
    dups = M - int(np.unique(flat).size)

    adj4 = build_adj4()
    # Mark closed neighborhood counts using uint16 on (2401, 2401)
    deg = np.zeros((N4, N4), dtype=np.uint16)
    for k in range(M):
        ah = adj4[hi[k]]
        al = adj4[lo[k]]
        deg[ah[:, None], al[None, :]] += 1
    bad_deg = int(np.sum(deg[hi, lo] != 1))
    uncovered = int(np.sum(deg == 0))
    return {
        "size": int(M),
        "root": float(M ** (1.0 / D)),
        "duplicates": dups,
        "vertices_with_conflict": bad_deg,
        "uncovered_of_5764801": uncovered,
        "is_independent": (dups == 0 and bad_deg == 0),
        "is_maximal": (uncovered == 0),
    }


def check_non_product(V: np.ndarray) -> dict:
    M, d = V.shape
    pow_d = 7 ** np.arange(d, dtype=np.int64)
    nontrivial_product_splits = []
    # Check all 2^(d-1) - 1 nontrivial bipartitions (fix bit 0 in side A)
    min_excess_ratio = float("inf")
    best_split = None
    for mask in range(1, (1 << (d - 1))):
        # Ensure at least one coord in B; test bits 0..d-2 against coords 1..d-1
        cols_a = [0] + [j for j in range(1, d) if (mask >> (j - 1)) & 1]
        cols_b = [j for j in range(1, d) if not ((mask >> (j - 1)) & 1)]
        if not cols_b:
            continue
        pa = (V[:, cols_a].astype(np.int64) @ pow_d[: len(cols_a)])
        pb = (V[:, cols_b].astype(np.int64) @ pow_d[: len(cols_b)])
        na = int(np.unique(pa).size)
        nb = int(np.unique(pb).size)
        prod = na * nb
        if prod == M:
            nontrivial_product_splits.append({"A": cols_a, "B": cols_b, "nA": na, "nB": nb})
        ratio = prod / M
        if ratio < min_excess_ratio:
            min_excess_ratio = ratio
            best_split = {"A": cols_a, "B": cols_b, "nA": na, "nB": nb, "prod_over_M": round(ratio, 4)}
    return {
        "is_product": len(nontrivial_product_splits) > 0,
        "num_product_splits": len(nontrivial_product_splits),
        "product_splits": nontrivial_product_splits,
        "closest_to_product_split": best_split,
    }


def gf7_rank(rows: list[tuple[int, ...]], d: int) -> int:
    A = [[int(x) % Q for x in r] for r in rows]
    rank = 0
    for col in range(d):
        piv = None
        for r in range(rank, len(A)):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, Q)
        A[rank] = [(x * inv) % Q for x in A[rank]]
        for r in range(len(A)):
            if r != rank and A[r][col] != 0:
                f = A[r][col]
                A[r] = [(A[r][c] - f * A[rank][c]) % Q for c in range(d)]
        rank += 1
    return rank


def fourier_and_chirality_profile(V: np.ndarray, label: str) -> dict:
    M, d = V.shape
    N = Q ** d
    pows = Q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    idx = (V.astype(np.int64) @ pows)

    grid = np.zeros((Q,) * d, dtype=np.float64)
    grid.ravel()[idx] = 1.0

    # Exact FFT
    raw_F = np.fft.fftn(grid)
    F = raw_F / M
    absF2 = (F.real * F.real + F.imag * F.imag)
    absF = np.sqrt(absF2)

    # Parseval sanity check
    parseval_sum = float(np.sum(absF2))
    parseval_expected = N / M
    parseval_err = abs(parseval_sum - parseval_expected)

    # Exact spectral adjacency check: sum_chi lambda(chi) |raw_F(chi)|^2 / N == 2|E| == 0
    lam1 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / Q) for k in range(Q)], dtype=np.float64)
    lam_nd = lam1.copy()
    for _ in range(d - 1):
        lam_nd = np.multiply.outer(lam_nd, lam1)
    # Closed-neighborhood quadratic form = sum_{x,y in S} 1[x in N[y]] = M (since independent!)
    closed_nb_quad = float(np.sum(lam_nd * (raw_F.real**2 + raw_F.imag**2)) / N)

    # Exact additive energy & chirality via FFT!
    # r_{S-S}(t) = ifftn(|raw_F|^2); r_{S+S}(t) = ifftn(raw_F^2)
    add_diff = np.fft.ifftn(raw_F.real**2 + raw_F.imag**2).real
    add_diff_round = np.rint(add_diff).astype(np.int64)
    add_energy = int(np.sum(add_diff_round * add_diff_round))
    add_energy_m4_over_n = (M ** 4) / N
    add_energy_random_full = (M ** 2) + (M ** 2) * ((M - 1) ** 2) / N
    add_energy_ratio = float(add_energy / add_energy_m4_over_n)
    add_energy_ratio_full = float(add_energy / add_energy_random_full)
    add_energy_over_m3 = float(add_energy / (M ** 3))
    # Check max non-zero translational overlap |S cap (t + S)|
    diff_nz = add_diff_round.copy()
    diff_nz.ravel()[0] = -1
    max_shift_overlap = int(np.max(diff_nz))
    # Verify independent-set edge check in difference table (all {-1,0,1}^d \ {0} == 0)
    adj_diff_sum = int(np.sum(add_diff_round[tuple(np.ix_(*[[0, 1, 6]] * d))])) - M

    add_sum = np.fft.ifftn(raw_F * raw_F).real
    add_sum_round = np.rint(add_sum).astype(np.int64)
    cap_neg_zero = int(add_sum_round.ravel()[0])
    max_chiral_overlap = int(np.max(add_sum_round))
    min_chiral_overlap = int(np.min(add_sum_round))
    max_chiral_idx = np.unravel_index(int(np.argmax(add_sum_round)), (Q,) * d)
    mean_chiral = float(np.mean(add_sum_round))

    # b34 = #{j : chi_j in {3, 4}}, b25 = #{j : chi_j in {2, 5}}, hw = #{j : chi_j != 0}
    total_non_dc = parseval_sum - 1.0
    b34 = np.zeros((Q,) * d, dtype=np.int8)
    b25 = np.zeros((Q,) * d, dtype=np.int8)
    hw = np.zeros((Q,) * d, dtype=np.int8)
    for axis in range(d):
        shape = [1] * d
        shape[axis] = Q
        arr = np.arange(Q, dtype=np.int8).reshape(shape)
        b34 += ((arr == 3) | (arr == 4)).astype(np.int8)
        b25 += ((arr == 2) | (arr == 5)).astype(np.int8)
        hw += (arr != 0).astype(np.int8)

    b34_shares = {}
    hw_shares = {}
    for k in range(d + 1):
        val = float(np.sum(absF2[b34 == k]))
        if k == 0:
            val -= 1.0  # exclude DC
        b34_shares[f"b{k}"] = round(val / total_non_dc, 6)
    for k in range(1, d + 1):
        hw_shares[f"hw{k}"] = round(float(np.sum(absF2[hw == k])) / total_non_dc, 6)

    # 1D+2D Fourier bleed (effMult and maxF/M matching REPORT_TRACK2_LB.md)
    mask12 = (hw >= 1) & (hw <= 2)
    eff_mult_12 = float(1.0 + np.sum(absF2[mask12]))
    max_f12 = float(np.max(absF[mask12]))

    # Sign-weighted b34 parity energy
    b_even_mass = float(np.sum(absF2[(b34 % 2 == 0) & (hw > 0)]) / total_non_dc)
    b_odd_mass = float(np.sum(absF2[b34 % 2 == 1]) / total_non_dc)

    # Top modes across all frequencies & top pure-b1 modes
    flat_abs = absF.ravel().copy()
    flat_abs[0] = -1.0
    top_idx = np.argpartition(flat_abs, -20)[-20:]
    top_idx = top_idx[np.argsort(flat_abs[top_idx])[::-1]]
    top_modes = []
    seen = set()
    for t in top_idx:
        coord = tuple(int(c) for c in np.unravel_index(int(t), (Q,) * d))
        neg = tuple((-c) % Q for c in coord)
        canon = min(coord, neg)
        if canon in seen:
            continue
        seen.add(canon)
        vals = (V.astype(np.int64) @ np.array(canon, dtype=np.int64)) % Q
        hist = [int(np.sum(vals == r)) for r in range(Q)]
        max3 = max(hist[r] + hist[(r + 1) % Q] + hist[(r + 2) % Q] for r in range(Q))
        max4 = max(sum(hist[(r + s) % Q] for s in range(4)) for r in range(Q))
        bal = [c - Q if c > 3 else c for c in canon]
        top_modes.append({
            "chi": list(canon),
            "chi_bal": bal,
            "abs_F": round(float(absF[canon]), 6),
            "b34": int(b34[canon]),
            "b25": int(b25[canon]),
            "hw": int(hw[canon]),
            "hist": hist,
            "max3_frac": round(max3 / M, 4),
            "max4_frac": round(max4 / M, 4),
        })
        if len(top_modes) >= 10:
            break

    # Pure-b1 modes (b34 == 1, b25 == 0)
    b1_pure_mask = (b34 == 1) & (b25 == 0)
    b1_pure_max = float(np.max(absF[b1_pure_mask]))
    heavy_040 = [tuple(int(x) for x in r) for r in np.argwhere((absF > 0.40) & (hw > 0))]
    heavy_030 = [tuple(int(x) for x in r) for r in np.argwhere((absF > 0.30) & (hw > 0))]
    heavy_020 = [tuple(int(x) for x in r) for r in np.argwhere((absF > 0.20) & (hw > 0))]
    b1_pure_030 = [tuple(int(x) for x in r) for r in np.argwhere(b1_pure_mask & (absF > 0.30))]
    b1_pure_020 = [tuple(int(x) for x in r) for r in np.argwhere(b1_pure_mask & (absF > 0.20))]
    b1_pure_015 = [tuple(int(x) for x in r) for r in np.argwhere(b1_pure_mask & (absF > 0.15))]

    b1_pure_top = []
    b1_vals = absF[b1_pure_mask]
    b1_coords = np.argwhere(b1_pure_mask)
    order = np.argsort(b1_vals)[::-1]
    seen_b1 = set()
    for oi in order:
        coord = tuple(int(c) for c in b1_coords[oi])
        neg = tuple((-c) % Q for c in coord)
        canon = min(coord, neg)
        if canon in seen_b1:
            continue
        seen_b1.add(canon)
        b1_pure_top.append({
            "chi": list(canon),
            "chi_bal": [c - Q if c > 3 else c for c in canon],
            "abs_F": round(float(absF[canon]), 6),
        })
        if len(b1_pure_top) >= 10:
            break

    # Coordinate-0..d-1 slice counts
    slice_counts = [[int(np.sum(V[:, c] == r)) for r in range(Q)] for c in range(d)]

    # Exact L^4 norm (excluding DC)
    l4_non_dc = float(np.sum(absF2 * absF2) - 1.0)

    # Free memory promptly
    del raw_F, F, absF2, absF, add_diff, add_diff_round, add_sum, add_sum_round, grid

    return {
        "label": label,
        "M": int(M),
        "d": int(d),
        "root": round(float(M ** (1.0 / d)), 8),
        "parseval_error": parseval_err,
        "closed_nb_quad_form": round(closed_nb_quad, 6),
        "diff_table_edge_sum": adj_diff_sum,
        "non_dc_parseval_sum": round(total_non_dc, 6),
        "b34_parseval_shares": b34_shares,
        "b_even_mass": round(b_even_mass, 6),
        "b_odd_mass": round(b_odd_mass, 6),
        "hw_parseval_shares": hw_shares,
        "eff_mult_12": round(eff_mult_12, 6),
        "max_f_12": round(max_f12, 6),
        "l4_non_dc": round(l4_non_dc, 6),
        "additive_energy": add_energy,
        "additive_energy_over_m3": round(add_energy_over_m3, 6),
        "additive_energy_over_m4_n": round(add_energy_ratio, 4),
        "additive_energy_over_random_full": round(add_energy_ratio_full, 4),
        "max_nonzero_shift_overlap": max_shift_overlap,
        "chirality": {
            "cap_neg_S_t0": cap_neg_zero,
            "cap_neg_S_frac": round(cap_neg_zero / M, 6),
            "max_cap_t_minus_S": max_chiral_overlap,
            "max_cap_t_minus_S_frac": round(max_chiral_overlap / M, 6),
            "max_chiral_shift_t": [int(x) for x in max_chiral_idx],
            "min_cap_t_minus_S": min_chiral_overlap,
            "mean_cap_t_minus_S": round(mean_chiral, 4),
            "is_strictly_chiral_at_0": (cap_neg_zero == 0),
        },
        "heavy_mode_ranks": {
            "max_abs_F_non_dc": top_modes[0]["abs_F"] if top_modes else 0.0,
            "max_b1_pure": round(b1_pure_max, 6),
            "cnt_gt_040": len(heavy_040),
            "rank_gt_040": gf7_rank(heavy_040, d),
            "cnt_gt_030": len(heavy_030),
            "rank_gt_030": gf7_rank(heavy_030, d),
            "cnt_gt_020": len(heavy_020),
            "rank_gt_020": gf7_rank(heavy_020, d),
            "b1_pure_cnt_gt_030": len(b1_pure_030),
            "b1_pure_rank_gt_030": gf7_rank(b1_pure_030, d),
            "b1_pure_cnt_gt_020": len(b1_pure_020),
            "b1_pure_rank_gt_020": gf7_rank(b1_pure_020, d),
            "b1_pure_cnt_gt_015": len(b1_pure_015),
            "b1_pure_rank_gt_015": gf7_rank(b1_pure_015, d),
        },
        "top_modes": top_modes,
        "top_b1_pure_modes": b1_pure_top,
        "slice_counts": slice_counts,
    }


def main() -> int:
    wit_path = HERE / "witness_d8_bohr.txt"
    if not wit_path.is_file():
        print(json.dumps({"error": f"missing {wit_path}"}))
        return 2

    builder_res_path = HERE / "builder_results.json"
    builder_res = json.loads(builder_res_path.read_text(encoding="utf-8")) if builder_res_path.is_file() else {}
    builder_v2_path = HERE / "builder_v2_results.json"
    builder_v2 = json.loads(builder_v2_path.read_text(encoding="utf-8")) if builder_v2_path.is_file() else {}

    V = load_txt_code(wit_path)
    ver = verify_independent_and_maximal(V)
    np_check = check_non_product(V)
    winner_label = builder_v2.get("winner") or builder_res.get("winner") or "witness_d8_bohr"
    prof = fourier_and_chirality_profile(V, winner_label)

    # Also profile best pure-circulant witness if saved separately
    extra_profiles = {}
    circ_path = HERE / "witness_d8_circ_bohr.txt"
    if circ_path.is_file():
        Vc = load_txt_code(circ_path)
        extra_profiles["best_circulant_bohr"] = {
            "verification": verify_independent_and_maximal(Vc),
            "non_product": check_non_product(Vc),
            "profile": fourier_and_chirality_profile(Vc, "best_circulant_bohr"),
        }

    # Also compare directly against archived witness_chiral_d8.txt (M=10290)
    chiral_d8_path = REPO_ROOT / "research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/witness_chiral_d8.txt"
    if chiral_d8_path.is_file():
        Vch = load_txt_code(chiral_d8_path)
        extra_profiles["ref_witness_chiral_d8_10290"] = {
            "verification": verify_independent_and_maximal(Vch),
            "non_product": check_non_product(Vch),
            "profile": fourier_and_chirality_profile(Vch, "ref_witness_chiral_d8_10290"),
        }

    M = ver["size"]
    gaps = {name: {"benchmark_M": bM, "diff": M - bM, "ratio": round(M / bM, 6)}
            for name, bM in BENCHMARKS_D8.items()}

    out = {
        "agent": "p4_w14",
        "pod": "pod4_witness",
        "builder_v1_summary": builder_res,
        "builder_v2_summary": builder_v2,
        "primary_witness": {
            "file": wit_path.name,
            "verification": ver,
            "non_product": np_check,
            "benchmark_comparison": gaps,
            "fourier_and_chirality": prof,
        },
        "extra_comparisons": extra_profiles,
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "primary_M": M,
        "primary_root": ver["root"],
        "is_independent": ver["is_independent"],
        "is_maximal": ver["is_maximal"],
        "is_product": np_check["is_product"],
        "gap_vs_12119": M - 12119,
        "ratio_vs_12119": round(M / 12119, 6),
        "b1_share": prof["b34_parseval_shares"].get("b1"),
        "max_abs_F": prof["heavy_mode_ranks"]["max_abs_F_non_dc"],
        "max_b1_pure": prof["heavy_mode_ranks"]["max_b1_pure"],
        "additive_energy_over_m4_n": prof["additive_energy_over_m4_n"],
        "additive_energy_over_m3": prof["additive_energy_over_m3"],
        "cap_neg_S_t0": prof["chirality"]["cap_neg_S_t0"],
        "max_cap_t_minus_S": prof["chirality"]["max_cap_t_minus_S"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
