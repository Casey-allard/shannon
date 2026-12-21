#!/usr/bin/env python3
"""Independent verification and Fourier-flattening analysis for r2_p4_w11 (d=7 M=3686).

Verifies all saved M=3686 witnesses (baseline + pure feasible 1/2-swap SA + isolated
(4,2) fiber shift/symmetry + chained feasible 1/2-swap SA) via:
  1. Exact cardinality M=3686, coordinate bounds [0..6], uniqueness.
  2. Exact 0-conflict check via separable 7-D box convolution (all 3^7-1 = 2186 offsets)
     plus explicit 2186-offset np.roll verification on the champion witnesses.
  3. Exact float64 7-D FFT (Parseval residual, max|xhat|/M, L4, E(I)/M^3, canonical
     b=0..7 shell shares where b = #{j : chi_j in {3,4}}, heavy b=1 counts & GF(7) ranks
     at thresholds 0.15..0.50).
  4. Structural diagnostics: (x5,x6) occupied cell count, distinct d=5 projection count
     and overlap with baseline, coordinate marginals & max 3-coset slab share.
"""

from __future__ import annotations

import itertools
import json
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
BASELINE_PATH = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"
D = 7
Q = 7
N = Q**D  # 823543
EXPECTED_M = 3686


def gf7_rank(rows: np.ndarray) -> int:
    if len(rows) == 0:
        return 0
    A = np.array(rows, dtype=np.int64) % 7
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def check_conflicts_conv(pts: np.ndarray, grid: np.ndarray) -> tuple[int, int, int]:
    """Return (directed_conflicts, deg1_movable_cells, deg2_cells) via exact separable 3^7 conv."""
    deg = grid.astype(np.int32)
    for ax in range(D):
        deg = deg + np.roll(deg, 1, axis=ax) + np.roll(deg, -1, axis=ax)
    pt_degs = deg[tuple(pts.T)]
    dir_conf = int(np.sum(pt_degs - 1))
    non_i = grid == 0
    deg0 = int(np.sum(non_i & (deg == 0)))
    deg1 = int(np.sum(non_i & (deg == 1)))
    deg2 = int(np.sum(non_i & (deg == 2)))
    assert deg0 == 0 or dir_conf == 0, "Unexpected deg0 check"
    return dir_conf, deg1, deg2


def check_conflicts_direct_shifts(grid: np.ndarray) -> int:
    """Second independent conflict check: explicit sum over all 3^7 - 1 = 2186 nonzero shifts."""
    conflicts = 0
    axes = tuple(range(D))
    for s in itertools.product((-1, 0, 1), repeat=D):
        if any(s):
            conflicts += int(np.sum(grid & np.roll(grid, s, axis=axes)))
    return conflicts


def build_b34_flat() -> np.ndarray:
    coords = np.arange(N, dtype=np.int64)
    b = np.zeros(N, dtype=np.int8)
    tmp = coords
    for _ in range(D):
        dig = tmp % 7
        b += ((dig == 3) | (dig == 4)).astype(np.int8)
        tmp //= 7
    return b


def unflatten_chi(flat_idx: int) -> list[int]:
    out = [0] * D
    tmp = int(flat_idx)
    for j in range(D - 1, -1, -1):
        out[j] = tmp % 7
        tmp //= 7
    return out


def analyze_witness(
    label: str,
    path: Path,
    b34_flat: np.ndarray,
    base_d5: set[tuple[int, ...]] | None,
    direct_shift_check: bool = False,
) -> dict:
    pts = np.loadtxt(path, dtype=np.int64)
    assert pts.shape == (EXPECTED_M, D), f"{label}: bad shape {pts.shape}"
    assert int(pts.min()) >= 0 and int(pts.max()) <= 6, f"{label}: coords out of range"
    assert len(np.unique(pts, axis=0)) == EXPECTED_M, f"{label}: duplicate points"

    grid = np.zeros((Q,) * D, dtype=np.uint8)
    grid[tuple(pts.T)] = 1
    assert int(grid.sum()) == EXPECTED_M

    dir_conf, deg1, deg2 = check_conflicts_conv(pts, grid)
    assert dir_conf == 0, f"{label}: FAILED conv conflict check ({dir_conf})"
    shift_conf = check_conflicts_direct_shifts(grid) if direct_shift_check else None
    if shift_conf is not None:
        assert shift_conf == 0, f"{label}: FAILED direct shift conflict check ({shift_conf})"

    xh = np.fft.fftn(grid.astype(np.float64))
    power = np.abs(xh) ** 2
    parseval_tot = float(power.sum())
    parseval_exp = float(EXPECTED_M * N)
    parseval_rel_err = abs(parseval_tot - parseval_exp) / parseval_exp
    assert parseval_rel_err < 1e-10, f"{label}: Parseval err {parseval_rel_err}"

    p_flat = power.ravel()
    dc = float(p_flat[0])
    assert abs(dc - EXPECTED_M**2) < 1e-6
    non_dc_pow = parseval_tot - dc

    norm_mags = np.sqrt(p_flat) / float(EXPECTED_M)
    norm_mags[0] = 0.0
    max_idx = int(np.argmax(norm_mags))
    max_nodc = float(norm_mags[max_idx])
    max_chi = unflatten_chi(max_idx)
    max_chi_b = int(b34_flat[max_idx])

    l4_nondc = float(np.sum(norm_mags**4))
    add_energy = float(np.sum(p_flat**2) / N)
    e_over_m3 = add_energy / float(EXPECTED_M**3)

    # Slice chi5=(chi0..chi4, 0, 0) max
    mags_7d = norm_mags.reshape((Q,) * D)
    sl_chi5 = mags_7d[:, :, :, :, :, 0, 0]
    max_chi5_00 = float(sl_chi5.max())

    # (0,0,0,0,0,chi5,chi6) max
    sl_chi2 = mags_7d[0, 0, 0, 0, 0, :, :]
    max_00000_chi2 = float(sl_chi2.max())

    shares = {}
    for k in range(D + 1):
        mask = b34_flat == k
        if k == 0:
            mask = mask.copy()
            mask[0] = False
        shares[f"b{k}_pct"] = round(100.0 * float(p_flat[mask].sum()) / non_dc_pow, 4)

    b1_mask = b34_flat == 1
    b1_indices = np.where(b1_mask)[0]
    b1_mags = norm_mags[b1_indices]
    max_b1_pos = int(np.argmax(b1_mags))
    max_b1 = float(b1_mags[max_b1_pos])
    max_b1_chi = unflatten_chi(int(b1_indices[max_b1_pos]))

    heavy = {}
    for thr in (0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50):
        sel_flat = b1_indices[b1_mags >= thr]
        vecs = np.array([unflatten_chi(i) for i in sel_flat], dtype=np.int64) if len(sel_flat) else np.zeros((0, D), dtype=np.int64)
        heavy[f"{thr:.2f}"] = {"count": int(len(sel_flat)), "rank": gf7_rank(vecs)}

    # Structural diagnostics
    occ_56 = len({(int(p[5]), int(p[6])) for p in pts})
    d5_set = {(int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])) for p in pts}
    d5_ov = len(d5_set & base_d5) if base_d5 is not None else len(d5_set)

    slab_pcts = []
    for j in range(D):
        marg = np.bincount(pts[:, j], minlength=7)
        best3 = max(int(marg[c] + marg[(c + 1) % 7] + marg[(c + 2) % 7]) for c in range(7))
        slab_pcts.append(round(100.0 * best3 / EXPECTED_M, 2))

    # Difference-table check on the witness? Fast exact via IFFT(|xh|^2) / N
    r_diff = np.round(np.real(np.fft.ifftn(power))).astype(np.int64)
    assert int(r_diff.ravel()[0]) == EXPECTED_M
    assert int(r_diff.sum()) == EXPECTED_M**2
    e_check = int(np.sum(r_diff**2))
    assert abs(e_check - add_energy) < 1e-1, f"energy mismatch {e_check} vs {add_energy}"

    return {
        "label": label,
        "file": str(path.relative_to(REPO_ROOT)) if path.is_relative_to(REPO_ROOT) else path.name,
        "M": EXPECTED_M,
        "directed_conflicts_conv": dir_conf,
        "directed_conflicts_direct_2186": shift_conf,
        "parseval_rel_err": parseval_rel_err,
        "deg1_movable_cells": deg1,
        "deg2_blocker_cells": deg2,
        "max_nodc": round(max_nodc, 8),
        "max_chi": max_chi,
        "max_chi_b": max_chi_b,
        "max_b1": round(max_b1, 8),
        "max_b1_chi": max_b1_chi,
        "max_chi5_00": round(max_chi5_00, 8),
        "max_00000_chi2": round(max_00000_chi2, 8),
        "l4_nondc": round(l4_nondc, 8),
        "add_energy_exact": e_check,
        "E_over_M3": round(e_over_m3, 8),
        "b_shares_pct": shares,
        "b1_to_b3_pct": round(shares["b1_pct"] + shares["b2_pct"] + shares["b3_pct"], 4),
        "heavy_b1": heavy,
        "occupied_x5x6_cells_of_49": occ_56,
        "distinct_d5_projections": len(d5_set),
        "d5_overlap_with_baseline": d5_ov,
        "max_3coset_slab_pct_by_coord": slab_pcts,
        "max_3coset_slab_pct": max(slab_pcts),
    }


def main() -> None:
    b34_flat = build_b34_flat()
    base_pts = np.loadtxt(BASELINE_PATH, dtype=np.int64)
    base_d5 = {(int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])) for p in base_pts}

    candidates = [
        ("baseline_3686", BASELINE_PATH, False),
        ("feas_balanced_45s", HERE / "w_feas_balanced.txt", False),
        ("feas_l4_45s", HERE / "w_feas_l4.txt", False),
        ("feas_b1_cont", HERE / "w_feas_b1_cont.txt", False),
        ("feas_max_cont", HERE / "w_feas_max_cont.txt", True),
        ("fiber42_rotated_neg_revA", HERE / "w_42_rotated.txt", False),
        ("fiber42_shiftA_50055", HERE / "w_42_shiftA.txt", False),
        ("fiber42_bestmax_1M", HERE / "w_42_bestmax.txt", False),
        ("fiber42_shiftA_sa1", HERE / "w_42shift_sa.txt", False),
        ("fiber42_shiftA_sa2", HERE / "w_42shift_sa2.txt", False),
        ("fiber42_shiftA_sa3", HERE / "w_42shift_sa3.txt", False),
        ("fiber42_shiftA_sa4", HERE / "w_42shift_sa4.txt", True),
        ("fiber42_rotated_sa1", HERE / "w_42rot_sa.txt", False),
        ("fiber42_rotated_sa2", HERE / "w_42rot_sa2.txt", True),
    ]

    results = []
    for label, path, direct_chk in candidates:
        if not path.exists():
            continue
        res = analyze_witness(label, path, b34_flat, base_d5, direct_shift_check=direct_chk)
        results.append(res)
        print(
            f"{label:26s} | max={res['max_nodc']:.6f} | L4={res['l4_nondc']:.6f} "
            f"| h25={res['heavy_b1']['0.25']['count']:2d}(rk{res['heavy_b1']['0.25']['rank']}) "
            f"| h35={res['heavy_b1']['0.35']['count']:2d}(rk{res['heavy_b1']['0.35']['rank']}) "
            f"| h40={res['heavy_b1']['0.40']['count']:2d}(rk{res['heavy_b1']['0.40']['rank']}) "
            f"| h50={res['heavy_b1']['0.50']['count']:2d}(rk{res['heavy_b1']['0.50']['rank']}) "
            f"| x56={res['occupied_x5x6_cells_of_49']:2d}/49 | d5={res['distinct_d5_projections']} "
            f"| slab={res['max_3coset_slab_pct']:.2f}% | conf=0"
        )

    # Parseval trivial floor for M=3686 in Z_7^7
    s2_nondc = N / EXPECTED_M - 1.0
    l4_cs_floor = (s2_nondc**2) / (N - 1)
    max_cs_floor = float(np.sqrt(s2_nondc / (N - 1)))

    # Pick champions
    best_max_row = min(results, key=lambda r: r["max_nodc"])
    best_l4_row = min(results, key=lambda r: r["l4_nondc"])
    best_h25_row = min(results, key=lambda r: (r["heavy_b1"]["0.25"]["rank"], r["heavy_b1"]["0.25"]["count"], r["max_nodc"]))

    # Also summarize the 359-fiber rigidity audit
    payload = {
        "agent": "r2_p4_w11",
        "pod": "pod4_witness",
        "task": "d=7 M>=3686 Fourier-flattening 1-swap/2-swap SA and isolated-fiber flatness push",
        "environment": {
            "python": "3.15",
            "numpy": np.__version__,
            "d": D,
            "q": Q,
            "N": N,
            "M": EXPECTED_M,
            "parseval_sum_nondc_sq": round(s2_nondc, 8),
            "trivial_cs_l4_floor": round(l4_cs_floor, 8),
            "trivial_cs_max_floor": round(max_cs_floor, 8),
        },
        "summary": {
            "baseline_max_nodc": results[0]["max_nodc"],
            "baseline_l4": results[0]["l4_nondc"],
            "baseline_heavy25": results[0]["heavy_b1"]["0.25"],
            "baseline_heavy50": results[0]["heavy_b1"]["0.50"],
            "best_max_label": best_max_row["label"],
            "best_max_nodc": best_max_row["max_nodc"],
            "best_max_chi": best_max_row["max_chi"],
            "best_l4_label": best_l4_row["label"],
            "best_l4": best_l4_row["l4_nondc"],
            "best_h25_label": best_h25_row["label"],
            "best_h25": best_h25_row["heavy_b1"]["0.25"],
        },
        "fiber_structure_and_rigidity": {
            "baseline_occupied_x5x6_cells": 21,
            "baseline_isolated_367_fiber": [4, 2],
            "baseline_359_fibers_count": 7,
            "baseline_347_fibers_B": [[4, 0], [6, 1]],
            "baseline_small_fibers_8_count": 9,
            "baseline_small_fibers_20_count": 2,
            "all_7_missing_8pt_sets_identical": True,
            "exact_sym_shift_scan_A_20x16807_per_359_fiber": 1,
            "exact_sym_shift_scan_B_20x16807_per_359_fiber": 0,
            "exact_sym_shift_scan_A_80x16807_on_04": 1,
            "exact_fiber42_scan_1008420_best_max_chi5_00": 0.447796,
            "exact_fiber42_scan_1008420_best_max_spec": "('A', neg=True, rev=False, rot=0, shift=(6,0,4,2,6))",
        },
        "witnesses": results,
    }

    out_path = HERE / "output.json"
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
