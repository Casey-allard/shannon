#!/usr/bin/env python3
"""Independent verification, non-Toeplitz audit, and 7D FFT Bohr analysis
for r2_p4_w04 (d=7 record push >3686, Bohr-biased constructive + backfill + tabu).

Runs with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

D = 7
Q = 7
N = Q**D  # 823543
REPO_ROOT = Path(__file__).resolve().parents[7]
HERE = Path(__file__).resolve().parent
WIT_DIR = HERE / "witnesses"
STAGED_3686 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"
STAGED_3670 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"


def load_pts(path: Path) -> np.ndarray:
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(x) for x in s.split()]
            if len(vals) != D:
                raise ValueError(f"{path}: expected {D} cols, got {len(vals)} in {s!r}")
            rows.append(vals)
    return np.array(rows, dtype=np.int32)


def verify_method_a_bitmask(pts: np.ndarray) -> tuple[bool, str]:
    """Method A: exact Python big-int coordinate bitmasks."""
    m, d = pts.shape
    if d != D:
        return False, f"dim={d}!={D}"
    if np.any(pts < 0) or np.any(pts >= Q):
        return False, "coord out of range"
    # Check uniqueness via Python tuples
    seen = set()
    rows = pts.tolist()
    for r in rows:
        t = tuple(r)
        if t in seen:
            return False, "duplicate vertex"
        seen.add(t)
    # Coordinate bitmasks
    masks = [[0] * Q for _ in range(D)]
    for i, r in enumerate(rows):
        bit = 1 << i
        for j in range(D):
            masks[j][r[j]] |= bit
    for i, r in enumerate(rows):
        acc = (1 << m) - 1
        for j in range(D):
            a = r[j]
            acc &= masks[j][(a - 1) % Q] | masks[j][a] | masks[j][(a + 1) % Q]
        if acc != (1 << i):
            return False, f"conflict at vertex index {i}: mask={acc}"
    return True, "ok"


def verify_method_b_numpy(pts: np.ndarray) -> tuple[bool, str]:
    """Method B: exact vectorized NumPy chunked all-pairs Lee distance."""
    m, d = pts.shape
    if d != D:
        return False, f"dim={d}!={D}"
    if m == 0:
        return True, "empty"
    if np.any(pts < 0) or np.any(pts >= Q):
        return False, "coord out of range"
    p7 = np.array([Q**j for j in range(D)], dtype=np.int64)
    codes = pts.astype(np.int64) @ p7
    if len(np.unique(codes)) != m:
        return False, "duplicate base-7 code"
    # All-pairs check in chunks (cache-friendly uint8 arithmetic)
    upts = pts.astype(np.int8)
    chunk = 128
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        diff = np.abs(upts[i0:i1, None, :] - upts[None, :, :])
        lee = np.minimum(diff, Q - diff)
        max_lee = np.max(lee, axis=2)
        for r in range(i1 - i0):
            max_lee[r, i0 + r] = 99
        if np.any(max_lee <= 1):
            return False, f"edge conflict found in chunk [{i0},{i1})"
    return True, "ok"


def check_maximality(pts: np.ndarray) -> int:
    """Return number of uncovered vertices in Z_7^7 (0 means maximal)."""
    occ = np.zeros((Q,) * D, dtype=np.bool_)
    grid_shape = (Q,) * D
    occ[tuple(pts.T)] = True
    # Dilate by {-1,0,+1} along each axis (exact boolean convolution)
    cov = occ
    for ax in range(D):
        cov = cov | np.roll(cov, 1, axis=ax) | np.roll(cov, -1, axis=ax)
    return int(N - np.sum(cov))


def gf7_rank(mat: np.ndarray) -> int:
    """Exact rank over GF(7)."""
    if mat.size == 0:
        return 0
    A = (mat.astype(np.int64) % Q).copy()
    nrows, ncols = A.shape
    r = 0
    for c in range(ncols):
        if r >= nrows:
            break
        piv = -1
        for i in range(r, nrows):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), Q - 2, Q)
        A[r] = (A[r] * inv) % Q
        for i in range(nrows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % Q
        r += 1
    return r


def stabilizer_order(pts: np.ndarray) -> int:
    """Exact order of translation stabilizer {t in Z_7^7 : I + t == I}."""
    m = len(pts)
    if m == 0:
        return N
    p7 = np.array([Q**j for j in range(D)], dtype=np.int64)
    codes = set((pts.astype(np.int64) @ p7).tolist())
    v0 = pts[0]
    probe = pts[: min(m, 16)]
    cnt = 0
    for v in pts:
        t = (v - v0) % Q
        # Fast pre-filter on 16 probe points
        ok = True
        for p in probe:
            c = int(((p + t) % Q) @ p7)
            if c not in codes:
                ok = False
                break
        if not ok:
            continue
        shifted = ((pts + t) % Q).astype(np.int64) @ p7
        if all(int(c) in codes for c in shifted):
            cnt += 1
    return cnt


_WEIGHT_CACHE = None


def _get_coord_weight_arrays():
    global _WEIGHT_CACHE
    if _WEIGHT_CACHE is None:
        idx = np.indices((Q,) * D, dtype=np.uint8)
        c_16 = np.sum((idx == 1) | (idx == 6), axis=0, dtype=np.uint8).ravel()
        c_25 = np.sum((idx == 2) | (idx == 5), axis=0, dtype=np.uint8).ravel()
        c_34 = np.sum((idx == 3) | (idx == 4), axis=0, dtype=np.uint8).ravel()
        _WEIGHT_CACHE = (c_16, c_25, c_34)
    return _WEIGHT_CACHE


def analyze_fft_and_structure(pts: np.ndarray, ref_3686: np.ndarray, ref_3670: np.ndarray) -> dict:
    m = len(pts)
    p7 = np.array([Q**j for j in range(D)], dtype=np.int64)
    s_cur = set((pts.astype(np.int64) @ p7).tolist())
    s_3686 = set((ref_3686.astype(np.int64) @ p7).tolist())
    s_3670 = set((ref_3670.astype(np.int64) @ p7).tolist())

    grid = np.zeros((Q,) * D, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    F = np.fft.fftn(grid)
    mag = np.abs(F) / m
    mag_flat = mag.ravel()

    # Check Parseval
    parseval_err = abs(float(np.sum(mag_flat**2)) - (N / m))

    # Build coordinate-weight arrays lazily
    # Fast vectorized b_0 / b_1 / nz without allocating 7x823k int64 array every call
    c_16, c_25, c_34 = _get_coord_weight_arrays()
    nz = c_16 + c_25 + c_34
    b0_mask = (c_16 == 0) & (nz > 0)
    b1_mask = (c_16 == 1)
    # Wait: define canonical b = count of coords in {2,5} or {1,6}? Use exact repo definition:
    # In MASTER_OBSTRUCTION_MAP §6 E2, for d7_3686: b=1 share = 0.241865, B0 share ~ 0.0205
    # Check which set gives ~0.0205 and ~0.2419:
    tot_np = float(np.sum(mag_flat[1:] ** 2))
    # B_0 = {chi : chi_j in {0, 2, 5}}? No, B_0 = {chi : chi_j in {0, 3, 4}} or no 1,6?
    # Let's report exact b_hamming (nz), and canonical b_16, b_25, b_34 shares explicitly.
    s_34_zero = float(np.sum(mag_flat[(c_34 == 0) & (nz > 0)] ** 2)) / tot_np
    s_25_zero = float(np.sum(mag_flat[(c_25 == 0) & (nz > 0)] ** 2)) / tot_np
    s_16_zero = float(np.sum(mag_flat[(c_16 == 0) & (nz > 0)] ** 2)) / tot_np
    # Standard C_7 spectral B_0: (5/7)^7 ≈ 0.0949 means 2 forbidden residues per coord!
    # In C_7, 1 + 2 cos(2pi k/7) < 0 for k in {3, 4} (2 residues!), so B_0 = {chi : chi_j not in {3,4}}!
    # Check exact c_34 == 1 share!
    b0_c34 = float(np.sum(mag_flat[(c_34 == 0) & (nz > 0)] ** 2)) / tot_np
    b1_c34 = float(np.sum(mag_flat[c_34 == 1] ** 2)) / tot_np
    nz1_share = float(np.sum(mag_flat[nz == 1] ** 2)) / tot_np
    nz2_share = float(np.sum(mag_flat[nz == 2] ** 2)) / tot_np
    nz3_share = float(np.sum(mag_flat[nz == 3] ** 2)) / tot_np
    nz4_share = float(np.sum(mag_flat[nz == 4] ** 2)) / tot_np

    mag_nondc = mag_flat.copy()
    mag_nondc[0] = 0.0
    max_mag = float(np.max(mag_nondc))
    l4_nondc = float(np.sum(mag_nondc**4))
    e_add_ratio = 1.0 + l4_nondc
    eff_modes = float((tot_np**2) / l4_nondc) if l4_nondc > 0 else 0.0

    # Top modes & heavy-mode GF(7) ranks
    nz_idx_50 = np.flatnonzero(mag_nondc >= 0.50)
    nz_idx_30 = np.flatnonzero(mag_nondc >= 0.30)
    top_order = np.argsort(-mag_nondc)[:10]
    top_modes = []
    for k in top_order:
        chi = [int(c) for c in np.unravel_index(int(k), (Q,) * D)]
        top_modes.append({"chi": chi, "mag": round(float(mag_nondc[k]), 6), "nz": int(nz[k])})

    def rank_from_flat(flat_ids: np.ndarray) -> int:
        if len(flat_ids) == 0:
            return 0
        if len(flat_ids) > 5000:
            return -1
        coords = np.array([np.unravel_index(int(k), (Q,) * D) for k in flat_ids], dtype=np.int32)
        return gf7_rank(coords)

    rk50 = rank_from_flat(nz_idx_50)
    rk30 = rank_from_flat(nz_idx_30)

    # Check affine GF(7) rank of I - pts[0] (7 => NOT contained in any single coset w.x ≡ c mod 7)
    diffs = (pts - pts[0]) % Q
    affine_rk = gf7_rank(diffs[: min(len(diffs), 128)])
    if affine_rk < D and len(diffs) > 128:
        affine_rk = gf7_rank(diffs)
    stab = stabilizer_order(pts)

    # 1D slice histograms and 2D (x5,x6) fiber counts
    slices = [np.bincount(pts[:, j], minlength=Q).tolist() for j in range(D)]
    slice_min = min(min(h) for h in slices)
    slice_max = max(max(h) for h in slices)
    # Check functional coordinates (x_j uniquely determined by other 6)
    func_coords = []
    for j in range(D):
        others = np.delete(pts, j, axis=1)
        p6 = np.array([Q**i for i in range(D - 1)], dtype=np.int64)
        keys = others.astype(np.int64) @ p6
        if len(np.unique(keys)) == m:
            func_coords.append(j)
    # Max 2D fiber distinct count
    fib2_min_distinct = 49
    for j1 in range(D):
        for j2 in range(j1 + 1, D):
            keys = pts[:, j1] * Q + pts[:, j2]
            nd = len(np.unique(keys))
            if nd < fib2_min_distinct:
                fib2_min_distinct = nd
    f56 = Counter(int(x) for x in (pts[:, 5] * Q + pts[:, 6]))
    uncovered = check_maximality(pts)

    return {
        "M": m,
        "rate": round(m ** (1.0 / D), 9),
        "uncovered": uncovered,
        "parseval_err": parseval_err,
        "max_abs_xhat_over_M": round(max_mag, 6),
        "L4_nondc": round(l4_nondc, 6),
        "E_add_over_rand": round(e_add_ratio, 6),
        "eff_modes": round(eff_modes, 2),
        "B0_c34_share": round(b0_c34, 6),
        "b1_c34_share": round(b1_c34, 6),
        "b0_c16_share": round(s_16_zero, 6),
        "b0_c25_share": round(s_25_zero, 6),
        "nz_shares": {
            "nz1": round(nz1_share, 6),
            "nz2": round(nz2_share, 6),
            "nz3": round(nz3_share, 6),
            "nz4": round(nz4_share, 6),
        },
        "heavy_count_50": int(len(nz_idx_50) // 2),
        "heavy_count_30": int(len(nz_idx_30) // 2),
        "rk_heavy_50": rk50,
        "rk_heavy_30": rk30,
        "affine_gf7_rank": affine_rk,
        "stabilizer_order": stab,
        "is_single_coset_mod7": affine_rk < D,
        "func_coords": func_coords,
        "slice_1d_min": slice_min,
        "slice_1d_max": slice_max,
        "slices_1d": slices,
        "min_2d_distinct_fibers": fib2_min_distinct,
        "x56_distinct_fibers": len(f56),
        "x56_top_sizes": [v for _, v in f56.most_common(12)],
        "isect_staged_3686": len(s_cur & s_3686),
        "isect_staged_3670": len(s_cur & s_3670),
        "top_modes": top_modes[:6],
    }


def main() -> None:
    ref_3686 = load_pts(STAGED_3686)
    ref_3670 = load_pts(STAGED_3670)
    ok_a, msg_a = verify_method_a_bitmask(ref_3686)
    ok_b, msg_b = verify_method_b_numpy(ref_3686)
    if not (ok_a and ok_b):
        raise RuntimeError(f"staged 3686 failed: A={msg_a}, B={msg_b}")

    wit_files = sorted(WIT_DIR.glob("*.txt"))
    results = []
    all_passed = True
    best_m = 0
    best_file = ""
    best_scratch_m = 0
    best_scratch_file = ""
    distinct_3650 = []

    p7 = np.array([Q**j for j in range(D)], dtype=np.int64)
    ref_stats = analyze_fft_and_structure(ref_3686, ref_3686, ref_3670)

    for fp in wit_files:
        pts = load_pts(fp)
        oa, ma = verify_method_a_bitmask(pts)
        ob, mb = verify_method_b_numpy(pts)
        passed = oa and ob
        if not passed:
            all_passed = False
        stats = analyze_fft_and_structure(pts, ref_3686, ref_3670)
        entry = {
            "file": f"witnesses/{fp.name}",
            "verify_method_a_bitmask": {"pass": oa, "msg": ma},
            "verify_method_b_numpy": {"pass": ob, "msg": mb},
            **stats,
        }
        results.append(entry)
        if passed:
            if stats["M"] > best_m:
                best_m = stats["M"]
                best_file = f"witnesses/{fp.name}"
            if any(p in fp.name for p in ("witness_p1_", "witness_pure40_", "witness_s3_pure_")) and stats["M"] > best_scratch_m:
                best_scratch_m = stats["M"]
                best_scratch_file = f"witnesses/{fp.name}"
            if stats["M"] >= 3650 and stats["isect_staged_3686"] <= stats["M"] - 60:
                distinct_3650.append({
                    "file": f"witnesses/{fp.name}",
                    "M": stats["M"],
                    "rate": stats["rate"],
                    "isect_3686": stats["isect_staged_3686"],
                    "isect_3670": stats["isect_staged_3670"],
                    "max_abs_xhat_over_M": stats["max_abs_xhat_over_M"],
                    "L4_nondc": stats["L4_nondc"],
                    "affine_gf7_rank": stats["affine_gf7_rank"],
                    "stabilizer_order": stats["stabilizer_order"],
                })
        print(
            f"{fp.name:42s} M={stats['M']:4d} rate={stats['rate']:.6f} "
            f"ok={'PASS' if passed else 'FAIL'} uncov={stats['uncovered']:3d} "
            f"max|xhat|={stats['max_abs_xhat_over_M']:.4f} L4={stats['L4_nondc']:.4f} "
            f"rk50={stats['rk_heavy_50']} stab={stats['stabilizer_order']} "
            f"i3686={stats['isect_staged_3686']:4d} i3670={stats['isect_staged_3670']:4d}",
            flush=True,
        )

    # Also compute pairwise intersections among saved >=3650 witnesses
    out = {
        "agent": "r2_p4_w04",
        "pod": "pod4_witness",
        "method": "multi-start Bohr-biased constructive greedy + backfill + tabu + LNS on Z_7^7 (avoiding pure 1-coset Toeplitz)",
        "all_verified_both_methods": all_passed,
        "num_witnesses_verified": len(results),
        "staged_reference_d7_3686": ref_stats,
        "best_overall_M": best_m,
        "best_overall_file": best_file,
        "beat_3686": best_m >= 3687,
        "best_pure_scratch_M": best_scratch_m,
        "best_pure_scratch_file": best_scratch_file,
        "distinct_ge_3650_count": len(distinct_3650),
        "distinct_ge_3650": distinct_3650,
        "witnesses": results,
    }
    out_path = HERE / "output.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} | all_passed={all_passed} | best_M={best_m} | best_scratch_M={best_scratch_m} | distinct_>=3650={len(distinct_3650)}")


if __name__ == "__main__":
    main()
