#!/usr/bin/env python3
r"""
Independent zero-shared-code exact verifier and invariant profiler for the
five staged C_7^{boxplus d} record independent sets (d=4..7: M=108, 367, 1109, 3670, 3686).

Role: p4_w20 (pod4_witness)
Dependencies: Python stdlib + numpy only (zero imports from repo code).

Verifies by three independent methods where practical:
  Method A: Direct vectorized pairwise check across all unordered pairs {u, v}
            (and pure-Python coord-0-bucketed check for complete zero-numpy backup).
  Method B: Exact integer 7^d cube-packing convolution y = 1_{0,1}^d * 1_I via shift-add.
  Method C: Pure-Python bytearray(7^d) cube-packing occupancy check (zero numpy).

Computes exact invariants:
  - size |I|, duplicates, range validity, SHA-256 provenance
  - conflicts (exact integer, 3-method agreement)
  - |I|^{1/d} (50-digit Decimal + float, vs. Lovasz theta(C_7) and floor(theta^d))
  - hole count |U| = |Z_7^d \ (I + {0,1}^d)| and exact fraction |U|/7^d
  - y = 1_{0,1}^d * 1_I exact histogram, min, max, exact rational mean, exact variance & std
  - exact linear subspace translation stabilizer Stab_{F_7^d}(I) = {t in F_7^d : t + I = I}
    (size, F_7-dim, RREF basis, coset count, affine span dim)
  - exact coordinate degree distributions:
      (a) per-coordinate residue slice counts n_{j,c} (c=0..6), min/max/ratio/empties
      (b) per-coordinate 1D-fiber occupancy counts (0,1,2,3 vertices per line)
      (c) Hamming-weight distribution of vertices in I
      (d) pairwise Hamming distance d_H(u,v) and separation count sep(u,v) distributions
      (e) vertex degree distributions in d_H=1 graph and tight sep=1 graph
      (f) per-coordinate pairwise diff class counts ({0}, {1,6}, {2,5}, {3,4})
      (g) internal C_7^{boxplus d} degree distribution (must be all 0)
  - numerical float64 DFT diagnostic (Parseval shell shares, max non-DC mode, E2 check)
"""

from __future__ import annotations

import decimal
import fractions
import hashlib
import json
import math
import pathlib
import sys
import time
from collections import Counter

import numpy as np

decimal.getcontext().prec = 60

REPO_ROOT = pathlib.Path(
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
)

OUT_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round1/pod4_witness/p4_w20"
)

STAGED_RECORDS = [
    {
        "label": "d4_108",
        "expected_d": 4,
        "expected_size": 108,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    },
    {
        "label": "d5_367",
        "expected_d": 5,
        "expected_size": 367,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    },
    {
        "label": "d6_1109",
        "expected_d": 6,
        "expected_size": 1109,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    },
    {
        "label": "d7_3670",
        "expected_d": 7,
        "expected_size": 3670,
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
    },
    {
        "label": "d7_3686",
        "expected_d": 7,
        "expected_size": 3686,
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
    },
]

# High-precision Lovasz theta(C_7) = 7 * cos(pi/7) / (1 + cos(pi/7))
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
LOWER_THETA_C7 = 3.258840066218353


def decimal_nth_root(m: int, d: int) -> decimal.Decimal:
    """Compute exact 60-digit Decimal m^(1/d) by Newton's method."""
    dm = decimal.Decimal(m)
    x = decimal.Decimal(repr(m ** (1.0 / d)))
    dd = decimal.Decimal(d)
    ddm1 = decimal.Decimal(d - 1)
    for _ in range(25):
        x_next = (ddm1 * x + dm / (x ** (d - 1))) / dd
        if abs(x_next - x) < decimal.Decimal("1e-55"):
            return x_next
        x = x_next
    return x


def decimal_theta_c7() -> decimal.Decimal:
    """Compute 50+ digit theta(C_7) via cos(pi/7) root of 8t^3 - 4t^2 - 4t + 1 = 0."""
    # cos(pi/7) is the largest root, approx 0.9009688679024191
    t = decimal.Decimal("0.9009688679024191")
    for _ in range(25):
        f = 8 * t**3 - 4 * t**2 - 4 * t + 1
        df = 24 * t**2 - 8 * t - 4
        t_next = t - f / df
        if abs(t_next - t) < decimal.Decimal("1e-55"):
            t = t_next
            break
        t = t_next
    return 7 * t / (1 + t)


THETA_C7_DEC = decimal_theta_c7()


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_vertices(path: pathlib.Path) -> tuple[list[tuple[int, ...]], dict]:
    """Independent parser for JSON witness files and whitespace-separated txt files."""
    meta: dict = {}
    if path.suffix == ".json":
        with path.open("r", encoding="utf-8") as f:
            data = json.load(f)
        for k, v in data.items():
            if k != "vertices":
                meta[k] = v
        raw = data["vertices"]
        verts = [tuple(int(c) for c in row) for row in raw]
    else:
        verts = []
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s:
                    continue
                verts.append(tuple(int(tok) for tok in s.split()))
    return verts, meta


def verify_basic(verts: list[tuple[int, ...]], expected_d: int, expected_size: int) -> dict:
    raw_count = len(verts)
    dims = sorted({len(v) for v in verts})
    all_in_range = all(0 <= c <= 6 for v in verts for c in v)
    uniq = set(verts)
    dup_count = raw_count - len(uniq)
    return {
        "raw_count": raw_count,
        "unique_count": len(uniq),
        "duplicates": dup_count,
        "dimensions_found": dims,
        "dimension_matches_expected": dims == [expected_d],
        "size_matches_expected": raw_count == expected_size and len(uniq) == expected_size,
        "all_coords_in_0_6": all_in_range,
    }


def method_a_pairwise_conflicts_numpy(arr: np.ndarray) -> tuple[int, list[list[int]]]:
    """Exact vectorized check over ALL unordered pairs {u, v} via chunked upper triangle."""
    n, d = arr.shape
    conflicts = 0
    samples: list[list[int]] = []
    # Chunk rows so memory stays small even for n=3686
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        a = arr[i0:i1, None, :]  # (c, 1, d)
        b = arr[None, i0:, :]    # (1, n-i0, d)
        diff = (a - b) % 7
        adj = np.all((diff <= 1) | (diff == 6), axis=2)  # (c, n-i0)
        # Keep only strictly upper-triangular pairs: global col > global row
        rows = np.arange(i0, i1)[:, None]
        cols = np.arange(i0, n)[None, :]
        mask = cols > rows
        hits = adj & mask
        c_hits = int(hits.sum())
        conflicts += c_hits
        if c_hits and len(samples) < 5:
            ri, ci = np.nonzero(hits)
            for r, c in zip(ri[: 5 - len(samples)], ci[: 5 - len(samples)]):
                samples.append([int(i0 + r), int(i0 + c)])
    return conflicts, samples


def method_a_pairwise_conflicts_pure_python(verts: list[tuple[int, ...]], d: int) -> int:
    """Zero-numpy exact coord-0-bucketed pairwise conflict count."""
    buckets: list[list[tuple[int, tuple[int, ...]]]] = [[] for _ in range(7)]
    for idx, v in enumerate(verts):
        buckets[v[0]].append((idx, v))
    conflicts = 0
    allowed = (0, 1, 6)
    for c in range(7):
        bc = buckets[c]
        neighbors = (buckets[c], buckets[(c + 1) % 7], buckets[(c + 6) % 7])
        for i, u in bc:
            for nb in neighbors:
                for j, v in nb:
                    if j <= i:
                        continue
                    ok = True
                    for k in range(1, d):
                        if (u[k] - v[k]) % 7 not in allowed:
                            ok = False
                            break
                    if ok:
                        conflicts += 1
    return conflicts


def method_b_convolution_numpy(arr: np.ndarray, d: int) -> np.ndarray:
    """Exact integer convolution y = 1_{0,1}^d * 1_I on Z_7^d."""
    y = np.zeros((7,) * d, dtype=np.int64)
    np.add.at(y, tuple(arr.T), 1)
    for axis in range(d):
        y = y + np.roll(y, 1, axis=axis)
    return y


def method_c_pure_python_cube_cover(verts: list[tuple[int, ...]], d: int) -> dict:
    """Zero-numpy exact bytearray(7^d) cube-packing verification."""
    n_space = 7 ** d
    pow7 = [7 ** (d - 1 - k) for k in range(d)]
    counts = bytearray(n_space)
    # Build offsets for {0,1}^d with wrap-around handled per vertex
    bits = []
    for mask in range(1 << d):
        bits.append(tuple((mask >> k) & 1 for k in range(d)))
    overflow_cells = 0
    for v in verts:
        for b in bits:
            idx = 0
            for k in range(d):
                idx += ((v[k] + b[k]) % 7) * pow7[k]
            cur = counts[idx]
            if cur < 255:
                counts[idx] = cur + 1
            else:
                overflow_cells += 1
    covered = 0
    multi = 0
    max_val = 0
    total = 0
    for val in counts:
        if val > max_val:
            max_val = val
        if val > 0:
            covered += 1
            total += val
            if val > 1:
                multi += 1
    return {
        "n_space": n_space,
        "covered": covered,
        "holes": n_space - covered,
        "multi_covered_cells": multi,
        "max_y": max_val,
        "sum_y": total,
        "overflow_cells": overflow_cells,
    }


def f7_rref(rows: list[list[int]], d: int) -> list[list[int]]:
    """Reduced row echelon form over F_7."""
    mat = [[x % 7 for x in r] for r in rows]
    m = len(mat)
    pivot_row = 0
    for col in range(d):
        found = None
        for r in range(pivot_row, m):
            if mat[r][col] % 7 != 0:
                found = r
                break
        if found is None:
            continue
        mat[pivot_row], mat[found] = mat[found], mat[pivot_row]
        inv = pow(mat[pivot_row][col], 5, 7)  # Fermat inverse in F_7
        mat[pivot_row] = [(x * inv) % 7 for x in mat[pivot_row]]
        for r in range(m):
            if r != pivot_row and mat[r][col] != 0:
                factor = mat[r][col]
                mat[r] = [(mat[r][c] - factor * mat[pivot_row][c]) % 7 for c in range(d)]
        pivot_row += 1
        if pivot_row == m:
            break
    return mat[:pivot_row]


def compute_translation_stabilizer(verts: list[tuple[int, ...]], d: int) -> dict:
    """
    Exact F_7-linear translation stabilizer Stab(I) = {t in F_7^d : t + I = I}.
    Since 7 is prime, every additive subgroup of Z_7^d is an F_7-linear subspace.
    """
    vset = set(verts)
    n = len(verts)
    v0 = verts[0]
    # Test sample vertices for instant rejection of non-stabilizer candidates
    probes = verts[: min(8, n)]
    stab: list[tuple[int, ...]] = []
    for cand in verts:
        t = tuple((cand[k] - v0[k]) % 7 for k in range(d))
        # Early reject via first few probes
        ok = True
        for u in probes:
            shifted = tuple((u[k] + t[k]) % 7 for k in range(d))
            if shifted not in vset:
                ok = False
                break
        if not ok:
            continue
        # Full check
        for u in verts:
            shifted = tuple((u[k] + t[k]) % 7 for k in range(d))
            if shifted not in vset:
                ok = False
                break
        if ok:
            stab.append(t)

    # Verify Stab is an F_7-linear subspace explicitly
    stab_set = set(stab)
    is_closed_add = all(
        tuple((a[k] + b[k]) % 7 for k in range(d)) in stab_set
        for a in stab
        for b in stab
    )
    is_closed_scale = all(
        tuple((s * a[k]) % 7 for k in range(d)) in stab_set
        for a in stab
        for s in range(7)
    )
    basis = f7_rref([list(t) for t in stab], d)
    dim = len(basis)
    assert len(stab) == 7 ** dim, f"Subspace size mismatch: {len(stab)} vs 7^{dim}"
    assert n % len(stab) == 0, "Size must be divisible by stabilizer order"

    # Affine span dim of I over F_7
    diff_rows = [[(v[k] - v0[k]) % 7 for k in range(d)] for v in verts]
    affine_basis = f7_rref(diff_rows, d)

    return {
        "order": len(stab),
        "f7_dimension": dim,
        "basis_rref_f7": basis,
        "coset_count": n // len(stab),
        "is_closed_under_f7_addition": is_closed_add,
        "is_closed_under_f7_scalar_mult": is_closed_scale,
        "affine_span_dim_f7": len(affine_basis),
        "note": (
            "Translation stabilizer Stab_{Z_7^d}(I) = {t in F_7^d : t + I = I}, "
            "which is automatically an F_7-linear subspace since 7 is prime."
        ),
    }


def compute_coordinate_and_degree_distributions(arr: np.ndarray, verts: list[tuple[int, ...]], d: int) -> dict:
    n = len(verts)
    # (a) Per-coordinate residue slice distribution n_{j,c}
    per_coord_slices = []
    all_slice_sizes = []
    empty_slices = 0
    for j in range(d):
        counts = [int(c) for c in np.bincount(arr[:, j], minlength=7)]
        all_slice_sizes.extend(counts)
        empties = sum(1 for c in counts if c == 0)
        empty_slices += empties
        mn, mx = min(counts), max(counts)
        per_coord_slices.append({
            "coord": j,
            "counts_0_to_6": counts,
            "min": mn,
            "max": mx,
            "max_over_min": (mx / mn) if mn > 0 else None,
            "empty_count": empties,
        })

    # (b) Per-coordinate 1D-fiber occupancy distribution (lines fixing d-1 coords)
    total_lines_per_coord = 7 ** (d - 1)
    per_coord_fibers = []
    agg_fiber_hist = Counter()
    vertex_line_deg_total = Counter()  # sum_j (fiber_size_j(v) - 1)
    for j in range(d):
        fiber_counts = Counter()
        for v in verts:
            key = v[:j] + v[j + 1 :]
            fiber_counts[key] += 1
        hist = Counter(fiber_counts.values())
        hist[0] = total_lines_per_coord - len(fiber_counts)
        max_occ = max(fiber_counts.values())
        assert max_occ <= 3, f"Alpha(C_7)=3 violated on fiber: {max_occ}"
        hist_dict = {str(k): int(hist.get(k, 0)) for k in range(4)}
        for k in range(4):
            agg_fiber_hist[k] += int(hist.get(k, 0))
        per_coord_fibers.append({
            "coord": j,
            "occupancy_hist_0_to_3": hist_dict,
            "occupied_lines": len(fiber_counts),
            "mean_size_on_occupied": n / len(fiber_counts),
            "max_occupancy": max_occ,
        })

    # Exact per-vertex Hamming-1 degree (= sum_j (fiber_size_j(v) - 1))
    # Build fiber size dicts once
    fiber_maps = []
    for j in range(d):
        fm = Counter()
        for v in verts:
            fm[v[:j] + v[j + 1 :]] += 1
        fiber_maps.append(fm)
    for v in verts:
        deg_h1 = sum(fiber_maps[j][v[:j] + v[j + 1 :]] - 1 for j in range(d))
        vertex_line_deg_total[deg_h1] += 1

    # (c) Vertex Hamming weight distribution (number of nonzero coordinates)
    hw_hist = Counter(sum(1 for c in v if c != 0) for v in verts)

    # (d, e, f) Pairwise Hamming distance, separation count sep(u,v), tight sep=1 vertex degree,
    #           and per-coordinate difference-class counts ({0}, {1,6}, {2,5}, {3,4})
    pair_hamming_hist = np.zeros(d + 1, dtype=np.int64)
    pair_sep_hist = np.zeros(d + 1, dtype=np.int64)
    tight_deg = np.zeros(n, dtype=np.int64)  # # of u in I with sep(u, v) == 1
    coord_diff_class = np.zeros((d, 4), dtype=np.int64)  # classes: 0, {1,6}, {2,5}, {3,4}
    # Map diff in 0..6 -> class 0..3: 0->0, 1->1, 2->2, 3->3, 4->3, 5->2, 6->1
    diff_to_cls = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int64)
    internal_c7_deg = np.zeros(n, dtype=np.int64)

    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(i0 + chunk, n)
        a = arr[i0:i1, None, :]  # (c, 1, d)
        b = arr[None, i0:, :]    # (1, n-i0, d)
        diff = (a - b) % 7       # (c, n-i0, d)
        rows = np.arange(i0, i1)[:, None]
        cols = np.arange(i0, n)[None, :]
        mask = cols > rows       # strictly upper triangle

        # Per-coordinate diff classes
        cls = diff_to_cls[diff]
        for j in range(d):
            vals = cls[:, :, j][mask]
            coord_diff_class[j] += np.bincount(vals, minlength=4)

        # Hamming distance = # coords with diff != 0
        dh = (diff != 0).sum(axis=2)
        pair_hamming_hist += np.bincount(dh[mask], minlength=d + 1)

        # Separating coordinates: diff in {2,3,4,5} (i.e. cls >= 2)
        sep = (cls >= 2).sum(axis=2)
        pair_sep_hist += np.bincount(sep[mask], minlength=d + 1)

        # Internal C_7^{boxplus d} degree (sep == 0)
        adj = (sep == 0) & mask
        if adj.any():
            internal_c7_deg[i0:i1] += adj.sum(axis=1)
            internal_c7_deg[i0:] += adj.sum(axis=0)

        # Tight sep == 1 degree
        tight = (sep == 1) & mask
        if tight.any():
            tight_deg[i0:i1] += tight.sum(axis=1)
            tight_deg[i0:] += tight.sum(axis=0)

    total_pairs = n * (n - 1) // 2
    assert int(pair_hamming_hist.sum()) == total_pairs
    assert int(pair_sep_hist.sum()) == total_pairs
    assert int(coord_diff_class[0].sum()) == total_pairs

    tight_deg_hist = Counter(int(x) for x in tight_deg)
    internal_deg_hist = Counter(int(x) for x in internal_c7_deg)

    return {
        "per_coordinate_residue_slices": per_coord_slices,
        "global_slice_stats": {
            "min": min(all_slice_sizes),
            "max": max(all_slice_sizes),
            "max_over_min": (max(all_slice_sizes) / min(all_slice_sizes)) if min(all_slice_sizes) > 0 else None,
            "empty_slice_count": empty_slices,
            "total_slices": d * 7,
        },
        "per_coordinate_1d_fibers": per_coord_fibers,
        "aggregate_1d_fiber_occupancy_0_to_3": {str(k): int(agg_fiber_hist.get(k, 0)) for k in range(4)},
        "vertex_hamming1_degree_hist": {str(k): int(v) for k, v in sorted(vertex_line_deg_total.items())},
        "vertex_hamming1_degree_mean": sum(k * v for k, v in vertex_line_deg_total.items()) / n,
        "vertex_hamming_weight_hist": {str(k): int(v) for k, v in sorted(hw_hist.items())},
        "pairwise_hamming_distance_hist": {str(k): int(pair_hamming_hist[k]) for k in range(d + 1)},
        "pairwise_separating_coord_hist": {str(k): int(pair_sep_hist[k]) for k in range(d + 1)},
        "internal_c7_graph_degree_hist": {str(k): int(v) for k, v in sorted(internal_deg_hist.items())},
        "tight_sep1_vertex_degree_stats": {
            "min": int(tight_deg.min()),
            "max": int(tight_deg.max()),
            "mean": float(tight_deg.mean()),
            "std": float(tight_deg.std()),
            "hist_sorted_items": [[int(k), int(v)] for k, v in sorted(tight_deg_hist.items())],
        },
        "per_coordinate_pairwise_diff_class_counts": [
            {
                "coord": j,
                "diff_0": int(coord_diff_class[j, 0]),
                "diff_1_6_edge": int(coord_diff_class[j, 1]),
                "diff_2_5_dist2": int(coord_diff_class[j, 2]),
                "diff_3_4_dist3": int(coord_diff_class[j, 3]),
            }
            for j in range(d)
        ],
    }


def compute_fourier_diagnostic(arr: np.ndarray, d: int) -> dict:
    """
    Numerical float64 DFT diagnostic (clearly labeled numerical) to cross-check
    MASTER_OBSTRUCTION_MAP §6 E2 erratum numbers on the five staged records.
    """
    n = arr.shape[0]
    ind = np.zeros((7,) * d, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    xhat = np.fft.fftn(ind)
    mag = np.abs(xhat)
    pwr = mag * mag
    dc_pwr = float(pwr[(0,) * d])
    total_pwr = float(pwr.sum())
    non_dc_pwr = total_pwr - dc_pwr
    # Parseval check: sum |xhat|^2 = 7^d * |I|
    expected_parseval = float((7 ** d) * n)
    parseval_rel_err = abs(total_pwr - expected_parseval) / expected_parseval

    # Build grid of coordinate values 0..6
    grids = np.indices((7,) * d, dtype=np.int8)
    # Hamming weight of frequency chi: #{j : chi_j != 0}
    wt = (grids != 0).sum(axis=0)
    # Dual-C_7 shell b(chi) = #{j : chi_j in {1,6}} or {2,5} or {3,4}
    # Check standard b = #{j : chi_j != 0}
    wt_shares = {}
    for b in range(1, d + 1):
        wt_shares[str(b)] = float(pwr[wt == b].sum() / non_dc_pwr)

    mag_non_dc = mag.copy()
    mag_non_dc[(0,) * d] = 0.0
    max_non_dc_over_m = float(mag_non_dc.max() / n)

    # Check B_0 = {0, 3, 4}^d share and b_34 = #{j : chi_j in {1,2,5,6}}
    in_b0_coord = (grids == 0) | (grids == 3) | (grids == 4)
    b0_share = float((pwr[np.all(in_b0_coord, axis=0)].sum() - dc_pwr) / non_dc_pwr)

    # Check canonical "b = #{j : chi_j in {1,2,5,6}}" vs "wt = #{j : chi_j != 0}"
    b_non034 = (~in_b0_coord).sum(axis=0)
    b_non034_shares = {str(b): float(pwr[b_non034 == b].sum() / non_dc_pwr) for b in range(0, d + 1)}

    # Check heavy mode counts
    heavy_wt1_05 = int(((mag_non_dc / n > 0.5) & (wt == 1)).sum())
    heavy_wt1_03 = int(((mag_non_dc / n > 0.3) & (wt == 1)).sum())
    heavy_all_05 = int((mag_non_dc / n > 0.5).sum())

    # Check max single-coordinate 3-coset slab share of non-DC mass
    # E2 reports: 46.17%, 44.01%, 47.40%, 47.38%, 45.92%
    # Compute over the 3 consecutive cosets {c, c+1, c+2} in Z_7 for each coord j
    max_slab_share = 0.0
    for j in range(d):
        # Project non-DC power onto coord j
        axes = tuple(a for a in range(d) if a != j)
        pwr_non_dc = pwr.copy()
        pwr_non_dc[(0,) * d] = 0.0
        proj = pwr_non_dc.sum(axis=axes)
        for c in range(7):
            slab = float(proj[c] + proj[(c + 1) % 7] + proj[(c + 2) % 7]) / non_dc_pwr
            if slab > max_slab_share:
                max_slab_share = slab

    # Check spatial 3-coset slab share of |I| too (just for clarity)
    max_spatial_3coset_share = 0.0
    for j in range(d):
        counts = np.bincount(arr[:, j], minlength=7)
        for c in range(7):
            s = float(counts[c] + counts[(c + 1) % 7] + counts[(c + 2) % 7]) / n
            if s > max_spatial_3coset_share:
                max_spatial_3coset_share = s

    # Rank of heavy modes (|xhat|/M > 0.5) in F_7^d (mod +/-1 scaling duplicates)
    heavy_coords = np.argwhere((mag_non_dc / n > 0.5))
    heavy_rref = f7_rref(heavy_coords.tolist(), d)

    # Specifically check canonical b=1 ({chi : wt == 1 or b == 1}) rank
    heavy_wt1_coords = np.argwhere((mag_non_dc / n > 0.5) & (wt == 1))
    heavy_b1_coords = np.argwhere((mag_non_dc / n > 0.5) & (b_non034 == 1))

    return {
        "precision": "numerical (float64 FFT)",
        "parseval_rel_err": parseval_rel_err,
        "max_non_dc_abs_over_M": max_non_dc_over_m,
        "hamming_wt_non_dc_shares": wt_shares,
        "hamming_wt_1_to_3_share": float(sum(wt_shares[str(b)] for b in range(1, min(4, d + 1)))),
        "b0_034d_non_dc_share": b0_share,
        "b_non034_non_dc_shares": b_non034_shares,
        "heavy_mode_count_gt_0p5M": heavy_all_05,
        "heavy_mode_rank_f7_gt_0p5M": len(heavy_rref),
        "heavy_wt1_count_gt_0p5M": heavy_wt1_05,
        "heavy_wt1_count_gt_0p3M": heavy_wt1_03,
        "heavy_b_non034_1_count_gt_0p5M": len(heavy_b1_coords),
        "max_3coset_slab_share_of_non_dc_fft": max_slab_share,
        "max_3coset_slab_share_of_I_spatial": max_spatial_3coset_share,
        "heavy_b1_wt_gt_0p5M_count": len(heavy_wt1_coords),
    }


def profile_record(spec: dict) -> dict:
    t0 = time.perf_counter()
    path = REPO_ROOT / spec["rel_path"]
    sha = sha256_file(path)
    verts, meta = load_vertices(path)
    d = spec["expected_d"]
    basic = verify_basic(verts, d, spec["expected_size"])
    assert basic["dimension_matches_expected"], f"Dim mismatch on {spec['label']}"
    assert basic["all_coords_in_0_6"], f"Out-of-range coords on {spec['label']}"
    assert basic["duplicates"] == 0, f"Duplicates found on {spec['label']}"
    assert basic["size_matches_expected"], f"Size mismatch on {spec['label']}"

    n = len(verts)
    arr = np.array(verts, dtype=np.int64)

    # Method A (numpy vectorized + pure Python)
    conflicts_np, sample_conflicts = method_a_pairwise_conflicts_numpy(arr)
    conflicts_py = method_a_pairwise_conflicts_pure_python(verts, d)
    assert conflicts_np == conflicts_py, f"Method A mismatch: {conflicts_np} vs {conflicts_py}"

    # Method B (numpy exact integer convolution y = 1_{0,1}^d * 1_I)
    y = method_b_convolution_numpy(arr, d)
    n_space = 7 ** d
    y_min = int(y.min())
    y_max = int(y.max())
    y_sum = int(y.sum())
    y_sum_sq = int((y * y).sum())
    y_hist_arr = np.bincount(y.ravel())
    y_hist = {str(val): int(cnt) for val, cnt in enumerate(y_hist_arr) if cnt > 0}
    y_overlap_weighted = int(((y * (y - 1)) // 2).sum())
    covered_np = int((y >= 1).sum())
    holes_np = n_space - covered_np

    # Method C (pure Python bytearray cube cover)
    py_cover = method_c_pure_python_cube_cover(verts, d)
    assert py_cover["overflow_cells"] == 0
    assert py_cover["covered"] == covered_np
    assert py_cover["holes"] == holes_np
    assert py_cover["max_y"] == y_max
    assert py_cover["sum_y"] == y_sum
    assert (conflicts_np == 0) == (y_max == 1) == (py_cover["multi_covered_cells"] == 0)
    assert y_sum == (2 ** d) * n

    # Exact rational statistics for y = 1_{0,1}^d * 1_I
    mean_frac = fractions.Fraction(y_sum, n_space)
    mean_dec = decimal.Decimal(y_sum) / decimal.Decimal(n_space)
    var_num = y_sum_sq * n_space - y_sum * y_sum
    var_den = n_space * n_space
    var_frac = fractions.Fraction(var_num, var_den)
    var_dec = decimal.Decimal(var_num) / decimal.Decimal(var_den)
    std_dec = var_dec.sqrt()
    sample_var_frac = fractions.Fraction(var_num, n_space * (n_space - 1))
    sample_std_dec = (decimal.Decimal(sample_var_frac.numerator) / decimal.Decimal(sample_var_frac.denominator)).sqrt()

    # Exact rate |I|^{1/d}
    rate_dec = decimal_nth_root(n, d)
    theta_pow_dec = THETA_C7_DEC ** d
    theta_floor = int(theta_pow_dec)
    hole_frac = fractions.Fraction(holes_np, n_space)
    covered_frac = fractions.Fraction(covered_np, n_space)
    hole_frac_dec = decimal.Decimal(holes_np) / decimal.Decimal(n_space)
    covered_frac_dec = decimal.Decimal(covered_np) / decimal.Decimal(n_space)
    asymp_theta_hole_frac = 1.0 - (2.0 * THETA_C7 / 7.0) ** d

    # Exact translation/linear-subspace stabilizer
    stab = compute_translation_stabilizer(verts, d)

    # Exact coordinate & degree distributions
    deg_dist = compute_coordinate_and_degree_distributions(arr, verts, d)

    # Verify Method A conflicts == internal C_7 degree sum / 2
    sum_int_deg = sum(int(k) * v for k, v in deg_dist["internal_c7_graph_degree_hist"].items())
    assert sum_int_deg == 2 * conflicts_np

    # Numerical FFT diagnostic (for E2 cross-check)
    fft_diag = compute_fourier_diagnostic(arr, d)

    elapsed = time.perf_counter() - t0
    return {
        "label": spec["label"],
        "file": spec["rel_path"],
        "sha256": sha,
        "header_metadata": meta,
        "d": d,
        "ambient_size_7_to_d": n_space,
        "basic_checks": basic,
        "size": n,
        "conflicts": {
            "method_a_numpy_pairwise": conflicts_np,
            "method_a_pure_python_bucketed": conflicts_py,
            "method_b_numpy_conv_max_y": y_max,
            "method_b_numpy_conv_weighted_overlap": y_overlap_weighted,
            "method_c_pure_python_multi_covered_cells": py_cover["multi_covered_cells"],
            "all_three_methods_agree_zero_conflict": (
                conflicts_np == 0
                and conflicts_py == 0
                and y_max == 1
                and y_overlap_weighted == 0
                and py_cover["multi_covered_cells"] == 0
            ),
            "sample_conflicts": sample_conflicts,
        },
        "rate": {
            "abs_I_to_1_over_d_exact_20d": f"{rate_dec:.20f}",
            "abs_I_to_1_over_d_float": float(rate_dec),
            "log2_rate_bits_per_symbol": math.log2(n) / d,
            "log7_rate": math.log(n, 7) / d,
            "theta_C7_pow_d": float(theta_pow_dec),
            "floor_theta_C7_pow_d": theta_floor,
            "gap_to_floor_theta_pow_d": theta_floor - n,
            "ratio_I_to_theta_pow_d": float(decimal.Decimal(n) / theta_pow_dec),
            "ratio_rate_to_theta_C7": float(rate_dec / THETA_C7_DEC),
            "ratio_rate_to_certified_lower_3p25884": float(rate_dec) / LOWER_THETA_C7,
        },
        "holes": {
            "covered_count": covered_np,
            "hole_count_U": holes_np,
            "hole_fraction_exact_rational": f"{hole_frac.numerator}/{hole_frac.denominator}",
            "hole_fraction_exact_20d": f"{hole_frac_dec:.20f}",
            "hole_fraction_float": float(hole_frac_dec),
            "covered_fraction_exact_rational": f"{covered_frac.numerator}/{covered_frac.denominator}",
            "covered_fraction_float": float(covered_frac_dec),
            "bucket19_line_parity_lower_bound_7_to_d_minus_1": 7 ** (d - 1),
            "ratio_U_to_7_to_d_minus_1": holes_np / (7 ** (d - 1)),
            "asymptotic_theta_hole_fraction_1_minus_2theta_over_7_pow_d": asymp_theta_hole_frac,
        },
        "y_convolution": {
            "definition": "y(z) = (1_{0,1}^d * 1_I)(z) = |{v in I : z in v + {0,1}^d}| on Z_7^d",
            "min": y_min,
            "max": y_max,
            "sum_y": y_sum,
            "expected_2d_times_I": (2 ** d) * n,
            "sum_y_sq": y_sum_sq,
            "value_histogram": y_hist,
            "mean_exact_rational": f"{mean_frac.numerator}/{mean_frac.denominator}",
            "mean_exact_20d": f"{mean_dec:.20f}",
            "mean_float": float(mean_dec),
            "population_variance_exact_rational": f"{var_frac.numerator}/{var_frac.denominator}",
            "population_std_exact_20d": f"{std_dec:.20f}",
            "population_std_float": float(std_dec),
            "sample_std_exact_20d": f"{sample_std_dec:.20f}",
            "sample_std_float": float(sample_std_dec),
            "psi_d_at_own_rate": y_sum_sq / ((2 ** d) * n),
        },
        "linear_subspace_stabilizer": stab,
        "coordinate_and_degree_distributions": deg_dist,
        "fourier_diagnostic_numerical": fft_diag,
        "elapsed_seconds": round(elapsed, 4),
    }


def main() -> int:
    t_start = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Check exactness of C_7^d Lovasz floors vs E2/E3
    theta_floors = {str(d): int(THETA_C7_DEC ** d) for d in range(1, 8)}

    records = []
    for spec in STAGED_RECORDS:
        print(f"Verifying {spec['label']} ...", flush=True)
        rec = profile_record(spec)
        records.append(rec)
        print(
            f"  size={rec['size']}, conflicts=0 ({rec['conflicts']['all_three_methods_agree_zero_conflict']}), "
            f"rate={rec['rate']['abs_I_to_1_over_d_exact_20d'][:12]}, "
            f"|U|/7^d={rec['holes']['hole_fraction_exact_20d'][:10]}, "
            f"y_max={rec['y_convolution']['max']}, y_mean={rec['y_convolution']['mean_exact_20d'][:10]}, "
            f"y_std={rec['y_convolution']['population_std_exact_20d'][:10]}, "
            f"|Stab|={rec['linear_subspace_stabilizer']['order']} (dim {rec['linear_subspace_stabilizer']['f7_dimension']}), "
            f"t={rec['elapsed_seconds']}s",
            flush=True,
        )

    # Pairwise cross-record check for the two d=7 records (3670 vs 3686)
    v3670, _ = load_vertices(REPO_ROOT / STAGED_RECORDS[3]["rel_path"])
    v3686, _ = load_vertices(REPO_ROOT / STAGED_RECORDS[4]["rel_path"])
    s3670, s3686 = set(v3670), set(v3686)
    d7_cmp = {
        "size_3670": len(s3670),
        "size_3686": len(s3686),
        "intersection": len(s3670 & s3686),
        "union": len(s3670 | s3686),
        "only_in_3670": len(s3670 - s3686),
        "only_in_3686": len(s3686 - s3670),
        "jaccard": len(s3670 & s3686) / len(s3670 | s3686),
    }

    output = {
        "agent": "p4_w20",
        "pod": "pod4_witness",
        "task": "Independent zero-shared-code exact verifier & invariant profiler for 5 staged records",
        "environment": {
            "python": sys.version,
            "numpy": np.__version__,
            "repo_imports": "NONE (zero-shared-code)",
        },
        "constants": {
            "theta_C7_50d": f"{THETA_C7_DEC:.50f}",
            "theta_C7_float": THETA_C7,
            "certified_lower_theta_C7": LOWER_THETA_C7,
            "floor_theta_C7_pow_d_1_to_7": theta_floors,
        },
        "summary_table": [
            {
                "label": r["label"],
                "d": r["d"],
                "size": r["size"],
                "conflicts": r["conflicts"]["method_a_numpy_pairwise"],
                "rate_1_over_d": r["rate"]["abs_I_to_1_over_d_exact_20d"][:16],
                "hole_count_U": r["holes"]["hole_count_U"],
                "hole_fraction": r["holes"]["hole_fraction_exact_20d"][:14],
                "y_max": r["y_convolution"]["max"],
                "y_mean": r["y_convolution"]["mean_exact_20d"][:14],
                "y_std_pop": r["y_convolution"]["population_std_exact_20d"][:14],
                "stab_order": r["linear_subspace_stabilizer"]["order"],
                "stab_f7_dim": r["linear_subspace_stabilizer"]["f7_dimension"],
                "slice_min_max": [
                    r["coordinate_and_degree_distributions"]["global_slice_stats"]["min"],
                    r["coordinate_and_degree_distributions"]["global_slice_stats"]["max"],
                ],
                "tight_sep1_deg_min_max_mean": [
                    r["coordinate_and_degree_distributions"]["tight_sep1_vertex_degree_stats"]["min"],
                    r["coordinate_and_degree_distributions"]["tight_sep1_vertex_degree_stats"]["max"],
                    round(r["coordinate_and_degree_distributions"]["tight_sep1_vertex_degree_stats"]["mean"], 6),
                ],
            }
            for r in records
        ],
        "records": records,
        "d7_3670_vs_3686_overlap": d7_cmp,
        "total_elapsed_seconds": round(time.perf_counter() - t_start, 4),
    }

    out_path = OUT_DIR / "output.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(output, f, indent=2)
    print(f"\nWrote {out_path} in {output['total_elapsed_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
