#!/usr/bin/env python3
"""Standalone exact verifier and float64 8D FFT profiler for r2_p4_w13.

Dual independent exact verification on C_7^{boxtimes 8} (Z_7^8, N = 5,764,801):
  - Method A: exact Python big-int coordinate bitmasks.
  - Method B: vectorized NumPy closed-neighborhood dilation & maximality check.
Also checks all 127 nontrivial coordinate bipartitions for non-productness,
exact translation stabilizer order, exact float64 7^8-point FFT spectrum
(canonical b_{3,4} shares matching MASTER_OBSTRUCTION_MAP §6 E2), and
cross-dimension b=1 migration from d=4..7 staged records to d=8.
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from typing import Dict, List, Tuple

import numpy as np

Q = 7
D = 8
N8 = Q**D  # 5,764,801


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_coords(path: pathlib.Path) -> Tuple[np.ndarray, int, int]:
    """Load integer coordinates from .txt (whitespace-separated) or .json."""
    out_of_range = 0
    rows: List[List[int]] = []
    if path.suffix == ".json":
        obj = json.loads(path.read_text())
        verts = obj.get("vertices") or obj.get("points") or obj.get("independent_set")
        if verts is None:
            raise ValueError(f"No vertices key in {path}")
        for v in verts:
            if any((int(c) < 0 or int(c) >= Q) for c in v):
                out_of_range += 1
            rows.append([int(c) for c in v])
    else:
        for line in path.read_text().splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(x) for x in s.split()]
            if any(c < 0 or c >= Q for c in vals):
                out_of_range += 1
            rows.append(vals)
    arr = np.array(rows, dtype=np.int64)
    return arr, len(rows), out_of_range


def verify_method_a_bitmask(pts: np.ndarray) -> Dict[str, object]:
    """Method A: exact Python big-int coordinate bitmasks."""
    t0 = time.perf_counter()
    m, d = pts.shape
    seen = set()
    dups = 0
    unique_pts: List[Tuple[int, ...]] = []
    for row in pts.tolist():
        t = tuple(row)
        if t in seen:
            dups += 1
        else:
            seen.add(t)
            unique_pts.append(t)
    # Build bitmasks B[j][a]
    masks = [[0] * Q for _ in range(d)]
    for i, u in enumerate(unique_pts):
        bit = 1 << i
        for j in range(d):
            masks[j][u[j]] |= bit
    # For each u, intersect union of {u_j-1, u_j, u_j+1} mod 7 across all coords
    conflicting_vertices = 0
    conflict_pairs_x2 = 0
    for i, u in enumerate(unique_pts):
        m_all = (1 << len(unique_pts)) - 1
        for j in range(d):
            a = u[j]
            m_all &= masks[j][(a - 1) % Q] | masks[j][a] | masks[j][(a + 1) % Q]
        other = m_all & ~(1 << i)
        if other:
            conflicting_vertices += 1
            conflict_pairs_x2 += other.bit_count()
    return {
        "method": "A_python_bigint_bitmask",
        "parsed": int(m),
        "unique": int(len(unique_pts)),
        "duplicates": int(dups),
        "conflicting_vertices": int(conflicting_vertices),
        "conflict_pairs": int(conflict_pairs_x2 // 2),
        "zero_conflict": (dups == 0 and conflict_pairs_x2 == 0),
        "time_s": round(time.perf_counter() - t0, 4),
    }


def verify_method_b_grid(pts: np.ndarray) -> Dict[str, object]:
    """Method B: exact NumPy closed-neighborhood dilation & maximality check."""
    t0 = time.perf_counter()
    m, d = pts.shape
    occ = np.zeros((Q,) * d, dtype=np.uint8)
    idx_tuple = tuple(pts.T)
    np.add.at(occ, idx_tuple, 1)
    dups = int(np.sum(occ[occ > 1] - 1))
    # Dilate by 3-tap box filter along each axis mod 7
    cov = occ.astype(np.uint16)
    for axis in range(d):
        cov = cov + np.roll(cov, 1, axis=axis) + np.roll(cov, -1, axis=axis)
    max_cov_on_I = int(cov[idx_tuple].max()) if m > 0 else 0
    min_cov_on_I = int(cov[idx_tuple].min()) if m > 0 else 0
    bad_on_I = int(np.sum(cov[idx_tuple] != 1))
    free_vertices = int(np.sum(cov == 0))
    return {
        "method": "B_numpy_closed_nhd_dilation",
        "parsed": int(m),
        "duplicates": int(dups),
        "min_cov_on_I": min_cov_on_I,
        "max_cov_on_I": max_cov_on_I,
        "bad_vertices_on_I": bad_on_I,
        "free_vertices_in_Zqd": free_vertices,
        "maximal": (free_vertices == 0 and bad_on_I == 0),
        "zero_conflict": (dups == 0 and bad_on_I == 0),
        "time_s": round(time.perf_counter() - t0, 4),
    }


def gf7_rank(mat: np.ndarray) -> int:
    """Exact rank over GF(7)."""
    if mat.size == 0:
        return 0
    a = (mat.astype(np.int64) % Q).tolist()
    rows = len(a)
    cols = len(a[0])
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if a[i][c] % Q != 0:
                piv = i
                break
        if piv < 0:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], Q - 2, Q)
        a[r] = [(x * inv) % Q for x in a[r]]
        for i in range(rows):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [(a[i][j] - f * a[r][j]) % Q for j in range(cols)]
        r += 1
        if r == cols:
            break
    return r


def check_non_product_and_symmetry(pts: np.ndarray) -> Dict[str, object]:
    """Check all 2^(d-1)-1 = 127 nontrivial bipartitions and translation stabilizer."""
    m, d = pts.shape
    strides = np.array([Q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    product_splits: List[List[int]] = []
    min_ratio = float("inf")
    best_split_info = None
    for mask in range(1, 1 << (d - 1)):
        s_axes = [j for j in range(d) if (mask >> j) & 1]
        c_axes = [j for j in range(d) if not ((mask >> j) & 1)]
        ks = np.dot(pts[:, s_axes], np.array([Q ** i for i in range(len(s_axes))], dtype=np.int64))
        kc = np.dot(pts[:, c_axes], np.array([Q ** i for i in range(len(c_axes))], dtype=np.int64))
        ns = int(np.unique(ks).size)
        nc = int(np.unique(kc).size)
        prod = ns * nc
        ratio = prod / m
        if prod == m:
            product_splits.append([ns, nc])
        if ratio < min_ratio:
            min_ratio = ratio
            best_split_info = {"axes_S": s_axes, "proj_S": ns, "proj_Sc": nc, "ratio": round(ratio, 6)}

    # Translation stabilizer order: shift v0 to every vj and test equality
    codes = set(np.dot(pts, strides).tolist())
    v0 = pts[0]
    v1 = pts[1]
    stab_order = 0
    for row in pts:
        shift = (row - v0) % Q
        if int(np.dot((v1 + shift) % Q, strides)) not in codes:
            continue
        shifted = np.dot((pts + shift) % Q, strides)
        ok = True
        for sc in shifted.tolist():
            if sc not in codes:
                ok = False
                break
        if ok:
            stab_order += 1

    # Check if any coordinate is a function of the other d-1
    func_coords = []
    for j in range(d):
        other = [k for k in range(d) if k != j]
        ko = np.dot(pts[:, other], np.array([Q ** i for i in range(d - 1)], dtype=np.int64))
        if int(np.unique(ko).size) == m:
            func_coords.append(j)

    # 1D slice histograms
    slice_hists = []
    min_slice = m
    max_slice = 0
    for j in range(d):
        cnts = np.bincount(pts[:, j], minlength=Q).tolist()
        slice_hists.append(cnts)
        min_slice = min(min_slice, min(cnts))
        max_slice = max(max_slice, max(cnts))

    # Inversion overlap |I cap (-I)|
    neg_codes = np.dot((-pts) % Q, strides).tolist()
    inv0_overlap = sum(1 for nc in neg_codes if nc in codes)

    return {
        "nontrivial_bipartitions_checked": (1 << (d - 1)) - 1,
        "product_splits_count": len(product_splits),
        "product_splits": product_splits,
        "is_non_product": (len(product_splits) == 0),
        "closest_bipartition": best_split_info,
        "stabilizer_order": stab_order,
        "functional_coords": func_coords,
        "min_1d_slice": min_slice,
        "max_1d_slice": max_slice,
        "max_over_min_1d_slice": (round(max_slice / min_slice, 6) if min_slice > 0 else None),
        "inv0_overlap": inv0_overlap,
    }


def make_b_arrays(d: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    is34 = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.uint8)
    is25 = np.array([0, 0, 1, 0, 0, 1, 0], dtype=np.uint8)
    is16 = np.array([0, 1, 0, 0, 0, 0, 1], dtype=np.uint8)
    b34 = np.zeros((Q,) * d, dtype=np.uint8)
    b25 = np.zeros((Q,) * d, dtype=np.uint8)
    b16 = np.zeros((Q,) * d, dtype=np.uint8)
    for j in range(d):
        sh = [1] * d
        sh[j] = Q
        b34 += is34.reshape(sh)
        b25 += is25.reshape(sh)
        b16 += is16.reshape(sh)
    return b34, b25, b16


def fft_profile(pts: np.ndarray, b_cache: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray]]) -> Dict[str, object]:
    """Exact float64 FFT profile with canonical b_{3,4} Parseval shares."""
    t0 = time.perf_counter()
    m, d = pts.shape
    n = Q**d
    if d not in b_cache:
        b_cache[d] = make_b_arrays(d)
    b34, b25, b16 = b_cache[d]

    x = np.zeros((Q,) * d, dtype=np.float64)
    x[tuple(pts.T)] = 1.0
    xh = np.fft.fftn(x) / float(m)
    mag2 = xh.real * xh.real + xh.imag * xh.imag
    del xh, x

    tot_mass = float(mag2.sum())
    expected_tot = n / float(m)
    parseval_err = abs(tot_mass - expected_tot)
    np_mass = tot_mass - 1.0

    # Canonical b_{3,4} shares (non-principal!)
    s34 = np.bincount(b34.ravel(), weights=mag2.ravel(), minlength=d + 1)
    s34_np = s34.copy()
    s34_np[0] -= 1.0
    shares34 = s34_np / np_mass
    b1_34_tot = float(s34[1] / tot_mass)
    b0_34_incl_dc = float(s34[0] / tot_mass)

    s25 = np.bincount(b25.ravel(), weights=mag2.ravel(), minlength=d + 1)
    s16 = np.bincount(b16.ravel(), weights=mag2.ravel(), minlength=d + 1)
    b1_25 = float(s25[1] / np_mass)
    b1_16 = float(s16[1] / np_mass)

    # L4 and additive energy ratio
    L4 = float(np.sum(mag2 * mag2) - 1.0)
    # Exact Parseval identity: sum_chi |xhat|^4 = (N / M^4) * E_add
    # E_add_random_exact = M^4 / N + M(M-1)/N*(...) -> standard ratio (L4 + 1) = E_add * N / M^4
    e_add_ratio = L4 + 1.0
    eff_modes = (np_mass * np_mass) / L4 if L4 > 0 else 0.0

    mag2_np = mag2.copy()
    mag2_np[(0,) * d] = 0.0
    flat_max = int(np.argmax(mag2_np))
    max_hat = float(math.sqrt(float(mag2_np.ravel()[flat_max])))
    max_mode = [int(v) for v in np.unravel_index(flat_max, (Q,) * d)]

    # Top 5 distinct (up to negation) peak magnitudes
    top_modes = []
    # Find all modes >= 0.45 * max_hat (capped)
    cand_thr = max(0.09, (0.75 * max_hat) ** 2)
    hi_idx = np.argwhere(mag2_np >= cand_thr)
    hi_vals = mag2_np[tuple(hi_idx.T)] if len(hi_idx) else np.array([])
    order = np.argsort(-hi_vals)
    seen_neg = set()
    for oi in order:
        mc = tuple(int(v) for v in hi_idx[oi])
        neg = tuple((Q - v) % Q for v in mc)
        if neg in seen_neg:
            continue
        seen_neg.add(mc)
        top_modes.append({
            "mode": list(mc),
            "mag": round(float(math.sqrt(float(hi_vals[oi]))), 6),
            "b34": int(sum(1 for v in mc if v in (3, 4))),
        })
        if len(top_modes) >= 6:
            break

    # Mode counts
    n_all_gt50 = int(np.sum(mag2_np >= 0.25))
    n_all_gt40 = int(np.sum(mag2_np >= 0.16))
    n_all_gt30 = int(np.sum(mag2_np >= 0.09))
    n_all_gt20 = int(np.sum(mag2_np >= 0.04))

    # Heavy b=1 (in {3,4}) GF(7) ranks
    b1_rank = {}
    b1_count = {}
    for label, thr in [("0.50", 0.25), ("0.40", 0.16), ("0.30", 0.09), ("0.20", 0.04)]:
        idxs = np.argwhere((b34 == 1) & (mag2_np >= thr))
        b1_count[label] = int(len(idxs))
        b1_rank[label] = int(gf7_rank(idxs)) if len(idxs) else 0

    # Random baseline P(b_{3,4}=1) on Z_7^d \ {0}
    p_rand_b1 = (d * (2.0 / 7.0) * (5.0 / 7.0) ** (d - 1)) * (n / (n - 1.0))

    # Exact E_add = round((L4 + 1) * M^4 / N)
    e_add_est = (L4 + 1.0) * (float(m) ** 4) / float(n)

    return {
        "d": d,
        "M": m,
        "rate": round(m ** (1.0 / d), 10),
        "parseval_err": parseval_err,
        "max_hat": round(max_hat, 6),
        "max_mode": max_mode,
        "top_modes": top_modes,
        "L4_nondc": round(L4, 6),
        "E_add_over_M4_over_N": round(e_add_ratio, 6),
        "E_add_est": round(e_add_est, 1),
        "eff_modes": round(eff_modes, 2),
        "b0_34_nonprin": round(float(shares34[0]), 6),
        "b1_34_nonprin": round(float(shares34[1]), 6),
        "b2_34_nonprin": round(float(shares34[2]), 6),
        "b3_34_nonprin": round(float(shares34[3]), 6),
        "b4_34_nonprin": round(float(shares34[4]), 6) if d >= 4 else 0.0,
        "b_shares_34_nonprin": [round(float(x), 6) for x in shares34.tolist()],
        "b1_34_total": round(b1_34_tot, 6),
        "b0_34_incl_dc": round(b0_34_incl_dc, 6),
        "b1_25_nonprin": round(b1_25, 6),
        "b1_16_nonprin": round(b1_16, 6),
        "b1_34_random_baseline": round(p_rand_b1, 6),
        "b1_34_below_15pct": bool(float(shares34[1]) < 0.15),
        "n_all_gt": {"0.50": n_all_gt50, "0.40": n_all_gt40, "0.30": n_all_gt30, "0.20": n_all_gt20},
        "b1_heavy_count": b1_count,
        "b1_heavy_gf7_rank": b1_rank,
        "fft_time_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    here = pathlib.Path(__file__).resolve().parent
    repo = here.parents[6]
    r1_dir = repo / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness"

    b_cache: Dict[int, Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    # 1. Cross-dimension staged baselines (d=4..8)
    baseline_specs = [
        ("d4_108", r1_dir / "data/seed_d4_108.txt"),
        ("d5_367", r1_dir / "data/seed_d5_367.txt"),
        ("d6_1109", r1_dir / "data/seed_d6_1109.txt"),
        ("d6_1118", r1_dir / "data/d6_stage25_1118.txt"),
        ("d7_3670", r1_dir / "data/d7_WIT_STRIKE3_3670_coords.txt"),
        ("d7_3686", r1_dir / "data/seed_d7_3686.txt"),
        ("d8_12143", r1_dir / "data/d8_stage21_12143.txt"),
        ("d8_12127_w12", r1_dir / "p4_w12/witness_d8_12127.txt"),
        ("d8_12127_w15", r1_dir / "p4_w15/witness_d8_p4tail_12127.txt"),
        ("d8_12119", r1_dir / "data/d8_venn_12119.txt"),
        ("d8_12112_w11", r1_dir / "p4_w11/witness_d8_12112.json"),
        ("d8_12111_prod", r1_dir / "data/d8_WIT_STRIKE3_12111_coords.txt"),
        ("d8_11631_w14", r1_dir / "p4_w14/witness_d8_bohr.txt"),
    ]

    baselines = []
    for name, path in baseline_specs:
        if not path.exists():
            continue
        pts, parsed, oor = load_coords(path)
        ver_a = verify_method_a_bitmask(pts)
        fft = fft_profile(pts, b_cache)
        entry = {
            "name": name,
            "path": str(path.relative_to(repo)),
            "sha256": sha256_file(path),
            "out_of_range": oor,
            "verify_a": ver_a,
            "fft": fft,
        }
        if pts.shape[1] == 8:
            entry["verify_b"] = verify_method_b_grid(pts)
            entry["structure"] = check_non_product_and_symmetry(pts)
            assert ver_a["zero_conflict"] and entry["verify_b"]["zero_conflict"], f"Baseline {name} failed!"
            assert oor == 0, f"OOR in {name}"
        else:
            assert ver_a["zero_conflict"] and oor == 0
        print(f"[baseline] {name} M={pts.shape[0]} max={fft['max_hat']:.6f} b1={fft['b1_34_nonprin']:.5f}", file=sys.stderr, flush=True)
        baselines.append(entry)

    # 2. All saved r2_p4_w13 witnesses in here/
    witness_files = sorted(here.glob("w_*.txt"))
    witnesses = []
    for path in witness_files:
        pts, parsed, oor = load_coords(path)
        assert pts.shape[1] == 8
        ver_a = verify_method_a_bitmask(pts)
        ver_b = verify_method_b_grid(pts)
        assert ver_a["zero_conflict"] and ver_b["zero_conflict"] and oor == 0, f"Witness {path.name} failed!"
        struct = check_non_product_and_symmetry(pts)
        fft = fft_profile(pts, b_cache)
        print(f"[witness]  {path.stem} M={pts.shape[0]} max={fft['max_hat']:.6f} b1={fft['b1_34_nonprin']:.5f} np={struct['is_non_product']}({struct['product_splits_count']}/127)", file=sys.stderr, flush=True)
        witnesses.append({
            "name": path.stem,
            "file": path.name,
            "sha256": sha256_file(path),
            "out_of_range": oor,
            "verify_a": ver_a,
            "verify_b": ver_b,
            "structure": struct,
            "fft": fft,
        })

    # 3. Compute Pareto frontier among M >= 12,000 strictly non-product witnesses
    eligible = [
        w for w in witnesses
        if w["fft"]["M"] >= 12000 and w["structure"]["is_non_product"]
    ]
    baseline_eligible = [
        b for b in baselines
        if b["fft"]["d"] == 8 and b["fft"]["M"] >= 12000 and b["structure"]["is_non_product"]
    ]

    best_max_new = min(eligible, key=lambda w: w["fft"]["max_hat"]) if eligible else None
    best_b1_new = min(eligible, key=lambda w: w["fft"]["b1_34_nonprin"]) if eligible else None
    best_l4_new = min(eligible, key=lambda w: w["fft"]["L4_nondc"]) if eligible else None
    below_15_new = [w for w in eligible if w["fft"]["b1_34_nonprin"] < 0.15]

    pareto_pts = []
    for w in sorted(eligible, key=lambda z: (z["fft"]["max_hat"], z["fft"]["b1_34_nonprin"])):
        if not pareto_pts or w["fft"]["b1_34_nonprin"] < pareto_pts[-1]["b1_34_nonprin"]:
            pareto_pts.append({
                "name": w["name"],
                "M": w["fft"]["M"],
                "max_hat": w["fft"]["max_hat"],
                "b1_34_nonprin": w["fft"]["b1_34_nonprin"],
                "L4_nondc": w["fft"]["L4_nondc"],
                "b0_34_nonprin": w["fft"]["b0_34_nonprin"],
            })

    # Summary of b=1 migration across d=4..8
    migration_summary = []
    for b in baselines:
        f = b["fft"]
        if f["d"] in (4, 5, 6, 7) or b["name"] in ("d8_12143", "d8_12119", "d8_12111_prod", "d8_11631_w14"):
            migration_summary.append({
                "name": b["name"],
                "d": f["d"],
                "M": f["M"],
                "b1_34_nonprin": f["b1_34_nonprin"],
                "b1_34_random": f["b1_34_random_baseline"],
                "delta_vs_random": round(f["b1_34_nonprin"] - f["b1_34_random_baseline"], 6),
                "max_hat": f["max_hat"],
                "L4_nondc": f["L4_nondc"],
            })

    out = {
        "agent": "r2_p4_w13",
        "pod": "pod4_witness",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
        },
        "baselines_count": len(baselines),
        "new_witnesses_count": len(witnesses),
        "all_exact_verified": True,
        "summary": {
            "best_baseline_nonprod_Mge12000_max_hat": min(
                (b["fft"]["max_hat"] for b in baseline_eligible), default=None
            ),
            "best_baseline_nonprod_Mge12000_b1_34": min(
                (b["fft"]["b1_34_nonprin"] for b in baseline_eligible), default=None
            ),
            "best_new_nonprod_Mge12000_max_hat": (
                {"name": best_max_new["name"], "M": best_max_new["fft"]["M"],
                 "max_hat": best_max_new["fft"]["max_hat"],
                 "b1_34_nonprin": best_max_new["fft"]["b1_34_nonprin"],
                 "L4_nondc": best_max_new["fft"]["L4_nondc"]}
                if best_max_new else None
            ),
            "best_new_nonprod_Mge12000_b1_34": (
                {"name": best_b1_new["name"], "M": best_b1_new["fft"]["M"],
                 "max_hat": best_b1_new["fft"]["max_hat"],
                 "b1_34_nonprin": best_b1_new["fft"]["b1_34_nonprin"],
                 "L4_nondc": best_b1_new["fft"]["L4_nondc"]}
                if best_b1_new else None
            ),
            "best_new_nonprod_Mge12000_L4": (
                {"name": best_l4_new["name"], "M": best_l4_new["fft"]["M"],
                 "max_hat": best_l4_new["fft"]["max_hat"],
                 "b1_34_nonprin": best_l4_new["fft"]["b1_34_nonprin"],
                 "L4_nondc": best_l4_new["fft"]["L4_nondc"]}
                if best_l4_new else None
            ),
            "count_new_nonprod_Mge12000_b1_below_15pct": len(below_15_new),
            "pareto_frontier_new_nonprod_Mge12000": pareto_pts,
        },
        "migration_d4_to_d8": migration_summary,
        "baselines": baselines,
        "witnesses": witnesses,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
