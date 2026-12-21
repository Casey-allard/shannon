#!/usr/bin/env python3
"""
Standalone exact zero-conflict verifier, maximality checker, and 7D FFT
spectrum analyzer for r2_p4_w12 (d=7, M>=3500 maximally flat anti-Bohr probe).

Zero imports from outside stdlib + numpy.
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from typing import Any

import numpy as np

D = 7
Q = 7
N = Q ** D  # 823,543
BASE = np.array([Q ** (D - 1 - j) for j in range(D)], dtype=np.int64)
ROOT = pathlib.Path(__file__).resolve().parent


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_coords(path: pathlib.Path) -> tuple[np.ndarray, int, int]:
    rows: list[list[int]] = []
    out_of_range = 0
    for raw in path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != D:
            raise ValueError(f"{path}: expected {D} coords, got {len(parts)}: {s!r}")
        vec = [int(x) for x in parts]
        if any(x < 0 or x >= Q for x in vec):
            out_of_range += 1
        rows.append(vec)
    arr = np.array(rows, dtype=np.int8)
    return arr, len(rows), out_of_range


def verify_method_a_bitmask(pts: np.ndarray) -> dict[str, Any]:
    """Exact Python big-int coordinate bitmasks over Z_7^7."""
    M = len(pts)
    keys = set()
    dup_count = 0
    B: list[list[int]] = [[0] * Q for _ in range(D)]
    for i in range(M):
        row = pts[i]
        key = 0
        for j in range(D):
            v = int(row[j])
            key = key * Q + v
            B[j][v] |= 1 << i
        if key in keys:
            dup_count += 1
        keys.add(key)

    conflict_vertices = 0
    directed_conflicts = 0
    for i in range(M):
        mask = (1 << M) - 1
        row = pts[i]
        for j in range(D):
            v = int(row[j])
            mask &= B[j][(v - 1) % Q] | B[j][v] | B[j][(v + 1) % Q]
        mask &= ~(1 << i)
        if mask:
            conflict_vertices += 1
            directed_conflicts += mask.bit_count()

    return {
        "unique": len(keys),
        "duplicates": dup_count,
        "conflict_vertices": conflict_vertices,
        "conflict_pairs": directed_conflicts // 2,
        "pass": dup_count == 0 and directed_conflicts == 0,
    }


def verify_method_b_numpy(pts: np.ndarray) -> dict[str, Any]:
    """Independent vectorized chunked all-pairs Lee distance verification."""
    M = len(pts)
    idx = (pts.astype(np.int64) * BASE[None, :]).sum(axis=1)
    dup_count = M - int(np.unique(idx).size)
    p = pts.astype(np.int8)
    conflict_pairs = 0
    chunk = 512
    for i0 in range(0, M, chunk):
        i1 = min(M, i0 + chunk)
        # (chunk, M, D)
        diff = np.abs(p[i0:i1, None, :] - p[None, :, :])
        lee = np.minimum(diff, Q - diff)
        adj = lee.max(axis=2) <= 1  # (i1-i0, M)
        # Keep only strictly upper-triangular pairs (row + i0 < col)
        rows = np.arange(i0, i1)[:, None]
        cols = np.arange(M)[None, :]
        conflict_pairs += int(np.count_nonzero(adj & (rows < cols)))
    return {
        "duplicates": dup_count,
        "conflict_pairs": conflict_pairs,
        "pass": dup_count == 0 and conflict_pairs == 0,
    }


def check_maximality(pts: np.ndarray) -> int:
    """Exact count of uncovered (free) vertices in Z_7^7."""
    covered = np.zeros((Q,) * D, dtype=bool)
    p = pts.astype(np.int64)
    # Build all 3^7 = 2187 offsets in {-1, 0, 1}^7
    shifts = np.array(
        np.meshgrid(*[[-1, 0, 1]] * D, indexing="ij"), dtype=np.int64
    ).reshape(D, -1).T
    cov_flat = covered.ravel()
    # Process in chunks to keep memory modest
    for s in shifts:
        nb = (p + s[None, :]) % Q
        nb_idx = (nb * BASE[None, :]).sum(axis=1)
        cov_flat[nb_idx] = True
    return int(N - np.count_nonzero(cov_flat))


def gf7_rank(vectors: np.ndarray) -> int:
    """Exact Gaussian elimination rank over GF(7)."""
    if len(vectors) == 0:
        return 0
    mat = (vectors.astype(np.int64) % Q).tolist()
    nrows = len(mat)
    ncols = D
    rank = 0
    for col in range(ncols):
        piv = -1
        for r in range(rank, nrows):
            if mat[r][col] != 0:
                piv = r
                break
        if piv < 0:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col], Q - 2, Q)
        row_r = [(x * inv) % Q for x in mat[rank]]
        mat[rank] = row_r
        for r in range(rank + 1, nrows):
            f = mat[r][col]
            if f:
                row = mat[r]
                for c in range(col, ncols):
                    row[c] = (row[c] - f * row_r[c]) % Q
        rank += 1
    return rank


def decode_index(idx: int) -> list[int]:
    out = []
    t = int(idx)
    for _ in range(D):
        out.append(t % Q)
        t //= Q
    return out[::-1]


# Precompute character shell masks once
_GRID = np.arange(N, dtype=np.int64)
_B_WEIGHT = np.zeros(N, dtype=np.int8)
_HW_WEIGHT = np.zeros(N, dtype=np.int8)
_tmp = _GRID.copy()
for _ in range(D):
    _c = _tmp % Q
    _B_WEIGHT += ((_c == 3) | (_c == 4)).astype(np.int8)
    _HW_WEIGHT += (_c != 0).astype(np.int8)
    _tmp //= Q
_B_WEIGHT[0] = -1  # exclude DC
_HW_WEIGHT[0] = -1


def analyze_spectrum_and_structure(pts: np.ndarray) -> dict[str, Any]:
    M = len(pts)
    idx = (pts.astype(np.int64) * BASE[None, :]).sum(axis=1)
    arr = np.zeros((Q,) * D, dtype=np.float64)
    arr.ravel()[idx] = 1.0
    F = np.fft.fftn(arr).ravel() / float(M)
    P = F.real * F.real + F.imag * F.imag
    dc_err = abs(float(F[0].real) - 1.0) + abs(float(F[0].imag))
    parseval = float(P.sum())
    parseval_target = float(N) / float(M)
    parseval_err = abs(parseval - parseval_target)
    if parseval_err > 1e-8 or dc_err > 1e-12:
        raise RuntimeError(f"FFT check failed: dc_err={dc_err}, parseval_err={parseval_err}")

    P_ndc = P[1:]
    sum_p2_ndc = float(P_ndc.sum())
    max_p2 = float(P_ndc.max())
    max_nondc = math.sqrt(max_p2)
    L4_nondc = float(np.sum(P_ndc * P_ndc))
    E_add_times_N_over_M4 = 1.0 + L4_nondc
    E_add_exact_est = E_add_times_N_over_M4 * (float(M) ** 4) / float(N)
    E_add_round = round(E_add_exact_est)
    e_add_int_err = abs(E_add_exact_est - E_add_round)

    # Random baselines
    max_rand = math.sqrt(math.log((N - 1) / 2.0) / float(M))
    L4_rand = 2.0 * float(N - 1) / (float(M) ** 2)
    eff_modes = (sum_p2_ndc * sum_p2_ndc) / L4_nondc if L4_nondc > 0 else 0.0

    # b-shells (repo convention: b = #{j : chi_j in {3,4}}, B_0 = {b=0, chi!=0})
    b_shares = {}
    for b in range(D + 1):
        b_shares[f"b{b}"] = float(P[_B_WEIGHT == b].sum() / sum_p2_ndc)
    hw1_share = float(P[_HW_WEIGHT == 1].sum() / sum_p2_ndc)

    # Top 8 distinct modes (keeping canonical rep idx < -idx mod 7^7)
    order = np.argsort(P_ndc)[::-1]
    top_modes = []
    seen_neg = set()
    for o in order:
        mi = int(o) + 1
        vec = decode_index(mi)
        neg_vec = [(-x) % Q for x in vec]
        key = min(tuple(vec), tuple(neg_vec))
        if key in seen_neg:
            continue
        seen_neg.add(key)
        top_modes.append({
            "mode": vec,
            "amp": math.sqrt(float(P[mi])),
            "b": int(_B_WEIGHT[mi]),
            "hw": int(_HW_WEIGHT[mi]),
        })
        if len(top_modes) >= 8:
            break

    # Heavy-mode GF(7) ranks
    heavy_ranks = {}
    heavy_counts = {}
    for thr in [0.50, 0.30, 0.20, 0.15, 0.10]:
        sel = np.nonzero(P >= thr * thr)[0]
        sel = sel[sel > 0]
        vecs = np.array([decode_index(int(k)) for k in sel], dtype=np.int8) if sel.size else np.zeros((0, D), dtype=np.int8)
        heavy_counts[f"@{thr:.2f}"] = int(sel.size)
        heavy_ranks[f"@{thr:.2f}"] = gf7_rank(vecs)

    # Function-graph coordinates & 1D slice histograms
    func_coords = []
    slice_min = N
    slice_max = 0
    slice_hists = []
    for j in range(D):
        other = [k for k in range(D) if k != j]
        ob = np.array([Q ** (D - 2 - t) for t in range(D - 1)], dtype=np.int64)
        proj = (pts[:, other].astype(np.int64) * ob[None, :]).sum(axis=1)
        if np.unique(proj).size == M:
            func_coords.append(j)
        cnts = np.bincount(pts[:, j].astype(np.int64), minlength=Q).tolist()
        slice_hists.append(cnts)
        slice_min = min(slice_min, min(cnts))
        slice_max = max(slice_max, max(cnts))

    # Count modes above thresholds (single-mode count out of 823,542)
    modes_gt = {
        "gt_0.50": int(np.count_nonzero(P_ndc >= 0.50 ** 2)),
        "gt_0.40": int(np.count_nonzero(P_ndc >= 0.40 ** 2)),
        "gt_0.30": int(np.count_nonzero(P_ndc >= 0.30 ** 2)),
        "gt_0.20": int(np.count_nonzero(P_ndc >= 0.20 ** 2)),
        "gt_0.15": int(np.count_nonzero(P_ndc >= 0.15 ** 2)),
        "gt_0.10": int(np.count_nonzero(P_ndc >= 0.10 ** 2)),
    }

    return {
        "M": M,
        "rate": float(M ** (1.0 / D)),
        "dc_err": dc_err,
        "parseval_err": parseval_err,
        "max_abs_xhat_over_M": max_nondc,
        "max_over_rand": max_nondc / max_rand,
        "max_rand_baseline": max_rand,
        "L4_nondc": L4_nondc,
        "L4_over_rand": L4_nondc / L4_rand,
        "L4_rand_baseline": L4_rand,
        "E_add_times_N_over_M4": E_add_times_N_over_M4,
        "E_add_int": int(E_add_round),
        "E_add_int_err": e_add_int_err,
        "eff_modes": eff_modes,
        "eff_mode_frac": eff_modes / float(N - 1),
        "B0_share": b_shares["b0"],
        "b1_share": b_shares["b1"],
        "b_shells": b_shares,
        "hw1_share": hw1_share,
        "modes_gt": modes_gt,
        "heavy_counts": heavy_counts,
        "heavy_ranks": heavy_ranks,
        "top_modes": top_modes,
        "func_coords": func_coords,
        "slice_min": slice_min,
        "slice_max": slice_max,
        "slice_hists": slice_hists,
    }


def verify_one(label: str, path: pathlib.Path, check_max: bool = True) -> dict[str, Any]:
    pts, parsed, oor = load_coords(path)
    va = verify_method_a_bitmask(pts)
    vb = verify_method_b_numpy(pts)
    ok = (oor == 0) and va["pass"] and vb["pass"] and (va["unique"] == parsed)
    if not ok:
        raise AssertionError(f"Verification FAILED on {label} ({path}): oor={oor}, A={va}, B={vb}")
    uncovered = check_maximality(pts) if check_max else None
    spec = analyze_spectrum_and_structure(pts)
    return {
        "label": label,
        "file": str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path),
        "sha256": sha256_file(path),
        "parsed": parsed,
        "out_of_range": oor,
        "method_a": va,
        "method_b": vb,
        "verified_pass": ok,
        "uncovered_vertices": uncovered,
        "is_maximal": (uncovered == 0) if uncovered is not None else None,
        **spec,
    }


def main() -> None:
    t0 = time.time()
    repo_root = ROOT.parents[6]
    baseline_specs = [
        ("baseline_staged_3686", repo_root / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
        ("baseline_staged_3670_func", repo_root / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
        ("baseline_p4w05_flat_3686", repo_root / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w05/witness_best_flat_3686.txt"),
        ("baseline_p4w05_twist_3670", repo_root / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w05/witness_lowrank_twist_3670.txt"),
        ("baseline_p4w05_flat_3564", repo_root / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w05/witness_best_flat_3564.txt"),
    ]

    # Collect our saved witness_*.txt files deterministically
    new_files = sorted(ROOT.glob("witness_*.txt"))
    if len(sys.argv) > 1 and sys.argv[1] == "--new-only":
        baseline_specs = []

    baselines = []
    for lbl, p in baseline_specs:
        if p.exists():
            baselines.append(verify_one(lbl, p, check_max=True))

    new_witnesses = []
    for p in new_files:
        new_witnesses.append(verify_one(p.stem, p, check_max=True))

    # Build Pareto frontier by size tier across new witnesses
    tiers = [3500, 3530, 3564, 3600, 3650, 3670, 3686]
    frontier: dict[str, Any] = {}
    all_recs = baselines + new_witnesses
    for T in tiers:
        elig_new = [w for w in new_witnesses if w["M"] >= T]
        elig_all = [w for w in all_recs if w["M"] >= T]
        if elig_all:
            bm = min(elig_all, key=lambda w: (w["max_abs_xhat_over_M"], w["L4_nondc"]))
            bl = min(elig_all, key=lambda w: (w["L4_nondc"], w["max_abs_xhat_over_M"]))
            entry: dict[str, Any] = {
                "overall_min_max": {"label": bm["label"], "M": bm["M"], "max": bm["max_abs_xhat_over_M"], "L4": bm["L4_nondc"]},
                "overall_min_L4": {"label": bl["label"], "M": bl["M"], "max": bl["max_abs_xhat_over_M"], "L4": bl["L4_nondc"]},
            }
            if elig_new:
                nm = min(elig_new, key=lambda w: (w["max_abs_xhat_over_M"], w["L4_nondc"]))
                nl = min(elig_new, key=lambda w: (w["L4_nondc"], w["max_abs_xhat_over_M"]))
                entry["new_min_max"] = {"label": nm["label"], "M": nm["M"], "max": nm["max_abs_xhat_over_M"], "L4": nm["L4_nondc"]}
                entry["new_min_L4"] = {"label": nl["label"], "M": nl["M"], "max": nl["max_abs_xhat_over_M"], "L4": nl["L4_nondc"]}
            frontier[f"M>={T}"] = entry

    out = {
        "agent": "r2_p4_w12",
        "pod": "pod4_witness",
        "graph": "C_7^{boxtimes 7}",
        "N": N,
        "elapsed_sec": round(time.time() - t0, 3),
        "n_baselines_verified": len(baselines),
        "n_new_witnesses_verified": len(new_witnesses),
        "all_passed": all(r["verified_pass"] for r in all_recs),
        "frontier_by_tier": frontier,
        "baselines": baselines,
        "new_witnesses": new_witnesses,
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
