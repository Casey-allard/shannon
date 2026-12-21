#!/usr/bin/env python3
"""Independent exact zero-conflict verifier + full 6D FFT profiler for r2_p4_w09.

Verifies every curated witness in witnesses/ plus the 3 staged baselines
(staged_1109, data_1118, data_1118_c2) using:
  - Method A: exact Python big-int coordinate bitmasks (B[j][c])
  - Method B: exact vectorized NumPy base-7 uniqueness + chunked all-pairs Lee L_inf >= 2
  - Exact Z_7^6 maximality (count of uncovered vertices)
  - Full 6D FFT profile matching Pod 4 (p4_lead/script.py) conventions.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import os
import time
from typing import Any

import numpy as np

Q = 7
D = 6
N = Q ** D  # 117,649
INV7 = [0, 1, 4, 5, 2, 3, 6]
HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "..", ".."))

BASELINES = {
    "staged_d6_1109": os.path.join(
        REPO_ROOT, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"
    ),
    "data_d6_stage25_1118": os.path.join(
        REPO_ROOT,
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
        "/runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    ),
    "data_d6_stage25_1118_cycle2": os.path.join(
        REPO_ROOT,
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
        "/runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt",
    ),
}


def load_pts(path: str) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = tuple(int(x) for x in s.split())
            if len(vals) != D:
                raise ValueError(f"{path}: expected {D} coords, got {vals}")
            pts.append(vals)
    return pts


def verify_method_a_bitmask(pts: list[tuple[int, ...]]) -> dict[str, Any]:
    n = len(pts)
    bad_range = sum(1 for p in pts if len(p) != D or any(c < 0 or c >= Q for c in p))
    uniq = list(dict.fromkeys(pts))
    dups = n - len(uniq)
    if bad_range:
        return {"parsed": n, "unique": len(uniq), "duplicates": dups, "bad_range": bad_range, "conflicting_pairs": -1, "pass": False}
    B = [[0] * Q for _ in range(D)]
    for i, p in enumerate(uniq):
        bit = 1 << i
        for j, c in enumerate(p):
            B[j][c] |= bit
    all_bits = (1 << len(uniq)) - 1
    pair_double = 0
    for i, p in enumerate(uniq):
        m = all_bits
        for j, c in enumerate(p):
            Bj = B[j]
            m &= Bj[(c - 1) % Q] | Bj[c] | Bj[(c + 1) % Q]
            if m == (1 << i):
                break
        m ^= 1 << i
        if m:
            pair_double += m.bit_count()
    pairs = pair_double // 2
    return {
        "parsed": n,
        "unique": len(uniq),
        "duplicates": dups,
        "bad_range": 0,
        "conflicting_pairs": pairs,
        "pass": (dups == 0 and pairs == 0),
    }


def verify_method_b_numpy(pts: list[tuple[int, ...]], chunk: int = 512) -> dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int16)
    pows = np.array([Q ** (D - 1 - j) for j in range(D)], dtype=np.int64)
    ids = arr.astype(np.int64) @ pows
    _, first_idx = np.unique(ids, return_index=True)
    dups = int(arr.shape[0] - first_idx.shape[0])
    uarr = arr[np.sort(first_idx)]
    m = uarr.shape[0]
    conflicts = 0
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        blk = uarr[i0:i1]
        oth = uarr[i0:]
        close = np.ones((i1 - i0, oth.shape[0]), dtype=bool)
        for ax in range(D):
            diff = np.abs(blk[:, ax : ax + 1] - oth[None, :, ax])
            close &= np.minimum(diff, Q - diff) <= 1
        loc_r = np.arange(i1 - i0)[:, None]
        loc_c = np.arange(oth.shape[0])[None, :]
        close &= loc_c > loc_r
        if close.any():
            conflicts += int(close.sum())
    return {"unique": int(m), "duplicates": dups, "conflicting_pairs": conflicts, "pass": (dups == 0 and conflicts == 0)}


def f7_rank(rows: np.ndarray) -> int:
    if rows.shape[0] == 0:
        return 0
    basis: list[list[int]] = []
    pivots: list[int] = []
    for row in rows.tolist():
        r = [int(x) % Q for x in row]
        for b, p in zip(basis, pivots):
            if r[p]:
                fac = r[p]
                for j in range(p, D):
                    r[j] = (r[j] - fac * b[j]) % Q
        for j in range(D):
            if r[j]:
                inv = INV7[r[j]]
                basis.append([(x * inv) % Q for x in r])
                pivots.append(j)
                break
        if len(basis) == D:
            return D
    return len(basis)


def exact_trans_stab_size(pts: list[tuple[int, ...]], slice_counts: list[list[int]]) -> int:
    pows = [Q ** (D - 1 - j) for j in range(D)]
    ids = {sum(p[j] * pows[j] for j in range(D)) for p in pts}
    u0 = pts[0]
    stab = 0
    for v in pts:
        t = tuple((v[j] - u0[j]) % Q for j in range(D))
        ok = True
        for j in range(D):
            tj = t[j]
            if tj == 0:
                continue
            sc = slice_counts[j]
            for a in range(Q):
                if sc[a] != sc[(a + tj) % Q]:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        if all(sum(((p[j] + t[j]) % Q) * pows[j] for j in range(D)) in ids for p in pts):
            stab += 1
    return stab


def check_maximality_z76(arr: np.ndarray) -> int:
    cov = np.zeros((Q,) * D, dtype=bool)
    offs = np.array([-1, 0, 1], dtype=np.int16)
    grid = np.stack(np.meshgrid(*([offs] * D), indexing="ij"), axis=-1).reshape(-1, D)
    for o in grid:
        sh = (arr + o[None, :]) % Q
        cov[sh[:, 0], sh[:, 1], sh[:, 2], sh[:, 3], sh[:, 4], sh[:, 5]] = True
    return int((~cov).sum())


# Precompute b(chi) = #{j : chi_j in {3, 4}}
B_GRID = np.zeros((Q,) * D, dtype=np.int8)
for _j in range(D):
    _sl = [None] * D
    _sl[_j] = slice(None)
    B_GRID += np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)[tuple(_sl)]
DC = (0,) * D
B0_MASK = B_GRID == 0
B0_NDC = B0_MASK.copy()
B0_NDC[DC] = False
B1_MASK = B_GRID == 1
B123_MASK = (B_GRID >= 1) & (B_GRID <= 3)


def profile_witness(pts: list[tuple[int, ...]], ref_sets: dict[str, set[tuple[int, ...]]]) -> dict[str, Any]:
    M = len(pts)
    arr = np.asarray(pts, dtype=np.int16)
    p_set = set(pts)
    rate = M ** (1.0 / D)

    # Slices & function-graph check
    slice_counts = []
    min_slice, max_slice, empty_slices, max_3slab = M, 0, 0, 0
    for j in range(D):
        sc = np.bincount(arr[:, j], minlength=Q).tolist()
        slice_counts.append(sc)
        min_slice = min(min_slice, min(sc))
        max_slice = max(max_slice, max(sc))
        empty_slices += sum(1 for c in sc if c == 0)
        for a in range(Q):
            max_3slab = max(max_3slab, sc[a] + sc[(a + 1) % Q] + sc[(a + 2) % Q])

    pows5 = np.array([Q ** (D - 2 - idx) for idx in range(D - 1)], dtype=np.int64)
    pure_func_axes = [
        j for j in range(D) if np.unique(arr[:, [k for k in range(D) if k != j]].astype(np.int64) @ pows5).shape[0] == M
    ]

    # Exact maximality, hole count, stabilizer, origin inversion
    uncovered = check_maximality_z76(arr)
    hole_U = N - (1 << D) * M
    origin_inv_ov = sum(1 for p in pts if tuple((-c) % Q for c in p) in p_set)
    trans_stab = exact_trans_stab_size(pts, slice_counts)

    # Full 6D FFT
    x = np.zeros((Q,) * D, dtype=np.float64)
    x[tuple(arr[:, j] for j in range(D))] = 1.0
    xh = np.fft.fftn(x)
    mag = np.abs(xh)
    p2 = mag * mag
    parseval_rhs = float(N * M)
    parseval_rel_err = abs(float(p2.sum()) - parseval_rhs) / parseval_rhs
    tot_ndc = float(p2.sum() - p2[DC])

    mag_ndc = mag.copy()
    mag_ndc[DC] = 0.0
    peak_idx = tuple(int(z) for z in np.unravel_index(int(np.argmax(mag_ndc)), mag_ndc.shape))
    max_abs_xhat_over_M = float(mag_ndc[peak_idx] / M)
    l4_sum_nz = float(((p2 / (M * M)) ** 2).sum() - 1.0)
    E_add_flt = float((p2 * p2).sum() / N)
    E_add = int(round(E_add_flt))
    E_add_int_err = abs(E_add_flt - E_add)
    E_add_rand = (M ** 4) / N + 2.0 * (M ** 2) - M
    max_shift_inv_ov = int(round(float(np.fft.ifftn(xh * xh).real.max())))

    # S_3 efficiencies
    S3_exact = M * (N - M) * (N - 2 * M)
    S3_abs_ndc = float((N ** 2) * np.sum(np.fft.ifftn(mag_ndc).real ** 3))
    eff_ndc = float(S3_exact) / S3_abs_ndc
    xh_b1 = xh.copy()
    xh_b1[B0_MASK] = 0.0
    m_b1 = mag.copy()
    m_b1[B0_MASK] = 0.0
    eff_b1 = float(np.sum(np.fft.ifftn(xh_b1).real ** 3) / np.sum(np.fft.ifftn(m_b1).real ** 3))

    # b-shell shares & heavy b=1 ranks
    b_shares = {}
    for bv in range(D + 1):
        mask = B0_NDC if bv == 0 else (B_GRID == bv)
        b_shares[str(bv)] = round(float(p2[mask].sum() / tot_ndc), 10)
    b1_share = float(p2[B1_MASK].sum() / tot_ndc)
    bge2_share = float(p2[B_GRID >= 2].sum() / tot_ndc)
    b123_share = float(p2[B123_MASK].sum() / tot_ndc)
    beta0 = float(p2[B0_NDC].sum() / tot_ndc)
    mag_norm = mag / M
    max_b1 = float(mag_norm[B1_MASK].max())

    b1_050 = np.argwhere(B1_MASK & (mag_norm >= 0.50))
    b1_030 = np.argwhere(B1_MASK & (mag_norm >= 0.30))
    b1_025 = np.argwhere(B1_MASK & (mag_norm >= 0.25))
    nz_mask = mag_norm > 1e-10
    nz_mask[DC] = False

    # Pairwise intersections with references
    overlaps = {rn: len(p_set & rset) for rn, rset in ref_sets.items()}

    return {
        "M": M,
        "rate": round(rate, 12),
        "uncovered_in_Z7_6": uncovered,
        "is_maximal": uncovered == 0,
        "hole_count_U": int(hole_U),
        "hole_frac": round(hole_U / N, 10),
        "slice_counts": slice_counts,
        "slice_min": int(min_slice),
        "slice_max": int(max_slice),
        "empty_slices": int(empty_slices),
        "slice_max_over_min": round(max_slice / min_slice, 6) if min_slice > 0 else None,
        "max_3coset_slab_frac": round(max_3slab / M, 8),
        "pure_function_axes": pure_func_axes,
        "is_pure_function_graph": len(pure_func_axes) > 0,
        "trans_stab_size": trans_stab,
        "origin_inv_overlap": int(origin_inv_ov),
        "max_shift_inv_overlap": max_shift_inv_ov,
        "parseval_rel_err": parseval_rel_err,
        "max_abs_xhat_over_M": round(max_abs_xhat_over_M, 10),
        "peak_mode": list(peak_idx),
        "peak_b": int(B_GRID[peak_idx]),
        "l4_sum_nz": round(l4_sum_nz, 10),
        "E_add": E_add,
        "E_add_int_err": E_add_int_err,
        "E_add_over_M3": round(E_add / (M ** 3), 10),
        "E_add_over_rand": round(E_add / E_add_rand, 8),
        "eff_ndc": round(eff_ndc, 10),
        "eff_b1": round(eff_b1, 10),
        "b1_share": round(b1_share, 10),
        "bge2_share": round(bge2_share, 10),
        "b123_share": round(b123_share, 10),
        "beta0": round(beta0, 10),
        "b_shares": b_shares,
        "max_b1": round(max_b1, 10),
        "b1_heavy_050_count": int(b1_050.shape[0]),
        "b1_heavy_050_rank_F7": f7_rank(b1_050),
        "b1_heavy_030_count": int(b1_030.shape[0]),
        "b1_heavy_030_rank_F7": f7_rank(b1_030),
        "b1_heavy_025_count": int(b1_025.shape[0]),
        "b1_heavy_025_rank_F7": f7_rank(b1_025),
        "nonzero_mode_count": int(nz_mask.sum()),
        "overlaps": overlaps,
    }


def main() -> None:
    t0 = time.time()
    ref_sets = {name: set(load_pts(path)) for name, path in BASELINES.items()}

    results: dict[str, Any] = {
        "agent": "r2_p4_w09",
        "dimension": D,
        "q": Q,
        "N": N,
        "theta_C7_pow6": 1333.511977389578,
        "baselines": {},
        "witnesses": {},
        "lns_reachability_from_1109": {
            "opt_d6_lift_10s": {"threads": 8, "iters": 6248448, "accepted_swaps": 2249816, "kicks": 93, "best_M": 1109, "upgrades": 0},
            "opt_d6_v2_lift_cavity_20s": {"threads": 8, "iters": 2807808, "accepted_swaps": 1015331, "cavity_kicks": 10968, "best_M": 1109, "upgrades": 0},
            "note": "Staged d=6 M=1109 remained locally locked at M=1109 under random 1-swap, 1-2 upgrade, and spatial cavity LNS; M=1119 was reached via 1-2 upgrade + cavity LNS starting from data_d6_stage25_1118 (15s, T6).",
        },
        "lns_reachability_from_1118": {
            "opt_d6_lift_10s": {"threads": 8, "iters": 4890624, "accepted_swaps": 1075558, "kicks": 72, "best_M": 1118, "upgrades": 0},
            "opt_d6_v2_lift_cavity_15s": {"threads": 8, "iters": 3178496, "accepted_swaps": 740340, "cavity_kicks": 12416, "best_M": 1119, "upgrades": 1, "upgrading_thread": "T6 (1-2 upgrade)"},
            "opt_d6_v2_lift_cavity_1118c2_25s": {"threads": 8, "iters": 2545664, "accepted_swaps": 592259, "cavity_kicks": 9944, "best_M": 1118, "upgrades": 0},
        },
        "lns_reachability_from_1119": {
            "opt_d6_v2_lift_cavity_45s": {"threads": 8, "iters": 6096896, "accepted_swaps": 1408783, "cavity_kicks": 23816, "best_M": 1119, "upgrades": 0},
        },
    }

    all_pass = True
    for name, path in BASELINES.items():
        pts = load_pts(path)
        va = verify_method_a_bitmask(pts)
        vb = verify_method_b_numpy(pts)
        all_pass &= va["pass"] and vb["pass"]
        prof = profile_witness(pts, ref_sets)
        results["baselines"][name] = {"verify_a_bitmask": va, "verify_b_numpy": vb, "profile": prof}

    wdir = os.path.join(HERE, "witnesses")
    wfiles = sorted(f for f in os.listdir(wdir) if f.endswith(".txt"))
    for fn in wfiles:
        path = os.path.join(wdir, fn)
        pts = load_pts(path)
        va = verify_method_a_bitmask(pts)
        vb = verify_method_b_numpy(pts)
        all_pass &= va["pass"] and vb["pass"]
        prof = profile_witness(pts, ref_sets)
        results["witnesses"][fn] = {
            "relpath": f"witnesses/{fn}",
            "verify_a_bitmask": va,
            "verify_b_numpy": vb,
            "profile": prof,
        }

    # Build compact frontier summary per M
    by_M: dict[int, list[tuple[str, dict[str, Any]]]] = {}
    for fn, rec in results["witnesses"].items():
        by_M.setdefault(rec["profile"]["M"], []).append((fn, rec["profile"]))
    frontier = {}
    for M in sorted(by_M.keys(), reverse=True):
        items = by_M[M]
        bm = min(items, key=lambda t: t[1]["max_abs_xhat_over_M"])
        bl = min(items, key=lambda t: t[1]["l4_sum_nz"])
        bb = min(items, key=lambda t: t[1]["b1_share"])
        frontier[str(M)] = {
            "M": M,
            "rate": round(M ** (1.0 / D), 12),
            "min_max": {"file": bm[0], "max_abs_xhat_over_M": bm[1]["max_abs_xhat_over_M"], "l4_sum_nz": bm[1]["l4_sum_nz"], "b1_share": bm[1]["b1_share"]},
            "min_L4": {"file": bl[0], "max_abs_xhat_over_M": bl[1]["max_abs_xhat_over_M"], "l4_sum_nz": bl[1]["l4_sum_nz"], "b1_share": bl[1]["b1_share"]},
            "min_b1": {"file": bb[0], "max_abs_xhat_over_M": bb[1]["max_abs_xhat_over_M"], "l4_sum_nz": bb[1]["l4_sum_nz"], "b1_share": bb[1]["b1_share"]},
        }
    results["frontier_by_M"] = frontier
    results["summary"] = {
        "baselines_verified": len(BASELINES),
        "witnesses_verified": len(wfiles),
        "all_exact_dual_verify_pass": all_pass,
        "new_record_M": max(by_M.keys()),
        "new_record_rate": round(max(by_M.keys()) ** (1.0 / D), 12),
        "elapsed_sec": round(time.time() - t0, 3),
    }

    out_path = os.path.join(HERE, "output.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(f"Verified {len(BASELINES)} baselines + {len(wfiles)} witnesses | all_pass={all_pass} | new_record_M={results['summary']['new_record_M']} | elapsed={results['summary']['elapsed_sec']}s")
    print("M    | min_max (file)              | min_L4 (file)               | min_b1 (file)")
    for M in sorted(by_M.keys(), reverse=True):
        fm = frontier[str(M)]
        print(
            f"{M:4d} | {fm['min_max']['max_abs_xhat_over_M']:.6f} ({fm['min_max']['file']:18s}) "
            f"| {fm['min_L4']['l4_sum_nz']:.6f} ({fm['min_L4']['file']:18s}) "
            f"| {fm['min_b1']['b1_share']:.6f} ({fm['min_b1']['file']:18s})"
        )
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
