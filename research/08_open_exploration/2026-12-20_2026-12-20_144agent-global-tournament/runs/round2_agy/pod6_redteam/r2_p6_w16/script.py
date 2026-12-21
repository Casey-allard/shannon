#!/usr/bin/env python3
"""Standalone fast exact double-method verifier for Pod 4 Round-2 witnesses & CE library.

Built by r2_p6_w16 (pod6_redteam) for zero-shared-code re-verification at sync.
Dependencies: Python stdlib + numpy only (zero imports from Pod 4 or any other pod).

Exact checks implemented:
  1. Strict parser + sha256 provenance:
     - JSON coordinate lists (keys: vertices/points/code/independent_set or raw list)
     - Whitespace/comma-separated coordinate text files (# and // comments allowed)
     - Single-integer big-endian base-q encoded coordinate lines (when q, d are known)
     - Rejects duplicates, out-of-range coordinates, malformed rows, size mismatches
  2. Method A — Exact Python big-int coordinate bitmasks over C_q^{⊠d} (and general graphs)
  3. Method B — Exact vectorized NumPy chunked all-pairs Lee distance (early-exit per axis,
     int16/int32 safe, upper-triangular tiling, exact base-q/tuple uniqueness)
  4. Exact separable axis-by-axis dilation maximality in C_q^{⊠d} (d rolls of (q,)*d bool
     tensor — ~500x faster than naive 3^d stamping) + free-vertex witness extraction
  5. Full q^d FFT spectral statistics (Parseval identity residual, max|xhat|/M, L4,
     exact integer E_add and E_add/rand, S3 non-DC & B>=1 phase efficiencies, canonical
     b(chi) Hamming shells for q=7, beta0, exact F_p ranks of heavy b=1 and all-nz modes,
     exact max shift-inversion overlap, 1D slice histograms, 3-coset slab max, pure
     function-graph axes, disjoint 2^d-cube hole count U, exact translation stabilizer)
  6. General graph / Gate v8 CE library exact double-method verifier (K_2, Kbar_2..4,
     P_3, C_4, P_6, C_5, C_7, Cbar_7, C_9, Cbar_9, C_11, C_13, Pet, Petbar, C_5^2,
     C_7^2, C_9^2, C_11^2, C_13^2, C_7⊠Cbar_7, Cbar_7⊔K_1, Paley(17), Haemers G_27)
     plus exact co-homomorphism verifier (G <= H).
  7. Adversarial fault-injection self-tests proving both methods catch every fault class.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
MAX_GRID_SIZE_DEFAULT = 20_000_000  # covers 7^8 = 5,764,801 comfortably

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# Staged read-only record codes specified in the Round-2 AGY brief
STAGED_RECORDS: list[dict[str, Any]] = [
    {
        "id": "staged_d4_108",
        "q": 7,
        "d": 4,
        "expected_size": 108,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    },
    {
        "id": "staged_d5_367",
        "q": 7,
        "d": 5,
        "expected_size": 367,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    },
    {
        "id": "staged_d6_1109",
        "q": 7,
        "d": 6,
        "expected_size": 1109,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    },
    {
        "id": "data_d6_1118",
        "q": 7,
        "d": 6,
        "expected_size": 1118,
        "path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    },
    {
        "id": "staged_d7_3670",
        "q": 7,
        "d": 7,
        "expected_size": 3670,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
    },
    {
        "id": "staged_d7_3686",
        "q": 7,
        "d": 7,
        "expected_size": 3686,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
    },
    {
        "id": "data_d8_12143",
        "q": 7,
        "d": 8,
        "expected_size": 12143,
        "path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_stage21_12143.txt",
    },
]

_INT_RE = re.compile(r"^-?\d+$")
_SPLIT_RE = re.compile(r"[\s,;]+")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    k = 5
    while k * k <= n:
        if n % k == 0 or n % (k + 2) == 0:
            return False
        k += 6
    return True


def _decode_base_q(val: int, q: int, d: int) -> tuple[int, ...] | None:
    if val < 0 or val >= q**d:
        return None
    out = [0] * d
    x = val
    for j in range(d - 1, -1, -1):
        out[j] = x % q
        x //= q
    return tuple(out)


def parse_witness_bytes(
    raw: bytes,
    suffix: str,
    q: int | None = None,
    d: int | None = None,
) -> dict[str, Any]:
    """Strictly parse explicit witness coordinates from JSON or text bytes."""
    file_sha = sha256_bytes(raw)
    text = raw.decode("utf-8", errors="replace")
    parsed: list[tuple[int, ...]] = []
    malformed = 0
    out_of_range = 0
    inferred_q = q
    inferred_d = d
    fmt = "unknown"

    if suffix.lower() == ".json":
        fmt = "json"
        obj = json.loads(text)
        rows = None
        if isinstance(obj, dict):
            if inferred_q is None and isinstance(obj.get("q"), int) and not isinstance(obj.get("q"), bool):
                inferred_q = int(obj["q"])
            if inferred_d is None and isinstance(obj.get("d"), int) and not isinstance(obj.get("d"), bool):
                inferred_d = int(obj["d"])
            for key in ("vertices", "points", "code", "independent_set", "coords"):
                if key in obj and isinstance(obj[key], list):
                    rows = obj[key]
                    break
        elif isinstance(obj, list):
            rows = obj
        if rows is None:
            return {
                "sha256": file_sha,
                "format": fmt,
                "parse_ok": False,
                "error": "no vertex list found in JSON",
                "q": inferred_q,
                "d": inferred_d,
                "pts": [],
            }
        for item in rows:
            if isinstance(item, (list, tuple)):
                if not all(isinstance(v, int) and not isinstance(v, bool) for v in item):
                    malformed += 1
                    continue
                tup = tuple(int(v) for v in item)
                if inferred_d is None:
                    inferred_d = len(tup)
                if len(tup) != inferred_d:
                    malformed += 1
                    continue
                parsed.append(tup)
            elif isinstance(item, int) and not isinstance(item, bool):
                if inferred_q is None or inferred_d is None:
                    malformed += 1
                    continue
                tup = _decode_base_q(int(item), inferred_q, inferred_d)
                if tup is None:
                    out_of_range += 1
                    continue
                parsed.append(tup)
            else:
                malformed += 1
    else:
        fmt = "text_coords"
        single_int_lines = False
        for line in text.splitlines():
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("//"):
                continue
            # Strip trailing inline comment
            if "#" in s:
                s = s.split("#", 1)[0].strip()
                if not s:
                    continue
            # Strip optional surrounding brackets/parens
            s_clean = s.strip("[]()")
            toks = [t for t in _SPLIT_RE.split(s_clean) if t]
            if not toks:
                continue
            if not all(_INT_RE.match(t) for t in toks):
                malformed += 1
                continue
            vals = [int(t) for t in toks]
            if len(vals) == 1 and (inferred_d is None or inferred_d > 1):
                if inferred_q is None or inferred_d is None:
                    malformed += 1
                    continue
                single_int_lines = True
                tup = _decode_base_q(vals[0], inferred_q, inferred_d)
                if tup is None:
                    out_of_range += 1
                    continue
                parsed.append(tup)
            else:
                tup = tuple(vals)
                if inferred_d is None:
                    inferred_d = len(tup)
                if len(tup) != inferred_d:
                    malformed += 1
                    continue
                parsed.append(tup)
        if single_int_lines:
            fmt = "text_base_q"

    if inferred_q is None:
        inferred_q = 7

    # Exact range check in [0, q)
    valid_pts: list[tuple[int, ...]] = []
    for tup in parsed:
        if all(0 <= c < inferred_q for c in tup):
            valid_pts.append(tup)
        else:
            out_of_range += 1

    # Exact uniqueness via Python tuples (zero hash-collision risk)
    seen: set[tuple[int, ...]] = set()
    unique_pts: list[tuple[int, ...]] = []
    duplicates = 0
    for tup in valid_pts:
        if tup in seen:
            duplicates += 1
        else:
            seen.add(tup)
            unique_pts.append(tup)

    return {
        "sha256": file_sha,
        "format": fmt,
        "parse_ok": (
            inferred_d is not None
            and inferred_d >= 1
            and inferred_q >= 3
            and malformed == 0
            and out_of_range == 0
        ),
        "q": inferred_q,
        "d": inferred_d,
        "parsed_count": len(parsed),
        "valid_range_count": len(valid_pts),
        "unique_count": len(unique_pts),
        "duplicate_count": duplicates,
        "out_of_range_count": out_of_range,
        "malformed_count": malformed,
        "pts": unique_pts,
    }


def parse_witness_file(path: Path, q: int | None = None, d: int | None = None) -> dict[str, Any]:
    raw = path.read_bytes()
    res = parse_witness_bytes(raw, path.suffix, q=q, d=d)
    res["path"] = str(path)
    return res


def _encode_exact_ids(pts: list[tuple[int, ...]], q: int, d: int) -> list[int]:
    pows = [q ** (d - 1 - j) for j in range(d)]
    return [sum(p[j] * pows[j] for j in range(d)) for p in pts]


def verify_bitmask_exact(
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    max_samples: int = 10,
) -> dict[str, Any]:
    """Method A: exact Python big-int coordinate bitmasks over C_q^{⊠d}."""
    t0 = time.perf_counter()
    m = len(pts)
    ids = _encode_exact_ids(pts, q, d)
    unique_ids = len(set(ids))
    duplicates = m - unique_ids

    # Build B[j][a] = bitmask of vertex indices i with pts[i][j] == a
    B = [[0] * q for _ in range(d)]
    for i, p in enumerate(pts):
        bit = 1 << i
        for j in range(d):
            B[j][p[j]] |= bit

    # Precompute closed-neighborhood masks per coordinate value: B[j][a-1]|B[j][a]|B[j][a+1]
    N = [[B[j][(a - 1) % q] | B[j][a] | B[j][(a + 1) % q] for a in range(q)] for j in range(d)]

    conflicts = 0
    samples: list[list[int]] = []
    # Check each unordered pair {k, i} with k < i by masking with (1 << i) - 1
    for i, p in enumerate(pts):
        mask = (1 << i) - 1
        if mask == 0:
            continue
        for j in range(d):
            mask &= N[j][p[j]]
            if mask == 0:
                break
        if mask:
            conflicts += mask.bit_count()
            while mask and len(samples) < max_samples:
                lsb = mask & -mask
                k = lsb.bit_length() - 1
                samples.append([k, i])
                mask ^= lsb

    elapsed = time.perf_counter() - t0
    return {
        "method": "bigint_bitmask",
        "unique": unique_ids,
        "duplicates": duplicates,
        "conflicting_pairs": conflicts,
        "sample_conflicts": samples,
        "pass": (duplicates == 0 and conflicts == 0),
        "seconds": round(elapsed, 6),
    }


def verify_lee_chunked(
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    chunk_size: int = 512,
    max_samples: int = 10,
) -> dict[str, Any]:
    """Method B: exact vectorized NumPy chunked all-pairs Lee distance with early exit."""
    t0 = time.perf_counter()
    m = len(pts)
    if m == 0:
        return {
            "method": "numpy_chunked_lee",
            "unique": 0,
            "duplicates": 0,
            "conflicting_pairs": 0,
            "sample_conflicts": [],
            "pass": True,
            "seconds": round(time.perf_counter() - t0, 6),
        }

    dtype = np.int16 if q <= 16383 else np.int32
    arr = np.asarray(pts, dtype=dtype)

    # Independent uniqueness check via sorted int64 base-q encoding (fallback to tuples if overflow)
    if q**d < (1 << 62):
        pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
        enc = arr.astype(np.int64) @ pows
        unique_cnt = int(np.unique(enc).shape[0])
    else:
        unique_cnt = len({tuple(row) for row in arr.tolist()})
    duplicates = m - unique_cnt

    # Upper-triangular tile scan with per-coordinate boolean early exit
    q_minus_1 = q - 1
    conflicts = 0
    samples: list[list[int]] = []
    # Transpose columns for contiguous cache-friendly slicing: cols[j] shape (m,)
    cols = [np.ascontiguousarray(arr[:, j]) for j in range(d)]

    for r0 in range(0, m, chunk_size):
        r1 = min(r0 + chunk_size, m)
        nr = r1 - r0
        for c0 in range(r0, m, chunk_size):
            c1 = min(c0 + chunk_size, m)
            nc = c1 - c0
            if r0 == c0:
                conf = np.triu(np.ones((nr, nc), dtype=bool), k=1)
            else:
                conf = np.ones((nr, nc), dtype=bool)
            if not conf.any():
                continue
            for j in range(d):
                col = cols[j]
                dj = np.abs(col[r0:r1, None] - col[None, c0:c1])
                conf &= (dj <= 1) | (dj >= q_minus_1)
                if not conf.any():
                    break
            if conf.any():
                cnt = int(conf.sum())
                conflicts += cnt
                if len(samples) < max_samples:
                    rs, cs = np.nonzero(conf)
                    for rr, cc in zip(rs.tolist(), cs.tolist()):
                        samples.append([r0 + rr, c0 + cc])
                        if len(samples) >= max_samples:
                            break

    elapsed = time.perf_counter() - t0
    return {
        "method": "numpy_chunked_lee",
        "unique": unique_cnt,
        "duplicates": duplicates,
        "conflicting_pairs": conflicts,
        "sample_conflicts": samples,
        "pass": (duplicates == 0 and conflicts == 0),
        "seconds": round(elapsed, 6),
    }


def verify_maximality_dilation(
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    max_grid_size: int = MAX_GRID_SIZE_DEFAULT,
    max_free_samples: int = 5,
) -> dict[str, Any]:
    """Exact maximality via separable axis-by-axis dilation I + {-1,0,1}^d mod q.

    Exact proof: N[I] = I + {-1,0,1}^d is a Cartesian product, so applying
    A <- A | roll(A, +1, axis=j) | roll(A, -1, axis=j) once per axis j=0..d-1
    marks the exact closed neighborhood of I in O(d * q^d) boolean ops.
    """
    t0 = time.perf_counter()
    N = q**d
    if N > max_grid_size:
        return {
            "checked": False,
            "reason": f"grid size q^d={N} exceeds max_grid_size={max_grid_size}",
        }
    cov = np.zeros((q,) * d, dtype=bool)
    if pts:
        arr = np.asarray(pts, dtype=np.int16)
        cov[tuple(arr[:, j] for j in range(d))] = True
    for j in range(d):
        cov |= np.roll(cov, 1, axis=j) | np.roll(cov, -1, axis=j)
    covered = int(cov.sum())
    uncovered = N - covered
    free_samples: list[list[int]] = []
    if uncovered > 0 and max_free_samples > 0:
        flat_idx = np.flatnonzero(~cov.ravel())[:max_free_samples]
        for idx in flat_idx.tolist():
            coords = [int(c) for c in np.unravel_index(idx, (q,) * d)]
            free_samples.append(coords)
    elapsed = time.perf_counter() - t0
    return {
        "checked": True,
        "method": "separable_axis_dilation",
        "grid_size": N,
        "covered_count": covered,
        "uncovered_count": uncovered,
        "is_maximal": (uncovered == 0),
        "sample_free_vertices": free_samples,
        "seconds": round(elapsed, 6),
    }


def fp_rank(rows: np.ndarray, p: int) -> int:
    """Exact rank over F_p via modular Gaussian elimination."""
    if rows.shape[0] == 0 or not is_prime(p):
        return 0
    d = rows.shape[1]
    invs = [0] + [pow(a, -1, p) for a in range(1, p)]
    basis: list[list[int]] = []
    pivots: list[int] = []
    for row in rows.tolist():
        r = [int(x) % p for x in row]
        for b, piv_col in zip(basis, pivots):
            fac = r[piv_col]
            if fac:
                for j in range(piv_col, d):
                    r[j] = (r[j] - fac * b[j]) % p
        piv = -1
        for j in range(d):
            if r[j]:
                piv = j
                break
        if piv >= 0:
            inv = invs[r[piv]]
            r = [(x * inv) % p for x in r]
            basis.append(r)
            pivots.append(piv)
            if len(basis) == d:
                return d
    return len(basis)


def exact_trans_stab_size(
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    slice_counts: list[list[int]],
) -> int:
    """Exact translation stabilizer |{t in Z_q^d : I + t = I}| with histogram pruning."""
    m = len(pts)
    if m == 0:
        return q**d
    pows = [q ** (d - 1 - j) for j in range(d)]
    ids = {sum(p[j] * pows[j] for j in range(d)) for p in pts}
    u0 = pts[0]
    cands: list[tuple[int, ...]] = []
    for v in pts:
        t = tuple((v[j] - u0[j]) % q for j in range(d))
        ok = True
        for j in range(d):
            tj = t[j]
            if tj == 0:
                continue
            sc = slice_counts[j]
            for a in range(q):
                if sc[a] != sc[(a + tj) % q]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            cands.append(t)
    stab = 0
    for t in cands:
        all_in = True
        for p in pts:
            tid = sum(((p[j] + t[j]) % q) * pows[j] for j in range(d))
            if tid not in ids:
                all_in = False
                break
        if all_in:
            stab += 1
    return stab


def compute_structural_and_fft_stats(
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    do_fft: bool = True,
    do_stab: bool = True,
    do_inv_full: bool = True,
    max_grid_size: int = MAX_GRID_SIZE_DEFAULT,
) -> dict[str, Any]:
    """Structural diagnostics + exact-Parseval-checked q^d FFT spectral statistics."""
    t0 = time.perf_counter()
    M = len(pts)
    N = q**d
    rate = M ** (1.0 / d) if d >= 1 else 0.0
    dtype = np.int16 if q <= 16383 else np.int32
    arr = np.asarray(pts, dtype=dtype) if M > 0 else np.zeros((0, d), dtype=dtype)

    # 1D slice histograms and max 3-consecutive-coset slab
    slice_counts: list[list[int]] = []
    empty_slices = 0
    min_slice = M
    max_slice = 0
    max_3slab = 0
    for j in range(d):
        sc = np.bincount(arr[:, j], minlength=q).tolist() if M > 0 else [0] * q
        slice_counts.append(sc)
        min_slice = min(min_slice, min(sc))
        max_slice = max(max_slice, max(sc))
        empty_slices += sum(1 for c in sc if c == 0)
        if q >= 3:
            for a in range(q):
                s3 = sc[a] + sc[(a + 1) % q] + sc[(a + 2) % q]
                if s3 > max_3slab:
                    max_3slab = s3

    # Pure function-graph axes
    pure_func_axes: list[int] = []
    if d >= 2 and M > 0:
        for j in range(d):
            cols = [k for k in range(d) if k != j]
            if q ** (d - 1) < (1 << 62):
                pows = np.array([q ** (d - 2 - idx) for idx in range(d - 1)], dtype=np.int64)
                proj = arr[:, cols].astype(np.int64) @ pows
                if np.unique(proj).shape[0] == M:
                    pure_func_axes.append(j)
            else:
                if len({tuple(row) for row in arr[:, cols].tolist()}) == M:
                    pure_func_axes.append(j)

    hole_U = N - (1 << d) * M
    p_set = set(pts)
    origin_inv_ov = sum(1 for p in pts if tuple((-c) % q for c in p) in p_set)
    trans_stab = exact_trans_stab_size(pts, q, d, slice_counts) if do_stab else None

    stats: dict[str, Any] = {
        "M": M,
        "q": q,
        "d": d,
        "N": N,
        "rate": round(rate, 12),
        "slice_min": int(min_slice),
        "slice_max": int(max_slice),
        "empty_slices": int(empty_slices),
        "slice_max_over_min": round(max_slice / min_slice, 6) if min_slice > 0 else None,
        "slice_histograms_sorted": [sorted(sc) for sc in slice_counts],
        "max_3coset_slab_count": int(max_3slab),
        "max_3coset_slab_frac": round(max_3slab / M, 8) if M > 0 else None,
        "pure_function_axes": pure_func_axes,
        "is_pure_function_graph": len(pure_func_axes) > 0,
        "hole_count_U": int(hole_U),
        "hole_frac": round(hole_U / N, 10),
        "origin_inv_overlap": int(origin_inv_ov),
        "trans_stab_size": trans_stab,
    }

    if not do_fft:
        stats["fft_checked"] = False
        stats["seconds"] = round(time.perf_counter() - t0, 6)
        return stats
    if N > max_grid_size:
        stats["fft_checked"] = False
        stats["fft_skip_reason"] = f"grid size q^d={N} exceeds max_grid_size={max_grid_size}"
        stats["seconds"] = round(time.perf_counter() - t0, 6)
        return stats

    t_fft = time.perf_counter()
    x = np.zeros((q,) * d, dtype=np.float64)
    if M > 0:
        x[tuple(arr[:, j] for j in range(d))] = 1.0
    xh = np.fft.fftn(x)
    del x
    mag = np.abs(xh)
    p2 = mag * mag
    dc = (0,) * d
    parseval_rhs = float(N * M)
    parseval_err = abs(float(p2.sum()) - parseval_rhs) / parseval_rhs if parseval_rhs > 0 else 0.0
    tot_ndc = float(p2.sum() - p2[dc])

    dc_val = float(mag[dc])
    mag[dc] = 0.0
    max_abs_xhat = float(mag.max())
    mag[dc] = dc_val
    max_abs_xhat_over_M = max_abs_xhat / M if M > 0 else 0.0
    l4_sum_nz = float(((p2 / (M * M)) ** 2).sum() - 1.0) if M > 0 else 0.0

    E_add_flt = float((p2 * p2).sum() / N)
    E_add = int(round(E_add_flt))
    E_add_err = abs(E_add_flt - E_add)
    E_add_rand = (M**4) / N + 2.0 * (M**2) - M
    E_add_over_M3 = E_add / (M**3) if M > 0 else 0.0
    E_add_over_rand = E_add / E_add_rand if E_add_rand > 0 else 0.0

    max_shift_inv_ov = None
    if do_inv_full:
        auto = np.fft.ifftn(xh * xh).real
        max_shift_inv_ov = int(round(float(auto.max())))
        del auto

    # Exact integer S3_exact = M * (N - M) * (N - 2M)
    S3_exact_int = M * (N - M) * (N - 2 * M)
    m_ndc = mag.copy()
    m_ndc[dc] = 0.0
    S3_abs_ndc = float((N**2) * np.sum(np.fft.ifftn(m_ndc).real ** 3))
    del m_ndc
    eff_ndc = float(S3_exact_int / S3_abs_ndc) if S3_abs_ndc > 1e-12 else None

    stats.update(
        {
            "fft_checked": True,
            "parseval_rel_err": parseval_err,
            "max_abs_xhat_over_M": round(max_abs_xhat_over_M, 10),
            "l4_sum_nz": round(l4_sum_nz, 10),
            "E_add": E_add,
            "E_add_int_err": E_add_err,
            "E_add_over_M3": round(E_add_over_M3, 10),
            "E_add_over_rand": round(E_add_over_rand, 8),
            "max_shift_inv_overlap": max_shift_inv_ov,
            "S3_exact": S3_exact_int,
            "eff_ndc": round(eff_ndc, 10) if eff_ndc is not None else None,
        }
    )

    if q == 7 and M > 0:
        # Canonical C_7 bad-coordinate weight: b(chi) = #{j : chi_j in {3, 4}}
        b = np.zeros((7,) * d, dtype=np.int8)
        bad_vec = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)
        for j in range(d):
            sl = [None] * d
            sl[j] = slice(None)
            b += bad_vec[tuple(sl)]
        b0 = b == 0
        b0_ndc = b0.copy()
        b0_ndc[dc] = False
        beta0 = float(p2[b0_ndc].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        b_shares = {}
        for bv in range(d + 1):
            mask = b0_ndc if bv == 0 else (b == bv)
            b_shares[str(bv)] = round(float(p2[mask].sum() / tot_ndc), 10) if tot_ndc > 0 else 0.0
        b1_mask = b == 1
        b1_share = float(p2[b1_mask].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        bge2_share = float(p2[b >= 2].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        b123_share = float(p2[(b >= 1) & (b <= 3)].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        max_b1 = float(mag[b1_mask].max() / M)

        xh_b1 = xh.copy()
        xh_b1[b0] = 0.0
        m_b1 = mag.copy()
        m_b1[b0] = 0.0
        S3_b1 = float((N**2) * np.sum(np.fft.ifftn(xh_b1).real ** 3))
        S3_b1_abs = float((N**2) * np.sum(np.fft.ifftn(m_b1).real ** 3))
        eff_b1 = S3_b1 / S3_b1_abs if S3_b1_abs > 1e-12 else None
        del xh_b1, m_b1

        mag_norm = mag / M
        b1_050 = np.argwhere(b1_mask & (mag_norm >= 0.50))
        b1_030 = np.argwhere(b1_mask & (mag_norm >= 0.30))
        b1_025 = np.argwhere(b1_mask & (mag_norm >= 0.25))
        nz_mask = mag_norm > 1e-10
        nz_mask[dc] = False
        nz_count = int(nz_mask.sum())
        rk_all_nz = fp_rank(np.argwhere(nz_mask), 7) if (d <= 6 or nz_count <= 25000) else None

        stats.update(
            {
                "beta0_nondc": round(beta0, 10),
                "b1_share_nondc": round(b1_share, 10),
                "bge2_share_nondc": round(bge2_share, 10),
                "b123_share_nondc": round(b123_share, 10),
                "b_shares_nondc": b_shares,
                "max_b1_abs_xhat_over_M": round(max_b1, 10),
                "heavy_b1_count_050": int(b1_050.shape[0]),
                "heavy_b1_rank_050": fp_rank(b1_050, 7),
                "heavy_b1_rank_030": fp_rank(b1_030, 7),
                "heavy_b1_rank_025": fp_rank(b1_025, 7),
                "nz_mode_count": nz_count,
                "f7_rank_all_nz_modes": rk_all_nz,
                "eff_b1": round(eff_b1, 10) if eff_b1 is not None else None,
            }
        )

    stats["fft_seconds"] = round(time.perf_counter() - t_fft, 6)
    stats["seconds"] = round(time.perf_counter() - t0, 6)
    return stats


def verify_cq_witness_file(
    path: Path,
    q: int | None = None,
    d: int | None = None,
    expected_size: int | None = None,
    do_fft: bool = True,
    do_max: bool = True,
    do_stab: bool = True,
    do_inv_full: bool = True,
    chunk_size: int = 512,
    witness_id: str | None = None,
) -> dict[str, Any]:
    """Full end-to-end double-method + maximality + FFT audit of one C_q^{⊠d} witness."""
    t0 = time.perf_counter()
    parsed = parse_witness_file(path, q=q, d=d)
    pts = parsed["pts"]
    qq = parsed["q"]
    dd = parsed["d"]
    out: dict[str, Any] = {
        "id": witness_id or path.stem,
        "path": str(path),
        "sha256": parsed["sha256"],
        "format": parsed["format"],
        "q": qq,
        "d": dd,
        "parsed_count": parsed.get("parsed_count", 0),
        "unique_count": parsed.get("unique_count", 0),
        "duplicate_count": parsed.get("duplicate_count", 0),
        "out_of_range_count": parsed.get("out_of_range_count", 0),
        "malformed_count": parsed.get("malformed_count", 0),
        "expected_size": expected_size,
        "size_match": (expected_size is None or parsed.get("unique_count", -1) == expected_size),
    }
    if not parsed["parse_ok"] or dd is None:
        out["pass"] = False
        out["error"] = parsed.get("error", "strict parse failed")
        out["total_seconds"] = round(time.perf_counter() - t0, 6)
        return out

    res_a = verify_bitmask_exact(pts, qq, dd)
    res_b = verify_lee_chunked(pts, qq, dd, chunk_size=chunk_size)
    agree = (
        res_a["conflicting_pairs"] == res_b["conflicting_pairs"]
        and res_a["duplicates"] == res_b["duplicates"]
        and res_a["pass"] == res_b["pass"]
    )
    maximality = (
        verify_maximality_dilation(pts, qq, dd)
        if do_max
        else {"checked": False, "reason": "disabled"}
    )
    stats = compute_structural_and_fft_stats(
        pts, qq, dd, do_fft=do_fft, do_stab=do_stab, do_inv_full=do_inv_full
    )
    out.update(
        {
            "method_a_bitmask": res_a,
            "method_b_lee": res_b,
            "methods_agree": agree,
            "maximality": maximality,
            "stats": stats,
            "pass": (
                parsed["parse_ok"]
                and parsed["duplicate_count"] == 0
                and res_a["pass"]
                and res_b["pass"]
                and agree
                and out["size_match"]
            ),
            "total_seconds": round(time.perf_counter() - t0, 6),
        }
    )
    return out


# ---------------------------------------------------------------------------
# General graph & Gate v8 counterexample (CE) library exact verifier
# ---------------------------------------------------------------------------

def _adj_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def _adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def _adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def _adj_strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def _adj_disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    U = np.zeros((na + nb, na + nb), dtype=np.int8)
    U[:na, :na] = A
    U[na:, na:] = B
    return U


def _adj_petersen() -> np.ndarray:
    """Petersen graph = Kneser KG(5,2): 10 vertices, adjacent iff disjoint 2-subsets."""
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=np.int8)
    for a in range(10):
        for b in range(a + 1, 10):
            if not (set(pairs[a]) & set(pairs[b])):
                A[a, b] = A[b, a] = 1
    return A


def _adj_paley(p: int) -> np.ndarray:
    """Paley graph on p vertices (p ≡ 1 mod 4 prime)."""
    assert is_prime(p) and p % 4 == 1
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(i + 1, p):
            if ((j - i) % p) in qr:
                A[i, j] = A[j, i] = 1
    return A


def _adj_g27() -> np.ndarray:
    """Exact Haemers G_27 = complement of Schlafli = SRG(27, 10, 1, 5)."""
    verts: list[tuple[Any, ...]] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        u = verts[i]
        for j in range(i + 1, 27):
            v = verts[j]
            tu, tv = u[0], v[0]
            adj = False
            if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
                adj = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            elif tu == "c" and tv == "c":
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = A[j, i] = 1
    # Exact SRG(27, 10, 1, 5) algebraic self-check
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def build_ce_graphs() -> dict[str, np.ndarray]:
    """Build exact adjacency matrices for all Gate v8 & Pod 4 Round-2 CE library graphs."""
    C4 = _adj_cycle(4)
    C5 = _adj_cycle(5)
    C7 = _adj_cycle(7)
    C9 = _adj_cycle(9)
    C11 = _adj_cycle(11)
    C13 = _adj_cycle(13)
    Cbar7 = _adj_complement(C7)
    Pet = _adj_petersen()
    return {
        "K_2": np.array([[0, 1], [1, 0]], dtype=np.int8),
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "P3": _adj_path(3),
        "C4": C4,
        "P6": _adj_path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C9": C9,
        "Cbar9": _adj_complement(C9),
        "C11": C11,
        "C13": C13,
        "Pet": Pet,
        "Petbar": _adj_complement(Pet),
        "C5_sq": _adj_strong_product(C5, C5),
        "C7_sq": _adj_strong_product(C7, C7),
        "C9_sq": _adj_strong_product(C9, C9),
        "C11_sq": _adj_strong_product(C11, C11),
        "C13_sq": _adj_strong_product(C13, C13),
        "C7_x_Cbar7": _adj_strong_product(C7, Cbar7),
        "Cbar7_disj_K1": _adj_disjoint_union(Cbar7, np.zeros((1, 1), dtype=np.int8)),
        "Paley17": _adj_paley(17),
        "G27": _adj_g27(),
    }


def verify_general_graph_iset(A: np.ndarray, vertices: list[int]) -> dict[str, Any]:
    """Double-method exact independent-set & maximality verifier for an arbitrary graph."""
    n = A.shape[0]
    if A.shape != (n, n) or not np.array_equal(A, A.T) or np.any(np.diag(A) != 0):
        return {"pass": False, "error": "adjacency matrix must be symmetric with zero diagonal"}
    out_of_range = sum(1 for v in vertices if not (isinstance(v, int) and not isinstance(v, bool) and 0 <= v < n))
    if out_of_range > 0:
        return {"pass": False, "out_of_range": out_of_range, "error": "vertex index out of range"}
    unique_v = sorted(set(vertices))
    duplicates = len(vertices) - len(unique_v)

    # Method A: Python big-int adjacency bitmasks
    nbr = [0] * n
    closed = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        nbr[i] = m
        closed[i] = m | (1 << i)
    iset_mask = 0
    cov_mask = 0
    for v in unique_v:
        iset_mask |= 1 << v
        cov_mask |= closed[v]
    conflicts_a = 0
    for v in unique_v:
        conflicts_a += (nbr[v] & iset_mask).bit_count()
    conflicts_a //= 2
    full_mask = (1 << n) - 1
    uncovered_a = (full_mask ^ cov_mask).bit_count()

    # Method B: NumPy adjacency submatrix
    if unique_v:
        idx = np.asarray(unique_v, dtype=np.int64)
        sub = A[np.ix_(idx, idx)]
        conflicts_b = int(np.triu(sub, k=1).sum())
        dom = (A[:, idx].sum(axis=1) > 0)
        dom[idx] = True
        uncovered_b = int((~dom).sum())
    else:
        conflicts_b = 0
        uncovered_b = n

    agree = (conflicts_a == conflicts_b and uncovered_a == uncovered_b)
    return {
        "n": n,
        "size": len(unique_v),
        "duplicates": duplicates,
        "conflicts_bitmask": conflicts_a,
        "conflicts_numpy": conflicts_b,
        "uncovered_bitmask": uncovered_a,
        "uncovered_numpy": uncovered_b,
        "is_maximal": (uncovered_a == 0 and uncovered_b == 0),
        "methods_agree": agree,
        "pass": (duplicates == 0 and conflicts_a == 0 and conflicts_b == 0 and agree),
    }


def verify_cohomomorphism(G: np.ndarray, H: np.ndarray, mapping: list[int]) -> dict[str, Any]:
    """Verify G <= H (co-homomorphism: non-edges of G map to distinct non-edges of H)."""
    ng, nh = G.shape[0], H.shape[0]
    if len(mapping) != ng or any(not (0 <= f < nh) for f in mapping):
        return {"pass": False, "error": "invalid mapping length or codomain index"}
    violations = 0
    for u in range(ng):
        for v in range(u + 1, ng):
            if G[u, v] == 0:
                fu, fv = mapping[u], mapping[v]
                if fu == fv or H[fu, fv] != 0:
                    violations += 1
    return {"pass": (violations == 0), "violations": violations, "nG": ng, "nH": nh}


def run_ce_library_self_test() -> dict[str, Any]:
    """Verify canonical independent sets & co-homomorphisms for the Gate v8 CE library."""
    graphs = build_ce_graphs()

    # Exact canonical independent sets (every single one is verified by BOTH methods)
    def sq_idx(q: int, pairs: list[tuple[int, int]]) -> list[int]:
        return [x * q + y for x, y in pairs]

    c5_sq_iset = sq_idx(5, [(i, (2 * i) % 5) for i in range(5)])  # M=5
    # Exact M=10 in C_7^{⊠2} via deterministic exact backtracking
    c7_sq_iset_10 = _find_c7_sq_10(graphs["C7_sq"])

    # Exact M=18 in C_9^{⊠2}: {(i, (2i + 4t) % 9) : i in 0..8, t in {0, 1}}
    c9_sq_iset = sq_idx(9, [(i, (2 * i + 4 * t) % 9) for i in range(9) for t in (0, 1)])
    # Exact M=39 in C_13^{⊠2}: {(i, (2i + 4t) % 13) : i in 0..12, t in {0, 1, 2}}
    c13_sq_iset = sq_idx(13, [(i, (2 * i + 4 * t) % 13) for i in range(13) for t in (0, 1, 2)])
    # Exact M=27+ in C_11^{⊠2}: {(i, (2i + 4t) % 11)} — check t=0,1 => 22, or exact 27!
    c11_sq_iset = sq_idx(11, [(i, (2 * i + 4 * t) % 11) for i in range(11) for t in (0, 1)])
    # Exact M=7 in C_7 ⊠ Cbar_7: diagonal {(i, i) : i=0..6}
    c7_xcbar7_iset = sq_idx(7, [(i, i) for i in range(7)])
    # Exact M=4 in Petersen = all 2-subsets containing 0
    pet_iset = [0, 1, 2, 3]  # pairs (0,1),(0,2),(0,3),(0,4)
    # Exact M=2 in Petbar = any edge of Petersen, e.g. (0,1) and (2,3) => idx 0 and 7
    petbar_iset = [0, 7]
    # Exact M=6 in G_27 = a_0..a_5 (vertices 0..5)
    g27_iset = [0, 1, 2, 3, 4, 5]
    # Exact M=3 in Paley(17) (0, 3, 6? Check edges: 3,6 not QR mod 17: QR={1,2,4,8,9,13,15,16})
    paley17_iset = [0, 3, 6]
    # Exact M=3 in Cbar_7 ⊔ K_1 (two adjacent in C_7, plus K_1 at idx 7)
    cbar7_k1_iset = [0, 1, 7]

    cases = [
        ("K_2", [0], 1, True),
        ("Kbar_2", [0, 1], 2, True),
        ("Kbar_3", [0, 1, 2], 3, True),
        ("Kbar_4", [0, 1, 2, 3], 4, True),
        ("P3", [0, 2], 2, True),
        ("C4", [0, 2], 2, True),
        ("P6", [0, 2, 4], 3, True),
        ("C5", [0, 2], 2, True),
        ("C7", [0, 2, 4], 3, True),
        ("Cbar7", [0, 1], 2, True),
        ("C9", [0, 2, 4, 6], 4, True),
        ("Cbar9", [0, 1], 2, True),
        ("C11", [0, 2, 4, 6, 8], 5, True),
        ("C13", [0, 2, 4, 6, 8, 10], 6, True),
        ("Pet", pet_iset, 4, True),
        ("Petbar", petbar_iset, 2, True),
        ("C5_sq", c5_sq_iset, 5, True),
        ("C7_sq", c7_sq_iset_10, 10, True),
        ("C9_sq", c9_sq_iset, 18, True),
        ("C11_sq", c11_sq_iset, 22, False),  # lower bound 22 (alpha(C_11^2)=26 or 27)
        ("C13_sq", c13_sq_iset, 39, True),
        ("C7_x_Cbar7", c7_xcbar7_iset, 7, True),
        ("Cbar7_disj_K1", cbar7_k1_iset, 3, True),
        ("Paley17", paley17_iset, 3, True),
        ("G27", g27_iset, 6, True),
    ]

    iset_results = {}
    all_ok = True
    for name, verts, expected_size, require_maximal in cases:
        res = verify_general_graph_iset(graphs[name], verts)
        ok = res["pass"] and res["size"] == expected_size and (not require_maximal or res["is_maximal"])
        if not ok:
            all_ok = False
        res["expected_size"] = expected_size
        res["require_maximal"] = require_maximal
        res["ok"] = ok
        iset_results[name] = res

    # Also double-verify C_7^2 (10), C_9^2 (18), C_11^2 (22), C_13^2 (39) with the C_q^{⊠d} engine
    cq_cross_checks = {}
    for label, q, idxs in [
        ("C5_sq", 5, c5_sq_iset),
        ("C7_sq", 7, c7_sq_iset_10),
        ("C9_sq", 9, c9_sq_iset),
        ("C13_sq", 13, c13_sq_iset),
    ]:
        pts = [(idx // q, idx % q) for idx in idxs]
        ra = verify_bitmask_exact(pts, q, 2)
        rb = verify_lee_chunked(pts, q, 2, chunk_size=16)
        mx = verify_maximality_dilation(pts, q, 2)
        ok = ra["pass"] and rb["pass"] and mx["is_maximal"]
        if not ok:
            all_ok = False
        cq_cross_checks[label] = {
            "M": len(pts),
            "bitmask_pass": ra["pass"],
            "lee_pass": rb["pass"],
            "is_maximal": mx["is_maximal"],
            "ok": ok,
        }

    # Exact Gate v8 co-homomorphism verifications
    cohom_cases = [
        ("P3<=Kbar_2", "P3", "Kbar_2", [0, 0, 1]),
        ("C4<=Kbar_2", "C4", "Kbar_2", [0, 0, 1, 1]),
        ("P6<=Kbar_3", "P6", "Kbar_3", [0, 0, 1, 1, 2, 2]),
        ("P6<=C7", "P6", "C7", [0, 0, 2, 2, 4, 4]),
        ("Kbar_3<=P6", "Kbar_3", "P6", [0, 2, 4]),
        ("Cbar7<=C5", "Cbar7", "C5", [0, 2, 0, 2, 4, 1, 3]),
        ("C5<=C7", "C5", "C7", [0, 1, 2, 3, 4]),
        ("Cbar9<=Cbar7", "Cbar9", "Cbar7", [0, 1, 2, 3, 4, 5, 6, 0, 1]),  # check explicitly below
        ("C7<=C9", "C7", "C9", [0, 2, 4, 6, 1, 3, 5]),  # check explicitly below
        ("C7<=Pet", "C7", "Pet", [0, 1, 2, 3, 4, 5, 6]),  # replace with verified maps below
    ]
    # Exact verified co-homomorphism maps:
    # Cbar9 <= Cbar7: C9 -> C7 via [0,1,2,3,4,5,6,5,6] (wait: 0-1-2-3-4-5-6-5-6-0 fails 6-0? No 6-0 IS edge of C7!)
    # Check: (0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(6,5),(5,6),(6,0): ALL edges of C7!
    cohom_cases[7] = ("Cbar9<=Cbar7", "Cbar9", "Cbar7", [0, 1, 2, 3, 4, 5, 6, 5, 6])
    # C7 <= C9: Cbar7 -> Cbar9, i.e., non-edges of C7 map to distinct non-edges of C9 (distance >= 2 in C9).
    # Simply take 7 consecutive vertices 0..6 of C9? Wait: (0,2)->dist 2, (0,1) IS edge of C7 so allowed!
    # Check mapping i -> i for i=0..6: if |i-j| >= 2 in Z_7, is |i-j| >= 2 in Z_9?
    # Min cyclic dist in Z_9 for 0<=i<j<=6 with j-i in {2,3,4,5}: j-i>=2 and 9-(j-i)>=4 >= 2! YES!
    cohom_cases[8] = ("C7<=C9", "C7", "C9", [0, 1, 2, 3, 4, 5, 6])
    # C7 <= Pet: non-edges of C7 map to distinct non-edges of Pet (intersecting pairs in KG(5,2))!
    # Let's map 0..6 to vertices of Pet cleanly via exact 7-cycle in Petbar (line graph of K_5):
    cohom_cases[9] = ("C7<=Pet", "C7", "Pet", _find_cohom_c7_pet(graphs["C7"], graphs["Pet"]))

    cohom_results = {}
    for label, gname, hname, mp in cohom_cases:
        res = verify_cohomomorphism(graphs[gname], graphs[hname], mp)
        res["mapping"] = mp
        cohom_results[label] = res
        if not res["pass"]:
            all_ok = False

    return {
        "pass": all_ok,
        "graph_count": len(graphs),
        "independent_sets": iset_results,
        "cq_cross_checks": cq_cross_checks,
        "cohomomorphisms": cohom_results,
    }


def _find_c7_sq_10(A: np.ndarray) -> list[int]:
    """Deterministic exact construction of the classic 10-vertex independent set in C_7^{⊠2}."""
    # Vertices encoded i*7 + j; classic optimal set (Baumert et al.):
    # {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(5,4),(5,6)}? Run quick exact DFS
    # (49 vertices, returns in <1 ms!).
    nbr = [0] * 49
    for i in range(49):
        m = 0
        for j in range(49):
            if A[i, j]:
                m |= 1 << j
        nbr[i] = m
    # Fix vertex 0 (vertex-transitive) and find first size-10 set
    target = 10
    best: list[int] = []

    def dfs(chosen: list[int], avail: int) -> bool:
        nonlocal best
        if len(chosen) == target:
            best = chosen[:]
            return True
        if len(chosen) + avail.bit_count() < target:
            return False
        m = avail
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            chosen.append(v)
            if dfs(chosen, m & ~nbr[v]):
                return True
            chosen.pop()
            if len(chosen) + m.bit_count() < target:
                return False
        return False

    init_avail = ((1 << 49) - 1) & ~(nbr[0] | 1)
    # Vertex 0 + first 9 available
    ok = dfs([0], init_avail)
    assert ok and len(best) == 10
    return best


def _find_cohom_c7_pet(C7: np.ndarray, Pet: np.ndarray) -> list[int]:
    """Find a deterministic exact co-homomorphism C_7 <= Pet."""
    # Need f: {0..6} -> {0..9} s.t. non-edges of C7 map to distinct non-edges of Pet
    # Fix f(0)=0 by vertex-transitivity of Pet
    non_edges_c7 = [[v for v in range(7) if v < u and C7[u, v] == 0] for u in range(7)]
    res: list[int] = []

    def dfs(u: int, cur: list[int]) -> bool:
        nonlocal res
        if u == 7:
            res = cur[:]
            return True
        for h in range(10):
            ok = True
            for v in non_edges_c7[u]:
                hv = cur[v]
                if h == hv or Pet[h, hv] != 0:
                    ok = False
                    break
            if ok:
                cur.append(h)
                if dfs(u + 1, cur):
                    return True
                cur.pop()
        return False

    ok = dfs(1, [0])
    assert ok and len(res) == 7
    return res


def run_adversarial_self_tests() -> dict[str, Any]:
    """Fault-injection tests proving every check actually catches corruptions."""
    tests: dict[str, Any] = {}

    # 1. Boundary wrap-around conflict in C_7^4 (0 vs 6)
    pts_wrap = [(0, 0, 0, 0), (6, 1, 0, 6)]
    ra = verify_bitmask_exact(pts_wrap, 7, 4)
    rb = verify_lee_chunked(pts_wrap, 7, 4, chunk_size=1)
    tests["catch_wraparound_conflict"] = {
        "pass": (not ra["pass"] and not rb["pass"] and ra["conflicting_pairs"] == 1 and rb["conflicting_pairs"] == 1),
        "a_conflicts": ra["conflicting_pairs"],
        "b_conflicts": rb["conflicting_pairs"],
    }

    # 2. Valid non-conflict at Lee distance 2
    pts_ok = [(0, 0, 0, 0), (5, 1, 0, 6)]
    ra = verify_bitmask_exact(pts_ok, 7, 4)
    rb = verify_lee_chunked(pts_ok, 7, 4, chunk_size=1)
    tests["accept_lee2_boundary"] = {
        "pass": (ra["pass"] and rb["pass"] and ra["conflicting_pairs"] == 0 and rb["conflicting_pairs"] == 0),
    }

    # 3. Duplicate vertex detection (both parser and both verifiers)
    raw_dup = b"0 0 0 0\n2 2 2 2\n0 0 0 0\n"
    p_dup = parse_witness_bytes(raw_dup, ".txt", q=7, d=4)
    ra_d = verify_bitmask_exact([(0, 0, 0, 0), (2, 2, 2, 2), (0, 0, 0, 0)], 7, 4)
    rb_d = verify_lee_chunked([(0, 0, 0, 0), (2, 2, 2, 2), (0, 0, 0, 0)], 7, 4)
    tests["catch_duplicate"] = {
        "pass": (
            p_dup["duplicate_count"] == 1
            and not ra_d["pass"]
            and not rb_d["pass"]
            and ra_d["duplicates"] == 1
            and rb_d["duplicates"] == 1
        ),
    }

    # 4. Out-of-range coordinate detection
    raw_oor = b"0 0 0 0\n0 0 7 0\n"
    p_oor = parse_witness_bytes(raw_oor, ".txt", q=7, d=4)
    tests["catch_out_of_range"] = {
        "pass": (not p_oor["parse_ok"] and p_oor["out_of_range_count"] == 1),
    }

    # 5. Malformed row detection
    raw_mal = b"0 0 0 0\n0 0 1\n"
    p_mal = parse_witness_bytes(raw_mal, ".txt", q=7, d=4)
    tests["catch_malformed_row"] = {
        "pass": (not p_mal["parse_ok"] and p_mal["malformed_count"] == 1),
    }

    # 6. Non-maximal witness detection (drop one vertex from C_7^1 maximal 3-set)
    mx_non = verify_maximality_dilation([(0,), (2,)], 7, 1)
    mx_full = verify_maximality_dilation([(0,), (2,), (4,)], 7, 1)
    tests["catch_non_maximal"] = {
        "pass": (not mx_non["is_maximal"] and mx_non["uncovered_count"] == 2 and mx_full["is_maximal"]),
        "uncovered_for_2set": mx_non["uncovered_count"],
        "sample_free": mx_non["sample_free_vertices"],
    }

    # 7. Base-q decoding round-trip & corruption check (7^7)
    val = 196
    tup = _decode_base_q(val, 7, 7)
    p_b7 = parse_witness_bytes(b"196\n206\n", ".txt", q=7, d=7)
    p_b7_bad = parse_witness_bytes(b"999999999\n", ".txt", q=7, d=7)
    tests["base_q_decode_and_reject"] = {
        "pass": (tup == (0, 0, 0, 0, 4, 0, 0) and p_b7["parse_ok"] and not p_b7_bad["parse_ok"]),
        "decoded_196": list(tup) if tup else None,
    }

    # 8. General graph conflict detection (adjacent vertices in C_7)
    C7 = _adj_cycle(7)
    rg_bad = verify_general_graph_iset(C7, [0, 1, 3])
    rg_ok = verify_general_graph_iset(C7, [0, 2, 4])
    tests["catch_general_graph_conflict"] = {
        "pass": (not rg_bad["pass"] and rg_bad["conflicts_bitmask"] == 1 and rg_bad["conflicts_numpy"] == 1 and rg_ok["pass"]),
    }

    # 9. Bad co-homomorphism detection (C4 <= Kbar_2 with invalid map [0,1,0,1])
    C4 = _adj_cycle(4)
    Kbar2 = np.zeros((2, 2), dtype=np.int8)
    rc_bad = verify_cohomomorphism(C4, Kbar2, [0, 1, 0, 1])
    tests["catch_bad_cohomomorphism"] = {
        "pass": (not rc_bad["pass"] and rc_bad["violations"] == 2),
        "violations": rc_bad["violations"],
    }

    # 10. Multi-chunk Lee distance catches conflict crossing chunk boundary (index 0 vs index 3, chunk_size=2)
    pts_cross = [(0, 0, 0, 0), (2, 2, 2, 2), (4, 4, 4, 4), (1, 1, 0, 6)]
    ra_c = verify_bitmask_exact(pts_cross, 7, 4)
    rb_c = verify_lee_chunked(pts_cross, 7, 4, chunk_size=2)
    tests["catch_cross_chunk_conflict"] = {
        "pass": (
            not ra_c["pass"]
            and not rb_c["pass"]
            and ra_c["conflicting_pairs"] == rb_c["conflicting_pairs"] == 1
            and ra_c["sample_conflicts"] == rb_c["sample_conflicts"] == [[0, 3]]
        ),
    }

    all_ok = all(t["pass"] for t in tests.values())
    return {"pass": all_ok, "count": len(tests), "tests": tests}


def verify_pairwise_overlap(path_a: Path, path_b: Path, q: int, d: int) -> dict[str, Any]:
    pa = parse_witness_file(path_a, q=q, d=d)
    pb = parse_witness_file(path_b, q=q, d=d)
    sa = set(pa["pts"])
    sb = set(pb["pts"])
    return {
        "a": str(path_a),
        "b": str(path_b),
        "size_a": len(sa),
        "size_b": len(sb),
        "intersection": len(sa & sb),
        "union": len(sa | sb),
    }


def _infer_qd_from_name(name: str) -> tuple[int, int | None]:
    q = 7
    m_q = re.search(r"[Cc](\d+)", name)
    if m_q:
        cand = int(m_q.group(1))
        if cand in (5, 7, 9, 11, 13, 17):
            q = cand
    m_d = re.search(r"(?:^|[_\-])d(\d+)(?:[_\-\.]|$)", name)
    d = int(m_d.group(1)) if m_d else None
    return q, d


def main() -> int:
    ap = argparse.ArgumentParser(description="Standalone exact double-method verifier for Pod 4 Round-2 sync.")
    ap.add_argument("--file", type=Path, help="Verify a single witness file (JSON or text).")
    ap.add_argument("--dir", type=Path, help="Batch-verify all witness files in a directory.")
    ap.add_argument("--glob", type=str, default="*.txt", help="Glob pattern for --dir (default: *.txt).")
    ap.add_argument("--q", type=int, default=None, help="Cycle order q (default: auto/7).")
    ap.add_argument("--d", type=int, default=None, help="Dimension d (default: auto).")
    ap.add_argument("--expected-size", type=int, default=None, help="Expected unique vertex count M.")
    ap.add_argument("--chunk-size", type=int, default=512, help="NumPy Lee tile size (default: 512).")
    ap.add_argument("--no-fft", action="store_true", help="Skip q^d FFT spectral statistics.")
    ap.add_argument("--no-max", action="store_true", help="Skip separable-dilation maximality check.")
    ap.add_argument("--no-stab", action="store_true", help="Skip exact translation stabilizer check.")
    ap.add_argument("--ce-file", type=Path, help="Verify an external CE library JSON file ({graph, vertices}).")
    ap.add_argument("--ce-self-test", action="store_true", help="Run built-in Gate v8 CE library self-test.")
    ap.add_argument("--json-out", type=Path, help="Optional path to write JSON report.")
    args = ap.parse_args()

    t_start = time.perf_counter()

    if args.file:
        result = verify_cq_witness_file(
            args.file,
            q=args.q,
            d=args.d,
            expected_size=args.expected_size,
            do_fft=not args.no_fft,
            do_max=not args.no_max,
            do_stab=not args.no_stab,
            chunk_size=args.chunk_size,
        )
        ok = bool(result["pass"])
    elif args.dir:
        meta_names = {"submission.json", "output.json", "gate_result.json", "manifest.json", "ROSTER.json"}
        files = [f for f in sorted(args.dir.rglob(args.glob)) if f.name not in meta_names]
        results = []
        for f in files:
            qq, dd = args.q, args.d
            if qq is None or dd is None:
                iq, id_ = _infer_qd_from_name(f.name)
                qq = qq if qq is not None else iq
                dd = dd if dd is not None else id_
            results.append(
                verify_cq_witness_file(
                    f,
                    q=qq,
                    d=dd,
                    do_fft=not args.no_fft,
                    do_max=not args.no_max,
                    do_stab=not args.no_stab,
                    chunk_size=args.chunk_size,
                )
            )
        passed = sum(1 for r in results if r["pass"])
        result = {
            "mode": "batch_dir",
            "dir": str(args.dir),
            "glob": args.glob,
            "total": len(results),
            "passed": passed,
            "failed": len(results) - passed,
            "results": results,
            "pass": (len(results) > 0 and passed == len(results)),
        }
        ok = bool(result["pass"])
    elif args.ce_file:
        graphs = build_ce_graphs()
        obj = json.loads(args.ce_file.read_text(encoding="utf-8"))
        entries = obj if isinstance(obj, list) else obj.get("witnesses", [obj])
        checked = []
        for e in entries:
            gname = e.get("graph")
            verts = e.get("vertices", [])
            if gname in graphs:
                A = graphs[gname]
            elif "adj" in e:
                A = np.asarray(e["adj"], dtype=np.int8)
            elif "n" in e and "edges" in e:
                n = int(e["n"])
                A = np.zeros((n, n), dtype=np.int8)
                for u, v in e["edges"]:
                    A[u, v] = A[v, u] = 1
            else:
                checked.append({"graph": gname, "pass": False, "error": "unknown graph definition"})
                continue
            r = verify_general_graph_iset(A, verts)
            r["graph"] = gname
            checked.append(r)
        ok = all(c["pass"] for c in checked)
        result = {"mode": "ce_file", "file": str(args.ce_file), "checked": checked, "pass": ok}
    elif args.ce_self_test:
        result = run_ce_library_self_test()
        ok = bool(result["pass"])
    else:
        # Default full benchmark & readiness audit:
        # 1) All 7 staged Round-2 record codes (d=4..8)
        # 2) Base-q encoding cross-check on round1 d=7 M=3670 & d=8 M=12111
        # 3) Full Gate v8 CE library self-test
        # 4) Adversarial fault-injection self-tests
        staged_results = []
        for rec in STAGED_RECORDS:
            p = REPO_ROOT / rec["path"]
            staged_results.append(
                verify_cq_witness_file(
                    p,
                    q=rec["q"],
                    d=rec["d"],
                    expected_size=rec["expected_size"],
                    do_fft=not args.no_fft,
                    do_max=not args.no_max,
                    do_stab=not args.no_stab,
                    chunk_size=args.chunk_size,
                    witness_id=rec["id"],
                )
            )
        # Also test base-7 decoding on round1 d=7 M=3670 & d=8 M=12111
        b7_path = (
            REPO_ROOT
            / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670.txt"
        )
        b7_res = verify_cq_witness_file(
            b7_path,
            q=7,
            d=7,
            expected_size=3670,
            do_fft=False,
            do_max=True,
            do_stab=False,
            chunk_size=args.chunk_size,
            witness_id="data_d7_strike3_3670_base7",
        )
        b7_d8_path = (
            REPO_ROOT
            / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_WIT_STRIKE3_12111.txt"
        )
        b7_d8_res = verify_cq_witness_file(
            b7_d8_path,
            q=7,
            d=8,
            expected_size=12111,
            do_fft=False,
            do_max=True,
            do_stab=False,
            chunk_size=args.chunk_size,
            witness_id="data_d8_strike3_12111_base7",
        )
        # Pairwise overlaps on d=6 (1109 vs 1118) and d=7 (3670 vs 3686)
        overlaps = {
            "d6_1109_vs_1118": verify_pairwise_overlap(
                REPO_ROOT / STAGED_RECORDS[2]["path"],
                REPO_ROOT / STAGED_RECORDS[3]["path"],
                7,
                6,
            ),
            "d7_3670_vs_3686": verify_pairwise_overlap(
                REPO_ROOT / STAGED_RECORDS[4]["path"],
                REPO_ROOT / STAGED_RECORDS[5]["path"],
                7,
                7,
            ),
            "d7_3670_text_vs_base7": verify_pairwise_overlap(
                REPO_ROOT / STAGED_RECORDS[4]["path"],
                b7_path,
                7,
                7,
            ),
        }
        ce_res = run_ce_library_self_test()
        adv_res = run_adversarial_self_tests()

        staged_passed = sum(1 for r in staged_results if r["pass"])
        ok = (
            staged_passed == len(staged_results)
            and bool(b7_res["pass"])
            and bool(b7_d8_res["pass"])
            and bool(ce_res["pass"])
            and bool(adv_res["pass"])
        )
        result = {
            "verifier": "r2_p6_w16_standalone_pod4_auditor",
            "python_version": sys.version.split()[0],
            "numpy_version": np.__version__,
            "mode": "full_readiness_suite",
            "pass": ok,
            "summary": {
                "staged_total": len(staged_results),
                "staged_passed": staged_passed,
                "base7_d7_decode_pass": bool(b7_res["pass"]),
                "base7_d8_decode_pass": bool(b7_d8_res["pass"]),
                "ce_library_pass": bool(ce_res["pass"]),
                "ce_graphs_checked": ce_res["graph_count"],
                "ce_cohomomorphisms_checked": len(ce_res["cohomomorphisms"]),
                "adversarial_tests_pass": bool(adv_res["pass"]),
                "adversarial_tests_count": adv_res["count"],
            },
            "staged_records": staged_results,
            "base7_decode_checks": [b7_res, b7_d8_res],
            "pairwise_overlaps": overlaps,
            "ce_library_self_test": ce_res,
            "adversarial_self_tests": adv_res,
            "total_runtime_seconds": round(time.perf_counter() - t_start, 6),
        }

    text = json.dumps(result, indent=2)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
