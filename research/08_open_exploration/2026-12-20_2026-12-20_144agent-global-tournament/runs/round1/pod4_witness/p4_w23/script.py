#!/usr/bin/env python3
"""Standalone fast Property-P Counterexample Test Harness for C_q^{⊠ d} witnesses.

Takes ANY witness file (JSON or TXT) representing a subset I subseteq Z_q^d
(default q=7, auto-detected when possible) and evaluates a comprehensive battery
of structural properties in seconds using exact integer arithmetic for
independence/holes and exact q^d-point FFTs for Fourier/additive/leakage metrics:

  1. Basic validity & rate (d, q, M, dups, conflicts, M^{1/d}, vartheta gap)
  2. Full FFT spectrum (max|xhat|/M, b-shell Parseval, Hamming shells, 3-coset slabs, 1D slices)
  3. Bohr rank (exact F_q-rank of heavy b=1 and non-principal modes across thresholds)
  4. Additive combinatorics (exact E_add, exact/stratified Gowers U^3, |I-I|, |I+I|, doubling)
  5. B_0-leakage (coherent vs incoherent h_{B>=1}*h_{B>=1} into B_0\\{0}, phase suppression, S_3)
  6. Optimal-face Booleanity (Phi_d, Psi_d, E_edge, Lovasz balance, weighted Parseval)
  7. Chirality & symmetry (|I cap (-I)|/M, max shifted overlap, centrosymmetry)
  8. Hole density (exact 2^d-cube packing I+{0,1}^d, |U|/q^d, 1D-line holes)
  9. Linearity & slice structure (translation stabilizer, scaling stabilizer, affine rank,
     pure function-graph check, empty-slice check)

Usage:
  # Run default calibration + all 5 staged C_7 record codes + adversarial controls:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json

  # Test arbitrary witness file(s):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --files w1.json w2.txt

  # Assert property-P predicates (exit 0 if all pass, 1 if any fail):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
      --files w1.txt --check "basic.is_independent_set == True" --check "fourier.max_abs_xhat_over_M >= 0.5"
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]

STAGED_RECORDS: list[tuple[str, str, int]] = [
    ("d4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", 7),
    ("d5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", 7),
    ("d6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", 7),
    ("d7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", 7),
    ("d7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", 7),
]

DEFAULT_THRESHOLDS: tuple[float, ...] = (0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
MAX_EXACT_FFT_SIZE = 10_000_000  # q^d <= 1e7 (covers C_7^8 = 5.76M and C_5^9 = 1.95M)
MAX_EXACT_U3_WORK = 2_000_000    # sum_{h: r_h >= 3} r_h^2 budget for exact U^3
THETA_LOWER_LEAN = 3.258840066218353


def vartheta_cycle(q: int) -> float:
    """Exact Lovasz vartheta(C_q) for odd q >= 3."""
    if q % 2 == 1 and q >= 3:
        return q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    return q / 2.0


def _decode_vertex_index(idx: int, d: int, q: int) -> list[int]:
    coords = [0] * d
    x = idx
    for j in range(d - 1, -1, -1):
        coords[j] = x % q
        x //= q
    return coords


def load_witness(path: Path, q_override: int | None = None) -> tuple[np.ndarray, int, dict[str, Any]]:
    """Load ANY witness JSON or TXT file into (pts[M, d] int64, q, meta)."""
    text = path.read_text(encoding="utf-8").strip()
    meta: dict[str, Any] = {"source_path": str(path), "format": path.suffix.lower().lstrip(".")}
    q = q_override

    if path.suffix.lower() == ".json" or text.startswith("{") or text.startswith("["):
        data = json.loads(text)
        raw_pts: Any = None
        if isinstance(data, list):
            raw_pts = data
        elif isinstance(data, dict):
            if q is None:
                for qk in ("q", "modulus", "base", "cycle_length"):
                    if qk in data and isinstance(data[qk], int):
                        q = data[qk]
                        break
            for key in ("vertices", "points", "code", "witness", "set", "coords", "I"):
                if key in data and isinstance(data[key], list):
                    raw_pts = data[key]
                    break
            if raw_pts is None:
                raise ValueError(f"Unsupported JSON witness schema in {path}; keys={sorted(data.keys())}")
            # Support flat integer indices if d and q are present
            if raw_pts and isinstance(raw_pts[0], int):
                d_val = data.get("d") or data.get("dim") or data.get("dimension")
                if not isinstance(d_val, int):
                    raise ValueError(f"Flat index JSON witness requires integer 'd' in {path}")
                q_use = q if q is not None else 7
                raw_pts = [_decode_vertex_index(int(v), d_val, q_use) for v in raw_pts]
                q = q_use
            meta["json_name"] = data.get("name")
            meta["json_declared_size"] = data.get("size")
            meta["json_declared_d"] = data.get("d")
        else:
            raise ValueError(f"Top-level JSON must be object or array in {path}")
        if not raw_pts:
            raise ValueError(f"Empty witness in {path}")
        pts = np.asarray(raw_pts, dtype=np.int64)
    else:
        rows: list[list[int]] = []
        for line in text.splitlines():
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("//"):
                continue
            s_clean = s.replace(",", " ").replace("(", " ").replace(")", " ").replace("[", " ").replace("]", " ")
            toks = s_clean.split()
            try:
                row = [int(t) for t in toks]
            except ValueError:
                continue
            if row:
                rows.append(row)
        if not rows:
            raise ValueError(f"No coordinate rows parsed from {path}")
        lengths = {len(r) for r in rows}
        if len(lengths) != 1:
            raise ValueError(f"Inconsistent row lengths {sorted(lengths)} in {path}")
        pts = np.asarray(rows, dtype=np.int64)

    if pts.ndim != 2 or pts.shape[0] == 0 or pts.shape[1] == 0:
        raise ValueError(f"Expected 2D non-empty coordinate matrix, got shape {pts.shape} in {path}")

    max_coord = int(pts.max())
    min_coord = int(pts.min())
    if q is None:
        if min_coord < 0:
            raise ValueError(f"Negative coordinate {min_coord} without explicit --q in {path}")
        if max_coord <= 4 and ("c5" in path.name.lower() or "C5" in path.name):
            q = 5
        else:
            q = 7 if max_coord < 7 else max_coord + 1
    if min_coord < 0 or max_coord >= q:
        raise ValueError(f"Coordinates out of range [0, {q - 1}] in {path}: min={min_coord}, max={max_coord}")
    return pts, int(q), meta


def _fq_rank(rows: np.ndarray, q: int) -> int:
    """Exact rank over F_q (for prime q) via Gaussian elimination."""
    if rows.size == 0 or rows.shape[0] == 0:
        return 0
    A = (rows.copy() % q).astype(np.int64)
    m, n = A.shape
    # Verify q is prime if q > 2 (for composite q, fallback to float64 matrix_rank warning? Here q=5,7.)
    r = 0
    for c in range(n):
        pivot = -1
        for i in range(r, m):
            if A[i, c] % q != 0:
                pivot = i
                break
        if pivot < 0:
            continue
        if pivot != r:
            A[[r, pivot]] = A[[pivot, r]]
        inv = pow(int(A[r, c] % q), q - 2, q)
        A[r, c:] = (A[r, c:] * inv) % q
        col = A[:, c]
        mask = (col != 0)
        mask[r] = False
        if np.any(mask):
            factors = col[mask, None]
            A[mask, c:] = (A[mask, c:] - factors * A[r, None, c:]) % q
        r += 1
        if r == m or r == n:
            break
    return int(r)


def _exact_conflict_count(pts: np.ndarray, q: int, chunk: int = 512) -> int:
    """Exact number of unordered conflicting pairs in C_q^{⊠ d}."""
    M = pts.shape[0]
    if M <= 1:
        return 0
    conflicts = 0
    for i in range(0, M, chunk):
        A = pts[i:i + chunk]
        B = pts[i:]
        diff = (A[:, None, :] - B[None, :, :]) % q
        adj = np.all((diff == 0) | (diff == 1) | (diff == q - 1), axis=2)
        rows = min(chunk, M - i)
        for r in range(rows):
            adj[r, :r + 1] = False
        conflicts += int(np.sum(adj))
    return conflicts


def _exact_cube_sums(x_int: np.ndarray) -> np.ndarray:
    """Exact integer convolution y = 1_{0,1}^d * x via d shift-add passes."""
    y = x_int.astype(np.int32, copy=True)
    for ax in range(y.ndim):
        y = y + np.roll(y, 1, axis=ax)
    return y


def _exact_additive_energy_from_subset(sub_pts: np.ndarray, q: int) -> int:
    """Exact E_add(S) = sum_t r_{S+S}(t)^2 for subset S in Z_q^d.

    Uses exact FFT when s^2 > q^d/2 and q^d <= MAX_EXACT_FFT_SIZE; otherwise uses
    exact branchless uint64 nibble-packed mod-q pairwise addition.
    """
    s, d = sub_pts.shape
    if s == 0:
        return 0
    if s == 1:
        return 1
    if s == 2:
        return 6
    qd = q ** d
    if s * s > (qd // 2) and qd <= MAX_EXACT_FFT_SIZE:
        xf = np.zeros((q,) * d, dtype=np.float64)
        xf[tuple(sub_pts.T)] = 1.0
        xh = np.fft.fftn(xf)
        mag2 = xh.real * xh.real + xh.imag * xh.imag
        return int(round(float((mag2 * mag2).sum() / float(qd))))
    # Branchless mod-q nibble packing for d <= 15, q <= 7
    if q <= 7 and d <= 15:
        shifts = np.arange(d, dtype=np.uint64) * np.uint64(4)
        packed = np.sum(sub_pts.astype(np.uint64) << shifts[None, :], axis=1, dtype=np.uint64)
        mask8 = np.uint64(0)
        mask1 = np.uint64(0)
        for j in range(d):
            mask8 |= np.uint64(8) << np.uint64(4 * j)
            mask1 |= np.uint64(1) << np.uint64(4 * j)
        add_bias = np.uint64(8 - q) * mask1
        q_u64 = np.uint64(q)
        iu, ju = np.triu_indices(s)
        sums = packed[iu] + packed[ju]
        ge_q = ((sums + add_bias) & mask8) >> np.uint64(3)
        sums_mod = sums - ge_q * q_u64
        weights = np.where(iu == ju, 1, 2).astype(np.int64)
        order = np.argsort(sums_mod, kind="mergesort")
        sm = sums_mod[order]
        wt = weights[order]
        change = np.empty(sm.size, dtype=bool)
        change[0] = True
        change[1:] = sm[1:] != sm[:-1]
        starts = np.flatnonzero(change)
        grp_sums = np.add.reduceat(wt, starts)
        return int(np.sum(grp_sums * grp_sums))
    # Fallback: tuple dict
    counts: dict[tuple[int, ...], int] = {}
    pts_list = [tuple(int(v) for v in row) for row in sub_pts]
    for i in range(s):
        a = pts_list[i]
        s2 = tuple((a[k] + a[k]) % q for k in range(d))
        counts[s2] = counts.get(s2, 0) + 1
        for j in range(i + 1, s):
            b = pts_list[j]
            sab = tuple((a[k] + b[k]) % q for k in range(d))
            counts[sab] = counts.get(sab, 0) + 2
    return int(sum(v * v for v in counts.values()))


def _compute_u3(
    pts: np.ndarray,
    q: int,
    r_diff: np.ndarray,
    e_add_I: int,
    rng_seed: int = 20261220,
    sample_budget: int = 2048,
) -> dict[str, Any]:
    """Compute Gowers U^3 ratio = (sum_h E_add(I cap (I-h))) / M^4.

    Exact whenever total work sum_{h: r_h >= 3} r_h^2 <= MAX_EXACT_U3_WORK.
    Otherwise uses exact contribution for h=0, r_h in {1, 2}, and all shifts with
    large r_h, plus stratified uniform random sampling with explicit stderr on the
    remaining shifts (exact flag strictly False).
    """
    M, d = pts.shape
    qd = q ** d
    r_flat = r_diff.ravel()
    num_nonzero_shifts = int(np.sum(r_flat > 0))
    num_r1 = int(np.sum(r_flat == 1))
    num_r2 = int(np.sum(r_flat == 2))
    r_ge3_idx = np.flatnonzero(r_flat >= 3)
    # Remove h=0 (index 0)
    r_ge3_idx = r_ge3_idx[r_ge3_idx != 0]

    # Build fast membership lookup
    pows = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    codes = pts @ pows
    present = np.zeros(qd, dtype=bool)
    present[codes] = True

    def decode_shift(flat_idx: int) -> np.ndarray:
        return np.asarray(_decode_vertex_index(int(flat_idx), d, q), dtype=np.int64)

    def shift_energy(h_idx: int) -> int:
        h = decode_shift(h_idx)
        shifted_codes = ((pts + h) % q) @ pows
        mask = present[shifted_codes]
        return _exact_additive_energy_from_subset(pts[mask], q)

    # Vectorized inversion symmetry h <-> -h: E(I cap (I-h)) == E(I cap (I+h))
    r_vals = r_flat[r_ge3_idx]
    tmp = r_ge3_idx.copy()
    coords_h = np.empty((r_ge3_idx.size, d), dtype=np.int64)
    for j in range(d - 1, -1, -1):
        coords_h[:, j] = tmp % q
        tmp //= q
    neg_coords = (-coords_h) % q
    neg_idx = neg_coords @ pows
    keep = r_ge3_idx <= neg_idx
    half_idx = r_ge3_idx[keep]
    half_r = r_vals[keep]
    is_self_neg = (q % 2 == 0)

    total_work = int(np.sum(half_r.astype(np.int64) ** 2))
    base_exact = e_add_I + num_r1 * 1 + num_r2 * 6

    if total_work <= MAX_EXACT_U3_WORK and not is_self_neg:
        acc = 0
        for h_idx in half_idx.tolist():
            acc += 2 * shift_energy(h_idx)
        u3_num = base_exact + acc
        return {
            "U3_ratio": float(u3_num / (M ** 4)),
            "U3_gowers_norm8": float(u3_num / (float(qd) ** 4)),
            "U3_num": int(u3_num),
            "U3_exact": True,
            "U3_stderr": 0.0,
            "U3_method": "exact",
            "U3_num_nonzero_shifts": num_nonzero_shifts,
            "U3_num_r1_shifts": num_r1,
            "U3_num_r2_shifts": num_r2,
            "U3_num_r_ge3_half_shifts": int(half_idx.size),
        }

    # Stratified sampling: compute exact for largest r_h shifts until budget/2,
    # then sample remaining strata proportional to count * r^3 (Neyman-like).
    order = np.argsort(-half_r)
    half_idx = half_idx[order]
    half_r = half_r[order]

    top_k = min(32, int(half_idx.size))
    top_exact = 0
    for h_idx in half_idx[:top_k].tolist():
        if q % 2 == 0:
            hv = _decode_vertex_index(h_idx, d, q)
            nv = [(-c) % q for c in hv]
            mult = 1 if hv == nv else 2
        else:
            mult = 2
        top_exact += mult * shift_energy(h_idx)

    rem_idx = half_idx[top_k:]
    rem_r = half_r[top_k:]
    if rem_idx.size == 0:
        u3_num = base_exact + top_exact
        return {
            "U3_ratio": float(u3_num / (M ** 4)),
            "U3_gowers_norm8": float(u3_num / (float(qd) ** 4)),
            "U3_num": int(u3_num),
            "U3_exact": True,
            "U3_stderr": 0.0,
            "U3_method": "exact",
            "U3_num_nonzero_shifts": num_nonzero_shifts,
            "U3_num_r1_shifts": num_r1,
            "U3_num_r2_shifts": num_r2,
            "U3_num_r_ge3_half_shifts": int(half_idx.size),
        }

    rng = np.random.default_rng(rng_seed)
    # Build strata on rem_r: quantiles by unique r values (group into <= 8 bins)
    edges = np.unique(np.quantile(rem_r, np.linspace(0.0, 1.0, 9)))
    strata: list[np.ndarray] = []
    if edges.size <= 2:
        strata.append(rem_idx)
    else:
        for b in range(edges.size - 1):
            if b < edges.size - 2:
                m = (rem_r >= edges[b]) & (rem_r < edges[b + 1])
            else:
                m = (rem_r >= edges[b]) & (rem_r <= edges[b + 1])
            if np.any(m):
                strata.append(rem_idx[m])

    # Weight allocation by sum(r^3) proxy
    weights = np.array([float(np.sum(r_flat[st].astype(np.float64) ** 3)) for st in strata])
    alloc_raw = np.maximum(8, np.rint(sample_budget * weights / max(weights.sum(), 1.0)).astype(int))

    est_rem = 0.0
    var_rem = 0.0
    total_sampled = 0
    for st, n_take in zip(strata, alloc_raw.tolist()):
        N_s = st.size
        if n_take >= N_s:
            vals = []
            for h_idx in st.tolist():
                mult = 2
                if q % 2 == 0:
                    hv = _decode_vertex_index(h_idx, d, q)
                    if hv == [(-c) % q for c in hv]:
                        mult = 1
                vals.append(mult * float(shift_energy(h_idx)))
            est_rem += sum(vals)
            total_sampled += N_s
        else:
            pick = rng.choice(st, size=n_take, replace=False)
            vals = []
            for h_idx in pick.tolist():
                mult = 2
                if q % 2 == 0:
                    hv = _decode_vertex_index(h_idx, d, q)
                    if hv == [(-c) % q for c in hv]:
                        mult = 1
                vals.append(mult * float(shift_energy(h_idx)))
            arr = np.asarray(vals, dtype=np.float64)
            mean_v = float(arr.mean())
            var_v = float(arr.var(ddof=1)) if n_take > 1 else 0.0
            est_rem += N_s * mean_v
            # Finite-population correction
            var_rem += (N_s ** 2) * (1.0 - n_take / N_s) * var_v / n_take
            total_sampled += n_take

    u3_est = float(base_exact + top_exact) + est_rem
    u3_se = math.sqrt(max(0.0, var_rem))
    return {
        "U3_ratio": float(u3_est / (float(M) ** 4)),
        "U3_gowers_norm8": float(u3_est / (float(qd) ** 4)),
        "U3_num_estimate": float(u3_est),
        "U3_exact": False,
        "U3_stderr": float(u3_se / (float(M) ** 4)),
        "U3_method": f"stratified_exact_top{top_k}_sampled{total_sampled}",
        "U3_num_nonzero_shifts": num_nonzero_shifts,
        "U3_num_r1_shifts": num_r1,
        "U3_num_r2_shifts": num_r2,
        "U3_num_r_ge3_half_shifts": int(half_idx.size),
    }


def _check_function_graph(pts: np.ndarray, q: int) -> tuple[bool, list[int]]:
    """Check if pts is a pure function graph x_j = f(x_{-j}) for any coordinate j."""
    M, d = pts.shape
    if d <= 1:
        return True, [0] if M <= 1 else []
    good: list[int] = []
    for j in range(d):
        other = np.delete(pts, j, axis=1)
        # Check uniqueness of rows in `other`
        pows = q ** np.arange(d - 2, -1, -1, dtype=np.int64)
        # Avoid overflow if d large
        if q ** (d - 1) < (1 << 62):
            keys = other @ pows
            if np.unique(keys).size == M:
                good.append(j)
        else:
            if len({tuple(r.tolist()) for r in other}) == M:
                good.append(j)
    return len(good) > 0, good


def analyze_witness(
    name: str,
    pts: np.ndarray,
    q: int = 7,
    meta: dict[str, Any] | None = None,
    thresholds: tuple[float, ...] = DEFAULT_THRESHOLDS,
    compute_u3: bool = True,
    u3_sample_budget: int = 512,
) -> dict[str, Any]:
    """Run full Property-P battery on pts[M, d] in Z_q^d."""
    t0 = time.monotonic()
    M, d = pts.shape
    qd = q ** d

    # 1. Duplicates & exact independence
    if qd < (1 << 62):
        pows = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
        codes = pts @ pows
        unique_codes, counts = np.unique(codes, return_counts=True)
        dups = int(M - unique_codes.size)
        has_dups = dups > 0
    else:
        seen = set()
        dups = 0
        for row in pts:
            t = tuple(int(v) for v in row)
            if t in seen:
                dups += 1
            else:
                seen.add(t)
        has_dups = dups > 0

    use_full_grid = qd <= MAX_EXACT_FFT_SIZE
    x_int: np.ndarray | None = None
    y_int: np.ndarray | None = None
    conflicts: int | None = None

    if use_full_grid:
        x_int = np.zeros((q,) * d, dtype=np.int32)
        np.add.at(x_int, tuple(pts.T), 1)
        y_int = _exact_cube_sums(x_int)
        max_y = int(y_int.max())
        cube_collisions = int(np.sum(y_int >= 2))
        if not has_dups and max_y <= 1:
            conflicts = 0
            is_ind = True
        else:
            is_ind = False
            if M <= 6000:
                conflicts = _exact_conflict_count(pts, q) if not has_dups else -1
    else:
        max_y = -1
        cube_collisions = -1
        conflicts = _exact_conflict_count(pts, q) if (not has_dups and M <= 6000) else None
        is_ind = (not has_dups and conflicts == 0) if conflicts is not None else False

    v_q = vartheta_cycle(q)
    v_pow_d = v_q ** d
    basic: dict[str, Any] = {
        "name": name,
        "d": int(d),
        "q": int(q),
        "M": int(M),
        "q_pow_d": int(qd),
        "dups": dups,
        "conflicts": conflicts,
        "is_independent_set": bool(is_ind),
        "rate_M_pow_1_over_d": float(M ** (1.0 / d)),
        "log2_rate": float(math.log2(M) / d),
        "density": float(M / qd),
        "vartheta_Cq": float(v_q),
        "vartheta_pow_d": float(v_pow_d),
        "vartheta_floor": int(math.floor(v_pow_d)),
        "theta_ratio": float(M / v_pow_d),
        "deficit_from_vartheta": float(v_pow_d - M),
    }

    # 2. Slice stats & 3-coset vertex slab (always fast!)
    slice_stats = []
    total_empty_slices = 0
    max_3coset_vertex_share = 0.0
    max_1d_marginal_over_M = 0.0
    for j in range(d):
        cnt = np.bincount(pts[:, j], minlength=q).astype(np.int64)
        cmin = int(cnt.min())
        cmax = int(cnt.max())
        n_empty = int(np.sum(cnt == 0))
        total_empty_slices += n_empty
        slice_stats.append({
            "coord": j,
            "counts": cnt.tolist(),
            "min": cmin,
            "max": cmax,
            "max_over_min": float(cmax / cmin) if cmin > 0 else None,
            "num_empty": n_empty,
        })
        best3 = max(int(cnt[s % q] + cnt[(s + 1) % q] + cnt[(s + 2) % q]) for s in range(q))
        max_3coset_vertex_share = max(max_3coset_vertex_share, best3 / float(M))
        F1 = np.abs(np.fft.fft(cnt.astype(np.float64))) / float(M)
        max_1d_marginal_over_M = max(max_1d_marginal_over_M, float(F1[1:].max()))

    global_slice_min = min(s["min"] for s in slice_stats)
    global_slice_max = max(s["max"] for s in slice_stats)

    # Max 2D marginal |xhat|/M
    max_2d_marginal_over_M = 0.0
    if d >= 2:
        for i in range(d):
            pi = pts[:, i]
            for j in range(i + 1, d):
                hist = np.bincount(pi * q + pts[:, j], minlength=q * q).reshape(q, q).astype(np.float64)
                F2 = np.abs(np.fft.fft2(hist)) / float(M)
                max_2d_marginal_over_M = max(max_2d_marginal_over_M, float(F2[1:, 1:].max()))

    # 3. Reflection chirality (always fast!)
    if qd < (1 << 62):
        neg_codes = ((-pts) % q) @ pows
        code_set = set(codes.tolist())
        neg_overlap = int(sum(1 for nc in neg_codes.tolist() if nc in code_set))
    else:
        pt_set = {tuple(int(v) for v in r) for r in pts}
        neg_overlap = int(sum(1 for r in pts if tuple(((-v) % q) for v in r) in pt_set))

    # 4. Linearity (always fast pieces: affine rank, scaling stab, pure function graph)
    affine_rank = _fq_rank((pts - pts[0]) % q, q) if M > 1 else 0
    is_affine_subspace = (M == q ** affine_rank) and (dups == 0)
    scaling_stab_order = 1
    if qd < (1 << 62):
        code_set = set(codes.tolist())
        for a in range(2, q):
            sc = ((a * pts) % q) @ pows
            if all(int(c) in code_set for c in sc.tolist()):
                scaling_stab_order += 1
    is_func_graph, func_coords = _check_function_graph(pts, q)

    fourier: dict[str, Any] = {"exact_fft": False}
    bohr_rank: dict[str, Any] = {}
    additive: dict[str, Any] = {}
    b0_leakage: dict[str, Any] = {}
    booleanity: dict[str, Any] = {}
    chirality: dict[str, Any] = {
        "neg_overlap": neg_overlap,
        "chirality_ratio": float(neg_overlap / float(M)),
        "reflection_is_self_neg": bool(neg_overlap == M),
    }
    holes: dict[str, Any] = {}
    stab_order: int | None = None
    stab_rank: int | None = None
    num_cosets: int | None = None

    if use_full_grid and x_int is not None and y_int is not None:
        xf = x_int.astype(np.float64)
        xhat = np.fft.fftn(xf)  # unnormalized: xhat[0] = M
        mag2 = xhat.real * xhat.real + xhat.imag * xhat.imag
        mag_flat = np.sqrt(mag2)
        total_parseval = float(mag2.sum())
        np_mass = float(total_parseval - float(M * M))
        expected_np_mass = float(M * (qd - M)) if dups == 0 else np_mass

        # Compute stop-band count b(chi) = #{j : chi_j in {+-floor(q/2)}} and Hamming weight w(chi)
        half_q = q // 2
        stop_vals = (half_q, q - half_q)
        b_arr = np.zeros((q,) * d, dtype=np.int8)
        hw_arr = np.zeros((q,) * d, dtype=np.int8)
        for ax in range(d):
            shape = [1] * d
            shape[ax] = q
            idx = np.arange(q, dtype=np.int64).reshape(shape)
            b_arr = b_arr + ((idx == stop_vals[0]) | (idx == stop_vals[1])).astype(np.int8)
            hw_arr = hw_arr + (idx != 0).astype(np.int8)

        # Non-principal masks
        not_dc = np.ones((q,) * d, dtype=bool)
        not_dc.flat[0] = False
        b0_np_mask = (b_arr == 0) & not_dc
        b_ge1_mask = b_arr >= 1

        mag_over_M = mag_flat / float(M)
        mag_over_M_np = mag_over_M.copy()
        mag_over_M_np.flat[0] = 0.0

        argmax_flat = int(np.argmax(mag_over_M_np))
        argmax_freq = _decode_vertex_index(argmax_flat, d, q)
        max_abs_xhat_over_M = float(mag_over_M_np.flat[argmax_flat])
        max_b0_np = float(mag_over_M[b0_np_mask].max()) if np.any(b0_np_mask) else 0.0
        max_b_ge1 = float(mag_over_M[b_ge1_mask].max()) if np.any(b_ge1_mask) else 0.0

        # b-shell Parseval
        b_shell_masses: dict[str, float] = {}
        b_shell_shares: dict[str, float] = {}
        for k in range(d + 1):
            mk = (b_arr == k)
            if k == 0:
                mk.flat[0] = False
            mass_k = float(mag2[mk].sum())
            b_shell_masses[str(k)] = mass_k
            b_shell_shares[str(k)] = float(mass_k / np_mass) if np_mass > 0 else 0.0
        b1_to_3 = sum(b_shell_shares.get(str(k), 0.0) for k in (1, 2, 3))

        # Hamming-weight shell Parseval
        hamming_shell_shares: dict[str, float] = {}
        for w in range(1, d + 1):
            mw = (hw_arr == w)
            hamming_shell_shares[str(w)] = float(mag2[mw].sum() / np_mass) if np_mass > 0 else 0.0

        # Max single-coordinate 3-coset slab share of non-principal mass
        max_3coset_np_mass_share = 0.0
        for ax in range(d):
            # Sum |xhat|^2 over all axes except ax
            axes_other = tuple(a for a in range(d) if a != ax)
            slice_mass = mag2.sum(axis=axes_other)
            # Exclude DC (0) from slice_mass[0]
            slice_mass_np = slice_mass.copy()
            slice_mass_np[0] = max(0.0, slice_mass_np[0] - float(M * M))
            best3_m = max(float(slice_mass_np[s % q] + slice_mass_np[(s + 1) % q] + slice_mass_np[(s + 2) % q]) for s in range(q))
            if np_mass > 0:
                max_3coset_np_mass_share = max(max_3coset_np_mass_share, best3_m / np_mass)

        # Top-10 non-principal modes
        flat_np = mag_over_M_np.ravel()
        k_top = min(10, flat_np.size - 1)
        top_idx = np.argpartition(-flat_np, k_top)[:k_top]
        top_idx = top_idx[np.argsort(-flat_np[top_idx])]
        top_modes = []
        for idx_f in top_idx.tolist():
            freq = _decode_vertex_index(int(idx_f), d, q)
            val = complex(xhat.flat[int(idx_f)]) / float(M)
            top_modes.append({
                "freq": freq,
                "abs_xhat_over_M": float(abs(val)),
                "phase_rad": float(math.atan2(val.imag, val.real)),
                "b": int(b_arr.flat[int(idx_f)]),
                "hamming": int(hw_arr.flat[int(idx_f)]),
            })

        # L4 norm
        mag4_np_sum = float((mag2[not_dc] ** 2).sum())
        e_add_float = float((mag2 ** 2).sum() / qd)
        e_add_int = int(round(e_add_float))

        fourier = {
            "exact_fft": True,
            "max_abs_xhat_over_M": max_abs_xhat_over_M,
            "argmax_freq": argmax_freq,
            "argmax_b": int(b_arr.flat[argmax_flat]),
            "argmax_hamming": int(hw_arr.flat[argmax_flat]),
            "max_b0_nonprincipal_over_M": max_b0_np,
            "max_b_ge1_over_M": max_b_ge1,
            "max_1d_marginal_over_M": max_1d_marginal_over_M,
            "max_2d_marginal_over_M": max_2d_marginal_over_M,
            "nonprincipal_parseval_mass": np_mass,
            "parseval_rel_err": float(abs(np_mass - expected_np_mass) / max(1.0, expected_np_mass)),
            "L4_sum_nonprincipal_over_M4": float(mag4_np_sum / (float(M) ** 4)),
            "L4_sum_nonprincipal_over_qd_M2": float(mag4_np_sum / (float(qd) * float(M) ** 2)),
            "b0_nonprincipal_share": b_shell_shares["0"],
            "b1_share": b_shell_shares.get("1", 0.0),
            "b1_to_3_share": float(b1_to_3),
            "b_shell_shares": b_shell_shares,
            "b_shell_masses": b_shell_masses,
            "hamming_shell_shares": hamming_shell_shares,
            "max_3coset_vertex_share": float(max_3coset_vertex_share),
            "max_3coset_np_mass_share": float(max_3coset_np_mass_share),
            "top_modes": top_modes,
        }

        # Bohr rank across thresholds
        b1_mask = (b_arr == 1)
        by_thr: dict[str, Any] = {}
        for thr in thresholds:
            key = f"{thr:.2f}".replace(".", "p")
            heavy_np_idx = np.flatnonzero(mag_over_M_np.ravel() >= thr)
            heavy_b1_idx = np.flatnonzero((mag_over_M_np * b1_mask).ravel() >= thr)
            if heavy_b1_idx.size > 0:
                b1_vecs = np.asarray([_decode_vertex_index(int(i), d, q) for i in heavy_b1_idx.tolist()], dtype=np.int64)
                r_b1 = _fq_rank(b1_vecs, q)
            else:
                r_b1 = 0
            if heavy_np_idx.size > 0:
                np_vecs = np.asarray([_decode_vertex_index(int(i), d, q) for i in heavy_np_idx.tolist()], dtype=np.int64)
                r_np = _fq_rank(np_vecs, q)
            else:
                r_np = 0
            by_thr[key] = {
                "threshold": float(thr),
                "heavy_np_count": int(heavy_np_idx.size),
                "heavy_b1_count": int(heavy_b1_idx.size),
                "heavy_b1_rank": int(r_b1),
                "heavy_b1_full_rank": bool(r_b1 == d),
                "heavy_np_rank": int(r_np),
                "heavy_np_full_rank": bool(r_np == d),
            }
        # Also expose flat convenience shortcuts at canonical tau=0.25 and 0.50
        bohr_rank = {
            "by_threshold": by_thr,
            "heavy_b1_0p25_count": by_thr.get("0p25", {}).get("heavy_b1_count"),
            "heavy_b1_0p25_rank": by_thr.get("0p25", {}).get("heavy_b1_rank"),
            "heavy_b1_0p25_full_rank": by_thr.get("0p25", {}).get("heavy_b1_full_rank"),
            "heavy_np_0p50_count": by_thr.get("0p50", {}).get("heavy_np_count"),
        }

        # Additive combinatorics: exact r_{I-I}, r_{I+I}, E_add, U^3
        r_diff_f = np.fft.ifftn(mag2).real
        r_diff = np.rint(r_diff_f).astype(np.int64)
        diff_set_size = int(np.sum(r_diff > 0))
        # Exact B_0-conflict-avoidance check on r_diff: {-1,0,1}^d \ {0}
        b_idx = [0, 1, q - 1]
        ball = r_diff[np.ix_(*([b_idx] * d))]
        b0_conflicts_sum = int(ball.sum() - ball.flat[0])

        r_sum_f = np.fft.ifftn(xhat * xhat).real
        r_sum = np.rint(r_sum_f).astype(np.int64)
        sum_set_size = int(np.sum(r_sum > 0))

        # Exact translation stabilizer from r_diff == M
        stab_idx = np.flatnonzero(r_diff.ravel() == M)
        stab_order = int(stab_idx.size)
        if stab_order > 1:
            stab_vecs = np.asarray([_decode_vertex_index(int(i), d, q) for i in stab_idx.tolist() if i != 0], dtype=np.int64)
            stab_rank = _fq_rank(stab_vecs, q)
        else:
            stab_rank = 0
        num_cosets = int(M // stab_order) if (stab_order > 0 and M % stab_order == 0) else None

        # Shifted chirality from r_sum
        max_shifted_idx = int(np.argmax(r_sum.ravel()))
        max_shifted_overlap = int(r_sum.flat[max_shifted_idx])
        best_center_sum = _decode_vertex_index(max_shifted_idx, d, q)
        chirality["max_shifted_overlap"] = max_shifted_overlap
        chirality["max_shifted_chirality_ratio"] = float(max_shifted_overlap / float(M))
        chirality["is_centrosymmetric"] = bool(max_shifted_overlap == M)
        chirality["best_center_sum"] = best_center_sum

        additive = {
            "E_add": e_add_int,
            "E_add_over_M3": float(e_add_int / (float(M) ** 3)),
            "E_add_random_baseline": float(M / float(qd)),
            "E_add_excess_ratio": float((e_add_int / (float(M) ** 3)) / (float(M) / float(qd))),
            "diff_set_size": diff_set_size,
            "diff_set_density": float(diff_set_size / float(qd)),
            "sum_set_size": sum_set_size,
            "doubling_K": float(sum_set_size / float(M)),
            "b0_conflict_free_verified": bool(b0_conflicts_sum == 0 and dups == 0),
        }
        if compute_u3 and dups == 0:
            u3_info = _compute_u3(pts, q, r_diff, e_add_int, sample_budget=u3_sample_budget)
            additive.update(u3_info)

        # B_0-leakage: exact coherent vs incoherent (h_{B>=1} * h_{B>=1}) into B_0 \ {0}
        # Define h = xhat / M. Convolution: (h_B1 * h_B1)(chi) = (1/q^d) sum_{xi in B1, chi-xi in B1} h(xi)h(chi-xi)
        # Via FFT: if z = IFFT(h_B1), then FFT(z^2) = (1/q^d) (h_B1 * h_B1)
        xhat_b1 = np.where(b_ge1_mask, xhat / float(M), 0.0 + 0.0j)
        z_b1 = np.fft.ifftn(xhat_b1)
        g_coh = np.fft.fftn(z_b1 * z_b1)
        g_coh_mag2 = g_coh.real * g_coh.real + g_coh.imag * g_coh.imag
        coh_b0_leak = float(g_coh_mag2[b0_np_mask].sum())
        coh_total_sq = float(g_coh_mag2.sum())

        # Incoherent zero-phase baseline: (1/q^{2d}) (|h_B1|^2 * |h_B1|^2)(chi)
        a_b1 = np.where(b_ge1_mask, mag2 / float(M * M), 0.0)
        z_a = np.fft.ifftn(a_b1).real
        g_inc = np.fft.fftn(z_a * z_a).real
        inc_b0_leak = float(max(0.0, g_inc[b0_np_mask].sum()))

        # S_3 coherent triple-product alignment between h_{B>=1}*h_{B>=1} and h on B_0\{0}
        h_b0 = np.where(b0_np_mask, xhat / float(M), 0.0 + 0.0j)
        s3_cross = np.vdot(h_b0, g_coh).real
        s3_cross_abs = float(np.sum(np.abs(h_b0) * np.sqrt(g_coh_mag2)))
        s3_coh_eff = float(s3_cross / s3_cross_abs) if s3_cross_abs > 0 else 0.0

        b0_leakage = {
            "b0_nonprincipal_share": b_shell_shares["0"],
            "coherent_b0_leak_energy": coh_b0_leak,
            "incoherent_b0_leak_energy": inc_b0_leak,
            "coherent_over_incoherent": float(coh_b0_leak / inc_b0_leak) if inc_b0_leak > 0 else 0.0,
            "phase_suppression_ratio": float(inc_b0_leak / coh_b0_leak) if coh_b0_leak > 0 else None,
            "coherent_leak_share_of_conv_norm": float(coh_b0_leak / coh_total_sq) if coh_total_sq > 0 else 0.0,
            "random_phase_q_minus_2_over_q_pow_d": float(((q - 2.0) / float(q)) ** d),
            "b0_share_suppression_vs_random_phase": (
                float((((q - 2.0) / float(q)) ** d) / b_shell_shares["0"]) if b_shell_shares["0"] > 0 else None
            ),
            "S3_cross_b0_b1b1": float(s3_cross),
            "S3_cross_abs": s3_cross_abs,
            "S3_cross_coherence": s3_coh_eff,
        }

        # Optimal-face Booleanity: Phi_d, Psi_d, E_edge, Lovasz balance, weighted Parseval
        sum_x2 = float(np.sum(x_int.astype(np.float64) ** 2))
        sum_y2 = float(np.sum(y_int.astype(np.float64) ** 2))
        mean_y = float(y_int.mean())
        var_y = float(np.var(y_int.astype(np.float64)))
        phi_M = float(sum_x2 / float(M))
        psi_M = float(sum_y2 / ((2.0 ** d) * float(M)))
        phi_theta = float(sum_x2 / v_pow_d)
        psi_theta = float(sum_y2 / ((2.0 * v_q) ** d))

        # Lovasz weight per 1D frequency k: 1 + 2*cos(2*pi*k/q)/(1 + cos(pi/q)) (exact for odd C_q:
        # optimal J_theta eigenvalues: 1 - cos(2*pi*k/q)/cos(pi/q) >= 0, =0 iff k in {+-floor(q/2)})
        # Actually, for the Lovasz theta matrix M_1(i,j) = 1 if i=j, c_1 if |i-j|=1, 0 else,
        # where c_1 = 1/(2*cos(pi/q)): eigenvalues are lam_1(k) = 1 + cos(2*pi*k/q)/cos(pi/q) >= 0!
        # lam_1(0) = 1 + 1/cos(pi/q) = q/vartheta(C_q), and lam_1(+-floor(q/2)) = 0!
        if q % 2 == 1 and q >= 3:
            c_pi = math.cos(math.pi / q)
            lam1 = np.array([1.0 + math.cos(2.0 * math.pi * k / q) / c_pi for k in range(q)], dtype=np.float64)
            # Clean exact zeros on stop-band
            lam1[stop_vals[0]] = 0.0
            lam1[stop_vals[1]] = 0.0
            lam_d = lam1
            for _ in range(d - 1):
                lam_d = np.multiply.outer(lam_d, lam1)
            lov_delta = float(np.sum(lam_d[not_dc] * mag2[not_dc]) / (float(M) ** 2))
            # Exact: sum_{all} lam_d(chi) |xhat|^2 = q^d * sum x^2 (for independent set)
            lov_norm_lhs = float(np.sum(lam_d * mag2) / float(qd))
            lov_norm_rhs = float(M)
            lov_id_err = float(abs(lov_norm_lhs - lov_norm_rhs) / max(1.0, lov_norm_rhs))
        else:
            lov_delta = None
            lov_id_err = None

        # Pure g-Parseval weight w(chi) = prod 4 cos^2(pi*chi_j/q)
        w1 = np.array([4.0 * (math.cos(math.pi * k / q) ** 2) for k in range(q)], dtype=np.float64)
        wd = w1
        for _ in range(d - 1):
            wd = np.multiply.outer(wd, w1)
        g_parseval_lhs = float(np.sum(wd[not_dc] * mag2[not_dc]))
        g_parseval_B = float(qd * qd * var_y)

        booleanity = {
            "max_y": int(max_y),
            "cube_collisions": int(cube_collisions),
            "Phi_d_at_M": phi_M,
            "Psi_d_at_M": psi_M,
            "E_edge_at_M": float(psi_M - phi_M),
            "Phi_d_at_vartheta": phi_theta,
            "Psi_d_at_vartheta": psi_theta,
            "E_edge_at_vartheta": float(psi_theta - phi_theta),
            "var_y": var_y,
            "mean_y": mean_y,
            "lovasz_non_dc_weighted_energy": lov_delta,
            "lovasz_identity_rel_err": lov_id_err,
            "g_parseval_weighted_mass": g_parseval_lhs,
            "g_parseval_var_budget": g_parseval_B,
            "g_parseval_ratio": float(g_parseval_lhs / g_parseval_B) if g_parseval_B > 0 else 0.0,
        }

        # Hole density: exact 2^d-cube packing I + {0,1}^d
        covered = (y_int >= 1)
        covered_count = int(covered.sum())
        hole_count = int(qd - covered_count)
        hole_mat = (~covered)
        # 1D-line hole counts across all coordinates
        line_min = q
        line_max = 0
        for ax in range(d):
            lc = hole_mat.sum(axis=ax)
            line_min = min(line_min, int(lc.min()))
            line_max = max(line_max, int(lc.max()))
        holes = {
            "covered_count": covered_count,
            "covered_fraction": float(covered_count / float(qd)),
            "expected_2vartheta_over_q_pow_d": float(((2.0 * v_q) / float(q)) ** d),
            "hole_count": hole_count,
            "hole_density": float(hole_count / float(qd)),
            "cube_packing_exact": bool(covered_count == (2 ** d) * M and dups == 0),
            "line_hole_min": int(line_min),
            "line_hole_max": int(line_max),
            "line_hole_mean": float(hole_count / float(q ** (d - 1))),
            "hole_count_ge_q_pow_d_minus_1": bool(hole_count >= q ** (d - 1)),
        }

    linearity_and_slices: dict[str, Any] = {
        "stab_order": stab_order,
        "stab_rank": stab_rank,
        "num_cosets": num_cosets,
        "is_translation_periodic": bool(stab_order is not None and stab_order > 1),
        "scaling_stab_order": int(scaling_stab_order),
        "affine_rank": int(affine_rank),
        "is_affine_subspace": bool(is_affine_subspace),
        "is_pure_function_graph": bool(is_func_graph),
        "function_graph_coords": func_coords,
        "global_slice_min": int(global_slice_min),
        "global_slice_max": int(global_slice_max),
        "global_slice_max_over_min": float(global_slice_max / global_slice_min) if global_slice_min > 0 else None,
        "total_empty_slices": int(total_empty_slices),
        "has_empty_slice": bool(total_empty_slices > 0),
        "slice_stats_per_coord": slice_stats,
    }

    elapsed = time.monotonic() - t0
    return {
        "name": name,
        "runtime_seconds": round(elapsed, 4),
        "meta": meta or {},
        "basic": basic,
        "fourier": fourier,
        "bohr_rank": bohr_rank,
        "additive": additive,
        "b0_leakage": b0_leakage,
        "booleanity": booleanity,
        "chirality": chirality,
        "holes": holes,
        "linearity_and_slices": linearity_and_slices,
    }


def _lookup_dotted(record: dict[str, Any], dotted: str) -> Any:
    cur: Any = record
    for part in dotted.split("."):
        if isinstance(cur, dict) and part in cur:
            cur = cur[part]
        else:
            raise KeyError(f"Field '{dotted}' not found (missing '{part}')")
    return cur


_OPS = {
    "==": lambda a, b: a == b,
    "!=": lambda a, b: a != b,
    "<=": lambda a, b: a <= b,
    ">=": lambda a, b: a >= b,
    "<": lambda a, b: a < b,
    ">": lambda a, b: a > b,
}


def eval_predicate(record: dict[str, Any], expr: str) -> dict[str, Any]:
    """Safely evaluate a predicate like 'fourier.max_abs_xhat_over_M >= 0.5' or 'lhs == basic.d'."""
    for op in ("<=", ">=", "==", "!=", "<", ">"):
        if op in expr:
            lhs_s, rhs_s = expr.split(op, 1)
            lhs_s = lhs_s.strip()
            rhs_s = rhs_s.strip()
            lhs = _lookup_dotted(record, lhs_s)
            try:
                rhs = ast.literal_eval(rhs_s)
            except (ValueError, SyntaxError):
                rhs = _lookup_dotted(record, rhs_s)
            ok = bool(_OPS[op](lhs, rhs))
            return {"expr": expr, "passed": ok, "lhs": lhs, "op": op, "rhs": rhs}
    raise ValueError(f"Predicate must contain one of {list(_OPS.keys())}: {expr}")


def _build_default_controls() -> list[tuple[str, np.ndarray, int, dict[str, Any]]]:
    """Calibration controls + adversarial counterexample controls for self-verification."""
    controls: list[tuple[str, np.ndarray, int, dict[str, Any]]] = []

    # 1. C_5^2 optimal linear code (size 5)
    c5_2 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int64)
    controls.append(("ctrl_C5_sq_linear_5", c5_2, 5, {"role": "calibration_linear_tight"}))

    # 2. C_5^4 nonlinear keyed-flat optimal code (size 25, from calibration_suite.py)
    pts_c5_4 = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts_c5_4.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    controls.append(("ctrl_C5_4d_keyed_flat_25", np.array(pts_c5_4, dtype=np.int64), 5, {"role": "calibration_nonlinear_tight"}))

    # 3. C_7^1 optimal set {0, 2, 4} (size 3)
    controls.append(("ctrl_C7_d1_3", np.array([[0], [2], [4]], dtype=np.int64), 7, {"role": "calibration_C7_d1"}))

    # 4. C_7^2 optimal set (size 10, verified zero-conflict)
    c7_2 = np.array([(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], dtype=np.int64)
    controls.append(("ctrl_C7_d2_10", c7_2, 7, {"role": "calibration_C7_d2"}))

    # 5. C_7^3 linear subgroup {(t, 2t, 3t) mod 7} (size 7, centrosymmetric & affine subspace)
    c7_3_lin = np.array([(t, (2 * t) % 7, (3 * t) % 7) for t in range(7)], dtype=np.int64)
    controls.append(("ctrl_C7_d3_linear_7", c7_3_lin, 7, {"role": "adversarial_linear_centrosymmetric"}))

    # 6. Adversarial R3 empty-slice embedding: d=4 M=108 embedded into d=5 as (0, v)
    p_d4, _, _ = load_witness(REPO_ROOT / STAGED_RECORDS[0][1], q_override=7)
    emb = np.hstack([np.zeros((p_d4.shape[0], 1), dtype=np.int64), p_d4])
    controls.append(("ctrl_C7_d5_embedded_empty_slices_108", emb, 7, {"role": "adversarial_R3_empty_slices"}))

    # 7. Adversarial conflicting non-independent set in C_7^2
    bad_pts = np.vstack([c7_2, np.array([[0, 1]], dtype=np.int64)])
    controls.append(("ctrl_C7_d2_conflicting_11", bad_pts, 7, {"role": "adversarial_conflict_detector"}))

    return controls


def _print_summary_table(reports: list[dict[str, Any]]) -> None:
    hdr = (
        f"{'name':<36} {'q':>2} {'d':>2} {'M':>5} {'ind':>3} {'rate':>7} "
        f"{'max|x|':>7} {'b0%':>6} {'b1%':>6} {'hb1r':>5} {'Eadd':>7} {'U3':>7} {'chir':>6} {'hole%':>6} {'emp':>3} {'t(s)':>5}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in reports:
        b = r["basic"]
        f = r["fourier"]
        br = r["bohr_rank"]
        a = r["additive"]
        ch = r["chirality"]
        ho = r["holes"]
        ls = r["linearity_and_slices"]
        ind_s = "OK" if b["is_independent_set"] else "BAD"
        max_x = f"{f['max_abs_xhat_over_M']:.4f}" if f.get("exact_fft") else "n/a"
        b0s = f"{100.0 * f['b0_nonprincipal_share']:.2f}" if f.get("exact_fft") else "n/a"
        b1s = f"{100.0 * f['b1_share']:.2f}" if f.get("exact_fft") else "n/a"
        hb1r = f"{br['heavy_b1_0p25_rank']}/{b['d']}" if br.get("heavy_b1_0p25_rank") is not None else "n/a"
        eadd = f"{a['E_add_over_M3']:.4f}" if "E_add_over_M3" in a else "n/a"
        u3s = f"{a['U3_ratio']:.4f}" if "U3_ratio" in a else "n/a"
        if a.get("U3_exact") is False:
            u3s = "~" + u3s[:6]
        chs = f"{ch['chirality_ratio']:.3f}"
        hos = f"{100.0 * ho['hole_density']:.2f}" if "hole_density" in ho else "n/a"
        print(
            f"{r['name']:<36} {b['q']:>2} {b['d']:>2} {b['M']:>5} {ind_s:>3} {b['rate_M_pow_1_over_d']:>7.4f} "
            f"{max_x:>7} {b0s:>6} {b1s:>6} {hb1r:>5} {eadd:>7} {u3s:>7} {chs:>6} {hos:>6} {ls['total_empty_slices']:>3} {r['runtime_seconds']:>5.2f}"
        )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Fast Property-P counterexample test harness for C_q^{⊠ d} witnesses.")
    ap.add_argument("--files", nargs="*", help="Witness JSON/TXT file paths to analyze (default: staged records + controls)")
    ap.add_argument("--q", type=int, default=None, help="Cycle modulus q (auto-detected if omitted)")
    ap.add_argument("--no-u3", action="store_true", help="Skip Gowers U^3 computation for ultra-fast bulk sweeps")
    ap.add_argument("--u3-samples", type=int, default=512, help="Stratified sample budget for large-d U^3")
    ap.add_argument("--check", action="append", default=[], help="Property-P predicate, e.g. 'fourier.max_abs_xhat_over_M >= 0.5'")
    ap.add_argument("--json-out", type=str, default=None, help="Write full structured JSON report to this path")
    ap.add_argument("--quiet", action="store_true", help="Suppress summary table on stdout")
    args = ap.parse_args(argv)

    t_start = time.monotonic()
    reports: list[dict[str, Any]] = []

    if args.files:
        for fpath in args.files:
            p = Path(fpath)
            pts, q, meta = load_witness(p, q_override=args.q)
            reports.append(
                analyze_witness(
                    p.stem,
                    pts,
                    q=q,
                    meta=meta,
                    compute_u3=not args.no_u3,
                    u3_sample_budget=args.u3_samples,
                )
            )
    else:
        for name, rel_path, q in STAGED_RECORDS:
            p = REPO_ROOT / rel_path
            pts, q_det, meta = load_witness(p, q_override=q)
            meta["source_relpath"] = rel_path
            meta["role"] = "staged_record"
            reports.append(
                analyze_witness(
                    name,
                    pts,
                    q=q_det,
                    meta=meta,
                    compute_u3=not args.no_u3,
                    u3_sample_budget=args.u3_samples,
                )
            )
        for name, pts, q, meta in _build_default_controls():
            reports.append(
                analyze_witness(
                    name,
                    pts,
                    q=q,
                    meta=meta,
                    compute_u3=not args.no_u3,
                    u3_sample_budget=args.u3_samples,
                )
            )

    predicate_results: list[dict[str, Any]] = []
    all_checks_ok = True
    if args.check:
        for r in reports:
            checks = [eval_predicate(r, expr) for expr in args.check]
            passed = all(c["passed"] for c in checks)
            if not passed:
                all_checks_ok = False
            predicate_results.append({"name": r["name"], "passed": passed, "checks": checks})

    # Self-checks when running default suite
    selftest_checks: list[dict[str, Any]] = []
    if not args.files:
        by_name = {r["name"]: r for r in reports}
        def _st(cid: str, ok: bool, obs: Any) -> None:
            selftest_checks.append({"id": cid, "passed": bool(ok), "observed": obs})

        # Exact independence checks
        for nm in ("d4_108", "d5_367", "d6_1109", "d7_3670", "d7_3686",
                   "ctrl_C5_sq_linear_5", "ctrl_C5_4d_keyed_flat_25", "ctrl_C7_d1_3",
                   "ctrl_C7_d2_10", "ctrl_C7_d3_linear_7", "ctrl_C7_d5_embedded_empty_slices_108"):
            _st(f"ind.{nm}", by_name[nm]["basic"]["is_independent_set"], by_name[nm]["basic"]["conflicts"])
        # Adversarial conflict detector MUST catch the bad C_7^2 set
        _st("detect_conflict.ctrl_C7_d2_conflicting_11",
            (not by_name["ctrl_C7_d2_conflicting_11"]["basic"]["is_independent_set"])
            and by_name["ctrl_C7_d2_conflicting_11"]["basic"]["conflicts"] > 0,
            by_name["ctrl_C7_d2_conflicting_11"]["basic"]["conflicts"])
        # Calibration ground truth: C_5^2 exact E_add/M^3 = 1, U^3 = 1, affine subspace
        _st("calib.C5_sq_E_add_eq_1", abs(by_name["ctrl_C5_sq_linear_5"]["additive"]["E_add_over_M3"] - 1.0) < 1e-12,
            by_name["ctrl_C5_sq_linear_5"]["additive"]["E_add_over_M3"])
        if not args.no_u3:
            _st("calib.C5_sq_U3_eq_1", abs(by_name["ctrl_C5_sq_linear_5"]["additive"]["U3_ratio"] - 1.0) < 1e-12,
                by_name["ctrl_C5_sq_linear_5"]["additive"]["U3_ratio"])
        _st("calib.C5_sq_affine", by_name["ctrl_C5_sq_linear_5"]["linearity_and_slices"]["is_affine_subspace"], True)
        # C_5^4 keyed-flat MUST be flagged nonlinear (not affine subspace!) and optimal size 25
        _st("calib.C5_4d_nonlinear", not by_name["ctrl_C5_4d_keyed_flat_25"]["linearity_and_slices"]["is_affine_subspace"],
            by_name["ctrl_C5_4d_keyed_flat_25"]["linearity_and_slices"]["affine_rank"])
        # C_7^1 exact exp100 anchors: E_add/M^3 = 19/27, U^3 = 11/27
        _st("calib.C7_d1_E_add", abs(by_name["ctrl_C7_d1_3"]["additive"]["E_add_over_M3"] - 19.0 / 27.0) < 1e-12,
            by_name["ctrl_C7_d1_3"]["additive"]["E_add_over_M3"])
        if not args.no_u3:
            _st("calib.C7_d1_U3", abs(by_name["ctrl_C7_d1_3"]["additive"]["U3_ratio"] - 11.0 / 27.0) < 1e-12,
                by_name["ctrl_C7_d1_3"]["additive"]["U3_ratio"])
        # C_7^3 linear subgroup MUST be affine subspace, periodic (stab_order=7), centrosymmetric
        c3l = by_name["ctrl_C7_d3_linear_7"]
        _st("detect_linear.C7_d3", c3l["linearity_and_slices"]["is_affine_subspace"] and c3l["linearity_and_slices"]["stab_order"] == 7,
            {"affine": c3l["linearity_and_slices"]["is_affine_subspace"], "stab": c3l["linearity_and_slices"]["stab_order"]})
        _st("detect_centrosym.C7_d3", c3l["chirality"]["is_centrosymmetric"], c3l["chirality"]["max_shifted_chirality_ratio"])
        # R3 empty-slice detector
        _st("detect_R3_empty_slices.d5_emb", by_name["ctrl_C7_d5_embedded_empty_slices_108"]["linearity_and_slices"]["total_empty_slices"] == 6,
            by_name["ctrl_C7_d5_embedded_empty_slices_108"]["linearity_and_slices"]["total_empty_slices"])
        # Parseval & exact Lovasz identity on d7_3686
        r7 = by_name["d7_3686"]
        _st("exact.d7_3686_parseval", r7["fourier"]["parseval_rel_err"] < 1e-10, r7["fourier"]["parseval_rel_err"])
        _st("exact.d7_3686_lovasz_id", r7["booleanity"]["lovasz_identity_rel_err"] < 1e-10, r7["booleanity"]["lovasz_identity_rel_err"])
        _st("exact.d7_3686_E2_b1_share", abs(r7["fourier"]["b1_share"] - 0.241865) < 1e-5, r7["fourier"]["b1_share"])
        _st("exact.d7_3686_E2_max_xhat", abs(r7["fourier"]["max_abs_xhat_over_M"] - 0.692482) < 1e-5, r7["fourier"]["max_abs_xhat_over_M"])
        _st("exact.d7_3686_E2_heavy_b1_cnt", r7["bohr_rank"]["heavy_b1_0p25_count"] == 70, r7["bohr_rank"]["heavy_b1_0p25_count"])
        _st("exact.d7_3686_E2_heavy_b1_rank", r7["bohr_rank"]["heavy_b1_0p25_rank"] == 7, r7["bohr_rank"]["heavy_b1_0p25_rank"])
        _st("exact.d7_3686_cube_packing", r7["holes"]["cube_packing_exact"], r7["holes"]["covered_count"])
        all_selftest_ok = all(c["passed"] for c in selftest_checks)
    else:
        all_selftest_ok = True

    payload: dict[str, Any] = {
        "harness": "p4_w23_property_P_counterexample_harness",
        "version": "1.0.0",
        "total_runtime_seconds": round(time.monotonic() - t_start, 4),
        "num_witnesses": len(reports),
        "selftest_passed": all_selftest_ok,
        "selftest_checks": selftest_checks,
        "predicate_checks_passed": all_checks_ok,
        "predicate_results": predicate_results,
        "reports": reports,
    }

    if args.json_out:
        out_p = Path(args.json_out)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    if not args.quiet:
        _print_summary_table(reports)
        if selftest_checks:
            n_pass = sum(1 for c in selftest_checks if c["passed"])
            print(f"\nSelftests: {n_pass}/{len(selftest_checks)} PASS | total runtime: {payload['total_runtime_seconds']:.3f}s")
            for c in selftest_checks:
                if not c["passed"]:
                    print(f"  FAIL {c['id']}: observed={c['observed']}")
        if predicate_results:
            for pr in predicate_results:
                status = "PASS" if pr["passed"] else "FAIL"
                print(f"Predicate check [{status}] {pr['name']}")
                for c in pr["checks"]:
                    if not c["passed"]:
                        print(f"  FAIL: {c['expr']} (lhs={c['lhs']}, rhs={c['rhs']})")

    if not all_selftest_ok or not all_checks_ok:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
