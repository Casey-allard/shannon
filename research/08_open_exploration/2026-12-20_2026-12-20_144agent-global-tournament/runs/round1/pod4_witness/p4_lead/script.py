#!/usr/bin/env python3
"""Independent zero-shared-code verifier and catalog builder for Pod 4 (p4_w01..p4_w23).

Verifies every explicit witness saved by p4_w01..p4_w23 (plus staged repo records
and pod4_witness/data benchmark files) using TWO independent exact zero-conflict
algorithms:
  (A) Exact Python big-int coordinate bitmasks over Z_q^d.
  (B) Exact vectorized NumPy chunked all-pairs Lee-distance check.

Also reconstructs and exact-Fraction-verifies p4_w19's off-grid rational
continuous-torus (R/3.5Z)^d packings (d=4 M=108 DAG shift; d=5 M=367 sink slide),
verifies p4_w13's decoded coset-union subgroups H cap B_1 = {0}, checks exact
maximality in Z_7^8 for top d=8 witnesses, checks p4_w18's claimed involutions,
and builds a unified canonical spectral/structural witness catalog.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
POD_DIR = Path(__file__).resolve().parents[1]
LEAD_DIR = Path(__file__).resolve().parent
DATA_DIR = POD_DIR / "data"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
STAGED_RECORDS = [
    ("staged_d4_108", 7, 4, 108, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("staged_d5_367", 7, 5, 367, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("staged_d6_1109", 7, 6, 1109, REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("staged_d7_3670", 7, 7, 3670, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("staged_d7_3686", 7, 7, 3686, REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]
DATA_BENCHMARKS = [
    ("data_d6_stage25_1118", 7, 6, 1118, DATA_DIR / "d6_stage25_1118.txt"),
    ("data_d6_stage25_1118_cycle2", 7, 6, 1118, DATA_DIR / "d6_stage25_1118_cycle2.txt"),
    ("data_d6_stage25_sprint25_1118", 7, 6, 1118, DATA_DIR / "d6_stage25_sprint25_1118.txt"),
    ("data_d8_stage21_12143", 7, 8, 12143, DATA_DIR / "d8_stage21_12143.txt"),
    ("data_d8_venn_12119", 7, 8, 12119, DATA_DIR / "d8_venn_12119.txt"),
    ("data_d8_strike3_12111", 7, 8, 12111, DATA_DIR / "d8_WIT_STRIKE3_12111_coords.txt"),
    ("data_d8_quotient_10633", 7, 8, 10633, DATA_DIR / "d8_quotient_10633.txt"),
    ("data_d8_chiral_10290", 7, 8, 10290, DATA_DIR / "d8_chiral_10290.txt"),
    ("data_d8_top5404_9996", 7, 8, 9996, DATA_DIR / "d8_top5404_9996.txt"),
    ("data_d8_func_9009", 7, 8, 9009, DATA_DIR / "d8_func_9009.txt"),
    ("data_d8_func_probe_8060", 7, 8, 8060, DATA_DIR / "d8_func_probe_8060.txt"),
]

INV7 = [0, 1, 4, 5, 2, 3, 6]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_coords(pts: list[tuple[int, ...]]) -> str:
    canon = "\n".join(" ".join(str(c) for c in row) for row in sorted(pts)).encode("ascii")
    return sha256_bytes(canon)


def load_coords_file(path: Path) -> tuple[list[tuple[int, ...]], str]:
    raw = path.read_bytes()
    h = sha256_bytes(raw)
    if path.suffix == ".json":
        obj = json.loads(raw.decode("utf-8"))
        if isinstance(obj, dict):
            for key in ("vertices", "points", "coords", "code", "witness"):
                if key in obj and isinstance(obj[key], list):
                    rows = obj[key]
                    break
            else:
                raise ValueError(f"No coordinate key found in {path}")
        elif isinstance(obj, list):
            rows = obj
        else:
            raise ValueError(f"Unsupported JSON in {path}")
        pts = [tuple(int(x) for x in r) for r in rows]
        return pts, h
    pts = []
    for line in raw.decode("utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts, h


def decode_p4_w13_coset_file(path: Path) -> tuple[list[tuple[int, ...]], str, dict[str, Any]]:
    raw = path.read_bytes()
    h = sha256_bytes(raw)
    meta: dict[str, str] = {}
    gens: list[list[int]] = []
    free_cols: list[int] = []
    cosets: list[int] = []
    for line in raw.decode("utf-8").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("# label="):
            for tok in s[2:].split():
                k, v = tok.split("=", 1)
                meta[k] = v
        elif s.startswith("# v"):
            gens.append([int(x) for x in s.split(":", 1)[1].split()])
        elif s.startswith("# free_cols:"):
            free_cols = [int(x) for x in s.split(":", 1)[1].split()]
        elif not s.startswith("#"):
            cosets.append(int(s))
    H_size = int(meta["H_size"])
    r = len(free_cols)
    if H_size == 49:
        v1, v2 = gens
        H = [tuple((a * v1[j] + b * v2[j]) % 7 for j in range(8)) for a in range(7) for b in range(7)]
    elif H_size == 7:
        v1 = gens[0]
        H = [tuple((a * v1[j]) % 7 for j in range(8)) for a in range(7)]
    else:
        raise ValueError(f"Unexpected H_size={H_size} in {path}")
    H_set = set(H)
    nz_b1 = sum(1 for v in H_set if any(v) and all(c in (0, 1, 6) for c in v))
    support = sorted(j for j in range(8) if any(v[j] != 0 for v in H_set))
    pts: list[tuple[int, ...]] = []
    for cid in cosets:
        rep = [0] * 8
        tmp = cid
        for i in range(r):
            rep[free_cols[i]] = tmp % 7
            tmp //= 7
        for hv in H:
            pts.append(tuple((rep[j] + hv[j]) % 7 for j in range(8)))
    extra = {
        "encoding": "coset_union_subgroup_plus_base7_free_cols",
        "H_size": H_size,
        "H_unique": len(H_set),
        "coset_count": len(cosets),
        "declared_M": int(meta["M"]) if "M" in meta else None,
        "generators": gens,
        "free_cols": free_cols,
        "H_cap_B1_nonzero": nz_b1,
        "support_axes": support,
        "full_support": len(support) == 8,
    }
    return pts, h, extra


def verify_method_a_bitmask(pts: list[tuple[int, ...]], q: int, d: int) -> dict[str, Any]:
    n = len(pts)
    bad_dim = sum(1 for p in pts if len(p) != d)
    bad_range = sum(1 for p in pts if len(p) != d or any(c < 0 or c >= q for c in p))
    uniq = set(pts)
    dups = n - len(uniq)
    if bad_dim > 0 or bad_range > 0:
        return {
            "parsed": n,
            "unique": len(uniq),
            "duplicates": dups,
            "bad_dim": bad_dim,
            "bad_range": bad_range,
            "conflicting_vertices": -1,
            "conflicting_pairs": -1,
            "pass": False,
        }
    u_list = list(uniq)
    B = [[0] * q for _ in range(d)]
    for idx, p in enumerate(u_list):
        bit = 1 << idx
        for j, c in enumerate(p):
            B[j][c] |= bit
    all_bits = (1 << len(u_list)) - 1
    conflicting_verts = 0
    pair_double = 0
    for idx, p in enumerate(u_list):
        m = all_bits
        for j, c in enumerate(p):
            Bj = B[j]
            m &= Bj[(c - 1) % q] | Bj[c] | Bj[(c + 1) % q]
            if m == (1 << idx):
                break
        m ^= 1 << idx
        if m:
            conflicting_verts += 1
            pair_double += m.bit_count()
    pairs = pair_double // 2
    return {
        "parsed": n,
        "unique": len(u_list),
        "duplicates": dups,
        "bad_dim": bad_dim,
        "bad_range": bad_range,
        "conflicting_vertices": conflicting_verts,
        "conflicting_pairs": pairs,
        "pass": (dups == 0 and bad_dim == 0 and bad_range == 0 and pairs == 0),
    }


def verify_method_b_numpy(pts: list[tuple[int, ...]], q: int, d: int, chunk: int = 512) -> dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int16)
    if arr.ndim != 2 or arr.shape[1] != d:
        return {"pass": False, "error": f"bad shape {arr.shape}"}
    if arr.min() < 0 or arr.max() >= q:
        return {"pass": False, "error": "out of range"}
    # Exact base-q integer uniqueness (safe for q^d <= 7^12 < 2^63)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    ids = arr.astype(np.int64) @ pows
    uniq_ids = np.unique(ids)
    dups = int(arr.shape[0] - uniq_ids.shape[0])
    # Deduplicate for pairwise conflict count
    _, first_idx = np.unique(ids, return_index=True)
    uarr = arr[np.sort(first_idx)].astype(np.uint8)
    m = uarr.shape[0]
    conflicts = 0
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        block = uarr[i0:i1]  # (cb, d)
        # Compare against j >= i0
        other = uarr[i0:]  # (ob, d)
        # Start with all-True close mask along coords
        close = np.ones((i1 - i0, other.shape[0]), dtype=bool)
        for ax in range(d):
            diff = np.abs(block[:, ax : ax + 1].astype(np.int16) - other[None, :, ax].astype(np.int16))
            lee = np.minimum(diff, q - diff)
            close &= lee <= 1
        # Mask lower triangle and diagonal within the overlapping block
        loc_r = np.arange(i1 - i0)[:, None]
        loc_c = np.arange(other.shape[0])[None, :]
        close &= loc_c > loc_r
        if close.any():
            conflicts += int(close.sum())
    return {
        "unique": int(m),
        "duplicates": dups,
        "conflicting_pairs": conflicts,
        "pass": (dups == 0 and conflicts == 0),
    }


def f7_rank(rows: np.ndarray) -> int:
    if rows.shape[0] == 0:
        return 0
    d = rows.shape[1]
    basis: list[list[int]] = []
    pivots: list[int] = []
    for row in rows.tolist():
        r = [int(x) % 7 for x in row]
        for b, p in zip(basis, pivots):
            if r[p]:
                fac = r[p]
                for j in range(p, d):
                    r[j] = (r[j] - fac * b[j]) % 7
        piv = -1
        for j in range(d):
            if r[j]:
                piv = j
                break
        if piv >= 0:
            inv = INV7[r[piv]]
            r = [(x * inv) % 7 for x in r]
            basis.append(r)
            pivots.append(piv)
            if len(basis) == d:
                return d
    return len(basis)


def exact_trans_stab_size(pts: list[tuple[int, ...]], q: int, d: int, slice_counts: list[list[int]]) -> int:
    m = len(pts)
    if m == 0:
        return q**d
    pows = [q ** (d - 1 - j) for j in range(d)]
    ids = {sum(p[j] * pows[j] for j in range(d)) for p in pts}
    u0 = pts[0]
    # Candidate shift t must map u0 into I and preserve every 1D slice histogram!
    cands = []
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


def check_maximality_z78(pts: list[tuple[int, ...]]) -> int:
    """Exact count of uncovered (free) vertices in Z_7^8."""
    arr = np.asarray(pts, dtype=np.int16)
    cov = np.zeros((7,) * 8, dtype=bool)
    offs = np.array([-1, 0, 1], dtype=np.int16)
    # Build all 256 neighbor offsets in {-1,0,1}^8
    grid = np.stack(np.meshgrid(*([offs] * 8), indexing="ij"), axis=-1).reshape(-1, 8)
    for o in grid:
        sh = (arr + o[None, :]) % 7
        cov[sh[:, 0], sh[:, 1], sh[:, 2], sh[:, 3], sh[:, 4], sh[:, 5], sh[:, 6], sh[:, 7]] = True
    return int((~cov).sum())


def compute_diagnostics(
    pts: list[tuple[int, ...]],
    q: int,
    d: int,
    do_fft: bool = True,
    do_stab: bool = True,
    do_inv_full: bool = True,
) -> dict[str, Any]:
    M = len(pts)
    N = q**d
    arr = np.asarray(pts, dtype=np.int16)
    rate = M ** (1.0 / d)

    # 1D slice histograms and 3-coset slab max
    slice_counts = []
    empty_slices = 0
    min_slice = M
    max_slice = 0
    max_3slab = 0
    for j in range(d):
        sc = np.bincount(arr[:, j], minlength=q).tolist()
        slice_counts.append(sc)
        mn = min(sc)
        mx = max(sc)
        min_slice = min(min_slice, mn)
        max_slice = max(max_slice, mx)
        empty_slices += sum(1 for c in sc if c == 0)
        if q >= 3:
            for a in range(q):
                s3 = sc[a] + sc[(a + 1) % q] + sc[(a + 2) % q]
                if s3 > max_3slab:
                    max_3slab = s3

    # Pure function-graph axes
    pure_func_axes = []
    for j in range(d):
        cols = [k for k in range(d) if k != j]
        # Base-q encode projection
        pows = np.array([q ** (d - 2 - idx) for idx in range(d - 1)], dtype=np.int64)
        proj = arr[:, cols].astype(np.int64) @ pows
        if np.unique(proj).shape[0] == M:
            pure_func_axes.append(j)

    # Exact hole count for disjoint 2^d-cube packing (exact iff independent)
    hole_U = N - (1 << d) * M
    hole_frac = hole_U / N

    # Exact origin inversion |I cap (-I)|
    p_set = set(pts)
    origin_inv_ov = sum(1 for p in pts if tuple((-c) % q for c in p) in p_set)

    # Exact translation stabilizer
    trans_stab = exact_trans_stab_size(pts, q, d, slice_counts) if do_stab else None

    diag: dict[str, Any] = {
        "M": M,
        "d": d,
        "q": q,
        "N": N,
        "rate": round(rate, 12),
        "slice_min": int(min_slice),
        "slice_max": int(max_slice),
        "empty_slices": int(empty_slices),
        "slice_max_over_min": round(max_slice / min_slice, 6) if min_slice > 0 else None,
        "max_3coset_slab_count": int(max_3slab),
        "max_3coset_slab_frac": round(max_3slab / M, 8),
        "pure_function_axes": pure_func_axes,
        "is_pure_function_graph": len(pure_func_axes) > 0,
        "hole_count_U": int(hole_U),
        "hole_frac": round(hole_frac, 10),
        "origin_inv_overlap": int(origin_inv_ov),
        "trans_stab_size": trans_stab,
    }

    if not do_fft:
        return diag

    # Full q^d FFT on indicator x
    x = np.zeros((q,) * d, dtype=np.float64)
    idx_tuple = tuple(arr[:, j] for j in range(d))
    x[idx_tuple] = 1.0
    xh = np.fft.fftn(x)  # DC = M
    mag = np.abs(xh)
    p2 = mag * mag
    dc = (0,) * d
    parseval_rhs = float(N * M)
    parseval_err = abs(float(p2.sum()) - parseval_rhs) / parseval_rhs
    tot_ndc = float(p2.sum() - p2[dc])
    dc_val = float(mag[dc])
    mag[dc] = 0.0
    max_abs_xhat = float(mag.max())
    mag[dc] = dc_val
    max_abs_xhat_over_M = max_abs_xhat / M
    l4_sum_nz = float(((p2 / (M * M)) ** 2).sum() - 1.0)
    E_add_flt = float((p2 * p2).sum() / N)
    E_add = int(round(E_add_flt))
    E_add_err = abs(E_add_flt - E_add)
    E_add_rand = (M**4) / N + 2.0 * (M**2) - M
    E_add_over_M3 = E_add / (M**3)
    E_add_over_rand = E_add / E_add_rand

    # Max shift inversion overlap max_t |I cap (t - I)| via exact autoconvolution
    max_shift_inv_ov = None
    if do_inv_full:
        auto = np.fft.ifftn(xh * xh).real
        mx_auto = float(auto.max())
        max_shift_inv_ov = int(round(mx_auto))

    diag["parseval_rel_err"] = parseval_err
    diag["max_abs_xhat_over_M"] = round(max_abs_xhat_over_M, 10)
    diag["l4_sum_nz"] = round(l4_sum_nz, 10)
    diag["E_add"] = E_add
    diag["E_add_int_err"] = E_add_err
    diag["E_add_over_M3"] = round(E_add_over_M3, 10)
    diag["E_add_over_rand"] = round(E_add_over_rand, 8)
    diag["max_shift_inv_overlap"] = max_shift_inv_ov

    # S_3 non-DC phase efficiency
    S3_exact = M * (N - M) * (N - 2 * M)
    m_ndc = mag.copy()
    m_ndc[dc] = 0.0
    S3_abs_ndc = float((N**2) * np.sum(np.fft.ifftn(m_ndc).real ** 3))
    eff_ndc = float(S3_exact) / S3_abs_ndc if S3_abs_ndc > 1e-12 else None
    diag["eff_ndc"] = round(eff_ndc, 10) if eff_ndc is not None else None

    if q == 7:
        # b(chi) = #{j : chi_j in {3, 4}}
        b = np.zeros((7,) * d, dtype=np.int8)
        for j in range(d):
            sl = [None] * d
            sl[j] = slice(None)
            is_bad = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)[tuple(sl)]
            b += is_bad
        b0 = b == 0
        b0_ndc = b0.copy()
        b0_ndc[dc] = False
        beta0 = float(p2[b0_ndc].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        b_shares = {}
        for bv in range(d + 1):
            mask = b == bv
            if bv == 0:
                mask = b0_ndc
            b_shares[str(bv)] = round(float(p2[mask].sum() / tot_ndc), 10) if tot_ndc > 0 else 0.0
        b1_mask = b == 1
        bge2_mask = b >= 2
        b123_mask = (b >= 1) & (b <= 3)
        b1_share = float(p2[b1_mask].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        bge2_share = float(p2[bge2_mask].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        b123_share = float(p2[b123_mask].sum() / tot_ndc) if tot_ndc > 0 else 0.0
        max_b1 = float(mag[b1_mask].max() / M)
        # S_3 restricted to B>=1
        xh_b1 = xh.copy()
        xh_b1[b0] = 0.0
        m_b1 = mag.copy()
        m_b1[b0] = 0.0
        S3_b1 = float((N**2) * np.sum(np.fft.ifftn(xh_b1).real ** 3))
        S3_b1_abs = float((N**2) * np.sum(np.fft.ifftn(m_b1).real ** 3))
        eff_b1 = S3_b1 / S3_b1_abs if S3_b1_abs > 1e-12 else None

        # Heavy b=1 F_7 ranks
        mag_norm = mag / M
        b1_050 = np.argwhere(b1_mask & (mag_norm >= 0.50))
        b1_030 = np.argwhere(b1_mask & (mag_norm >= 0.30))
        b1_025 = np.argwhere(b1_mask & (mag_norm >= 0.25))
        # All nonzero rank (only when d <= 6 or <= 200k modes for speed)
        nz_mask = mag_norm > 1e-10
        nz_mask[dc] = False
        nz_count = int(nz_mask.sum())
        rk_all_nz = f7_rank(np.argwhere(nz_mask)) if (d <= 6 or nz_count <= 25000) else None

        diag["beta0_nondc"] = round(beta0, 10)
        diag["b1_share_nondc"] = round(b1_share, 10)
        diag["bge2_share_nondc"] = round(bge2_share, 10)
        diag["b123_share_nondc"] = round(b123_share, 10)
        diag["b_shares_nondc"] = b_shares
        diag["max_b1_abs_xhat_over_M"] = round(max_b1, 10)
        diag["heavy_b1_count_050"] = int(b1_050.shape[0])
        diag["heavy_b1_rank_050"] = f7_rank(b1_050)
        diag["heavy_b1_rank_030"] = f7_rank(b1_030)
        diag["heavy_b1_rank_025"] = f7_rank(b1_025)
        diag["nz_mode_count"] = nz_count
        diag["f7_rank_all_nz_modes"] = rk_all_nz
        diag["eff_b1"] = round(eff_b1, 10) if eff_b1 is not None else None

    return diag


def verify_involution(pts: list[tuple[int, ...]], q: int, inv_name: str) -> dict[str, Any]:
    s = set(pts)
    if inv_name == "tau01":
        img = {(p[1], p[0]) + p[2:] for p in s}
    elif inv_name == "R0":
        img = {((-p[0]) % q,) + p[1:] for p in s}
    else:
        return {"involution": inv_name, "checked": False}
    fixed = sum(1 for p in s if p in ({(p[1], p[0]) + p[2:]} if inv_name == "tau01" else {((-p[0]) % q,) + p[1:]}))
    return {"involution": inv_name, "checked": True, "exact_invariant": (img == s), "fixed_points": fixed}


def verify_continuous_torus_fraction(pts_frac: list[tuple[Fraction, ...]], period: Fraction, min_sep: Fraction) -> dict[str, Any]:
    n = len(pts_frac)
    d = len(pts_frac[0])
    violations = 0
    min_dinf = None
    off_grid_verts = 0
    tight_pairs = 0
    for p in pts_frac:
        if any((c * 2).denominator != 1 for c in p):
            off_grid_verts += 1
    for i in range(n):
        pi = pts_frac[i]
        for j in range(i + 1, n):
            pj = pts_frac[j]
            mx = Fraction(0)
            for k in range(d):
                diff = abs(pi[k] - pj[k]) % period
                if diff > period - diff:
                    diff = period - diff
                if diff > mx:
                    mx = diff
            if mx < min_sep:
                violations += 1
            elif mx == min_sep:
                tight_pairs += 1
            if min_dinf is None or mx < min_dinf:
                min_dinf = mx
    return {
        "n": n,
        "d": d,
        "period": str(period),
        "required_min_sep": str(min_sep),
        "violations": violations,
        "tight_pairs": tight_pairs,
        "min_dinf_exact": str(min_dinf),
        "off_half_grid_vertices": off_grid_verts,
        "pass": (violations == 0),
    }


def verify_p4_w19_continuous_torus() -> dict[str, Any]:
    """Independently reconstruct and exact-Fraction verify p4_w19's off-grid witnesses."""
    def topo_order_if_dag(pts: list[tuple[int, ...]], m: int, ax: int) -> list[int] | None:
        n = len(pts)
        d = len(pts[0])
        adj: list[list[int]] = [[] for _ in range(n)]
        indeg = [0] * n
        for i in range(n):
            pi = pts[i]
            for j in range(n):
                if i == j:
                    continue
                pj = pts[j]
                if (pj[ax] - pi[ax]) % m != 2:
                    continue
                ok = True
                for k in range(d):
                    if k == ax:
                        continue
                    diff = abs(pj[k] - pi[k])
                    if min(diff, m - diff) > 1:
                        ok = False
                        break
                if ok:
                    adj[i].append(j)
                    indeg[j] += 1
        q = [i for i in range(n) if indeg[i] == 0]
        order = []
        idx = 0
        while idx < len(q):
            u = q[idx]
            idx += 1
            order.append(u)
            for v in adj[u]:
                indeg[v] -= 1
                if indeg[v] == 0:
                    q.append(v)
        return order if len(order) == n else None

    results: dict[str, Any] = {}
    # 1) d=4 M=108 all-108-off-grid DAG shift along axes [1, 3]
    pts4, _ = load_coords_file(STAGED_RECORDS[0][4])
    n4 = len(pts4)
    period = Fraction(7, 2)
    dag_axes = [ax for ax in range(4) if topo_order_if_dag(pts4, 7, ax) is not None]
    ranks = {}
    for ax in dag_axes:
        ord_ax = topo_order_if_dag(pts4, 7, ax)
        assert ord_ax is not None
        r = [0] * n4
        for pos, vi in enumerate(ord_ax):
            r[vi] = pos
        ranks[ax] = r
    frac_pts4 = []
    for i, u in enumerate(pts4):
        coords = []
        for ax in range(4):
            val = Fraction(u[ax], 2)
            if ax in ranks:
                val = (val + Fraction(2 * ranks[ax][i] + 1, 4 * n4)) % period
            coords.append(val)
        frac_pts4.append(tuple(coords))
    results["d4_M108_all_off_grid_dag"] = {
        "dag_axes": dag_axes,
        "verification": verify_continuous_torus_fraction(frac_pts4, period, Fraction(1)),
    }

    # 2) d=5 M=367 single-vertex sink slide along axis 3, shift = 1/4 and 1/7
    pts5, _ = load_coords_file(STAGED_RECORDS[1][4])
    w19_out = json.loads((POD_DIR / "p4_w19/output.json").read_text(encoding="utf-8"))
    slides_out = []
    for s in w19_out["continuous_torus_c7_witnesses"]["d5_M367"]["exact_rational_off_grid_slides_T3p5"]:
        ax = int(s["axis"])
        vidx = int(s["slide_set_indices_preview"][0])
        t_frac = Fraction(s["shift_t_exact_T_m2"])
        frac_pts5 = []
        for i, u in enumerate(pts5):
            coords = [Fraction(u[k], 2) for k in range(5)]
            if i == vidx:
                coords[ax] = (coords[ax] + t_frac) % period
            frac_pts5.append(tuple(coords))
        slides_out.append({
            "axis": ax,
            "slide_vertex_index": vidx,
            "slide_vertex_orig": list(pts5[vidx]),
            "shift": str(t_frac),
            "verification": verify_continuous_torus_fraction(frac_pts5, period, Fraction(1)),
        })
    results["d5_M367_sink_slides"] = slides_out
    return results


def reconstruct_p4_w09_3674() -> dict[str, Any]:
    """Check p4_w09's claimed M=3674 lift from its stated twist_g and staged d7_3670."""
    w09_out = json.loads((POD_DIR / "p4_w09/output.json").read_text(encoding="utf-8"))
    info = w09_out["direct_lift_from_W5_3670"]
    return {
        "saved_coord_file": False,
        "claimed_M": info["verified_d7_lift"]["M"],
        "claimed_conflicts": info["verified_d7_lift"]["conflicts"],
        "twist_g": info["twist_g"],
        "note": "p4_w09 did not persist explicit 3674 coordinates on disk; lift runs from a 1-swap BFS state of W5_3670 (not explicitly named in output.json). Marked as not independently file-verified.",
    }


def collect_worker_witnesses() -> list[dict[str, Any]]:
    """Enumerate every explicit witness saved in p4_w01..p4_w23."""
    items: list[dict[str, Any]] = []

    def add_inline(worker: str, wid: str, source_file: str, q: int, d: int, pts_raw: list, note: str = "", extra: dict | None = None):
        pts = [tuple(int(x) for x in r) for r in pts_raw]
        items.append({
            "worker": worker,
            "id": wid,
            "source_type": "worker_inline",
            "source_file": source_file,
            "sha256": sha256_coords(pts),
            "q": q,
            "d": d,
            "claimed_M": len(pts),
            "pts": pts,
            "note": note,
            "extra": extra or {},
        })

    def add_file(worker: str, wid: str, path: Path, q: int, d: int, claimed_M: int | None = None, note: str = "", extra: dict | None = None):
        pts, h = load_coords_file(path)
        items.append({
            "worker": worker,
            "id": wid,
            "source_type": "worker_file",
            "source_file": str(path.relative_to(REPO_ROOT)),
            "sha256": h,
            "q": q,
            "d": d,
            "claimed_M": claimed_M if claimed_M is not None else len(pts),
            "pts": pts,
            "note": note,
            "extra": extra or {},
        })

    # p4_w01
    for fn in ("witnesses.json", "probe_m103_106_witnesses.json"):
        p = POD_DIR / "p4_w01" / fn
        obj = json.loads(p.read_text(encoding="utf-8"))
        for k, v in obj.items():
            add_inline("p4_w01", f"p4_w01:{fn}:{k}", str(p.relative_to(REPO_ROOT)), 7, 4, v, note=k)

    # p4_w02
    for fn in ("output.json", "followup_output.json"):
        p = POD_DIR / "p4_w02" / fn
        obj = json.loads(p.read_text(encoding="utf-8"))
        for k, v in obj["saved_witnesses"].items():
            add_inline("p4_w02", f"p4_w02:{fn}:{k}", str(p.relative_to(REPO_ROOT)), 7, 5, v["vertices"], note=f"claimed_M={v['M']}")

    # p4_w03
    for p in sorted((POD_DIR / "p4_w03/witnesses").glob("*.json")):
        obj = json.loads(p.read_text(encoding="utf-8"))
        add_file("p4_w03", f"p4_w03:{p.stem}", p, 7, int(obj["d"]), claimed_M=int(obj["size"]), note=obj.get("name", ""))

    # p4_w04
    w04_out = json.loads((POD_DIR / "p4_w04/output.json").read_text(encoding="utf-8"))
    w04_map = {w["file"]: w for w in w04_out["witnesses"] if w.get("file")}
    for p in sorted((POD_DIR / "p4_w04").glob("*.txt")):
        meta = w04_map.get(p.name, {})
        note = meta.get("label", p.stem)
        if p.name == "w_d6_q1_1112.txt":
            note += " [filename says 1112, output.json and file contain M=1050]"
        add_file("p4_w04", f"p4_w04:{p.stem}", p, 7, 6, claimed_M=meta.get("M"), note=note)

    # p4_w05
    for p in sorted((POD_DIR / "p4_w05").glob("witness_*.txt")):
        add_file("p4_w05", f"p4_w05:{p.stem}", p, 7, 7, note=p.stem)

    # p4_w06
    p06 = POD_DIR / "p4_w06/best_witness_d6_1109.txt"
    add_file("p4_w06", "p4_w06:best_witness_d6_1109", p06, 7, 6, claimed_M=1109, note="best_witness_d6_1109")

    # p4_w07
    for p in sorted((POD_DIR / "p4_w07").glob("best_*.txt")):
        add_file("p4_w07", f"p4_w07:{p.stem}", p, 7, 6, claimed_M=1109, note=p.stem)

    # p4_w10
    for fn in ("best_witnesses.json", "deep_witnesses.json"):
        p = POD_DIR / "p4_w10" / fn
        obj = json.loads(p.read_text(encoding="utf-8"))
        for k, v in obj.items():
            pts = v["points"]
            d = len(pts[0])
            add_inline("p4_w10", f"p4_w10:{fn}:{k}", str(p.relative_to(REPO_ROOT)), 7, d, pts, note=v.get("family", k))

    # p4_w11
    p11 = POD_DIR / "p4_w11/witness_d8_12112.json"
    o11 = json.loads(p11.read_text(encoding="utf-8"))
    add_file("p4_w11", "p4_w11:witness_d8_12112", p11, 7, int(o11["d"]), claimed_M=int(o11["size"]), note=o11.get("construction", ""))

    # p4_w12
    p12 = POD_DIR / "p4_w12/witness_d8_12127.txt"
    add_file("p4_w12", "p4_w12:witness_d8_12127", p12, 7, 8, claimed_M=12127, note="Z_3-symmetric C_7^3(33) + HiGHS MILP lift from d7=3686 fibers")

    # p4_w13 (6 coset-union generator files -> decode to full explicit Z_7^8 vectors)
    for p in sorted((POD_DIR / "p4_w13").glob("*.txt")):
        pts, h, extra = decode_p4_w13_coset_file(p)
        items.append({
            "worker": "p4_w13",
            "id": f"p4_w13:{p.stem}",
            "source_type": "worker_coset_decoded",
            "source_file": str(p.relative_to(REPO_ROOT)),
            "sha256": h,
            "q": 7,
            "d": 8,
            "claimed_M": extra["declared_M"] if extra["declared_M"] is not None else len(pts),
            "pts": pts,
            "note": f"H_size={extra['H_size']}, K={extra['coset_count']}, full_support={extra['full_support']}",
            "extra": extra,
        })

    # p4_w14
    for fn, cm in (("witness_d8_bohr.txt", 11631), ("witness_d8_circ_bohr.txt", 8154)):
        p = POD_DIR / "p4_w14" / fn
        add_file("p4_w14", f"p4_w14:{p.stem}", p, 7, 8, claimed_M=cm, note="non-product Bohr-shell construction")

    # p4_w15
    p15 = POD_DIR / "p4_w15/witness_d8_p4tail_12127.txt"
    add_file("p4_w15", "p4_w15:witness_d8_p4tail_12127", p15, 7, 8, claimed_M=12127, note="P4-tail I' lift from extracted G8 of d7=3686")

    # p4_w16
    p16 = POD_DIR / "p4_w16/witnesses.json"
    o16 = json.loads(p16.read_text(encoding="utf-8"))
    for k, v in o16.items():
        d = len(v[0])
        add_inline("p4_w16", f"p4_w16:{k}", str(p16.relative_to(REPO_ROOT)), 7, d, v, note=k)

    # p4_w17
    p17 = POD_DIR / "p4_w17/output.json"
    o17 = json.loads(p17.read_text(encoding="utf-8"))
    for idx, w in enumerate(o17["witnesses"]):
        add_inline("p4_w17", f"p4_w17:{w['name']}", str(p17.relative_to(REPO_ROOT)), int(w["q"]), int(w["d"]), w["vertices"], note=w["name"])

    # p4_w18
    for p in sorted((POD_DIR / "p4_w18/witnesses").glob("*.json")):
        obj = json.loads(p.read_text(encoding="utf-8"))
        inv = None
        if "tau01" in p.stem:
            inv = "tau01"
        elif "mirror" in p.stem:
            inv = "R0"
        add_file("p4_w18", f"p4_w18:{p.stem}", p, 7, int(obj["d"]), claimed_M=int(obj["M"]), note=obj.get("name", ""), extra={"involution": inv} if inv else {})

    return items


def main() -> int:
    t0 = time.monotonic()
    items = collect_worker_witnesses()
    bench_items: list[dict[str, Any]] = []
    for bid, q, d, cm, path in STAGED_RECORDS:
        pts, h = load_coords_file(path)
        bench_items.append({
            "worker": "repo_staged",
            "id": bid,
            "source_type": "repo_staged",
            "source_file": str(path.relative_to(REPO_ROOT)),
            "sha256": h,
            "q": q,
            "d": d,
            "claimed_M": cm,
            "pts": pts,
            "note": "staged read-only repo record",
            "extra": {},
        })
    for bid, q, d, cm, path in DATA_BENCHMARKS:
        pts, h = load_coords_file(path)
        bench_items.append({
            "worker": "pod4_data",
            "id": bid,
            "source_type": "pod4_data_benchmark",
            "source_file": str(path.relative_to(REPO_ROOT)),
            "sha256": h,
            "q": q,
            "d": d,
            "claimed_M": cm,
            "pts": pts,
            "note": "pod4_witness/data benchmark",
            "extra": {},
        })

    # Verify all witnesses (Method A + Method B + diagnostics)
    all_records: list[dict[str, Any]] = []
    d8_sets: dict[str, set[tuple[int, ...]]] = {}
    d6_1118_sets: dict[str, set[tuple[int, ...]]] = {}
    d8_fft_targets = {
        "p4_w11:witness_d8_12112",
        "p4_w12:witness_d8_12127",
        "p4_w15:witness_d8_p4tail_12127",
        "p4_w14:witness_d8_bohr",
        "p4_w14:witness_d8_circ_bohr",
        "p4_w13:best_h49_witness",
        "p4_w13:best_h49_irred_witness",
        "data_d8_stage21_12143",
        "data_d8_venn_12119",
        "data_d8_strike3_12111",
        "data_d8_quotient_10633",
    }
    d8_max_targets = {
        "p4_w11:witness_d8_12112",
        "p4_w12:witness_d8_12127",
        "p4_w15:witness_d8_p4tail_12127",
        "p4_w14:witness_d8_bohr",
        "p4_w14:witness_d8_circ_bohr",
        "data_d8_stage21_12143",
        "data_d8_venn_12119",
        "data_d8_strike3_12111",
    }

    for entry in bench_items + items:
        pts = entry["pts"]
        q = entry["q"]
        d = entry["d"]
        va = verify_method_a_bitmask(pts, q, d)
        vb = verify_method_b_numpy(pts, q, d, chunk=512 if d >= 8 else 256)
        size_matches_claim = (va["unique"] == entry["claimed_M"])
        both_pass = va["pass"] and vb["pass"] and size_matches_claim
        do_fft = (d <= 7) or (entry["id"] in d8_fft_targets)
        do_stab = (d <= 7) or (entry["id"] in d8_fft_targets)
        do_inv_full = (d <= 7) or (entry["id"] in d8_fft_targets)
        diag = compute_diagnostics(pts, q, d, do_fft=do_fft, do_stab=do_stab, do_inv_full=do_inv_full)

        rec: dict[str, Any] = {
            "id": entry["id"],
            "worker": entry["worker"],
            "source_type": entry["source_type"],
            "source_file": entry["source_file"],
            "sha256": entry["sha256"],
            "q": q,
            "d": d,
            "claimed_M": entry["claimed_M"],
            "verified_M": va["unique"],
            "size_matches_claim": size_matches_claim,
            "method_a_bitmask": va,
            "method_b_numpy": vb,
            "verified_pass": both_pass,
            "note": entry["note"],
            "diagnostics": diag,
        }
        if entry["extra"]:
            rec["extra"] = dict(entry["extra"])
            if "involution" in entry["extra"]:
                rec["involution_check"] = verify_involution(pts, q, entry["extra"]["involution"])
            if entry["extra"].get("encoding") == "coset_union_subgroup_plus_base7_free_cols":
                rec["subgroup_valid"] = (
                    entry["extra"]["H_unique"] == entry["extra"]["H_size"]
                    and entry["extra"]["H_cap_B1_nonzero"] == 0
                    and va["unique"] == entry["extra"]["H_size"] * entry["extra"]["coset_count"]
                )
        if entry["id"] in d8_max_targets:
            uncov = check_maximality_z78(pts)
            rec["uncovered_in_z78"] = uncov
            rec["is_maximal"] = (uncov == 0)
        if d == 8 and (entry["source_type"] != "worker_coset_decoded" or entry["id"] == "p4_w13:best_h49_witness"):
            d8_sets[entry["id"]] = set(pts)
        if d == 6 and va["unique"] == 1118:
            d6_1118_sets[entry["id"]] = set(pts)

        all_records.append(rec)

    # Pairwise intersections among top d=8 sets and among d=6 M=1118 files
    d8_top_ids = [
        "data_d8_stage21_12143",
        "p4_w12:witness_d8_12127",
        "p4_w15:witness_d8_p4tail_12127",
        "data_d8_venn_12119",
        "p4_w11:witness_d8_12112",
        "data_d8_strike3_12111",
        "p4_w14:witness_d8_bohr",
    ]
    d8_overlaps = {}
    for i, a in enumerate(d8_top_ids):
        if a not in d8_sets:
            continue
        for b in d8_top_ids[i + 1 :]:
            if b not in d8_sets:
                continue
            inter = len(d8_sets[a] & d8_sets[b])
            d8_overlaps[f"{a}__VS__{b}"] = inter

    d6_1118_overlaps = {}
    d6_ids = sorted(d6_1118_sets)
    for i, a in enumerate(d6_ids):
        for b in d6_ids[i + 1 :]:
            d6_1118_overlaps[f"{a}__VS__{b}"] = {
                "intersection": len(d6_1118_sets[a] & d6_1118_sets[b]),
                "union": len(d6_1118_sets[a] | d6_1118_sets[b]),
            }

    # Check exact slice-histogram equality between p4_w12 and p4_w15
    def coord_hist_multiset(s: set[tuple[int, ...]], d: int) -> list[tuple[int, ...]]:
        arr = np.asarray(list(s), dtype=np.int16)
        hists = [tuple(sorted(np.bincount(arr[:, j], minlength=7).tolist())) for j in range(d)]
        return sorted(hists)

    d8_12127_compare = {
        "w12_M": len(d8_sets["p4_w12:witness_d8_12127"]),
        "w15_M": len(d8_sets["p4_w15:witness_d8_p4tail_12127"]),
        "intersection": len(d8_sets["p4_w12:witness_d8_12127"] & d8_sets["p4_w15:witness_d8_p4tail_12127"]),
        "w12_sorted_slice_hists": coord_hist_multiset(d8_sets["p4_w12:witness_d8_12127"], 8),
        "w15_sorted_slice_hists": coord_hist_multiset(d8_sets["p4_w15:witness_d8_p4tail_12127"], 8),
        "same_slice_hist_multiset": (
            coord_hist_multiset(d8_sets["p4_w12:witness_d8_12127"], 8)
            == coord_hist_multiset(d8_sets["p4_w15:witness_d8_p4tail_12127"], 8)
        ),
    }

    # Reconstruct/verify p4_w19 rational continuous-torus witnesses & note p4_w09 unpersisted 3674
    w19_cont = verify_p4_w19_continuous_torus()
    w09_note = reconstruct_p4_w09_3674()

    # Check worker counts & failures
    worker_recs = [r for r in all_records if r["source_type"].startswith("worker_")]
    bench_recs = [r for r in all_records if not r["source_type"].startswith("worker_")]
    failed_recs = [r["id"] for r in all_records if not r["verified_pass"]]
    size_mismatch_recs = [r["id"] for r in all_records if not r["size_matches_claim"]]

    per_worker = Counter(r["worker"] for r in worker_recs)
    per_worker_pass = Counter(r["worker"] for r in worker_recs if r["verified_pass"])
    worker_summary = {}
    for i in range(1, 24):
        wk = f"p4_w{i:02d}"
        wk_recs = [r for r in worker_recs if r["worker"] == wk]
        worker_summary[wk] = {
            "explicit_witnesses_verified": per_worker[wk],
            "explicit_witnesses_passed": per_worker_pass[wk],
            "max_M_by_dim": {
                str(d): max(r["verified_M"] for r in wk_recs if r["d"] == d and r["q"] == 7)
                for d in sorted({r["d"] for r in wk_recs if r["q"] == 7})
            },
            "dims_q7": sorted({r["d"] for r in wk_recs if r["q"] == 7}),
        }

    # Build curated witness_catalog.json
    c7_worker_pass = [r for r in worker_recs if r["verified_pass"] and r["q"] == 7]
    c7_all_pass = [r for r in all_records if r["verified_pass"] and r["q"] == 7]

    def compact(r: dict[str, Any]) -> dict[str, Any]:
        dg = r["diagnostics"]
        out = {
            "id": r["id"],
            "worker": r["worker"],
            "source_type": r["source_type"],
            "source_file": r["source_file"],
            "sha256": r["sha256"][:16],
            "d": r["d"],
            "M": r["verified_M"],
            "rate": dg["rate"],
            "conflicts_method_a": r["method_a_bitmask"]["conflicting_pairs"],
            "conflicts_method_b": r["method_b_numpy"]["conflicting_pairs"],
            "max_abs_xhat_over_M": dg.get("max_abs_xhat_over_M"),
            "l4_sum_nz": dg.get("l4_sum_nz"),
            "beta0_nondc": dg.get("beta0_nondc"),
            "b1_share_nondc": dg.get("b1_share_nondc"),
            "bge2_share_nondc": dg.get("bge2_share_nondc"),
            "max_b1_abs_xhat_over_M": dg.get("max_b1_abs_xhat_over_M"),
            "heavy_b1_rank_050": dg.get("heavy_b1_rank_050"),
            "heavy_b1_rank_030": dg.get("heavy_b1_rank_030"),
            "heavy_b1_rank_025": dg.get("heavy_b1_rank_025"),
            "f7_rank_all_nz_modes": dg.get("f7_rank_all_nz_modes"),
            "max_3coset_slab_frac": dg.get("max_3coset_slab_frac"),
            "E_add_over_M3": dg.get("E_add_over_M3"),
            "E_add_over_rand": dg.get("E_add_over_rand"),
            "eff_ndc": dg.get("eff_ndc"),
            "eff_b1": dg.get("eff_b1"),
            "origin_inv_overlap": dg.get("origin_inv_overlap"),
            "max_shift_inv_overlap": dg.get("max_shift_inv_overlap"),
            "slice_min": dg.get("slice_min"),
            "slice_max": dg.get("slice_max"),
            "empty_slices": dg.get("empty_slices"),
            "trans_stab_size": dg.get("trans_stab_size"),
            "is_pure_function_graph": dg.get("is_pure_function_graph"),
            "hole_count_U": dg.get("hole_count_U"),
            "hole_frac": dg.get("hole_frac"),
        }
        if "is_maximal" in r:
            out["is_maximal"] = r["is_maximal"]
            out["uncovered_in_z78"] = r["uncovered_in_z78"]
        if "involution_check" in r:
            out["involution_check"] = r["involution_check"]
        if "note" in r and r["note"]:
            out["note"] = r["note"]
        return out

    best_by_dim = {}
    for d in (4, 5, 6, 7, 8):
        all_d = [r for r in c7_all_pass if r["d"] == d]
        wk_d = [r for r in c7_worker_pass if r["d"] == d]
        mx_all = max(r["verified_M"] for r in all_d)
        mx_wk = max(r["verified_M"] for r in wk_d) if wk_d else None
        best_by_dim[f"d{d}"] = {
            "vartheta_pow_d": round(VARTHETA_C7**d, 6),
            "best_overall_M": mx_all,
            "best_overall_rate": round(mx_all ** (1.0 / d), 12),
            "best_overall_witnesses": [compact(r) for r in all_d if r["verified_M"] == mx_all][:5],
            "best_p4_worker_M": mx_wk,
            "best_p4_worker_rate": round(mx_wk ** (1.0 / d), 12) if mx_wk else None,
            "best_p4_worker_witnesses": [compact(r) for r in wk_d if r["verified_M"] == mx_wk][:5] if mx_wk else [],
        }

    # Best flat-spectrum / anti-Bohr Pareto frontiers (by dimension and size tier)
    flat_tiers = {
        "d4_M_ge_95": (4, 95),
        "d4_M_ge_100": (4, 100),
        "d4_M_ge_103": (4, 103),
        "d4_M_ge_105": (4, 105),
        "d4_M_eq_108": (4, 108),
        "d5_M_ge_300": (5, 300),
        "d5_M_ge_314": (5, 314),
        "d5_M_ge_320": (5, 320),
        "d5_M_ge_330": (5, 330),
        "d5_M_ge_340": (5, 340),
        "d5_M_eq_367": (5, 367),
        "d6_M_ge_942": (6, 942),
        "d6_M_ge_977": (6, 977),
        "d6_M_ge_1053": (6, 1053),
        "d6_M_ge_1090": (6, 1090),
        "d6_M_eq_1109": (6, 1109),
        "d7_M_ge_2400": (7, 2400),
        "d7_M_ge_3564": (7, 3564),
        "d7_M_ge_3670": (7, 3670),
        "d7_M_eq_3686": (7, 3686),
        "d8_M_ge_8000": (8, 8000),
        "d8_M_ge_11600": (8, 11600),
        "d8_M_ge_12111": (8, 12111),
    }
    best_flat = {}
    for label, (d, min_m) in flat_tiers.items():
        cands = [r for r in c7_all_pass if r["d"] == d and r["verified_M"] >= min_m and r["diagnostics"].get("max_abs_xhat_over_M") is not None]
        if not cands:
            continue
        by_max = min(cands, key=lambda r: r["diagnostics"]["max_abs_xhat_over_M"])
        by_l4 = min(cands, key=lambda r: r["diagnostics"]["l4_sum_nz"])
        best_flat[label] = {
            "min_max_abs_xhat": compact(by_max),
            "min_l4_sum_nz": compact(by_l4),
        }

    # Extreme property-breakers
    def pick_ext(dim: int, metric: str, want_max: bool, min_m: int = 1, only_worker: bool = False):
        pool = c7_worker_pass if only_worker else c7_all_pass
        cands = [
            r for r in pool
            if r["d"] == dim and r["verified_M"] >= min_m and r["diagnostics"].get(metric) is not None
        ]
        if not cands:
            return None
        fn = max if want_max else min
        return compact(fn(cands, key=lambda r: r["diagnostics"][metric]))

    property_breakers = {
        "parseval_b1_share_extremes": {
            "d4_min_b1_overall": pick_ext(4, "b1_share_nondc", False),
            "d4_min_b1_M_ge_81": pick_ext(4, "b1_share_nondc", False, 81),
            "d4_max_b1_overall": pick_ext(4, "b1_share_nondc", True),
            "d4_max_bge2_overall": pick_ext(4, "bge2_share_nondc", True),
            "d5_min_b1_overall": pick_ext(5, "b1_share_nondc", False),
            "d5_min_b1_M_ge_243": pick_ext(5, "b1_share_nondc", False, 243),
            "d5_min_b1_M_ge_300": pick_ext(5, "b1_share_nondc", False, 300),
            "d5_max_b1_overall": pick_ext(5, "b1_share_nondc", True),
            "d5_max_bge2_overall": pick_ext(5, "bge2_share_nondc", True),
            "d6_min_b1_overall": pick_ext(6, "b1_share_nondc", False),
            "d7_min_b1_overall": pick_ext(7, "b1_share_nondc", False),
        },
        "beta0_B0_leakage_extremes": {
            "d4_min_beta0": pick_ext(4, "beta0_nondc", False),
            "d4_max_beta0": pick_ext(4, "beta0_nondc", True),
            "d5_min_beta0": pick_ext(5, "beta0_nondc", False),
            "d5_max_beta0": pick_ext(5, "beta0_nondc", True),
            "d6_min_beta0": pick_ext(6, "beta0_nondc", False),
            "d7_min_beta0": pick_ext(7, "beta0_nondc", False),
        },
        "S3_phase_efficiency_extremes": {
            "d4_min_eff_ndc": pick_ext(4, "eff_ndc", False),
            "d4_max_eff_ndc": pick_ext(4, "eff_ndc", True),
            "d4_min_eff_b1": pick_ext(4, "eff_b1", False),
            "d5_min_eff_ndc": pick_ext(5, "eff_ndc", False),
            "d5_max_eff_ndc": pick_ext(5, "eff_ndc", True),
            "d5_min_eff_b1": pick_ext(5, "eff_b1", False),
            "d6_min_eff_ndc": pick_ext(6, "eff_ndc", False),
            "d7_min_eff_ndc": pick_ext(7, "eff_ndc", False),
        },
        "exact_low_f7_rank_all_nonzero_modes": {
            f"d{d}": sorted(
                [
                    compact(r) for r in c7_worker_pass
                    if r["d"] == d and r["diagnostics"].get("f7_rank_all_nz_modes") is not None and r["diagnostics"]["f7_rank_all_nz_modes"] < d
                ],
                key=lambda x: (-x["M"], x["f7_rank_all_nz_modes"]),
            )[:6]
            for d in (4, 5, 6, 7)
        },
        "largest_low_heavy_b1_rank_050": {
            f"d{d}": sorted(
                [
                    compact(r) for r in c7_worker_pass
                    if r["d"] == d and r["diagnostics"].get("heavy_b1_rank_050") is not None and r["diagnostics"]["heavy_b1_rank_050"] < d
                ],
                key=lambda x: (-x["M"], x["heavy_b1_rank_050"]),
            )[:5]
            for d in (4, 5, 6, 7, 8)
        },
        "translation_periodic_codes_stab_gt_1": {
            f"d{d}": sorted(
                [
                    compact(r) for r in c7_all_pass
                    if r["d"] == d and (r["diagnostics"].get("trans_stab_size") or 1) > 1
                ],
                key=lambda x: (-x["M"], -x["trans_stab_size"]),
            )[:5]
            for d in (4, 5, 6, 7, 8)
        },
        "exact_achiral_and_mirror_witnesses": [
            compact(r) for r in c7_worker_pass
            if r.get("involution_check", {}).get("exact_invariant") is True
        ],
        "strictly_chiral_high_size_witnesses": {
            f"d{d}": sorted(
                [
                    compact(r) for r in c7_worker_pass
                    if r["d"] == d and r["diagnostics"].get("origin_inv_overlap") == 0 and r["diagnostics"].get("max_shift_inv_overlap") is not None and r["diagnostics"]["max_shift_inv_overlap"] < r["verified_M"]
                ],
                key=lambda x: (-x["M"], x["max_shift_inv_overlap"] / x["M"]),
            )[:4]
            for d in (4, 5, 6, 7, 8)
        },
        "non_function_graph_near_records": {
            f"d{d}": sorted(
                [
                    compact(r) for r in c7_worker_pass
                    if r["d"] == d and not r["diagnostics"]["is_pure_function_graph"]
                ],
                key=lambda x: -x["M"],
            )[:3]
            for d in (6, 7, 8)
        },
        "continuous_torus_off_grid_exact_fraction": w19_cont,
        "p4_w12_vs_p4_w15_d8_12127": d8_12127_compare,
        "p4_w09_d7_3674_note": w09_note,
    }

    elapsed = round(time.monotonic() - t0, 3)

    full_output = {
        "agent": "p4_lead",
        "pod": "pod4_witness",
        "runtime_seconds": elapsed,
        "total_records_checked": len(all_records),
        "benchmark_records_checked": len(bench_recs),
        "worker_records_checked": len(worker_recs),
        "all_verified_pass": (len(failed_recs) == 0),
        "failed_ids": failed_recs,
        "size_mismatch_ids": size_mismatch_recs,
        "worker_summary": worker_summary,
        "d8_pairwise_intersections": d8_overlaps,
        "d6_1118_pairwise_overlaps": d6_1118_overlaps,
        "d8_12127_comparison": d8_12127_compare,
        "p4_w19_continuous_torus_exact_fraction": w19_cont,
        "p4_w09_d7_3674_status": w09_note,
        "records": all_records,
    }

    catalog = {
        "schema_version": "pod4_witness_catalog_v1",
        "generated_by": "p4_lead",
        "runtime_seconds": elapsed,
        "verification_summary": {
            "total_records_checked": len(all_records),
            "benchmark_records_checked": len(bench_recs),
            "worker_records_checked": len(worker_recs),
            "all_verified_pass": (len(failed_recs) == 0),
            "failed_ids": failed_recs,
            "size_mismatch_ids": size_mismatch_recs,
            "p4_w13_subgroups_all_valid": all(
                r.get("subgroup_valid", False) for r in worker_recs if r["worker"] == "p4_w13"
            ),
            "p4_w18_involutions_all_exact": all(
                r["involution_check"]["exact_invariant"]
                for r in worker_recs
                if "involution_check" in r
            ),
            "p4_w19_exact_fraction_all_pass": (
                w19_cont["d4_M108_all_off_grid_dag"]["verification"]["pass"]
                and all(s["verification"]["pass"] for s in w19_cont["d5_M367_sink_slides"])
            ),
        },
        "normalization": {
            "graph": "C_7^{boxtimes d} on Z_7^d; distinct u,v adjacent iff lee_7(u_j, v_j) <= 1 for all j",
            "xhat_norm": "(1/M) * sum_{v in I} exp(-2*pi*i*(chi.v)/q), DC=1, sum_{chi!=0} |xhat_norm|^2 = q^d/M - 1",
            "l4_sum_nz": "sum_{chi != 0} |xhat_norm(chi)|^4",
            "b_weight": "b(chi) = #{j : chi_j in {3, 4}}",
            "beta0_nondc": "sum_{chi!=0, b=0} |xhat|^2 / sum_{chi!=0} |xhat|^2",
            "eff_ndc": "M(N-M)(N-2M) / (N^2 * sum_{x} ifftn(|xhat_ndc|)^3)",
            "E_add_over_rand": "E_add / (M^4/N + 2*M^2 - M)",
        },
        "best_by_dim": best_by_dim,
        "best_flat_spectrum_anti_bohr": best_flat,
        "extreme_property_breakers": property_breakers,
        "worker_summary": worker_summary,
        "d8_pairwise_intersections": d8_overlaps,
        "d6_1118_pairwise_overlaps": d6_1118_overlaps,
        "caveats_and_unpersisted_claims": [
            "p4_w04/w_d6_q1_1112.txt has filename containing '1112' but output.json and file contents are M=1050 (exact 0 conflicts, verified).",
            "p4_w09 claims d=7 M=3674 lift from a 1-swap BFS state of W5_3670 without persisting explicit 3674 coordinates on disk.",
            "p4_w11 claims bonus d=7 M=3565 (33x108 Venn C_5-hom) without persisting explicit 3565 coordinates on disk (d=8 M=12112 IS persisted and verified).",
            "p4_w12 (witness_d8_12127.txt) and p4_w15 (witness_d8_p4tail_12127.txt) are two genuinely distinct, maximal, zero-conflict M=12127 witnesses (intersection=463, distinct slice-histogram multisets).",
            "p4_w08, p4_w09, p4_w20, p4_w21, p4_w22, p4_w23 audit staged records / null baselines / local rigidity / harness tests rather than emitting new record coordinate files.",
        ],
    }

    (LEAD_DIR / "output.json").write_text(json.dumps(full_output, indent=2) + "\n", encoding="utf-8")
    (LEAD_DIR / "witness_catalog.json").write_text(json.dumps(catalog, indent=2) + "\n", encoding="utf-8")
    (POD_DIR / "witness_catalog.json").write_text(json.dumps(catalog, indent=2) + "\n", encoding="utf-8")

    # Compact summary to stdout
    summary = {
        "runtime_seconds": elapsed,
        "total_records_checked": len(all_records),
        "benchmark_records_checked": len(bench_recs),
        "worker_records_checked": len(worker_recs),
        "all_verified_pass": (len(failed_recs) == 0),
        "failed_ids": failed_recs,
        "size_mismatch_ids": size_mismatch_recs,
        "best_by_dim_summary": {
            k: {"overall_M": v["best_overall_M"], "worker_M": v["best_p4_worker_M"]}
            for k, v in best_by_dim.items()
        },
        "d8_12127_intersection": d8_12127_compare["intersection"],
        "d8_12127_same_hists": d8_12127_compare["same_slice_hist_multiset"],
        "w19_all_pass": catalog["verification_summary"]["p4_w19_exact_fraction_all_pass"],
        "w13_all_valid": catalog["verification_summary"]["p4_w13_subgroups_all_valid"],
        "w18_all_exact": catalog["verification_summary"]["p4_w18_involutions_all_exact"],
    }
    print(json.dumps(summary, indent=2))
    return 0 if len(failed_recs) == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
