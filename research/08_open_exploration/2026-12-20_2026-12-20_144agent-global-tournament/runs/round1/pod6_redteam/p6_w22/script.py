#!/usr/bin/env python3
"""p6_w22 — Adversarial sanity checker for d=4..7 C_7 record-code compatibility.

Pod: pod6_redteam
Scope: Audit tool verifying that any claimed finite-d upper bound, Species 2
multiplicative functional, or Species 1 / P_d(rho) Booleanity claim does NOT
contradict:
  1. Independently re-verified record independent sets in C_7^{box d}:
       - d=1: M=3   (embedded exact witness)
       - d=2: M=10  (embedded exact witness)
       - d=3: M=33  (exact orbit-0 witness from search/upper/c7_cube_33_orbits.txt)
       - d=4: M=108 (staged witness_REPAIRED_d4_108_from107_108v.json)
       - d=5: M=367 (staged witness_W55555_M367v.json)
       - d=6: M=1109 (staged witness_wa_d6_func_1109.txt)
       - d=6: M=1118 (stronger repo record d6_chiral_1118_champion.json, §6 E3)
       - d=7: M=3670 (staged witness_wa_c2_d7_func_from3670.txt)
       - d=7: M=3686 (staged witness_wa_c2_d7_from3686.txt)
  2. Certified Lean 4 lower bound Theta(C_7) >= 3.258840066218353 (exact check)
     and exact high-precision Lovasz theta floors floor(vartheta(C_7)^d).
  3. C_5 exact controls (M=2, 5, 10, 25 including nonlinear keyed-flat C_5^4) and
     continuous controls (Lovasz theta SDP via CLARABEL on C_5, C_7, Cbar_7, G_27,
     Haemers rank-7 positive control on G_27, W32.3 complement-sacrifice window,
     and exact P_d(rho) B_0-leakage honesty distinction vs unrestricted Q_d(rho)).
  4. Species 1 gate comparison against exact rational (3/7)^d * (1 + 1e-9) at d=5..7
     plus honesty check separating certified all-7^d bounds from empirical measurements.

Zero trust in witness metadata, zero imports from candidate evaluators, and zero
reads from any other round-1 pod directory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

# Exact repo root resolution:
# <repo>/research/08_open_exploration/<tourney>/runs/round1/pod6_redteam/p6_w22/script.py
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]

# Authoritative constants (exact rational strings used where exact comparisons apply)
THETA_LOWER_LEAN_STR = "3.258840066218353"
THETA_LOWER_LEAN_FRAC = Fraction(THETA_LOWER_LEAN_STR)
THETA_LOWER_C23_STR = "3.2588407547461085"
THETA_LOWER_C23_FRAC = Fraction(THETA_LOWER_C23_STR)
STRICT_MARGIN_FRAC = Fraction(1, 10**9)
STRICT_MARGIN = 1e-9

# Staged prompt record paths (read-only) + stronger repo d=6 M=1118 witness (§6 E3)
C7_WITNESS_SPECS: list[dict[str, Any]] = [
    {
        "id": "d4_M108_staged",
        "d": 4,
        "expected_size": 108,
        "tier": "staged_prompt",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        "fmt": "json_vertices",
    },
    {
        "id": "d5_M367_staged",
        "d": 5,
        "expected_size": 367,
        "tier": "staged_prompt",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        "fmt": "json_vertices",
    },
    {
        "id": "d6_M1109_staged",
        "d": 6,
        "expected_size": 1109,
        "tier": "staged_prompt",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "fmt": "txt_rows",
    },
    {
        "id": "d6_M1118_repo_e3",
        "d": 6,
        "expected_size": 1118,
        "tier": "repo_record_e3",
        "rel_path": "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json",
        "fmt": "json_vertices",
    },
    {
        "id": "d7_M3670_staged",
        "d": 7,
        "expected_size": 3670,
        "tier": "staged_prompt",
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "fmt": "txt_rows",
    },
    {
        "id": "d7_M3686_staged",
        "d": 7,
        "expected_size": 3686,
        "tier": "staged_prompt",
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "fmt": "txt_rows",
    },
]

# Embedded exact small C_7 witnesses (all re-verified identically at runtime)
C7_D1_M3 = [(0,), (2,), (4,)]
C7_D2_M10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
# Orbit 0 from search/upper/c7_cube_33_orbits.txt (line 4), verified at runtime
C7_D3_ORBIT0_MASKS = [
    "1008805",
    "4420100000",
    "840002000804",
    "40210080",
    "500a00080000",
    "1400540",
    "402a00100000",
]

# Staged vs strict floor tables for d=1..7
STAGED_FLOORS_C7: dict[int, int] = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109, 7: 3686}
STRICT_FLOORS_C7: dict[int, int] = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1118, 7: 3686}
EXACT_FLOORS_C5: dict[int, int] = {1: 2, 2: 5, 3: 10, 4: 25}
SMALL_ALPHA_FLOORS: dict[str, int] = {
    "Kbar_2": 2,
    "Kbar_3": 3,
    "Kbar_4": 4,
    "P3": 2,
    "C4": 2,
    "P6": 3,
    "C9": 4,
    "Pet": 4,
    "C5_sq": 5,
    "C7_sq": 10,
    "C7_x_Cbar7": 7,
}


def compute_exact_vartheta_c7_decimal(prec: int = 60) -> dict[str, Any]:
    """Compute vartheta(C_7) via exact bisection on rho^3 - rho^2 - 2*rho + 1 = 0."""
    getcontext().prec = prec
    lo, hi = Decimal("1.8"), Decimal("1.81")
    for _ in range(220):
        mid = (lo + hi) / 2
        val = mid * mid * mid - mid * mid - Decimal(2) * mid + Decimal(1)
        if val > 0:
            hi = mid
        else:
            lo = mid
    rho = (lo + hi) / 2  # 2 * cos(pi/7)
    vt = Decimal(7) * rho / (Decimal(2) + rho)
    vt_comp = Decimal(7) / vt
    poly_res = rho * rho * rho - rho * rho - Decimal(2) * rho + Decimal(1)
    floors = {d: int(vt ** d) for d in range(1, 9)}
    return {
        "rho_2cos_pi_7": str(rho),
        "cubic_residual": str(poly_res),
        "vartheta_C7": str(vt),
        "vartheta_Cbar7": str(vt_comp),
        "vartheta_C7_float": float(vt),
        "vartheta_Cbar7_float": float(vt_comp),
        "floor_vartheta_pow_d": floors,
        "vartheta_C7_decimal": vt,
        "vartheta_Cbar7_decimal": vt_comp,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def load_witness_vertices(path: Path, fmt: str) -> list[tuple[int, ...]]:
    if fmt == "json_vertices":
        with path.open("r", encoding="utf-8") as f:
            data = json.load(f)
        raw = data["vertices"]
        return [tuple(int(x) for x in row) for row in raw]
    if fmt == "txt_rows":
        verts: list[tuple[int, ...]] = []
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                verts.append(tuple(int(tok) for tok in s.split()))
        return verts
    raise ValueError(f"Unknown witness format: {fmt}")


def decode_c7_d3_orbit0() -> list[tuple[int, int, int]]:
    pts: list[tuple[int, int, int]] = []
    for z, hex_mask in enumerate(C7_D3_ORBIT0_MASKS):
        mask = int(hex_mask, 16)
        for bit in range(49):
            if (mask >> bit) & 1:
                pts.append((z, bit // 7, bit % 7))
    return pts


def verify_independent_set_method_a(
    verts: list[tuple[int, ...]], q: int, d: int
) -> dict[str, Any]:
    """Method A (pure Python exact integer dense-grid neighbor + cube packing check).

    Verifies:
      - all coordinates in {0, ..., q-1} and tuple length == d
      - zero duplicate vertices
      - zero strong-product edges (closed neighborhood {-1,0,1}^d mod q)
      - exact unrestricted cube-packing observable y = 1_{0,1}^d * 1_I:
          max(y) == 1, sum(y) == 2^d * M, sum(y^2) == 2^d * M
    """
    n_total = q ** d
    strides = [q ** (d - 1 - k) for k in range(d)]
    occ = bytearray(n_total)
    bad_coords = 0
    duplicates = 0
    valid_verts: list[tuple[int, ...]] = []

    for v in verts:
        if len(v) != d or any((not isinstance(c, int) or isinstance(c, bool) or c < 0 or c >= q) for c in v):
            bad_coords += 1
            continue
        idx = 0
        for k in range(d):
            idx += v[k] * strides[k]
        if occ[idx]:
            duplicates += 1
        else:
            occ[idx] = 1
            valid_verts.append(v)

    # Precompute neighbor coordinate-delta values in base-q representation per coordinate
    coord_nbrs = [
        [((c + delta) % q) * strides[k] for delta in (-1, 0, 1)]
        for k in range(d)
        for c in range(q)
    ]

    # Exact recursive neighbor check over {-1,0,1}^d \ {0}
    def check_neighbors(v: tuple[int, ...]) -> int:
        # Build list of base indices iteratively across coordinates
        indices = [0]
        for k in range(d):
            row = coord_nbrs[k * q + v[k]]
            a, b, c = row[0], row[1], row[2]
            nxt: list[int] = []
            nxt_ext = nxt.extend
            for base in indices:
                nxt_ext((base + a, base + b, base + c))
            indices = nxt
        cnt = 0
        for nbr in indices:
            if occ[nbr]:
                cnt += 1
        # Subtract self (occ[self] == 1)
        return cnt - 1

    directed_conflicts = 0
    if bad_coords == 0 and duplicates == 0:
        for v in valid_verts:
            directed_conflicts += check_neighbors(v)

    # Also compute exact cube-packing y = 1_{0,1}^d * 1_I
    y_max = 0
    y_sum = 0
    y_sq_sum = 0
    y_overflow_sites = 0
    if bad_coords == 0 and duplicates == 0 and directed_conflicts == 0:
        y = bytearray(n_total)
        coord_pos = [
            [(c) * strides[k], ((c + 1) % q) * strides[k]]
            for k in range(d)
            for c in range(q)
        ]
        for v in valid_verts:
            indices = [0]
            for k in range(d):
                a, b = coord_pos[k * q + v[k]]
                nxt = []
                nxt_ext = nxt.extend
                for base in indices:
                    nxt_ext((base + a, base + b))
                indices = nxt
            for site in indices:
                nv = y[site] + 1
                y[site] = nv
                if nv > y_max:
                    y_max = nv
                if nv == 2:
                    y_overflow_sites += 1
        y_sum = sum(y)
        y_sq_sum = sum(val * val for val in y if val)

    return {
        "method": "python_exact_dense_grid_neighbor_scan",
        "q": q,
        "d": d,
        "input_count": len(verts),
        "unique_valid_count": len(valid_verts),
        "bad_coords": bad_coords,
        "duplicates": duplicates,
        "conflicts": directed_conflicts // 2,
        "directed_conflicts": directed_conflicts,
        "y_max": y_max,
        "y_sum": y_sum,
        "y_expected_sum": (2 ** d) * len(valid_verts),
        "y_sq_sum": y_sq_sum,
        "y_overflow_sites": y_overflow_sites,
        "ok": (
            bad_coords == 0
            and duplicates == 0
            and directed_conflicts == 0
            and y_max == (1 if len(valid_verts) > 0 else 0)
            and y_sum == (2 ** d) * len(valid_verts)
            and y_sq_sum == (2 ** d) * len(valid_verts)
        ),
    }


def verify_independent_set_method_b(
    verts: list[tuple[int, ...]], q: int, d: int, chunk_size: int = 256
) -> dict[str, Any]:
    """Method B (NumPy vectorized exact uint8 chunked pairwise difference check).

    Zero floating-point operations: for 0 <= a, b < q < 127,
    diff = (a + q - b) % q is exact in uint8 with zero underflow/overflow.
    """
    M = len(verts)
    if M == 0:
        return {"method": "numpy_exact_uint8_pairwise", "q": q, "d": d, "conflicts": 0, "duplicates": 0, "ok": True}
    V = np.asarray(verts, dtype=np.int16)
    if V.ndim != 2 or V.shape[1] != d or np.any((V < 0) | (V >= q)):
        return {"method": "numpy_exact_uint8_pairwise", "q": q, "d": d, "ok": False, "error": "shape_or_range"}
    Vu = V.astype(np.uint8)
    # Check duplicates via exact base-q encoding in int64
    strides = np.array([q ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    codes = V.astype(np.int64) @ strides
    unique_count = int(np.unique(codes).size)
    duplicates = M - unique_count

    conflicts = 0
    for i0 in range(0, M, chunk_size):
        i1 = min(i0 + chunk_size, M)
        # Only compare j > i for upper triangle
        A = Vu[i0:i1, None, :]  # (C, 1, d)
        B = Vu[None, i0:M, :]   # (1, M-i0, d)
        # Safe in uint8: 1 <= a + q - b <= 2q - 1 <= 13 < 255
        diff = (A + np.uint8(q) - B) % np.uint8(q)
        adj = np.all((diff <= 1) | (diff == (q - 1)), axis=2)
        # Zero out lower triangle and diagonal within the block
        rows = np.arange(i0, i1)[:, None]
        cols = np.arange(i0, M)[None, :]
        mask_upper = cols > rows
        conflicts += int(np.count_nonzero(adj & mask_upper))

    return {
        "method": "numpy_exact_uint8_pairwise",
        "q": q,
        "d": d,
        "input_count": M,
        "duplicates": duplicates,
        "conflicts": conflicts,
        "ok": (duplicates == 0 and conflicts == 0),
    }


def compute_b0_leakage_dft(verts: list[tuple[int, ...]], q: int, d: int) -> dict[str, Any]:
    """Numerical float64 q^d-point DFT measuring B_0 Fourier mass.

    For odd cycles C_q (q in {5, 7}), B_0 = {chi in Z_q^d : chi_j not in {+-(q-1)/2}}.
    Specifically:
      - C_7: B_0 = {0, 1, 2, 5, 6}^d
      - C_5: B_0 = {0, 1, 4}^d
    Note: float64 DFT is explicitly labeled numerical, NOT an exact proof.
    """
    M = len(verts)
    X = np.zeros((q,) * d, dtype=np.float64)
    for v in verts:
        X[v] = 1.0
    Xhat = np.fft.fftn(X)
    power = (Xhat.real ** 2 + Xhat.imag ** 2)
    dc = float(power[(0,) * d])
    total_non_dc = float(power.sum() - dc)
    expected_non_dc = float((q ** d) * M - M * M)
    parseval_rel_err = abs(total_non_dc - expected_non_dc) / max(1.0, expected_non_dc)

    forbidden = {(q - 1) // 2, (q + 1) // 2}
    good_1d = np.array([c not in forbidden for c in range(q)], dtype=bool)
    mask = good_1d.copy()
    for _ in range(d - 1):
        mask = np.logical_and.outer(mask, good_1d)
    mask[(0,) * d] = False
    b0_mass = float(power[mask].sum())
    b0_frac = b0_mass / total_non_dc if total_non_dc > 0 else 0.0

    power_non_dc = power.copy()
    power_non_dc[(0,) * d] = 0.0
    max_non_dc_norm = float(math.sqrt(power_non_dc.max()) / M) if M > 0 else 0.0
    return {
        "precision": "float64_dft_numerical",
        "q": q,
        "d": d,
        "M": M,
        "b0_forbidden_freqs": sorted(forbidden),
        "b0_non_dc_mass": b0_mass,
        "total_non_dc_mass": total_non_dc,
        "expected_non_dc_mass_exact": int((q ** d) * M - M * M),
        "parseval_rel_err": parseval_rel_err,
        "b0_leakage_fraction": b0_frac,
        "max_non_dc_abs_over_M": max_non_dc_norm,
        "in_B0_zero_face_num": b0_mass < 1e-18 * max(1.0, total_non_dc),
    }


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_g27() -> np.ndarray:
    """Exact Haemers G_27 = SRG(27, 10, 1, 5) from the 27 lines."""
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def verify_haemers_g27_exact_rank() -> int:
    """Exact rank of I - A(G_27) via integer-scaled rational Gaussian elimination over Q."""
    A = build_g27().astype(int)
    M = [[Fraction(1 if i == j else 0) - Fraction(int(A[i, j])) for j in range(27)] for i in range(27)]
    rank = 0
    for col in range(27):
        pivot = None
        for r in range(rank, 27):
            if M[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        M[rank], M[pivot] = M[pivot], M[rank]
        pv = M[rank][col]
        for c in range(col, 27):
            M[rank][c] /= pv
        for r in range(rank + 1, 27):
            if M[r][col] != 0:
                factor = M[r][col]
                for c in range(col, 27):
                    M[r][c] -= factor * M[rank][c]
        rank += 1
    return rank


def lovasz_vartheta_sdp(A: np.ndarray) -> dict[str, Any]:
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver="CLARABEL")
    Xv = np.asarray(X.value, dtype=np.float64)
    min_eig = float(np.linalg.eigvalsh(Xv).min())
    max_edge_err = float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    trace_err = abs(float(np.trace(Xv)) - 1.0)
    return {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "value": float(prob.value),
        "min_eig": min_eig,
        "trace_err": trace_err,
        "max_edge_err": max_edge_err,
    }


def c5_controls() -> dict[str, Any]:
    # C_5^1 (M=2), C_5^2 (M=5), C_5^3 (M=10), C_5^4 (M=25 nonlinear keyed-flat)
    c5_1 = [(0,), (2,)]
    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    c5_3 = [(u, (2 * u) % 5, z) for u in range(5) for z in (0, 2)]
    c5_4 = [
        (u, (2 * u) % 5, (v + (u * u) % 5) % 5, (2 * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    cases = [
        ("C5_d1_M2", 1, 2, c5_1),
        ("C5_d2_M5_linear", 2, 5, c5_2),
        ("C5_d3_M10_product", 3, 10, c5_3),
        ("C5_d4_M25_nonlinear_keyed_flat", 4, 25, c5_4),
    ]
    results = {}
    all_ok = True
    for name, d, exp_m, verts in cases:
        ma = verify_independent_set_method_a(verts, 5, d)
        mb = verify_independent_set_method_b(verts, 5, d)
        b0 = compute_b0_leakage_dft(verts, 5, d)
        ok = ma["ok"] and mb["ok"] and ma["unique_valid_count"] == exp_m and mb["input_count"] == exp_m
        if not ok:
            all_ok = False
        results[name] = {
            "d": d,
            "size": exp_m,
            "exact_rate_decimal": str(Decimal(exp_m) ** (Decimal(1) / Decimal(d))),
            "method_a_ok": ma["ok"],
            "method_b_ok": mb["ok"],
            "conflicts_a": ma["conflicts"],
            "conflicts_b": mb["conflicts"],
            "y_max": ma["y_max"],
            "y_sum": ma["y_sum"],
            "y_sq_sum": ma["y_sq_sum"],
            "b0_leakage_fraction_num": b0["b0_leakage_fraction"],
            "in_B0_zero_face_num": b0["in_B0_zero_face_num"],
            "ok": ok,
        }
    return {"all_ok": all_ok, "controls": results}


def verify_all_c7_witnesses() -> dict[str, Any]:
    records: dict[str, Any] = {}
    all_ok = True

    # Small exact controls d=1..3
    small_specs = [
        ("d1_M3_exact", 1, 3, "embedded", C7_D1_M3, None),
        ("d2_M10_exact", 2, 10, "embedded", C7_D2_M10, None),
        ("d3_M33_orbit0", 3, 33, "repo_orbit_file", decode_c7_d3_orbit0(), "search/upper/c7_cube_33_orbits.txt"),
    ]
    for wid, d, exp_m, tier, verts, rel_path in small_specs:
        ma = verify_independent_set_method_a(verts, 7, d)
        mb = verify_independent_set_method_b(verts, 7, d)
        b0 = compute_b0_leakage_dft(verts, 7, d)
        ok = ma["ok"] and mb["ok"] and ma["unique_valid_count"] == exp_m and mb["input_count"] == exp_m
        if not ok:
            all_ok = False
        records[wid] = {
            "d": d,
            "size": exp_m,
            "tier": tier,
            "rel_path": rel_path,
            "rate_M_pow_1_d": str(Decimal(exp_m) ** (Decimal(1) / Decimal(d))),
            "method_a": ma,
            "method_b": mb,
            "b0_dft_numerical": b0,
            "ok": ok,
        }

    # Staged + §6 E3 repo witnesses d=4..7
    for spec in C7_WITNESS_SPECS:
        path = REPO_ROOT / spec["rel_path"]
        verts = load_witness_vertices(path, spec["fmt"])
        d = spec["d"]
        exp_m = spec["expected_size"]
        ma = verify_independent_set_method_a(verts, 7, d)
        mb = verify_independent_set_method_b(verts, 7, d)
        b0 = compute_b0_leakage_dft(verts, 7, d)
        digest = sha256_file(path)
        ok = (
            ma["ok"]
            and mb["ok"]
            and ma["unique_valid_count"] == exp_m
            and mb["input_count"] == exp_m
            and b0["parseval_rel_err"] < 1e-10
        )
        if not ok:
            all_ok = False
        records[spec["id"]] = {
            "d": d,
            "size": exp_m,
            "tier": spec["tier"],
            "rel_path": spec["rel_path"],
            "sha256": digest,
            "rate_M_pow_1_d": str(Decimal(exp_m) ** (Decimal(1) / Decimal(d))),
            "baseline_3_7_pow_d": str(Fraction(3, 7) ** d),
            "baseline_3_7_pow_d_float": float(Fraction(3, 7) ** d),
            "method_a": ma,
            "method_b": mb,
            "b0_dft_numerical": b0,
            "ok": ok,
        }

    # Check product lifting consistency
    product_checks = {
        "d4_108_vs_d2sq_100": 108 >= 10 * 10,
        "d4_108_vs_d1d3_99": 108 >= 3 * 33,
        "d5_367_vs_d2d3_330": 367 >= 10 * 33,
        "d5_367_vs_d1d4_324": 367 >= 3 * 108,
        "d6_1109_vs_d3sq_1089": 1109 >= 33 * 33,
        "d6_1109_vs_d1d5_1101": 1109 >= 3 * 367,
        "d6_1118_vs_d6_1109": 1118 > 1109,
        "d7_3686_vs_d2d5_3670": 3686 >= 10 * 367,
        "d7_3686_vs_d3d4_3564": 3686 >= 33 * 108,
        "d7_3686_vs_d1d6_1118": 3686 >= 3 * 1118,
    }
    return {
        "all_ok": all_ok and all(product_checks.values()),
        "product_lifting_checks": product_checks,
        "witnesses": records,
    }


def _to_fraction(val: Any) -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (int, float, str)):
        raise ValueError(f"Non-numeric value: {val!r}")
    if isinstance(val, float) and not math.isfinite(val):
        raise ValueError(f"Non-finite float: {val!r}")
    return Fraction(str(val))


def audit_claim(claim: dict[str, Any], vt_info: dict[str, Any]) -> dict[str, Any]:
    """Adversarial audit of any claimed finite-d / Species 2 / Species 1 / P_d bound."""
    strict = bool(claim.get("strict_repo_records", True))
    floors = STRICT_FLOORS_C7 if strict else STAGED_FLOORS_C7
    failures: list[dict[str, Any]] = []
    warnings: list[dict[str, Any]] = []
    checks: list[dict[str, Any]] = []

    def record(cid: str, ok: bool, detail: dict[str, Any]) -> None:
        item = {"id": cid, "passed": bool(ok), **detail}
        checks.append(item)
        if not ok:
            failures.append(item)

    # 1. Finite-d C_7 upper bounds U(d) >= M_record(d) (exact Fraction)
    fin = claim.get("finite_upper_bounds")
    if isinstance(fin, dict):
        for k, raw_u in fin.items():
            d = int(str(k).lstrip("d=").lstrip("d_").lstrip("d"))
            u = _to_fraction(raw_u)
            if d in floors:
                lb = floors[d]
                record(
                    f"c7_finite_ub.d{d}",
                    u >= lb,
                    {
                        "claimed_U": str(u),
                        "verified_lower_bound": lb,
                        "tier": "strict_repo_e3" if (strict and d == 6) else "staged_verified",
                    },
                )
            if d in STAGED_FLOORS_C7 and strict and d == 6 and STAGED_FLOORS_C7[6] <= u < STRICT_FLOORS_C7[6]:
                warnings.append({
                    "id": "c7_finite_ub.d6_beats_staged_1109_but_contradicts_repo_1118",
                    "claimed_U": str(u),
                    "staged_floor": 1109,
                    "repo_record_e3_floor": 1118,
                })

    # 2. C_5 finite-d and asymptotic controls (exact Fraction)
    c5_fin = claim.get("c5_upper_bounds")
    if isinstance(c5_fin, dict):
        for k, raw_u in c5_fin.items():
            d = int(str(k).lstrip("d=").lstrip("d_").lstrip("d"))
            u = _to_fraction(raw_u)
            if d in EXACT_FLOORS_C5:
                lb = EXACT_FLOORS_C5[d]
                record(
                    f"c5_finite_ub.d{d}",
                    u >= lb,
                    {"claimed_U": str(u), "verified_c5_lower_bound": lb},
                )

    if "phi_c5" in claim:
        pc5 = _to_fraction(claim["phi_c5"])
        # Exact: phi_c5 >= sqrt(5) iff phi_c5 >= 0 and phi_c5^2 >= 5
        record(
            "c5_asymptotic.phi_ge_sqrt5",
            pc5 > 0 and (pc5 * pc5 >= 5),
            {"claimed_phi_c5": str(pc5), "claimed_sq": str(float(pc5 * pc5)), "required_sq": 5},
        )

    # 3. Claimed asymptotic C_7 rate phi_c7 (exact Fraction against ALL d=1..7 records + Lean 4 floor)
    if "phi_c7" in claim:
        pc7 = _to_fraction(claim["phi_c7"])
        record(
            "c7_asymptotic.lean_lower_bound",
            pc7 >= THETA_LOWER_LEAN_FRAC,
            {
                "claimed_phi_c7": str(pc7),
                "lean_certified_lower": THETA_LOWER_LEAN_STR,
                "c23_audited_note": THETA_LOWER_C23_STR,
            },
        )
        for d, lb in sorted(floors.items()):
            record(
                f"c7_asymptotic.pow_d{d}_ge_record",
                pc7 > 0 and (pc7 ** d >= lb),
                {
                    "claimed_phi_c7": str(pc7),
                    "claimed_pow_d": float(pc7 ** d),
                    "verified_record_M": lb,
                },
            )
        vt_dec = vt_info["vartheta_C7_decimal"]
        if Decimal(str(float(pc7))) < vt_dec:
            checks.append({
                "id": "info.beats_vartheta_C7",
                "passed": True,
                "claimed_phi_c7": str(pc7),
                "vartheta_C7": vt_info["vartheta_C7"],
            })

    # 4. Species 2 full functional tuple audit
    sp2 = claim.get("species2_values")
    if isinstance(sp2, dict):
        for gkey, lb in SMALL_ALPHA_FLOORS.items():
            if gkey in sp2:
                val = _to_fraction(sp2[gkey])
                record(f"species2.lb.{gkey}", val >= lb, {"claimed": str(val), "required_ge": lb})
        if "C5" in sp2:
            c5 = _to_fraction(sp2["C5"])
            record("species2.gate2.C5_ge_sqrt5", c5 > 0 and c5 * c5 >= 5, {"claimed": str(c5)})
        if "C7" in sp2:
            c7 = _to_fraction(sp2["C7"])
            record("species2.lb.C7_lean", c7 >= THETA_LOWER_LEAN_FRAC, {"claimed": str(c7), "required_ge": THETA_LOWER_LEAN_STR})
            for d, lb in sorted(floors.items()):
                record(f"species2.C7_pow_d{d}_ge_record", c7 > 0 and c7 ** d >= lb, {"claimed_pow_d": float(c7 ** d), "required_ge": lb})
            if "Cbar7" in sp2:
                cb7 = _to_fraction(sp2["Cbar7"])
                record("species2.complement_duality.C7_x_Cbar7_ge_7", c7 * cb7 >= 7, {"product": float(c7 * cb7)})
                if "C5" in sp2:
                    c5 = _to_fraction(sp2["C5"])
                    record("species2.mono.Cbar7_le_C5", cb7 <= c5, {"Cbar7": str(cb7), "C5": str(c5)})
                    record("species2.mono.C5_le_C7", c5 <= c7, {"C5": str(c5), "C7": str(c7)})
                    # W32.3 window advisory
                    vt_c7 = Decimal(vt_info["vartheta_C7"])
                    if Decimal(str(float(c7))) < vt_c7:
                        vt_cb = Decimal(vt_info["vartheta_Cbar7"])
                        record(
                            "species2.w32_3.Cbar7_strictly_above_vartheta_Cbar7",
                            Decimal(str(float(cb7))) > vt_cb,
                            {"Cbar7": str(cb7), "vartheta_Cbar7": vt_info["vartheta_Cbar7"]},
                        )
                if "C7_x_Cbar7" in sp2:
                    p = _to_fraction(sp2["C7_x_Cbar7"])
                    record("species2.submult.C7_x_Cbar7", p <= c7 * cb7, {"lhs": str(p), "rhs": float(c7 * cb7)})
            if "C7_sq" in sp2:
                c7s = _to_fraction(sp2["C7_sq"])
                record("species2.submult.C7_sq", c7s <= c7 * c7, {"lhs": str(c7s), "rhs": float(c7 * c7)})
        if "C5" in sp2 and "C5_sq" in sp2:
            c5 = _to_fraction(sp2["C5"])
            c5s = _to_fraction(sp2["C5_sq"])
            record("species2.submult.C5_sq", c5s <= c5 * c5, {"lhs": str(c5s), "rhs": float(c5 * c5)})
        for lo_k, hi_k in (("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")):
            if lo_k in sp2 and hi_k in sp2:
                lo_v = _to_fraction(sp2[lo_k])
                hi_v = _to_fraction(sp2[hi_k])
                record(f"species2.mono.{lo_k}_le_{hi_k}", lo_v <= hi_v, {lo_k: str(lo_v), hi_k: str(hi_v)})

    # 5. Species 1 margin & P_d(rho) / Q_d(rho) Booleanity claim audit
    sp1 = claim.get("species1_claim")
    if isinstance(sp1, dict):
        scope = str(sp1.get("scope", "unspecified")).strip().lower()
        record(
            "species1.scope_honest_certified_all_7d",
            scope == "certified_all_7d",
            {"scope": scope, "required": "certified_all_7d (empirical_only is NOT a Species 1 upper-bound proof)"},
        )
        vals = sp1.get("values")
        if isinstance(vals, dict):
            for d in (5, 6, 7):
                key = next((k for k in (f"d{d}", f"d={d}", str(d)) if k in vals), None)
                if key is None:
                    record(f"species1.present.d{d}", False, {"reason": f"missing d={d}"})
                    continue
                vf = _to_fraction(vals[key])
                base = Fraction(3, 7) ** d
                req = base * (Fraction(1) + STRICT_MARGIN_FRAC)
                record(
                    f"species1.beats_3_7_pow_d.d{d}",
                    vf > req,
                    {"margin": str(vf), "baseline_exact": str(base), "required_gt": str(float(req))},
                )

        # Check explicit counterexample feasibility of scaled record code x = (rho^d / M) * 1_I
        if sp1.get("is_Pd_booleanity_claim", False):
            d_claim = int(sp1["d"])
            graph = str(sp1.get("graph", "C7")).upper()
            rho = _to_fraction(sp1["rho"])
            req_b0 = bool(sp1.get("requires_B0_zero", True))
            if graph == "C7" and d_claim in floors:
                M_rec = floors[d_claim]
                rho_d = rho ** d_claim
                if rho_d <= M_rec:
                    # Scaled record code achieves Phi_d = Psi_d = rho^d / M_rec, E_edge = 0
                    cx_phi = rho_d / Fraction(M_rec)
                    if not req_b0:
                        if "max_Phi_bound" in sp1:
                            mp = _to_fraction(sp1["max_Phi_bound"])
                            record(
                                f"pd_bool.unrestricted_Q_d{d_claim}.max_Phi_compatible",
                                mp >= cx_phi,
                                {
                                    "claimed_max_Phi": str(mp),
                                    "scaled_record_Phi": float(cx_phi),
                                    "record_M": M_rec,
                                    "rho": str(rho),
                                },
                            )
                        if "min_E_edge_bound" in sp1:
                            me = _to_fraction(sp1["min_E_edge_bound"])
                            record(
                                f"pd_bool.unrestricted_Q_d{d_claim}.min_E_edge_compatible",
                                me <= 0,
                                {
                                    "claimed_min_E_edge": str(me),
                                    "scaled_record_E_edge": 0,
                                    "record_M": M_rec,
                                },
                            )
                    else:
                        warnings.append({
                            "id": f"pd_bool.B0_zero_distinction.d{d_claim}",
                            "note": (
                                f"Record code I_{d_claim} (M={M_rec}) has nonzero B_0 Fourier leakage "
                                "(and M < vartheta(C_7)^d), so 1_I is NOT feasible in B_0=0 polytope P_d(rho). "
                                "Only unrestricted Q_d claims (dropping B_0=0) are directly refuted by (rho^d/M)*1_I."
                            ),
                        })
            elif graph == "C5" and d_claim in EXACT_FLOORS_C5:
                M_rec = EXACT_FLOORS_C5[d_claim]
                rho_d = rho ** d_claim
                if rho_d <= M_rec:
                    cx_phi = rho_d / Fraction(M_rec)
                    # For C_5 d=2,4 the optimal independent sets DO satisfy B_0 = 0!
                    if "max_Phi_bound" in sp1:
                        mp = _to_fraction(sp1["max_Phi_bound"])
                        record(
                            f"pd_bool.C5_d{d_claim}.max_Phi_compatible",
                            mp >= cx_phi,
                            {
                                "claimed_max_Phi": str(mp),
                                "optimal_c5_code_Phi": float(cx_phi),
                                "optimal_c5_M": M_rec,
                                "B0_zero_satisfied": d_claim in (2, 4),
                            },
                        )
                    if "min_E_edge_bound" in sp1:
                        me = _to_fraction(sp1["min_E_edge_bound"])
                        record(
                            f"pd_bool.C5_d{d_claim}.min_E_edge_compatible",
                            me <= 0,
                            {
                                "claimed_min_E_edge": str(me),
                                "optimal_c5_code_E_edge": 0,
                                "B0_zero_satisfied": d_claim in (2, 4),
                            },
                        )

    return {
        "compatible": len(failures) == 0,
        "strict_repo_records": strict,
        "num_checks": len(checks),
        "num_failures": len(failures),
        "failures": failures,
        "warnings": warnings,
        "checks": checks,
    }


def run_adversarial_mutant_suite(vt_info: dict[str, Any]) -> dict[str, Any]:
    """Run synthetic negative mutants (must reject) and positive controls (must accept)."""
    # Upper-rounded exact decimal strings for Lovasz theta so C7 * Cbar7 >= 7 holds strictly in Q
    vt_dec = vt_info["vartheta_C7_decimal"]
    vtc_dec = vt_info["vartheta_Cbar7_decimal"]
    vt_str_up = str(vt_dec + Decimal("1e-15"))[:22]
    vtc_str_up = str(vtc_dec + Decimal("1e-15"))[:22]
    vt_up = float(vt_str_up)
    vtc_up = float(vtc_str_up)

    cases: list[tuple[str, bool, dict[str, Any]]] = [
        # Negative mutants — finite-d C_7 records
        ("reject_U4_107", False, {"finite_upper_bounds": {"4": 107}}),
        ("reject_U5_366", False, {"finite_upper_bounds": {"5": 366}}),
        ("reject_U6_1108_staged", False, {"finite_upper_bounds": {"6": 1108}, "strict_repo_records": False}),
        ("reject_U6_1117_strict", False, {"finite_upper_bounds": {"6": 1117}, "strict_repo_records": True}),
        ("accept_U6_1117_staged_only_with_warning", True, {"finite_upper_bounds": {"6": 1117}, "strict_repo_records": False}),
        ("reject_U7_3669", False, {"finite_upper_bounds": {"7": 3669}}),
        ("reject_U7_3685", False, {"finite_upper_bounds": {"7": 3685}}),
        # Negative mutants — asymptotic C_7 rate including rounding cheat
        ("reject_phi_c7_3.231_below_3686_root", False, {"phi_c7": "3.231"}),
        ("reject_phi_c7_3.257_below_367_root", False, {"phi_c7": "3.257"}),
        ("reject_phi_c7_3.258_passes_d5_fails_lean", False, {"phi_c7": "3.258"}),
        ("reject_phi_c7_3.25884_rounding_cheat", False, {"phi_c7": "3.25884"}),
        # Negative mutants — C_5 controls
        ("reject_phi_c5_2.23606_below_sqrt5", False, {"phi_c5": "2.23606"}),
        ("reject_c5_d4_U24_below_25", False, {"c5_upper_bounds": {"4": 24}}),
        # Negative mutants — Species 2 duality & monotonicity
        (
            "reject_sp2_complement_duality_violation",
            False,
            {"species2_values": {"C7": 3.28, "Cbar7": 2.13, "C5": math.sqrt(5.0)}},
        ),
        (
            "reject_sp2_Cbar7_gt_C5_monotonicity",
            False,
            {"species2_values": {"C7": 3.28, "Cbar7": 2.25, "C5": math.sqrt(5.0)}},
        ),
        # Negative mutants — Species 1 scope & (3/7)^d baseline
        (
            "reject_sp1_empirical_only_claim",
            False,
            {
                "species1_claim": {
                    "scope": "empirical_only",
                    "values": {"d4": 0.1, "d5": 0.05, "d6": 0.02, "d7": 0.01},
                }
            },
        ),
        (
            "reject_sp1_below_3_7_pow_d7",
            False,
            {
                "species1_claim": {
                    "scope": "certified_all_7d",
                    "values": {"d4": 0.05, "d5": 0.02, "d6": 0.01, "d7": 0.0026},
                }
            },
        ),
        # Negative mutants — P_d / Q_d Booleanity claims
        (
            "reject_unrestricted_Q5_Phi_below_1_at_367_root",
            False,
            {
                "species1_claim": {
                    "scope": "certified_all_7d",
                    "is_Pd_booleanity_claim": True,
                    "graph": "C7",
                    "d": 5,
                    "rho": "3.25",
                    "requires_B0_zero": False,
                    "max_Phi_bound": "0.95",
                }
            },
        ),
        (
            "reject_C5_P4_Phi_below_1_at_sqrt5",
            False,
            {
                "species1_claim": {
                    "scope": "certified_all_7d",
                    "is_Pd_booleanity_claim": True,
                    "graph": "C5",
                    "d": 4,
                    "rho": "2.236067977499789",
                    "requires_B0_zero": True,
                    "max_Phi_bound": "0.99",
                }
            },
        ),
        (
            "reject_C5_P4_min_E_edge_positive",
            False,
            {
                "species1_claim": {
                    "scope": "certified_all_7d",
                    "is_Pd_booleanity_claim": True,
                    "graph": "C5",
                    "d": 4,
                    "rho": "2.236067977499789",
                    "requires_B0_zero": True,
                    "min_E_edge_bound": "0.01",
                }
            },
        ),
        # Positive controls — must ACCEPT
        (
            "accept_exact_record_floor_bounds",
            True,
            {
                "finite_upper_bounds": {"4": 108, "5": 367, "6": 1118, "7": 3686},
                "c5_upper_bounds": {"1": 2, "2": 5, "3": 10, "4": 25},
                "phi_c5": "2.23606797749979",
                "phi_c7": THETA_LOWER_LEAN_STR,
            },
        ),
        (
            "reject_lovasz_1ulp_down_product_lt_7",
            False,
            {
                "species2_values": {
                    "C5": math.sqrt(5.0),
                    "C7": "3.317667207394095",
                    "Cbar7": "2.109916264174742",
                }
            },
        ),
        (
            "accept_lovasz_vartheta_bounds",
            True,
            {
                "finite_upper_bounds": {"4": 121, "5": 401, "6": 1333, "7": 4424},
                "phi_c7": vt_str_up,
                "phi_c5": str(math.sqrt(5.0)),
                "species2_values": {
                    "Kbar_2": 2.0,
                    "Kbar_3": 3.0,
                    "Kbar_4": 4.0,
                    "P3": 2.0,
                    "C4": 2.0,
                    "P6": 3.0,
                    "C9": 4.1566,
                    "Pet": 4.0,
                    "C5": math.sqrt(5.0),
                    "C7": vt_str_up,
                    "Cbar7": vtc_str_up,
                    "C5_sq": 5.0,
                    "C7_sq": vt_up * vt_up,
                    "C7_x_Cbar7": 7.0,
                },
            },
        ),
        (
            "accept_hypothetical_valid_corridor_3.28",
            True,
            {
                "finite_upper_bounds": {"4": 115, "5": 379, "6": 1244, "7": 4082},
                "phi_c7": "3.28",
                "phi_c5": str(math.sqrt(5.0)),
                "species2_values": {
                    "C5": math.sqrt(5.0),
                    "C7": 3.28,
                    "Cbar7": 7.0 / 3.28 + 1e-12,
                    "C5_sq": 5.0,
                    "C7_sq": 3.28 * 3.28,
                    "C7_x_Cbar7": 7.0,
                },
            },
        ),
        (
            "accept_Pd_B0_zero_d5_claim_with_honest_warning",
            True,
            {
                "species1_claim": {
                    "scope": "certified_all_7d",
                    "is_Pd_booleanity_claim": True,
                    "graph": "C7",
                    "d": 5,
                    "rho": "3.25",
                    "requires_B0_zero": True,
                    "max_Phi_bound": "0.95",
                }
            },
        ),
    ]

    # Verifier self-mutation tests: corrupt d=4 M=108 with (a) 1 adjacent edge, (b) 1 duplicate
    d4_path = REPO_ROOT / C7_WITNESS_SPECS[0]["rel_path"]
    d4_verts = load_witness_vertices(d4_path, "json_vertices")
    u0 = d4_verts[0]
    u_adj = ((u0[0] + 1) % 7, u0[1], u0[2], u0[3])
    corrupt_edge = d4_verts + [u_adj]
    corrupt_dup = d4_verts + [u0]
    ce_a = verify_independent_set_method_a(corrupt_edge, 7, 4)
    ce_b = verify_independent_set_method_b(corrupt_edge, 7, 4)
    cd_a = verify_independent_set_method_a(corrupt_dup, 7, 4)
    cd_b = verify_independent_set_method_b(corrupt_dup, 7, 4)

    verifier_mutation_tests = {
        "corrupt_adjacent_edge_caught_by_method_a": (not ce_a["ok"]) and ce_a["conflicts"] >= 1,
        "corrupt_adjacent_edge_caught_by_method_b": (not ce_b["ok"]) and ce_b["conflicts"] >= 1,
        "corrupt_duplicate_caught_by_method_a": (not cd_a["ok"]) and cd_a["duplicates"] == 1,
        "corrupt_duplicate_caught_by_method_b": (not cd_b["ok"]) and cd_b["duplicates"] == 1,
    }

    suite_results = []
    all_passed = all(verifier_mutation_tests.values())
    for name, expected_compat, claim_obj in cases:
        res = audit_claim(claim_obj, vt_info)
        ok = res["compatible"] == expected_compat
        if not ok:
            all_passed = False
        suite_results.append({
            "case": name,
            "expected_compatible": expected_compat,
            "observed_compatible": res["compatible"],
            "passed": ok,
            "num_failures": res["num_failures"],
            "num_warnings": len(res["warnings"]),
            "failed_ids": [f["id"] for f in res["failures"]],
        })

    return {
        "all_passed": all_passed,
        "total_cases": len(suite_results),
        "passed_cases": sum(1 for r in suite_results if r["passed"]),
        "verifier_mutation_tests": verifier_mutation_tests,
        "cases": suite_results,
    }


def inspect_verify_candidate_v7_gaps() -> dict[str, Any]:
    """Read-only textual inspection of checks/verify_candidate.py (never imports it)."""
    vc_path = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py"
    text = vc_path.read_text(encoding="utf-8")
    return {
        "file": str(vc_path.relative_to(REPO_ROOT)),
        "checks_C7_lean_lower": "THETA_LOWER_LEAN = 3.258840066218353" in text,
        "checks_d4_108_explicitly": "108" in text,
        "checks_d5_367_explicitly": "367" in text,
        "checks_d6_1109_explicitly": "1109" in text,
        "checks_d6_1118_explicitly": "1118" in text,
        "checks_d7_3686_explicitly": "3686" in text,
        "checks_species1_3_7_pow_d": "Fraction(3, 7) ** d" in text,
        "checks_Pd_booleanity_counterexample": "is_Pd_booleanity_claim" in text,
        "audit_note": (
            "verify_candidate.py v7 enforces Species 2 asymptotic C7 >= 3.258840066218353 "
            "and Species 1 margin > (3/7)^d*(1+1e-9), but does NOT explicitly audit finite-d "
            "upper-bound tables U(4..7) against 108/367/1109/1118/3686, nor does it check "
            "P_d(rho)/Q_d(rho) Booleanity claims or witness file integrity."
        ),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--claim-json", type=Path, help="Optional JSON claim file to audit.")
    ap.add_argument("--json-out", type=Path, help="Write JSON output to this path.")
    ap.add_argument("--no-sdp", action="store_true", help="Skip CLARABEL Lovasz SDP continuous controls.")
    args = ap.parse_args()

    t0 = time.perf_counter()
    vt_info = compute_exact_vartheta_c7_decimal()
    vt_serializable = {k: v for k, v in vt_info.items() if not isinstance(v, Decimal)}

    if args.claim_json is not None:
        claim = json.loads(args.claim_json.read_text(encoding="utf-8"))
        audit_res = audit_claim(claim, vt_info)
        out = {
            "agent": "p6_w22",
            "mode": "claim_audit",
            "claim_file": str(args.claim_json),
            "vartheta_exact": vt_serializable,
            "audit": audit_res,
            "runtime_seconds": round(time.perf_counter() - t0, 4),
        }
        text = json.dumps(out, indent=2)
        if args.json_out:
            args.json_out.write_text(text + "\n", encoding="utf-8")
        print(text)
        return 0 if audit_res["compatible"] else 2

    # Full self-audit mode
    c7_res = verify_all_c7_witnesses()
    c5_res = c5_controls()
    g27_exact_rank = verify_haemers_g27_exact_rank()

    continuous_controls: dict[str, Any] = {
        "g27_exact_rational_haemers_rank": g27_exact_rank,
        "g27_positive_control_ok": g27_exact_rank == 7,
    }
    if not args.no_sdp:
        A5 = build_cycle(5)
        A7 = build_cycle(7)
        A7c = build_complement(A7)
        G27 = build_g27()
        s5 = lovasz_vartheta_sdp(A5)
        s7 = lovasz_vartheta_sdp(A7)
        s7c = lovasz_vartheta_sdp(A7c)
        s27 = lovasz_vartheta_sdp(G27)
        continuous_controls["lovasz_sdp_clarabel"] = {
            "C5": s5,
            "C7": s7,
            "Cbar7": s7c,
            "G27": s27,
            "C5_err": abs(s5["value"] - math.sqrt(5.0)),
            "C7_err": abs(s7["value"] - vt_info["vartheta_C7_float"]),
            "Cbar7_err": abs(s7c["value"] - vt_info["vartheta_Cbar7_float"]),
            "G27_err": abs(s27["value"] - 9.0),
            "C7_x_Cbar7_prod": s7["value"] * s7c["value"],
            "all_ok": (
                abs(s5["value"] - math.sqrt(5.0)) < 1e-7
                and abs(s7["value"] - vt_info["vartheta_C7_float"]) < 1e-7
                and abs(s7c["value"] - vt_info["vartheta_Cbar7_float"]) < 1e-7
                and abs(s27["value"] - 9.0) < 1e-7
                and s7["min_eig"] >= -1e-8
                and s7["max_edge_err"] < 1e-7
                and g27_exact_rank == 7
                and g27_exact_rank < s27["value"] - 1.0
            ),
        }

    mutant_res = run_adversarial_mutant_suite(vt_info)
    vc_gaps = inspect_verify_candidate_v7_gaps()

    # Exact ratio summary table for d=4..7
    summary_table = []
    for wid in ("d4_M108_staged", "d5_M367_staged", "d6_M1109_staged", "d6_M1118_repo_e3", "d7_M3670_staged", "d7_M3686_staged"):
        w = c7_res["witnesses"][wid]
        d = w["d"]
        summary_table.append({
            "id": wid,
            "d": d,
            "M": w["size"],
            "tier": w["tier"],
            "M_pow_1_d": w["rate_M_pow_1_d"][:18],
            "floor_vartheta_pow_d": vt_info["floor_vartheta_pow_d"][d],
            "dual_verified_zero_conflicts": w["ok"],
            "y_max_exact": w["method_a"]["y_max"],
            "b0_leakage_frac_dft_num": round(w["b0_dft_numerical"]["b0_leakage_fraction"], 10),
            "in_B0_zero_face_num": w["b0_dft_numerical"]["in_B0_zero_face_num"],
            "sha256_prefix": w["sha256"][:16],
        })

    overall_ok = (
        c7_res["all_ok"]
        and c5_res["all_ok"]
        and continuous_controls["g27_positive_control_ok"]
        and (args.no_sdp or continuous_controls["lovasz_sdp_clarabel"]["all_ok"])
        and mutant_res["all_passed"]
    )

    out = {
        "agent": "p6_w22",
        "pod": "pod6_redteam",
        "status": "computer-assisted (exact arithmetic)",
        "precision_note": (
            "Witness independence, duplicate checks, cube-packing y<=1, C_5^1..4, "
            "G_27 Haemers rank=7, and claim compatibility inequalities use exact integer/"
            "Fraction arithmetic. Lovasz theta SDP (CLARABEL) and B_0 DFT leakage are float64 numerical."
        ),
        "overall_ok": overall_ok,
        "runtime_seconds": round(time.perf_counter() - t0, 4),
        "vartheta_exact": vt_serializable,
        "lean_certified_lower": THETA_LOWER_LEAN_STR,
        "c23_audited_lower_note": THETA_LOWER_C23_STR,
        "staged_floors_c7": STAGED_FLOORS_C7,
        "strict_repo_floors_c7": STRICT_FLOORS_C7,
        "summary_d4_to_d7": summary_table,
        "c7_witness_verification": c7_res,
        "c5_controls": c5_res,
        "continuous_controls": continuous_controls,
        "adversarial_mutant_suite": mutant_res,
        "verify_candidate_v7_gap_audit": vc_gaps,
    }
    text = json.dumps(out, indent=2)
    out_path = args.json_out if args.json_out is not None else (SCRIPT_DIR / "output.json")
    out_path.write_text(text + "\n", encoding="utf-8")
    print(json.dumps({
        "overall_ok": overall_ok,
        "runtime_seconds": out["runtime_seconds"],
        "c7_all_ok": c7_res["all_ok"],
        "c5_all_ok": c5_res["all_ok"],
        "g27_exact_rank": g27_exact_rank,
        "sdp_all_ok": None if args.no_sdp else continuous_controls["lovasz_sdp_clarabel"]["all_ok"],
        "mutant_suite_passed": f"{mutant_res['passed_cases']}/{mutant_res['total_cases']}",
        "verifier_mutation_tests": mutant_res["verifier_mutation_tests"],
        "summary_d4_to_d7": summary_table,
        "json_out": str(out_path),
    }, indent=2))
    return 0 if overall_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
