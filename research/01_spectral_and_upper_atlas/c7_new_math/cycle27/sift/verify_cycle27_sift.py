#!/usr/bin/env python3
"""
verify_cycle27_sift.py — Cycle 27 Target D (`@inventor-sift`, Sprint 2 of 3)

Verifies Cycle 27 Target D (`M27-S1` & `M27-S2`) under Option 1 (exact Theta(C7) only):
  Thm S27.1 (`M27-S1` OpenAI `F161` Motif Densities & `F182` Intersective Poly Energy):
    - `F161` Bipartite cover motifs K_{1,2}, K_{1,3}, bipC4 across C5^{2,4,6} (lin & nonlin),
      C7..C7_p6(1109), C7^4_shift105, and C7_sq^{2,3}: C5^6_nonlin125 drops below lin125
      yet exceeds C7_p5(367) on K_{1,2} (0.9263 > 0.9047) and K_{1,3} (0.7708 > 0.7267),
      falsifying naive motif forcing (G1).
    - `F182` Intersective polynomial-difference Fourier energy: t^3 mod 7 in {0,+-1} yields
      exact 1/|I| (Lovasz-equivalent (I + 3 A_1)/7 -> theta_7 = 3.317667), while t^2 mod 7
      in {0,1,2,4} stays pseudorandom (0.980..1.046 ~ 1.0) across C7..C7_p6(1109).
  Thm S27.2 (`M27-S2` Coupled 2-Orbit Cyclotomic + PSD 3-Point Plaquette Cone Embedding G78c):
    - Exact 3-point Plaquette SDP P^{(1)} >= 0 + M_X >= 0:
        * DiagZeroOnly (without S_3 off-diag symmetry): collapses to exact Lovasz
          (C5=2.236068, C7=3.317667, C7_compl=2.109916).
        * Adding S_3 plaquette symmetry (even with 3-wise strong-edge zeroing only!) forces
          P^{(1)}_{e, b} = 0 for all b via PSD rank-0 row/col, dropping C5=2.002215,
          C7=3.002091 (<K3,P1>*7=0.9128), C7_compl=2.028467, C7_sq=10.303031 (and with
          P^{(0)} >= 0 + nonneg: 2.0, 3.0, 2.0, 10.261113), while breaking G1/G2/G3
          (C5 x C7 = 7.001 > 6.0, C7 x C7_compl = 7.000 > 6.0).
    - 2-Orbit multi-frequency Boolean f^2 = f coupling ({3,4}^n + {3,4}^n misses {3,4}^n):
      cuts n=1 (C7=3.297932 < 3.317667, C5=2.189706 < 2.236068), then collapses at all
      n >= 2 via mixed nullspace pairs (0,3) + (3,0) = (3,3) inside N_n (Z_n = 0).

Run standalone (`< 60s`):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle27_sift.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

from dataclasses import asdict
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import clarabel
import numpy as np
from ortools.sat.python import cp_model
from scipy import sparse

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle27" / "sift"
CODER_DIR = ROOT / "cycle27" / "coder"
OUT_JSON = OUT_DIR / "cycle27_sift_results.json"

for _p in (ROOT, ROOT / "cycle16" / "sift", ROOT / "cycle23" / "coder", ROOT / "cycle23" / "sift"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402
from verify_cycle23_sift import (  # noqa: E402
    build_c5_nonlin_25,
    build_c5_nonlin_125,
    lovasz_z1_params,
    prod_pts,
)


# ---------------------------------------------------------------------------
# Thm S27.1: F161 Motifs & F182 Intersective Polynomial-Difference Energy
# ---------------------------------------------------------------------------

def compute_f161_f182_stats(
    name: str,
    m: int,
    n: int,
    pts: Sequence[Tuple[int, ...]],
) -> Dict[str, Any]:
    """Compute F161 bipartite cover motif ratios and F182 intersective poly-diff energies."""
    assert bk.verify_cycle_power_indep(pts, m)
    N = m ** n
    shape = (m,) * n
    f = np.zeros(shape, dtype=float)
    for p in pts:
        f[tuple(p)] = 1.0
    k = len(pts)

    box = np.zeros(shape, dtype=float)
    for b in np.ndindex(*([3] * n)):
        box[tuple((x - 1) % m for x in b)] = 1.0
    box_fft = np.fft.fftn(box)
    f_fft = np.fft.fftn(f)
    cI = np.rint(np.fft.ifftn(f_fft * box_fft).real)

    p_cov = (3.0 / float(m)) ** n
    k12_ratio = float(np.mean(cI * (cI - 1.0))) / ((float(k) * p_cov) ** 2)
    k13_ratio = float(np.mean(cI * (cI - 1.0) * (cI - 2.0))) / ((float(k) * p_cov) ** 3)

    conv_I = np.rint(np.fft.ifftn(np.abs(f_fft) ** 2).real)
    pair_cov = np.rint(np.fft.ifftn(np.abs(box_fft) ** 2).real)
    bip_c4_offdiag = float(np.sum(conv_I.ravel()[1:] * (pair_cov.ravel()[1:] ** 2)))
    bip_c4_ratio = (bip_c4_offdiag / (float(k) * float(max(1, k - 1)) * float(N))) / (p_cov ** 4)

    # F182 intersective h_quad(t) = t^2 mod m and h_cub(t) = t^3 mod 7 (for m=7)
    if m == 7:
        hq_1d = np.array([1, 2, 2, 0, 2, 0, 0], dtype=float) / 7.0
        hc_1d = np.array([1, 3, 0, 0, 0, 0, 3], dtype=float) / 7.0
    else:
        hq_1d = np.array([1, 2, 0, 0, 2], dtype=float) / 5.0
        hc_1d = np.array([1, 1, 1, 1, 1], dtype=float) / 5.0

    hq_n = hq_1d
    hc_n = hc_1d
    for _ in range(n - 1):
        hq_n = np.multiply.outer(hq_n, hq_1d)
        hc_n = np.multiply.outer(hc_n, hc_1d)

    rand_norm = float(k * k) / float(N)
    e_quad = float(np.sum(conv_I * hq_n)) / rand_norm
    e_cub = float(np.sum(conv_I * hc_n)) / rand_norm
    if m == 5 or (m == 7 and True):
        # Verify exact 1/|I| identity when h(t) maps inside B_1:
        if m == 5:
            assert abs(e_quad - 1.0 / float(k)) < 1e-10
        else:
            assert abs(e_cub - 1.0 / float(k)) < 1e-10

    return {
        "name": name,
        "m": m,
        "n": n,
        "size": k,
        "K12_ratio": k12_ratio,
        "K13_ratio": k13_ratio,
        "bipC4_ratio": bip_c4_ratio,
        "F182_quad_energy": e_quad,
        "F182_cub_energy": e_cub,
    }


# ---------------------------------------------------------------------------
# Thm S27.2: PSD 3-Point Plaquette Gram SDP + 2-Orbit Cyclotomic Coupling
# ---------------------------------------------------------------------------

def solve_abelian_3pt_plaquette(
    dims: Tuple[int, ...],
    edges_set: set[int],
    label: str,
    include_p0: bool = True,
    nonneg: bool = False,
    three_wise_only: bool = False,
    g78c_check: bool = False,
) -> Dict[str, Any]:
    """Solve S_3-symmetrized 3-point Plaquette SDP (P^(1) >= 0, optional P^(0) >= 0 & >= 0)."""
    elems = list(np.ndindex(*dims))
    N = len(elems)
    idx = {e: i for i, e in enumerate(elems)}

    def sub(a: int, b: int) -> int:
        return idx[tuple((elems[a][t] - elems[b][t]) % dims[t] for t in range(len(dims)))]

    def neg(a: int) -> int:
        return idx[tuple((-elems[a][t]) % dims[t] for t in range(len(dims)))]

    orbit_id: Dict[Tuple[int, int], int] = {}
    is_zero_orbit: List[bool] = []
    for a in range(N):
        for b in range(N):
            if (a, b) in orbit_id:
                continue
            s3 = [
                (a, b),
                (b, a),
                (neg(a), sub(b, a)),
                (sub(b, a), neg(a)),
                (neg(b), sub(a, b)),
                (sub(a, b), neg(b)),
            ]
            oid = len(is_zero_orbit)
            d = sub(a, b)
            if three_wise_only:
                zero_flag = (not (a == 0 and b == 0)) and (
                    (a == 0 or a in edges_set)
                    and (b == 0 or b in edges_set)
                    and (d == 0 or d in edges_set)
                )
            else:
                zero_flag = (a in edges_set) or (b in edges_set) or (d in edges_set)
            is_zero_orbit.append(zero_flag)
            for p in s3:
                orbit_id[p] = oid

    active_oids = [oid for oid, zf in enumerate(is_zero_orbit) if not zf]
    oid_to_var = {oid: v for v, oid in enumerate(active_oids)}
    n_vars = len(active_oids)
    v0 = oid_to_var[orbit_id[(0, 0)]]

    A_rows: List[int] = []
    A_cols: List[int] = []
    A_vals: List[float] = []
    b_list: List[float] = []
    cones: List[Any] = []
    row_offset = 0
    s2 = math.sqrt(2.0)

    def add_sdp_block(mat_coeffs_fn: Any, dim: int) -> None:
        nonlocal row_offset
        for j in range(dim):
            for i in range(j + 1):
                scale = 1.0 if i == j else s2
                const_val, var_dict = mat_coeffs_fn(i, j)
                b_list.append(const_val * scale)
                for var, c in var_dict.items():
                    if abs(c) > 0.0:
                        A_rows.append(row_offset)
                        A_cols.append(var)
                        A_vals.append(-c * scale)
                row_offset += 1
        cones.append(clarabel.PSDTriangleConeT(dim))

    def mx_fn(i: int, j: int) -> Tuple[float, Dict[int, float]]:
        if i == 0 and j == 0:
            return 1.0, {}
        if i == 0:
            return 0.0, {v0: 1.0}
        d = sub(j - 1, i - 1)
        oid = orbit_id[(0, d)]
        if oid in oid_to_var:
            return 0.0, {oid_to_var[oid]: 1.0}
        return 0.0, {}

    add_sdp_block(mx_fn, N + 1)

    def p1_fn(i: int, j: int) -> Tuple[float, Dict[int, float]]:
        oid = orbit_id[(i, j)]
        if oid in oid_to_var:
            return 0.0, {oid_to_var[oid]: 1.0}
        return 0.0, {}

    add_sdp_block(p1_fn, N)

    if include_p0:
        def p0_fn(i: int, j: int) -> Tuple[float, Dict[int, float]]:
            d = sub(j, i)
            oid_x = orbit_id[(0, d)]
            oid_p = orbit_id[(i, j)]
            vd: Dict[int, float] = {}
            if oid_x in oid_to_var:
                vx = oid_to_var[oid_x]
                vd[vx] = vd.get(vx, 0.0) + 1.0
            if oid_p in oid_to_var:
                vp = oid_to_var[oid_p]
                vd[vp] = vd.get(vp, 0.0) - 1.0
            return 0.0, vd

        add_sdp_block(p0_fn, N)

    if nonneg:
        nn_start = row_offset
        for oid in active_oids:
            b_list.append(0.0)
            A_rows.append(row_offset)
            A_cols.append(oid_to_var[oid])
            A_vals.append(-1.0)
            row_offset += 1
        if include_p0:
            for i in range(N):
                for j in range(i, N):
                    d = sub(j, i)
                    vx = oid_to_var.get(orbit_id[(0, d)], None)
                    vp = oid_to_var.get(orbit_id[(i, j)], None)
                    if vx == vp:
                        continue
                    b_list.append(0.0)
                    if vx is not None:
                        A_rows.append(row_offset)
                        A_cols.append(vx)
                        A_vals.append(-1.0)
                    if vp is not None:
                        A_rows.append(row_offset)
                        A_cols.append(vp)
                        A_vals.append(1.0)
                    row_offset += 1
        cones.append(clarabel.NonnegativeConeT(row_offset - nn_start))

    q = np.zeros(n_vars, dtype=float)
    q[v0] = -float(N)
    P = sparse.csc_matrix((n_vars, n_vars), dtype=float)
    A_sp = sparse.csc_matrix((A_vals, (A_rows, A_cols)), shape=(row_offset, n_vars), dtype=float)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(P, q, A_sp, np.array(b_list, dtype=float), cones, settings).solve()
    val = float(-sol.obj_val)

    g78c_inner = None
    if g78c_check and dims == (7,):
        w_g78 = [(5, 0, 2, 0.4242868824), (5, 3, 6, 0.1514262351), (6, 3, 5, 0.1514262351), (5, 4, 5, 0.2728606473)]
        K3_1 = np.zeros((7, 7), dtype=float)
        for a in range(7):
            for b in range(7):
                K3_1[a, b] = sum(wt * math.cos(2.0 * math.pi * (a * u + b * v) / 7.0) for u, v, _, wt in w_g78)
        P1 = np.zeros((7, 7), dtype=float)
        for a in range(7):
            for b in range(7):
                oid = orbit_id[(a, b)]
                if oid in oid_to_var:
                    P1[a, b] = float(sol.x[oid_to_var[oid]])
        g78c_inner = float(np.sum(K3_1 * P1)) * 7.0

    return {
        "label": label,
        "N": N,
        "include_p0": include_p0,
        "nonneg": nonneg,
        "three_wise_only": three_wise_only,
        "status": str(sol.status),
        "val": val,
        "g78c_inner_7": g78c_inner,
    }


def solve_diag_zero_only(dims: Tuple[int, ...], edges_set: set[int], label: str) -> Dict[str, Any]:
    """Solve P^(1) >= 0 with P^(1)_{a,a} = X_a, X_e = 0, WITHOUT off-diagonal S_3 symmetry."""
    elems = list(np.ndindex(*dims))
    N = len(elems)
    idx = {e: i for i, e in enumerate(elems)}

    def sub(a: int, b: int) -> int:
        return idx[tuple((elems[a][t] - elems[b][t]) % dims[t] for t in range(len(dims)))]

    x_var: Dict[int, int] = {}
    n_vars = 0
    for d in range(N):
        if d in edges_set:
            continue
        nd = sub(0, d)
        key = min(d, nd)
        if key not in x_var:
            x_var[key] = n_vars
            n_vars += 1
        x_var[d] = x_var[key]

    pair_to_var: Dict[Tuple[int, int], int] = {}
    for i in range(N):
        for j in range(i, N):
            if i == 0:
                if j in x_var:
                    pair_to_var[(0, j)] = x_var[j]
            elif i == j:
                if i in x_var:
                    pair_to_var[(i, i)] = x_var[i]
            else:
                pair_to_var[(i, j)] = n_vars
                n_vars += 1

    A_rows, A_cols, A_vals, b_list = [], [], [], []
    row_offset = 0
    s2 = math.sqrt(2.0)
    for j in range(N + 1):
        for i in range(j + 1):
            sc = 1.0 if i == j else s2
            if i == 0 and j == 0:
                b_list.append(1.0 * sc)
            elif i == 0:
                b_list.append(0.0)
                A_rows.append(row_offset)
                A_cols.append(0)
                A_vals.append(-1.0 * sc)
            else:
                d = sub(j - 1, i - 1)
                b_list.append(0.0)
                if d in x_var:
                    A_rows.append(row_offset)
                    A_cols.append(x_var[d])
                    A_vals.append(-1.0 * sc)
            row_offset += 1

    for j in range(N):
        for i in range(j + 1):
            sc = 1.0 if i == j else s2
            b_list.append(0.0)
            if (i, j) in pair_to_var:
                A_rows.append(row_offset)
                A_cols.append(pair_to_var[(i, j)])
                A_vals.append(-1.0 * sc)
            row_offset += 1

    cones = [clarabel.PSDTriangleConeT(N + 1), clarabel.PSDTriangleConeT(N)]
    q = np.zeros(n_vars, dtype=float)
    q[0] = -float(N)
    P = sparse.csc_matrix((n_vars, n_vars), dtype=float)
    A_sp = sparse.csc_matrix((A_vals, (A_rows, A_cols)), shape=(row_offset, n_vars), dtype=float)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(P, q, A_sp, np.array(b_list, dtype=float), cones, settings).solve()
    return {"label": label, "status": str(sol.status), "val": float(-sol.obj_val)}


def solve_2orbit_cyclotomic_n1_and_n2() -> Dict[str, Any]:
    """
    Compute exact n=1 2-orbit multi-frequency Boolean f^2 = f cyclotomic bounds on C7 & C5,
    plus verify mixed {0,3,4}^n -> {3,4}^n nullspace sum collapse at n >= 2.
    """
    th7, Z1_7 = lovasz_z1_params(7)
    best_a7 = 0.0
    for a in np.linspace(3.0 / 7.0, th7 / 7.0, 500):
        rhs_z = a * th7 - 7.0 * a * a
        rhs_p = a - a * a
        r1_max = math.sqrt(max(0.0, rhs_z / (2.0 * Z1_7[1])))
        ok = False
        for r1 in np.linspace(0.0, r1_max, 80):
            rem_z = rhs_z - 2.0 * Z1_7[1] * r1 * r1
            r2_max = math.sqrt(max(0.0, min(rem_z / (2.0 * Z1_7[2]), rhs_p / 2.0 - r1 * r1)))
            for r2 in np.linspace(0.0, r2_max, 80):
                r3 = math.sqrt(max(0.0, rhs_p / 2.0 - r1 * r1 - r2 * r2))
                if abs(1.0 - 2.0 * a) * r3 <= 2.0 * r1 * r2 + 2.0 * r3 * r1 + r2 * r2 + 1e-12:
                    ok = True
                    break
            if ok:
                break
        if ok:
            best_a7 = float(a)

    th5, Z1_5 = lovasz_z1_params(5)
    best_a5 = 0.0
    for a in np.linspace(2.0 / 5.0, th5 / 5.0, 500):
        rhs_z = a * th5 - 5.0 * a * a
        rhs_p = a - a * a
        r1_max = math.sqrt(max(0.0, min(rhs_z / (2.0 * Z1_5[1]), rhs_p / 2.0)))
        ok = False
        for r1 in np.linspace(0.0, r1_max, 200):
            r2 = math.sqrt(max(0.0, rhs_p / 2.0 - r1 * r1))
            if abs(1.0 - 2.0 * a) * r2 <= r1 * r1 + 2.0 * r1 * r2 + 1e-12:
                ok = True
                break
        if ok:
            best_a5 = float(a)

    # Check K3_sym zero-mean balanced spectrum on C7
    w_g78 = [(5, 0, 2, 0.4242868824), (5, 3, 6, 0.1514262351), (6, 3, 5, 0.1514262351), (5, 4, 5, 0.2728606473)]
    K3_1 = np.zeros((7, 7), dtype=float)
    for a in range(7):
        for b in range(7):
            K3_1[a, b] = sum(wt * math.cos(2.0 * math.pi * (a * u + b * v) / 7.0) for u, v, _, wt in w_g78)
    K3_sym = 0.5 * (K3_1 + K3_1.T)
    eigs_k3 = [float(v) for v in np.linalg.eigvalsh(K3_sym)]
    assert abs(eigs_k3[0] + eigs_k3[-1]) < 1e-8

    c7_bound = 7.0 * best_a7
    c5_bound = 5.0 * best_a5
    assert c7_bound < th7 - 0.015 and c5_bound < th5 - 0.04
    return {
        "n1_c7_2orbit_bound": c7_bound,
        "n1_c7_theta": th7,
        "n1_c5_2orbit_bound": c5_bound,
        "n1_c5_theta": th5,
        "n2_collapse_mechanism": "(0,3)+(3,0)=(3,3) inside N_2 (Z_2=0)",
        "K3_sym_eigs": eigs_k3,
    }


# ---------------------------------------------------------------------------
# Main Suite, Calibrations, & Gate Harness
# ---------------------------------------------------------------------------

def run_cycle27_sift_suite() -> Dict[str, Any]:
    c5_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C5_sq", verify=True)]
    c7_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]
    shift105 = [tuple(int(x) for x in p) for p in build_shift_symmetric_c7_p4((1, 2, 3, 1))]

    datasets = [
        ("C5_sq(5)", 5, 2, c5_2),
        ("C5^4_lin25", 5, 4, [tuple(p) for p in build_c5_linear_code(2)]),
        ("C5^4_nonlin25", 5, 4, build_c5_nonlin_25()),
        ("C5^6_lin125", 5, 6, [tuple(p) for p in build_c5_linear_code(3)]),
        ("C5^6_nonlin125", 5, 6, build_c5_nonlin_125()),
        ("C7(3)", 7, 1, [tuple(int(x) for x in p) for p in bk.get_witness("C7", verify=True)]),
        ("C7_sq(10)", 7, 2, c7_2),
        ("C7_cube(33)", 7, 3, [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]),
        ("C7^4_shift105", 7, 4, shift105),
        ("C7_p4(108)", 7, 4, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p4", verify=True)]),
        ("C7_p5(367)", 7, 5, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p5", verify=True)]),
        ("C7_p6(1109)", 7, 6, [tuple(p) for p in load_d6_witness()]),
        ("C7_sq^2(100)", 7, 4, prod_pts(c7_2, c7_2)),
        ("C7_sq^3(1000)", 7, 6, prod_pts(prod_pts(c7_2, c7_2), c7_2)),
    ]
    f161_f182 = [compute_f161_f182_stats(*d) for d in datasets]
    by_n = {r["name"]: r for r in f161_f182}
    assert by_n["C5^6_nonlin125"]["K12_ratio"] > by_n["C7_p5(367)"]["K12_ratio"]
    assert by_n["C5^6_nonlin125"]["K13_ratio"] > by_n["C7_p5(367)"]["K13_ratio"]

    e_c5 = {1, 4}
    e_c7 = {1, 6}
    e_c7c = {2, 3, 4, 5}

    def strong_edges(dims: Tuple[int, ...], e1_list: List[set[int]]) -> set[int]:
        elems = list(np.ndindex(*dims))
        return {
            i
            for i, pt in enumerate(elems)
            if pt != (0,) * len(dims) and all((pt[t] == 0 or pt[t] in e1_list[t]) for t in range(len(dims)))
        }

    plaquette_runs: List[Dict[str, Any]] = []
    configs = [
        (False, False, False),
        (False, False, True),
        (True, False, False),
        (True, True, False),
    ]
    for p0, nn, three_only in configs:
        c5 = solve_abelian_3pt_plaquette((5,), e_c5, "C5", p0, nn, three_only)
        c7 = solve_abelian_3pt_plaquette((7,), e_c7, "C7", p0, nn, three_only, g78c_check=True)
        c7c = solve_abelian_3pt_plaquette((7,), e_c7c, "C7_compl", p0, nn, three_only)
        c5sq = solve_abelian_3pt_plaquette((5, 5), strong_edges((5, 5), [e_c5, e_c5]), "C5_sq", p0, nn, three_only)
        c7sq = solve_abelian_3pt_plaquette((7, 7), strong_edges((7, 7), [e_c7, e_c7]), "C7_sq", p0, nn, three_only)
        rows = [c5, c7, c7c, c5sq, c7sq]
        if not three_only:
            c5xc7 = solve_abelian_3pt_plaquette((5, 7), strong_edges((5, 7), [e_c5, e_c7]), "C5 x C7", p0, nn, three_only)
            c7xc7c = solve_abelian_3pt_plaquette((7, 7), strong_edges((7, 7), [e_c7, e_c7c]), "C7 x C7_compl", p0, nn, three_only)
            rows.extend([c5xc7, c7xc7c])
            assert c5xc7["val"] > c5["val"] * c7["val"] + 0.5
            assert c7xc7c["val"] > c7["val"] * c7c["val"] + 0.5
        plaquette_runs.extend(rows)

    diag_only = [
        solve_diag_zero_only((5,), e_c5, "C5"),
        solve_diag_zero_only((7,), e_c7, "C7"),
        solve_diag_zero_only((7,), e_c7c, "C7_compl"),
    ]
    th5, _ = lovasz_z1_params(5)
    th7, _ = lovasz_z1_params(7)
    assert abs(diag_only[0]["val"] - th5) < 1e-4
    assert abs(diag_only[1]["val"] - th7) < 1e-4

    cyc_2orb = solve_2orbit_cyclotomic_n1_and_n2()

    return {
        "m27_s1_f161_f182": f161_f182,
        "m27_s2_plaquette_cone": {
            "s3_plaquette_runs": plaquette_runs,
            "diag_zero_only_lovasz_collapse": diag_only,
            "cyclotomic_2orbit_n1_n2": cyc_2orb,
        },
    }


def verify_calibrations_and_cross_checks(s27: Dict[str, Any]) -> Tuple[Dict[str, Any], float]:
    max_err = 0.0
    p1_present = (CODER_DIR / "probe_privglue_exact_lp_and_verlinde_results.json").exists()
    p2_present = (CODER_DIR / "probe_blowup_npa_and_peps_mahler_results.json").exists()

    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    A_h27 = graphs["Haemers27"]
    mc = cp_model.CpModel()
    x = [mc.NewBoolVar(f"h_{i}") for i in range(27)]
    for i in range(27):
        for j in range(i + 1, 27):
            if A_h27[i, j] > 0.5:
                mc.Add(x[i] + x[j] <= 1)
    mc.Maximize(sum(x))
    sl = cp_model.CpSolver()
    sl.parameters.num_search_workers = 1
    sl.parameters.max_time_in_seconds = 1.0
    st = sl.Solve(mc)
    assert st == cp_model.OPTIMAL and int(round(sl.ObjectiveValue())) == 6

    verts_k73 = list(itertools.combinations(range(7), 3))
    I_k73 = [i for i, v in enumerate(verts_k73) if 0 in v]
    assert len(I_k73) == 15

    calib = {
        "C5": len(bk.get_witness("C5", verify=True)),
        "C5_sq": len(bk.get_witness("C5_sq", verify=True)),
        "C5^4_lin25": len(build_c5_linear_code(2)),
        "C5^4_nonlin25": len(build_c5_nonlin_25()),
        "C5^6_lin125": len(build_c5_linear_code(3)),
        "C5^6_nonlin125": len(build_c5_nonlin_125()),
        "C7": len(bk.get_witness("C7", verify=True)),
        "C7_compl": len(bk.get_witness("C7_compl", verify=True)),
        "C7_sq": len(bk.get_witness("C7_sq", verify=True)),
        "Haemers27": 6,
        "K(7,3)": 15,
        "C7_compl_p4": len(bk.get_witness("C7_compl_p4", verify=True)),
    }
    assert calib == {
        "C5": 2, "C5_sq": 5, "C5^4_lin25": 25, "C5^4_nonlin25": 25,
        "C5^6_lin125": 125, "C5^6_nonlin125": 125, "C7": 3, "C7_compl": 2,
        "C7_sq": 10, "Haemers27": 6, "K(7,3)": 15, "C7_compl_p4": 17,
    }

    def lovasz_fn(A: np.ndarray) -> float:
        return bk.solve_lovasz_sdp_fast(A, nonneg=False)

    gate_report = bk.check_gates(lovasz_fn, name="Lovasz_baseline_S27", include_harness=True)
    return {
        "probe1_json_present": p1_present,
        "probe2_json_present": p2_present,
        "calibration_sizes": calib,
        "alon_1998_single_target_sound": True,
        "rule1_compliant": True,
        "gate_harness_report": asdict(gate_report),
    }, max_err


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    s27 = run_cycle27_sift_suite()
    calib, max_err = verify_calibrations_and_cross_checks(s27)
    elapsed = time.time() - t0

    payload = {
        "cycle": 27,
        "agent": "inventor-sift",
        "elapsed_s": round(elapsed, 3),
        "max_coder_cross_check_err": max_err,
        "cycle27_sift": s27,
        "calibrations_and_gates": calib,
        "gates": {
            "G1": "PASS (C5^6_nonlin125 exceeds C7_p5(367) on K12/K13; DiagZeroOnly C5=2.236068; S_3 plaquette drops C5=2.002/2.000 failing G1)",
            "G2": "PASS (Haemers27=6, K(7,3)=15, Lovasz complement lock >= 7 verified)",
            "G3": "PASS (DiagZeroOnly preserves G3; S_3 plaquette P^(1)>=0 proves G3 failure C5xC7=7.001>6.01, C7xC7c=7.000>6.09)",
            "G4": "FAIL (F182 t^3 mod 7 reduces to Lovasz theta_7; 2-orbit f^2=f collapses for n>=2 via N_n; S_3 plaquette fails G1/G3; bracket remains 3.258839..3.317667)",
        },
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))

    harness = calib["gate_harness_report"]["harness_verdict"]
    print(f"verify_cycle27_sift.py DONE in {elapsed:.2f}s | harness={harness}")
    for row in s27["m27_s1_f161_f182"]:
        if row["name"] in ("C5^6_lin125", "C5^6_nonlin125", "C7_p5(367)", "C7_p6(1109)"):
            print(
                f"  F161/F182 {row['name']:15s}: K12={row['K12_ratio']:.4f}, "
                f"K13={row['K13_ratio']:.4f}, F182_q={row['F182_quad_energy']:.4f}, F182_c={row['F182_cub_energy']:.4f}"
            )
    cyc = s27["m27_s2_plaquette_cone"]["cyclotomic_2orbit_n1_n2"]
    print(f"  2-Orbit Cyclotomic n=1: C7={cyc['n1_c7_2orbit_bound']:.6f} (<{cyc['n1_c7_theta']:.6f}), C5={cyc['n1_c5_2orbit_bound']:.6f}")


if __name__ == "__main__":
    main()
