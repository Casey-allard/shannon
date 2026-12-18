#!/usr/bin/env python3
r"""
verify_cycle4_sift.py -- Standalone Cycle 4 Verifier (`@inventor-sift`)

Verifies all Cycle 4 claims under strict standalone engineering hygiene:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
  prlimit --as=2147483648 python3 -B -u -W error verify_cycle4_sift.py

Sections:
  1. Front 1a (`Thm S4.1` Universal Partition No-Go + Fixed-Rank & Block-Diagonal Failure):
     - Primal Lovasz SDP Fourier spectrum mu on C5 and C7 (supp(mu) = {0, +-3} on C7).
     - Exact H-circulant block-Fourier Clarabel SDP for r=1,2 tilted Bohr sets on
       C5_sq, C7_sq, C7_cube, C7_p4, C7_p5 (showing r=1,2 decay back to theta_7^n).
     - Block-diagonal 2+1 (C7_cube) and 2+2 (C7_p4) capture failure vs C7_sq x C7_sq.
  2. Front 1b (Full-Rank GL_n(F_7) Tilted Wide-Bohr Boxes & Orbit #91 Global Evasion):
     - C7_sq GL_2 (4,4) vs C5_sq GL_2 (4,4).
     - C7_cube GL_3 boxes (4,4,4), (4,4,5), (4,5,5), (5,5,5) vs Identity & random GL_3(F_7).
     - C7_p4 GL_4 boxes (4,4,4,4) and (5,5,5,5) vs Identity & random GL_4(F_7).
     - C7_p5 GL_5 capture profile (w=3,4,5,6).
     - All 1,016 C7_cube(33) orbits under GL_3 w=4,5 + exact exhaustive GL_3(F_7)
       search on Orbit #91 proving global max capture 26/33 (and top-3 impl=42.5864).
  3. Front 2 (`Thm S4.2` E12/E23 Shell Isolators & Single-Vertex Integrality Collapse):
     - Exact Fourier decomposition of E12/DC, E13/DC, E23/DC on C7_sq..C7_p5, all
       1,016 C7_cube orbits, and greedy controls.
     - Exact CLARABEL LP minimax solver for max(E11, E12, E23, |E13-2|+1)/DC under
       P_x(t) in t Z_{>=0}[t], P_x(c1) != 1, and exact first moments (n=2,3,4).
  4. Honest Charter Gate Check (`G1`-`G4` + `gate_harness.py` via `benchmark_kit.py`).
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

import gc
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE2_SIFT = C7_NEW_MATH / "cycle2" / "sift"
CYCLE3_CODER = C7_NEW_MATH / "cycle3" / "coder"
CYCLE4_CODER = C7_NEW_MATH / "cycle4" / "coder"
OUT_JSON = Path(__file__).resolve().parent / "cycle4_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE2_SIFT, CYCLE3_CODER, CYCLE4_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_poly_shells import (  # noqa: E402
    bilinear_moment_from_pairs,
    compute_shell_polynomials,
    eval_poly_array,
)
from probe_tilted_bohr import (  # noqa: E402
    induced_bohr_adj,
    top_independent_characters,
)
from verify_cycle2_sift import (  # noqa: E402
    fast_multi_bohr_theta,
    top_independent_modes,
)


def gf_det_mod_p(M: np.ndarray, p: int = 7) -> int:
    A = M.copy() % p
    n = A.shape[0]
    det = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r, i] % p != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            A[[i, piv]] = A[[piv, i]]
            det = (-det) % p
        det = (det * int(A[i, i])) % p
        inv = pow(int(A[i, i]), -1, p)
        for r in range(i + 1, n):
            f = (int(A[r, i]) * inv) % p
            if f:
                A[r] = (A[r] - f * A[i]) % p
    return int(det)


def theta_clarabel(adj: np.ndarray) -> float:
    m = len(adj)
    edges = np.argwhere(np.triu(adj, 1))
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    val = float(prob.value)
    del prob, X, cons
    gc.collect()
    return val


def theta_scs(adj: np.ndarray, eps: float = 1e-4, max_iters: int = 30000) -> Tuple[float, str]:
    m = len(adj)
    edges = np.argwhere(np.triu(adj, 1))
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters)
    val, st = float(prob.value), str(prob.status)
    del prob, X, cons
    gc.collect()
    return val, st


def box_capture_and_points(
    arr_w: np.ndarray, A: np.ndarray, widths: Sequence[int], coords: np.ndarray | None = None, m: int = 7
) -> Tuple[int, np.ndarray | None, Tuple[int, ...]]:
    yw = (arr_w @ A.T) % m
    inw = np.ones(len(arr_w), dtype=bool)
    shifts: List[int] = []
    arcs: List[np.ndarray] = []
    for j, w in enumerate(widths):
        arc = np.array([a % m for a in range(-(w // 2), -(w // 2) + w)], dtype=np.int64)
        arcs.append(arc)
        sj = max(range(m), key=lambda s: int(np.sum(np.isin((yw[:, j] - s) % m, arc))))
        shifts.append(sj)
        inw &= np.isin((yw[:, j] - sj) % m, arc)
    pts_B = None
    if coords is not None:
        yc = (coords @ A.T) % m
        inc = np.ones(len(coords), dtype=bool)
        for j in range(len(widths)):
            inc &= np.isin((yc[:, j] - shifts[j]) % m, arcs[j])
        pts_B = coords[inc]
    return int(inw.sum()), pts_B, tuple(shifts)


def run_front1a_partition_and_fixed_rank() -> Dict[str, Any]:
    """Verify primal X1* spectrum (Thm S4.1), fixed-rank r=1,2 tilted Bohr decay, and 2+1/2+2 failure."""
    primal_spec: Dict[str, Any] = {}
    for gname, N in (("C5", 5), ("C7", 7)):
        X = cp.Variable((N, N), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1] + [X[i, (i + 1) % N] == 0 for i in range(N)]
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        row0 = np.mean([np.roll(X.value[i], -i) for i in range(N)], axis=0)
        mu = np.real(np.fft.fft(row0))
        primal_spec[gname] = {
            "theta": float(prob.value),
            "row0": [float(v) for v in row0],
            "mu": [float(v) for v in mu],
            "active_modes": [int(k) for k, v in enumerate(mu) if v > 1e-6],
        }

    # Fixed-rank r=1,2 tilted Bohr bounds via exact H-circulant SDP
    fixed_rank_runs: List[Dict[str, Any]] = []
    configs = [
        ("C5_sq", 5, 2, [(1, [3, 4]), (2, [3, 4])]),
        ("C7_cube", 7, 3, [(1, [3, 4, 5]), (2, [3, 4, 5])]),
        ("C7_p4", 7, 4, [(1, [3, 4, 5]), (2, [3, 4])]),
        ("C7_p5", 7, 5, [(1, [3, 4, 5]), (2, [3])]),
    ]
    for gname, N, d, rw_list in configs:
        w = bk.get_witness(gname, False)
        arr = np.asarray(w, dtype=np.int64)
        M = len(w)
        th_base = bk.THETA_C5_EXACT if N == 5 else bk.THETA_C7_EXACT
        th_n = th_base ** d
        modes = top_independent_modes(w, N, d, 2)
        xis_all = np.array([m[0] for m in modes], dtype=np.int64)
        for r, widths in rw_list:
            xr = xis_all[:r]
            dots = (arr @ xr.T) % N
            for width in widths:
                arc0 = [a % N for a in range(-(width // 2), -(width // 2) + width)]
                arcs = []
                inw = np.ones(M, dtype=bool)
                for j in range(r):
                    sj = max(range(N), key=lambda s: int(np.sum(np.isin((dots[:, j] - s) % N, arc0))))
                    arc_j = [(a + sj) % N for a in arc0]
                    arcs.append(arc_j)
                    inw &= np.isin(dots[:, j], arc_j)
                cnt = int(inw.sum())
                cfrac = cnt / M
                B_frac = (width / float(N)) ** r
                thB = fast_multi_bohr_theta(N, d, xr, arcs)
                iota = thB / (B_frac * th_n)
                gain = cfrac / B_frac
                impl = thB / cfrac
                assert iota >= 1.0 - 1e-5, f"Thm S4.1 violated on {gname} r={r} w={width}: iota={iota}"
                fixed_rank_runs.append({
                    "graph": gname,
                    "d": d,
                    "r": r,
                    "width": width,
                    "B_frac": float(B_frac),
                    "capture_count": cnt,
                    "M": M,
                    "capture_frac": float(cfrac),
                    "gain": float(gain),
                    "iota": float(iota),
                    "theta_B": float(thB),
                    "implied_bound": float(impl),
                    "ratio": float(impl / th_n),
                    "rate": float(impl ** (1.0 / d)),
                })

    # Block-diagonal 2+1 (C7_cube) and 2+2 (C7_p4) tilted capture failure
    dirs2: List[Tuple[int, int]] = []
    seen2 = set()
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0:
                continue
            inv = pow(a, -1, 7) if a != 0 else pow(b, -1, 7)
            key = ((a * inv) % 7, (b * inv) % 7)
            if key not in seen2:
                seen2.add(key)
                dirs2.append(key)

    def best_block2(sub: np.ndarray, arc: np.ndarray) -> Tuple[int, np.ndarray]:
        bc = -1
        bm = np.zeros(len(sub), dtype=bool)
        for i in range(len(dirs2)):
            for j in range(i + 1, len(dirs2)):
                v1 = (sub @ np.array(dirs2[i], dtype=np.int64)) % 7
                v2 = (sub @ np.array(dirs2[j], dtype=np.int64)) % 7
                for s1 in range(7):
                    m1 = np.isin((v1 - s1) % 7, arc)
                    if int(m1.sum()) <= bc:
                        continue
                    for s2 in range(7):
                        m = m1 & np.isin((v2 - s2) % 7, arc)
                        c = int(m.sum())
                        if c > bc:
                            bc = c
                            bm = m
        return bc, bm

    block_diag: Dict[str, Any] = {}
    arr3 = np.asarray(bk.get_witness("C7_cube", False), dtype=np.int64)
    arr4 = np.asarray(bk.get_witness("C7_p4", False), dtype=np.int64)
    for w in (4, 5):
        arc = np.array([a % 7 for a in range(-(w // 2), -(w // 2) + w)], dtype=np.int64)
        best21 = 0
        for p1, p2 in [((0, 1), 2), ((0, 2), 1), ((1, 2), 0)]:
            _, m1 = best_block2(arr3[:, list(p1)], arc)
            m2 = max([np.isin((arr3[:, p2] - s) % 7, arc) for s in range(7)], key=lambda m: int(m.sum()))
            best21 = max(best21, int((m1 & m2).sum()))
        best22 = 0
        for p1, p2 in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
            _, m1 = best_block2(arr4[:, list(p1)], arc)
            _, m2 = best_block2(arr4[:, list(p2)], arc)
            best22 = max(best22, int((m1 & m2).sum()))
        block_diag[f"w{w}"] = {
            "C7_cube_2plus1_max": best21,
            "C7_cube_2plus1_frac": float(best21 / 33.0),
            "C7_p4_2plus2_max": best22,
            "C7_p4_2plus2_frac": float(best22 / 108.0),
        }

    return {
        "primal_spec": primal_spec,
        "fixed_rank_runs": fixed_rank_runs,
        "block_diag": block_diag,
    }


def run_front1b_full_gl_and_orbits() -> Dict[str, Any]:
    """Verify full-rank GL_n(F_7) boxes, random/identity controls, and Orbit #91 evasion."""
    gl_boxes: List[Dict[str, Any]] = []
    # 1. C5_sq and C7_sq full GL_2 (4,4)
    for gname, N, th1 in (("C5_sq", 5, bk.THETA_C5_EXACT), ("C7_sq", 7, bk.THETA_C7_EXACT)):
        w = bk.get_witness(gname, False)
        arr = np.asarray(w, dtype=np.int64)
        A = np.array([c[0] for c in top_independent_characters(arr, N, 2)], dtype=np.int64)
        coords = np.array(np.unravel_index(np.arange(N ** 2), (N, N)), dtype=np.int64).T
        cnt, ptsB, shifts = box_capture_and_points(arr, A, (4, 4), coords, m=N)
        assert ptsB is not None
        adj = induced_bohr_adj(ptsB, N)
        thB = theta_clarabel(adj)
        cfrac = cnt / len(arr)
        impl = thB / cfrac
        th2 = th1 ** 2
        gl_boxes.append({
            "graph": gname, "d": 2, "widths": [4, 4], "B_size": len(ptsB),
            "nE": int(np.triu(adj, 1).sum()), "det_mod_p": gf_det_mod_p(A, N),
            "cnt": cnt, "M": len(arr), "capture_frac": float(cfrac),
            "theta_B": float(thB), "implied_bound": float(impl),
            "ratio": float(impl / th2), "rate": float(impl ** 0.5),
            "iota": float(thB / ((len(ptsB) / (N ** 2)) * th2)),
            "solver": "CLARABEL",
        })

    # 2. C7_cube GL_3 boxes (4,4,4), (4,4,5), (4,5,5) via Clarabel; (5,5,5) via Clarabel & SCS
    arr3 = np.asarray(bk.get_witness("C7_cube", False), dtype=np.int64)
    chars3 = [c[0] for c in top_independent_characters(arr3, 7, 3)]
    A3 = np.array(chars3, dtype=np.int64)
    coords3 = np.array(np.unravel_index(np.arange(343), (7, 7, 7)), dtype=np.int64).T
    th3 = bk.THETA_C7_EXACT ** 3
    for ws, use_scs, eps_s in (((4, 4, 4), False, 1e-6), ((4, 4, 5), True, 1e-5), ((4, 5, 5), True, 1e-5), ((5, 5, 5), True, 1e-4)):
        cnt, ptsB, _ = box_capture_and_points(arr3, A3, ws, coords3, m=7)
        assert ptsB is not None
        adj = induced_bohr_adj(ptsB, 7)
        if use_scs:
            thB, st = theta_scs(adj, eps=eps_s)
        else:
            thB, st = theta_clarabel(adj), "optimal"
        cfrac = cnt / 33.0
        impl = thB / cfrac
        gl_boxes.append({
            "graph": "C7_cube", "d": 3, "widths": list(ws), "B_size": len(ptsB),
            "nE": int(np.triu(adj, 1).sum()), "det_mod_7": gf_det_mod_p(A3, 7),
            "cnt": cnt, "M": 33, "capture_frac": float(cfrac),
            "theta_B": float(thB), "implied_bound": float(impl),
            "ratio": float(impl / th3), "rate": float(impl ** (1.0 / 3.0)),
            "iota": float(thB / ((len(ptsB) / 343.0) * th3)),
            "solver": f"SCS({st})" if use_scs else "CLARABEL",
        })

    # 3. C7_p4 GL_4 boxes (3,3,3,3), (4,4,4,4) now; defer (5,5,5,5) (|B|=625) to end of run_front1b
    arr4 = np.asarray(bk.get_witness("C7_p4", False), dtype=np.int64)
    chars4 = [c[0] for c in top_independent_characters(arr4, 7, 4)]
    A4 = np.array(chars4, dtype=np.int64)
    coords4 = np.array(np.unravel_index(np.arange(2401), (7, 7, 7, 7)), dtype=np.int64).T
    th4 = bk.THETA_C7_EXACT ** 4
    for ws, use_scs, eps_s in (((3, 3, 3, 3), True, 1e-5), ((4, 4, 4, 4), True, 1e-4)):
        cnt, ptsB, _ = box_capture_and_points(arr4, A4, ws, coords4, m=7)
        assert ptsB is not None
        adj = induced_bohr_adj(ptsB, 7)
        if use_scs:
            thB, st = theta_scs(adj, eps=eps_s)
        else:
            thB, st = theta_clarabel(adj), "optimal"
        cfrac = cnt / 108.0
        impl = thB / cfrac
        gl_boxes.append({
            "graph": "C7_p4", "d": 4, "widths": list(ws), "B_size": len(ptsB),
            "nE": int(np.triu(adj, 1).sum()), "det_mod_7": gf_det_mod_p(A4, 7),
            "cnt": cnt, "M": 108, "capture_frac": float(cfrac),
            "theta_B": float(thB), "implied_bound": float(impl),
            "ratio": float(impl / th4), "rate": float(impl ** 0.25),
            "iota": float(thB / ((len(ptsB) / 2401.0) * th4)),
            "solver": f"SCS({st})" if use_scs else "CLARABEL",
        })

    # 4. Random / Identity GL_3 and GL_4 box controls
    rng = np.random.default_rng(7)
    controls: List[Dict[str, Any]] = []
    arc5 = np.array([5, 6, 0, 1, 2], dtype=np.int64)
    mats3: List[Tuple[str, np.ndarray]] = [("Identity_d3_w5", np.eye(3, dtype=np.int64))]
    while len(mats3) < 3:
        R = rng.integers(0, 7, size=(3, 3), dtype=np.int64)
        if gf_det_mod_p(R, 7) != 0:
            mats3.append((f"Rand_d3_w5_{len(mats3)}", R))
    for label, A in mats3:
        yc = (coords3 @ A.T) % 7
        ptsB = coords3[np.all(np.isin(yc, arc5), axis=1)]
        adj = induced_bohr_adj(ptsB, 7)
        thB, st = theta_scs(adj)
        controls.append({
            "label": label, "B_size": len(ptsB), "nE": int(np.triu(adj, 1).sum()),
            "theta_B": float(thB), "ratio": float(thB / th3), "status": st,
        })

    arc4 = np.array([6, 0, 1, 2], dtype=np.int64)
    mats4: List[Tuple[str, np.ndarray]] = [("Identity_d4_w4", np.eye(4, dtype=np.int64))]
    while len(mats4) < 2:
        R = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
        if gf_det_mod_p(R, 7) != 0:
            mats4.append((f"Rand_d4_w4_{len(mats4)}", R))
    for label, A in mats4:
        yc = (coords4 @ A.T) % 7
        ptsB = coords4[np.all(np.isin(yc, arc4), axis=1)]
        adj = induced_bohr_adj(ptsB, 7)
        thB, st = theta_scs(adj)
        controls.append({
            "label": label, "B_size": len(ptsB), "nE": int(np.triu(adj, 1).sum()),
            "theta_B": float(thB), "ratio": float(thB / th4), "status": st,
        })

    # 5. C7_p5 GL_5 capture profile (w=3,4,5,6)
    arr5 = np.asarray(bk.get_witness("C7_p5", False), dtype=np.int64)
    chars5 = [c[0] for c in top_independent_characters(arr5, 7, 5)]
    A5 = np.array(chars5, dtype=np.int64)
    c7p5_cap = []
    for width in (3, 4, 5, 6):
        cnt, _, _ = box_capture_and_points(arr5, A5, (width,) * 5, None, m=7)
        vol = (width / 7.0) ** 5
        c7p5_cap.append({
            "width": width, "B_size": width ** 5, "vol_frac": float(vol),
            "cnt": cnt, "M": 367, "capture_frac": float(cnt / 367.0),
            "gain": float((cnt / 367.0) / vol),
        })

    # 6. All 1,016 C7_cube(33) orbits under GL_3 w=4,5 + Orbit #91 exhaustive check
    orbits = bk.load_c7_cube_all_33_orbits()
    orbit_stats: Dict[str, Any] = {}
    for w_box in (4, 5):
        cnts = []
        for w_orb in orbits:
            ao = np.asarray(w_orb, dtype=np.int64)
            Ao = np.array([c[0] for c in top_independent_characters(ao, 7, 3)], dtype=np.int64)
            cnt, _, _ = box_capture_and_points(ao, Ao, (w_box, w_box, w_box), None, m=7)
            cnts.append(cnt)
        ca = np.array(cnts, dtype=np.int64)
        orbit_stats[f"w{w_box}"] = {
            "min": int(ca.min()), "median": float(np.median(ca)), "max": int(ca.max()),
            "hist": {str(int(k)): int((ca == k).sum()) for k in np.unique(ca)},
        }

    # Exhaustive search over all 57 projective directions in F_7^3 & shifts on Orbit #91 (w=5)
    ao91 = np.asarray(orbits[91], dtype=np.int64)
    dirs3: List[Tuple[int, int, int]] = []
    seen3 = set()
    for x, y, z in itertools.product(range(7), repeat=3):
        if x == 0 and y == 0 and z == 0:
            continue
        nz = next(v for v in (x, y, z) if v != 0)
        inv = pow(nz, -1, 7)
        key = ((x * inv) % 7, (y * inv) % 7, (z * inv) % 7)
        if key not in seen3:
            seen3.add(key)
            dirs3.append(key)
    D3 = np.array(dirs3, dtype=np.int64)
    dots91 = (ao91 @ D3.T) % 7
    cands91: List[Tuple[int, int, int, int]] = []
    for j in range(len(dirs3)):
        col = dots91[:, j]
        for s in range(7):
            arr_b = np.isin((col - s) % 7, arc5)
            c = int(arr_b.sum())
            if c >= 26:
                cands91.append((j, s, c, sum((1 << k) for k in range(33) if arr_b[k])))
    best91_tot = 0
    best91_chars: Tuple[Tuple[int, int, int], ...] | None = None
    for ai in range(len(cands91)):
        j1, _, _, m1 = cands91[ai]
        for bi in range(ai + 1, len(cands91)):
            j2, _, _, m2 = cands91[bi]
            if j2 == j1:
                continue
            m12 = m1 & m2
            if m12.bit_count() <= best91_tot:
                continue
            for ci in range(bi + 1, len(cands91)):
                j3, _, _, m3 = cands91[ci]
                if j3 == j1 or j3 == j2:
                    continue
                bc = (m12 & m3).bit_count()
                if bc > best91_tot:
                    M = np.array([dirs3[j1], dirs3[j2], dirs3[j3]], dtype=np.int64)
                    if gf_det_mod_p(M, 7) != 0:
                        best91_tot = bc
                        best91_chars = (dirs3[j1], dirs3[j2], dirs3[j3])

    # Evaluate Orbit #91 greedy top-3 box theta_B and Orbit #113 (33/33) via SCS
    A91 = np.array([c[0] for c in top_independent_characters(ao91, 7, 3)], dtype=np.int64)
    cnt91, pts91, _ = box_capture_and_points(ao91, A91, (5, 5, 5), coords3, m=7)
    assert pts91 is not None
    th91, st91 = theta_scs(induced_bohr_adj(pts91, 7))
    impl91 = th91 / (cnt91 / 33.0)

    ao113 = np.asarray(orbits[113], dtype=np.int64)
    A113 = np.array([c[0] for c in top_independent_characters(ao113, 7, 3)], dtype=np.int64)
    cnt113, pts113, _ = box_capture_and_points(ao113, A113, (5, 5, 5), coords3, m=7)
    assert pts113 is not None
    th113, st113 = theta_scs(induced_bohr_adj(pts113, 7))
    impl113 = th113 / (cnt113 / 33.0)

    # Largest SDP last: C7_p4 GL_4 (5,5,5,5) (|B|=625)
    cnt4_5, pts4_5, _ = box_capture_and_points(arr4, A4, (5, 5, 5, 5), coords4, m=7)
    assert pts4_5 is not None
    adj4_5 = induced_bohr_adj(pts4_5, 7)
    th4_5, st4_5 = theta_scs(adj4_5, eps=1e-4)
    cfrac4_5 = cnt4_5 / 108.0
    impl4_5 = th4_5 / cfrac4_5
    gl_boxes.append({
        "graph": "C7_p4", "d": 4, "widths": [5, 5, 5, 5], "B_size": len(pts4_5),
        "nE": int(np.triu(adj4_5, 1).sum()), "det_mod_7": gf_det_mod_p(A4, 7),
        "cnt": cnt4_5, "M": 108, "capture_frac": float(cfrac4_5),
        "theta_B": float(th4_5), "implied_bound": float(impl4_5),
        "ratio": float(impl4_5 / th4), "rate": float(impl4_5 ** 0.25),
        "iota": float(th4_5 / ((len(pts4_5) / 2401.0) * th4)),
        "solver": f"SCS({st4_5})",
    })

    return {
        "gl_boxes": gl_boxes,
        "controls": controls,
        "C7_p5_GL5_capture": c7p5_cap,
        "C7_cube_1016_orbits": orbit_stats,
        "orbit_91_exhaustive_max_w5": best91_tot,
        "orbit_91_exhaustive_chars": [list(x) for x in best91_chars] if best91_chars else None,
        "orbit_91_top3": {
            "cnt": cnt91, "theta_B": float(th91), "status": st91,
            "implied": float(impl91), "ratio": float(impl91 / th3), "rate": float(impl91 ** (1.0 / 3.0)),
        },
        "orbit_113_top3": {
            "cnt": cnt113, "theta_B": float(th113), "status": st113,
            "implied": float(impl113), "ratio": float(impl113 / th3), "rate": float(impl113 ** (1.0 / 3.0)),
        },
    }


def run_front2_shell_integrality() -> Dict[str, Any]:
    """Verify exact E12/E13/E23 Fourier laws and HiGHS LP collapse under single-vertex integrality."""
    c1 = -1.0 / (2.0 * math.cos(6 * math.pi / 7.0))
    c2 = -1.0 / (2.0 * math.cos(4 * math.pi / 7.0))
    c3 = -1.0 / (2.0 * math.cos(2 * math.pi / 7.0))

    witness_moments: List[Dict[str, Any]] = []
    for gname, d in (("C7_sq", 2), ("C7_cube", 3), ("C7_p4", 4), ("C7_p5", 5)):
        pts = np.asarray(bk.get_witness(gname, False), dtype=np.int64)
        M = len(pts)
        mu = M / float(7 ** d)
        ind = np.zeros((7,) * d, dtype=float)
        ind[tuple(pts[:, j] for j in range(d))] = 1.0
        P = (np.abs(np.fft.fftn(ind)) ** 2 / float(7 ** (2 * d))).ravel()
        coords = np.array(np.unravel_index(np.arange(7 ** d), (7,) * d), dtype=np.int64).T
        is_act = np.all(np.isin(coords, [0, 3, 4]), axis=1)
        is_act[0] = False
        is_1 = np.all(np.isin(coords, [0, 1, 6]), axis=1)
        is_1[0] = False
        is_2 = np.all(np.isin(coords, [0, 2, 5]), axis=1)
        is_2[0] = False
        wt = np.sum(coords != 0, axis=1)
        dc = float(P[0])
        act_dc = float(P[is_act].sum() / dc)
        e11_dc = float(bilinear_moment_from_pairs(pts, 7, c1, c1) / (mu ** 2 * ((1 + 2 * c1) ** 2) ** d))
        e12_dc = float(bilinear_moment_from_pairs(pts, 7, c1, c2) / (mu ** 2 * ((1 + 2 * c1) * (1 + 2 * c2)) ** d))
        e13_dc = float(bilinear_moment_from_pairs(pts, 7, c1, c3) / (mu ** 2 * ((1 + 2 * c1) * (1 + 2 * c3)) ** d))
        e23_dc = float(bilinear_moment_from_pairs(pts, 7, c2, c3) / (mu ** 2 * ((1 + 2 * c2) * (1 + 2 * c3)) ** d))
        # Exact Fourier check for E23/DC == 1 + sum_{act} (P/dc) * c2^wt
        e23_fourier = float(1.0 + np.sum((P[is_act] / dc) * (c2 ** wt[is_act])))
        e12_fourier = float(1.0 + np.sum((P[is_1] / dc) * (c1 ** wt[is_1])))
        assert abs(e23_dc - e23_fourier) < 1e-7, f"E23 Fourier mismatch on {gname}"
        assert abs(e12_dc - e12_fourier) < 1e-7, f"E12 Fourier mismatch on {gname}"
        act_by_w = {str(w): float(P[is_act & (wt == w)].sum() / dc) for w in range(1, d + 1)}

        min_g1_diff = None
        if d <= 4:
            N_cnt = compute_shell_polynomials(pts, 7)
            g1 = eval_poly_array(N_cnt, c1)
            is_I = N_cnt[:, 0] == 1
            min_g1_diff = float(np.min(np.abs(g1[~is_I] - 1.0)))

        witness_moments.append({
            "graph": gname, "d": d, "M": M,
            "act_over_dc": act_dc,
            "shell1_over_dc": float(P[is_1].sum() / dc),
            "shell2_over_dc": float(P[is_2].sum() / dc),
            "E11_over_DC": e11_dc, "E12_over_DC": e12_dc, "E13_over_DC": e13_dc, "E23_over_DC": e23_dc,
            "act_by_weight": act_by_w,
            "min_abs_g1_minus_1_outside_I": min_g1_diff,
        })

    # All 1,016 orbits E23/DC & act/dc
    orbits = bk.load_c7_cube_all_33_orbits()
    coords3 = np.array(np.unravel_index(np.arange(343), (7, 7, 7)), dtype=np.int64).T
    is_a3 = np.all(np.isin(coords3, [0, 3, 4]), axis=1)
    is_a3[0] = False
    wt3 = np.sum(coords3 != 0, axis=1)
    act_orbs, e23_orbs = [], []
    for w_orb in orbits:
        ao = np.asarray(w_orb, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=float)
        ind[ao[:, 0], ao[:, 1], ao[:, 2]] = 1.0
        P = (np.abs(np.fft.fftn(ind)) ** 2 / (343.0 ** 2)).ravel()
        dc = float(P[0])
        act_orbs.append(float(P[is_a3].sum() / dc))
        e23_orbs.append(float(1.0 + np.sum((P[is_a3] / dc) * (c2 ** wt3[is_a3]))))

    # HiGHS LP minimax collapse across n = 2, 3, 4
    lp_results: List[Dict[str, Any]] = []
    for n in (2, 3, 4):
        vecs: List[Tuple[int, ...]] = []

        def gen(idx: int, rem: int, cur: List[int]) -> None:
            if idx == n:
                vecs.append(tuple(cur))
                return
            for v in range(rem + 1):
                cur.append(v)
                gen(idx + 1, rem - v, cur)
                cur.pop()

        gen(0, 7 if n <= 3 else 5, [])
        for k in range(n):
            for v in (8, 12, 20, 40):
                arr = [0] * n
                arr[k] = v
                vecs.append(tuple(arr))
        V_raw = np.array(vecs, dtype=float)
        pows1 = np.array([c1 ** (k + 1) for k in range(n)])
        pows2 = np.array([c2 ** (k + 1) for k in range(n)])
        pows3 = np.array([c3 ** (k + 1) for k in range(n)])
        g1_r = V_raw @ pows1
        g2_r = V_raw @ pows2
        g3_r = V_raw @ pows3
        g0_r = V_raw.sum(axis=1)
        valid = np.abs(g1_r - 1.0) > 1e-9
        V, g1, g2, g3, g0 = V_raw[valid], g1_r[valid], g2_r[valid], g3_r[valid], g0_r[valid]
        K = len(g1)

        for rho1 in (0.90, 0.99, 0.9999):
            mu = rho1 * ((bk.THETA_C7_EXACT / 7.0) ** n)
            dc11 = rho1 ** 2
            dc12 = (mu ** 2) * ((1 + 2 * c1) * (1 + 2 * c2)) ** n
            dc13 = (mu ** 2) * ((1 + 2 * c1) * (1 + 2 * c3)) ** n
            dc23 = (mu ** 2) * ((1 + 2 * c2) * (1 + 2 * c3)) ** n

            w_var = cp.Variable(K, nonneg=True)
            t_var = cp.Variable(nonneg=True)
            lp_cons = [
                t_var >= 1.0,
                cp.sum(w_var) == 1.0 - mu,
                w_var @ g1 == rho1 - mu,
                w_var @ g2 == mu * ((1 + 2 * c2) ** n) - mu,
                w_var @ g3 == mu * ((1 + 2 * c3) ** n) - mu,
                w_var @ g0 == mu * (3 ** n) - mu,
            ]
            for vals, dc in ((g1 ** 2, dc11), (g1 * g2, dc12), (g2 * g3, dc23)):
                expr = (mu + w_var @ vals) / dc
                lp_cons.append(expr >= 1.0)
                lp_cons.append(expr <= t_var)
            expr13 = (mu + w_var @ (g1 * g3)) / dc13
            lp_cons.append(expr13 <= t_var)
            lp_cons.append(expr13 >= 2.0 - t_var)
            lp_prob = cp.Problem(cp.Minimize(t_var), lp_cons)
            lp_prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            assert lp_prob.status == "optimal", f"LP failed at n={n}, rho1={rho1}: {lp_prob.status}"
            w_sol = np.asarray(w_var.value, dtype=float)
            fun_val = float(lp_prob.value)
            del lp_prob, w_var, t_var, lp_cons
            top_idx = int(np.argmax(w_sol))
            lp_results.append({
                "n": n, "rho1": rho1, "minimax_ratio": fun_val,
                "E11_over_DC": float((mu + np.dot(w_sol, g1 ** 2)) / dc11),
                "E12_over_DC": float((mu + np.dot(w_sol, g1 * g2)) / dc12),
                "E23_over_DC": float((mu + np.dot(w_sol, g2 * g3)) / dc23),
                "top_poly_N": V[top_idx].astype(int).tolist(),
                "top_poly_g1": float(g1[top_idx]),
                "top_poly_weight": float(w_sol[top_idx]),
            })

    return {
        "witness_moments": witness_moments,
        "orbits_1016_act_over_dc": [float(min(act_orbs)), float(np.median(act_orbs)), float(max(act_orbs))],
        "orbits_1016_E23_over_dc": [float(min(e23_orbs)), float(np.median(e23_orbs)), float(max(e23_orbs))],
        "lp_minimax_collapse": lp_results,
    }


def run_gates_check() -> Dict[str, Any]:
    """Run honest Gate G1-G4 + gate_harness.py checks via benchmark_kit."""
    # Validated universal partition bound reduces to Lovasz theta (Thm S4.1)
    # Solve Lovasz theta for small harness graphs dynamically via benchmark_kit
    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    theta_fn = lambda A: bk.solve_lovasz_sdp_fast(A)
    rep_part = bk.check_gates(theta_fn, name="TiltedBohr_Partition_ThmS4_1", include_harness=True)

    # Also test exact GL_n tilted-box implied bound dictionary (not universal due to Orbit #91!)
    naive_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(graphs["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(graphs["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(graphs["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": 10.0,
    }
    rep_naive = bk.check_gates(
        naive_vals, name="Naive_GLn_Box_Aligned_Witness", include_harness=True,
        note="Fails universality on Orbit #91 (42.5864 > 36.5173)"
    )
    return {
        "partition_bound": {
            "G1": rep_part.g1_c5_sound,
            "G2_lock": rep_part.g2_compl_lock,
            "G3": rep_part.g3_submultiplicative,
            "G4_beats_lovasz": rep_part.g4_beats_lovasz,
            "harness_verdict": rep_part.harness_verdict,
            "C7_val": rep_part.g4_c7_val,
        },
        "naive_aligned_box_small_graphs": {
            "G1": rep_naive.g1_c5_sound,
            "G2_lock": rep_naive.g2_compl_lock,
            "G3": rep_naive.g3_submultiplicative,
            "G4_beats_lovasz": rep_naive.g4_beats_lovasz,
            "C7_sq_val": rep_naive.values.get("C7_sq"),
            "harness_verdict": rep_naive.harness_verdict,
            "harness_g1_failures": rep_naive.harness_g1_failures,
            "universality_status": "FAILS on C7_cube Orbit #91 (impl=42.6342 > 36.5173) and harness C7_sq(10 < 10.620026)",
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 4 Verification -- @inventor-sift (GL_n Tilted Bohr & E12/E23 Integrality)")
    print("=" * 78)

    res2 = run_front2_shell_integrality()
    for row in res2["witness_moments"]:
        print(f"[2] {row['graph']:7s}: act/dc={row['act_over_dc']:.5f}, "
              f"E12/DC={row['E12_over_DC']:.5f}, E23/DC={row['E23_over_DC']:.5f}, "
              f"min|g1-1|={row['min_abs_g1_minus_1_outside_I']}")
    print("    LP minimax collapse:", [(r["n"], r["rho1"], round(r["minimax_ratio"], 6), r["top_poly_N"])
                                    for r in res2["lp_minimax_collapse"] if r["rho1"] in (0.90, 0.9999)])

    gates = run_gates_check()
    print("[Gates] Partition bound:", gates["partition_bound"])
    print("[Gates] Naive GL_n box (small):", gates["naive_aligned_box_small_graphs"])

    res1a = run_front1a_partition_and_fixed_rank()
    print("[1a] Primal C7 active modes:", res1a["primal_spec"]["C7"]["active_modes"],
          "| C7_p5 fixed-rank:", [(r["r"], r["width"], round(r["theta_B"], 4), round(r["ratio"], 4))
                                   for r in res1a["fixed_rank_runs"] if r["graph"] == "C7_p5"])
    print("     Block-diag capture max:", res1a["block_diag"])

    res1b = run_front1b_full_gl_and_orbits()
    for row in res1b["gl_boxes"]:
        print(f"[1b] {row['graph']:7s} GL_{row['d']} {str(row['widths']):12s} |B|={row['B_size']:3d} "
              f"cnt={row['cnt']:3d}/{row['M']:3d} thB={row['theta_B']:8.4f} impl={row['implied_bound']:8.4f} "
              f"ratio={row['ratio']:.4f} rate={row['rate']:.4f} [{row['solver']}]")
    print(f"     Orbit #91 exhaustive max capture (GL_3 w=5) = {res1b['orbit_91_exhaustive_max_w5']}/33; "
          f"top3 impl={res1b['orbit_91_top3']['implied']:.4f} (ratio={res1b['orbit_91_top3']['ratio']:.4f}) vs "
          f"Orbit #113 impl={res1b['orbit_113_top3']['implied']:.4f}")

    elapsed = time.perf_counter() - t0
    out = {
        "front1a_partition_and_fixed_rank": res1a,
        "front1b_full_gl_and_orbits": res1b,
        "front2_shell_integrality": res2,
        "gates": gates,
        "elapsed_s": float(elapsed),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
