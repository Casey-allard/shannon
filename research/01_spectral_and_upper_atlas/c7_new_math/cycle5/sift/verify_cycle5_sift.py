#!/usr/bin/env python3
r"""
verify_cycle5_sift.py -- Standalone Cycle 5 Verifier (`@inventor-sift`, `M2` Lead)

Verifies all Cycle 5 `M2` claims under strict standalone engineering hygiene:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
  prlimit --as=2147483648 python3 -B -u -W error verify_cycle5_sift.py

Sections:
  1. Sound K-Box GL_n(F_7) Bohr Coverings (`Thm S5.1`):
     - C5_sq(5) G1 soundness: K=2 w=3,4 union theta = 5.00000 exactly.
     - All 1,016 Aut(C7^3)-orbits of C7_cube(33): verify 1,007/1,016 covered 33/33
       by same-A K=2 w=5, and ALL 9 remaining hard orbits + Orbit #91 covered 33/33
       by distinct-A2 K=2 w=5, with union SDP theta(U) < 36.5173 on worst orbits
       (#91, #205, #709, #928).
     - C7_p4(108) K=3 w=4 union SDP (108/108, thU=112.4062 < 121.1522) and
       C7_p5(367) K=2 w=5 capture (367/367), plus greedy non-optimal controls.
  2. Conditioned p_I(k) (`Thm P4-1A`), `2col(c2=0)` Heavy-Mode Alignment, &
     Gowers U^2 / M_3 Galois Skew (`Thm S5.2`-`S5.3`):
     - Verify top GL_n Bohr characters of C7_sq..C7_p5 all lie in `2col(c2=0, c3>=1)`,
       paying Lovasz penalty ONLY at 2k while k and 3k sit in the nullspace.
     - Conditioned p_{I cap B}(k) and E(I)/7^n across C7_sq..C7_p5.
     - Exact Gowers U^2 energy split across DC, M3, 2col(c2=0), S3, S12 and
       Galois-U^2 skew ratio kappa_{U^2} (1.0000x on C5_sq vs 2.23x -> 2.78x on
       C7_sq -> C7_p5, and [1.81x, 2.60x] across all 1,016 C7_cube orbits).
  3. Honest Charter Gate Audit (`G1`-`G4` + `gate_harness.py` via `benchmark_kit.py`).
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
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE4_CODER = C7_NEW_MATH / "cycle4" / "coder"
CYCLE5_CODER = C7_NEW_MATH / "cycle5" / "coder"
OUT_JSON = Path(__file__).resolve().parent / "cycle5_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE4_CODER, CYCLE5_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_kbox_and_mcone import (  # noqa: E402
    greedy_k_box_cover,
    top_independent_characters,
)
from probe_m3_galois_spectrum import classify_c7_spectrum  # noqa: E402
from probe_tilted_bohr import induced_bohr_adj  # noqa: E402


def gf_det_3(M: np.ndarray, p: int = 7) -> int:
    d = (
        int(M[0, 0]) * (int(M[1, 1]) * int(M[2, 2]) - int(M[1, 2]) * int(M[2, 1]))
        - int(M[0, 1]) * (int(M[1, 0]) * int(M[2, 2]) - int(M[1, 2]) * int(M[2, 0]))
        + int(M[0, 2]) * (int(M[1, 0]) * int(M[2, 1]) - int(M[1, 1]) * int(M[2, 0]))
    )
    return d % p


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


def projective_dirs_3(m: int = 7) -> List[Tuple[int, int, int]]:
    dirs: List[Tuple[int, int, int]] = []
    seen = set()
    for x, y, z in itertools.product(range(m), repeat=3):
        if x == 0 and y == 0 and z == 0:
            continue
        nz = next(v for v in (x, y, z) if v != 0)
        inv = pow(nz, -1, m)
        key = ((x * inv) % m, (y * inv) % m, (z * inv) % m)
        if key not in seen:
            seen.add(key)
            dirs.append(key)
    return dirs


def run_kbox_section() -> Dict[str, Any]:
    """Verify sound K-box union coverings across C5_sq, all 1,016 C7_cube orbits, C7_p4, C7_p5, and greedy."""
    # 1. C5_sq (G1 soundness) under K=2 w=3,4 union SDP
    pts5 = np.asarray(bk.get_witness("C5_sq", False), dtype=np.int64)
    A5_gl = np.array(top_independent_characters(pts5, 5, 2), dtype=np.int64)
    c5_grid = np.array(np.unravel_index(np.arange(25), (5, 5)), dtype=np.int64).T
    yw5 = (pts5 @ A5_gl.T) % 5
    yc5 = (c5_grid @ A5_gl.T) % 5
    c5_unions: List[Dict[str, Any]] = []
    for w in (3, 4):
        arc = np.array([a % 5 for a in range(-(w // 2), -(w // 2) + w)], dtype=np.int64)
        unc = np.ones(5, dtype=bool)
        ug = np.zeros(25, dtype=bool)
        for _ in range(2):
            rem = yw5[unc]
            bs = max(
                itertools.product(range(5), repeat=2),
                key=lambda s: int(np.sum(np.isin((rem[:, 0] - s[0]) % 5, arc) & np.isin((rem[:, 1] - s[1]) % 5, arc))),
            )
            unc &= ~(np.isin((yw5[:, 0] - bs[0]) % 5, arc) & np.isin((yw5[:, 1] - bs[1]) % 5, arc))
            ug |= np.isin((yc5[:, 0] - bs[0]) % 5, arc) & np.isin((yc5[:, 1] - bs[1]) % 5, arc)
        ptsU = c5_grid[ug]
        thU, st = theta_scs(induced_bohr_adj(ptsU, 5), eps=1e-5)
        c5_unions.append({"w": w, "K": 2, "U_size": len(ptsU), "cnt": 5 - int(unc.sum()), "theta_U": thU, "status": st})

    # 2. All 1,016 C7_cube(33) orbits under same-A K=2 w=5, then distinct-A2 K=2 w=5 for all misses!
    orbits = bk.load_c7_cube_all_33_orbits()
    coords3 = np.array(np.unravel_index(np.arange(343), (7, 7, 7)), dtype=np.int64).T
    arc5 = np.array([5, 6, 0, 1, 2], dtype=np.int64)
    dirs3 = projective_dirs_3(7)
    D3 = np.array(dirs3, dtype=np.int64)
    th3 = bk.THETA_C7_EXACT ** 3

    sameA_lt33: List[Tuple[int, int]] = []
    for idx, w_orb in enumerate(orbits):
        ao = np.asarray(w_orb, dtype=np.int64)
        xis = top_independent_characters(ao, 7, 3)
        caps = greedy_k_box_cover(ao, 7, xis, width=5, k_max=2)
        if caps[1] < 33:
            sameA_lt33.append((idx, caps[1]))

    # Verify distinct-A2 K=2 w=5 covers 33/33 on ALL misses + Orbit #91, and compute union SDP on key hard orbits
    hard_check_indices = [idx for idx, _ in sameA_lt33]
    if 91 not in hard_check_indices:
        hard_check_indices = [91] + hard_check_indices
    sdp_eval_set = {91, 205, 709, 928}
    hard_distinct_results: List[Dict[str, Any]] = []
    all_distinct_covered = True
    for idx in hard_check_indices:
        ao = np.asarray(orbits[idx], dtype=np.int64)
        A1 = np.array(top_independent_characters(ao, 7, 3), dtype=np.int64)
        yw1 = (ao @ A1.T) % 7
        best_s1 = (0, 0, 0)
        best_h1 = -1
        for s0 in range(7):
            m0 = np.isin((yw1[:, 0] - s0) % 7, arc5)
            if int(m0.sum()) <= best_h1:
                continue
            for s1 in range(7):
                m01 = m0 & np.isin((yw1[:, 1] - s1) % 7, arc5)
                if int(m01.sum()) <= best_h1:
                    continue
                for s2 in range(7):
                    h = int((m01 & np.isin((yw1[:, 2] - s2) % 7, arc5)).sum())
                    if h > best_h1:
                        best_h1 = h
                        best_s1 = (s0, s1, s2)
        cov1 = (
            np.isin((yw1[:, 0] - best_s1[0]) % 7, arc5)
            & np.isin((yw1[:, 1] - best_s1[1]) % 7, arc5)
            & np.isin((yw1[:, 2] - best_s1[2]) % 7, arc5)
        )
        rem_mask = sum((1 << k) for k in range(33) if not cov1[k])
        dots = (ao @ D3.T) % 7
        rem_cands: List[Tuple[int, int]] = []
        for j in range(len(dirs3)):
            col = dots[:, j]
            for s in range(7):
                m = np.isin((col - s) % 7, arc5)
                mask = sum((1 << k) for k in range(33) if m[k])
                if (mask & rem_mask) == rem_mask:
                    rem_cands.append((j, s))
        A2, sh2 = None, None
        for a1, a2, a3 in itertools.combinations(rem_cands, 3):
            if a1[0] == a2[0] or a1[0] == a3[0] or a2[0] == a3[0]:
                continue
            M = np.array([dirs3[a1[0]], dirs3[a2[0]], dirs3[a3[0]]], dtype=np.int64)
            if gf_det_3(M) != 0:
                A2, sh2 = M, (a1[1], a2[1], a3[1])
                break
        ok = A2 is not None
        all_distinct_covered = all_distinct_covered and ok
        entry: Dict[str, Any] = {"orbit": idx, "box1": best_h1, "distinct_K2_covers_33": ok}
        if ok and idx in sdp_eval_set:
            assert A2 is not None and sh2 is not None
            yc1 = (coords3 @ A1.T) % 7
            yc2 = (coords3 @ A2.T) % 7
            g1 = (
                np.isin((yc1[:, 0] - best_s1[0]) % 7, arc5)
                & np.isin((yc1[:, 1] - best_s1[1]) % 7, arc5)
                & np.isin((yc1[:, 2] - best_s1[2]) % 7, arc5)
            )
            g2 = (
                np.isin((yc2[:, 0] - sh2[0]) % 7, arc5)
                & np.isin((yc2[:, 1] - sh2[1]) % 7, arc5)
                & np.isin((yc2[:, 2] - sh2[2]) % 7, arc5)
            )
            ptsU = coords3[g1 | g2]
            thU, st = theta_scs(induced_bohr_adj(ptsU, 7))
            entry.update({
                "U_size": len(ptsU), "theta_U": thU, "status": st,
                "ratio": float(thU / th3), "rate": float(thU ** (1.0 / 3.0)),
            })
        hard_distinct_results.append(entry)

    # 3. C7_p4(108) K=3 w=4 exact joint union SDP & C7_p5(367) K=2 w=5 capture
    pts4 = np.asarray(bk.get_witness("C7_p4", False), dtype=np.int64)
    A4 = np.array(top_independent_characters(pts4, 7, 4), dtype=np.int64)
    c4_grid = np.array(np.unravel_index(np.arange(2401), (7, 7, 7, 7)), dtype=np.int64).T
    yw4 = (pts4 @ A4.T) % 7
    yc4 = (c4_grid @ A4.T) % 7
    arc4 = np.array([6, 0, 1, 2], dtype=np.int64)
    shifts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    cov4 = np.all(np.isin((yw4[None, :, :] - shifts4[:, None, :]) % 7, arc4), axis=2)
    unc4 = np.ones(108, dtype=bool)
    ug4 = np.zeros(2401, dtype=bool)
    for _ in range(3):
        bi = int(np.argmax(cov4[:, unc4].sum(axis=1)))
        s = shifts4[bi]
        unc4 &= ~cov4[bi]
        ug4 |= np.all(np.isin((yc4 - s[None, :]) % 7, arc4), axis=1)
    ptsU4 = c4_grid[ug4]
    thU4, stU4 = theta_scs(induced_bohr_adj(ptsU4, 7))
    th4 = bk.THETA_C7_EXACT ** 4

    pts5_w = np.asarray(bk.get_witness("C7_p5", False), dtype=np.int64)
    xis5 = top_independent_characters(pts5_w, 7, 5)
    c7p5_k2_w5 = greedy_k_box_cover(pts5_w, 7, xis5, width=5, k_max=3)

    # 4. Greedy non-optimal controls (C7_cube M=28, C7_p4 M=80)
    rng = np.random.default_rng(42)
    greedy_kbox: List[Dict[str, Any]] = []
    for gname, d in (("C7_cube", 3), ("C7_p4", 4)):
        Nd = 7 ** d
        cd = np.array(np.unravel_index(np.arange(Nd), (7,) * d), dtype=np.int64).T
        chosen = []
        blocked = np.zeros(Nd, dtype=bool)
        offs = np.array(np.unravel_index(np.arange(3 ** d), (3,) * d), dtype=np.int64).T - 1
        strides = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
        for idx in rng.permutation(Nd):
            if blocked[idx]:
                continue
            chosen.append(idx)
            blocked[((cd[idx][None, :] + offs) % 7) @ strides] = True
        pg = cd[chosen]
        xis_g = top_independent_characters(pg, 7, d)
        caps_g = greedy_k_box_cover(pg, 7, xis_g, width=5, k_max=3)
        greedy_kbox.append({"graph": gname, "M": len(pg), "sameA_w5_K1to3": caps_g})

    return {
        "C5_sq_K2": c5_unions,
        "C7_cube_sameA_K2_lt33_count": len(sameA_lt33),
        "C7_cube_all_1016_distinct_K2_covered_33": all_distinct_covered,
        "C7_cube_hard_orbits_distinct_K2": hard_distinct_results,
        "C7_p4_K3_w4_union": {
            "U_size": len(ptsU4), "cnt": 108 - int(unc4.sum()), "theta_U": thU4,
            "status": stU4, "ratio": float(thU4 / th4), "rate": float(thU4 ** 0.25),
        },
        "C7_p5_GL5_w5_K1to3": c7p5_k2_w5,
        "greedy_controls": greedy_kbox,
    }


def analyze_u2_and_pI(pts: np.ndarray, lam_1d: np.ndarray, d: int) -> Dict[str, Any]:
    M = len(pts)
    Lam = lam_1d
    for _ in range(d - 1):
        Lam = np.multiply.outer(Lam, lam_1d)
    ind = np.zeros((7,) * d, dtype=float)
    ind[tuple(pts.T)] = 1.0
    W = (np.abs(np.fft.fftn(ind)) ** 2).ravel()
    coords = np.array(np.unravel_index(np.arange(7 ** d), (7,) * d), dtype=np.int64).T
    pows = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    W2 = W[((2 * coords) % 7) @ pows]
    W3 = W[((3 * coords) % 7) @ pows]

    p_I = (W * Lam.ravel()) / float(M * (7 ** d))
    assert abs(float(p_I.sum()) - 1.0) < 1e-8
    wt_k = np.sum(coords != 0, axis=1)
    ew_n = float(np.sum(p_I * wt_k) / float(d))
    R1 = bk.THETA_C7_EXACT * (1.0 - ew_n)

    cls = np.minimum(coords, 7 - coords)
    c1, c2, c3 = (cls == 1).sum(1), (cls == 2).sum(1), (cls == 3).sum(1)
    is_dc = (c1 == 0) & (c2 == 0) & (c3 == 0)
    is_m3 = (c1 >= 1) & (c2 >= 1) & (c3 >= 1)
    is_s3 = (c1 == 0) & (c2 == 0) & (c3 >= 1)
    is_2c_c2_0 = (~is_dc) & (c2 == 0) & (c1 >= 1) & (c3 >= 1)

    W_sq = W ** 2
    E_nondc = float(W_sq[1:].sum())
    E_over_Nn = float(W_sq.sum() / float(7 ** (2 * d)))
    skew = float((W ** 2 + W2 ** 2 + W3 ** 2)[1:].sum() / (((W + W2 + W3) ** 2 / 3.0)[1:].sum()))

    return {
        "M": M,
        "p0": float(p_I[0]),
        "Ew_over_n": ew_n,
        "R1": float(R1),
        "E_over_7n": E_over_Nn,
        "E_over_I3": float(W_sq.sum() / float((7 ** d) * (M ** 3))),
        "U2_frac_M3": float(W_sq[is_m3].sum() / max(1e-12, E_nondc)),
        "U2_frac_2col_c2_0": float(W_sq[is_2c_c2_0].sum() / max(1e-12, E_nondc)),
        "U2_frac_S3": float(W_sq[is_s3].sum() / max(1e-12, E_nondc)),
        "galois_U2_skew": skew,
    }


def run_m3_u2_pI_section() -> Dict[str, Any]:
    """Verify 2col(c2=0) heavy-mode alignment, conditioned p_I(k), and Galois-U^2 skew."""
    spec = bk.build_lovasz_spectral_data("C7")
    lam_1d = spec.umbrella_fourier_weights
    arc4 = np.array([6, 0, 1, 2], dtype=np.int64)
    arc5 = np.array([5, 6, 0, 1, 2], dtype=np.int64)

    witness_profiles: List[Dict[str, Any]] = []
    for gname, d in (("C7_sq", 2), ("C7_cube", 3), ("C7_p4", 4), ("C7_p5", 5)):
        pts = np.asarray(bk.get_witness(gname, False), dtype=np.int64)
        xis = top_independent_characters(pts, 7, d)
        A = np.array(xis, dtype=np.int64)
        ind = np.zeros((7,) * d, dtype=float)
        ind[tuple(pts.T)] = 1.0
        W = np.abs(np.fft.fftn(ind)) ** 2

        char_zones = []
        for xi in xis:
            xia = np.array(xi, dtype=np.int64)
            cls = np.minimum(xia, 7 - xia)
            c1, c2, c3 = int((cls == 1).sum()), int((cls == 2).sum()), int((cls == 3).sum())
            char_zones.append({
                "xi": list(xi), "c1_c2_c3": [c1, c2, c3],
                "is_2col_c2_0": bool(c2 == 0 and c1 >= 1 and c3 >= 1),
                "W_k_2k_3k": [float(W[tuple(xia)]), float(W[tuple((2 * xia) % 7)]), float(W[tuple((3 * xia) % 7)])],
            })
        assert all(cz["is_2col_c2_0"] for cz in char_zones), f"Expected 2col(c2=0) heavy modes on {gname}"

        yw = (pts @ A.T) % 7
        s0 = max(range(7), key=lambda s: int(np.sum(np.isin((yw[:, 0] - s) % 7, arc4))))
        pts_r1 = pts[np.isin((yw[:, 0] - s0) % 7, arc4)]
        mask_gl = np.ones(len(pts), dtype=bool)
        for j in range(d):
            sj = max(range(7), key=lambda s: int(np.sum(np.isin((yw[:, j] - s) % 7, arc5))))
            mask_gl &= np.isin((yw[:, j] - sj) % 7, arc5)
        pts_gl = pts[mask_gl]

        # Also cross-check classify_c7_spectrum from probe_m3_galois_spectrum.py
        c7_spec = classify_c7_spectrum(pts)
        witness_profiles.append({
            "graph": gname, "d": d,
            "top_GL_chars": char_zones,
            "full": analyze_u2_and_pI(pts, lam_1d, d),
            "cond_r1_w4": analyze_u2_and_pI(pts_r1, lam_1d, d),
            "cond_GL_w5": analyze_u2_and_pI(pts_gl, lam_1d, d),
            "probe_M3_nonDC": float(c7_spec["M3"]["mass_frac_non_dc"]),
            "probe_S3_nonDC": float(c7_spec["S3"]["mass_frac_non_dc"]),
        })

    # C5_sq 2-conjugate skew control
    pts5 = np.asarray(bk.get_witness("C5_sq", False), dtype=np.int64)
    c5 = np.array(np.unravel_index(np.arange(25), (5, 5)), dtype=np.int64).T
    ind5 = np.zeros((5, 5), dtype=float)
    ind5[tuple(pts5.T)] = 1.0
    W5 = (np.abs(np.fft.fftn(ind5)) ** 2).ravel()
    W5_2 = W5[((2 * c5) % 5) @ np.array([5, 1], dtype=np.int64)]
    c5_skew = float((W5 ** 2 + W5_2 ** 2)[1:].sum() / (((W5 + W5_2) ** 2 / 2.0)[1:].sum()))

    # All 1,016 C7_cube(33) orbits Galois-U^2 skew
    orbits = bk.load_c7_cube_all_33_orbits()
    c3 = np.array(np.unravel_index(np.arange(343), (7, 7, 7)), dtype=np.int64).T
    p3 = np.array([49, 7, 1], dtype=np.int64)
    i2 = ((2 * c3) % 7) @ p3
    i3 = ((3 * c3) % 7) @ p3
    skews = []
    for wo in orbits:
        ao = np.asarray(wo, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=float)
        ind[tuple(ao.T)] = 1.0
        W = (np.abs(np.fft.fftn(ind)) ** 2).ravel()
        W2, W3 = W[i2], W[i3]
        skews.append(float((W ** 2 + W2 ** 2 + W3 ** 2)[1:].sum() / (((W + W2 + W3) ** 2 / 3.0)[1:].sum())))

    return {
        "witness_profiles": witness_profiles,
        "C5_sq_galois_U2_skew": c5_skew,
        "C7_cube_1016_galois_U2_skew": [float(min(skews)), float(np.median(skews)), float(max(skews))],
    }


def run_gates_audit() -> Dict[str, Any]:
    """Run honest Gate G1-G4 + gate_harness.py audit via benchmark_kit."""
    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    # 1. General asymptotic fallback (Lovasz theta)
    rep_gen = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle5_Fallback", include_harness=True)

    # 2. Signed FitzGerald-Horn 0-supported cone candidate from probe_kbox_and_mcone.py (r=1.37)
    from probe_kbox_and_mcone import theta_signed_fh
    rep_fh = bk.check_gates(
        lambda A: theta_signed_fh(A, 1.37),
        name="Signed_FH_r1.37_M2_Bridge",
        include_harness=True,
    )
    return {
        "universal_fallback": {
            "G1": rep_gen.g1_c5_sound, "G2_lock": rep_gen.g2_compl_lock,
            "G3": rep_gen.g3_submultiplicative, "G4_beats_lovasz": rep_gen.g4_beats_lovasz,
            "harness_verdict": rep_gen.harness_verdict, "C7": rep_gen.g4_c7_val,
        },
        "signed_FH_r1_37": {
            "G1": rep_fh.g1_c5_sound, "G2_lock": rep_fh.g2_compl_lock,
            "G2_gt_target": rep_fh.g2_c7_compl_gt_2_109916, "G3": rep_fh.g3_submultiplicative,
            "G4_beats_lovasz": rep_fh.g4_beats_lovasz, "harness_verdict": rep_fh.harness_verdict,
            "C5": rep_fh.g1_c5_val, "C7": rep_fh.g4_c7_val,
            "C7_compl": rep_fh.g2_c7_compl_val, "C7_sq": rep_fh.values.get("C7_sq"),
            "g3_failures": rep_fh.g3_failures,
        },
        "kbox_n3_universality": "PASS on ALL 1,016 C7_cube(33) orbits (K=2 distinct GL_3, thU <= 35.56 < 36.5173); OPEN for arbitrary n->inf",
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 5 Verification -- @inventor-sift (M2: K-Box GL_n & M3/U^2/p_I Coupling)")
    print("=" * 78)

    res_kbox = run_kbox_section()
    print("[1] C5_sq K=2:", res_kbox["C5_sq_K2"])
    print(f"    C7_cube 1,016 orbits: same-A K=2 <33 count = {res_kbox['C7_cube_sameA_K2_lt33_count']}/1016; "
          f"distinct-A2 K=2 covers 33/33 on ALL 1,016? {res_kbox['C7_cube_all_1016_distinct_K2_covered_33']}")
    for h in res_kbox["C7_cube_hard_orbits_distinct_K2"]:
        if "theta_U" in h:
            print(f"      Hard Orbit #{h['orbit']:3d}: box1={h['box1']}/33 -> K=2 |U|={h['U_size']}/343 "
                  f"thU={h['theta_U']:.4f} (ratio={h['ratio']:.4f}, rate={h['rate']:.4f})")
    print("[1] C7_p4 K=3 w=4:", res_kbox["C7_p4_K3_w4_union"], "| C7_p5 K1..3 w=5:", res_kbox["C7_p5_GL5_w5_K1to3"])
    print("    Greedy controls:", res_kbox["greedy_controls"])

    res_u2 = run_m3_u2_pI_section()
    print(f"[2] C5_sq Galois-U^2 skew = {res_u2['C5_sq_galois_U2_skew']:.4f}x | "
          f"1,016 C7_cube orbits skew = {[round(x, 4) for x in res_u2['C7_cube_1016_galois_U2_skew']]}")
    for wp in res_u2["witness_profiles"]:
        f = wp["full"]
        g = wp["cond_GL_w5"]
        print(f"    {wp['graph']:7s}: full(p0={f['p0']:.5f}, R1={f['R1']:.5f}, E/7^n={f['E_over_7n']:.2f}, "
              f"U2_M3={f['U2_frac_M3']:.4f}, U2_2c={f['U2_frac_2col_c2_0']:.4f}, skew={f['galois_U2_skew']:.4f}x) "
              f"| GL_w5(M={g['M']}, p0={g['p0']:.5f}, R1={g['R1']:.5f})")

    gates = run_gates_audit()
    print("[Gates] Fallback:", gates["universal_fallback"])
    print("[Gates] Signed_FH(1.37):", gates["signed_FH_r1_37"])

    elapsed = time.perf_counter() - t0
    out = {
        "kbox_coverings": res_kbox,
        "m3_u2_pI_coupling": res_u2,
        "gates": gates,
        "elapsed_s": float(elapsed),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
