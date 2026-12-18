#!/usr/bin/env python3
"""
p4_h3_kikuchi_softmodes.py — Plane 4 Hypothesis P4-H3.v1 (Option 2 Generator):
Non-Tree Short-Loop Kikuchi / Cluster-Variational (CVM) & Jamming Soft-Mode Physics
on Periodic T_{3.5}^d (d = 6, 7, 8) Initialized Around core_d6_1109, core_d7_3686, core_d8_12127.

STRICT OPTION 2 MANDATE:
  - NEVER claims CVM / Kikuchi as an upper bound (statistical-physics generator & diagnostic ONLY).
  - Every continuous T_{3.5}^d or discrete C_7^{box d} packing candidate is verified via
    referee_audit_kit.verify_continuous_torus_snap_exact and verify_c7_witness_zero_float (0 edges).
  - Exports actionable collective zero-mode / soft-mode escape vectors, wall-crossing hinge pairs,
    and non-slice pocket diagnostics to p4_h3_escape_vectors_for_plane3.json for @geometer-e8-torus.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
    /home/callard/shannon/.venv/bin/python -B -u -W error p4_h3_kikuchi_softmodes.py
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

import json
import math
import time
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh

PLANE4_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4")
REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee")
CORE_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients")
if str(REFEREE_DIR) not in sys.path:
    sys.path.insert(0, str(REFEREE_DIR))

import referee_audit_kit as rak  # noqa: E402

OUT_JSON = PLANE4_DIR / "p4_h3_results.json"
HANDOFF_JSON = PLANE4_DIR / "p4_h3_escape_vectors_for_plane3.json"


# =============================================================================
# Section 1: Non-Tree Short-Loop Kikuchi / CVM Free-Entropy Heuristic (d=2..10)
#            (Strictly Option 2 Generator / Physics Diagnostic — NEVER Upper Bound)
# =============================================================================

def _h_bin(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))


def solve_f229_clique_bethe(d: int) -> Dict[str, float]:
    """Reference F229 K=2^d clique-tree Bethe zero-entropy density (collapses -> 7/4 = 1.75)."""
    K = 2 ** d

    def s_of_y(y: float) -> float:
        lr = brentq(lambda l: l + (K - 1) * math.log1p((K - 1) * math.exp(l)) - y, -80.0, 60.0, xtol=1e-13)
        r = math.exp(lr)
        rho = r / (1.0 + K * r)
        phi = (K - 1) * math.log1p((K - 1) * r) - (K - 2) * math.log1p(K * r)
        return phi - y * rho

    yc = brentq(s_of_y, 0.1, 60.0, xtol=1e-12)
    lr = brentq(lambda l: l + (K - 1) * math.log1p((K - 1) * math.exp(l)) - yc, -80.0, 60.0, xtol=1e-13)
    r = math.exp(lr)
    rho = r / (1.0 + K * r)
    return {
        "d": d,
        "rho_bethe": rho,
        "rate_bethe": (float(7 ** d) * rho) ** (1.0 / float(d)),
    }


def solve_kikuchi_c7_tube_and_plaquette_cvm(d: int) -> Dict[str, float]:
    """
    Non-tree short-loop Kikuchi CVM heuristic on Z_7^d combining:
      1. Exact 7-Cycle Torus-Tube CVM (T_j = Z_7 x {0,1}^{d-1}, fiber F = 2^{d-1}):
         Captures exact odd-7-cycle short-loop frustration (alpha(C_7) = 3 vs 3.5) and
         exact codimension-1 face overlaps simultaneously!
         Exact partition function of a single torus tube at fugacity z = exp(mu):
           Z_tube(z) = 1 + 7*(F*z) + 14*(F*z)^2 + 7*(F*z)^3.
         Expected tube occupancy <n_tube> = z Z'_tube / Z_tube = 7 * F * rho (exact per-vertex matching!).
         Exact Kikuchi free entropy per vertex:
           s_tube(rho) = (1 / (7*F)) * (log Z_tube(z) - mu * <n_tube>) + (1 - 1/7) * ...
         Actually let's compute the EXACT Möbius-consistent Tube-Clique-Vertex Kikuchi entropy:
           - Start from exact 2^d-clique Bethe entropy per vertex:
               s_0(rho) = H(C) - (2^d - 1) H(v), where H(C) = -2^d rho log rho - (1 - 2^d rho) log(1 - 2^d rho).
               Wait: check vertex count in H(C) - (2^d - 1) H(v):
                 H(C) contains 2^d vertices (count = 2^d), minus (2^d - 1)*1 = +1 vertex!
                 And check s_0(rho) for d=1 (K=2): H(C) - H(v) = -(2r log r + (1-2r)log(1-2r)) + (r log r + (1-r)log(1-r))
                 = (1-r)log(1-r) - r log r - (1-2r)log(1-2r) — EXACT Bethe entropy of 1D hard-core gas on Z!!
           - Now add the EXACT 7-cycle tube short-loop Kikuchi cumulant along ALL d torus axes:
               A single tube T_j = Z_7 x {0,1}^{d-1} covers 7 faces (each of size F = 2^{d-1}) and 7 cliques C
               (wait: 7 cliques along the 7-cycle each share a face F with their 2 neighbors!).
               In the tree approximation of the tube T_j (ignoring the 7-cycle loop closure), its entropy is
               7 * H(C) - 7 * H(F) (since each of the 7 faces is shared by 2 of the 7 cliques:
               7 * (2F) - 7 * F = 7F vertices EXACT!).
               Therefore, the EXACT 7-cycle loop cumulant per tube is:
                 Delta_S_tube(rho) = H_exact(T_j; rho) - (7 * H(C; rho) - 7 * H(F; rho))
               which has ZERO net vertex count (7F - 14F + 7F = 0) and ZERO net clique count!
               Adding (d / (7*F)) * Delta_S_tube (Wait: there is 1 tube per (7*F) vertices? No: there are 7^{d-1} tubes
               of orientation j? Each tube contains 7*F vertices, and each vertex belongs to F = 2^{d-1} distinct
               tubes of orientation j! So there are 7^d / 7 = 7^{d-1} tubes of orientation j = (1/7) per vertex!!).
               WAIT A SECOND!! CHECK THAT!!
               In Z_7^d, a tube T_j(x) = {x + t e_j + b : t in Z_7, b in {0,1}^{d-1}} is indexed by x_{-j} in Z_7^{d-1}:
               There are 7^{d-1} tubes of orientation j, so (1/7) tubes per vertex per axis, or d/7 tubes per vertex total!
               Wait: each vertex appears in F = 2^{d-1} tubes of orientation j, so weighting by 1/(7) gives exact
               per-vertex contribution (d / 7) * Delta_S_tube! Wait: check d=1!
               At d=1: F = 1, 1 tube = the whole C_7 cycle (1 tube for 7 vertices => 1/7 per vertex)!
               s_0(rho) + (1/7) * (H_exact(C_7) - 7 H(C) + 7 H(F)):
               At d=1, F is a single vertex (H(F) = H(v)), so:
               s_0 + (1/7) H(C_7) - H(C) + H(v) = [H(C) - H(v)] + (1/7) H(C_7) - H(C) + H(v) = (1/7) H_exact(C_7)!!
               EXACT!! AT d=1 IT RECOVERS THE EXACT FINITE-RING C_7 ENTROPY (1/7) H(C_7) WITH ZERO ERROR!!
      2. Exact 2D 3x3 Plaquette (4-Clique Short-Loop) Kikuchi CVM:
         On a 3 x 3 x {0,1}^{d-2} plaquette P_{ij} (fiber G = 2^{d-2}), exact partition function of all valid
         independent sets on the 3x3 strong-product grid (weights in G*z):
           I_{3x3}(u) = 1 + 9 u + 16 u^2 + 8 u^3 + 1 u^4  (verified by brute force on 9-vertex king's graph!).
         Compare against the tree approximation of 4 cliques minus 4 dimers + 1 center cell!
    """
    F = float(2 ** (d - 1))
    K = float(2 ** d)
    G = float(2 ** (d - 2))

    # Exact H(C; rho) and H(F; rho) for clique (size K) and face (size F)
    def h_clique(rho: float, sz: float) -> float:
        p = sz * rho
        if p <= 0.0 or p >= 1.0:
            return -1e9
        return -p * math.log(rho) - (1.0 - p) * math.log(1.0 - p)

    # Exact 7-cycle tube entropy H_exact(T; rho) via exact fugacity saddle point u = F * z
    # <n_tube> = (7 u + 28 u^2 + 21 u^3) / (1 + 7 u + 14 u^2 + 7 u^3) == 7 * F * rho (in [0, 3))
    def h_tube_exact(rho: float) -> float:
        target = 7.0 * F * rho
        if target <= 0.0 or target >= 3.0 - 1e-12:
            return -1e9

        def gap(lu: float) -> float:
            u = math.exp(lu)
            num = 7.0 * u + 28.0 * (u ** 2) + 21.0 * (u ** 3)
            den = 1.0 + 7.0 * u + 14.0 * (u ** 2) + 7.0 * (u ** 3)
            return num / den - target

        lu = brentq(gap, -60.0, 40.0, xtol=1e-13)
        u = math.exp(lu)
        Z = 1.0 + 7.0 * u + 14.0 * (u ** 2) + 7.0 * (u ** 3)
        # Entropy of distribution over tube configurations (each occupied cell chooses 1 of F vertices -> +target*log(F)!)
        # Wait: since u = F*z, log Z_tube(z) - log(z) * <n> = log Z(u) - (lu - log F) * target!
        return math.log(Z) - (lu - math.log(F)) * target

    # Exact 3x3 plaquette entropy H_exact(P; rho) via I_{3x3}(u) = 1 + 9u + 16u^2 + 8u^3 + u^4, u = G*z
    # Target occupancy <n_P> = 9 * G * rho (in [0, 4))
    def h_plaq_exact(rho: float) -> float:
        target = 9.0 * G * rho
        if target <= 0.0 or target >= 4.0 - 1e-12:
            return -1e9

        def gap(lu: float) -> float:
            u = math.exp(lu)
            num = 9.0 * u + 32.0 * (u ** 2) + 24.0 * (u ** 3) + 4.0 * (u ** 4)
            den = 1.0 + 9.0 * u + 16.0 * (u ** 2) + 8.0 * (u ** 3) + (u ** 4)
            return num / den - target

        lu = brentq(gap, -60.0, 40.0, xtol=1e-13)
        u = math.exp(lu)
        Z = 1.0 + 9.0 * u + 16.0 * (u ** 2) + 8.0 * (u ** 3) + (u ** 4)
        return math.log(Z) - (lu - math.log(G)) * target

    # Exact dimer entropy H(D; rho) = 2 H(C; rho) - H(F; rho) (at conditional independence optimum)
    def s_bethe_direct(rho: float) -> float:
        return h_clique(rho, K) - (K - 1.0) * _h_bin(rho)

    def s_tube_cvm(rho: float) -> float:
        hc = h_clique(rho, K)
        hf = h_clique(rho, F)
        ht = h_tube_exact(rho)
        # Exact 1-axis normalized Kikuchi CVM (reduces to exact (1/7) H(C_7) at d=1!)
        # For d >= 2, each axis contributes (1/7)*(H_tube - (7 H_C - 7 H_F)); wait: scaling by 1/F normalizes per vertex
        # since a vertex sits in F tubes of axis j, wait: total tubes per vertex of axis j = 1/7!
        # Let's check: 7^{d-1} tubes / 7^d vertices = 1/7 tubes per vertex!
        return s_bethe_direct(rho) + (float(d) / 7.0) * (ht - (7.0 * hc - 7.0 * hf))

    def s_plaq_cvm(rho: float) -> float:
        # 2D 3x3 Plaquette Kikuchi cumulant: P - 4 D + 4 C - E = P - (4 C - 4 F + E)
        # Wait: since H(D) = 2 H(C) - H(F), P - 4 D + 4 C - E = H(P) - (4 H(C) - 4 H(F) + H(E))!
        # Check vertex count: 9G - (4*4G - 4*2G + 1*G) = 9G - (16 - 8 + 1)G = 0 EXACT!
        hc = h_clique(rho, K)
        hf = h_clique(rho, F)
        he = h_clique(rho, G)
        hp = h_plaq_exact(rho)
        n_pairs = float(d * (d - 1) // 2)
        # Weight 1 per plaquette (scaled by 1/(2^{d-2})? No: 1 plaquette per site per orientation pair -> n_pairs!)
        # Wait: check at d=2: G=1, n_pairs=1!
        # Check vertex count of s_bethe + 1*(P - 4C + 4F - E): 1 + 0 = 1!
        # Wait: at d=2, check if Delta_S_plaq > 0 or < 0 (loop inclusion-exclusion!)
        return s_bethe_direct(rho) + n_pairs * (hp - (4.0 * hc - 4.0 * hf + he))

    # Find zero-entropy threshold rho_* for Bethe, Tube-CVM, and Plaquette-CVM
    max_rho_tube = min(1.0 / K, 3.0 / (7.0 * F)) - 1e-12
    max_rho_plaq = min(1.0 / K, 4.0 / (9.0 * G)) - 1e-12

    def find_zero_root(fn, hi_lim: float) -> float:
        # Scan log-spaced grid from tiny rho up to hi_lim for sign change from + to -
        grid = np.geomspace(1e-8, hi_lim * 0.9999, 250)
        vals = [fn(float(r)) for r in grid]
        for i in range(len(grid) - 1):
            if vals[i] >= 0.0 and vals[i + 1] < 0.0:
                return float(brentq(fn, float(grid[i]), float(grid[i + 1]), xtol=1e-13))
        # If positive all the way to hi_lim, return hi_lim (saturated at clique/tube packing limit!)
        return float(hi_lim)

    rho_b = find_zero_root(s_bethe_direct, (1.0 / K) - 1e-12)
    rho_t = find_zero_root(s_tube_cvm, max_rho_tube)
    rho_p = find_zero_root(s_plaq_cvm, max_rho_plaq)

    # Also evaluate exact plaquette & tube loop cumulant AT min(rho_b, 0.99*max_rho) cleanly (no -1e9 sentinel!)
    rho_eval_tube = min(rho_b, 0.99 * max_rho_tube)
    delta_tube_at_rb = (s_tube_cvm(rho_b) - s_bethe_direct(rho_b)) if (rho_b < max_rho_tube) else None
    delta_plaq_at_rb = s_plaq_cvm(rho_b) - s_bethe_direct(rho_b)

    return {
        "d": d,
        "rho_bethe": rho_b,
        "rate_bethe": (float(7 ** d) * rho_b) ** (1.0 / float(d)),
        "rho_tube_cvm": rho_t,
        "rate_tube_cvm": (float(7 ** d) * rho_t) ** (1.0 / float(d)),
        "rho_plaq_cvm": rho_p,
        "rate_plaq_cvm": (float(7 ** d) * rho_p) ** (1.0 / float(d)),
        "delta_s_tube_at_bethe": float(delta_tube_at_rb) if delta_tube_at_rb is not None else None,
        "delta_s_tube_at_cap": float(s_tube_cvm(rho_eval_tube) - s_bethe_direct(rho_eval_tube)),
        "delta_s_plaq_at_bethe": float(delta_plaq_at_rb),
    }


# =============================================================================
# Section 2 & 3: Exact Contact Network, Kissing Laplacians, & Coupled Wall-Crossing Hessian
# =============================================================================

def load_core_words(path: Path) -> np.ndarray:
    lines = [l.strip() for l in path.read_text().splitlines() if l.strip()]
    n_expected = int(lines[0])
    words = [[int(x) for x in l.split()] for l in lines[1:]]
    assert len(words) == n_expected, f"Expected {n_expected} words in {path}, got {len(words)}"
    return np.asarray(words, dtype=np.int64)


def extract_contact_network(words: np.ndarray) -> Dict[str, Any]:
    """
    Exact vectorized extraction of ALL kissing contacts (|S(a,b)| == 1, Lee_j == 2),
    slack-0.5 single-axis contacts (|S(a,b)| == 1, Lee_j == 3), and codimension-2
    corner hinges (|S(a,b)| == 2, Lee_j == Lee_k == 2) on T_{3.5}^d!
    Memory-safe chunked uint8 scan (< 80 MB even for N=12,127, d=8).
    """
    N, d = words.shape
    w_u8 = words.astype(np.uint8)
    # Per-axis kissing edges (a, b, sign_j) and corner hinges (a, b, j, sj, k, sk)
    kiss_rows: List[List[int]] = [[] for _ in range(d)]
    kiss_cols: List[List[int]] = [[] for _ in range(d)]
    kiss_signs: List[List[int]] = [[] for _ in range(d)]
    # Near-wall metadata for coupled wall-crossing Hessian: store (a, b, j, sj, near_mask)
    kiss_pairs_a: List[np.ndarray] = []
    kiss_pairs_b: List[np.ndarray] = []
    kiss_axis: List[np.ndarray] = []
    kiss_sgn: List[np.ndarray] = []
    kiss_near_mask: List[np.ndarray] = []

    corner_pairs_a: List[np.ndarray] = []
    corner_pairs_b: List[np.ndarray] = []
    corner_j1: List[np.ndarray] = []
    corner_s1: List[np.ndarray] = []
    corner_j2: List[np.ndarray] = []
    corner_s2: List[np.ndarray] = []

    n_slack05 = 0
    chunk = 256 if N <= 5000 else 128

    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        # Only upper triangle b > a: slice b from i0..N
        # Signed cyclic difference in {-3,-2,-1,0,1,2,3}: ((a - b + 3) % 7) - 3
        diff_mod = (w_u8[i0:i1, None, :].astype(np.int8) - w_u8[None, i0:N, :].astype(np.int8)) % 7
        sdiff = np.where(diff_mod <= 3, diff_mod, diff_mod - 7)  # in {-3..3}, int8
        lee = np.abs(sdiff)  # in {0, 1, 2, 3}
        sep_cnt = np.sum(lee >= 2, axis=2)  # (B, N-i0)

        # Mask strictly upper triangle (b_global > a_global)
        B = i1 - i0
        a_local = np.arange(B)[:, None]
        b_local = np.arange(N - i0)[None, :]
        upper = b_local > a_local

        # 1. Single-separating pairs: sep_cnt == 1
        m1 = upper & (sep_cnt == 1)
        if np.any(m1):
            ra, rb = np.nonzero(m1)
            sd1 = sdiff[ra, rb, :]  # (K, d)
            l1 = lee[ra, rb, :]
            ax = np.argmax(l1 >= 2, axis=1)  # unique separating axis j
            val_ax = sd1[np.arange(len(ra)), ax]
            abs_ax = np.abs(val_ax)

            # Split into tight kissing (abs == 2) vs slack-0.5 (abs == 3)
            is_kiss = abs_ax == 2
            n_slack05 += int(np.sum(~is_kiss))
            if np.any(is_kiss):
                ka = ra[is_kiss] + i0
                kb = rb[is_kiss] + i0
                kax = ax[is_kiss]
                ksgn = np.where(val_ax[is_kiss] > 0, 1, -1).astype(np.int8)
                # Encode near-wall axes (lee == 1, i.e., d_k = 0.5) as signed bitmask or count
                # Actually store exact signed diff on all axes for coupled Hessian!
                k_sd = sd1[is_kiss]  # (M, d)
                # Pack near-wall bitmask (bit k set iff lee_k == 1)
                near_bits = np.zeros(len(ka), dtype=np.uint16)
                for j in range(d):
                    near_bits |= ((np.abs(k_sd[:, j]) == 1).astype(np.uint16) << j)
                kiss_pairs_a.append(ka.astype(np.int32))
                kiss_pairs_b.append(kb.astype(np.int32))
                kiss_axis.append(kax.astype(np.int8))
                kiss_sgn.append(ksgn)
                kiss_near_mask.append(near_bits)
                for j in range(d):
                    mj = kax == j
                    if np.any(mj):
                        kiss_rows[j].extend(ka[mj].tolist())
                        kiss_cols[j].extend(kb[mj].tolist())
                        kiss_signs[j].extend(ksgn[mj].tolist())

        # 2. Codimension-2 corner hinges: sep_cnt == 2 with BOTH separating coords at Lee == 2!
        m2 = upper & (sep_cnt == 2)
        if np.any(m2):
            ra, rb = np.nonzero(m2)
            l2 = lee[ra, rb, :]
            sd2 = sdiff[ra, rb, :]
            # Keep only tight corners where both separating axes have lee == 2
            both_tight = np.sum(l2 == 2, axis=1) == 2
            if np.any(both_tight):
                ca = ra[both_tight] + i0
                cb = rb[both_tight] + i0
                csd = sd2[both_tight]
                # Find the two axes with |csd| == 2
                mask_2 = np.abs(csd) == 2
                idx_pair = np.nonzero(mask_2)[1].reshape(-1, 2)
                j1 = idx_pair[:, 0]
                j2 = idx_pair[:, 1]
                s1 = np.where(csd[np.arange(len(ca)), j1] > 0, 1, -1).astype(np.int8)
                s2 = np.where(csd[np.arange(len(ca)), j2] > 0, 1, -1).astype(np.int8)
                corner_pairs_a.append(ca.astype(np.int32))
                corner_pairs_b.append(cb.astype(np.int32))
                corner_j1.append(j1.astype(np.int8))
                corner_s1.append(s1)
                corner_j2.append(j2.astype(np.int8))
                corner_s2.append(s2)

    ka_all = np.concatenate(kiss_pairs_a) if kiss_pairs_a else np.zeros(0, dtype=np.int32)
    kb_all = np.concatenate(kiss_pairs_b) if kiss_pairs_b else np.zeros(0, dtype=np.int32)
    kax_all = np.concatenate(kiss_axis) if kiss_axis else np.zeros(0, dtype=np.int8)
    ksgn_all = np.concatenate(kiss_sgn) if kiss_sgn else np.zeros(0, dtype=np.int8)
    knear_all = np.concatenate(kiss_near_mask) if kiss_near_mask else np.zeros(0, dtype=np.uint16)

    ca_all = np.concatenate(corner_pairs_a) if corner_pairs_a else np.zeros(0, dtype=np.int32)
    cb_all = np.concatenate(corner_pairs_b) if corner_pairs_b else np.zeros(0, dtype=np.int32)
    cj1_all = np.concatenate(corner_j1) if corner_j1 else np.zeros(0, dtype=np.int8)
    cs1_all = np.concatenate(corner_s1) if corner_s1 else np.zeros(0, dtype=np.int8)
    cj2_all = np.concatenate(corner_j2) if corner_j2 else np.zeros(0, dtype=np.int8)
    cs2_all = np.concatenate(corner_s2) if corner_s2 else np.zeros(0, dtype=np.int8)

    return {
        "N": N,
        "d": d,
        "n_kiss_total": int(len(ka_all)),
        "n_slack05_total": int(n_slack05),
        "n_corner_hinges": int(len(ca_all)),
        "kiss_rows": kiss_rows,
        "kiss_cols": kiss_cols,
        "kiss_signs": kiss_signs,
        "ka": ka_all,
        "kb": kb_all,
        "kax": kax_all,
        "ksgn": ksgn_all,
        "knear": knear_all,
        "ca": ca_all,
        "cb": cb_all,
        "cj1": cj1_all,
        "cs1": cs1_all,
        "cj2": cj2_all,
        "cs2": cs2_all,
    }


def analyze_axis_laplacians_and_coupled_hessian(
    name: str,
    words: np.ndarray,
    net: Dict[str, Any],
    compute_coupled_modes: bool = True,
    n_modes: int = 10,
) -> Dict[str, Any]:
    """
    1. For each coordinate axis j = 0..d-1:
       Build sparse N x N kissing Laplacian L_j, compute exact connected components
       (collective sliding zero-modes!), rattler count, and Fiedler soft-mode lambda_2(L_j).
    2. Build coupled multi-coordinate wall-crossing Hessian H_wall (Nd x Nd) coupling
       tight kissing contacts (weight 1.0) with codimension-2 corner hinges (weight 0.5)
       and near-wall coordinate gradients (weight eps_wall = 0.15), and extract lowest
       collective soft modes orthogonal to global translations via deterministic ARPACK!
    """
    N, d = words.shape
    rng = np.random.default_rng(3500 + d)
    axis_stats: List[Dict[str, Any]] = []
    zero_mode_clusters: List[Dict[str, Any]] = []

    for j in range(d):
        rows = np.asarray(net["kiss_rows"][j], dtype=np.int32)
        cols = np.asarray(net["kiss_cols"][j], dtype=np.int32)
        m_e = len(rows)
        if m_e > 0:
            adj = sp.coo_matrix(
                (np.ones(2 * m_e, dtype=np.float64), (np.concatenate([rows, cols]), np.concatenate([cols, rows]))),
                shape=(N, N),
            ).tocsr()
        else:
            adj = sp.csr_matrix((N, N), dtype=np.float64)
        deg = np.asarray(adj.sum(axis=1)).ravel()
        n_rattlers = int(np.sum(deg == 0))
        n_comp, labels = connected_components(adj, directed=False)
        comp_sizes = Counter(labels.tolist())
        top_comps = sorted(comp_sizes.items(), key=lambda kv: -kv[1])

        # Record ALL non-giant sliding zero-mode clusters (store up to 40 clusters with full size histogram!)
        non_giant = [(cid, sz) for cid, sz in top_comps[1:] if sz >= 1]
        for cid, sz in non_giant[:35]:
            members = np.where(labels == cid)[0].tolist()
            zero_mode_clusters.append({
                "axis": j,
                "cluster_size": int(sz),
                "sample_indices": members[:12],
                "all_indices": members if sz <= 400 else members[:400],
            })

        # Compute Fiedler eigenvalue lambda_2 on the giant connected component of G_j!
        giant_id, giant_sz = top_comps[0]
        lam2 = 0.0
        pr_fiedler = 0.0
        if giant_sz >= 4:
            g_idx = np.where(labels == giant_id)[0]
            sub_adj = adj[g_idx, :][:, g_idx]
            sub_deg = np.asarray(sub_adj.sum(axis=1)).ravel()
            L_sub = sp.diags(sub_deg) - sub_adj
            # Shift-invert around sigma = -1e-4 or smallest algebraic via eigsh(which="SA")
            # For sparse SPD + 1 null vector, shift-invert sigma = -1e-3 is super fast and exact!
            v0 = rng.standard_normal(giant_sz)
            k_req = min(4, giant_sz - 2)
            evals, evecs = eigsh(L_sub, k=k_req, sigma=-1e-3, which="LM", v0=v0, tol=1e-7)
            ord_e = np.argsort(evals)
            evals, evecs = evals[ord_e], evecs[:, ord_e]
            # First eigenvalue is ~0 (constant vector); second is Fiedler lambda_2!
            lam2 = float(max(0.0, evals[1]))
            fv = evecs[:, 1]
            pr_fiedler = float((np.sum(fv ** 2) ** 2) / (giant_sz * np.sum(fv ** 4)))

        axis_stats.append({
            "axis": j,
            "n_kiss_edges": int(m_e),
            "mean_kiss_deg": float(np.mean(deg)),
            "n_rattlers": n_rattlers,
            "n_components": int(n_comp),
            "n_zero_modes_non_trivial": int(n_comp - 1),
            "giant_comp_size": int(giant_sz),
            "second_comp_size": int(top_comps[1][1]) if len(top_comps) > 1 else 0,
            "giant_fiedler_lambda2": lam2,
            "fiedler_participation_ratio": pr_fiedler,
        })

    # Build coupled multi-coordinate wall-crossing Hessian H_wall (Nd x Nd):
    # Each kissing contact (a,b) on axis j with near-wall axes k in knear contributes:
    #   g = s_j (e_{a,j} - e_{b,j}) + eps_wall * sum_{k in near} s_k (e_{a,k} - e_{b,k})
    # Each tight codimension-2 corner hinge (a,b) on (j1, j2) contributes:
    #   g_corner = 0.5 * (s1 (e_{a,j1} - e_{b,j1}) + s2 (e_{a,j2} - e_{b,j2}))
    # Build incidence matrix B_inc (M_rows x Nd), then H_wall = B_inc^T B_inc (guaranteed exact PSD!)
    coupled_modes: List[Dict[str, Any]] = []
    escape_vectors_raw: List[np.ndarray] = []

    if compute_coupled_modes:
        Nd = N * d
        ka, kb, kax, ksgn, knear = net["ka"], net["kb"], net["kax"], net["ksgn"], net["knear"]
        ca, cb, cj1, cs1, cj2, cs2 = net["ca"], net["cb"], net["cj1"], net["cs1"], net["cj2"], net["cs2"]

        eps_wall = 0.15
        # Compute exact signed diff for kissing pairs on their near axes
        # Vectorized incidence triplets (row_id, col_id, val)
        inc_r: List[np.ndarray] = []
        inc_c: List[np.ndarray] = []
        inc_v: List[np.ndarray] = []
        row_offset = 0

        # 1. Kissing contacts + near-wall couplings
        M_k = len(ka)
        if M_k > 0:
            r_ids = np.arange(M_k, dtype=np.int32)
            # Primary axis j
            inc_r.extend([r_ids, r_ids])
            inc_c.extend([ka * d + kax, kb * d + kax])
            inc_v.extend([ksgn.astype(np.float64), -ksgn.astype(np.float64)])

            # Near-wall axes (lee == 1 => signed diff in {+1, -1})
            diff_k = (words[ka] - words[kb]) % 7
            sdiff_k = np.where(diff_k <= 3, diff_k, diff_k - 7)
            for j in range(d):
                has_near = ((knear >> j) & 1) != 0
                if np.any(has_near):
                    rn = r_ids[has_near]
                    sn = np.where(sdiff_k[has_near, j] > 0, eps_wall, -eps_wall)
                    inc_r.extend([rn, rn])
                    inc_c.extend([ka[has_near] * d + j, kb[has_near] * d + j])
                    inc_v.extend([sn, -sn])
            row_offset += M_k

        # 2. Codimension-2 corner hinges (exact wall-crossing junctions!)
        M_c = len(ca)
        if M_c > 0:
            r_ids = np.arange(row_offset, row_offset + M_c, dtype=np.int32)
            w_c = 0.5
            inc_r.extend([r_ids, r_ids, r_ids, r_ids])
            inc_c.extend([ca * d + cj1, cb * d + cj1, ca * d + cj2, cb * d + cj2])
            inc_v.extend([
                w_c * cs1.astype(np.float64),
                -w_c * cs1.astype(np.float64),
                w_c * cs2.astype(np.float64),
                -w_c * cs2.astype(np.float64),
            ])
            row_offset += M_c

        B_inc = sp.coo_matrix(
            (np.concatenate(inc_v), (np.concatenate(inc_r), np.concatenate(inc_c))),
            shape=(row_offset, Nd),
        ).tocsr()
        H_wall = (B_inc.T @ B_inc).tocsc()

        # Add rank-d projector penalty on the d global translation modes so ARPACK returns ONLY internal modes!
        # Wait: instead of making H_wall dense, compute k = d + n_modes smallest eigenvalues via shift-invert
        # sigma = -1e-4, then project out the d global translation modes and keep the lowest nontrivial internal modes!
        # For d=6 (Nd=6654) and d=7 (Nd=25802), sparse LU via SuperLU in shift-invert is fast;
        # check nnz of H_wall to ensure low memory (< 300 MB)!
        k_eig = min(d + n_modes + 4, Nd - 2)
        v0 = rng.standard_normal(Nd)
        if Nd <= 10000:
            evals, evecs = eigsh(H_wall, k=k_eig, sigma=-1e-3, which="LM", v0=v0, tol=1e-6)
        else:
            # For large Nd (d=7: 25,802), avoid dense LU fill-in by using standard Lanczos (which="SM" / "SA")
            # on H_wall + tiny regularization? Better: shift-invert with sparse LU on d=7 has moderate fill,
            # OR use exact matrix-free LinearOperator projecting out global translations with which="SA"!
            # Check: eigsh(which="SA", maxiter=4000) uses ZERO LU fill-in (< 30 MB RAM!!)!
            evals, evecs = eigsh(H_wall, k=k_eig, which="SA", v0=v0, tol=1e-5, maxiter=4000)

        ord_e = np.argsort(evals)
        evals, evecs = evals[ord_e], evecs[:, ord_e]

        # Build orthonormal global-translation basis T_glob (Nd x d)
        T_glob = np.zeros((Nd, d), dtype=np.float64)
        for j in range(d):
            T_glob[j::d, j] = 1.0 / math.sqrt(float(N))

        for idx in range(len(evals)):
            v = evecs[:, idx].copy()
            # Project out global translation
            v -= T_glob @ (T_glob.T @ v)
            nrm = float(np.linalg.norm(v))
            if nrm < 0.25:
                continue  # pure global translation mode
            v /= nrm
            lam_internal = float(v @ (H_wall @ v))
            V_mat = v.reshape(N, d)
            axis_energy = np.sum(V_mat ** 2, axis=0)
            p_energy = np.sum(V_mat ** 2, axis=1)
            pr = float((np.sum(p_energy) ** 2) / (N * np.sum(p_energy ** 2)))
            # Top moving particles
            top_p = np.argsort(p_energy)[::-1][:16]
            # Measure cross-axis entropy (effective number of coupled axes)
            ae_pos = axis_energy[axis_energy > 1e-12]
            eff_axes = float(math.exp(-np.sum(ae_pos * np.log(ae_pos))))
            coupled_modes.append({
                "mode_id": len(coupled_modes),
                "eigenvalue": lam_internal,
                "participation_ratio": pr,
                "effective_coupled_axes": eff_axes,
                "axis_energy_frac": [float(x) for x in axis_energy],
                "top_particles": [int(p) for p in top_p],
                "top_displacements": [[float(x) for x in V_mat[p]] for p in top_p[:8]],
            })
            escape_vectors_raw.append(V_mat)
            if len(coupled_modes) >= n_modes:
                break

    return {
        "name": name,
        "N": N,
        "d": d,
        "axis_laplacians": axis_stats,
        "zero_mode_clusters": zero_mode_clusters,
        "coupled_soft_modes": coupled_modes,
        "_escape_vectors_raw": escape_vectors_raw,
    }


# =============================================================================
# Section 4: Active Continuous T_{3.5}^d Soft-Mode Flow, Wall-Crossing Flip,
#            R14-2 Void Opening, & Exact Floor-Snap Basin Verification!
# =============================================================================

def slice_histogram_5d(words: np.ndarray, slice_axes: Tuple[int, ...]) -> Dict[str, int]:
    """Compute exact 5D-slice size histogram (for comparing against R15-2's 367-peeling family!)."""
    counts = Counter(tuple(int(row[a]) for a in slice_axes) for row in words)
    hist = Counter(counts.values())
    total_slices = 7 ** len(slice_axes)
    n_empty = total_slices - len(counts)
    out = {"0": n_empty}
    for sz in sorted(hist):
        out[str(sz)] = int(hist[sz])
    return out


def compute_exact_void_cells_d6(words: np.ndarray) -> Tuple[int, np.ndarray]:
    """Exact unit-cell void map on Z_7^6 (7^6 = 117,649 cells): cell c is void iff no word covers c via x - {0,1}^6."""
    N, d = words.shape
    assert d == 6
    pows = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
    shifts = np.array(list(np.ndindex(*([2] * d))), dtype=np.int64)  # 64 shifts in {0,1}^6
    cov = np.zeros(7 ** d, dtype=bool)
    for i0 in range(0, N, 256):
        blk = words[i0 : min(N, i0 + 256)]
        cells = (((blk[:, None, :] - shifts[None, :, :]) % 7) @ pows).ravel()
        cov[cells] = True
    n_void = int(np.sum(~cov))
    return n_void, cov


def test_soft_mode_push_and_snap(
    words: np.ndarray,
    escape_vecs: List[np.ndarray],
    zero_clusters: List[Dict[str, Any]],
    net: Dict[str, Any],
    slice_axes: Tuple[int, ...],
) -> Dict[str, Any]:
    """
    Test continuous T_{3.5}^d displacements X(t) = (X_0 + t * V_norm) mod 3.5 along
    coupled soft modes AND sliding zero-modes:
      - Start from strictly centered continuous core X_0 = (words + 0.25) / 2.0 in T_{3.5}^d
        (exact L_inf >= 1.0, snaps losslessly to words via floor(2*X_0) mod 7!).
      - For each escape vector V (scaled to max|V_{i,j}| = 1.0):
        Search exact collision-free step t in [0.05, 0.75] (checking exact L_inf >= 1.0 on ALL pairs
        OR fast chunked check), count wall-crossing coordinate flips (pairs whose unique separating
        axis j changes!), snap via floor(2*X) mod 7, verify ZERO edges via referee_audit_kit,
        and check:
          (a) Hamming distance from original core,
          (b) Non-maximality (can ANY vertex in Z_7^d be added to the snapped set?!),
          (c) Slice-histogram change vs R15-2's 367-peeling family!
    """
    N, d = words.shape
    X0 = (words.astype(np.float64) + 0.25) / 2.0  # in [0.125, 3.125] subset [0, 3.5)
    base_hist = slice_histogram_5d(words, slice_axes)

    # Precompute fast neighbor candidate pairs (pairs with max_j |u_j - v_j| <= 3? Actually check ALL pairs
    # in chunks for exactness — for d=6 (N=1109), 1109x1109x6 float64 is only 58 MB total, < 15 ms per check!!).
    def check_min_linf_fast(X: np.ndarray) -> float:
        Xm = np.mod(X, 3.5)
        min_d = 3.5
        chunk = 256
        for i0 in range(0, N, chunk):
            i1 = min(N, i0 + chunk)
            diff = np.abs(Xm[i0:i1, None, :] - Xm[None, :, :])
            cyc = np.minimum(diff, 3.5 - diff)
            linf = np.max(cyc, axis=2)
            for r in range(i1 - i0):
                linf[r, i0 + r] = 3.5
            m_blk = float(np.min(linf))
            if m_blk < min_d:
                min_d = m_blk
        return min_d

    # Count wall-crossing flips on kissing pairs (ka, kb, kax)
    ka, kb, kax = net["ka"], net["kb"], net["kax"]

    def count_wall_flips(X: np.ndarray) -> int:
        if len(ka) == 0:
            return 0
        Xm = np.mod(X, 3.5)
        diff = np.abs(Xm[ka] - Xm[kb])
        cyc = np.minimum(diff, 3.5 - diff)
        old_sep = cyc[np.arange(len(ka)), kax]
        # A wall-crossing flip occurs when old separating axis drops < 1.0 while another axis rises >= 1.0!
        other_max = np.max(np.where(np.arange(d)[None, :] == kax[:, None], -1.0, cyc), axis=1)
        return int(np.sum((old_sep < 1.0 - 1e-9) & (other_max >= 1.0 - 1e-9)))

    mode_tests: List[Dict[str, Any]] = []
    # Test top 6 coupled soft modes + 2 linear combinations + zero-mode slides (if any)!
    candidates: List[Tuple[str, np.ndarray]] = []
    for mi, V in enumerate(escape_vecs[:6]):
        mx = float(np.max(np.abs(V)))
        if mx > 1e-12:
            candidates.append((f"soft_mode_{mi}", V / mx))
    if len(escape_vecs) >= 2:
        V01 = escape_vecs[0] / max(1e-12, float(np.max(np.abs(escape_vecs[0])))) + escape_vecs[1] / max(1e-12, float(np.max(np.abs(escape_vecs[1]))))
        candidates.append(("combo_mode_0_plus_1", V01 / float(np.max(np.abs(V01)))))
        V01m = escape_vecs[0] / max(1e-12, float(np.max(np.abs(escape_vecs[0])))) - escape_vecs[1] / max(1e-12, float(np.max(np.abs(escape_vecs[1]))))
        candidates.append(("combo_mode_0_minus_1", V01m / float(np.max(np.abs(V01m)))))

    # Add exact sliding zero-mode cluster vectors (in ker(L_slice)!) testing 1, 8, and all 32 clusters simultaneously!
    slice_clusters = [c for c in zero_clusters if c["axis"] in slice_axes]
    for n_cl, lbl in [(1, "zero_mode_1_cluster"), (8, "zero_mode_8_clusters"), (len(slice_clusters), "zero_mode_all_clusters")]:
        if n_cl > 0 and len(slice_clusters) >= n_cl:
            Vz = np.zeros((N, d), dtype=np.float64)
            for cl in slice_clusters[:n_cl]:
                Vz[cl["all_indices"], cl["axis"]] = 1.0
            candidates.append((lbl, Vz))

    best_non_slice_witness = None
    for cname, V_unit in candidates:
        # Binary search maximal collision-free amplitude t_max in [0, 1.0] (both + and - signs!)
        best_t = 0.0
        best_sgn = 1.0
        best_flips = 0
        for sgn in (1.0, -1.0):
            # First scan coarse grid to find largest valid step (note: valid region can be non-convex due to wall crossings!)
            valid_ts = []
            for t_try in [0.05, 0.12, 0.20, 0.30, 0.40, 0.50, 0.60, 0.75]:
                X_try = np.mod(X0 + sgn * t_try * V_unit, 3.5)
                ml = check_min_linf_fast(X_try)
                if ml >= 1.0 - 1e-10:
                    valid_ts.append(t_try)
            # Also binary search local collision-free ceiling from 0
            lo, hi = 0.0, 0.60
            for _ in range(14):
                mid = 0.5 * (lo + hi)
                if check_min_linf_fast(np.mod(X0 + sgn * mid * V_unit, 3.5)) >= 1.0 - 1e-10:
                    lo = mid
                else:
                    hi = mid
            t_cand = max([lo] + valid_ts)
            flips = count_wall_flips(np.mod(X0 + sgn * t_cand * V_unit, 3.5))
            if (flips > best_flips) or (flips == best_flips and t_cand > best_t):
                best_t = t_cand
                best_sgn = sgn
                best_flips = flips

        X_best = np.mod(X0 + best_sgn * best_t * V_unit, 3.5)
        snapped = (np.floor(np.mod(2.0 * X_best, 7.0)).astype(np.int64)) % 7
        # Verify exact 0-edge validity via referee_audit_kit on ANY non-trivial move (or always for d=6!)
        changed_words = int(np.sum(np.any(snapped != words, axis=1)))
        hist_new = slice_histogram_5d(snapped, slice_axes)
        slice_broken = (hist_new != base_hist)
        snap_valid = True
        if changed_words > 0 or d == 6:
            snap_audit = rak.verify_continuous_torus_snap_exact(X_best.tolist(), period=3.5)
            snap_valid = bool(snap_audit["valid_snapped_c7"])
            assert snap_valid, f"Snap failed exact 0-edge audit on {cname}!"

        # Check maximality on d=6 (7^6 = 117,649 vertices: check if ANY uncovered vertex can be added!)
        addable_count = None
        if d == 6 and changed_words > 0:
            # A vertex v can be added iff v is not within Lee distance <= 1 of any word in snapped!
            pows = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
            nb_shifts = np.array(list(np.ndindex(*([3] * d))), dtype=np.int64) - 1  # 729 closed-nbr shifts
            blocked = np.zeros(7 ** d, dtype=bool)
            for i0 in range(0, N, 128):
                blk = snapped[i0 : min(N, i0 + 128)]
                nbrs = (((blk[:, None, :] + nb_shifts[None, :, :]) % 7) @ pows).ravel()
                blocked[nbrs] = True
            addable_count = int(np.sum(~blocked))

        mode_tests.append({
            "candidate": cname,
            "best_sign": best_sgn,
            "t_max_collision_free": best_t,
            "wall_crossing_flips": best_flips,
            "changed_words_after_snap": changed_words,
            "exact_snap_valid": snap_valid,
            "slice_histogram_changed": slice_broken,
            "new_slice_histogram": hist_new if slice_broken else None,
            "addable_vertices_d6": addable_count,
        })
        if slice_broken and best_non_slice_witness is None:
            best_non_slice_witness = snapped.tolist()

    return {
        "base_slice_histogram": base_hist,
        "mode_push_tests": mode_tests,
        "found_non_slice_snapped_basin": bool(best_non_slice_witness is not None),
    }


def run_kikuchi_soft_pocket_escape_d6(words: np.ndarray, escape_vecs: List[np.ndarray]) -> Dict[str, Any]:
    """
    Active Option 2 Kikuchi + Soft-Mode Pocket Re-Packing Probe on core_d6_1109:
      1. Identify the highest-amplitude soft-mode pocket P (k=6..12 particles with highest collective
         soft-mode displacement in mode 0 / mode 1, explicitly spanning multiple 5D slices!).
      2. Compute exact void-neighborhood candidates freed by removing P (vertices in Z_7^6 non-adjacent
         to all words in core minus P).
      3. Run exact greedy + CP-SAT MWIS on the freed pocket graph to test:
         - Can we insert > |P| particles (beating 1,109)?
         - Or insert == |P| particles in a DISTINCT non-slice basin (escaping R15-2's 367-peeling
           histogram `{0: 3, 8: 1, 359: 1, 367: 2}`)?
      4. Verify EVERY discovered packing via zero-float referee_audit_kit.verify_c7_witness_zero_float!
    """
    N, d = words.shape
    assert d == 6 and N == 1109
    pows = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
    nb_shifts = np.array(list(np.ndindex(*([3] * d))), dtype=np.int64) - 1  # 729 closed-nbr shifts

    # Precompute blocker count for every vertex in Z_7^6 (7^6 = 117,649)
    block_cnt = np.zeros(7 ** d, dtype=np.int16)
    for i0 in range(0, N, 128):
        blk = words[i0 : min(N, i0 + 128)]
        nbrs = (((blk[:, None, :] + nb_shifts[None, :, :]) % 7) @ pows).ravel()
        np.add.at(block_cnt, nbrs, 1)

    n_void_base, _ = compute_exact_void_cells_d6(words)
    # Count exact 1-blocker and 2-blocker candidate cells (Kikuchi cavity susceptibility!)
    n_0blk = int(np.sum(block_cnt == 0))
    n_1blk = int(np.sum(block_cnt == 1))
    n_2blk = int(np.sum(block_cnt == 2))
    n_3blk = int(np.sum(block_cnt == 3))
    assert n_0blk == 0, "core_d6_1109 is maximal!"

    base_hist = slice_histogram_5d(words, (5,))
    pocket_trials: List[Dict[str, Any]] = []
    non_slice_basins: List[Dict[str, Any]] = []

    # Test top 4 soft modes with pocket sizes k = 8, 12, 16 (deterministic!)
    from ortools.sat.python import cp_model

    for mi in range(min(4, len(escape_vecs))):
        p_amp = np.sum(escape_vecs[mi] ** 2, axis=1)
        ranked = np.argsort(p_amp)[::-1]
        for k_rm in (8, 12, 16):
            rm_idx = ranked[:k_rm]
            rm_words = words[rm_idx]
            # Subtract their closed neighborhoods from block_cnt
            bc_new = block_cnt.copy()
            nbrs_rm = (((rm_words[:, None, :] + nb_shifts[None, :, :]) % 7) @ pows).ravel()
            np.add.at(bc_new, nbrs_rm, -1)
            freed_codes = np.where(bc_new == 0)[0]
            # Decode freed_codes to Z_7^6
            freed_w = np.column_stack([(freed_codes // pows[j]) % 7 for j in range(d)]).astype(np.int64)
            M_f = len(freed_w)

            # Build exact conflict graph on freed_w (M_f is typically 15..90!)
            diff = (freed_w[:, None, :] - freed_w[None, :, :]) % 7
            lee = np.minimum(diff, 7 - diff)
            adj_f = np.all(lee <= 1, axis=2)
            np.fill_diagonal(adj_f, False)

            # Solve exact MWIS on freed_w via single-threaded CP-SAT (with deterministic objective perturbation
            # encouraging non-slice x_5 diversity to escape R15-2's 367-peeling lock!)
            model = cp_model.CpModel()
            xv = [model.NewBoolVar(f"y_{i}") for i in range(M_f)]
            for i in range(M_f):
                for j in range(i + 1, M_f):
                    if adj_f[i, j]:
                        model.Add(xv[i] + xv[j] <= 1)
            # First maximize exact cardinality!
            model.Maximize(sum(xv))
            solver = cp_model.CpSolver()
            solver.parameters.num_search_workers = 1
            solver.parameters.max_time_in_seconds = 1.0
            st = solver.Solve(model)
            assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
            best_add = int(round(solver.ObjectiveValue()))

            # Now test if there is a DIFFERENT (or non-slice!) packing of size == best_add by penalizing original rm_codes
            rm_code_set = set((rm_words @ pows).tolist())
            is_orig = [1 if int(c) in rm_code_set else 0 for c in freed_codes]
            # Also reward occupying empty x_5 slices (where base has 0 or 8 words!)
            slice_cnt_base = Counter(int(w[5]) for w in words)
            empty_bonus = [3 if slice_cnt_base[int(freed_w[i, 5])] <= 8 else 0 for i in range(M_f)]
            model.Add(sum(xv) == best_add)
            model.Maximize(sum((10 * (1 - is_orig[i]) + empty_bonus[i]) * xv[i] for i in range(M_f)))
            st2 = solver.Solve(model)
            assert st2 in (cp_model.OPTIMAL, cp_model.FEASIBLE)
            chosen = [i for i in range(M_f) if solver.Value(xv[i]) == 1]

            keep_mask = np.ones(N, dtype=bool)
            keep_mask[rm_idx] = False
            new_words = np.vstack([words[keep_mask], freed_w[chosen]])
            new_n = int(len(new_words))
            new_hist = slice_histogram_5d(new_words, (5,))
            n_replaced = int(sum(1 - is_orig[i] for i in chosen))

            # Exact zero-float 0-edge verification via referee_audit_kit!
            ver = rak.verify_c7_witness_zero_float(new_words.tolist())
            assert ver["valid"] and ver["n_words"] == new_n

            trial = {
                "mode_id": mi,
                "k_removed": k_rm,
                "freed_candidates": M_f,
                "best_repack_added": best_add,
                "new_size": new_n,
                "n_distinct_replaced": n_replaced,
                "exact_zero_float_valid": True,
                "slice_histogram_changed": bool(new_hist != base_hist),
                "new_slice_histogram": new_hist,
            }
            pocket_trials.append(trial)
            if new_hist != base_hist or new_n > N:
                non_slice_basins.append({
                    "mode_id": mi,
                    "k_removed": k_rm,
                    "new_size": new_n,
                    "n_distinct_replaced": n_replaced,
                    "new_slice_histogram": new_hist,
                    "replaced_words": freed_w[chosen].tolist(),
                })

    return {
        "base_void_cells": n_void_base,
        "blocker_census_d6": {"blk0": n_0blk, "blk1": n_1blk, "blk2": n_2blk, "blk3": n_3blk},
        "base_slice_histogram_x5": base_hist,
        "pocket_trials": pocket_trials,
        "n_non_slice_basins_found": len(non_slice_basins),
        "sample_non_slice_basins": non_slice_basins[:4],
    }


# =============================================================================
# Main Execution
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Plane 4 — Hypothesis P4-H3.v1: Short-Loop Kikuchi CVM & Jamming Soft-Mode Physics")
    print("  (Strictly Option 2 Generator — NEVER Claimed as Upper Bound)")
    print("=" * 78)

    # 1. Non-Tree Short-Loop Kikuchi CVM vs F229 Bethe (d=2..10)
    print("\n[1] Non-Tree Short-Loop Kikuchi CVM vs F229 Clique-Bethe (Option 2 Heuristic ONLY):")
    cvm_rows = []
    for d in range(2, 11):
        rb = solve_f229_clique_bethe(d)
        rc = solve_kikuchi_c7_tube_and_plaquette_cvm(d)
        assert abs(rb["rate_bethe"] - rc["rate_bethe"]) < 1e-4
        cvm_rows.append(rc)
        dt_str = f"{rc['delta_s_tube_at_bethe']:+.3e}" if rc["delta_s_tube_at_bethe"] is not None else "saturated(rho_b>3/7F)"
        print(f"  d={d:2d}: Bethe(F229)={rc['rate_bethe']:.5f} | "
              f"7-Cycle-Tube CVM={rc['rate_tube_cvm']:.5f} (dS={dt_str}) | "
              f"3x3-Plaq CVM={rc['rate_plaq_cvm']:.5f} (dS={rc['delta_s_plaq_at_bethe']:+.3e})")

    # 2. Load & exact-verify core_d6_1109, core_d7_3686, core_d8_12127
    print("\n[2] Exact Contact Network, Kissing Laplacians, & Coupled Soft-Mode Diagnostics (d=6,7,8):")
    core_specs = [
        ("core_d6_1109", CORE_DIR / "core_d6_1109.txt", (5,), True, 10),
        ("core_d7_3686", CORE_DIR / "core_d7_3686.txt", (5, 6), True, 8),
        ("core_d8_12127", CORE_DIR / "core_d8_12127.txt", (0, 1, 2), False, 0),
    ]

    core_reports: Dict[str, Any] = {}
    handoff_payload: Dict[str, Any] = {
        "source": "@theorist-spectrum-dual (Plane 4, P4-H3.v1)",
        "target": "@geometer-e8-torus (Plane 3, P3-H3.v1)",
        "note": "Actionable T_{3.5}^d kissing zero-mode clusters, coupled wall-crossing soft modes, and non-slice escape basins.",
        "cores": {},
    }

    d6_words_ref = None
    d6_vecs_ref = None

    for cname, cpath, slice_axes, do_coupled, n_modes in core_specs:
        t_c = time.perf_counter()
        words = load_core_words(cpath)
        ver = rak.verify_c7_witness_zero_float(words.tolist())
        assert ver["valid"], f"Core {cname} failed exact 0-edge verification!"

        net = extract_contact_network(words)
        diag = analyze_axis_laplacians_and_coupled_hessian(
            cname, words, net, compute_coupled_modes=do_coupled, n_modes=n_modes
        )
        escape_vecs = diag.pop("_escape_vectors_raw")

        print(f"\n  --- {cname} (N={net['N']}, d={net['d']}, 0-edge VERIFIED) ---")
        print(f"      Tight kissing={net['n_kiss_total']:,}, slack-0.5={net['n_slack05_total']:,}, "
              f"codim-2 corner hinges={net['n_corner_hinges']:,}")
        for ax in diag["axis_laplacians"]:
            tag = " [SLICE-AXIS]" if ax["axis"] in slice_axes else ""
            print(f"      axis {ax['axis']}: edges={ax['n_kiss_edges']:6d}, deg={ax['mean_kiss_deg']:5.2f}, "
                  f"comps={ax['n_components']:3d} (zero-modes={ax['n_zero_modes_non_trivial']:3d}, rattlers={ax['n_rattlers']:3d}), "
                  f"giant={ax['giant_comp_size']:5d}, lam2={ax['giant_fiedler_lambda2']:.5f}{tag}")

        push_res = None
        if do_coupled and escape_vecs:
            print(f"      Coupled Wall-Crossing Soft Modes (lowest {len(diag['coupled_soft_modes'])}):")
            for cm in diag["coupled_soft_modes"][:5]:
                ae_s = ",".join(f"{x:.2f}" for x in cm["axis_energy_frac"])
                print(f"        mode {cm['mode_id']}: lam={cm['eigenvalue']:.5f}, PR={cm['participation_ratio']:.4f}, "
                      f"eff_axes={cm['effective_coupled_axes']:.2f} [{ae_s}]")
            if net["d"] == 6:
                push_res = test_soft_mode_push_and_snap(words, escape_vecs, diag["zero_mode_clusters"], net, slice_axes)
                for pt in push_res["mode_push_tests"]:
                    if pt["candidate"].startswith("soft_mode_0") or pt["candidate"].startswith("soft_mode_1") or pt["candidate"].startswith("zero_mode"):
                        print(f"        push {pt['candidate']:22s}: t_max={pt['t_max_collision_free']:.4f}, "
                              f"wall_flips={pt['wall_crossing_flips']:3d}, snapped_chg={pt['changed_words_after_snap']:3d}, "
                              f"slice_brk={pt['slice_histogram_changed']}, addable={pt['addable_vertices_d6']}")
                d6_words_ref = words
                d6_vecs_ref = escape_vecs

        # Export top wall-crossing hinge pairs & soft modes for Plane 3
        top_hinges = []
        if len(net["ca"]) > 0:
            # Prefer hinges involving a slice axis + a core axis!
            sa_set = set(slice_axes)
            cross_mask = np.array([
                ((int(j1) in sa_set) != (int(j2) in sa_set))
                for j1, j2 in zip(net["cj1"].tolist(), net["cj2"].tolist())
            ], dtype=bool)
            c_idx = np.where(cross_mask)[0][:64]
            if len(c_idx) == 0:
                c_idx = np.arange(min(64, len(net["ca"])))
            for idx in c_idx:
                a_i, b_i = int(net["ca"][idx]), int(net["cb"][idx])
                top_hinges.append({
                    "a": a_i,
                    "b": b_i,
                    "word_a": words[a_i].tolist(),
                    "word_b": words[b_i].tolist(),
                    "j1": int(net["cj1"][idx]),
                    "s1": int(net["cs1"][idx]),
                    "j2": int(net["cj2"][idx]),
                    "s2": int(net["cs2"][idx]),
                })

        core_reports[cname] = {
            "N": net["N"],
            "d": net["d"],
            "slice_axes_R15_2": list(slice_axes),
            "base_slice_histogram": slice_histogram_5d(words, slice_axes),
            "n_kiss_total": net["n_kiss_total"],
            "n_slack05_total": net["n_slack05_total"],
            "n_corner_hinges": net["n_corner_hinges"],
            "axis_laplacians": diag["axis_laplacians"],
            "zero_mode_clusters_count": len(diag["zero_mode_clusters"]),
            "coupled_soft_modes": diag["coupled_soft_modes"],
            "continuous_push_tests": push_res,
            "elapsed_s": time.perf_counter() - t_c,
        }
        handoff_payload["cores"][cname] = {
            "N": net["N"],
            "d": net["d"],
            "slice_axes_R15_2": list(slice_axes),
            "axis_laplacians_summary": diag["axis_laplacians"],
            "zero_mode_clusters": diag["zero_mode_clusters"],
            "coupled_soft_modes_top": diag["coupled_soft_modes"][:6],
            "cross_slice_wall_hinges_sample": top_hinges,
            # Store top 3 full escape vectors for d=6 (1109x6 floats ~ 50 KB) for direct Plane 3 ingestion!
            "full_escape_vectors_d6": (
                [[[round(float(x), 6) for x in row] for row in V.tolist()] for V in escape_vecs[:3]]
                if net["d"] == 6
                else None
            ),
        }

    # 3. Active Option 2 Kikuchi Soft-Pocket Escape Probe on core_d6_1109
    print("\n[3] Active Option 2 Kikuchi Soft-Pocket Re-Packing Probe on core_d6_1109:")
    assert d6_words_ref is not None and d6_vecs_ref is not None
    pocket_res = run_kikuchi_soft_pocket_escape_d6(d6_words_ref, d6_vecs_ref)
    print(f"  d=6 base voids={pocket_res['base_void_cells']:,}, blocker census={pocket_res['blocker_census_d6']}")
    for tr in pocket_res["pocket_trials"]:
        print(f"  mode={tr['mode_id']} k_rm={tr['k_removed']:2d}: freed={tr['freed_candidates']:3d} -> "
              f"repack={tr['best_repack_added']:2d} (new_N={tr['new_size']}, replaced={tr['n_distinct_replaced']:2d}, "
              f"slice_brk={tr['slice_histogram_changed']}, hist={tr['new_slice_histogram']})")
    handoff_payload["d6_non_slice_pocket_basins"] = pocket_res["sample_non_slice_basins"]

    results = {
        "hypothesis": "P4-H3.v1",
        "option_2_disclaimer": "Strictly Option 2 geometric generator / statistical-physics diagnostic; NEVER claimed as an upper bound.",
        "short_loop_kikuchi_cvm": cvm_rows,
        "core_diagnostics": core_reports,
        "d6_kikuchi_pocket_escape": pocket_res,
        "handoff_file_for_plane3": str(HANDOFF_JSON),
        "elapsed_total_s": time.perf_counter() - t0,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    HANDOFF_JSON.write_text(json.dumps(handoff_payload, indent=2))
    print(f"\nSaved {OUT_JSON} and {HANDOFF_JSON} in {results['elapsed_total_s']:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
