#!/usr/bin/env python3
"""p4_w19: Continuous torus (R/3.5Z)^d (d=4,5) packing perturbations & slack
measurements, plus C_5^4 (25) nonlinear keyed-flat and C_5^6 (125) nonlinear
calibration controls.

Strictly read-only with respect to repo witnesses and scripts.
Uses exact Fraction arithmetic for all certified off-grid continuous torus
packings and exact integer arithmetic for all discrete independence checks.
"""
from __future__ import annotations

import json
import math
import sys
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[7]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# Verify repository root resolved properly
assert (REPO_ROOT / "scripts" / "calibration_suite.py").is_file(), (
    f"Unexpected REPO_ROOT: {REPO_ROOT}"
)

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    lovasz_vartheta_sdp,
)

W_D4_PATH = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
)
W_D5_PATH = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
)


# ---------------------------------------------------------------------------
# Exact Discrete Independence & Affine/Linearity Diagnostics
# ---------------------------------------------------------------------------

def lee_dist_int(a: int, b: int, m: int) -> int:
    d = (a - b) % m
    return min(d, m - d)


def verify_discrete_indep_exact(
    pts: Sequence[Sequence[int]], m: int
) -> Dict[str, object]:
    """Exact all-pairs check of independence in C_m^{boxtimes d}."""
    n = len(pts)
    d = len(pts[0])
    assert len({tuple(p) for p in pts}) == n, "Duplicate vertices detected"
    conflicts = 0
    min_dinf = m
    tight_pairs = 0          # d_inf == 2
    slack_pairs = 0          # d_inf >= 3
    unique_tight_pairs = 0   # exactly one coord has d == 2, all others <= 1
    unique_slack_pairs = 0   # exactly one coord has d >= 3, all others <= 1
    num_sep_hist: Counter[int] = Counter()

    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            diffs = [lee_dist_int(pi[k], pj[k], m) for k in range(d)]
            mx = max(diffs)
            if mx < min_dinf:
                min_dinf = mx
            if mx < 2:
                conflicts += 1
            elif mx == 2:
                tight_pairs += 1
            else:
                slack_pairs += 1
            seps = sum(1 for v in diffs if v >= 2)
            num_sep_hist[seps] += 1
            if seps == 1:
                if mx == 2:
                    unique_tight_pairs += 1
                else:
                    unique_slack_pairs += 1

    return {
        "n": n,
        "d": d,
        "modulus": m,
        "rate": n ** (1.0 / d),
        "conflicts": conflicts,
        "valid_independent_set": conflicts == 0,
        "total_pairs": n * (n - 1) // 2,
        "min_lee_linf_Z_m": min_dinf,
        "min_lee_linf_T_m_over_2": min_dinf / 2.0,
        "tight_pairs_dinf_eq_2": tight_pairs,
        "slack_pairs_dinf_ge_3": slack_pairs,
        "tight_pair_fraction": tight_pairs / (n * (n - 1) // 2),
        "unique_sep_tight_pairs": unique_tight_pairs,
        "unique_sep_slack_pairs": unique_slack_pairs,
        "num_separating_coords_hist": {
            str(k): int(num_sep_hist[k]) for k in sorted(num_sep_hist)
        },
    }


def gf_rank(rows: Sequence[Sequence[int]], p: int) -> int:
    """Exact Gaussian elimination rank over F_p (prime p)."""
    if not rows:
        return 0
    m = len(rows)
    d = len(rows[0])
    A = [[int(x) % p for x in r] for r in rows]
    rank = 0
    for col in range(d):
        pivot = None
        for r in range(rank, m):
            if A[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        A[rank], A[pivot] = A[pivot], A[rank]
        inv = pow(A[rank][col], p - 2, p)
        A[rank] = [(val * inv) % p for val in A[rank]]
        for r in range(m):
            if r != rank and A[r][col] != 0:
                factor = A[r][col]
                A[r] = [(A[r][c] - factor * A[rank][c]) % p for c in range(d)]
        rank += 1
        if rank == d:
            break
    return rank


def linearity_diagnostics(pts: Sequence[Sequence[int]], p: int) -> Dict[str, object]:
    """Exact check of whether pts is an affine subspace of F_p^d."""
    n = len(pts)
    d = len(pts[0])
    pt_set = {tuple(v) for v in pts}
    base = pts[0]
    shifted = [tuple((v[k] - base[k]) % p for k in range(d)) for v in pts]
    span_rank = gf_rank(shifted, p)

    # Check if closed under pairwise subtraction relative to base:
    # (u - v + base) mod p in pts
    diffs = set()
    for i in range(n):
        pi = pts[i]
        for j in range(n):
            pj = pts[j]
            diffs.add(tuple((pi[k] - pj[k]) % p for k in range(d)))

    is_affine_subspace = len(diffs) == n and (p ** span_rank == n)
    # Count how many ordered pairs (u, v) satisfy (u + v - base) mod p in pts
    add_closed = 0
    for u in pts:
        for v in pts:
            w = tuple((u[k] + v[k] - base[k]) % p for k in range(d))
            if w in pt_set:
                add_closed += 1

    return {
        "field_p": p,
        "size": n,
        "diff_set_size": len(diffs),
        "affine_span_rank": span_rank,
        "expected_rank_if_subspace": (
            int(round(math.log(n, p))) if abs(p ** round(math.log(n, p)) - n) < 1e-9 else None
        ),
        "is_affine_subspace": is_affine_subspace,
        "sum_closure_fraction_from_pt0": add_closed / (n * n),
    }


# ---------------------------------------------------------------------------
# Exact Fourier Analysis on Z_m^d
# ---------------------------------------------------------------------------

def fourier_diagnostics(pts: Sequence[Sequence[int]], m: int) -> Dict[str, object]:
    """Exact d-D DFT diagnostics of indicator 1_I on Z_m^d."""
    n = len(pts)
    d = len(pts[0])
    shape = (m,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        ind[tuple(p)] = 1.0

    # Unnormalized DFT: xhat(0) = |I|
    xhat = np.fft.fftn(ind)
    mag = np.abs(xhat)
    mag2 = mag * mag

    # Verify Parseval: sum |xhat|^2 = m^d * |I|
    parseval_lhs = float(np.sum(mag2))
    parseval_rhs = float((m ** d) * n)
    parseval_rel_err = abs(parseval_lhs - parseval_rhs) / parseval_rhs

    # Additive energy via exact inverse FFT of |xhat|^4 / m^d
    # E_add = #{(a,b,c,d) in I^4 : a+b = c+d} = (1/m^d) sum_chi |xhat(chi)|^4
    e_add_float = float(np.sum(mag2 * mag2) / (m ** d))
    # Also exact count for small n (n <= 150) via Counter
    if n <= 150:
        sums: Counter[Tuple[int, ...]] = Counter()
        for a in pts:
            for b in pts:
                sums[tuple((a[k] + b[k]) % m for k in range(d))] += 1
        e_add_exact = sum(c * c for c in sums.values())
        e_add_rel_err = abs(e_add_float - e_add_exact) / e_add_exact
    else:
        e_add_exact = int(round(e_add_float))
        e_add_rel_err = abs(e_add_float - e_add_exact) / max(1, e_add_exact)

    # Gowers U^3 check for m=5,7 (small enough: 5^4=625, 5^6=15625, 7^4=2401, 7^5=16807)
    # U^3^8 = E_{a,h1,h2,h3} prod_{w in {0,1}^3} f(a + w.h)
    # Faster: ||f||_{U^3}^8 = (1/m^d) sum_h E_{add}(I cap (I - h))
    # Here we report exact normalized U^2 = E_add / |I|^3 and |I|^2 / m^d
    u2_ratio = e_add_float / (n ** 3)

    # Partition modes by Hamming weight (number of nonzero coords) and B_0 mask
    # For C_m: B_0 = {chi : all chi_j in {-1, 0, 1} mod m?}
    # Careful: in the Lovasz Z_1 matrix for C_m, the zero-eigenvalue modes are
    # cos(2 pi k / m) == cos(2 pi (m-1)/2 / m), i.e. k in {(m-1)/2, (m+1)/2} = {2,3} for C_5, {3,4} for C_7!
    zero_mode_set = {(m - 1) // 2, (m + 1) // 2}
    theta_m = math.sqrt(5.0) if m == 5 else VARTHETA_C7
    c_m = (m - theta_m) / 2.0
    lam1 = np.array([theta_m + 2.0 * c_m * math.cos(2.0 * math.pi * k / m) for k in range(m)])
    lam1[np.abs(lam1) < 1e-12] = 0.0

    # Tensor product eigenvalue array
    lam_d = lam1.copy()
    for _ in range(d - 1):
        lam_d = np.multiply.outer(lam_d, lam1)
    # Lovasz complementary slackness: sum_chi lam_d(chi) |xhat(chi)|^2 = m^d * |I| * theta_m^d?
    # Check: Z_1 = theta_m I + c_m A_1, Z_d = Z_1^{otimes d}.
    # For indep set x: x^T Z_d x = theta_m^d |I|.
    # By Parseval: sum_chi lam_d(chi) |xhat(chi)|^2 = m^d * (x^T Z_d x) = m^d * theta_m^d * |I|.
    lovasz_lhs = float(np.sum(lam_d * mag2))
    lovasz_rhs = float((m ** d) * (theta_m ** d) * n)
    lovasz_rel_err = abs(lovasz_lhs - lovasz_rhs) / lovasz_rhs

    # Count heavy non-DC modes, Hamming weight shells, and B_0 mass (modes with lam_d == 0)
    non_dc_mass = parseval_lhs - n * n
    b0_mass = float(np.sum(mag2[lam_d == 0.0]))
    dc_idx = (0,) * d
    mag_non_dc = mag.copy()
    mag_non_dc[dc_idx] = 0.0
    max_non_dc = float(np.max(mag_non_dc))
    max_non_dc_norm = max_non_dc / n
    heavy_05 = int(np.sum(mag_non_dc > 0.5 * n))

    # Hamming-weight shells and b = count of coords in zero_mode_set
    indices = np.indices(shape)
    b_count = np.zeros(shape, dtype=np.int8)
    for k in range(d):
        coord = indices[k]
        b_count += ((coord == (m - 1) // 2) | (coord == (m + 1) // 2)).astype(np.int8)
    # Note: for C_7, the zero-eigenvalue modes are {3, 4} (so b=0 means NO coord in {3,4}, i.e. B_0!)
    # Wait: in the repo's convention, B_0 is the set of modes with NO coord in {3,4} (b=0),
    # which is where lam_d(chi) > 0! Let's check both clearly and label unambiguously.
    b_mass = {}
    for b_val in range(d + 1):
        mask = (b_count == b_val)
        mass_val = float(np.sum(mag2[mask]))
        if b_val == 0:
            mass_non_dc = mass_val - n * n
            b_mass[f"b{b_val}_non_dc_share"] = mass_non_dc / non_dc_mass if non_dc_mass > 0 else 0.0
        else:
            b_mass[f"b{b_val}_share"] = mass_val / non_dc_mass if non_dc_mass > 0 else 0.0

    # Check exact spectral flatness: count distinct non-DC |xhat|/n rounded to 1e-9
    nonzero_norm = mag_non_dc[mag_non_dc > 1e-9] / n
    # For optimal linear C_5^{2k} codes, every non-DC mode has |xhat|/n in {0, 1}!
    num_unit_modes = int(np.sum(np.abs(nonzero_norm - 1.0) < 1e-9))

    return {
        "n": n,
        "d": d,
        "modulus": m,
        "parseval_rel_err": parseval_rel_err,
        "lovasz_identity_rel_err": lovasz_rel_err,
        "additive_energy_exact": int(e_add_exact),
        "additive_energy_fft_rel_err": e_add_rel_err,
        "E_add_over_n3": u2_ratio,
        "max_non_dc_abs_over_n": max_non_dc_norm,
        "num_modes_gt_0p5n": heavy_05,
        "num_modes_eq_n_within_1e9": num_unit_modes,
        "num_nonzero_non_dc_modes": int(len(nonzero_norm)),
        "b0_total_mass_fraction_of_non_dc": b_mass["b0_non_dc_share"],
        "lam_eq_0_mass_fraction_of_total": b0_mass / parseval_lhs,
        "b_shell_non_dc_shares": b_mass,
        "note_zero_mode_set": sorted(zero_mode_set),
    }


# ---------------------------------------------------------------------------
# Continuous Torus (R/(m/2)Z)^d Contact Graph, SCCs, LP Slack, & Exact Off-Grid
# ---------------------------------------------------------------------------

def torus_lee_dist_frac(a: Fraction, b: Fraction, period: Fraction) -> Fraction:
    d = (a - b) % period
    return min(d, period - d)


def verify_torus_packing_exact(
    coords: Sequence[Sequence[Fraction]], period: Fraction, min_sep: Fraction
) -> Dict[str, object]:
    """EXACT rational (Fraction) verification of continuous torus packing."""
    n = len(coords)
    d = len(coords[0])
    min_dinf: Fraction | None = None
    max_dinf: Fraction | None = None
    violations = 0
    off_half_grid_vertices = 0
    off_half_grid_coords = 0
    tight_pairs = 0
    strict_slack_pairs = 0
    dist_counter: Counter[str] = Counter()

    for i in range(n):
        row = coords[i]
        v_off = False
        for k in range(d):
            val = row[k] % period
            # Is val on (1/2) Z?
            if (val * 2).denominator != 1:
                v_off = True
                off_half_grid_coords += 1
        if v_off:
            off_half_grid_vertices += 1

    for i in range(n):
        ci = coords[i]
        for j in range(i + 1, n):
            cj = coords[j]
            mx = max(torus_lee_dist_frac(ci[k], cj[k], period) for k in range(d))
            if min_dinf is None or mx < min_dinf:
                min_dinf = mx
            if max_dinf is None or mx > max_dinf:
                max_dinf = mx
            if mx < min_sep:
                violations += 1
            elif mx == min_sep:
                tight_pairs += 1
            else:
                strict_slack_pairs += 1
            dist_counter[str(mx)] += 1

    return {
        "n": n,
        "d": d,
        "period": str(period),
        "required_min_sep": str(min_sep),
        "violations": violations,
        "valid_exact_packing": violations == 0,
        "min_dinf_exact": str(min_dinf),
        "min_dinf_float": float(min_dinf) if min_dinf is not None else None,
        "max_dinf_exact": str(max_dinf),
        "tight_pairs_eq_sep": tight_pairs,
        "strict_slack_pairs_gt_sep": strict_slack_pairs,
        "off_half_grid_vertices": off_half_grid_vertices,
        "off_half_grid_vertex_fraction": off_half_grid_vertices / n,
        "off_half_grid_coords": off_half_grid_coords,
        "total_coords": n * d,
        "num_distinct_pair_distances": len(dist_counter),
        "pair_distance_counts_top10": dict(dist_counter.most_common(10)),
    }


def tarjan_sccs(n: int, adj: List[List[int]]) -> List[List[int]]:
    """Iterative Tarjan SCC algorithm (no recursion depth issues)."""
    index_counter = 0
    indices = [-1] * n
    lowlink = [0] * n
    on_stack = [False] * n
    stack: List[int] = []
    sccs: List[List[int]] = []

    for start in range(n):
        if indices[start] != -1:
            continue
        call_stack = [(start, 0)]
        indices[start] = lowlink[start] = index_counter
        index_counter += 1
        stack.append(start)
        on_stack[start] = True

        while call_stack:
            v, ni = call_stack[-1]
            if ni < len(adj[v]):
                call_stack[-1] = (v, ni + 1)
                w = adj[v][ni]
                if indices[w] == -1:
                    indices[w] = lowlink[w] = index_counter
                    index_counter += 1
                    stack.append(w)
                    on_stack[w] = True
                    call_stack.append((w, 0))
                elif on_stack[w]:
                    if indices[w] < lowlink[v]:
                        lowlink[v] = indices[w]
            else:
                call_stack.pop()
                if call_stack:
                    parent = call_stack[-1][0]
                    if lowlink[v] < lowlink[parent]:
                        lowlink[parent] = lowlink[v]
                if lowlink[v] == indices[v]:
                    comp = []
                    while True:
                        w = stack.pop()
                        on_stack[w] = False
                        comp.append(w)
                        if w == v:
                            break
                    sccs.append(sorted(comp))
    return sccs


def analyze_contact_graphs_and_slides(
    pts: Sequence[Sequence[int]], m: int
) -> Tuple[Dict[str, object], List[Tuple[int, List[int]]]]:
    """Build directed +2 contact graphs G_k(I) along each axis k and compute SCCs,
    minimal slide closures, and exact continuous slide candidates.

    At discrete packing I in Z_m^d embedded at u/2 in (R/(m/2)Z)^d:
      directed edge i -> j on axis k iff u_{j,k} - u_{i,k} == +2 (mod m)
      and d_m(u_{i,l}, u_{j,l}) <= 1 for all l != k.
    A subset S can slide continuously in +e_k direction by t in [0, 0.5]
    (in T_{m/2} units) iff S is closed under outgoing edges in G_k.
    """
    n = len(pts)
    d = len(pts[0])
    axis_reports = []
    slide_candidates: List[Tuple[int, List[int]]] = []

    for k in range(d):
        adj: List[List[int]] = [[] for _ in range(n)]
        radj: List[List[int]] = [[] for _ in range(n)]
        edge_count = 0
        for i in range(n):
            pi = pts[i]
            for j in range(n):
                if i == j:
                    continue
                pj = pts[j]
                if (pj[k] - pi[k]) % m != 2:
                    continue
                ok = True
                for l in range(d):
                    if l != k and lee_dist_int(pi[l], pj[l], m) > 1:
                        ok = False
                        break
                if ok:
                    adj[i].append(j)
                    radj[j].append(i)
                    edge_count += 1

        sccs = tarjan_sccs(n, adj)
        comp_id = [0] * n
        for cid, comp in enumerate(sccs):
            for v in comp:
                comp_id[v] = cid

        # Sink SCCs (no outgoing edge to a different SCC)
        sink_sccs = []
        source_sccs = []
        for cid, comp in enumerate(sccs):
            has_out = any(comp_id[w] != cid for v in comp for w in adj[v])
            has_in = any(comp_id[w] != cid for v in comp for w in radj[v])
            if not has_out:
                sink_sccs.append(comp)
            if not has_in:
                source_sccs.append(comp)

        scc_sizes = sorted([len(c) for c in sccs], reverse=True)
        sink_sizes = sorted([len(c) for c in sink_sccs])
        source_sizes = sorted([len(c) for c in source_sccs])

        # Compute minimal proper forward-closed subset (sink SCCs are minimal non-empty forward-closed sets!)
        min_pos_slide = sink_sizes[0] if len(sccs) > 1 else n
        min_neg_slide = source_sizes[0] if len(sccs) > 1 else n

        # Pick smallest proper forward-closed set if one exists
        if len(sccs) > 1:
            best_sink = min(sink_sccs, key=len)
            slide_candidates.append((k, best_sink))

        # Count isolated vertices (zero in-deg and zero out-deg on axis k)
        isolated_k = sum(1 for v in range(n) if not adj[v] and not radj[v])

        axis_reports.append(
            {
                "axis": k,
                "directed_edges": edge_count,
                "num_sccs": len(sccs),
                "strongly_connected": len(sccs) == 1,
                "scc_sizes_desc_top10": scc_sizes[:10],
                "num_sink_sccs": len(sink_sccs),
                "sink_scc_sizes_asc_top10": sink_sizes[:10],
                "source_scc_sizes_asc_top10": source_sizes[:10],
                "min_positive_slide_size": min_pos_slide,
                "min_negative_slide_size": min_neg_slide,
                "isolated_vertices_on_axis": isolated_k,
                "has_proper_slide": len(sccs) > 1,
            }
        )

    all_rigid = all(r["strongly_connected"] for r in axis_reports)
    return (
        {
            "all_axes_strongly_connected_rigid_mod_translation": all_rigid,
            "axes": axis_reports,
        },
        slide_candidates,
    )


def per_vertex_independent_box_slack(
    pts: Sequence[Sequence[int]], m: int
) -> Dict[str, object]:
    """For each vertex i and each axis k, compute the exact interval
    [-lo, +hi] (in T_{m/2} units, where cube side = 1) that vertex i can move
    along axis k ALONE while ALL other vertices remain fixed and d_inf >= 1.

    Also computes the exact full-dimensional open/closed box volume and count
    of vertices that can move strictly off the half-integer grid independently!
    """
    n = len(pts)
    d = len(pts[0])
    period = m / 2.0

    # For a single vertex i moving by delta on axis k (holding all others fixed):
    # A pair (i, j) is safe if EITHER some other axis l != k already has d_m >= 2
    # OR on axis k, d_{T_{m/2}}(x_i + delta, x_j) >= 1.
    # For delta in [-0.5, 0.5] (keeping x_i within its nearest half-int cell):
    # - if u_{j,k} - u_{i,k} == +2 (mod m), hi <= 0
    # - if u_{j,k} - u_{i,k} == -2 (mod m), lo <= 0
    # - if u_{j,k} - u_{i,k} == +3 (mod m), hi <= 0.5
    # - if u_{j,k} - u_{i,k} == -3 (mod m), lo <= 0.5
    # (for m=5: +2 and -3 are the same mod 5! So check exact d_m!)
    movable_1d_count = 0
    free_in_all_d = 0
    coord_slack_pos = 0
    coord_slack_neg = 0
    total_coords = n * d
    max_single_vertex_slack = 0.0
    max_single_vertex_info = None
    vertex_free_axes_hist: Counter[int] = Counter()

    # Exact safe intervals (in T_{m/2} units) for each (i, k)
    intervals: List[List[Tuple[float, float]]] = []
    for i in range(n):
        pi = pts[i]
        v_intervals: List[Tuple[float, float]] = []
        v_free_axes = 0
        for k in range(d):
            lo = 0.5  # max negative move |delta| <= 0.5 (can be larger if no +2/-2 block!)
            hi = 0.5  # max positive move delta <= 0.5
            blocked_neg = False
            blocked_pos = False
            for j in range(n):
                if i == j:
                    continue
                pj = pts[j]
                if any(lee_dist_int(pi[l], pj[l], m) >= 2 for l in range(d) if l != k):
                    continue
                diff = (pj[k] - pi[k]) % m
                # diff is in {2, ..., m-2} since already valid indep set
                assert 2 <= diff <= m - 2
                # To keep d_{T_{m/2}}(delta, diff/2) >= 1:
                # positive delta approaches diff/2 -> delta <= diff/2 - 1 = (diff - 2)/2
                # negative delta approaches -(m - diff)/2 -> |delta| <= (m - diff - 2)/2
                hi_j = (diff - 2) / 2.0
                lo_j = (m - diff - 2) / 2.0
                if hi_j < hi:
                    hi = hi_j
                if lo_j < lo:
                    lo = lo_j
            lo = max(0.0, lo)
            hi = max(0.0, hi)
            if lo > 0.0:
                coord_slack_neg += 1
            if hi > 0.0:
                coord_slack_pos += 1
            if lo > 0.0 or hi > 0.0:
                v_free_axes += 1
            if lo + hi > max_single_vertex_slack:
                max_single_vertex_slack = lo + hi
                max_single_vertex_info = {"vertex_index": i, "vertex": list(pi), "axis": k, "interval": [-lo, hi]}
            v_intervals.append((-lo, hi))
        intervals.append(v_intervals)
        vertex_free_axes_hist[v_free_axes] += 1
        if v_free_axes > 0:
            movable_1d_count += 1
        if v_free_axes == d:
            free_in_all_d += 1

    # Also build an exact Fraction simultaneous greedy off-grid perturbation:
    # Start at u/2; for each vertex i and axis k, check exact current safe interval
    # (restricted to [-1/8, +1/8] so we stay close to the original grid and never cross mod boundary)
    # and shift by half the available room (exact Fraction with denominator power of 2 or 7/11/13!).
    # Better yet: use exact rational offsets of denominator 16, choosing distinct non-grid shifts!
    coords: List[List[Fraction]] = [
        [Fraction(pts[i][k], 2) for k in range(d)] for i in range(n)
    ]
    period_f = Fraction(m, 2)
    sep_f = Fraction(1, 1)
    moved_vertices = 0
    moved_coords = 0
    # Use deterministic irrational-like small exact rationals? Even cleaner: Fraction(1, 4) or
    # midpoint of the safe interval! Wait: shift by 1/2 of available room if > 0.
    for i in range(n):
        v_moved = False
        for k in range(d):
            lo_f = Fraction(1, 2)
            hi_f = Fraction(1, 2)
            for j in range(n):
                if i == j:
                    continue
                if any(
                    torus_lee_dist_frac(coords[i][l], coords[j][l], period_f) >= sep_f
                    for l in range(d)
                    if l != k
                ):
                    continue
                # Signed modular difference from coords[i][k] to coords[j][k] in (0, period_f)
                diff_pos = (coords[j][k] - coords[i][k]) % period_f
                diff_neg = period_f - diff_pos
                hi_j = diff_pos - sep_f
                lo_j = diff_neg - sep_f
                if hi_j < hi_f:
                    hi_f = hi_j
                if lo_j < lo_f:
                    lo_f = lo_j
            if hi_f > 0 and hi_f >= lo_f:
                coords[i][k] = (coords[i][k] + hi_f * Fraction(1, 3)) % period_f
                moved_coords += 1
                v_moved = True
            elif lo_f > 0:
                coords[i][k] = (coords[i][k] - lo_f * Fraction(1, 3)) % period_f
                moved_coords += 1
                v_moved = True
        if v_moved:
            moved_vertices += 1

    exact_perturbed_check = verify_torus_packing_exact(coords, period_f, sep_f)
    assert exact_perturbed_check["valid_exact_packing"], "Greedy exact perturbation failed!"

    return {
        "single_vertex_movable_count": movable_1d_count,
        "single_vertex_movable_fraction": movable_1d_count / n,
        "vertices_free_in_all_d_axes": free_in_all_d,
        "coords_with_positive_slack": coord_slack_pos,
        "coords_with_negative_slack": coord_slack_neg,
        "total_coords": total_coords,
        "max_single_vertex_interval_width_T_m2": max_single_vertex_slack,
        "max_single_vertex_interval_info": max_single_vertex_info,
        "vertex_num_free_axes_hist": {
            str(k): int(vertex_free_axes_hist[k]) for k in sorted(vertex_free_axes_hist)
        },
        "greedy_simultaneous_exact_perturbation": {
            "moved_vertices": moved_vertices,
            "moved_coords": moved_coords,
            "verification": exact_perturbed_check,
        },
    }


def find_shortest_directed_cycle(
    pts: Sequence[Sequence[int]], m: int, axis: int
) -> Dict[str, object] | None:
    """Find a shortest directed +2 contact cycle along `axis` via BFS.

    Every edge i -> j means u_{j,axis} - u_{i,axis} == +2 (mod m) and
    d_m(u_{i,l}, u_{j,l}) <= 1 for all l != axis.
    A cycle of length L proves local jamming against both uniform cube
    expansion (delta > 0) and period compression (eta > 0) on T_{m/2}^d,
    because summing exact inequalities around the cycle gives 0 >= L*delta
    and w*(m/2 - eta) >= L where w = 2*L/m is the positive integer winding.
    """
    n = len(pts)
    d = len(pts[0])
    adj: List[List[int]] = [[] for _ in range(n)]
    for i in range(n):
        pi = pts[i]
        for j in range(n):
            if i == j:
                continue
            pj = pts[j]
            if (pj[axis] - pi[axis]) % m != 2:
                continue
            if all(lee_dist_int(pi[l], pj[l], m) <= 1 for l in range(d) if l != axis):
                adj[i].append(j)

    best_cycle: List[int] | None = None
    for s in range(n):
        if not adj[s]:
            continue
        parent = [-1] * n
        dist = [-1] * n
        q: deque[int] = deque()
        for w in adj[s]:
            if w == s:
                return {"axis": axis, "length": 1, "cycle_indices": [s]}
            if dist[w] == -1:
                dist[w] = 1
                parent[w] = s
                q.append(w)
        while q:
            u = q.popleft()
            if best_cycle is not None and dist[u] + 1 >= len(best_cycle):
                break
            for w in adj[u]:
                if w == s:
                    cyc = [u]
                    cur = u
                    while parent[cur] != s:
                        cur = parent[cur]
                        cyc.append(cur)
                    cyc.reverse()
                    cyc = [s] + cyc
                    if best_cycle is None or len(cyc) < len(best_cycle):
                        best_cycle = cyc
                    q.clear()
                    break
                if dist[w] == -1:
                    dist[w] = dist[u] + 1
                    parent[w] = u
                    q.append(w)

    if best_cycle is None:
        return None

    L = len(best_cycle)
    # Self-verify every single edge and exact winding number
    total_step = 0
    for idx in range(L):
        u = best_cycle[idx]
        v = best_cycle[(idx + 1) % L]
        assert (pts[v][axis] - pts[u][axis]) % m == 2
        assert all(lee_dist_int(pts[u][l], pts[v][l], m) <= 1 for l in range(d) if l != axis)
        total_step += 2
    assert (2 * L) % m == 0, f"Unexpected winding: 2*{L} not divisible by {m}"
    winding = (2 * L) // m
    return {
        "axis": axis,
        "length": L,
        "winding_number_in_T": winding,
        "sum_lifted_steps_Z_m": total_step,
        "period_T_m2": m / 2.0,
        "exact_cycle_verified": True,
        "cycle_indices": best_cycle,
        "cycle_vertices": [list(pts[i]) for i in best_cycle],
    }


def topological_order_if_dag(
    pts: Sequence[Sequence[int]], m: int, axis: int
) -> List[int] | None:
    """Return a topological ordering of G_{axis}(pts) if it is a DAG, else None."""
    n = len(pts)
    d = len(pts[0])
    adj: List[List[int]] = [[] for _ in range(n)]
    indeg = [0] * n
    for i in range(n):
        pi = pts[i]
        for j in range(n):
            if i == j:
                continue
            pj = pts[j]
            if (pj[axis] - pi[axis]) % m != 2:
                continue
            if all(lee_dist_int(pi[l], pj[l], m) <= 1 for l in range(d) if l != axis):
                adj[i].append(j)
                indeg[j] += 1
    q = deque([i for i in range(n) if indeg[i] == 0])
    order = []
    while q:
        u = q.popleft()
        order.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    if len(order) != n:
        return None
    return order


def build_exact_dag_all_vertex_off_grid(
    pts: Sequence[Sequence[int]], m: int, dag_axes: List[int]
) -> Dict[str, object] | None:
    """If one or more axes are total DAGs, perturb ALL n vertices strictly off
    the half-integer grid (1/2)Z^d simultaneously along all DAG axes using
    exact Fraction shifts strictly inside (0, 1/2), verifying ALL n(n-1)/2 pairs!
    """
    n = len(pts)
    d = len(pts[0])
    period_f = Fraction(m, 2)
    sep_f = Fraction(1, 1)

    orders: Dict[int, List[int]] = {}
    for ax in dag_axes:
        ord_ax = topological_order_if_dag(pts, m, ax)
        if ord_ax is not None:
            orders[ax] = ord_ax
    if not orders:
        return None

    # Use strictly increasing exact rational shifts in (0, 1/2):
    # shift(rank r) = (2*r + 1) / (4*n) in T_{m/2} units!
    # Max difference between any two shifts is (2*(n-1)) / (4*n) < 1/2.
    # For any pair with gap 1.5 (d_m = 3), 1.5 - (n-1)/(2*n) > 1.0 strictly!
    # For any +2 edge u -> v along DAG axis ax, rank[v] > rank[u], so
    # gap INCREASES strictly from 1 to 1 + (rank[v] - rank[u])/(2*n) > 1!
    # Every single coordinate on axis ax satisfies 0 < shift < 1/2, hence
    # is STRICTLY off (1/2)Z!
    denom = 4 * n
    coords = [[Fraction(pts[i][k], 2) for k in range(d)] for i in range(n)]
    shift_maps = {}
    for ax, order in orders.items():
        rank = {v: r for r, v in enumerate(order)}
        shift_maps[str(ax)] = {
            "min_shift_exact": str(Fraction(1, denom)),
            "max_shift_exact": str(Fraction(2 * (n - 1) + 1, denom)),
            "denom": denom,
        }
        for i in range(n):
            coords[i][ax] = (coords[i][ax] + Fraction(2 * rank[i] + 1, denom)) % period_f

    ver = verify_torus_packing_exact(coords, period_f, sep_f)
    assert ver["valid_exact_packing"], "All-vertex DAG off-grid perturbation failed!"

    # Verify floor-snap and shifted floor-snap
    fl_pts = [tuple(int((c * 2).__floor__()) % m for c in row) for row in coords]
    cl_pts = [tuple(int((c * 2).__ceil__()) % m for c in row) for row in coords]
    fl_ok = verify_discrete_indep_exact(fl_pts, m)["valid_independent_set"]
    cl_ok = verify_discrete_indep_exact(cl_pts, m)["valid_independent_set"]

    # Check continuous Fourier alias splitting on each perturbed axis
    alias_info = {}
    for ax in orders:
        xs_orig = np.array([pts[i][ax] / 2.0 for i in range(n)], dtype=float)
        xs_pert = np.array([float(coords[i][ax]) for i in range(n)], dtype=float)
        period = m / 2.0
        amp_orig_m = float(abs(np.sum(np.exp(2j * math.pi * m * xs_orig / period))) / n)
        amp_pert_m = float(abs(np.sum(np.exp(2j * math.pi * m * xs_pert / period))) / n)
        amp_pert_2m = float(abs(np.sum(np.exp(2j * math.pi * 2 * m * xs_pert / period))) / n)
        alias_info[f"axis_{ax}"] = {
            "on_grid_amp_at_r_eq_m": amp_orig_m,
            "off_grid_amp_at_r_eq_m": amp_pert_m,
            "off_grid_amp_at_r_eq_2m": amp_pert_2m,
        }

    # Check if we also kept ALL unique tight contacts on perturbed axes strictly > 1
    return {
        "perturbed_axes": sorted(orders.keys()),
        "shift_formula": "x'_i[ax] = u_i[ax]/2 + (2*rank_ax(i) + 1)/(4*n) mod m/2",
        "shift_ranges": shift_maps,
        "exact_verification": ver,
        "floor_snap_valid": fl_ok,
        "ceil_snap_valid": cl_ok,
        "floor_snap_matches_orig": (set(fl_pts) == {tuple(p) for p in pts}),
        "ceil_snap_matches_orig": (set(cl_pts) == {tuple(p) for p in pts}),
        "continuous_fourier_alias_at_r_eq_m": alias_info,
    }


def solve_local_expansion_lp(
    pts: Sequence[Sequence[int]], m: int
) -> Dict[str, object]:
    """Solve the exact necessary local cube-expansion LP around u/2 in T_{m/2}^d.

    For every pair (i, j) with EXACTLY ONE tight separating coordinate k (d_m == 2,
    all others <= 1), ANY sufficiently small displacement Delta in R^{n x d} that
    achieves minimum distance >= 1 + delta MUST satisfy:
        s_{ij} * (Delta_{j, k} - Delta_{i, k}) >= delta
    where s_{ij} = +1 if (u_{j,k} - u_{i,k}) mod m == 2 else -1.
    Fix Delta_{0, :} = 0 (translation gauge), bound |Delta_{i,k}| <= 0.1, delta <= 0.5.

    If max delta == 0, this gives a rigorous dual/Farkas obstruction proving the
    packing is locally jammed against uniform cube inflation!
    If max delta > 0, it reports the relaxed optimum (necessary upper bound).
    """
    n = len(pts)
    d = len(pts[0])
    num_delta = n * d
    # Variables: [Delta_{0,0}, ..., Delta_{n-1,d-1}, delta]
    nvars = num_delta + 1
    delta_idx = num_delta

    rows = []
    cols = []
    vals = []
    row_id = 0
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            seps = []
            for k in range(d):
                dk = lee_dist_int(pi[k], pj[k], m)
                if dk >= 2:
                    seps.append((k, dk))
            if len(seps) == 1 and seps[0][1] == 2:
                k = seps[0][0]
                diff = (pj[k] - pi[k]) % m
                s = 1.0 if diff == 2 else -1.0
                # delta - s*(Delta_{j,k} - Delta_{i,k}) <= 0
                rows.extend([row_id, row_id, row_id])
                cols.extend([delta_idx, j * d + k, i * d + k])
                vals.extend([1.0, -s, s])
                row_id += 1

    from scipy.sparse import csr_matrix

    c = np.zeros(nvars, dtype=float)
    c[delta_idx] = -1.0  # maximize delta
    bounds = [(-0.1, 0.1)] * num_delta + [(0.0, 0.5)]
    for k in range(d):
        bounds[k] = (0.0, 0.0)  # gauge fix vertex 0

    if row_id == 0:
        return {
            "num_unique_tight_constraints": 0,
            "lp_status": "unconstrained_no_unique_tight_pairs",
            "max_delta_necessary_ub": 0.5,
        }

    A_ub = csr_matrix((vals, (rows, cols)), shape=(row_id, nvars))
    b_ub = np.zeros(row_id, dtype=float)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")

    # Also test per-axis expansion delta_k (can axis k alone be compressed?)
    per_axis_ub = {}
    for k in range(d):
        r2, c2, v2 = [], [], []
        rid = 0
        for i in range(n):
            pi = pts[i]
            for j in range(n):
                if i == j:
                    continue
                pj = pts[j]
                if (pj[k] - pi[k]) % m == 2 and all(
                    lee_dist_int(pi[l], pj[l], m) <= 1 for l in range(d) if l != k
                ):
                    r2.extend([rid, rid, rid])
                    c2.extend([n, j, i])
                    v2.extend([1.0, -1.0, 1.0])
                    rid += 1
        if rid == 0:
            per_axis_ub[f"axis_{k}"] = 0.5
        else:
            A2 = csr_matrix((v2, (r2, c2)), shape=(rid, n + 1))
            cvec = np.zeros(n + 1, dtype=float)
            cvec[n] = -1.0
            bnds = [(-0.1, 0.1)] * n + [(0.0, 0.5)]
            bnds[0] = (0.0, 0.0)
            res2 = linprog(cvec, A_ub=A2, b_ub=np.zeros(rid), bounds=bnds, method="highs")
            per_axis_ub[f"axis_{k}"] = float(-res2.fun) if res2.success else None

    return {
        "num_unique_tight_constraints": row_id,
        "lp_success": bool(res.success),
        "lp_status": res.message,
        "max_delta_necessary_ub_T_m2": float(-res.fun) if res.success else None,
        "is_locally_jammed_by_unique_tight_lp": (
            bool(res.success) and float(-res.fun) < 1e-12
        ),
        "per_axis_expansion_ub_T_m2": per_axis_ub,
        "implied_min_period_lb_T_m2": (
            float((m / 2.0) / (1.0 + (-res.fun))) if res.success else None
        ),
    }


def check_floor_snap_on_slide(
    pts: Sequence[Sequence[int]],
    m: int,
    axis: int,
    slide_set: List[int],
    t_frac: Fraction,
) -> Dict[str, object]:
    """Construct the exact off-grid continuous slide packing x_i(t) = u_i/2 + t*1_{i in S}*e_k
    in T_{m/2}^d, verify it with EXACT Fraction arithmetic, and check floor-snap / ceil-snap
    roundings back to Z_m^d.
    """
    n = len(pts)
    d = len(pts[0])
    period_f = Fraction(m, 2)
    sep_f = Fraction(1, 1)
    s_mask = set(slide_set)

    coords = []
    for i in range(n):
        row = [Fraction(pts[i][k], 2) for k in range(d)]
        if i in s_mask:
            row[axis] = (row[axis] + t_frac) % period_f
        coords.append(row)

    exact_ver = verify_torus_packing_exact(coords, period_f, sep_f)
    assert exact_ver["valid_exact_packing"], f"Slide packing invalid at axis={axis}, t={t_frac}"

    # Verify floor-snap and ceil-snap give valid discrete independent sets
    fl_pts = [tuple(int((c * 2).__floor__()) % m for c in row) for row in coords]
    cl_pts = [tuple(int((c * 2).__ceil__()) % m for c in row) for row in coords]
    fl_ok = verify_discrete_indep_exact(fl_pts, m)["valid_independent_set"]
    cl_ok = verify_discrete_indep_exact(cl_pts, m)["valid_independent_set"]
    orig_set = {tuple(p) for p in pts}
    fl_diff = len(orig_set.symmetric_difference(set(fl_pts)))
    cl_diff = len(orig_set.symmetric_difference(set(cl_pts)))

    # Also test a shifted floor-snap floor(2*(x + s)) for s = 1/4 on the slide axis
    sh_pts = [
        tuple(
            int(((coords[i][k] + (Fraction(1, 4) if k == axis else 0)) * 2).__floor__()) % m
            for k in range(d)
        )
        for i in range(n)
    ]
    sh_ok = verify_discrete_indep_exact(sh_pts, m)["valid_independent_set"]

    return {
        "axis": axis,
        "slide_set_size": len(slide_set),
        "slide_set_indices_preview": slide_set[:10],
        "shift_t_exact_T_m2": str(t_frac),
        "shift_t_float_T_m2": float(t_frac),
        "exact_verification": exact_ver,
        "floor_snap_valid": fl_ok,
        "ceil_snap_valid": cl_ok,
        "shifted_floor_snap_valid": sh_ok,
        "floor_snap_sym_diff_from_orig": fl_diff,
        "ceil_snap_sym_diff_from_orig": cl_diff,
        "distinct_discrete_sets_from_roundings": (set(fl_pts) != set(cl_pts)),
    }


def continuous_fourier_leakage_on_slide(
    pts: Sequence[Sequence[int]],
    m: int,
    axis: int,
    slide_set: List[int],
    t_float: float,
) -> Dict[str, object]:
    """Compare discrete Z_m^d harmonic energy vs continuous torus T_{m/2}^d harmonic
    energy at higher frequencies (showing why integer-grid DFT misses off-grid shifts!).
    For frequency n_freq = (n_0, ..., n_{d-1}) in Z^d, continuous character is
    exp(2 pi i * (n . x) / (m/2)).
    At integer grid x = u/2, frequency n_k and n_k + m coincide identically!
    At off-grid slide x_i(t) = u_i/2 + t*1_S*e_axis, modes k and k+m SPLIT in amplitude!
    """
    n = len(pts)
    d = len(pts[0])
    period = m / 2.0
    s_mask = set(slide_set)

    # Measure energy along the 1D frequency line n_freq = r * e_axis for r = 0..3m-1
    xs = np.array([pts[i][axis] / 2.0 for i in range(n)], dtype=float)
    xs_slide = xs.copy()
    for i in s_mask:
        xs_slide[i] = (xs_slide[i] + t_float) % period

    grid_amps = []
    slide_amps = []
    for r in range(3 * m):
        a_g = abs(np.sum(np.exp(2j * math.pi * r * xs / period))) / n
        a_s = abs(np.sum(np.exp(2j * math.pi * r * xs_slide / period))) / n
        grid_amps.append(float(a_g))
        slide_amps.append(float(a_s))

    # Fundamental Nyquist alias gap: |F(m)| should be 1.0 on integer grid, < 1.0 off grid!
    return {
        "axis": axis,
        "t_float": t_float,
        "on_grid_alias_amp_at_r_eq_m": grid_amps[m],
        "off_grid_alias_amp_at_r_eq_m": slide_amps[m],
        "on_grid_alias_amp_at_r_eq_2m": grid_amps[2 * m],
        "off_grid_alias_amp_at_r_eq_2m": slide_amps[2 * m],
        "max_alias_splitting_0_to_m": float(
            max(abs(slide_amps[r] - slide_amps[r + m]) for r in range(m))
        ),
        "on_grid_periodicity_err": float(
            max(abs(grid_amps[r] - grid_amps[r + m]) for r in range(m))
        ),
    }


def analyze_c7_witness(name: str, pts: List[List[int]]) -> Dict[str, object]:
    m = 7
    indep = verify_discrete_indep_exact(pts, m)
    assert indep["valid_independent_set"], f"{name} is not independent!"
    lin = linearity_diagnostics(pts, m)
    fourier = fourier_diagnostics(pts, m)
    contact, slide_cands = analyze_contact_graphs_and_slides(pts, m)
    box_slack = per_vertex_independent_box_slack(pts, m)
    lp_exp = solve_local_expansion_lp(pts, m)

    # Exact short directed-cycle jamming certificates on every non-DAG axis
    d = len(pts[0])
    cycle_certs = []
    dag_axes = []
    for ax in range(d):
        if contact["axes"][ax]["num_sccs"] == len(pts):
            dag_axes.append(ax)
        else:
            cyc = find_shortest_directed_cycle(pts, m, ax)
            if cyc is not None:
                cycle_certs.append(cyc)

    # Exact all-vertex off-grid continuous perturbation along all DAG axes (100% of vertices!)
    dag_all_vertex_pert = build_exact_dag_all_vertex_off_grid(pts, m, dag_axes)

    # For d=5 M=367, check exact rigidity of the 366-vertex core (removing sink vertex 95)
    core_check = None
    if len(pts) == 367:
        core_pts = [pts[i] for i in range(len(pts)) if i != 95]
        c_core, _ = analyze_contact_graphs_and_slides(core_pts, m)
        core_check = {
            "removed_vertex_index": 95,
            "removed_vertex": list(pts[95]),
            "core_size": len(core_pts),
            "core_all_axes_strongly_connected_rigid": c_core[
                "all_axes_strongly_connected_rigid_mod_translation"
            ],
            "core_axis_num_sccs": [ax["num_sccs"] for ax in c_core["axes"]],
        }

    slides_verified = []
    fourier_leakage = []
    # Verify exact rational slides for every distinct proper slide axis (up to 3)
    for axis, sset in slide_cands[:3]:
        slides_verified.append(
            check_floor_snap_on_slide(pts, m, axis, sset, Fraction(1, 4))
        )
        slides_verified.append(
            check_floor_snap_on_slide(pts, m, axis, sset, Fraction(1, 7))
        )
        fourier_leakage.append(
            continuous_fourier_leakage_on_slide(pts, m, axis, sset, 0.25)
        )

    # Also test a one-vertex deletion counterexample if all axes are rigid,
    # to measure exact local continuous slack gain from a single vacancy!
    vacancy_slack = None
    if not slide_cands:
        # Remove vertex 0 and measure new movable vertices & contact SCCs
        pts_minus_1 = pts[1:]
        c_m1, sc_m1 = analyze_contact_graphs_and_slides(pts_minus_1, m)
        b_m1 = per_vertex_independent_box_slack(pts_minus_1, m)
        vacancy_slack = {
            "size": len(pts_minus_1),
            "all_axes_rigid": c_m1["all_axes_strongly_connected_rigid_mod_translation"],
            "axis_num_sccs": [ax["num_sccs"] for ax in c_m1["axes"]],
            "movable_vertices_after_removing_v0": b_m1["single_vertex_movable_count"],
        }

    # Check exact discrete -> continuous scaling report (T_3.5 vs T_7)
    return {
        "name": name,
        "discrete_independence": indep,
        "linearity": lin,
        "fourier_Z7_d": fourier,
        "contact_graphs_and_sccs": contact,
        "per_vertex_box_slack_T3p5": box_slack,
        "local_expansion_lp_T3p5": lp_exp,
        "exact_directed_cycle_jamming_certs": cycle_certs,
        "exact_all_vertex_dag_off_grid_packing": dag_all_vertex_pert,
        "rigid_core_check": core_check,
        "exact_rational_off_grid_slides_T3p5": slides_verified,
        "continuous_fourier_alias_splitting": fourier_leakage,
        "single_vacancy_slack_check": vacancy_slack,
        "floor_snap_note": (
            "By floor-snap, every valid continuous packing in (R/3.5Z)^d with "
            "d_inf >= 1 maps via floor(2*x) mod 7 to a valid discrete independent "
            "set of the same size in C_7^{boxtimes d}; off-grid slides and greedy "
            "perturbations demonstrate non-rigidity / continuous slack / alias "
            "splitting without increasing cardinality M."
        ),
    }


# ---------------------------------------------------------------------------
# C_5^4 (25) and C_5^6 (125) Nonlinear Control Fixtures
# ---------------------------------------------------------------------------

def build_c5_sq() -> List[Tuple[int, int]]:
    return [(t, (2 * t) % 5) for t in range(5)]


def build_c5_4_linear() -> List[Tuple[int, int, int, int]]:
    c2 = build_c5_sq()
    return [a + b for a in c2 for b in c2]


def build_c5_4_cycle23_nonlin() -> List[Tuple[int, int, int, int]]:
    c2 = build_c5_sq()
    shifts = [(0, 0), (1, 0), (0, 2), (2, 3), (4, 1)]
    return [
        (a[0], a[1], (b[0] + shifts[idx][0]) % 5, (b[1] + shifts[idx][1]) % 5)
        for idx, a in enumerate(c2)
        for b in c2
    ]


def build_c5_6_linear() -> List[Tuple[int, ...]]:
    c2 = build_c5_sq()
    return [a + b + c for a in c2 for b in c2 for c in c2]


def build_c5_6_cycle23_nonlin() -> List[Tuple[int, ...]]:
    """Exact replica of verify_cycle23_sift.build_c5_nonlin_125 (seed 23)."""
    c2 = build_c5_sq()
    rng = np.random.default_rng(23)
    sh_b = [tuple(int(x) for x in rng.integers(0, 5, size=2)) for _ in range(5)]
    sh_c = [tuple(int(x) for x in rng.integers(0, 5, size=2)) for _ in range(25)]
    pts = []
    for ia, a in enumerate(c2):
        sb = sh_b[ia]
        for ib, b in enumerate(c2):
            b2 = ((b[0] + sb[0]) % 5, (b[1] + sb[1]) % 5)
            sc = sh_c[5 * ia + ib]
            for c in c2:
                pts.append(a + b2 + ((c[0] + sc[0]) % 5, (c[1] + sc[1]) % 5))
    return pts


def build_c5_6_algebraic_keyed_flat() -> List[Tuple[int, ...]]:
    """Explicit deterministic quadratic keyed-flat C_5^6 optimal 125-code."""
    pts = []
    for u in range(5):
        s1 = (u * u) % 5
        for v in range(5):
            s2 = (v * v + u * v) % 5
            for w in range(5):
                pts.append(
                    (
                        u,
                        (2 * u) % 5,
                        (v + s1) % 5,
                        (2 * v) % 5,
                        (w + s2) % 5,
                        (2 * w) % 5,
                    )
                )
    return pts


def analyze_c5_fixture(name: str, pts: Sequence[Sequence[int]]) -> Dict[str, object]:
    m = 5
    indep = verify_discrete_indep_exact(pts, m)
    assert indep["valid_independent_set"], f"{name} is not independent!"
    lin = linearity_diagnostics(pts, m)
    fourier = fourier_diagnostics(pts, m)
    contact, slide_cands = analyze_contact_graphs_and_slides(pts, m)
    box_slack = per_vertex_independent_box_slack(pts, m)
    lp_exp = solve_local_expansion_lp(pts, m)

    # Exact short directed-cycle jamming certificates on every non-DAG axis
    d = len(pts[0])
    cycle_certs = []
    dag_axes = []
    for ax in range(d):
        if contact["axes"][ax]["num_sccs"] == len(pts):
            dag_axes.append(ax)
        else:
            cyc = find_shortest_directed_cycle(pts, m, ax)
            if cyc is not None:
                cycle_certs.append(cyc)

    # Exact all-vertex off-grid continuous perturbation along all DAG axes (100% of vertices!)
    dag_all_vertex_pert = build_exact_dag_all_vertex_off_grid(pts, m, dag_axes)

    # For d=5 M=367, check exact rigidity of the 366-vertex core (removing sink vertex 95)
    core_check = None
    if len(pts) == 367:
        core_pts = [pts[i] for i in range(len(pts)) if i != 95]
        c_core, _ = analyze_contact_graphs_and_slides(core_pts, m)
        core_check = {
            "removed_vertex_index": 95,
            "removed_vertex": list(pts[95]),
            "core_size": len(core_pts),
            "core_all_axes_strongly_connected_rigid": c_core[
                "all_axes_strongly_connected_rigid_mod_translation"
            ],
            "core_axis_num_sccs": [ax["num_sccs"] for ax in c_core["axes"]],
        }
    slide_ex = None
    if slide_cands:
        ax, sset = slide_cands[0]
        slide_ex = check_floor_snap_on_slide(pts, m, ax, sset, Fraction(1, 4))
    return {
        "name": name,
        "discrete_independence": indep,
        "linearity": lin,
        "fourier_Z5_d": fourier,
        "contact_graphs_and_sccs": contact,
        "per_vertex_box_slack_T2p5": box_slack,
        "local_expansion_lp_T2p5": lp_exp,
        "example_exact_slide_T2p5": slide_ex,
    }


def main() -> int:
    # 1. Load staged C_7^4 (108) and C_7^5 (367) witnesses (read-only)
    w_d4 = json.loads(W_D4_PATH.read_text(encoding="utf-8"))
    w_d5 = json.loads(W_D5_PATH.read_text(encoding="utf-8"))
    pts_d4 = [list(map(int, v)) for v in w_d4["vertices"]]
    pts_d5 = [list(map(int, v)) for v in w_d5["vertices"]]
    assert len(pts_d4) == 108 and len(pts_d4[0]) == 4
    assert len(pts_d5) == 367 and len(pts_d5[0]) == 5

    c7_d4_report = analyze_c7_witness("C7_d4_M108_REPAIRED", pts_d4)
    c7_d5_report = analyze_c7_witness("C7_d5_M367_W55555", pts_d5)

    # 2. C_5 calibration controls (linear + nonlinear)
    c5_fixtures = [
        analyze_c5_fixture("C5_d4_M25_linear", build_c5_4_linear()),
        analyze_c5_fixture(
            "C5_d4_M25_keyed_flat_calibration_suite",
            c5_nonlinear_keyed_flat_4d(),
        ),
        analyze_c5_fixture(
            "C5_d4_M25_nonlin_cycle23",
            build_c5_4_cycle23_nonlin(),
        ),
        analyze_c5_fixture("C5_d6_M125_linear", build_c5_6_linear()),
        analyze_c5_fixture(
            "C5_d6_M125_nonlin_cycle23",
            build_c5_6_cycle23_nonlin(),
        ),
        analyze_c5_fixture(
            "C5_d6_M125_keyed_flat_algebraic",
            build_c5_6_algebraic_keyed_flat(),
        ),
    ]

    # 3. Quick calibration compass anchor (C_5, C_7, Cbar_7, G_27)
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A7c = build_complement(A7)
    _, G27 = build_g27()
    compass = {
        "vartheta_C5_sdp": lovasz_vartheta_sdp(A5),
        "vartheta_C5_exact": THETA_C5,
        "vartheta_C7_sdp": lovasz_vartheta_sdp(A7),
        "vartheta_C7_exact": VARTHETA_C7,
        "vartheta_C7_comp_sdp": lovasz_vartheta_sdp(A7c),
        "vartheta_C7_comp_exact": VARTHETA_C7_COMP,
        "vartheta_G27_sdp": lovasz_vartheta_sdp(G27),
        "vartheta_G27_exact": VARTHETA_G27,
        "haemers_rank_G27": int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float))),
    }

    output = {
        "agent": "p4_w19",
        "pod": "pod4_witness",
        "calibration_compass": compass,
        "continuous_torus_c7_witnesses": {
            "d4_M108": c7_d4_report,
            "d5_M367": c7_d5_report,
        },
        "c5_nonlinear_controls": c5_fixtures,
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
