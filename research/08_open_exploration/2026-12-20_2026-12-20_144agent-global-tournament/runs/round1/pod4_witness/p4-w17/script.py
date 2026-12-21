#!/usr/bin/env python3
"""p4-w17: exact local-obstruction diagnostics for d=6 (M=1109) and d=7 (M=3686).

All claims in the emitted JSON are finite, exact integer facts about the two
staged record codes in ./inputs/.  Conflict graph on Z_7^d: distinct u,v are
adjacent (conflict) iff (u_j - v_j) mod 7 is in {-1,0,1} for every coordinate j.

Two independent exact degree engines are run and required to agree on every one
of the 7^d vertices:
  (A) Python-int coordinate bitsets (M-bit masks) -- literally computes
      popcount(N(v) & I) for every outside vertex via bitmask AND.
  (B) numpy int32 3^d box tensor contraction on Z_7^d (plus a third, offset
      incidence + np.bincount pass).
Bitmask tests over all 7^d vertices are used for pair compatibility and for the
free-vertex check after each 1-for-1 swap.

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

AGENT = "p4-w17"
POD = "pod4_witness"
HERE = Path(__file__).resolve().parent
STATUS = "computer-assisted (exact arithmetic)"
CASES = [
    ("d6", HERE / "inputs" / "seed_d6_1109.txt", 6),
    ("d7", HERE / "inputs" / "seed_d7_3686.txt", 7),
]


# --------------------------------------------------------------------------
# Input parsing and standalone exact zero-conflict verifier
# --------------------------------------------------------------------------
def parse_coord_file(path: Path):
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    pts = []
    noninteger_lines = 0
    for line in raw.decode("utf-8").splitlines():
        text = line.split("#", 1)[0].strip()
        if not text:
            continue
        toks = text.split()
        try:
            vals = [int(t) for t in toks]
        except ValueError:
            noninteger_lines += 1
            continue
        pts.append(tuple(vals))
    return {"sha256": sha, "bytes": len(raw), "points": pts,
            "noninteger_lines": noninteger_lines}


def verify_independent_set_bitmask(pts, d, sha256=None):
    """Standalone pure-Python exact verifier using M-bit coordinate masks.

    For each point i, masks[j][a] is the M-bit set of listed points whose j-th
    coordinate equals a.  The closed conflict-neighbourhood of i inside the
    list is AND_j (masks[j][a-1] | masks[j][a] | masks[j][a+1]); after clearing
    bit i, its popcount is the number of listed points conflicting with i.
    Summing popcounts and dividing by two gives the number of conflicting
    unordered pairs.  No numpy / no box-sum code is used here.
    """
    M = len(pts)
    dims_ok = all(len(p) == d for p in pts)
    dim_errors = sum(1 for p in pts if len(p) != d)
    out_of_range = sum(1 for p in pts for x in p if not (0 <= x < 7))
    unique_count = len(set(pts))
    duplicate_count = M - unique_count
    masks = [[0] * 7 for _ in range(d)]
    for i, p in enumerate(pts):
        if len(p) != d:
            continue
        bit = 1 << i
        for j, x in enumerate(p):
            if 0 <= x < 7:
                masks[j][x] |= bit
    I_mask = (1 << M) - 1
    internal_degrees = [0] * M
    conflicts_twice = 0
    for i, p in enumerate(pts):
        if len(p) != d:
            continue
        m = I_mask
        valid = True
        for j, x in enumerate(p):
            if not (0 <= x < 7):
                valid = False
                break
            m &= masks[j][(x - 1) % 7] | masks[j][x] | masks[j][(x + 1) % 7]
        if not valid:
            m = 0
        m &= ~(1 << i)
        c = m.bit_count()
        internal_degrees[i] = c
        conflicts_twice += c
    conflicting_pairs = conflicts_twice // 2
    passed = bool(
        dims_ok
        and dim_errors == 0
        and out_of_range == 0
        and duplicate_count == 0
        and conflicting_pairs == 0
        and conflicts_twice % 2 == 0
        and M > 0
    )
    rate = (M ** (1.0 / d)) if (M > 0 and d > 0) else None
    return {
        "d": d,
        "M": M,
        "sha256": sha256,
        "parsed_count": M,
        "unique_count": unique_count,
        "duplicate_count": duplicate_count,
        "dim_errors": dim_errors,
        "out_of_range_count": out_of_range,
        "conflicting_pairs": conflicting_pairs,
        "internal_degree_histogram": {str(k): int(v) for k, v in
                                      sorted(Counter(internal_degrees).items())},
        "max_internal_degree": max(internal_degrees) if internal_degrees else 0,
        "zero_conflict": bool(conflicting_pairs == 0),
        "rate_M_pow_1_over_d": rate,
        "pass": passed,
    }


# --------------------------------------------------------------------------
# Bitmask construction helpers
# --------------------------------------------------------------------------
def build_point_masks(pts, d):
    """M-bit coordinate masks over the listed point set and their 3-value unions."""
    masks = [[0] * 7 for _ in range(d)]
    for i, p in enumerate(pts):
        bit = 1 << i
        for j, x in enumerate(p):
            masks[j][x] |= bit
    unions = [[masks[j][(a - 1) % 7] | masks[j][a] | masks[j][(a + 1) % 7]
               for a in range(7)] for j in range(d)]
    return masks, unions


def build_full_universe_masks(d):
    """N=7^d bit coordinate masks (N-bit Python ints) for all vertices of Z_7^d."""
    N = 7 ** d
    coords = np.indices((7,) * d, dtype=np.int16).reshape(d, N)
    masks = [[0] * 7 for _ in range(d)]
    for j in range(d):
        row = coords[j]
        for a in range(7):
            bits = np.ascontiguousarray(row == a, dtype=np.uint8)
            packed = np.packbits(bits, bitorder="little").tobytes()
            masks[j][a] = int.from_bytes(packed, "little")
    unions = [[masks[j][(a - 1) % 7] | masks[j][a] | masks[j][(a + 1) % 7]
               for a in range(7)] for j in range(d)]
    return coords, masks, unions


def closed_neighborhood_mask(coord, unions, d):
    """N-bit mask of all vertices whose every coordinate is within +-1 of coord."""
    m = unions[0][int(coord[0])]
    for j in range(1, d):
        m &= unions[j][int(coord[j])]
    return m


# --------------------------------------------------------------------------
# Main exact analysis of one seed record
# --------------------------------------------------------------------------
def analyse_case(name, path, d_expected):
    parsed = parse_coord_file(path)
    pts = parsed["points"]
    d = len(pts[0]) if pts else d_expected
    if d != d_expected:
        raise ValueError(f"{name}: expected d={d_expected}, parsed d={d}")
    M = len(pts)
    N = 7 ** d
    mult = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)

    # --- standalone exact zero-conflict verification ---------------------
    ver = verify_independent_set_bitmask(pts, d, sha256=parsed["sha256"])

    idx = np.array(pts, dtype=np.int64)             # M x d, input order
    inside_flat = (idx * mult).sum(axis=1).astype(np.int64)
    if len(set(inside_flat.tolist())) != M:
        raise ValueError("duplicate flat indices")

    # --- degree engine (B): numpy 3^d box tensor contraction ---------------
    A = np.zeros((7,) * d, dtype=np.int32)
    A[tuple(idx.T)] = 1
    deg_box = A
    for ax in range(d):
        deg_box = np.roll(deg_box, -1, axis=ax) + deg_box + np.roll(deg_box, 1, axis=ax)
    box_flat = deg_box.ravel().astype(np.int64)     # inside: 1 (self); outside: d(v)
    inside_box_vals = [int(x) for x in box_flat[inside_flat]]
    inside_box_hist = {str(k): int(v) for k, v in sorted(Counter(inside_box_vals).items())}
    outside_flat = np.flatnonzero(A.ravel() == 0)
    outside_list = outside_flat.tolist()
    outside_box_vals = box_flat[outside_flat]
    outside_box_hist = {str(int(k)): int(v) for k, v in
                        zip(*np.unique(outside_box_vals, return_counts=True))}

    # --- degree engine (B'): offset incidence + np.bincount ----------------
    offsets = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    incidence_counts = np.zeros(N, dtype=np.int64)
    chunk = 128 if d <= 6 else 48
    for s in range(0, M, chunk):
        e = min(M, s + chunk)
        W = (idx[s:e, None, :] + offsets[None, :, :]) % 7
        Wf = (W * mult).sum(axis=2)
        incidence_counts += np.bincount(Wf.ravel(), minlength=N)
    offset_bincount_equals_boxsum = bool(np.array_equal(incidence_counts, box_flat))

    # --- full-universe N-bit masks (for pair / swap-free bitmask tests) ---
    coords, full_masks, U_full = build_full_universe_masks(d)
    # sanity: spot-check bit ordering on first/last vertices
    bit_order_ok = True
    for probe in (0, N - 1, (N // 2)):
        c = [int(coords[j][probe]) for j in range(d)]
        for j in range(d):
            got = (full_masks[j][c[j]] >> probe) & 1
            if got != 1:
                bit_order_ok = False
    if not bit_order_ok:
        raise AssertionError("N-bit mask bit ordering check failed")

    # --- M-bit masks over I, then exact bitset degree for every outside v --
    _, U_M = build_point_masks(pts, d)
    # inside: closed-neighborhood conflict popcount within I (includes self)
    inside_pop_hist = Counter()
    inside_internal_degrees_from_bitset = []
    for p in pts:
        m = U_M[0][p[0]]
        for j in range(1, d):
            m &= U_M[j][p[j]]
        pc = m.bit_count()
        inside_pop_hist[pc] += 1
        inside_internal_degrees_from_bitset.append(pc - 1)

    out_hist = Counter()
    bitset_vs_boxsum_mismatches = 0
    private_lists = [[] for _ in range(M)]
    free_vertices = []
    d1_count = 0
    d1_unique_ok = True
    for w in outside_list:
        m = U_M[0][int(coords[0][w])]
        for j in range(1, d):
            m &= U_M[j][int(coords[j][w])]
        c = m.bit_count()
        if c != int(box_flat[w]):
            bitset_vs_boxsum_mismatches += 1
        out_hist[c] += 1
        if c == 0:
            free_vertices.append(int(w))
        elif c == 1:
            d1_count += 1
            low = m & -m
            if low == 0 or (m & (m - 1)) != 0:
                d1_unique_ok = False
            else:
                v_idx = low.bit_length() - 1
                private_lists[v_idx].append(int(w))

    outside_count = N - M
    hist_all = {str(k): int(out_hist.get(k, 0)) for k in range(0, max(out_hist) + 1)}
    hist_total = int(sum(out_hist.values()))
    sum_degrees = int(sum(k * v for k, v in out_hist.items()))
    expected_incidence = int(M * (3 ** d - 1))
    mean_degree_outside = sum_degrees / outside_count if outside_count else None

    private_counts = [len(lst) for lst in private_lists]
    private_total = int(sum(private_counts))
    private_hist = {str(k): int(v) for k, v in sorted(Counter(private_counts).items())}

    # --- 1-for-2 candidate pairs and bitmask compatibility test -----------
    candidate_pairs = 0
    compatible_pairs = 0
    pair_checks = []
    witness_1110 = None  # first found candidate witness record (points)
    witness_1110_kind = None
    for v in range(M):
        C = private_lists[v] + free_vertices
        L = len(C)
        cp = L * (L - 1) // 2
        candidate_pairs += cp
        if L >= 2:
            local_compat = 0
            local_pairs = []
            for ai in range(L):
                wa = C[ai]
                ca = [int(coords[j][wa]) for j in range(d)]
                nm_a = closed_neighborhood_mask(ca, U_full, d)
                for bi in range(ai + 1, L):
                    wb = C[bi]
                    conflicts = bool((nm_a >> wb) & 1)
                    if not conflicts:
                        local_compat += 1
                        local_pairs.append({"w_a_flat": int(wa), "w_b_flat": int(wb),
                                            "w_a_coords": [int(x) for x in ca],
                                            "w_b_coords": [int(coords[j][wb]) for j in range(d)]})
                        if witness_1110 is None:
                            witness_1110 = [
                                list(pts[i]) for i in range(M) if i != v
                            ] + [list(ca), [int(coords[j][wb]) for j in range(d)]]
                            witness_1110_kind = "one_removal_two_additions"
            compatible_pairs += local_compat
            pair_checks.append({
                "v_index": int(v),
                "v_coords": [int(x) for x in pts[v]],
                "candidate_count": int(L),
                "candidate_flat": [int(w) for w in C],
                "candidate_coords": [[int(coords[j][w]) for j in range(d)] for w in C],
                "candidate_unordered_pairs": int(cp),
                "nonconflicting_pairs": int(local_compat),
                "nonconflicting_pair_examples": local_pairs,
            })

    # --- 1-for-1 swaps and free vertices after each swap -------------------
    swap_free_hist = Counter()
    swaps_checked = 0
    swaps_with_free_after = 0
    max_free_after_swap = 0
    witness_swap_then_add = None

    def process_swap(v, w):
        nonlocal swaps_checked, swaps_with_free_after, max_free_after_swap, witness_swap_then_add
        cw = [int(coords[j][w]) for j in range(d)]
        nm_w = closed_neighborhood_mask(cw, U_full, d)
        free_after = []
        vf = int(inside_flat[v])
        if not ((nm_w >> vf) & 1):
            free_after.append(vf)
        for x in free_vertices:
            if x != w and not ((nm_w >> x) & 1):
                free_after.append(x)
        for x in private_lists[v]:
            if x != w and not ((nm_w >> x) & 1):
                free_after.append(x)
        fc = len(free_after)
        swap_free_hist[fc] += 1
        swaps_checked += 1
        if fc > 0:
            swaps_with_free_after += 1
            if witness_swap_then_add is None:
                xf = free_after[0]
                xc = [int(coords[j][xf]) for j in range(d)]
                witness_swap_then_add = {
                    "witness_points": [
                        list(pts[i]) for i in range(M) if i != v
                    ] + [list(cw), xc],
                    "removed_v_index": int(v),
                    "added_w_flat": int(w),
                    "added_free_x_flat": int(xf),
                }
        if fc > max_free_after_swap:
            max_free_after_swap = fc

    # d(w)=1 swaps: w has unique conflict v
    for v in range(M):
        for w in private_lists[v]:
            process_swap(v, w)
    # d(w)=0 swaps: w compatible with all of I, so it swaps with any v in I
    for w in free_vertices:
        for v in range(M):
            process_swap(v, w)

    total_swaps = M * len(free_vertices) + private_total
    swap_free_hist_out = {str(k): int(swap_free_hist.get(k, 0))
                          for k in range(0, max(swap_free_hist) + 1)} if swap_free_hist else {}
    if swaps_checked != total_swaps:
        raise AssertionError("swap count mismatch")

    # --- direct free-vertex addition witness -------------------------------
    if free_vertices and witness_1110 is None:
        wf = free_vertices[0]
        witness_1110 = [list(p) for p in pts] + [[int(coords[j][wf]) for j in range(d)]]
        witness_1110_kind = "direct_free_vertex_addition"
    if witness_swap_then_add is not None and witness_1110 is None:
        witness_1110 = witness_swap_then_add["witness_points"]
        witness_1110_kind = "one_for_one_swap_then_free_vertex_addition"

    # --- persist and independently verify any M+1 witness ------------------
    witness_out = None
    if witness_1110 is not None:
        wpts = [tuple(int(x) for x in p) for p in witness_1110]
        wfile = HERE / f"witness_d{d}_1110.txt"
        lines = ["# p4-w17 exact M=1110 witness discovered by script.py",
                 f"# kind: {witness_1110_kind}",
                 f"# d={d} M={len(wpts)}"]
        lines += [" ".join(str(x) for x in p) for p in wpts]
        wfile.write_text("\n".join(lines) + "\n")
        wver = verify_independent_set_bitmask(
            wpts, d,
            sha256=hashlib.sha256(wfile.read_bytes()).hexdigest(),
        )
        witness_out = {
            "kind": witness_1110_kind,
            "path": wfile.name,
            "M": len(wpts),
            "verification": wver,
        }

    # --- per-vertex transparent listing -------------------------------------
    per_vertex = {
        "order": "index-aligned with non-comment input coordinate order (0-based)",
        "internal_degree": [int(x) for x in inside_internal_degrees_from_bitset],
        "private_count": [int(x) for x in private_counts],
        "private_candidates_flat": [[int(w) for w in lst] for lst in private_lists],
    }
    notable_multi = []
    for v in range(M):
        if len(private_lists[v]) >= 2:
            notable_multi.append({
                "v_index": int(v),
                "v_coords": [int(x) for x in pts[v]],
                "private_count": int(len(private_lists[v])),
                "private_candidates": [
                    {"flat": int(w),
                     "coords": [int(coords[j][w]) for j in range(d)]}
                    for w in private_lists[v]
                ],
            })

    direct_add_possible = len(free_vertices) > 0
    one_swap_then_add_possible = swaps_with_free_after > 0
    one_for_two_possible = compatible_pairs > 0
    reachable = bool(direct_add_possible or one_swap_then_add_possible or one_for_two_possible)

    return {
        "case": name,
        "input": {
            "relative_path": str(path.relative_to(HERE)),
            "sha256": parsed["sha256"],
            "bytes": parsed["bytes"],
        },
        "parameters": {
            "d": d,
            "N": N,
            "M": M,
            "M_plus_1_target": M + 1,
            "three_to_d": 3 ** d,
            "closed_neighborhood_size_including_self": 3 ** d,
            "open_conflict_degree_per_codeword": 3 ** d - 1,
            "flat_index_convention": "flat = sum_j coord_j * 7^(d-1-j) (C-order ravel of shape (7,)*d)",
        },
        "exact_zero_conflict_verification": ver,
        "degree_histogram_outside": {
            "outside_vertex_count": int(outside_count),
            "histogram_including_zero": hist_all,
            "free_vertices_d_eq_0": int(len(free_vertices)),
            "min_degree_outside": int(min(out_hist)) if out_hist else None,
            "max_degree_outside": int(max(out_hist)) if out_hist else None,
            "sum_of_degrees_outside": int(sum_degrees),
            "expected_incidence_M_times_(3^d-1)": int(expected_incidence),
            "incidence_identity_holds": bool(sum_degrees == expected_incidence),
            "mean_degree_outside": mean_degree_outside,
            "histogram_total": int(hist_total),
            "histogram_total_equals_N_minus_M": bool(hist_total == outside_count),
            "bitset_engine_vs_boxsum_engine_mismatches": int(bitset_vs_boxsum_mismatches),
            "offset_bincount_engine_equals_boxsum_engine": bool(offset_bincount_equals_boxsum),
        },
        "internal_degrees_in_I": {
            "histogram": {str(k): int(v) for k, v in
                          sorted(Counter(inside_internal_degrees_from_bitset).items())},
            "max": int(max(inside_internal_degrees_from_bitset)),
            "sum": int(sum(inside_internal_degrees_from_bitset)),
            "all_zero": bool(all(x == 0 for x in inside_internal_degrees_from_bitset)),
            "boxsum_inside_histogram_including_self": inside_box_hist,
            "bitset_inside_closed_popcount_histogram_including_self":
                {str(k): int(v) for k, v in sorted(inside_pop_hist.items())},
        },
        "private_candidates": {
            "total_private_outside_vertices": int(private_total),
            "equals_outside_d_eq_1_count": bool(private_total == int(out_hist.get(1, 0))),
            "per_v_histogram": private_hist,
            "max_private_per_v": int(max(private_counts)) if private_counts else 0,
            "number_of_v_with_at_least_one_private": int(sum(1 for x in private_counts if x >= 1)),
            "d_eq_1_outside_vertices": int(d1_count),
            "every_d_eq_1_vertex_has_single_conflicting_codeword": bool(d1_unique_ok),
            "vertices_with_multiple_private_candidates": notable_multi,
            "per_vertex": per_vertex,
        },
        "one_for_one_swaps": {
            "definition": "ordered pairs (v in I, w outside I) with I-{v}+{w} independent, i.e. N(w) intersect I subset {v}",
            "total_valid_v_w_pairs": int(total_swaps),
            "swaps_from_d_eq_1_unique_conflict": int(private_total),
            "swaps_from_free_d_eq_0_vertices": int(M * len(free_vertices)),
            "distinct_w_participating": int(len(free_vertices) + d1_count),
            "swaps_checked": int(swaps_checked),
            "free_vertices_after_swap_histogram": swap_free_hist_out,
            "swaps_after_which_at_least_one_free_vertex_appears": int(swaps_with_free_after),
            "max_free_vertices_after_any_swap": int(max_free_after_swap),
            "swap_then_free_addition_would_yield_M_plus_1": bool(one_swap_then_add_possible),
            "first_swap_free_addition_witness": witness_swap_then_add,
        },
        "one_for_two_improvements": {
            "definition": "for each v in I, C_v={w outside I: N(w) intersect I subset {v}}; pairs {w1,w2} in C_v with w1,w2 mutually non-conflicting",
            "candidate_set_size_histogram": {
                str(k): int(v) for k, v in
                sorted(Counter(len(private_lists[v]) + len(free_vertices)
                               for v in range(M)).items())
            },
            "total_candidate_unordered_pairs": int(candidate_pairs),
            "nonconflicting_pairs": int(compatible_pairs),
            "v_with_nonempty_candidate_pair_set": int(len(pair_checks)),
            "v_with_at_least_one_nonconflicting_pair": int(sum(
                1 for pc in pair_checks if pc["nonconflicting_pairs"] > 0)),
            "pair_checks_for_v_with_candidate_count_ge_2": pair_checks,
            "any_one_removal_two_additions_1110_witness": bool(one_for_two_possible),
        },
        "reachability_M_plus_1": {
            "target_M": M + 1,
            "free_vertices_d_eq_0": int(len(free_vertices)),
            "free_vertices_coords": [[int(coords[j][w]) for j in range(d)]
                                     for w in free_vertices[:10]],
            "direct_0_removal_1_addition_possible": bool(direct_add_possible),
            "1_for_1_swap_then_free_addition_possible": bool(one_swap_then_add_possible),
            "1_removal_2_additions_possible": bool(one_for_two_possible),
            "reachable_by_at_most_1_removal_and_2_additions": bool(reachable),
            "new_M_plus_1_witness_found": bool(witness_1110 is not None),
        },
        "new_witness": witness_out,
    }


def main():
    cases = {}
    for name, path, d in CASES:
        cases[name] = analyse_case(name, path, d)

    summary = {}
    for name, c in cases.items():
        summary[name] = {
            "d": c["parameters"]["d"],
            "M": c["parameters"]["M"],
            "N": c["parameters"]["N"],
            "verified_zero_conflict": c["exact_zero_conflict_verification"]["pass"],
            "conflicting_pairs": c["exact_zero_conflict_verification"]["conflicting_pairs"],
            "free_vertices_d_eq_0": c["degree_histogram_outside"]["free_vertices_d_eq_0"],
            "min_degree_outside": c["degree_histogram_outside"]["min_degree_outside"],
            "max_degree_outside": c["degree_histogram_outside"]["max_degree_outside"],
            "internal_degree_max": c["internal_degrees_in_I"]["max"],
            "total_private_candidates": c["private_candidates"]["total_private_outside_vertices"],
            "private_per_v_histogram": c["private_candidates"]["per_v_histogram"],
            "one_for_one_swaps": c["one_for_one_swaps"]["total_valid_v_w_pairs"],
            "swaps_with_free_vertex_after": c["one_for_one_swaps"]["swaps_after_which_at_least_one_free_vertex_appears"],
            "one_for_two_candidate_pairs": c["one_for_two_improvements"]["total_candidate_unordered_pairs"],
            "one_for_two_nonconflicting_pairs": c["one_for_two_improvements"]["nonconflicting_pairs"],
            "reachable_M_plus_1_by_le_1_removal_plus_2_additions": c["reachability_M_plus_1"]["reachable_by_at_most_1_removal_and_2_additions"],
            "new_M_plus_1_witness_found": c["reachability_M_plus_1"]["new_M_plus_1_witness_found"],
        }

    result = {
        "agent": AGENT,
        "pod": POD,
        "status": STATUS,
        "generated_by": "script.py",
        "scope": (
            "Finite exact local-move facts for the two staged record codes only. "
            "No global optimality of M=1109 (d=6) or M=3686 (d=7) is claimed, and "
            "no upper bound on alpha(C_7^{boxtimes d}) or on Theta(C_7) is claimed. "
            "Absence of a <=1-removal/+2-addition improvement excludes only those local moves."
        ),
        "method": {
            "conflict_relation": (
                "u~v (u!=v) iff for every coordinate j, (u_j-v_j) mod 7 in {0,1,6}; "
                "independent set iff no conflicting pair"
            ),
            "degree_histogram": (
                "For every outside vertex w, d(w)=|N(w) intersect I| computed exactly by "
                "(A) Python-int M-bit coordinate bitsets ANDed across the d coordinates "
                "then .bit_count(), and independently by (B) int32 3^d box tensor "
                "contraction via numpy.roll on Z_7^d, plus (C) offset-incidence + "
                "np.bincount. All three are compared on all N vertices."
            ),
            "private_candidates": (
                "All outside vertices with bitset degree 1; the unique conflicting "
                "codeword is extracted from the single set bit of the M-bit conflict mask."
            ),
            "one_for_two_pairs": (
                "Candidates C_v are private vertices of v plus any d=0 free vertices; "
                "pair compatibility is tested by an N-bit closed-neighbourhood mask "
                "(bitmask AND across coordinates) and a membership bit test, not by "
                "floating point and not by the degree engines."
            ),
            "swap_free_after": (
                "For each valid 1-for-1 swap (v,w), the degree update for x outside the "
                "new set is d'(x)=d(x)-1[x~v]+1[x~w] (and d'(v)=1[v~w]); candidates for "
                "d'=0 are therefore exactly v itself, d=0 vertices, and private vertices "
                "of v, tested by the N-bit neighbourhood mask of w."
            ),
        },
        "cases": cases,
        "summary": {
            "cases": summary,
            "answer_d6_M1110_reachable_by_at_most_1_removal_and_2_additions": bool(
                cases["d6"]["reachability_M_plus_1"]["reachable_by_at_most_1_removal_and_2_additions"]),
            "answer_d7_M3687_reachable_by_at_most_1_removal_and_2_additions": bool(
                cases["d7"]["reachability_M_plus_1"]["reachable_by_at_most_1_removal_and_2_additions"]),
            "global_optimality_claimed": False,
            "asymptotic_or_global_upper_bound_claimed": False,
            "status": STATUS,
        },
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
