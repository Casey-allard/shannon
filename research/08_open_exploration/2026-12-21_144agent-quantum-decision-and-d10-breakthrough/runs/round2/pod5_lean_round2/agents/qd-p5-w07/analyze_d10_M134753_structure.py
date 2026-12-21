#!/usr/bin/env python3
"""Exact structural analysis of the verified d=10 M=134753 witness.

Witness (campaign read-only):
  runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json
  sha256 661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94

Outputs (written next to this script):
  certificate_data.json   9 column classes C0..C8, row-class permutation sigma,
                          row fibers F0..F8, 36 pair-separation entries,
                          containment matrices, index maps
  structure_report.json   fiber census, all counts, verification booleans
  analysis_output.txt     human-readable captured output

Everything is exact integer arithmetic.  Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_d10_M134753_structure.py
"""
from __future__ import annotations

import collections
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
WITNESS = CAMPAIGN / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w02" / "witness_d10_M134753_canonicalPS.json"

EXPECTED_SHA256 = "661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94"
D = 10
D1 = D2 = 5
M_EXPECTED = 134753

# Lead's claimed data (message of Round 2, task-45), to be checked exactly.
LEAD_RC_SIZES = [32, 327, 3, 5, 5, 3, 290, 26, 19]
LEAD_CC_SIZES = [32, 327, 5, 3, 3, 5, 290, 26, 19]
LEAD_F_SIZES = [367, 359, 348, 341, 26, 19, 8, 8, 8]
LEAD_SIGMA = [0, 1, 3, 2, 5, 4, 6, 7, 8]
LEAD_F_FORMULAS = {
    "F0": ["C0", "C1", "C2", "C3"],
    "F1": ["C0", "C1"],
    "F2": ["C0", "C6", "C7"],
    "F3": ["C0", "C6", "C8"],
    "F4": ["C7"],
    "F5": ["C8"],
    "F6": ["C2", "C3"],
    "F7": ["C2", "C4"],
    "F8": ["C3", "C5"],
}

_lines: list[str] = []


def log(msg: str = "") -> None:
    print(msg)
    _lines.append(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cyc7(a: int, b: int) -> int:
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflict(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    return all(cyc7(a[i], b[i]) <= 1 for i in range(len(a)))


def independent(S) -> tuple[bool, int, int]:
    L = sorted(S)
    bad = 0
    for i in range(len(L)):
        ai = L[i]
        for j in range(i + 1, len(L)):
            if conflict(ai, L[j]):
                bad += 1
    return bad == 0, len(L), bad


def cross_conflicts(A, B) -> int:
    bad = 0
    for a in A:
        for b in B:
            if conflict(a, b):
                bad += 1
    return bad


def main() -> None:
    log("=" * 78)
    log("qd-p5-w07 (Round 2) exact structural analysis of d=10 M=134753 witness")
    log("=" * 78)

    sha = sha256_file(WITNESS)
    log("witness path (relative to campaign):")
    log("  runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json")
    log(f"witness sha256 : {sha}")
    assert sha == EXPECTED_SHA256, "witness sha256 mismatch"
    log("witness sha256 matches expected: True")

    with WITNESS.open("r", encoding="utf-8") as f:
        obj = json.load(f)
    assert obj["kind"] == "discrete_z7"
    assert obj["d"] == D
    pts = [tuple(int(c) for c in p) for p in obj["points"]]
    M = len(pts)
    assert M == M_EXPECTED == obj["claimed_M"]
    assert len(set(pts)) == M
    assert all(len(p) == D and all(0 <= c <= 6 for c in p) for p in pts)
    assert pts == sorted(pts), "witness points expected lexicographically sorted"
    log(f"witness_id     : {obj.get('witness_id')}")
    log(f"kind, d, M     : {obj['kind']}, {obj['d']}, {M}")
    log(f"claimed_M      : {obj['claimed_M']}; distinct points: {len(set(pts))}")
    log("all coords in Z7^10, lexicographically sorted: True")
    log(f"source         : {json.dumps(obj.get('source'), sort_keys=True)[:900]}")
    log(f"notes          : {str(obj.get('notes'))[:400]}")
    log()

    A = [p[:D1] for p in pts]
    B = [p[D1:] for p in pts]
    rowmap: dict[tuple[int, ...], set[tuple[int, ...]]] = collections.defaultdict(set)
    colmap: dict[tuple[int, ...], set[tuple[int, ...]]] = collections.defaultdict(set)
    for a, b in zip(A, B):
        rowmap[a].add(b)
        colmap[b].add(a)
    assert sum(len(v) for v in rowmap.values()) == M
    assert sum(len(v) for v in colmap.values()) == M

    row_fiber_hist = dict(sorted(collections.Counter(len(v) for v in rowmap.values()).items()))
    col_fiber_hist = dict(sorted(collections.Counter(len(v) for v in colmap.values()).items()))
    runs: list[list] = []
    for a in A:
        if runs and runs[-1][0] == a:
            runs[-1][1] += 1
        else:
            runs.append([a, 1])
    run_hist = dict(sorted(collections.Counter(r[1] for r in runs).items()))
    log("fiber census")
    log(f"  distinct first-half values  : {len(rowmap)}")
    log(f"  distinct second-half values : {len(colmap)}")
    log(f"  distinct full pairs         : {len(set(zip(A, B)))}")
    log(f"  row fiber-size histogram    : {row_fiber_hist}")
    log(f"  col fiber-size histogram    : {col_fiber_hist}")
    log(f"  file-order first-run count  : {len(runs)}; run-size hist: {run_hist}")
    log()

    # ---- row classes and column classes ------------------------------------
    # row class = rows with identical fiber (column set); col class = columns with identical row set
    rc_groups: dict[frozenset, set[tuple[int, ...]]] = collections.defaultdict(set)
    for a, cs in rowmap.items():
        rc_groups[frozenset(cs)].add(a)
    cc_groups: dict[frozenset, set[tuple[int, ...]]] = collections.defaultdict(set)
    for b, rs in colmap.items():
        cc_groups[frozenset(rs)].add(b)
    assert len(rc_groups) == 9 and len(cc_groups) == 9
    rc_family = list(rc_groups.values())
    cc_family = list(cc_groups.values())
    family_equal = set(map(frozenset, rc_family)) == set(map(frozenset, cc_family))
    assert family_equal, "row-class family must equal column-class family as tuple sets"
    log("row classes / column classes")
    log("  number of distinct row fibers / column fibers : 9 / 9")
    log(f"  row-class family equals column-class family   : {family_equal}")

    # ---- order F_i and RC_i in the lead's indexing -------------------------
    items = list(rc_groups.items())  # (colset = F, rowclass = RC)
    first6 = sorted([x for x in items if len(x[0]) != 8], key=lambda x: -len(x[0]))
    last3 = sorted([x for x in items if len(x[0]) == 8], key=lambda x: -len(x[1]))
    assert len(first6) == 6 and len(last3) == 3
    ordered = first6 + last3
    F_sets = {i: ordered[i][0] for i in range(9)}
    RC_sets = {i: ordered[i][1] for i in range(9)}
    f_sizes = [len(F_sets[i]) for i in range(9)]
    rc_sizes = [len(RC_sets[i]) for i in range(9)]
    log(f"  F sizes (ordered)  : {f_sizes} == lead {LEAD_F_SIZES}: {f_sizes == LEAD_F_SIZES}")
    log(f"  RC sizes (ordered) : {rc_sizes} == lead {LEAD_RC_SIZES}: {rc_sizes == LEAD_RC_SIZES}")
    assert f_sizes == LEAD_F_SIZES
    assert rc_sizes == LEAD_RC_SIZES

    # ---- identify column classes C0..C8 ------------------------------------
    by_size: dict[int, list[frozenset]] = collections.defaultdict(list)
    for c in cc_family:
        by_size[len(c)].append(c)
    assert len(by_size[32]) == 1 and len(by_size[327]) == 1 and len(by_size[290]) == 1
    assert len(by_size[26]) == 1 and len(by_size[19]) == 1
    assert len(by_size[5]) == 2 and len(by_size[3]) == 2
    C0 = by_size[32][0]
    C1 = by_size[327][0]
    C6 = by_size[290][0]
    C7 = by_size[26][0]
    C8 = by_size[19][0]
    rem = F_sets[0] - C0 - C1
    assert len(rem) == 8
    C2 = [c for c in by_size[5] if c <= rem]
    C3 = [c for c in by_size[3] if c <= rem]
    assert len(C2) == 1 and len(C3) == 1
    C2, C3 = C2[0], C3[0]
    C4 = F_sets[7] - C2
    C5 = F_sets[8] - C3
    assert len(C4) == 3 and len(C5) == 5
    assert C4 in cc_family and C5 in cc_family
    C = {"C0": C0, "C1": C1, "C2": C2, "C3": C3, "C4": C4, "C5": C5,
         "C6": C6, "C7": C7, "C8": C8}
    c_sizes = [len(C[f"C{i}"]) for i in range(9)]
    log(f"  C sizes            : {c_sizes} == lead {LEAD_CC_SIZES}: {c_sizes == LEAD_CC_SIZES}")
    assert c_sizes == LEAD_CC_SIZES
    assert sum(c_sizes) == 710
    # classes partition both half-value sets
    for i in range(9):
        for j in range(i + 1, 9):
            assert not (C[f"C{i}"] & C[f"C{j}"])
    classes_union = set().union(*C.values())
    assert len(classes_union) == 710 == len(rowmap) == len(colmap)
    assert classes_union == set(rowmap) == set(colmap)
    log("  9 classes are pairwise disjoint and partition both half-value sets (710 pts): True")
    log()

    # ---- check lead's formulas and permutation -----------------------------
    F_def = {}
    for i in range(9):
        name = f"F{i}"
        s = set()
        for cname in LEAD_F_FORMULAS[name]:
            s |= C[cname]
        F_def[name] = s
    formula_ok = [F_def[f"F{i}"] == set(F_sets[i]) for i in range(9)]
    log("lead formulas F_i = unions of C classes")
    for i in range(9):
        log(f"  F{i} = {' + '.join(LEAD_F_FORMULAS[f'F{i}']):<11} size {len(F_sets[i]):>3}: match {formula_ok[i]}")
    assert all(formula_ok)
    rc_equals_sigma = []
    for i in range(9):
        target = C[f"C{LEAD_SIGMA[i]}"]
        ok = set(RC_sets[i]) == target
        rc_equals_sigma.append(ok)
        log(f"  RC{i} == C{LEAD_SIGMA[i]} (size {len(target)}): {ok}")
    assert all(rc_equals_sigma)
    log("  sigma = [C0,C1,C3,C2,C5,C4,C6,C7,C8] verified exactly: True")
    log()

    # ---- all 18 factor sets: exact independence ----------------------------
    factor_names = [f"RC{i}" for i in range(9)] + [f"F{i}" for i in range(9)]
    factor_sets = {f"RC{i}": set(RC_sets[i]) for i in range(9)}
    factor_sets.update({f"F{i}": set(F_sets[i]) for i in range(9)})
    independence = {}
    total_indep_pairs = 0
    log("all 18 factor sets: exact independence in Z7^5 (brute-force pair checks)")
    for name in factor_names:
        ok, n, bad = independent(factor_sets[name])
        npairs = n * (n - 1) // 2
        total_indep_pairs += npairs
        independence[name] = {"size": n, "unordered_pairs_checked": npairs,
                              "conflicting_pairs": bad, "independent": ok}
        assert ok and bad == 0, name
        log(f"  {name:>3} : size {n:>3}, pairs {npairs:>6}, conflicts {bad} -> independent {ok}")
    log(f"  total independent pair checks: {total_indep_pairs}")
    distinct_factor_sets = len({frozenset(v) for v in factor_sets.values()})
    log(f"  distinct factor sets among the 18 named sets: {distinct_factor_sets} "
        f"(F4==RC7, F5==RC8)")
    log()

    # ---- all 36 rectangle-pair separations (row and column sides) ----------
    rows_rc = {i: sorted(RC_sets[i]) for i in range(9)}
    cols_f = {i: sorted(F_sets[i]) for i in range(9)}
    sep_entries = []
    all_sep_ok = True
    all_disjoint_ok = True
    chosen_total = 0
    min_total = 0
    chosen_row = 0
    chosen_col = 0
    both_sides_ok = 0
    log("36 unordered rectangle-pair separation certificates (both row and column sides)")
    for i in range(9):
        for j in range(i + 1, 9):
            row_pairs = len(rows_rc[i]) * len(rows_rc[j])
            row_bad = cross_conflicts(rows_rc[i], rows_rc[j])
            col_pairs = len(cols_f[i]) * len(cols_f[j])
            col_bad = cross_conflicts(cols_f[i], cols_f[j])
            row_ok = row_bad == 0
            col_ok = col_bad == 0
            assert row_ok or col_ok, (i, j, "no separating side")
            all_sep_ok = all_sep_ok and (row_ok or col_ok)
            if row_ok and col_ok:
                both_sides_ok += 1
            if row_ok:
                chosen = "row"
                chosen_pairs = row_pairs
                chosen_row += 1
            else:
                chosen = "column"
                chosen_pairs = col_pairs
                chosen_col += 1
            chosen_total += chosen_pairs
            min_total += min(p for ok, p in ((row_ok, row_pairs), (col_ok, col_pairs)) if ok)
            row_inter = len(set(RC_sets[i]) & set(RC_sets[j]))
            col_inter = len(set(F_sets[i]) & set(F_sets[j]))
            disjoint_ok = (row_inter == 0) or (col_inter == 0)
            assert disjoint_ok, (i, j, "rectangles not disjoint")
            all_disjoint_ok = all_disjoint_ok and disjoint_ok
            sep_entries.append({
                "i": i, "j": j,
                "row_pairs_checked": row_pairs,
                "row_conflicting_pairs": row_bad,
                "row_cross_independent": row_ok,
                "col_pairs_checked": col_pairs,
                "col_conflicting_pairs": col_bad,
                "col_cross_independent": col_ok,
                "both_sides_ok": bool(row_ok and col_ok),
                "chosen_side": chosen,
                "chosen_pairs": chosen_pairs,
                "row_factor_intersection_size": row_inter,
                "col_factor_intersection_size": col_inter,
                "factor_disjoint": disjoint_ok,
            })
            log(f"  ({i},{j}): row {row_pairs:>6} pairs, {row_bad:>5} conflicts; "
                f"col {col_pairs:>7} pairs, {col_bad:>5} conflicts -> {chosen} "
                f"({chosen_pairs} pairs); row∩col={row_inter}/{col_inter}")
    assert all_sep_ok and all_disjoint_ok
    log(f"  all 36 pairs separated in row or column: {all_sep_ok}")
    log(f"  all 36 rectangle pairs disjoint by a factor: {all_disjoint_ok}")
    log(f"  chosen sides: row {chosen_row}, column {chosen_col}; both sides ok: {both_sides_ok}")
    log(f"  chosen separation pair checks: {chosen_total} (minimum: {min_total})")
    log()

    # ---- containment relations ---------------------------------------------
    rc_subset_f = {}
    for i in range(9):
        subs = [a for a in range(9) if set(RC_sets[i]) <= set(F_sets[a])]
        rc_subset_f[f"RC{i}"] = subs
    f_subset_f = {}
    for i in range(9):
        subs = [a for a in range(9) if set(F_sets[i]) <= set(F_sets[a])]
        f_subset_f[f"F{i}"] = subs
    class_subset_f = {}
    for j in range(9):
        subs = [a for a in range(9) if set(C[f"C{j}"]) <= set(F_sets[a])]
        class_subset_f[f"C{j}"] = subs
    log("containment relations (as subsets of Z7^5)")
    for i in range(9):
        log(f"  RC{i} subset of F_a for a in {rc_subset_f[f'RC{i}']}")
    for i in range(9):
        log(f"  F{i}  subset of F_a for a in {f_subset_f[f'F{i}']}")
    strict_f = {f"F{i}": [a for a in f_subset_f[f"F{i}"] if a != i] for i in range(9)}
    log(f"  strict F containments F_i ⊂ F_a (a≠i): "
        f"{ {k: v for k, v in strict_f.items() if v} }")
    # containment consistency: RC_i = C_sigma(i)
    for i in range(9):
        assert rc_subset_f[f"RC{i}"] == class_subset_f[f"C{LEAD_SIGMA[i]}"]
    log()

    # ---- materialize the 9 rectangles and compare to the witness -----------
    expanded = []
    pair_to_rect = {}
    for i in range(9):
        for a in sorted(RC_sets[i]):
            for b in sorted(F_sets[i]):
                key = (a, b)
                assert key not in pair_to_rect, ("rectangle overlap", i)
                pair_to_rect[key] = i
                expanded.append(a + b)
    assert len(expanded) == M
    assert len(set(expanded)) == M
    rect_sizes = [len(RC_sets[i]) * len(F_sets[i]) for i in range(9)]
    log("materialized 9-rectangle union")
    log(f"  rectangle sizes : {rect_sizes}; sum {sum(rect_sizes)} == M {M}: {sum(rect_sizes) == M}")
    log(f"  generated points / distinct: {len(expanded)} / {len(set(expanded))}")
    union_equals_seed = sorted(expanded) == pts
    log(f"  sorted generated == witness : {union_equals_seed}")
    assert union_equals_seed
    log()

    # ---- index maps in witness order ---------------------------------------
    point_to_rect = []
    left_index = []
    right_index = []
    rect_counts = [0] * 9
    for p in pts:
        a, b = p[:D1], p[D1:]
        rid = pair_to_rect[(a, b)]
        point_to_rect.append(rid)
        left_index.append(rows_rc[rid].index(a))
        right_index.append(cols_f[rid].index(b))
        rect_counts[rid] += 1
    assert rect_counts == rect_sizes
    log(f"  rectangle counts in witness order: {rect_counts}")
    log("  every witness point maps to a unique rectangle and factor indices: True")
    log()

    # ---- packing conclusion -------------------------------------------------
    log("exact packing verification (structured 9-rectangle proof)")
    log("  within each rectangle: RC_i and F_i are packings in Z7^5 (brute-force exact)")
    log("  between rectangles: for all 36 pairs the chosen row or column factor pair is")
    log("    cross-independent (brute-force exact) => product points never conflict")
    log("  rectangles pairwise disjoint: row classes RC_i are pairwise disjoint")
    log(f"  RESULT: d=10, M={M} exact packing verified: True")
    log()

    # ---- certificate_data.json ---------------------------------------------
    C_lists = {f"C{i}": [list(x) for x in sorted(C[f"C{i}"])] for i in range(9)}
    F_lists = {f"F{i}": [list(x) for x in sorted(F_sets[i])] for i in range(9)}
    RC_lists = {f"RC{i}": [list(x) for x in sorted(RC_sets[i])] for i in range(9)}
    class_index_of_value = {}
    for j in range(9):
        for x in sorted(C[f"C{j}"]):
            class_index_of_value[",".join(str(c) for c in x)] = j

    counts = {
        "witness_M": M,
        "distinct_first_half_values": len(rowmap),
        "distinct_second_half_values": len(colmap),
        "witness_points": M,
        "class_total": sum(c_sizes),
        "class_count": 9,
        "row_class_total": sum(rc_sizes),
        "f_total": sum(f_sizes),
        "rectangle_sizes": rect_sizes,
        "sum_rectangle_sizes": sum(rect_sizes),
        "rectangle_counts_in_witness_order": rect_counts,
        "generated_rect_points": len(expanded),
        "independent_pair_checks_18_factor_sets": total_indep_pairs,
        "chosen_separation_pair_checks": chosen_total,
        "minimal_separation_pair_checks": min_total,
        "total_cached_side_condition_pair_checks": total_indep_pairs + chosen_total,
        "row_separated_pair_count": chosen_row,
        "col_separated_pair_count": chosen_col,
    }
    containment = {
        "RC_subset_F_a": rc_subset_f,
        "F_subset_F_a": f_subset_f,
        "C_subset_F_a": class_subset_f,
        "strict_F_containments": {k: v for k, v in strict_f.items() if v},
        "note": "RC_i = C_{sigma[i]}; all containments are exact subset checks on Z7^5 tuples.",
    }
    cert = {
        "certificate_version": "qd-p5-w07-r2-d10-M134753-quotient9/1",
        "witness_file": "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json",
        "witness_sha256": sha,
        "d": D, "d1": D1, "d2": D2, "M": M,
        "class_order": [f"C{i}" for i in range(9)],
        "class_sizes": {f"C{i}": c_sizes[i] for i in range(9)},
        "classes": C_lists,
        "row_class_permutation_sigma": LEAD_SIGMA,
        "row_class_of_class": {f"RC{i}": f"C{LEAD_SIGMA[i]}" for i in range(9)},
        "row_class_sizes": {f"RC{i}": rc_sizes[i] for i in range(9)},
        "row_classes": RC_lists,
        "f_formulas": LEAD_F_FORMULAS,
        "f_sizes": {f"F{i}": f_sizes[i] for i in range(9)},
        "f_sets": F_lists,
        "rectangles": [
            {"id": i, "row_class": f"RC{i}", "col_fiber": f"F{i}",
             "left_size": rc_sizes[i], "right_size": f_sizes[i], "size": rect_sizes[i]}
            for i in range(9)
        ],
        "pair_separation": sep_entries,
        "independence": independence,
        "containment": containment,
        "counts": counts,
        "index_maps": {
            "note": ("For witness point index i: point_to_rectangle[i] is the unique rectangle id; "
                     "rectangle_left_index[i] indexes sorted(row_classes[RC_r]) and "
                     "rectangle_right_index[i] indexes sorted(f_sets[F_r])."),
            "point_to_rectangle": point_to_rect,
            "rectangle_left_index": left_index,
            "rectangle_right_index": right_index,
            "class_index_of_value": class_index_of_value,
        },
    }
    cert_path = HERE / "certificate_data.json"
    with cert_path.open("w", encoding="utf-8") as f:
        json.dump(cert, f, separators=(",", ":"), sort_keys=False)
        f.write("\n")
    cert_sha = sha256_file(cert_path)

    report = {
        "agent": "qd-p5-w07",
        "round": "round2",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "task": "task-45 exact structural analysis of verified d10 M=134753 witness",
        "witness_file": cert["witness_file"],
        "witness_sha256": sha,
        "witness_sha256_matches_expected": sha == EXPECTED_SHA256,
        "witness_id": obj.get("witness_id"),
        "d": D, "M": M,
        "distinct_points": len(set(pts)),
        "all_coords_in_Z7": True,
        "lexicographically_sorted": True,
        "halves": {
            "distinct_first_half_values": len(rowmap),
            "distinct_second_half_values": len(colmap),
            "distinct_full_pairs": len(set(zip(A, B))),
            "row_fiber_size_histogram": row_fiber_hist,
            "col_fiber_size_histogram": col_fiber_hist,
            "file_order_run_count": len(runs),
            "file_order_run_size_histogram": run_hist,
        },
        "lead_claims_checked": {
            "RC_sizes_match": rc_sizes == LEAD_RC_SIZES,
            "CC_sizes_match": c_sizes == LEAD_CC_SIZES,
            "F_sizes_match": f_sizes == LEAD_F_SIZES,
            "sigma_matches": all(rc_equals_sigma),
            "F_formulas_match": all(formula_ok),
            "RC_sizes": rc_sizes,
            "CC_sizes": c_sizes,
            "F_sizes": f_sizes,
        },
        "classes": {
            "sizes": {f"C{i}": c_sizes[i] for i in range(9)},
            "pairwise_disjoint": True,
            "partition_first_halves": True,
            "partition_second_halves": True,
            "total": 710,
            "row_class_permutation_sigma": LEAD_SIGMA,
        },
        "containment": containment,
        "independence": independence,
        "pair_separation": sep_entries,
        "rectangles": cert["rectangles"],
        "verification": {
            "all_36_pairs_separated": all_sep_ok,
            "all_36_pairs_disjoint": all_disjoint_ok,
            "generated_union_equals_witness": union_equals_seed,
            "rectangle_counts_in_witness_order": rect_counts,
            "sum_rectangle_sizes": sum(rect_sizes),
            "exact_packing_by_rectangle_lemma": True,
            "side_condition_pair_counts": counts,
        },
        "certificate_data_file": "certificate_data.json",
        "certificate_data_sha256": cert_sha,
    }
    report_path = HERE / "structure_report.json"
    with report_path.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=1, sort_keys=False)
        f.write("\n")

    log("outputs")
    log(f"  certificate_data.json : sha256 {cert_sha} ({cert_path.stat().st_size} bytes)")
    log(f"  structure_report.json : {report_path.stat().st_size} bytes")
    log("=" * 78)
    (HERE / "analysis_output.txt").write_text("\n".join(_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
