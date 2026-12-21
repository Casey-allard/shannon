#!/usr/bin/env python3
"""Deterministic test suite for discrete_z7_verifier.py (lq-p6-w01).

Run with:

    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        test_discrete_z7_verifier.py

Only writes outputs/test_results.json under this agent directory.  No
``__pycache__`` is produced because the interpreter runs with ``-B``.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import random
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import discrete_z7_verifier as V  # noqa: E402

OUT_DIR = BASE / "outputs"
SEED_DIR = BASE.parents[4] / "seeds"
CHECKS: list[dict] = []


def record(name: str, passed: bool, detail=None) -> bool:
    entry = {"name": name, "pass": bool(passed)}
    if detail is not None:
        entry["detail"] = detail
    CHECKS.append(entry)
    suffix = "" if detail is None else f" :: {detail}"
    print(("PASS " if passed else "FAIL ") + name + suffix)
    return bool(passed)


def make_witness(d, points, claimed_M=None, witness_id="test-witness", **overrides):
    doc = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        # Keep malformed non-list entries untouched for negative fixtures.
        "points": [list(p) if type(p) in (list, tuple) else p for p in points],
        "source": {
            "pod": "lq-p6-w01-tests",
            "agent": "lq-p6-w01",
            "method": "deterministic test fixture",
        },
    }
    doc.update(overrides)
    return doc


# Test-only oracle: never imported by the module under test.
def oracle_close(a: int, b: int) -> bool:
    diff = abs(a - b)
    return min(diff, 7 - diff) <= 1


def oracle_conflict_pairs(points, d: int) -> list[tuple[int, int]]:
    pairs: list[tuple[int, int]] = []
    m = len(points)
    for j in range(m):
        for k in range(j + 1, m):
            if all(oracle_close(points[j][i], points[k][i]) for i in range(d)):
                pairs.append((j, k))
    return pairs


# ---------------------------------------------------------------------------
# d = 1 exhaustive checks
# ---------------------------------------------------------------------------
def test_exhaustive_d1() -> None:
    mismatch = None
    total_pairs = 0
    for mask in range(1 << 7):
        pts = [(x,) for x in range(7) if (mask >> x) & 1]
        expected = oracle_conflict_pairs(pts, 1)
        total_pairs += len(expected)
        a = V.conflict_pairs_bitmask(pts, 1)
        b = V.conflict_pairs_direct(pts, 1)
        if not (a == b == expected):
            mismatch = f"mask={mask} bitmask={a} direct={b} oracle={expected}"
            break
    record(
        "exhaustive_d1_all_128_subsets_dual_method_and_oracle_agree",
        mismatch is None,
        mismatch
        if mismatch is not None
        else f"128 subsets; {total_pairs} conflicting pairs matched",
    )

    independent_masks = []
    for mask in range(1 << 7):
        pts = [(x,) for x in range(7) if (mask >> x) & 1]
        if not oracle_conflict_pairs(pts, 1):
            independent_masks.append(mask)
    sizes = [mask.bit_count() for mask in independent_masks]
    counts = {k: sizes.count(k) for k in range(8) if sizes.count(k) > 0}
    alpha = max(sizes)

    max_sets_both_methods_empty = True
    for mask in independent_masks:
        if mask.bit_count() != 3:
            continue
        pts = [(x,) for x in range(7) if (mask >> x) & 1]
        if V.conflict_pairs_bitmask(pts, 1) or V.conflict_pairs_direct(pts, 1):
            max_sets_both_methods_empty = False

    all_size4_rejected = True
    for mask in range(1 << 7):
        if mask.bit_count() != 4:
            continue
        pts = [(x,) for x in range(7) if (mask >> x) & 1]
        a = V.conflict_pairs_bitmask(pts, 1)
        b = V.conflict_pairs_direct(pts, 1)
        if not a or not b or a != b:
            all_size4_rejected = False
            break

    ok = (
        alpha == 3
        and counts == {0: 1, 1: 7, 2: 14, 3: 7}
        and max_sets_both_methods_empty
        and all_size4_rejected
    )
    record(
        "d1_max_independent_set_is_3_exhaustive",
        ok,
        json.dumps(
            {
                "alpha_C7": alpha,
                "independent_set_counts_by_size": counts,
                "all_7_max_sets_pass_both_methods": max_sets_both_methods_empty,
                "all_35_size4_subsets_conflict_in_both_methods": all_size4_rejected,
            },
            sort_keys=True,
        ),
    )

    # A concrete 4-point d=1 witness must fail, with the known conflict pair.
    res = V.verify_discrete_witness(make_witness(1, [[0], [1], [3], [5]]))
    ok4 = (
        res["ok"] is False
        and res["conflict_check"]["bitmask"]["pairs"] == [[0, 1]]
        and res["conflict_check"]["direct"]["pairs"] == [[0, 1]]
        and res["conflict_check"]["agree"] is True
    )
    record(
        "d1_4_point_witness_rejected",
        ok4,
        f"errors={[e['code'] for e in res['errors']]}",
    )


# ---------------------------------------------------------------------------
# All dimensions 1..16
# ---------------------------------------------------------------------------
def test_all_dimensions() -> None:
    failures: list[str] = []
    valid_fixtures = 0
    for d in range(1, 17):
        # 1) diagonal alphabet-{0,2,4} set of size 3
        diag = [[0] * d, [2] * d, [4] * d]
        res = V.verify_discrete_witness(make_witness(d, diag, witness_id=f"diag-d{d}"))
        chk = res["conflict_check"]
        if not (
            res["ok"] is True
            and res["zero_conflict"] is True
            and chk["methods_run"] is True
            and chk["agree"] is True
            and chk["bitmask"]["passed"] is True
            and chk["direct"]["passed"] is True
            and chk["bitmask"]["pairs"] == []
            and chk["direct"]["pairs"] == []
        ):
            failures.append(f"diagonal d={d}")
        valid_fixtures += 1

        # 2) deterministic set from {0,2,4}^d (every two distinct words have
        #    at least one coordinate at cyclic distance 2 or 3 -> independent)
        rng = random.Random(20261221 + d)
        if d == 1:
            pts024 = [[0], [2], [4]]
        elif d == 2:
            pts024 = [[a, b] for a in (0, 2, 4) for b in (0, 2, 4)]
        else:
            seen = set()
            target = min(20, 3**d)
            while len(seen) < target:
                seen.add(tuple(rng.choice((0, 2, 4)) for _ in range(d)))
            pts024 = [list(p) for p in sorted(seen)]
        res2 = V.verify_discrete_witness(
            make_witness(d, pts024, witness_id=f"alpha024-d{d}")
        )
        chk2 = res2["conflict_check"]
        if not (
            res2["ok"] is True
            and res2["zero_conflict"] is True
            and chk2["agree"] is True
            and chk2["bitmask"]["conflict_count"] == 0
            and chk2["direct"]["conflict_count"] == 0
        ):
            failures.append(f"024 d={d}")
        valid_fixtures += 1

        # 3) inject a near-conflicting point: p0 + (1,...,1) mod 7
        p0 = pts024[0]
        q = [(c + 1) % 7 for c in p0]
        bad_points = pts024 + [q]
        last = len(pts024)
        res3 = V.verify_discrete_witness(
            make_witness(d, bad_points, witness_id=f"injected-d{d}")
        )
        chk3 = res3["conflict_check"]
        if not (
            res3["ok"] is False
            and res3["zero_conflict"] is False
            and chk3["agree"] is True
            and chk3["bitmask"]["pairs"] == chk3["direct"]["pairs"]
            and [0, last] in chk3["bitmask"]["pairs"]
        ):
            failures.append(f"injected conflict d={d}")

    record(
        "all_dims_1_to_16_valid_fixtures_and_injected_near_conflicts",
        not failures,
        json.dumps(
            {
                "dims": 16,
                "valid_fixtures_checked": valid_fixtures,
                "injected_bad_fixtures": 16,
                "failures": failures[:5],
            },
            sort_keys=True,
        ),
    )


def test_lifted_code_d16() -> None:
    base4 = [
        [a, b, c, e]
        for a in (0, 2, 4)
        for b in (0, 2, 4)
        for c in (0, 2, 4)
        for e in (0, 2, 4)
    ]
    ok = True
    details = []
    for d in (4, 5, 8, 16):
        pts = [p + [0] * (d - 4) for p in base4]
        res = V.verify_discrete_witness(make_witness(d, pts, witness_id=f"lift-d{d}"))
        chk = res["conflict_check"]
        this_ok = (
            res["ok"] is True
            and res["num_points"] == 81
            and chk["agree"] is True
            and chk["bitmask"]["pairs"] == []
            and chk["direct"]["pairs"] == []
        )
        ok = ok and this_ok
        details.append(f"d={d}:{this_ok}")
    record(
        "lifted_81_point_024_code_d4_to_d16",
        ok,
        "81 points of {0,2,4}^4 padded with zeros; " + ", ".join(details),
    )


# ---------------------------------------------------------------------------
# Wrapping / boundary arithmetic
# ---------------------------------------------------------------------------
def test_wrapping_and_boundaries() -> None:
    failures: list[str] = []
    for d in (1, 2, 5, 16):
        for delta in range(7):
            pts = [tuple([0] * d), tuple([delta] * d)]
            expected = [(0, 1)] if delta in (0, 1, 6) else []
            a = V.conflict_pairs_bitmask(pts, d)
            b = V.conflict_pairs_direct(pts, d)
            if not (a == b == expected):
                failures.append(f"uniform d={d} delta={delta}")
    for d in (2, 3):
        for tup in itertools.product(range(7), repeat=d):
            p = tuple([0] * d)
            expected = (
                [(0, 1)] if all(min(v, 7 - v) <= 1 for v in tup) else []
            )
            a = V.conflict_pairs_bitmask([p, tup], d)
            b = V.conflict_pairs_direct([p, tup], d)
            if not (a == b == expected):
                failures.append(f"d={d} q={tup}")
    # Hand-picked wrap-around boundary cases.
    hand = [
        ([(0,), (6,)], 1, [(0, 1)]),
        ([(0,), (5,)], 1, []),
        ([(0,), (1,)], 1, [(0, 1)]),
        ([(0,), (2,)], 1, []),
        ([(0, 0, 0, 0, 0), (1, 1, 6, 0, 0)], 5, [(0, 1)]),
        ([(0, 0, 0, 0, 0), (2, 1, 6, 0, 0)], 5, []),
        ([(0, 0), (6, 6)], 2, [(0, 1)]),
        ([(0, 0), (6, 5)], 2, []),
    ]
    for pts, d, expected_tuple in hand:
        a = V.conflict_pairs_bitmask(list(pts), d)
        b = V.conflict_pairs_direct(list(pts), d)
        if not (a == b == expected_tuple):
            failures.append(f"hand pts={pts} d={d} a={a} b={b}")

    # Coordinates 6 and 0 are usable in a valid zero-conflict witness.
    for d in (1, 16):
        pts = [[6] * d, [1] * d, [3] * d]
        res = V.verify_discrete_witness(make_witness(d, pts))
        if not (
            res["ok"] is True
            and res["conflict_check"]["bitmask"]["pairs"] == []
            and res["conflict_check"]["direct"]["pairs"] == []
        ):
            failures.append(f"boundary-valid d={d}")

    record(
        "wrapping_and_cyclic_distance_boundaries",
        not failures,
        json.dumps(
            {
                "uniform_diffs_d_in_1_2_5_16": True,
                "all_difference_vectors_d2": 49,
                "all_difference_vectors_d3": 343,
                "hand_cases": len(hand),
                "failures": failures[:5],
            },
            sort_keys=True,
        ),
    )


# ---------------------------------------------------------------------------
# Duplicate detection / unique coordinates
# ---------------------------------------------------------------------------
def test_duplicates() -> None:
    res = V.verify_discrete_witness(make_witness(2, [[1, 2], [1, 2]]))
    codes = [e["code"] for e in res["errors"]]
    ok = (
        res["ok"] is False
        and res["zero_conflict"] is False
        and res["duplicates"] == [{"index": 1, "first_index": 0}]
        and "duplicate.point" in codes
        and res["conflict_check"]["bitmask"]["pairs"] == [[0, 1]]
        and res["conflict_check"]["direct"]["pairs"] == [[0, 1]]
        and res["conflict_check"]["agree"] is True
    )
    record(
        "duplicate_point_detected_by_validation_and_both_methods",
        ok,
        f"errors={codes} duplicates={res['duplicates']}",
    )

    res3 = V.verify_discrete_witness(make_witness(1, [[3], [3], [3]]))
    codes3 = [e["code"] for e in res3["errors"]]
    ok3 = (
        res3["ok"] is False
        and res3["duplicates"]
        == [
            {"index": 1, "first_index": 0},
            {"index": 2, "first_index": 0},
        ]
        and res3["conflict_check"]["bitmask"]["pairs"]
        == [[0, 1], [0, 2], [1, 2]]
        and res3["conflict_check"]["direct"]["pairs"]
        == [[0, 1], [0, 2], [1, 2]]
        and res3["conflict_check"]["agree"] is True
    )
    record(
        "triple_duplicate_all_pairs_and_first_occurrence_indices",
        ok3,
        f"duplicates={res3['duplicates']} pairs={res3['conflict_check']['bitmask']['pairs']}",
    )

    # Duplicate plus claimed_M mismatch: both errors must be reported.
    res_both = V.verify_discrete_witness(
        make_witness(1, [[0], [0]], claimed_M=3)
    )
    codes_both = sorted(e["code"] for e in res_both["errors"])
    ok_both = (
        res_both["ok"] is False
        and "claimed_M.mismatch" in codes_both
        and "duplicate.point" in codes_both
        and res_both["conflict_check"]["bitmask"]["pairs"] == [[0, 1]]
        and res_both["conflict_check"]["direct"]["pairs"] == [[0, 1]]
    )
    record(
        "duplicate_plus_claimed_M_mismatch_both_reported",
        ok_both,
        f"codes={codes_both}",
    )

    res_ok = V.verify_discrete_witness(
        make_witness(3, [[0, 0, 0], [2, 2, 2], [4, 4, 4]])
    )
    ok_unique = (
        res_ok["ok"] is True
        and res_ok["duplicates"] == []
        and res_ok["conflict_check"]["bitmask"]["pairs"] == []
        and res_ok["conflict_check"]["direct"]["pairs"] == []
    )
    record(
        "unique_coordinates_have_no_duplicate_entries",
        ok_unique,
        f"duplicates={res_ok['duplicates']}",
    )


# ---------------------------------------------------------------------------
# claimed_M rules
# ---------------------------------------------------------------------------
def test_claimed_M() -> None:
    failures: list[str] = []
    # mismatch high / low
    for claimed in (1, 3):
        res = V.verify_discrete_witness(
            make_witness(1, [[0], [2]], claimed_M=claimed)
        )
        codes = [e["code"] for e in res["errors"]]
        mismatch_entries = [e for e in res["errors"] if e["code"] == "claimed_M.mismatch"]
        if not (
            res["ok"] is False
            and "claimed_M.mismatch" in codes
            and mismatch_entries
            and mismatch_entries[0]["claimed_M"] == claimed
            and mismatch_entries[0]["actual_M"] == 2
        ):
            failures.append(f"mismatch claimed={claimed}")

    # invalid types and negative
    type_cases = [True, False, 2.0, "2", None]
    for bad in type_cases:
        doc = make_witness(1, [[0], [2]])
        doc["claimed_M"] = bad
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and "claimed_M.type" in codes):
            failures.append(f"type {bad!r} codes={codes}")
    doc_neg = make_witness(1, [[0], [2]])
    doc_neg["claimed_M"] = -1
    res_neg = V.verify_discrete_witness(doc_neg)
    if not (
        res_neg["ok"] is False
        and "claimed_M.negative" in [e["code"] for e in res_neg["errors"]]
    ):
        failures.append("negative claimed_M")

    doc_missing = make_witness(1, [[0], [2]])
    del doc_missing["claimed_M"]
    res_missing = V.verify_discrete_witness(doc_missing)
    if not (
        res_missing["ok"] is False
        and "claimed_M.missing" in [e["code"] for e in res_missing["errors"]]
    ):
        failures.append("missing claimed_M")

    record(
        "claimed_M_mismatch_types_negative_missing_rejected",
        not failures,
        f"failures={failures[:5]}",
    )

    # M=0 empty witness: format-valid and vacuously zero-conflict, no bound.
    res0 = V.verify_discrete_witness(make_witness(3, [], claimed_M=0))
    ok0 = (
        res0["ok"] is True
        and res0["format_ok"] is True
        and res0["zero_conflict"] is True
        and res0["num_points"] == 0
        and res0["conflict_check"]["bitmask"]["pairs"] == []
        and res0["conflict_check"]["direct"]["pairs"] == []
        and res0["conflict_check"]["agree"] is True
        and res0["bound"]["claimed_M_beats_certified_baseline"] is False
    )
    record(
        "empty_M0_witness_vacuously_zero_conflict_no_bound",
        ok0,
        f"ok={res0['ok']} beats={res0['bound']['claimed_M_beats_certified_baseline']}",
    )


# ---------------------------------------------------------------------------
# Exact integer coordinate validation
# ---------------------------------------------------------------------------
def test_coordinate_types() -> None:
    bad_values = [True, False, 0.0, 1.0, -0.0, "0", "1", None, [0], {"v": 0}]
    failures: list[str] = []
    for bad in bad_values:
        doc = make_witness(2, [[0, 0], [0, bad]])
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        coord_entries = [e for e in res["errors"] if e["code"] == "coord.type"]
        chk = res["conflict_check"]
        if not (
            res["ok"] is False
            and "coord.type" in codes
            and coord_entries
            and coord_entries[0]["index"] == 1
            and coord_entries[0]["coord"] == 1
            and chk["methods_run"] is False
            and chk["bitmask"]["pairs"] is None
            and chk["direct"]["pairs"] is None
        ):
            failures.append(f"coord bad={bad!r} codes={codes}")
    record(
        "coordinate_types_reject_bool_float_string_null_list_dict",
        not failures,
        f"tested={len(bad_values)} failures={failures[:3]}",
    )

    point_failures: list[str] = []
    for bad_point in (123, "00", None, {"0": 0}, True, 1.5):
        res = V.verify_discrete_witness(make_witness(1, [[0], bad_point]))
        codes = [e["code"] for e in res["errors"]]
        if not (
            res["ok"] is False
            and "point.not_array" in codes
            and res["conflict_check"]["methods_run"] is False
        ):
            point_failures.append(f"point {bad_point!r} codes={codes}")
    record(
        "point_entries_must_be_arrays",
        not point_failures,
        f"tested=6 failures={point_failures[:3]}",
    )

    container_failures: list[str] = []
    for bad_points in ({}, "00", 5, None, True):
        doc = make_witness(1, [[0]])
        doc["points"] = bad_points
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and "points.type" in codes):
            container_failures.append(f"points {bad_points!r} codes={codes}")
    record(
        "points_container_must_be_array",
        not container_failures,
        f"tested=5 failures={container_failures[:3]}",
    )


def test_coordinate_range() -> None:
    bad_values = [-1, 7, 8, 70, -7, 10**25]
    failures: list[str] = []
    for bad in bad_values:
        doc = make_witness(2, [[0, 0], [bad, 2]])
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        range_entries = [e for e in res["errors"] if e["code"] == "coord.range"]
        if not (
            res["ok"] is False
            and "coord.range" in codes
            and range_entries
            and range_entries[0]["index"] == 1
            and range_entries[0]["coord"] == 0
            and range_entries[0]["value"] == bad
            and res["conflict_check"]["methods_run"] is False
        ):
            failures.append(f"value={bad} codes={codes}")
    # 0 and 6 are inside; 6 usable in a valid witness.
    res_bounds = V.verify_discrete_witness(
        make_witness(2, [[0, 0], [6, 2]])
    )
    boundary_ok = (
        res_bounds["ok"] is True
        and res_bounds["conflict_check"]["bitmask"]["pairs"] == []
        and res_bounds["conflict_check"]["direct"]["pairs"] == []
    )
    record(
        "coordinate_range_0_to_6_enforced",
        not failures and boundary_ok,
        f"bad_tested={len(bad_values)} failures={failures[:3]} boundary_0_6_ok={boundary_ok}",
    )


def test_point_lengths_and_d() -> None:
    failures: list[str] = []
    for length in (4, 6):
        doc = make_witness(5, [[0] * length, [2] * 5])
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        entries = [e for e in res["errors"] if e["code"] == "point.length"]
        if not (
            res["ok"] is False
            and "point.length" in codes
            and entries
            and entries[0]["index"] == 0
            and entries[0]["length"] == length
            and entries[0]["expected_d"] == 5
            and res["conflict_check"]["methods_run"] is False
        ):
            failures.append(f"length={length} codes={codes}")
    record(
        "coordinate_length_must_equal_d",
        not failures,
        f"tested d=5 lengths 4,6 failures={failures[:3]}",
    )

    # d bounds / types
    d_type_failures: list[str] = []
    for bad_d in (True, False, 5.0, 1.5, "5", None):
        doc = make_witness(5, [[0] * 5])
        doc["d"] = bad_d
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and "d.type" in codes):
            d_type_failures.append(f"d={bad_d!r} codes={codes}")
    d_range_failures: list[str] = []
    for bad_d in (0, 17, -1, 100):
        doc = make_witness(5, [[0] * 5])
        doc["d"] = bad_d
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and "d.range" in codes):
            d_range_failures.append(f"d={bad_d} codes={codes}")
    doc_missing_d = make_witness(5, [[0] * 5])
    del doc_missing_d["d"]
    res_missing_d = V.verify_discrete_witness(doc_missing_d)
    missing_ok = "d.missing" in [e["code"] for e in res_missing_d["errors"]]

    ok_ends = True
    for d in (1, 16):
        pts = [[0] * d, [2] * d, [4] * d]
        res = V.verify_discrete_witness(make_witness(d, pts))
        ok_ends = ok_ends and res["ok"] is True
    record(
        "d_exact_integer_1_to_16_bounds",
        not d_type_failures
        and not d_range_failures
        and missing_ok
        and ok_ends,
        f"type_failures={d_type_failures[:2]} range_failures={d_range_failures[:2]} "
        f"missing_ok={missing_ok} d1_d16_valid={ok_ends}",
    )


# ---------------------------------------------------------------------------
# Required fields, kind, provenance
# ---------------------------------------------------------------------------
def test_required_fields_kind_provenance() -> None:
    good = make_witness(2, [[0, 0], [2, 2]])
    missing_failures: list[str] = []
    for key in ("witness_id", "kind", "d", "claimed_M", "points", "source"):
        doc = make_witness(2, [[0, 0], [2, 2]])
        del doc[key]
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and f"{key}.missing" in codes):
            missing_failures.append(f"{key} codes={codes}")
    record(
        "missing_required_fields_rejected",
        not missing_failures,
        f"failures={missing_failures}",
    )

    wid_failures: list[str] = []
    for bad, code in (("", "witness_id.empty"), ("   ", "witness_id.empty"), (5, "witness_id.type"), (None, "witness_id.type"), (True, "witness_id.type")):
        doc = make_witness(2, [[0, 0], [2, 2]])
        doc["witness_id"] = bad
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and code in codes):
            wid_failures.append(f"{bad!r} codes={codes}")
    doc_wid_space = make_witness(2, [[0, 0], [2, 2]], witness_id="  a b  ")
    wid_padded_ok = V.verify_discrete_witness(doc_wid_space)["ok"] is True
    record(
        "witness_id_nonempty_string",
        not wid_failures and wid_padded_ok,
        f"failures={wid_failures} padded_nonblank_ok={wid_padded_ok}",
    )

    kind_failures: list[str] = []
    for bad, code in (
        ("continuous_torus", "kind.value"),
        ("discrete", "kind.value"),
        ("", "kind.value"),
        (5, "kind.type"),
        (None, "kind.type"),
        (True, "kind.type"),
    ):
        doc = make_witness(2, [[0, 0], [2, 2]])
        doc["kind"] = bad
        res = V.verify_discrete_witness(doc)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and code in codes):
            kind_failures.append(f"{bad!r} codes={codes}")
    record(
        "kind_must_be_exact_discrete_z7",
        not kind_failures,
        f"failures={kind_failures}",
    )

    source_failures: list[str] = []
    for bad_source in ([], "src", 5, None, True):
        doc = make_witness(2, [[0, 0], [2, 2]])
        doc["source"] = bad_source
        res = V.verify_discrete_witness(doc)
        if not (
            res["ok"] is False
            and "source.type" in [e["code"] for e in res["errors"]]
        ):
            source_failures.append(f"type {bad_source!r}")
    for field in ("pod", "agent", "method"):
        doc = make_witness(2, [[0, 0], [2, 2]])
        del doc["source"][field]
        res = V.verify_discrete_witness(doc)
        if not (res["ok"] is False and f"source.{field}.missing" in [e["code"] for e in res["errors"]]):
            source_failures.append(f"missing {field}")
        for bad, suffix in (("", "empty"), ("  ", "empty"), (5, "type"), (None, "type")):
            doc = make_witness(2, [[0, 0], [2, 2]])
            doc["source"][field] = bad
            res = V.verify_discrete_witness(doc)
            if not (res["ok"] is False and f"source.{field}.{suffix}" in [e["code"] for e in res["errors"]]):
                source_failures.append(f"{field}={bad!r}")
    record(
        "source_provenance_requires_pod_agent_method_strings",
        not source_failures,
        f"failures={source_failures[:4]}",
    )

    # notes optional string; extra fields allowed
    doc_bad_notes = make_witness(2, [[0, 0], [2, 2]], notes=5)
    res_bad_notes = V.verify_discrete_witness(doc_bad_notes)
    notes_bad_rejected = (
        res_bad_notes["ok"] is False
        and "notes.type" in [e["code"] for e in res_bad_notes["errors"]]
    )
    doc_notes_ok = make_witness(2, [[0, 0], [2, 2]], notes="ok")
    notes_ok = V.verify_discrete_witness(doc_notes_ok)["ok"] is True
    doc_extra = make_witness(
        2,
        [[0, 0], [2, 2]],
        extra={"anything": [1.5, None], "flag": True},
    )
    doc_extra["source"]["extra_source_key"] = {"nested": [1, 2, 3]}
    res_extra = V.verify_discrete_witness(doc_extra)
    extra_ok = res_extra["ok"] is True
    record(
        "notes_optional_string_and_unknown_fields_forward_compatible",
        notes_bad_rejected and notes_ok and extra_ok,
        f"bad_notes_rejected={notes_bad_rejected} notes_ok={notes_ok} extra_fields_ok={extra_ok}",
    )

    non_object_failures: list[str] = []
    for bad_doc in ([], "x", 5, None, True, 1.5):
        res = V.verify_discrete_witness(bad_doc)
        if not (
            res["ok"] is False
            and "witness.not_object" in [e["code"] for e in res["errors"]]
        ):
            non_object_failures.append(repr(bad_doc))
    record(
        "top_level_must_be_json_object",
        not non_object_failures,
        f"failures={non_object_failures}",
    )


# ---------------------------------------------------------------------------
# Strict JSON parsing
# ---------------------------------------------------------------------------
def test_strict_json() -> None:
    good = make_witness(2, [[0, 0], [2, 2]], witness_id="json-test")
    good_json = json.dumps(good)
    base_ok = V.verify_witness_text(good_json)
    record(
        "strict_json_accepts_canonical_good_witness",
        base_ok["ok"] is True and base_ok["format_ok"] is True,
        f"ok={base_ok['ok']}",
    )

    # NaN / Infinity / -Infinity (non-standard constants)
    nan_failures: list[str] = []
    for token in ("NaN", "Infinity", "-Infinity"):
        bad_text = good_json.replace(
            '"points": [[0, 0], [2, 2]]',
            f'"points": [[{token}, 0], [2, 2]]',
        )
        if bad_text == good_json:
            nan_failures.append(f"replacement failed for {token}")
            continue
        res = V.verify_witness_text(bad_text)
        if not (
            res["ok"] is False
            and "json.invalid" in [e["code"] for e in res["errors"]]
        ):
            nan_failures.append(f"{token} codes={[e['code'] for e in res['errors']]}")
    # NaN in an otherwise-ignored extra field must still be rejected.
    extra_nan = good_json[:-1] + ', "extra": NaN}'
    res_extra_nan = V.verify_witness_text(extra_nan)
    extra_nan_ok = (
        res_extra_nan["ok"] is False
        and "json.invalid" in [e["code"] for e in res_extra_nan["errors"]]
    )
    record(
        "strict_json_rejects_nan_infinity_constants",
        not nan_failures and extra_nan_ok,
        f"failures={nan_failures} extra_nan_rejected={extra_nan_ok}",
    )

    # Duplicate object key
    dup_key = '{"witness_id": "dup", ' + good_json[1:]
    res_dup = V.verify_witness_text(dup_key)
    dup_ok = (
        res_dup["ok"] is False
        and "json.invalid" in [e["code"] for e in res_dup["errors"]]
    )
    # trailing / malformed / BOM
    syntax_failures: list[str] = []
    for label, text in (
        ("trailing", good_json + " {}"),
        ("malformed", "{"),
        ("bom", "\ufeff" + good_json),
        ("empty", ""),
    ):
        res = V.verify_witness_text(text)
        if not (
            res["ok"] is False
            and "json.invalid" in [e["code"] for e in res["errors"]]
        ):
            syntax_failures.append(f"{label} codes={[e['code'] for e in res['errors']]}")
    record(
        "strict_json_rejects_duplicate_keys_trailing_malformed_bom",
        dup_ok and not syntax_failures,
        f"dup_key_rejected={dup_ok} failures={syntax_failures}",
    )

    # Float / exponent / bool / string coordinates inside valid JSON
    type_failures: list[str] = []
    for label, replacement, expected_code in (
        ("float", "[[0.0, 0], [2, 2]]", "coord.type"),
        ("exponent", "[[1e0, 0], [2, 2]]", "coord.type"),
        ("bool_true", "[[true, 0], [2, 2]]", "coord.type"),
        ("bool_false", "[[false, 0], [2, 2]]", "coord.type"),
        ("string", '[["0", 0], [2, 2]]', "coord.type"),
    ):
        bad_text = good_json.replace('"points": [[0, 0], [2, 2]]', f'"points": {replacement}')
        if bad_text == good_json:
            type_failures.append(f"replacement failed for {label}")
            continue
        res = V.verify_witness_text(bad_text)
        codes = [e["code"] for e in res["errors"]]
        if not (res["ok"] is False and expected_code in codes):
            type_failures.append(f"{label} codes={codes}")
    record(
        "strict_json_rejects_float_exponent_bool_string_coordinates",
        not type_failures,
        f"failures={type_failures}",
    )

    # -0 parses to int 0 and is accepted; huge integer is parsed exactly then
    # rejected by range check.
    negzero_text = good_json.replace('"points": [[0, 0], [2, 2]]', '"points": [[-0, 0], [2, 2]]')
    res_negzero = V.verify_witness_text(negzero_text)
    negzero_ok = res_negzero["ok"] is True
    huge_text = good_json.replace(
        '"points": [[0, 0], [2, 2]]',
        '"points": [[999999999999999999999999999999999, 0], [2, 2]]',
    )
    res_huge = V.verify_witness_text(huge_text)
    huge_ok = (
        res_huge["ok"] is False
        and "coord.range" in [e["code"] for e in res_huge["errors"]]
    )
    top_list = V.verify_witness_text("[]")
    top_list_ok = (
        top_list["ok"] is False
        and "witness.not_object" in [e["code"] for e in top_list["errors"]]
    )
    record(
        "json_negative_zero_accepted_huge_int_range_rejected_toplist",
        negzero_ok and huge_ok and top_list_ok,
        f"negzero_ok={negzero_ok} huge_int_range_rejected={huge_ok} top_list_rejected={top_list_ok}",
    )


# ---------------------------------------------------------------------------
# Seed coordinate parser
# ---------------------------------------------------------------------------
def test_seed_parser() -> None:
    parsed = V.parse_seed_coordinates("# comment\n\n 0 1 \n2\t3\n", 2)
    ok_parse = parsed == {"ok": True, "points": [[0, 1], [2, 3]]}
    failures: list[str] = []
    cases = [
        ("length", "0 1 2\n", 2, "seed.length"),
        ("negative", "-1 0\n", 2, "seed.token"),
        ("float", "1.0 0\n", 2, "seed.token"),
        ("plus", "+1 0\n", 2, "seed.token"),
        ("unicode_digit", "\u0661 0\n", 2, "seed.token"),
        ("letters", "a 0\n", 2, "seed.token"),
        ("range7", "7 0\n", 2, "seed.range"),
        ("inline_comment", "0 1 # x\n", 2, "seed.length"),
    ]
    for label, text, d, expected_code in cases:
        res = V.parse_seed_coordinates(text, d)
        if not (
            res["ok"] is False
            and expected_code in [e["code"] for e in res["errors"]]
        ):
            failures.append(f"{label}: {res}")
    empty_res = V.parse_seed_coordinates("# only comments\n\n", 4)
    empty_ok = empty_res == {"ok": True, "points": []}
    record(
        "seed_coordinate_parser_comments_whitespace_and_rejections",
        ok_parse and not failures and empty_ok,
        f"ok_parse={ok_parse} failures={failures[:3]} empty_ok={empty_ok}",
    )

    d4_path = SEED_DIR / "d4_M108.txt"
    if d4_path.exists():
        loaded = V.seed_file_to_witness(d4_path, 4, claimed_M=108)
        if loaded["ok"]:
            res = V.verify_discrete_witness(loaded["doc"])
            chk = res["conflict_check"]
            seed_ok = (
                res["ok"] is True
                and res["num_points"] == 108
                and res["claimed_M"] == 108
                and chk["agree"] is True
                and chk["bitmask"]["pairs"] == []
                and chk["direct"]["pairs"] == []
            )
            detail = (
                f"seed={d4_path.name} ok={res['ok']} M={res['num_points']} "
                f"bitmask_passed={chk['bitmask']['passed']} direct_passed={chk['direct']['passed']}"
            )
        else:
            seed_ok = False
            detail = f"seed parse failed: {loaded['parse_errors'][:2]}"
    else:
        seed_ok = False
        detail = f"seed file missing at {d4_path}"
    record("seed_parser_reads_d4_M108_seed_zero_conflict", seed_ok, detail)


# ---------------------------------------------------------------------------
# Independent predicate code paths
# ---------------------------------------------------------------------------
def test_method_independence() -> None:
    pts = [(0, 0, 0), (1, 1, 0), (2, 2, 2), (6, 6, 6), (4, 1, 0), (0, 0, 0)]
    expected = oracle_conflict_pairs(pts, 3)

    def _boom(*args, **kwargs):
        raise RuntimeError("patched method must not be called")

    orig_direct = V.conflict_pairs_direct
    try:
        V.conflict_pairs_direct = _boom
        a = V.conflict_pairs_bitmask(pts, 3)
    finally:
        V.conflict_pairs_direct = orig_direct
    orig_bitmask = V.conflict_pairs_bitmask
    try:
        V.conflict_pairs_bitmask = _boom
        b = V.conflict_pairs_direct(pts, 3)
    finally:
        V.conflict_pairs_bitmask = orig_bitmask
    ok = a == b == expected

    names_a = set(V.conflict_pairs_bitmask.__code__.co_names)
    names_b = set(V.conflict_pairs_direct.__code__.co_names)
    shared_names = sorted(names_a & names_b)
    cross_refs = (
        "conflict_pairs_direct" not in names_a
        and "conflict_pairs_bitmask" not in names_b
        and "has_conflict_direct" not in names_a
        and "has_conflict_bitmask" not in names_b
    )
    record(
        "independent_predicate_code_paths",
        ok and cross_refs and shared_names == ["append", "len", "range"],
        f"pairs={a} shared_co_names={shared_names} cross_refs={cross_refs}",
    )


# ---------------------------------------------------------------------------
# Randomised dual-method / oracle agreement
# ---------------------------------------------------------------------------
def test_random_oracle_agreement() -> None:
    rng = random.Random(0xC7D15C)
    cases = 400
    pair_total = 0
    conflict_cases = 0
    first_mismatch = None
    for case in range(cases):
        d = rng.randint(1, 8)
        mode = case % 4
        if mode == 0:
            # fully random points (duplicates and conflicts likely)
            n = rng.randint(0, 14)
            pts = [[rng.randrange(7) for _ in range(d)] for _ in range(n)]
        elif mode == 1:
            # random subset of {0,2,4}^d (guaranteed conflict-free) plus a
            # near-conflict injection
            seen = set()
            for _ in range(rng.randint(1, 12)):
                seen.add(tuple(rng.choice((0, 2, 4)) for _ in range(d)))
            pts = [list(p) for p in sorted(seen)]
            if rng.random() < 0.7:
                base = rng.choice(pts)
                delta = [rng.choice((-1, 0, 1)) for _ in range(d)]
                pts.append([(base[i] + delta[i]) % 7 for i in range(d)])
        elif mode == 2:
            # near-conflict chain: base words plus random small perturbations
            seen = set()
            for _ in range(rng.randint(1, 8)):
                seen.add(tuple(rng.choice((0, 2, 4)) for _ in range(d)))
            pts = [list(p) for p in sorted(seen)]
            for _ in range(rng.randint(1, 3)):
                base = rng.choice(pts)
                pts.append(
                    [
                        (base[i] + rng.choice((-2, -1, 0, 1, 2))) % 7
                        for i in range(d)
                    ]
                )
        else:
            # boundary-heavy coordinates from {0,1,2,5,6}
            n = rng.randint(0, 12)
            pts = [
                [rng.choice((0, 1, 2, 5, 6)) for _ in range(d)] for _ in range(n)
            ]
        tuples = [tuple(p) for p in pts]
        expected = oracle_conflict_pairs(tuples, d)
        a = V.conflict_pairs_bitmask(tuples, d)
        b = V.conflict_pairs_direct(tuples, d)
        hc_a = V.has_conflict_bitmask(tuples, d)
        hc_b = V.has_conflict_direct(tuples, d)
        pair_total += len(expected)
        if expected:
            conflict_cases += 1
        if not (a == b == expected and hc_a == hc_b == bool(expected)):
            first_mismatch = {
                "case": case,
                "d": d,
                "points": pts,
                "bitmask": a,
                "direct": b,
                "oracle": expected,
                "has_bitmask": hc_a,
                "has_direct": hc_b,
            }
            break
    record(
        "randomised_400_cases_dual_method_and_oracle_agree",
        first_mismatch is None,
        json.dumps(
            {
                "cases": cases,
                "conflicting_cases": conflict_cases,
                "conflict_pairs_compared": pair_total,
                "first_mismatch": first_mismatch,
            },
            sort_keys=True,
        ),
    )


# ---------------------------------------------------------------------------
# Determinism
# ---------------------------------------------------------------------------
def test_determinism() -> None:
    bad_doc = make_witness(
        2,
        [[0, 0], [1, 1], [6, 6], [2, 2], [0, 0]],
        claimed_M=5,
        witness_id="determinism-fixture",
    )
    expected = oracle_conflict_pairs([tuple(p) for p in bad_doc["points"]], 2)
    r1 = V.verify_discrete_witness(bad_doc)
    r2 = V.verify_discrete_witness(bad_doc)
    # Different insertion order of the same JSON fields.
    reordered = {k: bad_doc[k] for k in reversed(list(bad_doc.keys()))}
    r3 = V.verify_discrete_witness(reordered)
    c1 = json.dumps(r1, sort_keys=True)
    c2 = json.dumps(r2, sort_keys=True)
    c3 = json.dumps(r3, sort_keys=True)
    repeat_hashes = {
        hashlib.sha256(
            json.dumps(V.verify_discrete_witness(bad_doc), sort_keys=True).encode()
        ).hexdigest()
        for _ in range(10)
    }
    pairs = r1["conflict_check"]["bitmask"]["pairs"]
    pairs_ok = (
        pairs == r1["conflict_check"]["direct"]["pairs"]
        and [tuple(p) for p in pairs] == expected
        and pairs == sorted(pairs)
        and all(0 <= j < k < len(bad_doc["points"]) for j, k in pairs)
    )
    a1 = V.conflict_pairs_bitmask([tuple(p) for p in bad_doc["points"]], 2)
    a2 = V.conflict_pairs_bitmask([tuple(p) for p in bad_doc["points"]], 2)
    b1 = V.conflict_pairs_direct([tuple(p) for p in bad_doc["points"]], 2)
    b2 = V.conflict_pairs_direct([tuple(p) for p in bad_doc["points"]], 2)
    direct_repeat = a1 == a2 == b1 == b2 == expected
    hash_hex = hashlib.sha256(c1.encode()).hexdigest()
    ok = (
        c1 == c2 == c3
        and len(repeat_hashes) == 1
        and pairs_ok
        and direct_repeat
        and r1["duplicates"] == [{"index": 4, "first_index": 0}]
    )
    record(
        "determinism_repeated_calls_key_order_and_sorted_conflict_pairs",
        ok,
        f"pairs={pairs} sorted={pairs==sorted(pairs)} repeat_hashes={len(repeat_hashes)} "
        f"canonical_sha256={hash_hex[:16]}",
    )


# ---------------------------------------------------------------------------
# Exact certified-baseline thresholds
# ---------------------------------------------------------------------------
def test_exact_baseline_thresholds() -> None:
    p = 32588407547461085
    q = 10**16
    expected_min = {d: (p**d) // (q**d) + 1 for d in range(1, 17)}
    failures: list[str] = []
    for d in range(1, 17):
        got = V.minimal_M_above_baseline(d)
        if got != expected_min[d]:
            failures.append(f"min_M d={d}: got={got} expected={expected_min[d]}")
        if V.beats_certified_baseline(d, got) is not True:
            failures.append(f"beats(d={d}, M={got}) should be True")
        if V.beats_certified_baseline(d, got - 1) is not False:
            failures.append(f"beats(d={d}, M={got-1}) should be False")
    for d, target_m in V.TARGET_MINIMAL_M.items():
        if expected_min[d] != target_m:
            failures.append(f"TARGETS.md mismatch d={d}: {target_m} vs {expected_min[d]}")
    record(
        "exact_fraction_baseline_thresholds_match_TARGETS",
        not failures,
        json.dumps(
            {
                "minimal_M_d1_to_d16": expected_min,
                "targets_d5_to_d16_match": all(
                    expected_min[d] == m for d, m in V.TARGET_MINIMAL_M.items()
                ),
                "failures": failures[:5],
            },
            sort_keys=True,
        ),
    )

    boundary_ok = (
        V.beats_certified_baseline(5, 368) is True
        and V.beats_certified_baseline(5, 367) is False
        and V.beats_certified_baseline(6, 1118) is False
        and V.beats_certified_baseline(6, 1198) is True
        and V.beats_certified_baseline(7, 3686) is False
        and V.beats_certified_baseline(7, 3904) is True
        and V.beats_certified_baseline(8, 12143) is False
        and V.beats_certified_baseline(8, 12721) is True
        and V.beats_certified_baseline(1, 3) is False
    )
    type_failures: list[str] = []
    for label, thunk in (
        ("beats_bool_M", lambda: V.beats_certified_baseline(5, True)),
        ("beats_float_M", lambda: V.beats_certified_baseline(5, 368.0)),
        ("beats_bool_d", lambda: V.beats_certified_baseline(True, 368)),
        ("beats_str_d", lambda: V.beats_certified_baseline("5", 368)),
        ("minM_bool_d", lambda: V.minimal_M_above_baseline(True)),
        ("minM_out_of_range", lambda: V.minimal_M_above_baseline(17)),
    ):
        try:
            thunk()
            type_failures.append(f"{label} did not raise")
        except (TypeError, ValueError):
            pass
    record(
        "baseline_boundary_values_and_exact_type_errors",
        boundary_ok and not type_failures,
        f"boundary_ok={boundary_ok} type_failures={type_failures}",
    )


# ---------------------------------------------------------------------------
# Result schema
# ---------------------------------------------------------------------------
def test_result_schema() -> None:
    doc = make_witness(5, [[0] * 5, [2] * 5, [4] * 5], witness_id="schema-test")
    res = V.verify_discrete_witness(doc)
    expected_top = {
        "ok",
        "format_ok",
        "witness_id",
        "kind",
        "d",
        "claimed_M",
        "num_points",
        "errors",
        "duplicates",
        "conflict_check",
        "zero_conflict",
        "bound",
    }
    expected_chk = {"methods_run", "bitmask", "direct", "agree"}
    expected_method = {"pairs", "conflict_count", "passed"}
    ok = (
        set(res.keys()) == expected_top
        and set(res["conflict_check"].keys()) == expected_chk
        and set(res["conflict_check"]["bitmask"].keys()) == expected_method
        and set(res["conflict_check"]["direct"].keys()) == expected_method
        and res["witness_id"] == "schema-test"
        and res["kind"] == "discrete_z7"
        and res["d"] == 5
        and res["claimed_M"] == 3
        and res["num_points"] == 3
        and res["bound"]["minimal_M_to_beat"] == 368
        and res["bound"]["certified_baseline"] == "3.2588407547461085"
        and res["bound"]["claimed_M_beats_certified_baseline"] is False
        and json.loads(json.dumps(res)) == res
    )
    record(
        "result_schema_exact_and_json_roundtrippable",
        ok,
        f"top_keys={sorted(res.keys())} d5_min_M={res['bound']['minimal_M_to_beat']}",
    )


# ---------------------------------------------------------------------------
# CLI: exit codes, byte determinism, seeds, invalid UTF-8
# ---------------------------------------------------------------------------
def test_cli() -> None:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(BASE / "discrete_z7_verifier.py")]
    good_json = json.dumps(make_witness(1, [[0], [2], [4]], witness_id="cli-good"))
    bad_json = json.dumps(make_witness(1, [[0], [1], [3], [5]], witness_id="cli-bad"))
    p1 = subprocess.run(
        cmd + ["--verify", "-"], input=good_json, capture_output=True, text=True, env=env
    )
    p2 = subprocess.run(
        cmd + ["--verify", "-"], input=good_json, capture_output=True, text=True, env=env
    )
    pb = subprocess.run(
        cmd + ["--verify", "-"], input=bad_json, capture_output=True, text=True, env=env
    )
    pself = subprocess.run(
        cmd + ["--selftest"], capture_output=True, text=True, env=env
    )
    missing_path = OUT_DIR / "_definitely_missing_witness.json"
    pnone = subprocess.run(
        cmd + ["--verify", str(missing_path)], capture_output=True, text=True, env=env
    )
    ok_basic = (
        p1.returncode == 0
        and p2.returncode == 0
        and p1.stdout == p2.stdout
        and p1.stderr == ""
        and pb.returncode == 1
        and json.loads(pb.stdout)["ok"] is False
        and pnone.returncode == 2
        and pself.returncode == 0
        and "SUMMARY 5/5 passed" in pself.stdout
    )
    record(
        "cli_exit_codes_byte_determinism_and_selftest",
        ok_basic,
        f"good_rc={p1.returncode} bad_rc={pb.returncode} missing_rc={pnone.returncode} "
        f"selftest_rc={pself.returncode} good_stdout_equal={p1.stdout==p2.stdout}",
    )

    # CLI on the read-only d4 seed
    seed_path = SEED_DIR / "d4_M108.txt"
    if seed_path.exists():
        ps = subprocess.run(
            cmd
            + ["--seed-file", str(seed_path), "--d", "4", "--claimed-M", "108"],
            capture_output=True,
            text=True,
            env=env,
        )
        try:
            seed_res = json.loads(ps.stdout)
        except json.JSONDecodeError:
            seed_res = None
        ok_seed = (
            ps.returncode == 0
            and ps.stderr == ""
            and seed_res is not None
            and seed_res["ok"] is True
            and seed_res["d"] == 4
            and seed_res["claimed_M"] == 108
            and seed_res["num_points"] == 108
            and seed_res["conflict_check"]["bitmask"]["passed"] is True
            and seed_res["conflict_check"]["direct"]["passed"] is True
            and seed_res["conflict_check"]["agree"] is True
        )
        detail = (
            f"rc={ps.returncode} ok={None if seed_res is None else seed_res['ok']} "
            f"M={None if seed_res is None else seed_res['num_points']}"
        )
    else:
        ok_seed = False
        detail = f"seed missing at {seed_path}"
    record("cli_seed_file_d4_M108", ok_seed, detail)

    # CLI invalid UTF-8 file: exit 1 with json.invalid_utf8
    tmp_path = OUT_DIR / "_tmp_invalid_utf8.json"
    try:
        tmp_path.write_bytes(b"\xff\xfe\x00not utf-8")
        pbad = subprocess.run(
            cmd + ["--verify", str(tmp_path)], capture_output=True, text=True, env=env
        )
        try:
            bad_res = json.loads(pbad.stdout)
        except json.JSONDecodeError:
            bad_res = None
        ok_utf8 = (
            pbad.returncode == 1
            and bad_res is not None
            and bad_res["ok"] is False
            and any(e["code"] == "json.invalid_utf8" for e in bad_res["errors"])
        )
    finally:
        tmp_path.unlink(missing_ok=True)
    record(
        "cli_invalid_utf8_rejected_cleanup",
        ok_utf8,
        f"rc={pbad.returncode} codes={[] if bad_res is None else [e['code'] for e in bad_res['errors']]}",
    )


def main() -> int:
    tests = [
        test_exhaustive_d1,
        test_all_dimensions,
        test_lifted_code_d16,
        test_wrapping_and_boundaries,
        test_duplicates,
        test_claimed_M,
        test_coordinate_types,
        test_coordinate_range,
        test_point_lengths_and_d,
        test_required_fields_kind_provenance,
        test_strict_json,
        test_seed_parser,
        test_method_independence,
        test_random_oracle_agreement,
        test_determinism,
        test_exact_baseline_thresholds,
        test_result_schema,
        test_cli,
    ]
    for test in tests:
        test()
    passed = sum(1 for c in CHECKS if c["pass"])
    total = len(CHECKS)
    summary = {
        "total": total,
        "passed": passed,
        "failed": total - passed,
        "all_passed": passed == total,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    output = {"summary": summary, "checks": CHECKS}
    (OUT_DIR / "test_results.json").write_text(
        json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"SUMMARY {passed}/{total} passed")
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
