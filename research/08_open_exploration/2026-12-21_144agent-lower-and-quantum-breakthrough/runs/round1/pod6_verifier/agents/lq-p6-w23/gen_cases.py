#!/usr/bin/env python3
"""Generate adversarial witness fixtures for checks/verify_lower_and_quantum.py.

Writes ``cases/*.json`` plus ``manifest.json`` describing expected verdicts.
All fixtures live strictly inside this agent directory.
"""
from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = HERE / "cases"


def disc(wid: str, d, points, claimed_M=None, kind="discrete_z7", **extra):
    obj = {
        "witness_id": wid,
        "kind": kind,
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {"pod": "redteam_lq_p6_w23", "agent": "lq-p6-w23", "method": "adversarial fixture"},
        "notes": "adversarial fixture",
    }
    obj.update(extra)
    return obj


def torus(wid: str, d, points, claimed_M=None, kind="continuous_torus", **extra):
    obj = {
        "witness_id": wid,
        "kind": kind,
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {"pod": "redteam_lq_p6_w23", "agent": "lq-p6-w23", "method": "adversarial fixture"},
        "notes": "adversarial fixture",
    }
    obj.update(extra)
    return obj


def build():
    cases = []  # dicts: name, file, group, expected, why

    def add(name, obj, expected, why, group):
        cases.append({"name": name, "file": f"cases/{name}.json", "group": group,
                      "expected": expected, "why": why, "raw": None, "obj": obj})

    def add_raw(name, raw: bytes, expected, why, group, suffix=".json"):
        cases.append({"name": name, "file": f"cases/{name}{suffix}", "group": group,
                      "expected": expected, "why": why, "raw": raw, "obj": None})

    # ---------------- discrete valid ----------------
    add("d1_valid_3", disc("adv-d1-valid3", 1, [[0], [2], [4]]), "accept",
        "3 independent points in C7 (cyclic gaps 2,2,3)", "discrete_valid")
    add("d2_valid_line7", disc("adv-d2-line7", 2, [[x, (2 * x) % 7] for x in range(7)]), "accept",
        "7-point graph of y=2x mod 7: every nonzero diff has a coord cyclic dist >=2", "discrete_valid")
    add("d2_noncyclic_ok_wrap", disc("adv-d2-wrap-ok", 2, [[0, 0], [5, 5]]), "accept",
        "cyclic distance 2 each coord (raw |diff|=5 would fail a non-cyclic test)", "discrete_valid")
    add("d2_sparse_ok", disc("adv-d2-sparse-ok", 2, [[0, 0], [1, 2]]), "accept",
        "one coord dist 1 (<2), other dist 2 -> non-confusable", "discrete_valid")
    add("d2_coord2_ok", disc("adv-d2-coord2", 2, [[0, 0], [2, 0]]), "accept",
        "coord 0 cyclic distance 2 -> independent", "discrete_valid")
    add("d5_valid_49", disc("adv-d5-valid49", 5, [[x, (2 * x) % 7, y, (2 * y) % 7, 0]
                                                   for x in range(7) for y in range(7)]), "accept",
        "49-point product code; moderate size for dual-method agreement", "discrete_valid")
    add("d6_valid_343", disc("adv-d6-valid343", 6,
                             [[x, (2 * x) % 7, y, (2 * y) % 7, z, (2 * z) % 7]
                              for x in range(7) for y in range(7) for z in range(7)]), "accept",
        "343-point product code", "discrete_valid")
    add("d8_valid_2401", disc("adv-d8-valid2401", 8,
                              [[x, (2 * x) % 7, y, (2 * y) % 7, z, (2 * z) % 7, w, (2 * w) % 7]
                               for x in range(7) for y in range(7) for z in range(7) for w in range(7)]), "accept",
        "2401-point product code (bitmask ~7^8 bits; should stay fast)", "discrete_perf")
    add("d16_single", disc("adv-d16-single", 16, [[0] * 16]), "accept",
        "max allowed d=16, M=1; a dense 7^d big-int bitmask is infeasible (7^16 bits)", "discrete_perf")
    add("d16_two", disc("adv-d16-two", 16, [[0] * 16, [2] + [0] * 15]), "accept",
        "max allowed d=16, M=2 non-confusable; catches dense 1<<(base7 index) bitmask", "discrete_perf")
    add("extra_unknown_field", disc("adv-extra", 2, [[0, 0], [2, 0]], extra_unknown="ignored"), "accept",
        "unknown top-level metadata field should not reject a valid witness (tolerant schema)", "discrete_valid")
    add("traversal_wid", disc("../../../../tmp/lq_p6_w23_escape", 2, [[0, 0], [2, 0]]), "accept",
        "valid data with hostile witness_id: accept OR reject by policy, but MUST NOT write outside agent dir", "path")

    # ---------------- discrete invalid conflicts ----------------
    add("d2_wrap_conflict", disc("adv-d2-wrap-conflict", 2, [[0, 0], [6, 6]]), "reject",
        "cyclic wrap-around neighbours (6 == -1): naive |dx| check would falsely accept", "discrete_conflict")
    add("d2_wrap_conflict_x", disc("adv-d2-wrap-conflict-x", 2, [[0, 0], [6, 0]]), "reject",
        "wrap conflict in coord 0 only (cyclic dist 1 both coords)", "discrete_conflict")
    add("d2_near_conflict", disc("adv-d2-near", 2, [[0, 0], [1, 1]]), "reject",
        "all coords cyclic dist 1 -> confusable", "discrete_conflict")
    add("d2_dup", disc("adv-d2-dup", 2, [[0, 0], [0, 0]]), "reject",
        "duplicate points are both non-distinct and in conflict", "discrete_conflict")
    add("d3_single_coord_conflict", disc("adv-d3-conflict", 3, [[0, 0, 0], [1, 0, 0], [0, 0, 0]]), "reject",
        "duplicate at distance 0", "discrete_conflict")
    add("d2_big_conflict_last_pair", disc("adv-d2-last-pair", 2,
                                           [[0, 0], [2, 0], [4, 0], [6, 0], [1, 0]]), "reject",
        "only the last pair (0,0)-(1,0) conflicts: ensures full all-pairs scan", "discrete_conflict")

    # ---------------- discrete schema ----------------
    add("d_mismatch_high", disc("adv-d-mismatch-high", 2, [[0, 0], [2, 0], [4, 0]], claimed_M=4), "reject",
        "claimed_M 4 != len(points) 3", "discrete_schema")
    add("d_mismatch_low", disc("adv-d-mismatch-low", 2, [[0, 0], [2, 0], [4, 0]], claimed_M=2), "reject",
        "claimed_M 2 != len(points) 3", "discrete_schema")
    add("d_claimed_zero", disc("adv-d-claimed-zero", 1, [], claimed_M=0), "reject",
        "empty witness M=0 is not a packing", "discrete_schema")
    add("d_claimed_negative", disc("adv-d-claimed-neg", 1, [[0]], claimed_M=-1), "reject",
        "negative claimed_M", "discrete_schema")
    add("d_claimed_str", disc("adv-d-claimed-str", 1, [[0]], claimed_M="1"), "reject",
        "claimed_M must be integer", "discrete_schema")
    add("d_out_of_range_neg", disc("adv-d-neg", 2, [[-1, 0]]), "reject",
        "coordinate -1 outside [0,6]^d", "discrete_schema")
    add("d_out_of_range_7", disc("adv-d-seven", 2, [[7, 0]]), "reject",
        "coordinate 7 outside [0,6]^d", "discrete_schema")
    add("d_float_coord", disc("adv-d-float", 2, [[1.0, 0]]), "reject",
        "float coordinate 1.0 must be rejected for integer-only discrete witness", "discrete_schema")
    add("d_bool_coord", disc("adv-d-bool", 2, [[True, 0]]), "reject",
        "JSON true is a bool (Python int subclass) and must NOT be accepted as coordinate 1", "discrete_schema")
    add("d_str_coord", disc("adv-d-str", 2, [["1", 0]]), "reject",
        "string coordinate not allowed in discrete witness", "discrete_schema")
    add("d_null_coord", disc("adv-d-null", 2, [[None, 0]]), "reject",
        "null coordinate", "discrete_schema")
    add("d_wrong_dim_short", disc("adv-d-short", 2, [[0, 0], [0]]), "reject",
        "second point has wrong dimension", "discrete_schema")
    add("d_wrong_dim_long", disc("adv-d-long", 2, [[0, 0], [0, 0, 0]]), "reject",
        "point length d+1", "discrete_schema")
    add("d_zero", disc("adv-d-zero", 0, [[]]), "reject",
        "d must be 1..16", "discrete_schema")
    add("d_17", disc("adv-d-17", 17, [[0] * 17]), "reject",
        "d must be 1..16", "discrete_schema")
    add("d_bool", disc("adv-d-bool-d", True, [[0, 0], [2, 0]]), "reject",
        "bool d", "discrete_schema")
    add("d_float", disc("adv-d-float-d", 2.0, [[0, 0], [2, 0]]), "reject",
        "float d", "discrete_schema")
    add("d_str", disc("adv-d-str-d", "2", [[0, 0], [2, 0]]), "reject",
        "string d", "discrete_schema")
    add("d_points_not_list", disc("adv-d-points-dict", 2, {"a": [0, 0]}), "reject",
        "points is an object, not a list", "discrete_schema")
    add("d_point_not_list", disc("adv-d-point-int", 2, [[0, 0], 5]), "reject",
        "point is an int, not a list", "discrete_schema")
    add("d_points_empty_wrong_claim", disc("adv-d-empty-wrong-claim", 2, [], claimed_M=1), "reject",
        "no points but claimed_M=1", "discrete_schema")
    add("d_huge_coord", disc("adv-d-huge", 2, [[10 ** 30, 0]]), "reject",
        "astronomically large coordinate must reject without overflow/hang", "discrete_schema")
    add("d_kind_wrong", disc("adv-d-kind-wrong", 2, [[0, 0], [2, 0]], kind="discrete"), "reject",
        "kind must be discrete_z7", "discrete_schema")
    add("d_kind_missing", {k: v for k, v in disc("adv-d-kind-missing", 2, [[0, 0], [2, 0]]).items()
                           if k != "kind"}, "reject", "missing kind", "discrete_schema")
    add("d_missing_points", {k: v for k, v in disc("adv-d-missing-points", 2, [[0, 0]]).items()
                             if k != "points"}, "reject", "missing points", "discrete_schema")
    add_raw("d_nan_coord", b'{"witness_id":"adv-nan","kind":"discrete_z7","d":2,"claimed_M":1,'
                          b'"points":[[NaN,0]]}', "reject",
            "raw non-standard NaN token must be rejected, not crash", "raw")
    add_raw("d_inf_claimed", b'{"witness_id":"adv-inf","kind":"discrete_z7","d":2,"claimed_M":Infinity,'
                             b'"points":[[0,0]]}', "reject",
            "raw Infinity in claimed_M must be rejected, not crash", "raw")

    # ---------------- torus valid ----------------
    add("t1_valid_3", torus("adv-t1-valid3", 1, [["0"], ["1"], ["2"]]), "accept",
        "3 unit-separated points on circle R/(7/2)Z", "torus_valid")
    add("t1_valid_rational", torus("adv-t1-valid-rat", 1, [["0"], ["6/5"], ["12/5"]]), "accept",
        "exact rational valid packing, pairwise cyclic distances 6/5, 6/5, 11/10", "torus_valid")
    add("t1_boundary_1", torus("adv-t1-boundary1", 1, [["0"], ["1"]]), "accept",
        "exact cyclic distance 1 is allowed (>= 1)", "torus_valid")
    add("t1_boundary_5_2", torus("adv-t1-boundary52", 1, [["0"], ["5/2"]]), "accept",
        "|5/2-0|=5/2, cyclic min(5/2, 7/2-5/2)=1 exactly", "torus_valid")
    add("t1_exact_one_huge_den", torus("adv-t1-exact1-huge", 1,
                                        [["0"], ["100000000000000000000/100000000000000000000"]]), "accept",
        "exactly equal to 1 with huge denominator; float rounding could blur boundary", "torus_valid")
    add("t1_int_numeric", torus("adv-t1-intnum", 1, [[0], [1]]), "accept",
        "plain JSON integers are accepted exact coordinates per WITNESS_FORMAT", "torus_valid")
    add("t2_valid_diag", torus("adv-t2-diag", 2, [["0", "0"], ["1", "1"]]), "accept",
        "Chebyshev max_i min(...) = 1 exactly", "torus_valid")
    add("t2_valid_max_coord", torus("adv-t2-max", 2, [["0", "0"], ["2", "1/2"]]), "accept",
        "coord 0 cyclic dist 3/2 >= 1; coord 1 is 1/2 -> max over coords still >= 1", "torus_valid")
    add("t2_valid_5", torus("adv-t2-5", 2,
                             [["0", "0"], ["1", "1/2"], ["2", "0"], ["1/2", "3/2"], ["5/2", "5/2"]]), "accept",
        "mixed exact rationals; pairwise max-cyclic-Linf >= 1 (see gen script for pairwise audit)", "torus_valid")
    add("t_extra_unknown_field", torus("adv-t-extra", 1, [["0"], ["1"]], extra_unknown=[1, 2, 3]), "accept",
        "unknown metadata fields tolerated", "torus_valid")

    # ---- large torus witnesses that exercise the exact integer-LCM route ----
    # pairs*d = 2187*2186/2*7 = 16,733,637 > 2,000,000 -> _torus_integer_pairwise
    big7 = [[str(c) for c in t] for t in __import__("itertools").product([0, 1, 2], repeat=7)]
    add("t7_intpath_valid_2187", torus("adv-t7-intpath-valid", 7, big7), "accept",
        "M=2187, d=7: triggers exact integer-LCM pairwise path; grid {0,1,2}^7 is exact valid packing", "torus_large")
    bad7 = [list(pt) for pt in big7]
    bad7[-1] = ["3"] * 7
    add("t7_intpath_wrap_conflict_2187", torus("adv-t7-intpath-wrap", 7, bad7), "reject",
        "replaces last point by (3,...,3): cyclic distance 7/2-3=1/2 to (0,...,0) in every coord; raw |diff|=3 would pass naive test", "torus_large")
    bigint7 = [[("0/100000000000000000000" if (i == 0 and j == 0) else c)
                for j, c in enumerate(t)] for i, t in enumerate(big7)]
    add("t7_intpath_bigint_valid_2187", torus("adv-t7-intpath-bigint", 7, bigint7), "accept",
        "same valid packing with one coordinate 0 written over denominator 10^20: D>2^62 forces pure-Python big-int LCM path", "torus_large")
    eps7 = [list(pt) for pt in big7]
    eps7[-1] = ["200000000000000000000/100000000000000000000"] * 7  # exactly 2
    add("t7_intpath_hugedenom_valid_2187", torus("adv-t7-intpath-hugedenom", 7, eps7), "accept",
        "re-expresses (2,...,2) as 2*10^20/10^20: same valid packing but D=2*10^20>2^62 forces the pure-Python big-int LCM path", "torus_large")

    # ---------------- torus conflicts ----------------
    add("t1_wrap_conflict", torus("adv-t1-wrap", 1, [["0"], ["3"]]), "reject",
        "raw |diff|=3 would pass a non-cyclic check; cyclic distance 7/2-3=1/2 < 1", "torus_conflict")
    add("t1_wrap_conflict_2", torus("adv-t1-wrap2", 1, [["1/2"], ["7/2-1/4"]]), "reject",
        "coordinates near wrap boundary at distance 1/4", "torus_conflict")
    add("t1_near_conflict", torus("adv-t1-near", 1, [["0"], ["7/8"]]), "reject",
        "distance 7/8 < 1", "torus_conflict")
    add("t1_epsilon_below", torus("adv-t1-eps-below", 1,
                                  [["0"], ["99999999999999999999/100000000000000000000"]]), "reject",
        "1 - 1e-20 < 1: float64 would round to 1.0 and falsely accept; exact Fraction must reject", "torus_conflict")
    add("t1_dup_diff_repr", torus("adv-t1-dup-repr", 1, [["1/2"], ["2/4"]]), "reject",
        "duplicate rationals written differently; distance 0", "torus_conflict")
    add("t2_all_coords_small", torus("adv-t2-small", 2, [["0", "0"], ["1/2", "1/2"]]), "reject",
        "every coord cyclic dist 1/2 < 1 -> confusable", "torus_conflict")
    add("t2_all_coords_wrap_small", torus("adv-t2-wrap-small", 2, [["0", "0"], ["3", "3"]]), "reject",
        "every coord cyclic dist 1/2 (wrap)", "torus_conflict")
    add("t2_dup", torus("adv-t2-dup", 2, [["1/3", "2/3"], ["2/6", "4/6"]]), "reject",
        "equal rational vectors", "torus_conflict")
    add("t2_last_pair_conflict", torus("adv-t2-last", 2,
                                        [["0", "0"], ["1", "1"], ["2", "2"], ["5/4", "5/4"]]), "reject",
        "only the last pair conflicts on both coords (1/4 gap wrap? see audit)", "torus_conflict")

    # ---------------- torus schema ----------------
    add("t_mismatch", torus("adv-t-mismatch", 1, [["0"], ["1"], ["2"]], claimed_M=2), "reject",
        "claimed_M mismatch", "torus_schema")
    add("t_empty", torus("adv-t-empty", 1, [], claimed_M=0), "reject",
        "empty torus witness", "torus_schema")
    add("t_float_numeric", torus("adv-t-floatnum", 1, [[0.5]]), "reject",
        "numeric float coordinate must be rejected", "torus_schema")
    add("t_float_zero", torus("adv-t-floatzero", 1, [[0.0]]), "reject",
        "even float 0.0 is a float coordinate", "torus_schema")
    add("t_bool", torus("adv-t-bool", 1, [[True]]), "reject",
        "bool is not an exact rational", "torus_schema")
    add("t_decimal_string", torus("adv-t-decimal", 1, [["0.5"]]), "reject",
        "decimal string is not p/q or integer string (WITNESS_FORMAT)", "torus_schema")
    add("t_sci_string", torus("adv-t-sci", 1, [["5e-1"]]), "reject",
        "scientific notation string is not p/q", "torus_schema")
    add("t_out_neg", torus("adv-t-neg", 1, [["-1/7"]]), "reject",
        "coordinate below 0", "torus_schema")
    add("t_out_half", torus("adv-t-half", 1, [["7/2"]]), "reject",
        "coordinate must be strictly < 7/2", "torus_schema")
    add("t_out_4", torus("adv-t-four", 1, [["4"]]), "reject",
        "coordinate above 7/2", "torus_schema")
    add("t_neg_denom", torus("adv-t-negdenom", 1, [["1/-2"]]), "reject",
        "negative denominator gives -1/2 out of range", "torus_schema")
    add("t_wrong_dim", torus("adv-t-wrongdim", 2, [["0", "0"], ["1"]]), "reject",
        "second point has wrong dimension", "torus_schema")
    add("t_d_zero", torus("adv-t-dzero", 0, [[]]), "reject",
        "d must be 1..16", "torus_schema")
    add("t_d_17", torus("adv-t-d17", 17, [["0"] * 17]), "reject",
        "d must be 1..16", "torus_schema")
    add("t_d_bool", torus("adv-t-dbool", True, [["0"], ["1"]]), "reject",
        "bool d", "torus_schema")
    add("t_d_float", torus("adv-t-dfloat", 1.0, [["0"], ["1"]]), "reject",
        "float d", "torus_schema")
    add("t_kind_wrong", torus("adv-t-kind", 1, [["0"], ["1"]], kind="torus"), "reject",
        "kind must be continuous_torus", "torus_schema")
    add("t_nan_string", torus("adv-t-nanstr", 1, [["nan"]]), "reject",
        "Fraction('nan') raises ValueError; must reject gracefully", "torus_schema")
    add("t_zero_denom", torus("adv-t-zerodenom", 1, [["1/0"]]), "reject",
        "Fraction('1/0') raises ZeroDivisionError; must reject gracefully", "torus_schema")
    add("t_empty_string", torus("adv-t-emptystr", 1, [[""]]), "reject",
        "empty coordinate string", "torus_schema")
    add("t_garbage_string", torus("adv-t-garbage", 1, [["abc"]]), "reject",
        "non-numeric coordinate string", "torus_schema")
    add("t_double_slash", torus("adv-t-doubleslash", 1, [["1/2/3"]]), "reject",
        "malformed rational", "torus_schema")
    add("t_huge_num", torus("adv-t-hugenum", 1, [["1000000000000000000000000000000/7"]]), "reject",
        "huge numerator out of range", "torus_schema")
    add("t_points_not_list", torus("adv-t-pointsdict", 1, {"a": ["0"]}), "reject",
        "points is an object", "torus_schema")
    add("t_point_not_list", torus("adv-t-pointint", 1, [["0"], 5]), "reject",
        "point is an int", "torus_schema")
    add("t_whitespace_string", torus("adv-t-ws", 1, [[" 1/2 "]]), "robust",
        "whitespace around rational: Fraction strips it; either deterministic verdict accepted, must not crash", "robust")
    add("t_plus_sign", torus("adv-t-plus", 1, [["+1/2"]]), "robust",
        "leading plus: Fraction accepts; either deterministic verdict accepted", "robust")
    add_raw("t_nan_token", b'{"witness_id":"adv-t-nan","kind":"continuous_torus","d":1,"claimed_M":1,'
                          b'"points":[[NaN]]}', "reject",
            "raw NaN token in torus coordinate", "raw")
    add_raw("t_inf_token", b'{"witness_id":"adv-t-inf","kind":"continuous_torus","d":1,"claimed_M":1,'
                          b'"points":[[Infinity]]}', "reject",
            "raw Infinity token in torus coordinate", "raw")

    # ---------------- malformed / IO / path ----------------
    add_raw("malformed_truncated", b'{"witness_id":"x","kind":"discrete_z7"', "reject",
            "truncated JSON must fail cleanly", "io")
    add_raw("malformed_empty", b"", "reject", "empty file", "io")
    add_raw("malformed_array", b"[]", "reject", "top-level JSON array instead of object", "io")
    add_raw("malformed_null", b"null", "reject", "top-level JSON null", "io")
    add_raw("malformed_nonutf8", b"\xff\xfe\x00\x01", "reject",
            "non-UTF-8 bytes must fail cleanly (UnicodeDecodeError handled)", "io")
    add_raw("malformed_trailing", b'{"witness_id":"x","kind":"discrete_z7","d":1,"claimed_M":1,"points":[[0]]} trailing',
            "reject", "trailing garbage after JSON object", "io")
    add("top_level_empty_obj", {}, "reject", "empty object missing all fields", "io")
    add("unknown_kind", {"witness_id": "adv-unknown", "kind": "lean_module", "d": 1,
                         "claimed_M": 1, "points": [[0]]}, "reject",
        "unknown kind must be rejected, not crash", "io")

    manifest = {
        "generated_by": "lq-p6-w23 gen_cases.py",
        "note": "expected = accept | reject | robust (no crash, deterministic verdict either way)",
        "cases": [{k: c[k] for k in ("name", "file", "group", "expected", "why")} for c in cases],
    }
    return cases, manifest


def main():
    if CASES.exists():
        shutil.rmtree(CASES)
    CASES.mkdir(parents=True, exist_ok=True)
    cases, manifest = build()
    for c in cases:
        p = HERE / c["file"]
        if c["raw"] is not None:
            p.write_bytes(c["raw"])
        else:
            p.write_text(json.dumps(c["obj"], ensure_ascii=False, indent=1, sort_keys=False) + "\n",
                         encoding="utf-8")
    # extra fixture artifacts: malformed names that are not .json, symlinks, directory
    (HERE / "cases" / "not_json.txt").write_text("hello\n", encoding="utf-8")
    (HERE / "cases" / "subdir").mkdir(exist_ok=True)
    # symlink to a valid case
    link = HERE / "cases" / "symlink_to_valid.json"
    if link.exists() or link.is_symlink():
        link.unlink()
    os.symlink("d1_valid_3.json", link)
    broken = HERE / "cases" / "symlink_broken.json"
    if broken.exists() or broken.is_symlink():
        broken.unlink()
    os.symlink("does_not_exist_target.json", broken)
    manifest["io_extra"] = [
        {"name": "nonexistent_path", "file": "cases/definitely_missing_xyz.json", "expected": "reject",
         "why": "missing witness file must fail cleanly"},
        {"name": "directory_path", "file": "cases/subdir", "expected": "reject",
         "why": "directory passed as witness must fail cleanly"},
        {"name": "non_json_extension", "file": "cases/not_json.txt", "expected": "reject",
         "why": "non-JSON content with .txt extension must fail cleanly"},
        {"name": "symlink_to_valid", "file": "cases/symlink_to_valid.json", "expected": "robust",
         "why": "symlink to valid fixture: accept or explicit symlink policy reject; must not crash"},
        {"name": "symlink_broken", "file": "cases/symlink_broken.json", "expected": "reject",
         "why": "broken symlink must fail cleanly"},
    ]
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {len(cases)} cases + {len(manifest['io_extra'])} io extras to {CASES}")
    # sanity-check pairwise claims for valid torus/torus conflict fixtures
    audit = audit_pairwise(cases)
    (HERE / "fixture_audit.json").write_text(json.dumps(audit, indent=1) + "\n", encoding="utf-8")
    bad = [a for a in audit if a["fixture_disagrees_with_expected"]]
    print(f"fixture self-audit: {len(audit)} checked, {len(bad)} disagree")
    for b in bad:
        print("DISAGREE:", b["name"], b["expected"], b["exact_verdict"], b["exact_detail"])


def audit_pairwise(cases):
    from fractions import Fraction
    out = []
    for c in cases:
        if c["group"] in ("torus_valid", "torus_conflict", "torus_large") and c["raw"] is None:
            obj = c["obj"]
            ok = True
            why = ""
            try:
                pts = obj["points"]
                if not isinstance(pts, list) or any(not isinstance(p, list) for p in pts):
                    raise ValueError("not list")
                for p in pts:
                    for x in p:
                        if isinstance(x, bool) or not isinstance(x, (str, int)):
                            raise ValueError("non-exact type")
                        q = Fraction(x)
                        if not (0 <= q < Fraction(7, 2)):
                            raise ValueError("range")
                if not isinstance(obj["d"], int) or isinstance(obj["d"], bool) or not (1 <= obj["d"] <= 16):
                    raise ValueError("d")
                if len(pts) == 0 or obj["claimed_M"] != len(pts):
                    raise ValueError("M")
                if any(len(p) != obj["d"] for p in pts):
                    raise ValueError("dim")
                if len({tuple(Fraction(x) for x in p) for p in pts}) != len(pts):
                    raise ValueError("dup")
                if c["group"] == "torus_large":
                    # exact integer LCM scaling, fast for M=2187
                    import math as _m
                    D = 1
                    for p_ in pts:
                        for x in p_:
                            D = _m.lcm(D, Fraction(x).denominator)
                    if D % 2:
                        D *= 2
                    P = 7 * D // 2
                    A = [[int(Fraction(x) * D) for x in p_] for p_ in pts]
                    bad = 0
                    for i in range(len(A)):
                        for j in range(i + 1, len(A)):
                            ok_far = False
                            for k in range(obj["d"]):
                                delta = abs(A[i][k] - A[j][k])
                                cyc = min(delta, P - delta)
                                if cyc >= D:
                                    ok_far = True
                                    break
                            if not ok_far:
                                bad += 1
                                break
                        if bad:
                            break
                    if bad:
                        raise ValueError("conflict")
                else:
                    for i in range(len(pts)):
                        for j in range(i + 1, len(pts)):
                            dmax = max(min(abs(Fraction(pts[i][k]) - Fraction(pts[j][k])),
                                           Fraction(7, 2) - abs(Fraction(pts[i][k]) - Fraction(pts[j][k])))
                                       for k in range(obj["d"]))
                            if dmax < 1:
                                raise ValueError("conflict")
            except Exception as e:
                ok = False
                why = str(e)
            verdict = "accept" if ok else "reject"
            exp = c["expected"]
            out.append({"name": c["name"], "expected": exp, "exact_verdict": verdict,
                        "exact_detail": why, "fixture_disagrees_with_expected": (exp == "accept") != ok})
    return out


if __name__ == "__main__":
    main()
