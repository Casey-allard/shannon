#!/usr/bin/env python3
"""Deterministic self-tests, differential fuzzing and benchmarks for w15.

All verdicts are computed with rational_torus_checker.py using exact
fractions.Fraction arithmetic.  Timing uses process_time_ns only for benchmark
reporting and never influences any certificate.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      runs/round1/pod6_verifier/agents/lq-p6-w15/selftest_and_bench.py

Writes selftest_results.json, benchmark_results.json, report_table.md in the
same directory as this script.
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import rational_torus_checker as rtc  # noqa: E402

L = rtc.TORUS_LENGTH
ONE = rtc.ONE
METHODS = ("sweep", "grid", "naive")

# ---------------------------------------------------------------------------
# Mini test harness
# ---------------------------------------------------------------------------
class Recorder:
    def __init__(self):
        self.checks = []
        self.failures = 0

    def check(self, name, cond, detail=""):
        ok = bool(cond)
        self.checks.append({"name": name, "pass": ok, "detail": str(detail)})
        if not ok:
            self.failures += 1
            print(f"FAIL {name}: {detail}")
        return ok

    def section(self, name, **extra):
        self.checks.append({"section": name, **extra})


def frac_str_list(point):
    return [str(x) for x in point]


def make_witness(d, points, witness_id="selftest"):
    return {
        "witness_id": witness_id,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points),
        "points": [frac_str_list(p) for p in points],
        "source": {"pod": "pod6_verifier", "agent": "lq-p6-w15", "method": "selftest"},
        "notes": "exact rational fixture",
    }


def E(den):
    return Fraction(1, den)


# ---------------------------------------------------------------------------
# 1. Parsing / range / structure tests
# ---------------------------------------------------------------------------
def test_parsing_and_range(rec):
    rec.section("parsing_and_range")
    good = [
        (0, Fraction(0)), ("0", Fraction(0)), ("-0", Fraction(0)),
        ("1/2", Fraction(1, 2)), ("3/6", Fraction(1, 2)), ("-3/4", Fraction(-3, 4)),
        ("+5", Fraction(5)), ("7/2", Fraction(7, 2)), (Fraction(2, 3), Fraction(2, 3)),
        (7, Fraction(7)),
    ]
    for value, expected in good:
        try:
            got = rtc.parse_rational(value)
            rec.check(f"parse_rational({value!r})", got == expected, f"got {got}")
        except Exception as exc:  # noqa: BLE001
            rec.check(f"parse_rational({value!r})", False, repr(exc))

    bad = [0.5, 1.0, True, False, None, "0.5", "1e-3", "1 / 2", " 1/2", "1/0",
           "abc", "", "1//2", "1/2/3", [1], {"a": 1}]
    for value in bad:
        try:
            got = rtc.parse_rational(value)
            rec.check(f"parse_rational_reject({value!r})", False, f"unexpectedly returned {got}")
        except rtc.WitnessFormatError:
            rec.check(f"parse_rational_reject({value!r})", True)

    # Range: 0 <= x < 7/2, boundary 7/2 excluded.
    rec.check("parse_coordinate(0)", rtc.parse_coordinate("0") == 0)
    rec.check("parse_coordinate(7/2-1/10^6)",
              rtc.parse_coordinate("3499999/1000000") == Fraction(3499999, 1000000))
    for value in ("7/2", "14/4", "3500001/1000000", "-1/1000000", "-1", "4", "3.5", 3.5):
        try:
            got = rtc.parse_coordinate(value)
            rec.check(f"parse_coordinate_out_of_range({value!r})", False, f"got {got}")
        except rtc.WitnessFormatError:
            rec.check(f"parse_coordinate_out_of_range({value!r})", True)

    # Structural rejection tests.
    base = make_witness(2, [[Fraction(0), Fraction(0)], [Fraction(1), Fraction(0)]], "base")
    invalid_struct = []
    w = dict(base); w["kind"] = "discrete_z7"; invalid_struct.append(("wrong_kind", w, "kind"))
    w = dict(base); w["d"] = True; invalid_struct.append(("d_bool", w, "d must"))
    w = dict(base); w["d"] = 0; invalid_struct.append(("d_zero", w, "d must"))
    w = dict(base); w["d"] = 17; invalid_struct.append(("d_17", w, "d must"))
    w = dict(base); w["claimed_M"] = 3; invalid_struct.append(("claimed_M_mismatch", w, "claimed_M"))
    w = dict(base); w["claimed_M"] = 0; w["points"] = []; invalid_struct.append(("claimed_M_zero", w, "claimed_M"))
    w = dict(base); w["points"] = [[0], [1]]; invalid_struct.append(("point_wrong_length", w, "length"))
    w = dict(base); w["points"] = "not-a-list"; invalid_struct.append(("points_not_list", w, "points"))
    # wrong point length on second point while count matches
    w2 = make_witness(3, [[Fraction(0)] * 3, [Fraction(1)] * 3])
    w2["points"][1] = ["0", "0"]; invalid_struct.append(("point2_wrong_length", w2, "length"))
    for name, witness, substr in invalid_struct:
        res = rtc.verify_torus_witness(witness)
        rec.check(f"invalid_struct_{name}", (not res["ok"]) and res["reason"] == "invalid_witness"
                  and substr in res.get("error", ""), res)
    # non-dict witness
    for bad_w in (None, [], "x", 3):
        res = rtc.verify_torus_witness(bad_w)
        rec.check(f"invalid_witness_type_{type(bad_w).__name__}",
                  (not res["ok"]) and res["reason"] == "invalid_witness", res)


# ---------------------------------------------------------------------------
# 2. Exact distance = 1 boundary fixtures
# ---------------------------------------------------------------------------
def boundary_fixtures():
    eps = Fraction(1, 10 ** 6)
    half = Fraction(1, 2)
    three = Fraction(3)
    seven_half = Fraction(7, 2)
    fixtures = []

    def add(name, d, points, expected_ok, expected_reason, expected_min=None, expect_min_one=False):
        fixtures.append({
            "name": name, "d": d,
            "points": [list(p) for p in points],
            "expected_ok": expected_ok,
            "expected_reason": expected_reason,
            "expected_min": expected_min,
            "expect_min_one": expect_min_one,
        })

    # d = 1 exact radius boundary, ordinary and wrap-around
    add("d1_exact_1", 1, [[Fraction(0)], [Fraction(1)]], True, "valid", Fraction(1), True)
    add("d1_exact_3_over_2", 1, [[Fraction(0)], [Fraction(3, 2)]], True, "valid", Fraction(3, 2))
    add("d1_wrap_exact_1", 1, [[three], [half]], True, "valid", Fraction(1), True)
    add("d1_wrap_1_plus_eps", 1, [[three], [half + eps]], True, "valid", 1 + eps)
    add("d1_wrap_1_minus_eps", 1, [[three], [half - eps]], False, "conflict", 1 - eps)
    add("d1_exact_1_minus_eps", 1, [[Fraction(0)], [1 - eps]], False, "conflict", 1 - eps)
    add("d1_exact_1_plus_eps", 1, [[Fraction(0)], [1 + eps]], True, "valid", 1 + eps)
    add("d1_wrap_from_zero_minus_eps",
        1, [[Fraction(0)], [seven_half - eps]], False, "conflict", eps)
    # reversed order must not matter
    add("d1_wrap_exact_1_reversed", 1, [[half], [three]], True, "valid", Fraction(1), True)

    # d = 2: L_infinity boundary in exactly one coordinate, equality in both
    add("d2_boundary_coord0_only", 2,
        [[Fraction(0), Fraction(0)], [Fraction(1), Fraction(0)]], True, "valid", Fraction(1), True)
    add("d2_boundary_coord1_only", 2,
        [[Fraction(0), Fraction(0)], [Fraction(0), Fraction(1)]], True, "valid", Fraction(1), True)
    add("d2_exact_1_both_coords", 2,
        [[Fraction(0), Fraction(0)], [Fraction(1), Fraction(1)]], True, "valid", Fraction(1), True)
    add("d2_both_near_conflict", 2,
        [[Fraction(0), Fraction(0)], [1 - eps, 1 - eps]], False, "conflict", 1 - eps)
    add("d2_coord0_exact_1_coord1_near", 2,
        [[Fraction(0), Fraction(0)], [Fraction(1), eps]], True, "valid", Fraction(1), True)
    add("d2_coord0_exact_1_coord1_negative", 2,
        [[Fraction(0), Fraction(0)], [Fraction(1), 1 - eps]], True, "valid", Fraction(1), True)
    add("d2_wrap_boundary_coord0_coord1_zero", 2,
        [[three, Fraction(0)], [half, Fraction(0)]], True, "valid", Fraction(1), True)
    add("d2_wrap_boundary_coord0_coord1_third", 2,
        [[three, Fraction(1, 3)], [half, Fraction(2, 3)]], True, "valid", Fraction(1), True)
    add("d2_wrap_1_plus_eps_coord0_only", 2,
        [[three, Fraction(0)], [half + eps, Fraction(0)]], True, "valid", 1 + eps)
    add("d2_wrap_1_minus_eps_coord0_only", 2,
        [[three, Fraction(0)], [half - eps, Fraction(0)]], False, "conflict", 1 - eps)
    add("d2_both_exact_1_one_wrap", 2,
        [[three, Fraction(0)], [half, Fraction(1)]], True, "valid", Fraction(1), True)

    # d = 14 exact boundary and near-boundary
    d = 14
    zero = [Fraction(0)] * d
    all_one = [Fraction(1)] * d
    add("d14_all_ones_distance_1", d, [zero, all_one], True, "valid", Fraction(1), True)
    almost = [1 - eps] * d
    add("d14_all_just_under_1", d, [zero, almost], False, "conflict", 1 - eps)
    one_coord_exact = [Fraction(1)] + [1 - eps] * (d - 1)
    add("d14_one_coord_exact_1", d, [zero, one_coord_exact], True, "valid", Fraction(1), True)
    one_coord_zero = [Fraction(0)] + [Fraction(1)] * (d - 1)
    add("d14_one_coord_zero_others_1", d, [zero, one_coord_zero], True, "valid", Fraction(1), True)
    mixed_wrap = [Fraction(0)] * d
    p = list(mixed_wrap)
    p[0] = half  # exact wrap distance 1 from 3
    mixed_wrap[0] = three
    for k in range(1, d):
        p[k] = Fraction(1, 7 + k)          # all < 1 from 0
        mixed_wrap[k] = Fraction(0)
    add("d14_wrap_exact_1_others_close", d, [mixed_wrap, p], True, "valid", Fraction(1), True)
    p2 = list(p); p2[0] = half - eps
    add("d14_wrap_minus_eps_others_close", d, [mixed_wrap, p2], False, "conflict", 1 - eps)

    # duplicate rational equality after canonicalisation
    add("d2_duplicate_normalized", 2,
        [[Fraction(1, 2), Fraction(1, 3)], [Fraction(3, 6), Fraction(2, 6)]],
        False, "duplicate_point", Fraction(0))
    add("d1_duplicate_zero_repr", 1, [[Fraction(0)], [Fraction(0, 7)]],
        False, "duplicate_point", Fraction(0))
    add("d14_duplicate_normalized", 14,
        [[Fraction(k, 7) for k in range(14)],
         [Fraction(2 * k, 14) for k in range(14)]],
        False, "duplicate_point", Fraction(0))

    # M = 1 is vacuously valid
    add("d14_single_point", 14, [[Fraction(1, 7)] * 14], True, "valid", None)

    # random-ish multi-point exact boundary configuration, d=3: {0, 1, 2}^3 shifted
    grid_shift = [Fraction(1, 7) + k for k in (0, 1, 2)]
    pts = []
    for a in grid_shift:
        for b in grid_shift:
            for c in grid_shift:
                pts.append([a, b, c])
    add("d3_shifted_3grid_27_points", 3, pts, True, "valid", Fraction(1), True)

    return fixtures


def test_boundary_fixtures(rec, fixtures):
    rec.section("boundary_fixtures", n_fixtures=len(fixtures))
    stats = {"valid": 0, "conflict": 0, "duplicate_point": 0}
    for fx in fixtures:
        d = fx["d"]
        points = fx["points"]
        witness = make_witness(d, points, fx["name"])
        expected_ok = fx["expected_ok"]
        expected_reason = fx["expected_reason"]
        parsed = tuple(tuple(p) for p in points)
        results = {}
        for method in METHODS:
            res = rtc.verify_torus_witness(witness, method=method)
            results[method] = res
            ok_shape = res["ok"] == expected_ok and res["reason"] == expected_reason
            rec.check(f"{fx['name']}::{method}::verdict", ok_shape, {
                "got_ok": res["ok"], "got_reason": res["reason"],
                "expected_ok": expected_ok, "expected_reason": expected_reason,
                "error": res.get("error"),
            })
            if expected_ok:
                rec.check(f"{fx['name']}::{method}::no_conflict_pair",
                          res.get("conflict_pair") is None)
            else:
                pair = res.get("conflict_pair")
                rec.check(f"{fx['name']}::{method}::pair_present",
                          isinstance(pair, list) and len(pair) == 2,
                          res)
                if isinstance(pair, list) and len(pair) == 2:
                    i, j = pair
                    if expected_reason == "duplicate_point":
                        rec.check(f"{fx['name']}::{method}::pair_is_exact_duplicate",
                                  parsed[i] == parsed[j], (i, j))
                    else:
                        rec.check(f"{fx['name']}::{method}::pair_is_exact_conflict",
                                  rtc.pair_is_conflict(parsed[i], parsed[j])
                                  and i != j, (i, j))
        # cross-method agreement on verdict
        verdicts = {(results[m]["ok"], results[m]["reason"]) for m in METHODS}
        rec.check(f"{fx['name']}::methods_agree", len(verdicts) == 1, verdicts)
        # exact minimum distance checks on small fixtures
        min_d, min_pair = rtc.min_pairwise_distance(parsed)
        if fx["expected_min"] is not None and len(parsed) <= 30:
            rec.check(f"{fx['name']}::exact_min_distance",
                      min_d == fx["expected_min"],
                      {"got": str(min_d), "expected": str(fx["expected_min"])})
        if fx["expect_min_one"]:
            rec.check(f"{fx['name']}::min_distance_exactly_one", min_d == ONE, str(min_d))
        if expected_ok:
            rec.check(f"{fx['name']}::exact_min_ge_one", min_d is None or min_d >= ONE,
                      str(min_d))
            stats["valid"] += 1
        else:
            rec.check(f"{fx['name']}::exact_min_lt_one",
                      min_d is not None and min_d < ONE, str(min_d))
            stats[expected_reason] = stats.get(expected_reason, 0) + 1
        rec.check(f"{fx['name']}::exact_arithmetic_flag",
                  results["sweep"]["exact_arithmetic"] == "fractions.Fraction"
                  and results["sweep"]["no_float_used"] is True)
    rec.section("boundary_fixture_counts", **stats)


# ---------------------------------------------------------------------------
# 3. Malformed rational witnesses
# ---------------------------------------------------------------------------
def test_malformed_witnesses(rec):
    rec.section("malformed_witnesses")
    base = make_witness(2, [[Fraction(0), Fraction(0)], [Fraction(1), Fraction(0)]], "base")
    cases = []
    for bad_coord in ("7/2", "14/4", "3500001/1000000", "-1/1000000", 0.5, "0.5", True, None, "1/0"):
        w = json.loads(json.dumps(base))
        w["points"][1][0] = bad_coord
        cases.append((f"coord_{bad_coord!r}", w))
    # boundary exactly 7/2 must fail even though parse_rational accepts it
    w = json.loads(json.dumps(base)); w["points"][0][1] = "7/2"; cases.append(("coord_exact_half_length", w))
    for name, w in cases:
        for method in METHODS:
            res = rtc.verify_torus_witness(w, method=method)
            rec.check(f"malformed_{name}::{method}",
                      (not res["ok"]) and res["reason"] == "invalid_witness",
                      res)
    # wrong lengths / kinds
    w = json.loads(json.dumps(base)); w["points"][0] = [0]; cases2 = [("short_point", w)]
    for name, w in cases2:
        res = rtc.verify_torus_witness(w)
        rec.check(f"malformed_{name}", (not res["ok"]) and res["reason"] == "invalid_witness", res)
    # 7/2 boundary valid from left and invalid at/right of boundary
    left = make_witness(1, [[Fraction(0)], [Fraction(7, 2) - Fraction(1, 10 ** 9)]], "left")
    res_left = rtc.verify_torus_witness(left)
    # distance is tiny => conflict, but the coordinate itself is in range
    rec.check("near_half_length_is_in_range_but_conflicts",
              (not res_left["ok"]) and res_left["reason"] == "conflict", res_left)
    at = json.loads(json.dumps(left)); at["points"][1] = ["7/2"]
    res_at = rtc.verify_torus_witness(at)
    rec.check("exact_half_length_is_invalid",
              (not res_at["ok"]) and res_at["reason"] == "invalid_witness"
              and "half-open" in res_at.get("error", ""), res_at)


# ---------------------------------------------------------------------------
# 3b. Direct unit tests for the sorted-sweep primitives and geometry helpers
# ---------------------------------------------------------------------------
def test_sweep_primitives(rec):
    rec.section("sweep_primitives")
    rng = random.Random(20261223)
    eps = Fraction(1, 10 ** 6)
    pool = [
        Fraction(0), eps, Fraction(1, 2), Fraction(1), 1 - eps, 1 + eps,
        Fraction(3, 2), Fraction(7, 4), Fraction(2), Fraction(5, 2),
        Fraction(3), Fraction(7, 2) - eps, Fraction(1, 7), Fraction(8, 7),
        Fraction(15, 7), Fraction(4, 3), Fraction(13, 4),
    ]
    for trial in range(80):
        m = rng.randint(2, 14)
        values = [rng.choice(pool) for _ in range(m)]
        # brute reference set of unordered index pairs with cyclic dist < 1
        brute = set()
        for i in range(m):
            for j in range(i + 1, m):
                if rtc.cyclic_distance(values[i], values[j]) < ONE:
                    brute.add((i, j))
        total, order, _per_pos = rtc._sorted_sweep_counts(values)
        generated = list(rtc.iter_candidate_pairs(values, order))
        # generator yields pairs in coordinate-sorted orientation; canonicalise
        generated_set = {(min(i, j), max(i, j)) for i, j in generated}
        ok = (total == len(brute) and len(generated) == len(generated_set)
              and generated_set == brute
              and all(i != j for i, j in generated))
        if not rec.check(f"sweep_primitives_trial{trial}", ok,
                         {"total": total, "brute": len(brute),
                          "generated": len(generated)}):
            return
        # cyclic distance is symmetric and in [0, 7/4]
        for i in range(min(m, 5)):
            for j in range(i + 1, min(m, 5)):
                a = rtc.cyclic_distance(values[i], values[j])
                b = rtc.cyclic_distance(values[j], values[i])
                if not rec.check(
                    f"cyclic_distance_sym_{trial}_{i}_{j}",
                    a == b and 0 <= a <= rtc.HALF_LENGTH
                    and rtc.pair_is_conflict([values[i]], [values[j]]) == (a < ONE),
                    str(a),
                ):
                    return
    # duplicate coordinate values / exact boundary values in the sweep
    vals = [Fraction(1, 2), Fraction(1, 2), Fraction(3, 2), Fraction(0),
            Fraction(7, 2) - eps, Fraction(1, 2) - eps, Fraction(3, 2) - eps]
    brute = {(i, j) for i in range(len(vals)) for j in range(i + 1, len(vals))
             if rtc.cyclic_distance(vals[i], vals[j]) < ONE}
    total, order, _ = rtc._sorted_sweep_counts(vals)
    generated = {(min(i, j), max(i, j)) for i, j in rtc.iter_candidate_pairs(vals, order)}
    rec.check("sweep_primitives_duplicate_and_boundary",
              total == len(brute) and generated == brute,
              {"total": total, "brute": len(brute), "generated": len(generated)})
    # torus volume bound floor((7/2)^d)
    vol = [rtc.torus_volume_floor(d) for d in range(1, 15)]
    rec.check("torus_volume_floor_1", vol[0] == 3, vol[0])
    rec.check("torus_volume_floor_2", vol[1] == 12, vol[1])
    rec.check("torus_volume_floor_5", vol[4] == 525, vol[4])
    rec.check("torus_volume_floor_14", vol[13] == (7 ** 14) // (2 ** 14), vol[13])
    rec.check("torus_volume_floor_strict_increasing",
              all(vol[k] < vol[k + 1] for k in range(13)), vol)
    rec.section("torus_volume_floor_d1_to_d14", values=vol)


# ---------------------------------------------------------------------------
# 4. Randomised differential fuzzing: all three exact methods must agree
# ---------------------------------------------------------------------------
def test_differential_fuzz(rec):
    rec.section("differential_fuzz")
    rng = random.Random(20261221)
    eps = Fraction(1, 10 ** 6)
    pool = [
        Fraction(0), eps, Fraction(1, 2), Fraction(999999, 1000000),
        Fraction(1), Fraction(1000001, 1000000), Fraction(3, 2),
        Fraction(7, 4), Fraction(2), Fraction(5, 2), Fraction(3),
        Fraction(7, 2) - eps, Fraction(7, 2) - Fraction(1, 3),
        Fraction(1, 7), Fraction(8, 7), Fraction(15, 7), Fraction(4, 3),
        Fraction(13, 4),
    ]
    verdict_counts = {"valid": 0, "conflict": 0, "duplicate_point": 0}
    trials = 260
    for trial in range(trials):
        d = rng.randint(1, 14)
        m = rng.randint(2, 10)
        points = []
        for _ in range(m):
            if rng.random() < 0.7:
                pt = [rng.choice(pool) for _ in range(d)]
            else:
                pt = [Fraction(rng.randrange(0, 3500), 1000) for _ in range(d)]
            points.append(pt)
        witness = make_witness(d, points, f"fuzz-{trial}")
        parsed = tuple(tuple(p) for p in points)
        verdicts = {}
        for method in METHODS:
            res = rtc.verify_torus_witness(witness, method=method)
            verdicts[method] = (res["ok"], res["reason"])
            if res["reason"] == "conflict":
                i, j = res["conflict_pair"]
                assert rtc.pair_is_conflict(parsed[i], parsed[j]) and i != j
            elif res["reason"] == "duplicate_point":
                i, j = res["conflict_pair"]
                assert parsed[i] == parsed[j] and i != j
        if not rec.check(f"fuzz{trial}::agree", len(set(verdicts.values())) == 1, verdicts):
            print("points:", [[str(x) for x in p] for p in parsed], "d", d)
            return
        key = verdicts["sweep"][1]
        verdict_counts[key] = verdict_counts.get(key, 0) + 1
    rec.section("differential_fuzz_verdict_distribution", **verdict_counts)

    # structured always-valid subsets of the shifted {0,1,2}^d grid
    valid_trials = 100
    for trial in range(valid_trials):
        d = rng.randint(1, 14)
        max_m = min(3 ** d, 14)
        m = rng.randint(1, max_m)
        indices = rng.sample(range(3 ** d), m)
        coords_vals = [Fraction(1, 7), Fraction(8, 7), Fraction(15, 7)]
        points = []
        for idx in indices:
            v = idx
            pt = []
            for _ in range(d):
                pt.append(coords_vals[v % 3])
                v //= 3
            points.append(pt)
        witness = make_witness(d, points, f"valid-grid-{trial}")
        for method in METHODS:
            res = rtc.verify_torus_witness(witness, method=method)
            if not rec.check(f"valid_grid{trial}::{method}", res["ok"] and res["reason"] == "valid", res):
                return
    rec.check("valid_grid_subset_trials", True, f"{valid_trials} trials x {len(METHODS)} methods")

    # random two-point boundary probes: construct exact coordinate values and
    # compare naive vs sweep vs grid at d=1..14.
    boundary_probe_count = 0
    for trial in range(120):
        d = rng.randint(1, 14)
        base_pt = [Fraction(rng.randrange(0, 3500), 1000) for _ in range(d)]
        other = [rng.choice(pool) for _ in range(d)]
        witness = make_witness(d, [base_pt, other], f"two-point-{trial}")
        parsed = (tuple(base_pt), tuple(other))
        expected = not rtc.pair_is_conflict(parsed[0], parsed[1])
        for method in METHODS:
            res = rtc.verify_torus_witness(witness, method=method)
            # if duplicate canonical values, duplicate_point is also a fail
            if parsed[0] == parsed[1]:
                exp_ok, exp_reason = False, "duplicate_point"
            elif expected:
                exp_ok, exp_reason = True, "valid"
            else:
                exp_ok, exp_reason = False, "conflict"
            if not rec.check(f"two_point{trial}::{method}", res["ok"] == exp_ok and res["reason"] == exp_reason, res):
                return
        boundary_probe_count += 1
    rec.check("two_point_boundary_trials", True, f"{boundary_probe_count} trials x {len(METHODS)} methods")


# ---------------------------------------------------------------------------
# 5. Benchmarks
# ---------------------------------------------------------------------------
def median_ns(fn, repeat):
    """Run fn `repeat` times; return (result, min_cpu_ns, median_cpu_ns, samples).

    process_time_ns() measures this process's CPU time, which is far less
    sensitive to the other concurrent agents on the shared machine than wall
    clock.  The minimum is the primary robust estimator; the median is kept
    for transparency.  Timing has no role in certification.
    """
    samples = []
    result = None
    for _ in range(repeat):
        t0 = time.process_time_ns()
        result = fn()
        t1 = time.process_time_ns()
        samples.append(t1 - t0)
    samples.sort()
    return result, samples[0], samples[(len(samples) - 1) // 2], samples


GRID_COORDS = (Fraction(1, 7), Fraction(8, 7), Fraction(15, 7))


def make_valid_grid_points(d, m, rng):
    """m distinct points from the exact valid shifted {0,1,2}^d grid."""
    indices = rng.sample(range(3 ** d), m)
    pts = []
    for idx in indices:
        v = idx
        pt = []
        for _ in range(d):
            pt.append(GRID_COORDS[v % 3])
            v //= 3
        pts.append(tuple(pt))
    return tuple(pts)


def make_random_conflict_points(d, m, rng, den=700):
    """Random dense-ish rational points on the 1/den grid (typically conflicts)."""
    span = 7 * den // 2  # L * den = 2450 for den=700
    return tuple(tuple(Fraction(rng.randrange(0, span), den) for _ in range(d)) for _ in range(m))


def point_to_json(pt):
    return [str(x) for x in pt]


def run_bench(rec):
    rng = random.Random(20261222)
    bench = []

    def measure(scenario, d, points, repeat):
        witness = {
            "witness_id": f"{scenario}-d{d}-M{len(points)}",
            "kind": "continuous_torus",
            "d": d,
            "claimed_M": len(points),
            "points": [point_to_json(p) for p in points],
        }
        # parse-only timing (validation + Fraction construction)
        parse_res, parse_min_ns, parse_med_ns, parse_samples = median_ns(
            lambda: rtc.parse_witness(witness), repeat)
        row = {
            "scenario": scenario, "d": d, "M": len(points), "repeat": repeat,
            "parse_min_ns": parse_min_ns,
            "parse_median_ns": parse_med_ns,
            "parse_samples_ns": parse_samples,
        }
        for method in METHODS:
            res, min_ns, med_ns, samples = median_ns(
                lambda m=method: rtc.verify_torus_witness(witness, method=m), repeat
            )
            row[f"{method}_ns"] = min_ns
            row[f"{method}_median_ns"] = med_ns
            row[f"{method}_samples_ns"] = samples
            row[f"{method}_ok"] = res["ok"]
            row[f"{method}_reason"] = res["reason"]
            if "candidate_pairs_pivot" in res:
                row["sweep_candidate_pairs_pivot"] = res["candidate_pairs_pivot"]
                row["sweep_coordinate_comparisons"] = res.get("coordinate_comparisons", 0)
            if "cell_candidates" in res:
                row["grid_cell_candidates"] = res["cell_candidates"]
        # cross-method agreement and exactness of reported pair
        verdicts = {(row[f"{m}_ok"], row[f"{m}_reason"]) for m in METHODS}
        assert len(verdicts) == 1, (scenario, d, len(points), verdicts)
        row["verdict"] = row["sweep_reason"]
        bench.append(row)
        return row

    # ---- Scenario A: valid exact-boundary shifted-grid points, d=1..14 ----
    scenario = "valid_grid_shifted_1_7"
    size_plan = {
        1: [2, 3], 2: [4, 8, 9], 3: [4, 16, 27], 4: [4, 16, 64, 81],
    }
    for d in range(1, 15):
        if d in size_plan:
            sizes = size_plan[d]
        else:
            sizes = [4, 16, 64, 128]
        if d == 5:
            sizes = [4, 16, 64, 128, 243]
        for m in sizes:
            pts = make_valid_grid_points(d, m, rng)
            repeat = 7
            measure(scenario, d, pts, repeat)

    # ---- Scenario B: dense-ish random rational sets (usually conflicts) ----
    scenario = "random_dense_conflict"
    for d in range(1, 15):
        for m in (8, 32, 128):
            pts = make_random_conflict_points(d, m, rng, den=700)
            repeat = 7
            row = measure(scenario, d, pts, repeat)
            # Most are conflicts; assert at least the method outcome self-consistent.
            assert row["verdict"] in ("conflict", "duplicate_point", "valid"), row

    # ---- Scenario C: fixed high dimension scaling series d=14 ----
    scenario = "scaling_d14_valid"
    for m in (8, 16, 32, 64, 128, 192, 256):
        pts = make_valid_grid_points(14, m, rng)
        repeat = 7
        measure(scenario, 14, pts, repeat)

    # ---- Scenario D: d=5 scaling series (small dimension, near volume bound) ----
    scenario = "scaling_d5_valid"
    for m in (8, 16, 32, 64, 128, 192, 243):
        pts = make_valid_grid_points(5, m, rng)
        repeat = 7
        measure(scenario, 5, pts, repeat)

    # ---- Scenario E: one near-conflict appended to a valid d=14 set ----
    scenario = "near_miss_d14"
    eps = Fraction(1, 10 ** 6)
    for m in (32, 64, 128, 256):
        base = list(make_valid_grid_points(14, m - 1, rng))
        p0 = list(base[0])
        # perturb coordinate 0 by -eps; cell of p0 is valid and in range
        pnew = list(p0)
        pnew[0] = p0[0] - eps
        assert pnew[0] >= 0
        pts = tuple(base + [tuple(pnew)])
        repeat = 7
        row = measure(scenario, 14, pts, repeat)
        assert row["verdict"] == "conflict", row

    rec.check("benchmark_cross_method_agreement",
              all(r.get("verdict") is not None for r in bench),
              f"{len(bench)} rows")

    # ---------- markdown table ----------
    lines = []
    lines.append("# w15 benchmark table (exact Fractions; process_time_ns min/median over repeats)")
    lines.append("")
    lines.append("| scenario | d | M | method | min_ms | median_ms | parse_min_ms | verdict | sweep candidates | sweep coord-cmp | grid cell candidates |")
    lines.append("|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|")
    for r in bench:
        for method in METHODS:
            lines.append(
                f"| {r['scenario']} | {r['d']} | {r['M']} | {method} | "
                f"{r[f'{method}_ns']/1e6:.4f} | {r[f'{method}_median_ns']/1e6:.4f} | "
                f"{r['parse_min_ns']/1e6:.4f} | {r['verdict']} | "
                f"{r.get('sweep_candidate_pairs_pivot', '')} | "
                f"{r.get('sweep_coordinate_comparisons', '')} | "
                f"{r.get('grid_cell_candidates', '')} |"
            )
    (HERE / "report_table.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # ---------- scaling fits ----------
    fits = {}
    for scenario in ("scaling_d14_valid", "scaling_d5_valid"):
        rows = [r for r in bench if r["scenario"] == scenario]
        fits[scenario] = {}
        for method in ("sweep", "naive", "grid"):
            # log-log slope between largest two M values
            a, b = rows[-2], rows[-1]
            slope = None
            if b[f"{method}_ns"] > 0 and b["M"] > a["M"]:
                import math
                slope = math.log(b[f"{method}_ns"] / a[f"{method}_ns"]) / math.log(b["M"] / a["M"])
            fits[scenario][method] = {"slope_last_two_M": slope,
                                      "M_pair": [a["M"], b["M"]]}
    rec.section("benchmark_scaling_fits", **fits)
    return bench, fits


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    t_start = time.perf_counter_ns()
    rec = Recorder()
    test_parsing_and_range(rec)
    fixtures = boundary_fixtures()
    test_boundary_fixtures(rec, fixtures)
    test_malformed_witnesses(rec)
    test_sweep_primitives(rec)
    test_differential_fuzz(rec)
    selftest_ns = time.perf_counter_ns() - t_start
    bench, fits = run_bench(rec)
    total_ns = time.perf_counter_ns() - t_start

    # persist self-test details
    selftest_doc = {
        "agent": "lq-p6-w15",
        "pod": "pod6_verifier",
        "task": "w15 exact scalable rational torus pairwise verification",
        "python": sys.version,
        "exact_arithmetic": "fractions.Fraction",
        "no_float_in_certification": True,
        "n_checks": len([c for c in rec.checks if "pass" in c]),
        "failures": rec.failures,
        "all_pass": rec.failures == 0,
        "selftest_elapsed_ns": selftest_ns,
        "checks": rec.checks,
        "boundary_fixtures": [
            {"name": fx["name"], "d": fx["d"],
             "points": [[str(x) for x in p] for p in fx["points"]],
             "expected_ok": fx["expected_ok"],
             "expected_reason": fx["expected_reason"],
             "exact_min_distance": (str(rtc.min_pairwise_distance(
                 tuple(tuple(p) for p in fx["points"]))[0])
                 if len(fx["points"]) <= 30 else None)}
            for fx in fixtures
        ],
    }
    (HERE / "selftest_results.json").write_text(
        json.dumps(selftest_doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    bench_doc = {
        "agent": "lq-p6-w15",
        "pod": "pod6_verifier",
        "task": "w15 exact scalable rational torus pairwise verification",
        "python": sys.version,
        "timing_clock": "time.process_time_ns min and median over 7 repeats (ns); min is primary",
        "note": "timings are not certification; all verdicts use exact Fractions",
        "total_benchmark_elapsed_ns": total_ns,
        "scaling_fits": fits,
        "rows": bench,
    }
    (HERE / "benchmark_results.json").write_text(
        json.dumps(bench_doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print(f"selftest checks: {selftest_doc['n_checks']}, failures: {rec.failures}, "
          f"elapsed: {selftest_ns/1e9:.3f}s")
    print(f"benchmark rows: {len(bench)}, elapsed total: {total_ns/1e9:.3f}s")
    print(f"all_pass: {selftest_doc['all_pass']}")
    if rec.failures:
        print("SELFTEST FAILED")
        return 1
    print("SELFTEST PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
