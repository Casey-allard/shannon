#!/usr/bin/env python3
"""Deterministic unit tests for torus_verifier.py (exact rational reference).

Run from this directory with::

    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        test_torus_verifier.py -v
"""

from __future__ import annotations

import contextlib
import io
import json
import random
import tempfile
import unittest
from fractions import Fraction
from itertools import product
from pathlib import Path

import torus_verifier as tv

HERE = Path(__file__).resolve().parent

# Minimal M from TARGETS.md (must satisfy M > baseline**d exactly).
TARGET_MINIMAL_M = {
    5: 368,
    6: 1198,
    7: 3904,
    8: 12721,
    9: 41455,
    10: 135093,
    11: 440246,
    12: 1434689,
    13: 4675422,
    14: 15236456,
    15: 49653182,
    16: 161811813,
}


def fixture(
    points: list[list[object]],
    d: int,
    witness_id: str = "test-witness",
    claimed_M: int | None = None,
) -> dict[str, object]:
    return {
        "witness_id": witness_id,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {
            "pod": "pod6_verifier",
            "agent": "lq-p6-w02",
            "method": "synthetic unit-test fixture",
        },
        "notes": "synthetic fixture; not a record candidate",
    }


def grid_packing(d: int, values: list[Fraction]) -> list[list[str]]:
    return [[str(v) for v in tup] for tup in product(values, repeat=d)]


def perturbed_grid_packing(d: int) -> list[list[str]]:
    """Valid rational packing with many distinct denominators and gaps > 1.

    Base 1-D values are 0, 7/6, 7/3.  Perturbation magnitudes are < 1/50, so
    all cyclic gaps remain > 7/6 - 2/50 > 1.  Perturbation denominators differ
    across coordinates/values to exercise non-LCM-friendly rational inputs.
    """
    base = [Fraction(0), Fraction(7, 6), Fraction(7, 3)]

    def delta(k: int, t: int) -> Fraction:
        return Fraction((k + 1) * (t + 1), 1000 + 13 * k + 5 * t)

    out: list[list[str]] = []
    for tup in product(range(3), repeat=d):
        out.append(
            [str(base[t] + delta(k, t)) for k, t in enumerate(tup)]
        )
    return out


class TestCoordinateParsing(unittest.TestCase):
    def test_accepted_literals_and_equivalence(self) -> None:
        cases = {
            "1/2": Fraction(1, 2),
            "2/4": Fraction(1, 2),
            "0": tv.ZERO,
            "0/5": tv.ZERO,
            "-0/7": tv.ZERO,
            "3": Fraction(3),
            "-1/3": Fraction(-1, 3),
            "+1/2": Fraction(1, 2),
            "01/02": Fraction(1, 2),
            "3499999999/1000000000": Fraction(3499999999, 1000000000),
        }
        for text, expected in cases.items():
            with self.subTest(text=text):
                got = tv.parse_coordinate(text)
                self.assertIsInstance(got, Fraction)
                self.assertEqual(got, expected)
        self.assertEqual(tv.parse_coordinate("1/2"), tv.parse_coordinate("2/4"))
        self.assertEqual(tv.parse_coordinate(0), tv.parse_coordinate("0/9"))
        self.assertIs(type(tv.parse_coordinate(7)), Fraction)

    def test_rejected_values(self) -> None:
        bad_values: list[object] = [
            0.5,
            1.0,
            0.0,
            -0.25,
            1e-100,
            True,
            False,
            None,
            [],
            {},
            "1/0",
            "0/0",
            "1/000",
            " 1/2",
            "1/2 ",
            "\t1/2",
            "1/2\n",
            "1 / 2",
            "1/ 2",
            "1/-2",
            "1/+2",
            "- 1/2",
            "1.0",
            "0.5",
            "1e-1",
            "1E2",
            "",
            "/",
            "1/",
            "/2",
            "1/2/3",
            "1//2",
            "NaN",
            "nan",
            "inf",
            "-inf",
            "1_0",
            "1_0/2",
            "١/٢",
            "１/２",
            "½",
        ]
        for bad in bad_values:
            with self.subTest(bad=repr(bad)):
                with self.assertRaises(tv.CoordinateError):
                    tv.parse_coordinate(bad)

    def test_range_checks_and_wrong_shapes(self) -> None:
        self.assertEqual(
            tv.parse_point(["0", "3499999999/1000000000"], 2, 0),
            (tv.ZERO, Fraction(3499999999, 1000000000)),
        )
        for raw in (
            ["7/2", "0"],
            ["0", "3500000001/1000000000"],
            ["-1/1000000000", "0"],
            ["7/2"],
        ):
            with self.subTest(raw=raw):
                with self.assertRaises(tv.CoordinateError):
                    tv.parse_point(raw, 2, 0)
        with self.assertRaises(tv.CoordinateError):
            tv.parse_point("not-a-list", 2, 0)
        with self.assertRaises(tv.CoordinateError):
            tv.parse_point([["0"], "0"], 2, 0)


class TestExactDistances(unittest.TestCase):
    def test_coordinate_distance_direct_and_wrap_boundaries(self) -> None:
        self.assertEqual(tv.cyclic_coordinate_distance(tv.ZERO, Fraction(1)), 1)
        self.assertEqual(tv.cyclic_coordinate_distance(tv.ZERO, Fraction(5, 2)), 1)
        self.assertEqual(
            tv.cyclic_coordinate_distance(tv.ZERO, Fraction(7, 4)), Fraction(7, 4)
        )
        eps = Fraction(1, 10**9)
        self.assertEqual(
            tv.cyclic_coordinate_distance(tv.ZERO, Fraction(1) - eps), Fraction(1) - eps
        )
        self.assertEqual(
            tv.cyclic_coordinate_distance(tv.ZERO, Fraction(7, 2) - eps), eps
        )
        self.assertEqual(
            tv.cyclic_coordinate_distance(Fraction(1, 3), Fraction(1, 3)), 0
        )

    def test_pair_conflicts_matches_distance_predicate(self) -> None:
        rng = random.Random(20261221)
        for _ in range(1500):
            d = rng.randint(1, 5)
            den = rng.choice([1, 2, 3, 4, 7, 12, 20, 10**9])
            p = tuple(Fraction(rng.randrange(0, 7 * den - 1), 2 * den) for _ in range(d))
            q = tuple(Fraction(rng.randrange(0, 7 * den - 1), 2 * den) for _ in range(d))
            dist = tv.cyclic_linf_distance(p, q)
            self.assertEqual(tv.pair_conflicts(p, q), dist < tv.MIN_SEPARATION)
            self.assertEqual(tv.pair_conflicts(p, q), tv.pair_conflicts(q, p))
            self.assertEqual(dist, tv.cyclic_linf_distance(q, p))

    def test_exact_one_passes_and_just_below_fails(self) -> None:
        # Direct-side boundary: max coordinate difference is exactly 1.
        p = (tv.ZERO, tv.ZERO)
        q = (Fraction(1), tv.ZERO)
        self.assertEqual(tv.cyclic_linf_distance(p, q), 1)
        self.assertFalse(tv.pair_conflicts(p, q))
        # Wrap-side boundary: |dx| = 5/2 gives cyclic distance 7/2 - 5/2 = 1.
        qwrap = (Fraction(5, 2), tv.ZERO)
        self.assertEqual(tv.cyclic_linf_distance(p, qwrap), 1)
        self.assertFalse(tv.pair_conflicts(p, qwrap))
        # Just below 1 on both sides fails.
        eps = Fraction(1, 10**9)
        for qbad in (
            (Fraction(1) - eps, tv.ZERO),
            (Fraction(5, 2) + eps, tv.ZERO),
        ):
            dist = tv.cyclic_linf_distance(p, qbad)
            self.assertEqual(dist, Fraction(1) - eps)
            self.assertLess(dist, 1)
            self.assertTrue(tv.pair_conflicts(p, qbad))

    def test_unit_cube_all_pairs_tight_at_one(self) -> None:
        pts = [tuple(Fraction(v) for v in t) for t in product((0, 1), repeat=4)]
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                self.assertEqual(tv.cyclic_linf_distance(pts[i], pts[j]), 1)
                self.assertFalse(tv.pair_conflicts(pts[i], pts[j]))


class TestSchemaAndMetadata(unittest.TestCase):
    def assert_fail(self, obj: object, **kwargs: object) -> tv.VerificationReport:
        rep = tv.verify_witness(obj, **kwargs)
        self.assertFalse(rep.packing_ok)
        self.assertEqual(rep.status, "FAIL")
        self.assertFalse(rep.pairwise_ok)
        self.assertFalse(rep.certifies_improvement)
        self.assertTrue(rep.errors, "expected a non-empty error list")
        return rep

    def test_valid_minimal_witness_passes(self) -> None:
        rep = tv.verify_witness(fixture([["0", "0"], ["1", "0"]], 2), method="brute")
        self.assertTrue(rep.schema_ok)
        self.assertTrue(rep.distinct_ok)
        self.assertTrue(rep.pairwise_ok)
        self.assertTrue(rep.packing_ok)
        self.assertFalse(rep.arithmetic_improvement)
        self.assertFalse(rep.certifies_improvement)
        self.assertEqual(rep.status, "PASS_VALID_NO_IMPROVEMENT")
        self.assertEqual(rep.n_points, 2)
        self.assertEqual(rep.errors, [])
        self.assertIsNotNone(rep.improvement_rhs)
        # Fraction check of reported exact RHS.
        self.assertEqual(
            Fraction(rep.improvement_rhs), Fraction(tv.BASELINE_STRING) ** 2
        )

    def test_missing_fields_and_bad_kind(self) -> None:
        base = fixture([["0", "0"], ["1", "0"]], 2)
        for key in ("witness_id", "kind", "d", "claimed_M", "points", "source"):
            obj = dict(base)
            del obj[key]
            with self.subTest(missing=key):
                self.assert_fail(obj)
        obj = dict(base)
        obj["kind"] = "discrete_z7"
        self.assert_fail(obj)
        obj = dict(base)
        obj["kind"] = None
        self.assert_fail(obj)
        self.assert_fail([])
        self.assert_fail("not an object")
        self.assert_fail(None)

    def test_d_and_claimed_M_types(self) -> None:
        base = fixture([["0", "0"], ["1", "0"]], 2)
        for bad_d in (0, -1, True, False, 2.0, "2", None, [2]):
            obj = dict(base)
            obj["d"] = bad_d
            with self.subTest(bad_d=repr(bad_d)):
                self.assert_fail(obj)
        for bad_m in (-1, True, False, 2.0, "2", None, [2]):
            obj = dict(base)
            obj["claimed_M"] = bad_m
            with self.subTest(bad_m=repr(bad_m)):
                self.assert_fail(obj)

    def test_claimed_M_length_mismatch_and_point_shapes(self) -> None:
        points = [["0", "0"], ["1", "0"]]
        self.assert_fail(fixture(points, 2, claimed_M=1))
        self.assert_fail(fixture(points, 2, claimed_M=3))
        self.assert_fail(fixture(points, 2, claimed_M=2.0))
        # points not a list
        obj = fixture(points, 2)
        obj["points"] = tuple(points)
        self.assert_fail(obj)
        # point not a list
        obj = fixture(points, 2)
        obj["points"] = [tuple(points[0]), ["1", "0"]]
        self.assert_fail(obj)
        # wrong vector length
        rep = self.assert_fail(fixture([["0"], ["1"]], 2))
        self.assertTrue(any("length" in e for e in rep.errors))
        # wrong coordinate types inside a well-shaped point
        for bad in (0.5, True, None, [], {}, "1/0", " 1/2"):
            rep = self.assert_fail(fixture([[bad, "0"]], 2))
            self.assertTrue(rep.errors)

    def test_out_of_range_and_duplicate_spellings(self) -> None:
        for bad in ("7/2", "3500000001/1000000000", "-1/1000000000", "-1/3"):
            with self.subTest(bad=bad):
                self.assert_fail(fixture([[bad, "0"]], 2))
        # Distinct canonical strings that denote the same Fraction.
        rep = self.assert_fail(
            fixture([["1/2", "0"], ["2/4", "0/7"]], 2), method="brute"
        )
        self.assertFalse(rep.distinct_ok)
        self.assertIsNotNone(rep.duplicate)
        assert rep.duplicate is not None
        self.assertEqual(rep.duplicate["indices"], [0, 1])
        rep = self.assert_fail(
            fixture([[0, "0"], ["0", "0/5"]], 2), method="brute"
        )
        self.assertIsNotNone(rep.duplicate)
        # Negative zero is canonically zero too.
        rep = self.assert_fail(
            fixture([["-0/7", "0"], ["0", "0"]], 2), method="brute"
        )
        self.assertIsNotNone(rep.duplicate)

    def test_metadata_strictness(self) -> None:
        pts = [["0", "0"], ["1", "0"]]
        obj = fixture(pts, 2)
        del obj["witness_id"]
        del obj["source"]
        self.assert_fail(obj)
        self.assertTrue(tv.verify_witness(obj, require_metadata=False).packing_ok)
        obj = fixture(pts, 2, witness_id="")
        self.assert_fail(obj)
        obj = fixture(pts, 2)
        obj["witness_id"] = 7
        self.assert_fail(obj)
        obj = fixture(pts, 2)
        obj["source"] = "not an object"
        self.assert_fail(obj)
        obj = fixture(pts, 2)
        obj["notes"] = 123
        self.assert_fail(obj)
        # Extra keys are tolerated for forward compatibility.
        obj = fixture(pts, 2)
        obj["extra_provenance"] = {"k": "v"}
        self.assertTrue(tv.verify_witness(obj).packing_ok)

    def test_strict_json_loader(self) -> None:
        with self.assertRaises(ValueError):
            tv._strict_json_loads('{"a": 1, "a": 2}')
        for bad in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}'):
            with self.assertRaises(ValueError):
                tv._strict_json_loads(bad)
        # Floats elsewhere remain valid JSON; coordinate/type checks reject them.
        loaded = tv._strict_json_loads('{"x": 1.0}')
        self.assertIs(type(loaded["x"]), float)
        self.assertEqual(tv._strict_json_loads('{"x": 1}'), {"x": 1})

        with tempfile.TemporaryDirectory(dir=HERE) as td:
            path = Path(td) / "w.json"
            path.write_text('{"a": 1, "a": 2}', encoding="utf-8")
            with self.assertRaises(ValueError):
                tv.load_witness_file(path)
            path.write_text('{"x": NaN}', encoding="utf-8")
            with self.assertRaises(ValueError):
                tv.load_witness_file(path)
            path.write_text("not json", encoding="utf-8")
            with self.assertRaises(ValueError):
                tv.load_witness_file(path)
            rep = tv.verify_witness_file(path)
            self.assertFalse(rep.packing_ok)
            self.assertTrue(rep.errors)
            rep = tv.verify_witness_file(Path(td) / "missing.json")
            self.assertFalse(rep.packing_ok)
            self.assertTrue(any("could not load" in e for e in rep.errors))


class TestImprovementArithmetic(unittest.TestCase):
    def test_baseline_is_exact_decimal_fraction(self) -> None:
        self.assertEqual(tv.BASELINE_STRING, "3.2588407547461085")
        self.assertEqual(
            tv.BASELINE, Fraction(6517681509492217, 2000000000000000)
        )
        self.assertEqual(tv.BASELINE, Fraction("3.2588407547461085"))

    def test_targets_table_exact_thresholds(self) -> None:
        expected_all = [
            4,
            11,
            35,
            113,
            368,
            1198,
            3904,
            12721,
            41455,
            135093,
            440246,
            1434689,
            4675422,
            15236456,
            49653182,
            161811813,
        ]
        for d in range(1, 17):
            with self.subTest(d=d):
                m = expected_all[d - 1]
                rhs = Fraction("3.2588407547461085") ** d
                # Exact least integer strictly greater than the rational power.
                self.assertEqual(m, rhs.numerator // rhs.denominator + 1)
                self.assertFalse(tv.certifies_improvement(m - 1, d))
                self.assertTrue(tv.certifies_improvement(m, d))
                self.assertEqual(tv.improvement_threshold(d), rhs)
        for d, m in TARGET_MINIMAL_M.items():
            self.assertFalse(tv.certifies_improvement(m - 1, d))
            self.assertTrue(tv.certifies_improvement(m, d))

    def test_assignment_exact_inequality(self) -> None:
        for M in (0, 1, 100, 367, 368, 369, 10**6):
            for d in (1, 2, 5, 6, 10, 16):
                self.assertEqual(
                    tv.certifies_improvement(M, d),
                    Fraction(M) > Fraction("3.2588407547461085") ** d,
                )

    def test_non_integer_or_negative_inputs_do_not_certify(self) -> None:
        for M in (-1, True, False, 368.0, "368", None):
            self.assertFalse(tv.certifies_improvement(M, 5))  # type: ignore[arg-type]
        for d in (-1, True, False, 5.0, "5", None):
            self.assertFalse(tv.certifies_improvement(368, d))  # type: ignore[arg-type]

    def test_witness_arithmetic_and_toy_baseline_paths(self) -> None:
        pts = [["0", "0"], ["1", "0"], ["0", "1"]]
        rep = tv.verify_witness(fixture(pts, 2), method="brute")
        self.assertTrue(rep.packing_ok)
        self.assertFalse(rep.arithmetic_improvement)
        self.assertFalse(rep.certifies_improvement)
        self.assertEqual(rep.status, "PASS_VALID_NO_IMPROVEMENT")

        toy = tv.verify_witness(
            fixture(pts, 2), method="brute", baseline=Fraction(1, 1)
        )
        self.assertTrue(toy.packing_ok)
        self.assertTrue(toy.arithmetic_improvement)
        self.assertTrue(toy.certifies_improvement)
        self.assertEqual(toy.status, "PASS_CERTIFIED_IMPROVEMENT")
        self.assertEqual(Fraction(toy.improvement_rhs), 1)

        toy2 = tv.verify_witness(
            fixture(pts, 2), method="brute", baseline=Fraction(10, 1)
        )
        self.assertTrue(toy2.packing_ok)
        self.assertFalse(toy2.certifies_improvement)
        self.assertEqual(toy2.status, "PASS_VALID_NO_IMPROVEMENT")

        # Invalid witness never certifies even if the toy baseline is tiny.
        bad = fixture([["0", "0"], ["1/2", "0"]], 2)
        rep = tv.verify_witness(bad, method="brute", baseline=Fraction(1, 100))
        self.assertFalse(rep.packing_ok)
        self.assertFalse(rep.certifies_improvement)
        self.assertEqual(rep.status, "FAIL")
        self.assertIsNotNone(rep.conflict)
        assert rep.conflict is not None
        self.assertEqual(Fraction(rep.conflict["distance"]), Fraction(1, 2))


class TestPairStrategies(unittest.TestCase):
    def test_cross_validate_random_sets(self) -> None:
        rng = random.Random(20261221)
        for trial in range(120):
            d = rng.randint(1, 4)
            n = rng.randint(2, 18)
            den = rng.choice([1, 2, 3, 4, 6, 7, 12, 20])
            pts = [
                tuple(
                    Fraction(rng.randrange(0, 7 * den - 1), 2 * den)
                    for _ in range(d)
                )
                for _ in range(n)
            ]
            bc, _ = tv._brute_conflict(pts)
            for leaf_size in (1, 2, 4, 16, 24):
                kc, km = tv._kdtree_conflict(pts, d, leaf_size)
                self.assertEqual(
                    bc is None,
                    kc is None,
                    msg="trial=%d d=%d n=%d leaf=%d bc=%r kc=%r"
                    % (trial, d, n, leaf_size, bc, kc),
                )
                if kc is not None:
                    self.assertLess(kc[2], 1)
                    self.assertTrue(tv.pair_conflicts(pts[kc[0]], pts[kc[1]]))
                self.assertIn("nodes_visited", km)
                self.assertIn("pair_checks", km)
            cc, cm = tv._cellhash_conflict(pts, d)
            self.assertEqual(bc is None, cc is None)
            if cc is not None:
                self.assertLess(cc[2], 1)
                self.assertTrue(tv.pair_conflicts(pts[cc[0]], pts[cc[1]]))
            self.assertIn("cell_probes", cm)
            # Brute oracle min distance agrees with pair_conflicts on every pair.
            min_dist = min(
                tv.cyclic_linf_distance(pts[i], pts[j])
                for i in range(n)
                for j in range(i + 1, n)
            )
            self.assertEqual(bc is None, min_dist >= 1)

    def test_near_boundary_candidate_sets(self) -> None:
        eps = Fraction(1, 10**9)
        # (0,0) versus exact-distance-1 and just-below points.
        boundary = [
            (tv.ZERO, tv.ZERO),
            (Fraction(1), tv.ZERO),
            (Fraction(5, 2), tv.ZERO),
            (Fraction(1) - eps, tv.ZERO),
            (Fraction(5, 2) + eps, tv.ZERO),
        ]
        for i in range(len(boundary)):
            for j in range(i + 1, len(boundary)):
                pair = [boundary[i], boundary[j]]
                dist = tv.cyclic_linf_distance(*pair)
                expected_conflict = dist < 1
                for method, fn in (
                    ("brute", lambda: tv._brute_conflict(pair)[0]),
                    ("kdtree", lambda: tv._kdtree_conflict(pair, 2, 1)[0]),
                    ("cellhash", lambda: tv._cellhash_conflict(pair, 2)[0]),
                ):
                    with self.subTest(i=i, j=j, method=method):
                        got = fn()
                        self.assertEqual(got is not None, expected_conflict)
                        if got is not None:
                            self.assertEqual(got[2], dist)

    def test_valid_grid_packings_and_all_methods(self) -> None:
        values = [Fraction(0), Fraction(7, 6), Fraction(7, 3)]
        for d in (1, 2, 3, 4):
            pts_raw = grid_packing(d, values)
            pts = [tuple(Fraction(x) for x in p) for p in pts_raw]
            for method in ("brute", "kdtree", "cellhash"):
                with self.subTest(d=d, method=method):
                    rep = tv.verify_witness(
                        fixture(pts_raw, d), method=method
                    )
                    self.assertTrue(rep.packing_ok)
                    self.assertEqual(rep.n_points, 3**d)
                    self.assertEqual(rep.status, "PASS_VALID_NO_IMPROVEMENT")
            # All pairwise distances are at least 7/6 >= 1.
            for i in range(len(pts)):
                for j in range(i + 1, len(pts)):
                    self.assertGreaterEqual(
                        tv.cyclic_linf_distance(pts[i], pts[j]), Fraction(7, 6)
                    )

    def test_perturbed_rational_grid_valid_and_conflict_injection(self) -> None:
        for d in (1, 2, 3, 4):
            pts_raw = perturbed_grid_packing(d)
            for method in ("brute", "kdtree", "cellhash"):
                with self.subTest(d=d, method=method):
                    rep = tv.verify_witness(fixture(pts_raw, d), method=method)
                    self.assertTrue(rep.packing_ok)
                    self.assertEqual(rep.n_points, 3**d)
                    self.assertFalse(rep.arithmetic_improvement)

        # Inject a near-conflict into the perturbed d=4 packing.
        bad = [row[:] for row in perturbed_grid_packing(4)]
        p0 = [Fraction(x) for x in bad[0]]
        bad[1] = [str(p0[k] + Fraction(1, 10**9 + 7)) for k in range(4)]
        for method in ("brute", "kdtree", "cellhash"):
            with self.subTest(injected_method=method):
                rep = tv.verify_witness(fixture(bad, 4), method=method)
                self.assertFalse(rep.packing_ok)
                assert rep.conflict is not None
                self.assertEqual(
                    Fraction(rep.conflict["distance"]),
                    Fraction(1, 10**9 + 7),
                )

    def test_larger_synthetic_packings_kdtree(self) -> None:
        # d=5 M=243: compare kdtree against brute oracle.
        values = [Fraction(0), Fraction(7, 6), Fraction(7, 3)]
        pts_raw = grid_packing(5, values)
        rep_kd = tv.verify_witness(fixture(pts_raw, 5), method="kdtree")
        rep_br = tv.verify_witness(fixture(pts_raw, 5), method="brute")
        self.assertTrue(rep_kd.packing_ok)
        self.assertTrue(rep_br.packing_ok)
        self.assertEqual(rep_kd.pair_method, "kdtree")
        self.assertEqual(rep_br.pair_method, "brute")

        # d=5 perturbed (varied denominators): kdtree vs brute.
        pts5 = perturbed_grid_packing(5)
        self.assertTrue(tv.verify_witness(fixture(pts5, 5), method="kdtree").packing_ok)
        self.assertTrue(tv.verify_witness(fixture(pts5, 5), method="brute").packing_ok)

        # d=6 M=729: kdtree only (brute is exercised at smaller sizes).
        pts6 = grid_packing(6, values)
        rep6 = tv.verify_witness(fixture(pts6, 6), method="kdtree")
        self.assertTrue(rep6.packing_ok)
        self.assertEqual(rep6.n_points, 729)
        self.assertGreater(rep6.pair_metrics["nodes_visited"], 0)


class TestCLI(unittest.TestCase):
    def _run(self, args: list[str]) -> tuple[int, dict[str, object]]:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = tv.main(args)
        return rc, json.loads(buf.getvalue())

    def test_builtin_selftest_cli(self) -> None:
        with tempfile.TemporaryDirectory(dir=HERE) as td:
            out = Path(td) / "selftest.json"
            rc, payload = self._run(["selftest", "--json-out", str(out)])
            self.assertEqual(rc, 0)
            self.assertEqual(payload["selftest"], "PASS")
            self.assertGreaterEqual(payload["cases_passed"], 100)
            saved = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(saved["selftest"], "PASS")
            self.assertEqual(saved["cases_passed"], payload["cases_passed"])

    def test_check_cli_valid_invalid_and_improvement_flag(self) -> None:
        with tempfile.TemporaryDirectory(dir=HERE) as td:
            td_path = Path(td)
            good = fixture(
                [["0", "0"], ["1", "0"], ["5/2", "0"], ["0", "1"]], 2
            )
            good_path = td_path / "good.json"
            good_path.write_text(json.dumps(good), encoding="utf-8")
            rc, payload = self._run(["check", str(good_path)])
            self.assertEqual(rc, 0)
            self.assertEqual(payload["status"], "PASS_VALID_NO_IMPROVEMENT")
            rc, payload = self._run(
                ["check", str(good_path), "--require-improvement"]
            )
            self.assertEqual(rc, 1)
            self.assertEqual(payload["status"], "PASS_VALID_NO_IMPROVEMENT")

            bad = fixture([["0", "0"], ["1/2", "0"]], 2)
            bad_path = td_path / "bad.json"
            bad_path.write_text(json.dumps(bad), encoding="utf-8")
            rc, payload = self._run(["check", str(bad_path)])
            self.assertEqual(rc, 1)
            self.assertEqual(payload["status"], "FAIL")

            no_meta = fixture([["0", "0"], ["1", "0"]], 2)
            del no_meta["witness_id"]
            del no_meta["source"]
            no_meta_path = td_path / "nometa.json"
            no_meta_path.write_text(json.dumps(no_meta), encoding="utf-8")
            rc, payload = self._run(["check", str(no_meta_path)])
            self.assertEqual(rc, 1)
            rc, payload = self._run(
                ["check", str(no_meta_path), "--allow-missing-metadata"]
            )
            self.assertEqual(rc, 0)
            self.assertTrue(payload["packing_ok"])

            bad_json = td_path / "nan.json"
            bad_json.write_text('{"x": NaN}', encoding="utf-8")
            rc, payload = self._run(["check", str(bad_json)])
            self.assertEqual(rc, 1)
            self.assertEqual(payload["status"], "FAIL")


if __name__ == "__main__":
    unittest.main(verbosity=2)
