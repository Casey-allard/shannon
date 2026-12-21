#!/usr/bin/env python3
"""Exact unit tests for snap.py (passing fixtures + intentionally failing ones).

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_snap.py -v
"""
import math
import sys
import unittest
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))

import numpy as np  # noqa: E402
import snap  # noqa: E402
import pod2_exact  # noqa: E402

SEED_D5 = HERE.parents[4] / "seeds" / "d5_M367.txt"
T = Fraction(7, 2)


class TestExactMargin(unittest.TestCase):
    def test_passing_unit_square(self):
        pts = [[0, 0], [1, 0], [0, 1], [1, 1]]
        ex = snap.exact_margin(pts)
        self.assertTrue(ex["ok"])
        self.assertEqual(ex["min_sep"], Fraction(1))
        self.assertEqual(ex["min_margin"], Fraction(0))
        self.assertEqual(ex["n"], 4)
        self.assertEqual(ex["d"], 2)

    def test_exact_fraction_and_string_inputs(self):
        pts = [["0", "0"], ["3/2", "0"], ["0", "3/2"], ["3/2", "3/2"]]
        ex = snap.exact_margin(pts)
        # 1.5 apart ; 3.5 - 1.5 = 2.0 ; cyclic distance = min(1.5, 2.0) = 3/2
        self.assertTrue(ex["ok"])
        self.assertEqual(ex["min_sep"], Fraction(3, 2))

    def test_failing_near_conflict(self):
        # Intentionally failing fixture: 1 - 1/100 cyclic distance.
        pts = [[0, 0], [Fraction(99, 100), 0]]
        ex = snap.exact_margin(pts)
        self.assertFalse(ex["ok"])
        self.assertEqual(ex["min_sep"], Fraction(99, 100))
        self.assertEqual(ex["min_margin"], Fraction(-1, 100))
        self.assertEqual(ex["pair"], [0, 1])

    def test_failing_duplicate_and_range(self):
        ex = snap.exact_margin([[0, 0], [0, 0]])
        self.assertFalse(ex["ok"])
        self.assertEqual(ex["min_sep"], Fraction(0))
        with self.assertRaises(ValueError):
            snap.exact_margin([[Fraction(7, 2), 0]])
        with self.assertRaises(ValueError):
            snap.exact_margin([[-1, 0]])

    def test_certified_float_bound(self):
        pts = [[0.0, 0.0], [1.2, 0.0], [0.0, 1.2], [1.2, 1.2]]
        cf = snap.certified_float_margin(pts)
        self.assertGreater(cf["eps_certified_lower"], 0.199)
        self.assertEqual(cf["float_vs_exact_gap"], 0.0)
        cf2 = snap.certified_float_margin([[0.0, 0.0], [0.999, 0.0]])
        self.assertLess(cf2["eps_certified_lower"], 0.0)


class TestRoundingSnap(unittest.TestCase):
    def _jittered_config(self):
        rng = np.random.default_rng(12345)
        grid = [0.0, 1.2, 2.4]
        base = np.array([(x, y, z) for x in grid for y in grid for z in grid],
                        dtype=float)
        jit = rng.uniform(-0.02, 0.02, size=base.shape)
        return np.mod(base + jit, 3.5)

    def test_rounding_guarantee_passes(self):
        pts = self._jittered_config()
        ex = snap.exact_margin(pts)
        self.assertGreater(ex["min_margin"], Fraction(1, 100))
        sn = snap.snap_round_to_exact(pts, Q0=2, auto_start=False)
        self.assertTrue(sn["ok"])
        self.assertTrue(sn["verify"]["ok"])
        self.assertGreaterEqual(sn["verify"]["min_sep"], Fraction(1))
        self.assertEqual(sn["attempts"][-1]["ok"], True)
        for a in sn["attempts"][:-1]:
            self.assertFalse(a["ok"])
        # explicit guarantee: Q >= ceil_even(1/eps) must pass
        G = sn["guaranteed_Q"]
        self.assertIsNotNone(G)
        self.assertEqual(G % 2, 0)
        self.assertGreaterEqual(Fraction(G), Fraction(1) / ex["min_margin"])
        Yg = snap.round_points_to_grid(pts, G)
        vg = snap.verify_grid(Yg, G)
        self.assertTrue(vg["ok"])
        # auto_start mode also passes and verifies
        sn2 = snap.snap_round_to_exact(pts, auto_start=True)
        self.assertTrue(sn2["ok"])
        self.assertLessEqual(len(sn2["attempts"]), len(sn["attempts"]) + 1)

    def test_round_grid_exact_distance(self):
        # x=0.25, 1.25, 2.25 at Q=4 -> integers 1,5,9 on P=14, cyclic sep 4 == Q
        pts = [[0.25, 0.0], [1.25, 0.0], [2.25, 0.0]]
        Y = snap.round_points_to_grid(pts, 4)
        self.assertEqual(Y.tolist(), [[1, 0], [5, 0], [9, 0]])
        v = snap.verify_grid(Y, 4)
        self.assertTrue(v["ok"])
        self.assertEqual(v["min_sep"], Fraction(1))

    def test_odd_Q_rejected(self):
        with self.assertRaises(ValueError):
            snap.round_points_to_grid([[0, 0]], 3)
        with self.assertRaises(ValueError):
            snap.verify_grid([[0, 0]], 3)

    def test_failing_not_separated_fixture(self):
        # Intentionally failing fixture: 0.5 and 0 are 0.5 apart on every grid.
        pts = [[0.0, 0.0], [0.5, 0.0]]
        ex = snap.exact_margin(pts)
        self.assertFalse(ex["ok"])
        self.assertEqual(ex["min_sep"], Fraction(1, 2))
        sn = snap.snap_round_to_exact(pts, Q0=2, max_iters=4)
        self.assertFalse(sn["ok"])
        self.assertEqual(len(sn["attempts"]), 4)
        # verify_grid itself reports conflict
        v = snap.verify_grid([[0, 0], [1, 0]], 2)
        self.assertFalse(v["ok"])
        self.assertIn("conflict", v["reason"])

    def test_verify_grid_out_of_range_fixture(self):
        v = snap.verify_grid([[0, 0], [7, 0]], 2)
        self.assertFalse(v["ok"])
        self.assertIn("outside", v["reason"])


class TestPatternLP(unittest.TestCase):
    def test_pattern_and_lp_recover(self):
        pts = [[0.0, 0.0], [1.2, 0.0], [0.0, 1.2], [1.2, 1.2]]
        pat = snap.separation_pattern(pts)
        self.assertEqual(len(pat["pattern"]), 6)
        self.assertEqual(pat["P"], 7 * pat["L"] // 2)
        lp = snap.solve_separation_lp(pts)
        self.assertTrue(lp["ok"])
        self.assertGreater(lp["max_margin_float"], 1.0)
        rec = snap.recover_rational_from_lp(lp["y_float"], 4, 2)
        self.assertTrue(rec["ok"])
        self.assertGreaterEqual(rec["exact_margin"], Fraction(1))
        # full convenience path on exact rational input
        out = snap.lp_and_recover([[Fraction(0), Fraction(0)],
                                   [Fraction(6, 5), Fraction(0)],
                                   [Fraction(0), Fraction(6, 5)],
                                   [Fraction(6, 5), Fraction(6, 5)]])
        self.assertTrue(out["recovered"]["ok"])
        self.assertGreaterEqual(out["recovered"]["exact_margin"], Fraction(1))

    def test_failing_rationalization_fixture(self):
        # Intentionally failing fixture: LP float candidate is not separated.
        rec = snap.recover_rational_from_lp([0.0, 0.0, 0.5, 0.0], 2, 2,
                                            denom_bounds=(4, 16, 256))
        self.assertFalse(rec["ok"])

    def test_pattern_exact_margin(self):
        pts = [[0, 0], [Fraction(3, 2), 0]]
        pat = snap.separation_pattern(pts)
        y = [[Fraction(0), Fraction(0)], [Fraction(5, 4), 0]]
        lo, hi = snap.pattern_exact_margin(y, pat["pattern"])
        self.assertEqual(lo, Fraction(5, 4))
        self.assertEqual(hi, Fraction(5, 4))


class TestMILP(unittest.TestCase):
    def test_milp_feasible_d2_m4_q2(self):
        m = snap.milp_pack(2, 4, 2, time_limit=20)
        self.assertTrue(m["ok"], m)
        self.assertEqual(m["n_binary"], 4 * 2 * 4 * 3 // 2)
        self.assertTrue(m["verify"]["ok"])
        self.assertEqual(m["integrality_residual"], 0.0)
        self.assertEqual(len(m["Y"]), 4)

    def test_milp_d2_m6_q2(self):
        m = snap.milp_pack(2, 6, 2, time_limit=20)
        self.assertTrue(m["ok"], m)
        self.assertGreaterEqual(m["verify"]["min_sep"], Fraction(1))

    def test_milp_positive_margin_1d(self):
        # d=1, Q=6, P=21: 3 points at 0,7,14 have exact cyclic sep 7/6 > 1.
        m = snap.milp_pack(1, 3, 6, target_sep=7, time_limit=10)
        self.assertTrue(m["ok"], m)
        self.assertGreaterEqual(m["verify"]["min_sep"], Fraction(7, 6))

    def test_milp_infeasible_fixture_d1_m4_q2(self):
        # Intentionally infeasible: max 3 points on Z_7 with cyclic sep >= 2.
        m = snap.milp_pack(1, 4, 2, time_limit=20)
        self.assertFalse(m["ok"])
        self.assertTrue(m["infeasible_certified"])
        self.assertEqual(m["status"], 2)

    def test_milp_bad_target_fixture(self):
        m = snap.milp_pack(1, 2, 2, target_sep=4, time_limit=5)
        self.assertFalse(m["ok"])
        self.assertEqual(m["status"], "bad_target")


class TestRealSeedAndWitness(unittest.TestCase):
    def test_mapped_d5_seed_exact_snap_and_tool_verify(self):
        raw = pod2_exact.load_points_txt(str(SEED_D5), d=5)
        self.assertEqual(len(raw), 367)
        # mapped rational points x/2 as exact Fractions
        pts_exact = [[Fraction(v, 2) for v in row] for row in raw]
        ex = snap.exact_margin(pts_exact)
        self.assertTrue(ex["ok"])
        self.assertEqual(ex["min_sep"], Fraction(1))
        self.assertEqual(ex["L"], 2)
        # float version: exact dyadic margin still 1
        pts_float = np.array(raw, dtype=float) / 2.0
        exf = snap.exact_margin(pts_float)
        self.assertTrue(exf["ok"])
        self.assertEqual(exf["min_sep"], Fraction(1))
        sn = snap.snap_round_to_exact(pts_float, Q0=2, auto_start=False)
        self.assertTrue(sn["ok"])
        self.assertEqual(sn["Q"], 2)
        self.assertEqual(len(sn["attempts"]), 1)
        w = snap.grid_witness(sn["Y"], sn["Q"], 5,
                              "test-mapped-d5-M367",
                              "mapped seed x/2, Q=2")
        self.assertEqual(w["kind"], "continuous_torus")
        self.assertEqual(w["claimed_M"], 367)
        self.assertEqual(len(w["points"]), 367)
        # independent shared tool exact verification on the string witness
        v = pod2_exact.verify_torus(w["points"], 5)
        self.assertTrue(v["ok"], v)
        self.assertEqual(v["min_sep"], "1")
        cb = pod2_exact.check_bound(367, 5)
        self.assertFalse(cb["beats_certified_baseline"])
        self.assertFalse(cb["meets_threshold"])
        self.assertEqual(cb["threshold_d"], 368)

    def test_witness_failing_fixture_rejected_by_tool(self):
        # Intentionally bad witness: points too close.
        w = {"witness_id": "bad", "kind": "continuous_torus", "d": 2,
             "claimed_M": 2, "points": [["0", "0"], ["1/2", "0"]],
             "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w13",
                        "method": "intentional bad fixture"}}
        v = pod2_exact.verify_torus(w["points"], 2)
        self.assertFalse(v["ok"])
        self.assertIn("conflict", v["reason"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
