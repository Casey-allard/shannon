#!/usr/bin/env python3
"""Deterministic self-tests for rational_farkas_proto.py.

Every test is exact (Fraction / int).  No floats, no external packages, no
randomness without a fixed seed.  Run with:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      test_rational_farkas_proto.py -v
"""

from __future__ import annotations

from fractions import Fraction
import json
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rational_farkas_proto as P  # noqa: E402


def F(x):
    return Fraction(x)


def mat_mul(A, B):
    m = len(A)
    k = len(B)
    n = len(B[0]) if k else 0
    out = [[Fraction(0)] * n for _ in range(m)]
    for i in range(m):
        for t in range(k):
            if A[i][t] == 0:
                continue
            for j in range(n):
                out[i][j] += A[i][t] * B[t][j]
    return out


def transpose(A):
    if not A:
        return []
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def diag_mat(d):
    return [[Fraction(d[i]) if i == j else Fraction(0) for j in range(len(d))]
            for i in range(len(d))]


def psd_from_factor(L, D):
    """A = L diag(D) L^T with L n x r and D length r."""
    Lf = [[Fraction(x) for x in row] for row in L]
    Df = [Fraction(x) for x in D]
    LD = [[Lf[i][k] * Df[k] for k in range(len(Df))] for i in range(len(Lf))]
    return mat_mul(LD, transpose(Lf))


class TestParsing(unittest.TestCase):
    def test_parse_valid_forms(self):
        cases = [
            (0, Fraction(0)),
            (5, Fraction(5)),
            (-3, Fraction(-3)),
            ("0", Fraction(0)),
            ("7", Fraction(7)),
            ("+7", Fraction(7)),
            ("-7", Fraction(-7)),
            ("3/4", Fraction(3, 4)),
            ("-7/3", Fraction(-7, 3)),
            ("+5/2", Fraction(5, 2)),
            (" 6/8 ", Fraction(3, 4)),
            ("01/02", Fraction(1, 2)),
            ("0/5", Fraction(0)),
            (Fraction(2, 5), Fraction(2, 5)),
        ]
        for raw, expected in cases:
            with self.subTest(raw=raw):
                self.assertEqual(P.parse_rational(raw), expected)
                self.assertEqual(
                    P.parse_rational(P.format_fraction(expected)), expected
                )

    def test_format_fraction(self):
        self.assertEqual(P.format_fraction(Fraction(0)), "0")
        self.assertEqual(P.format_fraction(Fraction(2, 1)), "2")
        self.assertEqual(P.format_fraction(Fraction(-2, 1)), "-2")
        self.assertEqual(P.format_fraction(Fraction(2, 3)), "2/3")
        self.assertEqual(P.format_fraction(Fraction(-2, 3)), "-2/3")

    def test_parse_rejects_invalid(self):
        bad = [
            True,
            False,
            1.5,
            0.0,
            "1/0",
            "1/-2",
            "1/-0",
            "1/+2",
            "1/2/3",
            "",
            "   ",
            "abc",
            "1.5",
            "1e3",
            "1 / 2",
            "1/ 2",
            "+",
            "-",
            "1/",
            "/2",
            "1/2x",
            "0x10",
            "nan",
            "inf",
            None,
            [1],
            Fraction(1, 2).__class__,  # type object, not a value
        ]
        for raw in bad:
            with self.subTest(raw=raw):
                with self.assertRaises(P.RationalFormatError):
                    P.parse_rational(raw)

    def test_rational_from_parts(self):
        self.assertEqual(P.rational_from_parts(2, 4), Fraction(1, 2))
        self.assertEqual(P.rational_from_parts(-3, 1), Fraction(-3))
        for num, den in [(1, 0), (1, -1), (1, -7), (0, 0)]:
            with self.subTest(num=num, den=den):
                with self.assertRaises(P.RationalFormatError):
                    P.rational_from_parts(num, den)
        with self.assertRaises(P.RationalFormatError):
            P.rational_from_parts(True, 2)
        with self.assertRaises(P.RationalFormatError):
            P.rational_from_parts(1, True)
        with self.assertRaises(P.RationalFormatError):
            P.rational_from_parts(1.0, 2)
        with self.assertRaises(P.RationalFormatError):
            P.rational_from_parts(1, 2.0)

    def test_parse_vector_and_matrix(self):
        self.assertEqual(
            P.parse_rational_vector(["1/2", 3, "-4/5"]),
            [Fraction(1, 2), Fraction(3), Fraction(-4, 5)],
        )
        with self.assertRaises(P.RationalFormatError):
            P.parse_rational_vector("1/2")
        with self.assertRaises(P.RationalFormatError):
            P.parse_rational_vector(["1/2", 1.0])

        self.assertEqual(
            P.parse_rational_matrix([[1, "1/2"], ["1/2", 2]], square=True, symmetric=True),
            [[Fraction(1), Fraction(1, 2)], [Fraction(1, 2), Fraction(2)]],
        )
        # Empty matrices are accepted as 0x0.
        self.assertEqual(P.parse_rational_matrix([], square=True, symmetric=True), [])
        with self.assertRaises(P.RationalFormatError):  # ragged
            P.parse_rational_matrix([[1, 2], [3]])
        with self.assertRaises(P.RationalFormatError):  # non-square
            P.parse_rational_matrix([[1, 2, 3], [4, 5, 6]], square=True)
        with self.assertRaises(P.RationalFormatError):  # nonsymmetric
            P.parse_rational_matrix([[1, 2], [3, 4]], square=True, symmetric=True)
        with self.assertRaises(P.RationalFormatError):  # bool entry
            P.parse_rational_matrix([[True, 0], [0, 1]], square=True, symmetric=True)
        with self.assertRaises(P.RationalFormatError):  # float entry
            P.parse_rational_matrix([[0.5, 0], [0, 1]], square=True, symmetric=True)

    def test_object_parsing_ragged(self):
        self.assertEqual(P.parse_rational_object(["1/2", 3]), [Fraction(1, 2), Fraction(3)])
        self.assertEqual(P.parse_rational_object(4), Fraction(4))
        with self.assertRaises(P.RationalFormatError):
            P.parse_rational_object([[1, 2], [3]])


class TestPSDDecision(unittest.TestCase):
    KNOWN = [
        # (name, matrix, is_psd, is_pd, inertia (pos,zero,neg), rank)
        ("empty", [], True, True, (0, 0, 0), 0),
        ("zero_1", [[0]], True, False, (0, 1, 0), 0),
        ("pos_1", [[5]], True, True, (1, 0, 0), 1),
        ("neg_1", [[-3]], False, False, (0, 0, 1), 1),
        ("pd_2", [[2, 1], [1, 2]], True, True, (2, 0, 0), 2),
        ("rank1_2", [[1, 1], [1, 1]], True, False, (1, 1, 0), 1),
        ("rank1_2b", [[1, 2], [2, 4]], True, False, (1, 1, 0), 1),
        ("rank1_3", [[1, 2, 3], [2, 4, 6], [3, 6, 9]], True, False, (1, 2, 0), 1),
        ("diag_zero_mid", [[1, 0, 0], [0, 0, 0], [0, 0, 2]], True, False, (2, 1, 0), 2),
        ("zero_first_row", [[0, 0, 0], [0, 2, 1], [0, 1, 2]], True, False, (2, 1, 0), 2),
        ("zero_first_rank1", [[0, 0, 0], [0, 1, 1], [0, 1, 1]], True, False, (1, 2, 0), 1),
        ("psd_singular_a", [[1, 1, 1], [1, 2, 2], [1, 2, 2]], True, False, (2, 1, 0), 2),
        ("psd_singular_b", [[2, 1, 1], [1, 1, 1], [1, 1, 1]], True, False, (2, 1, 0), 2),
        ("indef_2a", [[1, 2], [2, 1]], False, False, (1, 0, 1), 2),
        ("indef_2_zero_diag", [[0, 1], [1, 0]], False, False, (1, 0, 1), 2),
        ("indef_2_diag", [[1, 0], [0, -1]], False, False, (1, 0, 1), 2),
        ("indef_3_a", [[1, 1, 1], [1, 2, 0], [1, 0, 1]], False, False, (2, 0, 1), 3),
        ("indef_3_b", [[1, 2, 3], [2, 5, 4], [3, 4, 9]], False, False, (2, 0, 1), 3),
        ("rational_pd", [["1/2", "1/3"], ["1/3", "1/4"]], True, True, (2, 0, 0), 2),
        ("rational_psd_sing", [["1/2", "1/3"], ["1/3", "2/9"]], True, False, (1, 1, 0), 1),
    ]

    def test_known_matrices(self):
        for name, A, is_psd, is_pd, inertia, rank in self.KNOWN:
            with self.subTest(name=name):
                res = P.psd_decide(A)
                self.assertEqual(res.is_psd, is_psd)
                self.assertEqual(res.is_pd, is_pd)
                self.assertEqual((res.positive, res.zero, res.negative), inertia)
                self.assertEqual(res.rank, rank)
                inert = P.symmetric_inertia(A)
                self.assertEqual(
                    (inert.positive, inert.zero, inert.negative), inertia
                )
                self.assertEqual(inert.positive + inert.zero + inert.negative, len(A))
                self.assertEqual(P.psd_via_principal_minors(A), is_psd)
                # The second pivot rule must agree on the decision and inertia.
                res_first = P.psd_decide(A, pivot_rule="first")
                self.assertEqual(res_first.is_psd, is_psd)
                self.assertEqual(
                    (res_first.positive, res_first.zero, res_first.negative),
                    inertia,
                )
                if is_psd:
                    self.assertIsNotNone(res.L)
                    self.assertIsNotNone(res.D_diag)
                    self.assertTrue(all(d >= 0 for d in res.D_diag))
                    fac = P.verify_factorization(A, res.L, D_diag=res.D_diag)
                    self.assertTrue(fac.ok, fac.reason)
                    self.assertEqual(fac.max_abs_residual, Fraction(0))
                else:
                    self.assertIsNotNone(res.witness)
                    self.assertEqual(len(res.witness), len(A))
                    qv = P.quadratic_form(A, res.witness)
                    self.assertEqual(qv, res.witness_quadratic_value)
                    self.assertLess(qv, 0)

    def test_zero_pivot_semidefinite_cases(self):
        # PSD matrix whose first diagonal entry is zero: the zero row/col is
        # skipped and the remainder is positive definite.
        A = [[0, 0, 0, 0], [0, 3, 1, 0], [0, 1, 2, 0], [0, 0, 0, 0]]
        res = P.psd_decide(A)
        self.assertTrue(res.is_psd)
        self.assertFalse(res.is_pd)
        self.assertEqual((res.positive, res.zero, res.negative), (2, 2, 0))
        self.assertEqual(res.rank, 2)
        self.assertTrue(P.verify_factorization(A, res.L, D_diag=res.D_diag).ok)

        # Zero diagonal plus nonzero off-diagonal must be rejected with an
        # explicit rational negative-curvature witness.
        B = [[0, "1/3", 0], ["1/3", 0, 0], [0, 0, 2]]
        res_b = P.psd_decide(B)
        self.assertFalse(res_b.is_psd)
        self.assertEqual(res_b.negative, 1)
        self.assertEqual(P.quadratic_form(B, res_b.witness), Fraction(-2, 3))
        self.assertEqual(res_b.witness_quadratic_value, Fraction(-2, 3))

    def test_nonpsd_witness_direct_naive_sum(self):
        A = [[1, 2, 3], [2, 5, 4], [3, 4, 9]]
        res = P.psd_decide(A)
        self.assertFalse(res.is_psd)
        x = res.witness
        n = len(A)
        naive = Fraction(0)
        for i in range(n):
            for j in range(n):
                naive += x[i] * Fraction(A[i][j]) * x[j]
        self.assertEqual(naive, res.witness_quadratic_value)
        self.assertLess(naive, 0)

    def test_pivot_rule_first_matches_max_diag(self):
        rng = random.Random(0xD1CE)
        for n in range(1, 5):
            for _ in range(20):
                A = [[0] * n for _ in range(n)]
                for i in range(n):
                    for j in range(i, n):
                        v = rng.randint(-2, 2)
                        A[i][j] = v
                        A[j][i] = v
                r1 = P.psd_decide(A, pivot_rule="max_diag")
                r2 = P.psd_decide(A, pivot_rule="first")
                self.assertEqual(r1.is_psd, r2.is_psd)
                self.assertEqual(
                    (r1.positive, r1.zero, r1.negative),
                    (r2.positive, r2.zero, r2.negative),
                )

    def test_exhaustive_small_symmetric_against_principal_minors(self):
        # Exhaustive 2x2 and 3x3 matrices over {-1,0,1}, plus 4x4 sampled.
        import itertools
        for n, vals, limit in [(1, [-1, 0, 1], None), (2, [-1, 0, 1], None),
                               (3, [-1, 0, 1], None)]:
            pairs = [(i, j) for i in range(n) for j in range(i, n)]
            for tup in itertools.product(vals, repeat=len(pairs)):
                A = [[0] * n for _ in range(n)]
                for (i, j), v in zip(pairs, tup):
                    A[i][j] = v
                    A[j][i] = v
                res = P.psd_decide(A)
                self.assertEqual(res.is_psd, P.psd_via_principal_minors(A), msg=str(A))
                inert = P.symmetric_inertia(A)
                self.assertEqual(
                    (res.positive, res.zero, res.negative),
                    (inert.positive, inert.zero, inert.negative),
                )

    def test_random_symmetric_against_principal_minors(self):
        rng = random.Random(20261221)
        for n in range(0, 5):
            for trial in range(25):
                A = [[0] * n for _ in range(n)]
                for i in range(n):
                    for j in range(i, n):
                        v = rng.randint(-3, 3)
                        A[i][j] = v
                        A[j][i] = v
                res = P.psd_decide(A)
                inert = P.symmetric_inertia(A)
                self.assertEqual(res.is_psd, P.psd_via_principal_minors(A), msg=f"{trial}:{A}")
                self.assertEqual(
                    (res.positive, res.zero, res.negative),
                    (inert.positive, inert.zero, inert.negative),
                )
                self.assertEqual(inert.positive + inert.zero + inert.negative, n)
                self.assertEqual(res.is_pd, res.is_psd and res.zero == 0)
                if not res.is_psd:
                    self.assertLess(P.quadratic_form(A, res.witness), 0)

    def test_generated_psd_factorizations(self):
        rng = random.Random(0x5EED)
        for case in range(20):
            n = rng.randint(1, 4)
            m = rng.randint(1, n)
            L = [[0] * m for _ in range(n)]
            for i in range(n):
                if i < m:
                    L[i][i] = 1
                for j in range(min(i, m)):
                    L[i][j] = rng.randint(-2, 2)
            D = [rng.choice([0, 1, 2, 3]) for _ in range(m)]
            A = psd_from_factor(L, D)
            expected_rank = sum(1 for d in D if d > 0)
            res = P.psd_decide(A)
            self.assertTrue(res.is_psd, msg=f"case {case}")
            self.assertEqual(res.rank, expected_rank, msg=f"case {case}")
            self.assertTrue(P.psd_via_principal_minors(A))
            fac = P.verify_factorization(A, L, D_diag=D)
            self.assertTrue(fac.ok, fac.reason)
            fac2 = P.verify_factorization(A, res.L, D_diag=res.D_diag)
            self.assertTrue(fac2.ok, fac2.reason)

    def test_det_exact(self):
        self.assertEqual(P.det_exact([]), Fraction(1))
        self.assertEqual(P.det_exact([[5]]), Fraction(5))
        self.assertEqual(P.det_exact([[1, 2], [2, 1]]), Fraction(-3))
        self.assertEqual(P.det_exact([[1, 1], [1, 1]]), Fraction(0))
        self.assertEqual(P.det_exact([[1, 1, 1], [1, 2, 0], [1, 0, 1]]), Fraction(-1))
        self.assertEqual(
            P.det_exact([[2, 0, 0], [0, 3, 0], [0, 0, 4]]), Fraction(24)
        )
        self.assertEqual(
            P.det_exact([["1/2", "1/3"], ["1/3", "1/4"]]), Fraction(1, 72)
        )

    def test_all_principal_minors(self):
        minors = P.all_principal_minors([[2, 1], [1, 2]])
        self.assertEqual(
            minors,
            [((0,), Fraction(2)), ((1,), Fraction(2)), ((0, 1), Fraction(3))],
        )
        self.assertEqual(P.all_principal_minors([]), [])

    def test_verifier_v100_counterexample_matrices(self):
        # Counterexamples found in checks/verify_rational_farkas.py v1.0.0's
        # in-place Schur update (row_i[r] zeroed during the r loop).  Our
        # independent congruence must decide them correctly.
        fp = [[1, 1, 1], [1, 2, 0], [1, 0, 1]]
        r = P.psd_decide(fp)
        self.assertFalse(r.is_psd)
        self.assertEqual((r.positive, r.zero, r.negative), (2, 0, 1))
        self.assertFalse(P.psd_via_principal_minors(fp))
        self.assertLess(P.quadratic_form(fp, r.witness), 0)

        for A in ([[1, 1, 1], [1, 2, 2], [1, 2, 2]],
                  [[2, 1, 1], [1, 1, 1], [1, 1, 1]]):
            with self.subTest(A=A):
                r = P.psd_decide(A)
                self.assertTrue(r.is_psd)
                self.assertEqual((r.positive, r.zero, r.negative), (2, 1, 0))
                self.assertTrue(P.psd_via_principal_minors(A))
                self.assertTrue(P.verify_factorization(A, r.L, D_diag=r.D_diag).ok)


class TestFactorization(unittest.TestCase):
    def test_valid_diagonal_factorizations(self):
        cases = [
            # Y, L, D_diag
            ([[2, 1], [1, 2]], [[1, 0], ["1/2", 1]], ["2", "3/2"]),
            ([[1, 1], [1, 1]], [[1], [1]], ["1"]),
            ([[1, 1], [1, 1]], [[1, 0], [1, 0]], ["1", "0"]),
            ([[1, 1], [1, 3]], [[0, 1], [1, 1]], ["2", "1"]),
            ([[0, 0], [0, 0]], [[0, 0], [0, 0]], ["0", "0"]),
            ([], [], []),
        ]
        for Y, L, D in cases:
            with self.subTest(Y=Y, L=L, D=D):
                r = P.verify_factorization(Y, L, D_diag=D)
                self.assertTrue(r.ok, r.reason)
                self.assertTrue(r.d_psd_ok)
                self.assertTrue(r.identity_ok)
                self.assertEqual(r.max_abs_residual, Fraction(0))

    def test_valid_block_factorizations(self):
        # D = diag(1x1 '2', 2x2 PSD singular [[1,1],[1,1]])
        Y = [[2, 0, 0], [0, 1, 1], [0, 1, 1]]
        L = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        r = P.verify_factorization(Y, L, D_blocks=["2", [[1, 1], [1, 1]]])
        self.assertTrue(r.ok, r.reason)
        self.assertEqual(r.r, 3)
        self.assertEqual(r.d_rank, 2)
        self.assertEqual(r.max_abs_residual, Fraction(0))

        # Non-identity L with a 2x2 PSD block and a scalar block.
        L2 = [[1, 0, 0], [2, 1, 0], [0, 1, 1]]
        blocks = ["1/2", [[1, 1], [1, 1]]]
        # Build D from blocks.
        Db = [[Fraction(0)] * 3 for _ in range(3)]
        Db[0][0] = Fraction(1, 2)
        for i in range(2):
            for j in range(2):
                Db[1 + i][1 + j] = Fraction(1)
        # A = L D L^T
        Y2 = mat_mul(mat_mul(L2, Db), transpose(L2))
        r2 = P.verify_factorization(Y2, L2, D_blocks=blocks)
        self.assertTrue(r2.ok, r2.reason)
        r2b = P.verify_factorization(Y2, L2, D=Db)
        self.assertTrue(r2b.ok, r2b.reason)
        Y2diag = psd_from_factor(L2, [Fraction(1, 2), 1, 1])
        r2c = P.verify_factorization(Y2diag, L2, D_diag=[Fraction(1, 2), 1, 1])
        self.assertTrue(r2c.ok, r2c.reason)

    def test_factorization_accepts_flat_D_as_diagonal(self):
        r = P.verify_factorization(
            [[2, 1], [1, 2]], [[1, 0], ["1/2", 1]], D=["2", "3/2"]
        )
        self.assertTrue(r.ok, r.reason)

    def test_factorization_rejections(self):
        Y = [[2, 1], [1, 2]]
        L = [[1, 0], ["1/2", 1]]
        D = ["2", "3/2"]
        cases = [
            ("wrong_Y", dict(Y=[[2, 1], [1, 3]], L=L, D_diag=D), "identity"),
            ("nonsym_Y", dict(Y=[[2, 1], [0, 2]], L=L, D_diag=D), "format error"),
            ("negative_D", dict(Y=Y, L=L, D_diag=["2", "-3/2"]), "negative"),
            ("wrong_L_shape", dict(Y=Y, L=[[1, 0]], D_diag=D), "shape mismatch"),
            ("too_short_D", dict(Y=Y, L=L, D_diag=["2"]), "shape mismatch"),
            ("indefinite_block", dict(
                Y=Y, L=[[1, 0], [0, 1]], D_blocks=[[[1, 2], [2, 1]]]), "not psd"),
            ("nonsym_block", dict(
                Y=Y, L=[[1, 0], [0, 1]], D_blocks=[[[1, 2], [3, 1]]]), "format error"),
            ("missing_D", dict(Y=Y, L=L), "format error"),
            ("two_D_specs", dict(Y=Y, L=L, D_diag=D, D_blocks=[1, 2]), "format error"),
            ("float_entry", dict(Y=[[2, 1], [1, 2.0]], L=L, D_diag=D), "format error"),
        ]
        for name, kwargs, needle in cases:
            with self.subTest(name=name):
                r = P.verify_factorization(**kwargs)
                self.assertFalse(r.ok)
                self.assertIn(needle, r.reason.lower())

    def test_verify_psd_factor_weights_vectors(self):
        M = [[2, 1], [1, 1]]
        r = P.verify_psd_factor(M, {"weights": ["1", "1"],
                                    "vectors": [["1", "0"], ["1", "1"]]})
        self.assertTrue(r.ok, r.reason)
        self.assertEqual(r.kind, "weights_vectors")
        self.assertEqual(r.terms, 2)
        self.assertEqual(r.max_abs_residual, Fraction(0))

        r_zero = P.verify_psd_factor(
            [[0, 0], [0, 0]], {"weights": ["0"], "vectors": [["1", "2"]]}
        )
        self.assertTrue(r_zero.ok, r_zero.reason)

        bad_cases = [
            ({"weights": ["-1"], "vectors": [["1", "0"]]}, "negative"),
            ({"weights": ["1", "2"], "vectors": [["1", "0"]]}, "mismatch"),
            ({"weights": ["1"], "vectors": [["1"]]}, "length"),
            ({"weights": ["1"], "vectors": [["1", "0"], ["0", "1"]]}, "mismatch"),
            ({"weights": ["1"], "vectors": [["1", "2"]]}, "mismatch"),
            ({"weights": [1.0], "vectors": [["1", "0"]]}, "format error"),
            ({"vectors": [["1", "0"]]}, "unrecognised"),
            ("junk", "must be an object"),
        ]
        for factor, needle in bad_cases:
            with self.subTest(factor=factor):
                r = P.verify_psd_factor(M, factor)
                self.assertFalse(r.ok)
                self.assertIn(needle, r.reason.lower())

        # 1x1 case.
        self.assertTrue(P.verify_psd_factor([[2]], {"weights": ["2"],
                                                    "vectors": [["1"]]}).ok)

    def test_verify_psd_factor_L_D(self):
        M = [[2, 1], [1, 2]]
        r = P.verify_psd_factor(
            M, {"L": [[1, 0], ["1/2", 1]], "D": ["2", "3/2"]}
        )
        self.assertTrue(r.ok, r.reason)
        self.assertEqual(r.kind, "L_D")
        self.assertEqual(r.max_abs_residual, Fraction(0))

        # singular D
        r2 = P.verify_psd_factor(
            [[1, 1], [1, 1]], {"L": [[1, 0], [1, 0]], "D": ["1", "0"]}
        )
        self.assertTrue(r2.ok, r2.reason)

        bad_cases = [
            ({"L": [[1, 0], ["1/2", 1]], "D": ["2", "-3/2"]}, "negative"),
            ({"L": [[1, 0]], "D": ["2", "3/2"]}, "expected square"),
            ({"L": [[1, 0], ["1/2", 1]], "D": ["2"]}, "length"),
            ({"L": [[1, 0], ["1/2", 1]], "D": ["2", "1"]}, "mismatch"),
            ({"L": [[1, 0], ["1/2", "0"]], "D": ["2", 1.0]}, "format error"),
            ({"L": [[1, 0], ["1/2", 1]]}, "unrecognised"),
        ]
        for factor, needle in bad_cases:
            with self.subTest(factor=factor):
                r = P.verify_psd_factor(M, factor)
                self.assertFalse(r.ok)
                self.assertIn(needle, r.reason.lower())


class TestFarkas(unittest.TestCase):
    def test_linear_combination_scalar_vector_matrix(self):
        r = P.check_linear_combination([2, 3], [4, 5], 23)
        self.assertTrue(r.ok)
        self.assertTrue(r.identity_ok)
        self.assertEqual(r.left, (Fraction(23),))
        self.assertEqual(r.max_abs_residual, Fraction(0))

        A1 = [[1, 0], [0, 0]]
        A2 = [[0, 0], [0, 1]]
        r = P.check_linear_combination([2, 3], [A1, A2], [[2, 0], [0, 3]])
        self.assertTrue(r.ok)
        self.assertEqual(r.shape, (2, 2))
        self.assertEqual(r.left, (Fraction(2), Fraction(0), Fraction(0), Fraction(3)))

        # target=None means zero of the matching shape.
        r = P.check_linear_combination([1, -1], [5, 5])
        self.assertTrue(r.ok)
        self.assertEqual(r.target, (Fraction(0),))

        # Explicit scalar 0 broadcasts to a non-scalar zero object.
        r = P.check_linear_combination([1, -1], [A1, A1], 0)
        self.assertTrue(r.ok)
        self.assertEqual(r.shape, (2, 2))

        r = P.check_linear_combination(
            [1, 2], [[1, 2, 3], [4, 5, 6]], [9, 12, 15]
        )
        self.assertTrue(r.ok)
        self.assertEqual(r.shape, (3,))

        r = P.check_linear_combination([1], [2], 3)
        self.assertFalse(r.ok)
        self.assertFalse(r.identity_ok)
        self.assertEqual(r.max_abs_residual, Fraction(1))

        r = P.check_linear_combination([1, -1], [A1, A1], require_nonnegative=True)
        self.assertFalse(r.ok)
        self.assertFalse(r.nonnegative_ok)
        self.assertTrue(r.identity_ok)

        r = P.check_linear_combination([1], [A1, A1], target=None)
        self.assertFalse(r.ok)  # length mismatch
        r = P.check_linear_combination([1], [A1, [1, 0]], target=None)
        self.assertFalse(r.ok)  # shape mismatch among objects
        r = P.check_linear_combination([1], [A1], target=[1, 0])
        self.assertFalse(r.ok)  # target shape mismatch
        r = P.check_linear_combination([1], [1.0], target=1)
        self.assertFalse(r.ok)
        self.assertIn("format error", r.reason)
        r = P.check_linear_combination([1], [[[1, 2], [3]]], target=None)
        self.assertFalse(r.ok)
        self.assertIn("format error", r.reason)

    def test_farkas_identity_relations(self):
        A1 = [[1, 0], [0, 0]]
        A2 = [[0, 0], [0, 1]]
        ys = [2, 3]
        b = [[-2, 0], [0, -3]]
        r = P.check_farkas_identity(ys, [A1, A2], b, relation="sum_eq_neg_b")
        self.assertTrue(r.ok, r.reason)
        self.assertEqual(r.relation, "sum_eq_neg_b")
        self.assertTrue(r.identity_ok)
        self.assertEqual(r.max_abs_residual, Fraction(0))
        self.assertEqual(r.left, (Fraction(2), Fraction(0), Fraction(0), Fraction(3)))
        self.assertEqual(r.target, (Fraction(2), Fraction(0), Fraction(0), Fraction(3)))

        r_b = P.check_farkas_identity(ys, [A1, A2], b, relation="sum_eq_b")
        self.assertFalse(r_b.ok)
        r_bad = P.check_farkas_identity(
            ys, [A1, A2], [[-2, 0], [0, -4]], relation="sum_eq_neg_b"
        )
        self.assertFalse(r_bad.ok)
        self.assertEqual(r_bad.max_abs_residual, Fraction(1))

        r_zero = P.check_farkas_identity([1, -1], [A1, A1], relation="sum_eq_zero")
        self.assertTrue(r_zero.ok)
        r_zero_fail = P.check_farkas_identity(ys, [A1, A2], relation="sum_eq_zero")
        self.assertFalse(r_zero_fail.ok)

        r_signed = P.check_farkas_identity(
            [-1, 1], [A1, A1], relation="sum_eq_zero", require_nonnegative=True
        )
        self.assertFalse(r_signed.ok)
        self.assertTrue(r_signed.identity_ok)
        self.assertFalse(r_signed.nonnegative_ok)
        r_signed_free = P.check_farkas_identity(
            [-1, 1], [A1, A1], relation="sum_eq_zero", require_nonnegative=False
        )
        self.assertTrue(r_signed_free.ok)

        r_unknown = P.check_farkas_identity(ys, [A1, A2], b, relation="nonsense")
        self.assertFalse(r_unknown.ok)
        r_float = P.check_farkas_identity([1.0], [1], -1)
        self.assertFalse(r_float.ok)
        self.assertIn("format error", r_float.reason)
        r_missing_b = P.check_farkas_identity([1], [1], None, relation="sum_eq_neg_b")
        self.assertFalse(r_missing_b.ok)
        self.assertIn("format error", r_missing_b.reason)

    def test_farkas_margin(self):
        r = P.check_farkas_margin([1, 2], [-3, -1])
        self.assertTrue(r.ok)
        self.assertEqual(r.margin, Fraction(5))
        self.assertEqual(r.b_dot_y, Fraction(-5))

        r = P.check_farkas_margin([1], [0])
        self.assertFalse(r.ok)
        self.assertEqual(r.margin, Fraction(0))
        self.assertFalse(r.margin_ok)

        r = P.check_farkas_margin([1], [1])
        self.assertFalse(r.ok)
        self.assertEqual(r.margin, Fraction(-1))

        r = P.check_farkas_margin([-1, 1], [1, -2], require_nonnegative=False)
        self.assertTrue(r.ok)
        self.assertEqual(r.margin, Fraction(3))
        r = P.check_farkas_margin([-1, 1], [1, -2], require_nonnegative=True)
        self.assertFalse(r.ok)
        self.assertFalse(r.nonnegative_ok)

        r = P.check_farkas_margin([1, 2], [-3])
        self.assertFalse(r.ok)
        self.assertIn("length mismatch", r.reason)
        r = P.check_farkas_margin([1.0], [-1])
        self.assertFalse(r.ok)
        self.assertIn("format error", r.reason)
        r = P.check_farkas_margin([1], [True])
        self.assertFalse(r.ok)
        self.assertIn("format error", r.reason)

    def test_farkas_certificate_accepts_and_rejects(self):
        # 1x1 SDP: X >= 0 and <1, X> <= -1 is infeasible; y=1, Y=1 PSD, margin=1.
        r = P.check_farkas_certificate([1], [1], [-1], require_nonnegative_ys=True)
        self.assertTrue(r.ok, r.reason)
        self.assertTrue(r.identity_ok and r.psd_ok and r.margin_ok and r.nonnegative_ok)
        self.assertEqual(r.margin, Fraction(1))
        self.assertIsNone(r.factorization_ok)
        self.assertIsNotNone(r.psd_result)
        self.assertTrue(r.psd_result.is_psd)

        A1 = [[1, 0], [0, 0]]
        A2 = [[0, 0], [0, 1]]
        r = P.check_farkas_certificate(
            ["1/2", 3], [A1, A2], [-1, -1], require_nonnegative_ys=True
        )
        self.assertTrue(r.ok, r.reason)
        self.assertEqual(r.margin, Fraction(7, 2))

        # Explicit Y equal to the exact sum is accepted.
        r = P.check_farkas_certificate(
            ["1/2", 3], [A1, A2], [-1, -1],
            Y=[["1/2", 0], [0, 3]], require_nonnegative_ys=True,
        )
        self.assertTrue(r.ok, r.reason)

        # Explicit Y_factorization (L + D vector, shared verifier shape).
        r = P.check_farkas_certificate(
            ["1/2", 3], [A1, A2], [-1, -1],
            Y_factorization={"L": [[1, 0], [0, 1]], "D": ["1/2", "3"]},
            require_nonnegative_ys=True,
        )
        self.assertTrue(r.ok, r.reason)
        self.assertTrue(r.factorization_ok)
        self.assertIsNotNone(r.factorization_result)
        self.assertTrue(r.factorization_result.ok)

        # Rejections:
        r_wrongY = P.check_farkas_certificate(
            ["1/2", 3], [A1, A2], [-1, -1], Y=[[1, 0], [0, 3]]
        )
        self.assertFalse(r_wrongY.ok)
        self.assertFalse(r_wrongY.identity_ok)
        self.assertTrue(r_wrongY.psd_ok)
        self.assertTrue(r_wrongY.margin_ok)

        r_nonpsd = P.check_farkas_certificate(
            [1], [[[1, 2], [2, 1]]], [-1], require_nonnegative_ys=True
        )
        self.assertFalse(r_nonpsd.ok)
        self.assertFalse(r_nonpsd.psd_ok)
        self.assertEqual(r_nonpsd.margin, Fraction(1))

        r_zero = P.check_farkas_certificate([1], [1], [0], require_nonnegative_ys=True)
        self.assertFalse(r_zero.ok)
        self.assertFalse(r_zero.margin_ok)
        self.assertEqual(r_zero.margin, Fraction(0))

        r_pos = P.check_farkas_certificate([1], [1], [1], require_nonnegative_ys=True)
        self.assertFalse(r_pos.ok)
        self.assertFalse(r_pos.margin_ok)
        self.assertEqual(r_pos.margin, Fraction(-1))

        r_neg_y = P.check_farkas_certificate(
            [-1], [-1], [1], require_nonnegative_ys=True
        )
        self.assertFalse(r_neg_y.ok)
        self.assertFalse(r_neg_y.nonnegative_ok)
        self.assertTrue(r_neg_y.psd_ok)
        self.assertEqual(r_neg_y.margin, Fraction(1))

        r_signed = P.check_farkas_certificate(
            [-1], [-1], [1], require_nonnegative_ys=False
        )
        self.assertTrue(r_signed.ok, r_signed.reason)

        r_badfac = P.check_farkas_certificate(
            ["1/2", 3], [A1, A2], [-1, -1],
            Y_factorization={"L": [[1, 0], [0, 1]], "D": ["1/2", "2"]},
        )
        self.assertFalse(r_badfac.ok)
        self.assertFalse(r_badfac.factorization_ok)
        self.assertFalse(r_badfac.psd_ok)

        r_badfac_shape = P.check_farkas_certificate(
            ["1/2", 3], [A1, A2], [-1, -1],
            Y_factorization={"L": [[1, 0], [0, 1]]},
        )
        self.assertFalse(r_badfac_shape.ok)
        self.assertFalse(r_badfac_shape.factorization_ok)

        r_len = P.check_farkas_certificate([1, 2], [1], [-1])
        self.assertFalse(r_len.ok)
        self.assertIn("length mismatch", r_len.reason)
        r_float = P.check_farkas_certificate([1.0], [1], [-1])
        self.assertFalse(r_float.ok)
        self.assertIn("format error", r_float.reason)
        r_nonsym = P.check_farkas_certificate(
            [1], [[[1, 2], [3, 4]]], [-1]
        )
        self.assertFalse(r_nonsym.ok)
        self.assertIn("format error", r_nonsym.reason)
        r_scalar_ok = P.check_farkas_certificate([1], [1], [-1])
        self.assertTrue(r_scalar_ok.ok, r_scalar_ok.reason)

    def test_farkas_block_system(self):
        blocks = {
            "x": [[[1, 0], [0, 0]], [[0, 0], [0, 0]]],
            "z": [[[0, 0], [0, 0]], [[1, 0], [0, 1]]],
        }
        ys = ["1", "1"]
        rhs = [3, -5]
        free_list = [{"name": "t", "coeffs": [1, -1]}]
        factors = {
            "x": {"weights": ["1"], "vectors": [["1", "0"]]},
            "z": {"weights": ["1", "1"], "vectors": [["1", "0"], ["0", "1"]]},
        }
        r = P.check_farkas_block_system(
            ys, blocks, rhs, free_variables=free_list, psd_factors=factors,
            require_nonnegative_ys=True,
        )
        self.assertTrue(r.ok, r.reason)
        self.assertEqual(r.margin, Fraction(2))
        self.assertEqual(r.dual_objective, Fraction(-2))
        self.assertTrue(r.margin_ok and r.free_ok and r.nonnegative_ok)
        self.assertTrue(r.factor_ok)
        self.assertEqual(r.block_psd, {"x": True, "z": True})
        self.assertEqual(r.free_checks, {"t": Fraction(0)})
        self.assertTrue(r.factor_results["x"].ok)
        self.assertTrue(r.factor_results["z"].ok)

        # Dict form of free_variables and L+D factor for z.
        r2 = P.check_farkas_block_system(
            ys, blocks, rhs,
            free_variables={"t": [1, -1]},
            psd_factors={
                "x": {"L": [[1, 0], [0, 1]], "D": [1, 0]},
                "z": {"L": [[1, 0], [0, 1]], "D": [1, 1]},
            },
            require_nonnegative_ys=True,
        )
        self.assertTrue(r2.ok, r2.reason)
        self.assertTrue(r2.factor_results["z"].ok)

        # No factors is valid; factor_ok stays None.
        r3 = P.check_farkas_block_system(ys, blocks, rhs, free_variables=free_list)
        self.assertTrue(r3.ok, r3.reason)
        self.assertIsNone(r3.factor_ok)
        self.assertIsNone(r3.factor_results)

        # Wrong/missing/extra factors.
        r_missing = P.check_farkas_block_system(
            ys, blocks, rhs, psd_factors={"x": factors["x"]}
        )
        self.assertFalse(r_missing.ok)
        self.assertFalse(r_missing.factor_ok)
        self.assertIn("missing", r_missing.reason)

        r_extra = P.check_farkas_block_system(
            ys, blocks, rhs, psd_factors={**factors, "w": {"weights": [1],
                                                          "vectors": [[1, 0]]}}
        )
        self.assertFalse(r_extra.ok)
        self.assertFalse(r_extra.factor_ok)
        self.assertIn("unknown", r_extra.reason)

        r_wrongfactor = P.check_farkas_block_system(
            ys, blocks, rhs,
            psd_factors={"x": factors["x"],
                         "z": {"weights": ["2"], "vectors": [["1", "0"]]}},
        )
        self.assertFalse(r_wrongfactor.ok)
        self.assertFalse(r_wrongfactor.factor_ok)

        # Wrong free-variable coefficients: y dot coeffs = 1*1 + 1*1 = 2 != 0.
        r_free = P.check_farkas_block_system(
            ys, blocks, rhs, free_variables=[{"name": "t", "coeffs": [1, 1]}]
        )
        self.assertFalse(r_free.ok)
        self.assertFalse(r_free.free_ok)
        self.assertEqual(r_free.free_checks, {"t": Fraction(2)})

        # Non-strict objective: y.rhs = 8 is positive, margin negative.
        r_rhs = P.check_farkas_block_system(
            ys, blocks, [3, 5], free_variables=free_list
        )
        self.assertFalse(r_rhs.ok)
        self.assertFalse(r_rhs.margin_ok)
        self.assertEqual(r_rhs.margin, Fraction(-8))
        self.assertEqual(r_rhs.dual_objective, Fraction(8))

        # One non-PSD block (S_w = -I would not; use indefinite y=[1] on A).
        r_nonpsd = P.check_farkas_block_system(
            [1], {"w": [[[1, 2], [2, 1]]]}, [-1]
        )
        self.assertFalse(r_nonpsd.ok)
        self.assertTrue(r_nonpsd.margin_ok)  # margin = 1 > 0; block is not PSD

        # Negative multiplier with and without nonnegativity requirement.
        r_signed = P.check_farkas_block_system(
            [-1], {"w": [[[-1]]]}, [1], require_nonnegative_ys=False
        )
        self.assertTrue(r_signed.ok, r_signed.reason)
        self.assertEqual(r_signed.margin, Fraction(1))
        r_signed_req = P.check_farkas_block_system(
            [-1], {"w": [[[-1]]]}, [1], require_nonnegative_ys=True
        )
        self.assertFalse(r_signed_req.ok)
        self.assertFalse(r_signed_req.nonnegative_ok)

        # List-of-blocks form uses integer-index names as strings.
        r_list = P.check_farkas_block_system(
            [1], [[[[1, 0], [0, 1]]]], [-1]
        )
        self.assertTrue(r_list.ok, r_list.reason)
        self.assertEqual(r_list.block_psd, {"0": True})

        # Format errors fail closed.
        r_bad = P.check_farkas_block_system([1.0], blocks, rhs)
        self.assertFalse(r_bad.ok)
        self.assertIn("format error", r_bad.reason)
        r_bad2 = P.check_farkas_block_system([1], blocks, rhs)  # length mismatch
        self.assertFalse(r_bad2.ok)
        self.assertIn("length mismatch", r_bad2.reason)
        r_bad3 = P.check_farkas_block_system(
            [1], {"w": [[[1, 2], [3, 4]]]}, [-1]
        )
        self.assertFalse(r_bad3.ok)
        self.assertIn("format error", r_bad3.reason)
        r_bad4 = P.check_farkas_block_system(
            [1], {"w": [[[1]]]}, [-1], psd_factors={"w": "junk"}
        )
        self.assertFalse(r_bad4.ok)
        self.assertFalse(r_bad4.factor_ok)

        self.assertEqual(r_nonpsd.margin, Fraction(1))
        self.assertEqual(r_nonpsd.block_psd, {"w": False})


class TestObjectiveGap(unittest.TestCase):
    def test_exact_objective_gap(self):
        self.assertEqual(P.exact_objective_gap("21/2", "11"), Fraction(1, 2))
        self.assertEqual(P.exact_objective_gap(10, 11), Fraction(1))
        self.assertEqual(P.exact_objective_gap(Fraction(1, 3), Fraction(2, 3)),
                         Fraction(1, 3))
        self.assertEqual(
            P.exact_objective_gap("21/2", 11, orientation="primal_minus_dual"),
            Fraction(-1, 2),
        )
        for bad in [(1.0, 2), (True, 2), ("1/0", 2)]:
            with self.assertRaises(P.RationalFormatError):
                P.exact_objective_gap(*bad)
        with self.assertRaises(ValueError):
            P.exact_objective_gap(1, 2, orientation="bad")

    def test_check_objective_gap(self):
        r = P.check_objective_gap("21/2", "11", requirement="positive")
        self.assertTrue(r.ok)
        self.assertEqual(r.gap, Fraction(1, 2))
        self.assertEqual(r.primal, Fraction(21, 2))
        self.assertEqual(r.dual, Fraction(11))
        r = P.check_objective_gap(10, 11, requirement="zero")
        self.assertFalse(r.ok)
        r = P.check_objective_gap(11, 11, requirement="nonnegative")
        self.assertTrue(r.ok)
        r = P.check_objective_gap(11, 11, requirement="positive")
        self.assertFalse(r.ok)
        self.assertEqual(r.gap, Fraction(0))
        r = P.check_objective_gap(12, 11, requirement="nonnegative")
        self.assertFalse(r.ok)
        self.assertEqual(r.gap, Fraction(-1))
        r = P.check_objective_gap(12, 11, requirement="any")
        self.assertTrue(r.ok)
        r = P.check_objective_gap(1, 2, requirement="bogus")
        self.assertFalse(r.ok)
        r = P.check_objective_gap(1.0, 2)
        self.assertFalse(r.ok)
        self.assertIn("format error", r.reason)
        r = P.check_objective_gap(1, 2, orientation="bad")
        self.assertFalse(r.ok)
        self.assertIn("format error", r.reason)

    def test_threshold_gap(self):
        r = P.check_threshold_gap(
            "1000000001/100000000", "10", requirement="positive"
        )
        self.assertTrue(r.ok)
        self.assertEqual(r.gap, Fraction(1, 100000000))
        r = P.check_threshold_gap("10", "10", requirement="positive")
        self.assertFalse(r.ok)
        r = P.check_threshold_gap("10", "10", requirement="nonnegative")
        self.assertTrue(r.ok)
        r = P.check_threshold_gap("19/2", "10", requirement="positive")
        self.assertFalse(r.ok)
        self.assertEqual(r.gap, Fraction(-1, 2))
        r = P.check_threshold_gap(
            "19/2", "10", orientation="threshold_minus_value", requirement="positive"
        )
        self.assertTrue(r.ok)
        self.assertEqual(r.gap, Fraction(1, 2))
        r = P.check_threshold_gap(1.0, 2)
        self.assertFalse(r.ok)
        self.assertIn("format error", r.reason)
        r = P.check_threshold_gap(1, 2, requirement="bad")
        self.assertFalse(r.ok)

    def test_result_serialisation_is_json_exact(self):
        res = P.check_farkas_certificate(
            ["1/2", 3], [[[1, 0], [0, 0]], [[0, 0], [0, 1]]], [-1, -1]
        )
        d = res.to_dict()
        text = json.dumps(d, sort_keys=True)
        self.assertIn('"margin": "7/2"', text)
        decoded = json.loads(text)
        self.assertEqual(decoded["margin"], "7/2")
        self.assertTrue(decoded["ok"])
        psd = P.psd_decide([["1/2", "1/3"], ["1/3", "1/4"]])
        text2 = json.dumps(psd.to_dict(), sort_keys=True)
        self.assertNotIn("NaN", text2)
        self.assertNotIn("Infinity", text2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
