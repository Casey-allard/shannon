"""Deterministic self-tests for cyclotomic_povm.py (stdlib unittest only).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_cyclotomic_povm.py -v

All writes happen inside this agent directory (examples/test_artifacts) and are
cleaned up after the manifest round-trip tests.
"""

from __future__ import annotations

from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import cyclotomic_povm as cp
from cyclotomic_povm import (
    Z7, ZERO, ONE, ZETA, zeta_pow, field_trace,
    mat_zero, mat_eye, mat_scale, mat_add, mat_sub, mat_mul, mat_adjoint,
    mat_diag, mat_trace, mat_is_hermitian, mat_is_zero, mat_eq, mat_vec,
    vec_inner, vec_outer, quad_form, hermitian_ldl, is_psd_hermitian,
    rational_trace_form, rational_symmetric_ldl,
    is_psd_all_galois_conjugates,
    default_sites, c7_square_confusable, c7_square_sites_ok,
    aggregate_effects, aggregate_gram, site_gram, povm_exact_report,
    verify_exact_manifest, sha256_file, z7_to_json, z7_from_json,
    mat_to_json, mat_from_json, vec_to_json, vec_from_json,
    frac_to_str, parse_frac_str, to_jsonable,
)

FRAC = Fraction


def _assert_report_ok(tc, report):
    tc.assertTrue(report["ok"], [k for k, v in report["checks"].items()
                                 if v.get("gating", True) and not v["ok"]])


def _assert_failed_check(tc, report, key):
    tc.assertIn(key, report["checks"])
    tc.assertFalse(report["checks"][key]["ok"], key)


# ---------------------------------------------------------------------------
# Shared small POVM fixtures (all exact, all inside my agent directory)
# ---------------------------------------------------------------------------

SITES = default_sites()
P0 = 0 * 7 + 0   # (0,0)
P3 = 3 * 7 + 3   # (3,3)
Q1 = 0 * 7 + 3   # (0,3)
Q2 = 3 * 7 + 0   # (3,0)
P_CONF = 0 * 7 + 1  # (0,1), confusable with (0,0)
SITES_ARE_NONCONFUSABLE = all(
    not c7_square_confusable(a, b)
    for a, b in [((0, 0), (3, 3)), ((0, 0), (0, 3)), ((0, 0), (3, 0)),
                 ((3, 3), (0, 3)), ((3, 3), (3, 0)), ((0, 3), (3, 0))]
)


def fixture_classical_rank1_m2():
    """Two messages at two non-confusable sites, rank 1, rho=[1]."""
    eff = [[mat_zero(1) for _ in range(49)] for _ in range(2)]
    eff[0][P0][0][0] = ONE
    eff[1][P3][0][0] = ONE
    rho = [[ONE]]
    return rho, eff


def fixture_rational_rank2_control():
    """Exact rational copy of the pinned verifier's rank-2 positive control."""
    rho = mat_scale(mat_eye(2), Z7("1/2"))
    proj0 = mat_diag([Z7("1/2"), ZERO])
    proj1 = mat_diag([ZERO, Z7("1/2")])
    eff = [[mat_zero(2) for _ in range(49)] for _ in range(2)]
    eff[0][P0] = proj0
    eff[0][P3] = proj1
    eff[1][P0] = proj1
    eff[1][P3] = proj0
    return rho, eff


def fixture_cyclotomic_rank2_control():
    """m=2, r=2, rho=I/2 with genuine Q(zeta_7) entries in the effects.

    w_plus  = (1/2,  zeta/2),  w_minus = (1/2, -zeta/2)
    w_plus w_plus^dag + w_minus w_minus^dag = I/2.
    Message 0 uses sites (0,0),(3,3); message 1 uses (0,3),(3,0); all
    cross-message site pairs are non-confusable.
    """
    rho = mat_scale(mat_eye(2), Z7("1/2"))
    half = Z7("1/2")
    w_plus = [half, ZETA * half]
    w_minus = [half, -ZETA * half]
    zero = [ZERO, ZERO]
    vec = [[zero[:] for _ in range(49)] for _ in range(2)]
    vec[0][P0] = w_plus[:]
    vec[0][P3] = w_minus[:]
    vec[1][Q1] = w_plus[:]
    vec[1][Q2] = w_minus[:]
    eff = [[vec_outer(vec[i][u]) for u in range(49)] for i in range(2)]
    return rho, eff, vec


# ---------------------------------------------------------------------------
# 1. Cyclotomic arithmetic
# ---------------------------------------------------------------------------

class TestCyclotomicArithmetic(unittest.TestCase):

    def test_phi7_and_power_relations(self):
        self.assertEqual(ZETA ** 7, ONE)
        self.assertEqual(zeta_pow(7), ONE)
        self.assertEqual(zeta_pow(0), ONE)
        self.assertEqual(zeta_pow(-1), ZETA.conj())
        self.assertEqual(zeta_pow(6), -sum((zeta_pow(k) for k in range(6)), ZERO))
        self.assertEqual(sum((zeta_pow(k) for k in range(7)), ZERO), ZERO)
        for a in range(7):
            for b in range(7):
                self.assertEqual(ZETA ** a * ZETA ** b, zeta_pow(a + b))

    def test_canonical_equality(self):
        # Equivalent spellings reduce to the same canonical 6-vector.
        a = (ONE - ZETA) * (ONE + ZETA + ZETA ** 2 + ZETA ** 3 + ZETA ** 4 + ZETA ** 5)
        self.assertEqual(a, ONE - ZETA ** 6)          # algebra: (1-z)(1+...+z^5)=1-z^6
        self.assertEqual(a, ONE + (ONE + ZETA + ZETA ** 2 + ZETA ** 3 + ZETA ** 4 + ZETA ** 5))
        self.assertEqual(ONE + ZETA + ZETA ** 2 + ZETA ** 3 + ZETA ** 4 + ZETA ** 5, -ZETA ** 6)
        # Nonzero in Q(zeta_7) although its float evaluation is only ~1e-15.
        s = sum((zeta_pow(k) for k in range(7)), ZERO)
        self.assertEqual(s, ZERO)
        self.assertFalse(bool(s))
        self.assertEqual(s.to_complex(), 0j)
        # A nonzero exact element can be far below any float tolerance; exact
        # equality is structural on canonical coefficients, not tolerance-based.
        tiny = Z7("1/1000000000000000000")
        self.assertNotEqual(tiny, ZERO)
        self.assertTrue(bool(tiny))
        self.assertLess(abs(tiny.to_complex()), 1e-12)
        self.assertNotEqual(ZETA ** 6 + ONE + ZETA + ZETA ** 2 + ZETA ** 3 + ZETA ** 4 + ZETA ** 5, Z7("1/1000000000000000000"))
        c = ZETA - ZETA
        self.assertEqual(c, ZERO)
        self.assertEqual(Z7([1, 0, 0, 0, 0, -1]) - Z7([0, 0, 0, 0, 0, -1]), ONE)
        # Unequal elements stay unequal.
        self.assertNotEqual(ZETA, ONE)
        self.assertNotEqual(ZETA ** 2 - ZETA + ONE, ZETA)
        # Coefficients are exact Fractions after reduction (no rounding).
        self.assertEqual(ZETA.inv(), ZETA ** 6)
        self.assertEqual((ZETA + ONE).c[0], FRAC(1))
        self.assertEqual((Z7("1/3") * Z7("3/7")).c[0], FRAC(1, 7))

    def test_add_sub_mul_field_axioms(self):
        xs = [Z7([1, 2, -3, 0, 1]), Z7("5/7") * ZETA ** 2 - Z7("1/2"),
              ZETA ** 3 + Z7("2/5"), Z7([0, 1, 0, 0, 0, 0]) - Z7([1, -1, 2])]
        for x in xs:
            for y in xs:
                self.assertEqual(x + y, y + x)
                self.assertEqual(x * y, y * x)
                self.assertEqual(x - y, -(y - x))
                for z in xs:
                    self.assertEqual((x + y) + z, x + (y + z))
                    self.assertEqual((x * y) * z, x * (y * z))
                    self.assertEqual(x * (y + z), x * y + x * z)
                    self.assertEqual((x - y) * z, x * z - y * z)

    def test_conjugate_and_galois(self):
        x = Z7([1, 2, -1, 3, 0, -2]) + ZETA ** 2 * Z7("1/3")
        self.assertEqual(x.conj().conj(), x)
        self.assertEqual(x.conj(), x.galois(6))
        self.assertEqual(x.conj(), x.galois(-1))
        self.assertEqual((x * ZETA).conj(), x.conj() * ZETA.conj())
        self.assertTrue((x * x.conj()).is_real())
        self.assertTrue((x + x.conj()).is_real())
        self.assertFalse(x.is_real())
        # sigma_k is a field automorphism: sigma_a(sigma_b(1)) = 1 and
        # sigma_a(sigma_b(zeta)) = zeta^(ab).
        for a in range(1, 7):
            for b in range(1, 7):
                self.assertEqual(ZETA.galois(a).galois(b), zeta_pow(a * b))
                self.assertEqual((x * ZETA).galois(a), x.galois(a) * ZETA.galois(a))
                self.assertEqual((x + ZETA).galois(a), x.galois(a) + ZETA.galois(a))
        # alpha = zeta + zeta^{-1} is real and fixed by conjugation; the other
        # real conjugates are sigma_2(alpha)=zeta^2+zeta^5 and
        # sigma_3(alpha)=zeta^3+zeta^4, and their sum is -1.
        alpha = ZETA + ZETA.conj()
        self.assertTrue(alpha.is_real())
        beta = alpha.galois(2)
        gamma = alpha.galois(3)
        self.assertTrue(beta.is_real() and gamma.is_real())
        self.assertEqual(alpha + beta + gamma, -ONE)
        self.assertEqual(alpha.galois(2).galois(3), alpha.galois(6))
        self.assertEqual(alpha.galois(2).galois(2), alpha.galois(4))

    def test_inverse_norm_trace(self):
        xs = [Z7([1, 2, -3, 0, 1]), Z7("5/7") * ZETA ** 2 - Z7("1/2"),
              ONE - ZETA, ONE + ZETA + Z7("1/3") * ZETA ** 3, Z7("3/5")]
        for x in xs:
            self.assertEqual(x * x.inv(), ONE)
            self.assertEqual(x / x, ONE)
            self.assertEqual(x.inv().inv(), x)
        # Explicit inverse identity: (1 - zeta) * sum_{k=0}^{5} (6-k)/7 zeta^k = 1.
        inv_formula = Z7("1/7") * (6 + 5 * ZETA + 4 * ZETA ** 2 + 3 * ZETA ** 3
                                   + 2 * ZETA ** 4 + ZETA ** 5)
        self.assertEqual((ONE - ZETA) * inv_formula, ONE)
        self.assertEqual((ONE - ZETA).inv(), inv_formula)
        # Norm is rational and multiplicative.
        for x in xs:
            self.assertIsInstance(x.norm(), Fraction)
            self.assertNotEqual(x.norm(), 0)
        x, y = xs[0], xs[1]
        self.assertEqual((x * y).norm(), x.norm() * y.norm())
        self.assertEqual(ZETA.norm(), 1)
        self.assertEqual(ONE.norm(), 1)
        # Field trace: Tr(1)=6, Tr(zeta^k)=-1 for k=1..6.
        self.assertEqual(field_trace(ONE), 6)
        for k in range(1, 7):
            self.assertEqual(field_trace(zeta_pow(k)), -1)
        self.assertEqual(field_trace(Z7("2/3") + ZETA), 6 * FRAC(2, 3) - 1)
        alpha = ZETA + ZETA.conj()
        self.assertEqual(field_trace(alpha), -2)

    def test_real_subfield_sign(self):
        alpha = ZETA + ZETA.conj()   # 2*cos(2*pi/7) ~= 1.246979603717467
        beta = ZETA ** 2 + ZETA.conj() ** 2  # 2*cos(4*pi/7) ~= -0.4450418679
        gamma = ZETA ** 3 + ZETA.conj() ** 3  # 2*cos(6*pi/7) ~= -1.8019377358
        self.assertEqual((alpha + beta + gamma), -ONE)
        self.assertEqual(alpha.sign_real(), 1)
        self.assertEqual((alpha - 1).sign_real(), 1)
        self.assertEqual((alpha - 2).sign_real(), -1)
        self.assertEqual(beta.sign_real(), -1)
        self.assertEqual(gamma.sign_real(), -1)
        self.assertEqual(ZERO.sign_real(), 0)
        self.assertEqual((-alpha).sign_real(), -1)
        # alpha^3 + alpha^2 - 2 alpha - 1 = 0; sign of nearby rational polys.
        p_alpha = alpha ** 3 + alpha ** 2 - 2 * alpha - ONE
        self.assertEqual(p_alpha, ZERO)
        self.assertEqual((alpha ** 2 - alpha - Z7("1/2")).sign_real(), -1)
        self.assertEqual((alpha ** 2 - alpha).sign_real(), 1)
        # cross-check against float diagnostics for several random-ish elements
        tests = [alpha ** 2 - Z7("3/2"), alpha - Z7("5/4"), beta + gamma + alpha,
                 Z7("1/10") * alpha ** 2 - Z7("1/5") * alpha + Z7("1/10"),
                 -alpha ** 2 + Z7("5/2")]
        for x in tests:
            self.assertTrue(x.is_real())
            approx = x.to_complex().real
            self.assertGreater(abs(approx), 1e-9)
            self.assertEqual(x.sign_real(), 1 if approx > 0 else -1)

    def test_float_cross_check(self):
        xs = [Z7([1, 2, -3, 0, 1]), Z7("5/7") * ZETA ** 2 - Z7("1/2"),
              ZETA ** 3 + Z7("2/5"), Z7("1/3") * ZETA ** 5 - ZETA + Z7("7/11")]
        for x in xs:
            for y in xs:
                fx, fy = x.to_complex(), y.to_complex()
                self.assertLess(abs((x + y).to_complex() - (fx + fy)), 1e-12)
                self.assertLess(abs((x * y).to_complex() - fx * fy), 1e-11)
                self.assertLess(abs(x.conj().to_complex() - fx.conjugate()), 1e-12)

    def test_json_roundtrip_and_strict_rejection(self):
        x = Z7([1, -2, 0, Fraction(3, 5), 0, Fraction(-7, 11)])
        enc = z7_to_json(x)
        self.assertEqual(len(enc), 6)
        self.assertTrue(all(isinstance(s, str) for s in enc))
        self.assertEqual(z7_from_json(enc), x)
        self.assertEqual(enc[0], "1")
        self.assertEqual(enc[3], "3/5")
        self.assertEqual(z7_from_json(z7_to_json(ZETA ** 6)), ZETA ** 6)
        # canonical rationals only
        self.assertEqual(parse_frac_str("-7/11"), Fraction(-7, 11))
        self.assertEqual(frac_to_str(Fraction(6, 3)), "2")
        for bad in ("0.5", "1e-3", "2/4", "-0/1", "+1", "01", "1 / 2", " 1", "", "1/0"):
            with self.assertRaises((ValueError, ZeroDivisionError), msg=bad):
                parse_frac_str(bad)
        for bad in (0.5, True, False, None, 1, [1], {"q": 1}):
            with self.assertRaises((ValueError, TypeError)):
                z7_from_json(bad)
        with self.assertRaises(ValueError):
            z7_from_json(["1", "0", "0", "0", "0", "0.0"])
        with self.assertRaises(TypeError):
            Z7(True)
        # matrix / vector round-trip
        A = [[ONE, ZETA], [ZETA.conj(), Z7("2/3")]]
        self.assertTrue(mat_eq(mat_from_json(mat_to_json(A)), A))
        v = [ZETA, ZERO, -ZETA ** 2, ONE]
        self.assertEqual(vec_from_json(vec_to_json(v)), v)
        # to_jsonable is JSON serializable and preserves exact elements
        blob = json.dumps(to_jsonable({"x": x, "A": A, "f": Fraction(1, 3)}))
        dec = json.loads(blob)
        self.assertEqual(z7_from_json(dec["x"]["qzeta7"]), x)
        self.assertEqual(dec["f"], "1/3")


# ---------------------------------------------------------------------------
# 2. Matrices, exact PSD, exact Gram / rational trace form
# ---------------------------------------------------------------------------

class TestMatrixAndPSD(unittest.TestCase):

    def test_adjoint_and_hermitian(self):
        A = [[ONE, ZETA, ZERO], [ZETA ** 2, Z7("1/2"), -ZETA], [ZERO, ZETA.conj(), ONE]]
        self.assertEqual(mat_adjoint(mat_adjoint(A)), A)
        self.assertTrue(mat_is_hermitian(mat_add(A, mat_adjoint(A))))
        self.assertFalse(mat_is_hermitian(A))
        B = [[Z7("2"), ZETA, ZERO], [ZETA.conj(), ONE, ZETA ** 2],
             [ZERO, ZETA ** 5, Z7("3/2")]]
        self.assertTrue(mat_is_hermitian(B))
        self.assertEqual(mat_trace(mat_mul(A, mat_adjoint(A))).sign_real(), 1)

    def test_psd_examples_and_witness(self):
        # Positive definite Hermitian over Q(zeta_7)
        M = [[Z7("2"), ZETA], [ZETA.conj(), ONE]]
        res = hermitian_ldl(M)
        self.assertTrue(res["hermitian"] and res["psd"] and res["pd"])
        self.assertEqual(res["rank"], 2)
        self.assertTrue(res["factorization_verified"])
        self.assertEqual(res["pivot_signs"], [1, 1])
        # Rank-one Gram: w = (1, zeta^2), M = w w^dag
        w = [ONE, ZETA ** 2]
        E = vec_outer(w)
        self.assertEqual(E, [[ONE, ZETA ** 5], [ZETA ** 2, ONE]])
        res = hermitian_ldl(E)
        self.assertTrue(res["psd"] and not res["pd"])
        self.assertEqual(res["rank"], 1)
        self.assertTrue(res["factorization_verified"])
        # Zero matrix is PSD rank 0
        res0 = hermitian_ldl(mat_zero(3))
        self.assertTrue(res0["psd"] and res0["rank"] == 0 and not res0["pd"])
        # Negative diagonal: not PSD, explicit witness reproduces negative pivot
        N = [[Z7("-1"), ZERO], [ZERO, ONE]]
        resn = hermitian_ldl(N)
        self.assertFalse(resn["psd"])
        self.assertEqual(resn["negative_pivot_index"], 0)
        self.assertEqual(resn["witness"], [ONE])  # witness lives on the leading 1x1 block
        self.assertEqual(resn["witness_quad"], Z7("-1"))
        self.assertTrue(resn["witness_verified"])
        self.assertLess(resn["witness_quad"].sign_real(), 0)
        # Indefinite 2x2 Hermitian; witness v has v^dag M v < 0 exactly
        N2 = [[ONE, ZETA], [ZETA.conj(), Z7("-1")]]
        res2 = hermitian_ldl(N2)
        self.assertFalse(res2["psd"])
        self.assertTrue(res2["witness_verified"])
        self.assertEqual(res2["witness_quad"], res2["negative_pivot"])
        self.assertLess(res2["witness_quad"].sign_real(), 0)
        self.assertLess(quad_form(res2["witness"], N2[:len(res2["witness"])]).sign_real(), 0)
        # PSD matrix with zero column/pivot works
        Z = [[ONE, ZERO, ZERO], [ZERO, ZERO, ZERO], [ZERO, ZERO, Z7("2/3")]]
        rz = hermitian_ldl(Z)
        self.assertTrue(rz["psd"] and rz["rank"] == 2 and rz["factorization_verified"])

    def test_zero_pivot_nonzero_offdiagonal(self):
        M = [[ZERO, ZETA], [ZETA.conj(), ONE]]
        res = hermitian_ldl(M)
        self.assertFalse(res["psd"])
        self.assertEqual(res["reason"], "zero_diagonal_nonzero_offdiagonal")
        self.assertEqual(res["indices"], [0, 1])
        self.assertEqual(res["negative_2x2_det"], -(ZETA * ZETA.conj()))
        self.assertEqual(res["negative_2x2_det_sign"], -1)

    def test_is_psd_hermitian_helper(self):
        self.assertTrue(is_psd_hermitian(mat_eye(3)))
        self.assertTrue(is_psd_hermitian(vec_outer([ONE, ZETA, -ZETA ** 2])))
        self.assertFalse(is_psd_hermitian([[ZERO, ONE], [ONE, ZERO]]))
        self.assertFalse(is_psd_hermitian([[ONE, Z7("2")], [Z7("2"), ONE]]))  # det -3

    def test_rational_trace_form_all_conjugates(self):
        # Rational matrices: trace form is 6 copies, PSD iff matrix PSD.
        r = is_psd_all_galois_conjugates(mat_eye(2))
        self.assertTrue(r["psd_all_conjugates"] and r["trace_form_symmetric"])
        self.assertEqual(r["trace_form_size"], 12)
        r = is_psd_all_galois_conjugates([[Z7("2"), Z7("1/2")], [Z7("1/2"), ONE]])
        self.assertTrue(r["psd_all_conjugates"])
        self.assertFalse(is_psd_all_galois_conjugates([[ZERO, ONE], [ONE, ZERO]])["psd_all_conjugates"])
        # Cyclotomic example PSD at every embedding: [[2, zeta],[zeta^{-1},1]]
        M = [[Z7("2"), ZETA], [ZETA.conj(), ONE]]
        r = is_psd_all_galois_conjugates(M)
        self.assertTrue(r["psd_all_conjugates"] and r["pd"])
        # Embedding-specific asymmetry: t = alpha^2 - 1 = 2cos(2pi/7)^2 - 1.
        # At k=1: |t| ~= 0.5549 < 1, so [[1,t],[t,1]] is PD (hermitian_ldl).
        # At k=3: t -> 2cos(6pi/7)^2 - 1 ~= 2.247 > 1, so not PSD there.
        alpha = ZETA + ZETA.conj()
        t = alpha ** 2 - ONE
        Mt = [[ONE, t], [t, ONE]]
        self.assertTrue(hermitian_ldl(Mt)["psd"])
        self.assertTrue(hermitian_ldl(Mt)["pd"])
        rat = is_psd_all_galois_conjugates(Mt)
        self.assertFalse(rat["psd_all_conjugates"])
        H = rational_trace_form(Mt)
        Hldl = rational_symmetric_ldl(H)
        self.assertFalse(Hldl["psd"])
        # The rational trace form is symmetric for every Hermitian input.
        for i in range(len(H)):
            for j in range(len(H)):
                self.assertEqual(H[i][j], H[j][i])

    def test_exact_gram_of_vectors(self):
        # For rank-one w_i, Tr(rho w_i w_i^dag w_j w_j^dag) =
        #   <w_i, w_j> * (w_j^dag rho w_i)
        rho, eff, vec = fixture_cyclotomic_rank2_control()
        G = aggregate_gram(rho, eff)
        # Each aggregate E_i = sum_u E_{i,u} = rho, so G_ij = Tr(rho^3) = 1/4.
        self.assertTrue(all(G[i][j] == Z7("1/4") for i in range(2) for j in range(2)))
        trho3 = mat_trace(mat_mul(mat_mul(rho, rho), rho))
        self.assertEqual(trho3, Z7("1/4"))
        # direct site Gram entries equal rank-one formula
        g01 = mat_trace(mat_mul(mat_mul(rho, eff[0][P0]), eff[1][Q1]))
        winner = vec_inner(vec[0][P0], vec[1][Q1]) * cp.vec_bilinear(vec[1][Q1], rho, vec[0][P0])
        self.assertEqual(g01, winner)
        # P0 and Q1 are non-confusable, so this cross-message site-Gram entry
        # is allowed to be nonzero: <w+,w+> = 1/2 and w+^dag rho w+ = 1/4.
        self.assertEqual(g01, Z7("1/8"))
        self.assertNotEqual(g01, ZERO)
        # Confusable cross-message pairs have zero product and zero site-Gram.
        for (u, v) in [(P0, P0), (P3, P3), (P0, P_CONF), (P_CONF, P0)]:
            Eu = eff[0][u]
            Ev = eff[1][v]
            self.assertTrue(mat_is_zero(mat_mul(Eu, Ev)))
        # The full site Gram is Hermitian (diagonal real, off-diagonal conjugate).
        S = site_gram(rho, eff)
        self.assertEqual((len(S), len(S[0])), (98, 98))
        self.assertEqual(S[P0][P0], mat_trace(mat_mul(mat_mul(rho, eff[0][P0]), eff[0][P0])))
        self.assertEqual(S[1][2], S[2][1].conj())


# ---------------------------------------------------------------------------
# 3. Exact POVM examples (positive + intentional failures)
# ---------------------------------------------------------------------------

class TestExactPOVMExamples(unittest.TestCase):

    def test_fixture_sites_geometry(self):
        self.assertTrue(SITES_ARE_NONCONFUSABLE)
        self.assertTrue(c7_square_sites_ok(SITES))
        conf = [(u, v) for u in range(49) for v in range(49)
                if c7_square_confusable(SITES[u], SITES[v])]
        self.assertEqual(len(conf), 49 * 9)
        self.assertFalse(c7_square_sites_ok(SITES[:-1]))
        self.assertFalse(c7_square_sites_ok([[0, 0]] * 49))

    def test_classical_rank1_control_m2(self):
        rho, eff = fixture_classical_rank1_m2()
        rep = povm_exact_report(rho, effects=eff, m=2, effect_psd_mode="ldl")
        _assert_report_ok(self, rep)
        self.assertEqual(rep["details"]["m"], 2)
        self.assertEqual(rep["details"]["r"], 1)
        self.assertTrue(rep["details"]["normalization"]["per_message_ok"])
        self.assertFalse(rep["details"]["normalization"]["sum_to_identity_ok"])
        # aggregate Gram is the all-ones matrix (Tr(rho^3)=1), NOT zero off-diag
        G = aggregate_gram(rho, eff)
        self.assertTrue(all(G[i][j] == ONE for i in range(2) for j in range(2)))
        self.assertEqual(rep["details"]["gram"]["tr_rho3"], {"qzeta7": z7_to_json(ONE)})
        # gating the aggregate-Gram-zero condition must fail (documents the
        # incompatibility between the two normalizations).
        rep2 = povm_exact_report(rho, effects=eff, m=2,
                                 require_aggregate_gram_zero=True)
        self.assertFalse(rep2["ok"])
        _assert_failed_check(self, rep2, "gram.aggregate_offdiagonal_all_zero")
        # sum_to_identity convention fails for m=2, rho=1 (total sum = 2 = 2I).
        rep3 = povm_exact_report(rho, effects=eff, m=2,
                                 completeness_convention="sum_to_identity")
        self.assertFalse(rep3["ok"])
        _assert_failed_check(self, rep3, "completeness.total_sum_equals_identity")

    def test_rational_rank2_control(self):
        rho, eff = fixture_rational_rank2_control()
        rep = povm_exact_report(rho, effects=eff, m=2, effect_psd_mode="ldl")
        _assert_report_ok(self, rep)
        self.assertTrue(rep["details"]["normalization"]["sum_to_identity_ok"])
        self.assertTrue(rep["details"]["normalization"]["rho_is_identity_over_m"])
        self.assertEqual(rep["details"]["gram"]["tr_rho3"], {"qzeta7": z7_to_json(Z7("1/4"))})
        G = aggregate_gram(rho, eff)
        self.assertTrue(all(G[i][j] == Z7("1/4") for i in range(2) for j in range(2)))
        self.assertEqual(rep["details"]["orthogonality"]["nonzero_products"], 0)
        self.assertEqual(rep["details"]["orthogonality"]["pairs_checked"], 441)
        # Both normalizations hold because rho = I/m here; no convention passes
        # via a zero aggregate-Gram off-diagonal (still Tr(rho^3)=1/4 != 0).
        for conv in ("per_message_rho", "sum_to_identity", "both"):
            self.assertTrue(povm_exact_report(rho, effects=eff, m=2,
                                              completeness_convention=conv)["ok"])
        self.assertFalse(povm_exact_report(rho, effects=eff, m=2,
                                           require_aggregate_gram_zero=True)["ok"])

    def test_cyclotomic_rank2_control_vectors_and_effects(self):
        rho, eff, vec = fixture_cyclotomic_rank2_control()
        # Exact expected effect at (message 0, site P0) = w_plus w_plus^dag.
        E00 = eff[0][P0]
        self.assertEqual(E00[0][0], Z7("1/4"))
        self.assertEqual(E00[0][1], ZETA.conj() * Z7("1/4"))
        self.assertEqual(E00[1][0], ZETA * Z7("1/4"))
        self.assertEqual(E00[1][1], Z7("1/4"))
        self.assertFalse(E00[0][1].is_real())  # genuinely cyclotomic off-diagonal
        # vectors-only path (effects derived as outer products)
        rep_v = povm_exact_report(rho, vectors=vec, m=2)
        _assert_report_ok(self, rep_v)
        self.assertTrue(rep_v["details"]["effects_psd_automatic"])
        self.assertTrue(rep_v["checks"]["effects.psd"]["ok"])
        # both effects and vectors supplied: exact outer-product equality checked
        rep = povm_exact_report(rho, effects=eff, vectors=vec, m=2,
                                effect_psd_mode="ldl")
        _assert_report_ok(self, rep)
        self.assertTrue(rep["checks"]["effects.equal_vectors_outer"]["ok"])
        self.assertEqual(rep["details"]["gram"]["tr_rho3"], {"qzeta7": z7_to_json(Z7("1/4"))})
        self.assertEqual(rep["details"]["orthogonality"]["pairs_checked"], 441)
        # site-resolved Gram zeros on all confusable cross-message pairs
        self.assertTrue(rep["checks"]["gram.site_confusable_offdiagonal_zero"]["ok"])
        self.assertEqual(rep["checks"]["gram.site_confusable_offdiagonal_zero"]["nonzero_entries"], 0)

    def test_negative_nonhermitian_effect(self):
        rho, eff = fixture_rational_rank2_control()
        eff[0][P0] = mat_copy_with(eff[0][P0], 0, 1, ZETA)
        rep = povm_exact_report(rho, effects=eff, m=2)
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "effects.hermitian")

    def test_negative_nonpsd_effect(self):
        rho, eff = fixture_rational_rank2_control()
        eff[0][P0] = [[ZERO, ONE], [ONE, ZERO]]  # Hermitian, eigenvalues +-1
        rep = povm_exact_report(rho, effects=eff, m=2)
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "effects.psd")
        self.assertEqual(rep["checks"]["effects.psd"]["first"]["reason"],
                         "zero_diagonal_nonzero_offdiagonal")
        # LDL directly exposes the negative 2x2 principal minor
        res = hermitian_ldl(eff[0][P0])
        self.assertFalse(res["psd"])
        self.assertEqual(res["negative_2x2_det_sign"], -1)

    def test_negative_incomplete(self):
        rho, eff = fixture_rational_rank2_control()
        eff[0][P0] = mat_diag([Z7("1/4"), ZERO])  # sum for message 0 != I/2
        rep = povm_exact_report(rho, effects=eff, m=2)
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "completeness.per_message_sum_equals_rho")
        self.assertEqual(rep["checks"]["completeness.per_message_sum_equals_rho"]["first_message"], 0)
        _assert_failed_check(self, rep, "completeness.total_sum_equals_identity")

    def test_negative_orthogonality_violation(self):
        rho, eff = fixture_rational_rank2_control()
        # Put message 1's proj0 at (0,0) too: E_{0,p0} E_{1,p0} = proj0 != 0.
        proj0 = mat_diag([Z7("1/2"), ZERO])
        eff[1][P0] = proj0
        rep = povm_exact_report(rho, effects=eff, m=2)
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "orthogonality.confusable_pairs_zero")
        orth = rep["checks"]["orthogonality.confusable_pairs_zero"]
        self.assertGreater(orth["nonzero_products"], 0)
        self.assertIn([0, 1, P0, P0], orth["first"])
        self.assertFalse(rep["checks"]["gram.site_confusable_offdiagonal_zero"]["ok"])
        # Vectors path also detects it: same projective direction inner product.
        v = [ZERO, ZERO]
        v[0] = ZERO
        w = [Z7("1/2"), ZERO]
        w2 = [ZERO, Z7("1/2")]
        vec = [[[ZERO, ZERO] for _ in range(49)] for _ in range(2)]
        vec[0][P0] = w
        vec[0][P3] = w2
        vec[1][P0] = w
        vec[1][P3] = w2
        repv = povm_exact_report(rho, vectors=vec, m=2,
                                 completeness_convention="per_message_rho")
        self.assertFalse(repv["ok"])
        _assert_failed_check(self, repv, "orthogonality.confusable_pairs_zero")

    def test_negative_rho_trace_and_rank(self):
        rho, eff = fixture_rational_rank2_control()
        bad_trace = mat_scale(mat_eye(2), ONE)  # trace 2
        rep = povm_exact_report(bad_trace, effects=eff, m=2)
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "rho.trace_one")
        # Rank-deficient rho: trace 1, PSD, but pinned verifier requires the
        # numeric rank to equal the declared rank (= rho dimension r).
        rho_sing = mat_diag([ONE, ZERO])
        eff1 = [[mat_zero(2) for _ in range(49)]]
        eff1[0][P0] = rho_sing
        rep = povm_exact_report(rho_sing, effects=eff1, m=1, effect_psd_mode="ldl")
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "rho.positive_definite_rank_equals_r")
        self.assertTrue(rep["checks"]["rho.psd"]["ok"])

    def test_aggregate_vs_pinned_semantics(self):
        # Mathematical audit finding, verified exactly on the rank-2 control:
        # under the pinned convention sum_u E_{i,u} = rho for each i, the
        # aggregate effect is E_i = rho for every i, hence G_ij = Tr(rho^3)
        # for all i,j, so the off-diagonal of the aggregate Gram is NOT zero.
        rho, eff = fixture_rational_rank2_control()
        rep = povm_exact_report(rho, effects=eff, m=2)
        self.assertTrue(rep["ok"])
        self.assertTrue(rep["details"]["aggregate_effects_equal_rho"])
        self.assertFalse(rep["details"]["gram"]["offdiagonal_all_zero"])
        self.assertTrue(rep["details"]["gram"]["constant_Tr_rho3"])
        self.assertGreater(rep["details"]["gram"]["tr_rho3"]["qzeta7"][0], "0")
        # The meaningful off-diagonal zeros are site-resolved:
        self.assertTrue(rep["checks"]["gram.site_confusable_offdiagonal_zero"]["ok"])

    def test_intentional_shape_and_sites_failures(self):
        rho, eff = fixture_rational_rank2_control()
        rep = povm_exact_report(rho, effects=eff, m=3)
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "effects.shape_m_49_r_r")
        bad_sites = SITES[:-1] + [SITES[0]]
        rep = povm_exact_report(rho, effects=eff, m=2, sites=bad_sites)
        self.assertFalse(rep["ok"])
        _assert_failed_check(self, rep, "sites.all_49_vertices")

    def test_manifest_roundtrip_and_tamper(self):
        art = HERE / "examples" / "test_artifacts"
        art.mkdir(parents=True, exist_ok=True)
        try:
            rho, eff, vec = fixture_cyclotomic_rank2_control()
            data_name = "test_exact_arrays.json"
            data = {"field": "Q(zeta_7)",
                    "basis": "1,zeta,...,zeta^5",
                    "rho": mat_to_json(rho),
                    "effects": [[mat_to_json(eff[i][u]) for u in range(49)] for i in range(2)]}
            data_path = art / data_name
            data_path.write_text(json.dumps(data, sort_keys=True), encoding="utf-8")
            manifest = {
                "manifest_kind": "povm_code_exact_qzeta7",
                "claim_id": "st-exact-cyclotomic-control",
                "claim_type": "povm_control_exact",
                "graph": "C7⊠²",
                "m": 2,
                "rank": 2,
                "local_dimension": 2,
                "sites": SITES,
                "field": {"name": "Q(zeta_7)", "degree": 6,
                          "minpoly": "x^6+x^5+x^4+x^3+x^2+x+1",
                          "embedding": "zeta -> exp(2*pi*i/7)"},
                "encoding": {"rationals": "canonical p/q strings, no floats",
                             "element": "list of 6 rational strings"},
                "normalization": {"convention": "per_message_rho", "rho_trace_one": True},
                "data": {"path": data_name, "sha256": sha256_file(data_path)},
            }
            man_path = art / "test_manifest.json"
            man_path.write_text(json.dumps(manifest, sort_keys=True), encoding="utf-8")
            r = verify_exact_manifest(man_path)
            self.assertTrue(r["ok"], [k for k, v in r["checks"].items() if not v["ok"]])
            self.assertFalse(r["accepted"])
            self.assertEqual(r["status"], "checked_exact_noncertificate")
            # Tamper with the data without updating the manifest SHA -> reject.
            data["effects"][0][P0][0][0] = z7_to_json(Z7("1/3"))
            tampered_path = art / "test_exact_arrays_tampered.json"
            tampered_path.write_text(json.dumps(data, sort_keys=True), encoding="utf-8")
            r2 = verify_exact_manifest(man_path)
            self.assertTrue(r2["ok"])  # still points at the untouched original file
            manifest["data"]["sha256"] = "0" * 64
            man_bad = art / "test_manifest_bad_sha.json"
            man_bad.write_text(json.dumps(manifest, sort_keys=True), encoding="utf-8")
            r3 = verify_exact_manifest(man_bad)
            self.assertFalse(r3["ok"])
            _assert_failed_check(self, r3, "data.sha256")
            # Claiming m=11 on this m=2 control must fail claim.m_equals_11.
            manifest2 = dict(manifest)
            manifest2["data"] = {"path": data_name, "sha256": sha256_file(data_path)}
            manifest2["claim_type"] = "povm_m11_code_exact"
            man_claim = art / "test_manifest_claim_m11.json"
            man_claim.write_text(json.dumps(manifest2, sort_keys=True), encoding="utf-8")
            r4 = verify_exact_manifest(man_claim)
            self.assertFalse(r4["ok"])
            self.assertFalse(r4["accepted"])
            _assert_failed_check(self, r4, "claim.m_equals_11")
        finally:
            for p in sorted(art.glob("*")):
                if p.is_file():
                    p.unlink()
            try:
                art.rmdir()
            except OSError:
                pass

    def test_manifest_vectors_only_and_noncanonical_data(self):
        art = HERE / "examples" / "test_artifacts"
        art.mkdir(parents=True, exist_ok=True)
        try:
            rho, eff, vec = fixture_cyclotomic_rank2_control()
            data = {"field": "Q(zeta_7)",
                    "rho": mat_to_json(rho),
                    "vectors": [[vec_to_json(vec[i][u]) for u in range(49)] for i in range(2)]}
            dp = art / "vectors_only.json"
            dp.write_text(json.dumps(data, sort_keys=True), encoding="utf-8")
            man = {
                "manifest_kind": "povm_code_exact_qzeta7",
                "claim_id": "st-exact-vectors-only-control",
                "claim_type": "povm_control_exact",
                "graph": "C7^2", "m": 2, "rank": 2, "local_dimension": 2,
                "sites": SITES,
                "normalization": {"convention": "per_message_rho"},
                "data": {"path": "vectors_only.json", "sha256": sha256_file(dp)},
            }
            mp = art / "vectors_only_manifest.json"
            mp.write_text(json.dumps(man, sort_keys=True), encoding="utf-8")
            r = verify_exact_manifest(mp)
            self.assertTrue(r["ok"], [k for k, v in r["checks"].items() if not v["ok"]])
            # Data containing a float rational must be rejected by strict decoding.
            bad = {"field": "Q(zeta_7)", "rho": [[[0.5, "0", "0", "0", "0", "0"], z7_to_json(ZERO)],
                                                  [z7_to_json(ZERO), z7_to_json(ZERO)]]}
            bp = art / "bad_float.json"
            bp.write_text(json.dumps(bad, sort_keys=True), encoding="utf-8")
            man_bad = dict(man)
            man_bad["data"] = {"path": "bad_float.json", "sha256": sha256_file(bp)}
            mbp = art / "bad_float_manifest.json"
            mbp.write_text(json.dumps(man_bad, sort_keys=True), encoding="utf-8")
            rb = verify_exact_manifest(mbp)
            self.assertFalse(rb["ok"])
            _assert_failed_check(self, rb, "data.decode_qzeta7")
        finally:
            for p in sorted(art.glob("*")):
                if p.is_file():
                    p.unlink()
            try:
                art.rmdir()
            except OSError:
                pass


def mat_copy_with(M, i, j, value):
    C = [row[:] for row in M]
    C[i][j] = value
    return C


if __name__ == "__main__":
    unittest.main(verbosity=2)
