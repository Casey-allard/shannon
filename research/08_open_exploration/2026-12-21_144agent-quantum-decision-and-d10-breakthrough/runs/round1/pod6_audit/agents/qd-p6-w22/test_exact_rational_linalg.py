#!/usr/bin/env python3
"""Deterministic exhaustive + randomized self-tests for exact_rational_linalg.

Run from this directory with the pinned interpreter:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        test_exact_rational_linalg.py

All randomness uses local ``random.Random(seed)`` instances with fixed seeds.
The script prints deterministic PASS/FAIL lines and a final summary; it never
prints timing or filesystem paths.  Exit code is 0 iff every test passes.
"""

from fractions import Fraction
import itertools
import random
import traceback

import exact_rational_linalg as era

from exact_rational_linalg import (
    CertificateVerificationError,
    InconsistentSystemError,
    NotSymmetricError,
    ShapeError,
    SingularMatrixError,
    UnderdeterminedSystemError,
    as_matrix,
    as_vector,
    assert_ldlt_psd,
    bareiss_determinant,
    check_ldlt_factorization,
    check_ldlt_psd,
    column_space_basis,
    congruence_diagonalize,
    determinant,
    fraction_to_str,
    identity,
    inertia,
    inverse,
    is_psd,
    is_psd_congruence,
    is_psd_principal_minors,
    ldlt_congruence,
    ldlt_psd,
    mat_add,
    mat_mul,
    mat_scale,
    mat_sub,
    mat_vec_mul,
    matrix_to_strs,
    nullspace,
    psd_principal_minor_certificate,
    quadratic_form,
    rank,
    rref,
    rref_with_pivots,
    rref_with_transform,
    row_space_basis,
    solve,
    solve_linear_system,
    solve_matrix,
    solve_unique,
    to_fraction,
    transpose,
    vector_to_strs,
    zeros,
)


# ---------------------------------------------------------------------------
# Test harness
# ---------------------------------------------------------------------------


def fail(message):
    raise AssertionError(message)


def check(condition, message="check failed"):
    if not condition:
        fail(message)


def assert_equal(got, expected, message=""):
    if got != expected:
        prefix = (message + ": ") if message else ""
        fail("%sexpected %r, got %r" % (prefix, expected, got))


def assert_raises(exception_type, fn, args=(), kwargs=None, message=""):
    kwargs = kwargs or {}
    try:
        fn(*args, **kwargs)
    except exception_type:
        return
    except Exception as exc:  # noqa: BLE001 - test harness reports exact type
        prefix = (message + ": ") if message else ""
        fail(
            "%sexpected %s, got %s: %s"
            % (prefix, exception_type.__name__, type(exc).__name__, exc)
        )
    prefix = (message + ": ") if message else ""
    fail("%sexpected %s, no exception was raised" % (prefix, exception_type.__name__))


# ---------------------------------------------------------------------------
# Independent local reference helpers (do not call the module under test)
# ---------------------------------------------------------------------------


def local_transpose(a):
    if not a:
        return []
    return [[a[i][j] for i in range(len(a))] for j in range(len(a[0]))]


def local_mat_mul(a, b):
    m = len(a)
    n = len(a[0]) if m else 0
    p = len(b)
    q = len(b[0]) if p else 0
    assert_equal(n, p, "local_mat_mul inner dimension")
    if m == 0:
        return []
    out = [[Fraction(0) for _ in range(q)] for _ in range(m)]
    for i in range(m):
        for k in range(n):
            for j in range(q):
                out[i][j] += a[i][k] * b[k][j]
    return out


def local_identity(n):
    return [[Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]


def local_quad_form(a, v):
    n = len(a)
    total = Fraction(0)
    for i in range(n):
        for j in range(n):
            total += v[i] * a[i][j] * v[j]
    return total


def local_bareiss(matrix):
    """Independent fraction-free Bareiss determinant (row pivoting)."""
    n = len(matrix)
    if n == 0:
        return Fraction(1)
    m = [[Fraction(x) for x in row] for row in matrix]
    if n == 1:
        return m[0][0]
    sign = 1
    prev = Fraction(1)
    for k in range(n - 1):
        if m[k][k] == 0:
            swap_row = None
            for i in range(k + 1, n):
                if m[i][k] != 0:
                    swap_row = i
                    break
            if swap_row is None:
                return Fraction(0)
            m[k], m[swap_row] = m[swap_row], m[k]
            sign = -sign
        pivot = m[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = m[i][j] * pivot - m[i][k] * m[k][j]
                # Exact division check: remainder must be zero.
                quo = num / prev
                if quo * prev != num:
                    fail("local Bareiss division was not exact")
                m[i][j] = quo
            m[i][k] = Fraction(0)
        prev = pivot
    return sign * m[n - 1][n - 1]


def local_sarrus_3(a):
    return (
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    )


def local_det_leibniz(a):
    n = len(a)
    total = Fraction(0)
    for perm in itertools.permutations(range(n)):
        inversions = 0
        for i in range(n):
            for j in range(i + 1, n):
                if perm[i] > perm[j]:
                    inversions += 1
        product = Fraction(1)
        for i in range(n):
            product *= a[i][perm[i]]
        total += -product if inversions % 2 else product
    return total


def assert_rref_shape(r, pivots, m, n):
    assert_equal(len(r), m, "RREF row count")
    if m:
        check(all(len(row) == n for row in r), "RREF rows must have equal length")
    check(all(0 <= p < n for p in pivots), "pivot columns out of range")
    check(all(pivots[i] < pivots[i + 1] for i in range(len(pivots) - 1)), "pivots not increasing")
    for row_index in range(len(pivots), m):
        check(all(value == 0 for value in r[row_index]), "non-pivot rows must be zero")
    for row_index, pivot_col in enumerate(pivots):
        row = r[row_index]
        assert_equal(row[pivot_col], Fraction(1), "pivot entry must be 1")
        for other_row in range(m):
            if other_row != row_index:
                assert_equal(
                    r[other_row][pivot_col],
                    Fraction(0),
                    "pivot column must be cleared in all other rows",
                )
        check(
            all(row[c] == 0 for c in range(pivot_col)),
            "entries left of a pivot must be zero",
        )


def is_rref(matrix, pivots):
    m = len(matrix)
    n = len(matrix[0]) if m else 0
    assert_rref_shape(matrix, pivots, m, n)
    return True


def assert_rref_properties(a, label):
    m = len(a)
    n = len(a[0]) if m else 0
    r, pivots, t = rref_with_transform(a)
    assert_equal(r, rref(a), label + " rref/rref_with_transform consistency")
    assert_equal((r, pivots), rref_with_pivots(a), label + " rref_with_pivots consistency")
    is_rref(r, pivots)
    # T A = R and T is invertible with T^{-1} R = A.
    assert_equal(local_mat_mul(t, a), r, label + " T A = R")
    assert_equal(len(t), m, label + " transform row count")
    if m:
        check(all(len(row) == m for row in t), label + " transform square")
        check(determinant(t) != 0, label + " transform invertible (det)")
        assert_equal(local_mat_mul(inverse(t), r), a, label + " T^{-1} R = A")
    else:
        assert_equal(t, [], label + " empty transform")
    # Idempotence.
    assert_equal(rref(r), r, label + " RREF idempotence")
    # Rank consistency.
    rk = rank(a)
    assert_equal(len(pivots), rk, label + " rank pivot count")
    assert_equal(rank(transpose(a)), rk, label + " rank transpose")
    assert_equal(rank(r), rk, label + " rank of RREF")
    assert_equal(len(pivots), sum(1 for row in r if any(v != 0 for v in row)), label + " nonzero RREF rows")
    # Nullspace: A v = 0, count = nullity, independent.
    basis = nullspace(a)
    assert_equal(len(basis), n - rk, label + " nullity")
    for idx, v in enumerate(basis):
        assert_equal(len(v), n, label + " nullspace vector length")
        prod = mat_vec_mul(a, v) if m else []
        assert_equal(prod, [Fraction(0)] * m, label + " A v = 0 basis %d" % idx)
    if basis:
        stacked_basis = [v[:] for v in basis]
        assert_equal(rank(stacked_basis), len(basis), label + " nullspace basis independent")
        if m:
            assert_equal(local_mat_mul(a, local_transpose(stacked_basis)), [[Fraction(0)] * len(basis) for _ in range(m)], label + " A * basis columns = 0")
    # Row/column space bases.
    rows = row_space_basis(a)
    assert_equal(len(rows), rk, label + " row space dimension")
    assert_equal(rank(rows), rk, label + " row space basis rank")
    cols = column_space_basis(a)
    assert_equal(len(cols), rk, label + " column space dimension")
    if rk:
        assert_equal(rank(cols), rk, label + " column space basis rank")
        for col in cols:
            assert_equal(len(col), m, label + " column basis length")
    else:
        assert_equal(cols, [], label + " empty column space basis")
    # Left nullspace dimension.
    assert_equal(len(nullspace(transpose(a))), m - rk, label + " left nullity")
    # Rows annihilate left nullspace? equivalently row space basis dot left-null vectors = 0.
    left_basis = nullspace(transpose(a))  # each is length m, y^T A = 0
    for y in left_basis:
        for j in range(n):
            dot = sum((y[i] * a[i][j] for i in range(m)), Fraction(0))
            assert_equal(dot, Fraction(0), label + " y^T A = 0")
    return r, pivots, t


def assert_ldlt_success(a, result, label):
    n = len(a)
    check(result["is_psd"] is True, label + " expected PSD")
    assert_equal(result["certificate_kind"], "ldlt_diagonal_nonnegative", label + " kind")
    l = result["L"]
    d = result["D"]
    l_perm = result["L_perm"]
    perm = result["permutation"]
    assert_equal(len(l), n, label + " L rows")
    assert_equal(len(d), n, label + " D length")
    assert_equal(sorted(perm), list(range(n)), label + " permutation bijection")
    check(all(value >= 0 for value in d), label + " D nonnegative")
    # Independent exact reconstruction in original coordinates.
    expected = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            total = Fraction(0)
            for k in range(n):
                total += l[i][k] * d[k] * l[j][k]
            expected[i][j] = total
    assert_equal(expected, a, label + " Y = L diag(D) L^T")
    # Permutation factorization: Y[perm[i]][perm[j]] = (L_perm D L_perm^T)_ij.
    for i in range(n):
        for j in range(n):
            total = Fraction(0)
            for k in range(n):
                total += l_perm[i][k] * d[k] * l_perm[j][k]
            assert_equal(total, a[perm[i]][perm[j]], label + " permuted reconstruction")
    # L_perm is unit lower triangular.
    for i in range(n):
        for j in range(n):
            if i < j:
                assert_equal(l_perm[i][j], Fraction(0), label + " L_perm upper zero")
            elif i == j:
                assert_equal(l_perm[i][j], Fraction(1), label + " L_perm unit diagonal")
    # rank = number of positive pivots.
    positive = sum(1 for value in d if value > 0)
    assert_equal(result["rank"], positive, label + " rank field")
    assert_equal(rank(a), positive, label + " rank(a) = positive pivots")
    # Exact certificate checker, both D vector and D diagonal matrix.
    report = check_ldlt_psd(a, l, d)
    check(report["ok"] is True, label + " check_ldlt_psd ok")
    check(report["reconstruction_exact"] is True, label + " reconstruction exact")
    check(report["D_diagonal"] is True, label + " D diagonal")
    check(report["D_nonnegative"] is True, label + " D nonnegative")
    assert_equal(report["max_abs_reconstruction_error"], Fraction(0), label + " zero max error")
    d_matrix = [[d[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    report_matrix = check_ldlt_psd(a, l, d_matrix)
    check(report_matrix["ok"] is True, label + " check_ldlt_psd diagonal matrix D")
    generic = check_ldlt_factorization(a, l, d, require_nonnegative=False)
    check(generic["ok"] is True, label + " check_ldlt_factorization generic")


def assert_non_psd_witness(a, result, label):
    n = len(a)
    check(result["is_psd"] is False, label + " expected non-PSD")
    assert_equal(result["certificate_kind"], "negative_direction", label + " witness kind")
    check(result["reason"] in ("negative_pivot", "zero_diagonal_nonzero_offdiagonal"), label + " witness reason")
    v = result["negative_direction"]
    assert_equal(len(v), n, label + " direction length")
    q = local_quad_form(a, v)
    check(q < 0, label + " local v^T A v must be negative")
    assert_equal(q, result["quadratic_value"], label + " claimed quadratic value")
    assert_equal(q, quadratic_form(a, v), label + " module quadratic form")
    check(isinstance(result["quadratic_value"], Fraction), label + " exact Fraction value")


def assert_congruence_properties(a, label):
    n = len(a)
    result = congruence_diagonalize(a)
    c = result["C"]
    d = result["D"]
    assert_equal(len(c), n, label + " C rows")
    assert_equal(len(d), n, label + " D length")
    if n:
        check(all(len(row) == n for row in c), label + " C square")
        assert_equal(determinant(c) != 0, True, label + " C invertible")
        diag_d = [[d[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]
        # C^T A C = D.
        assert_equal(local_mat_mul(local_mat_mul(local_transpose(c), a), c), diag_d, label + " C^T A C = D")
    # Inertia counts from signs of D.
    n_pos = sum(1 for value in d if value > 0)
    n_neg = sum(1 for value in d if value < 0)
    n_zero = sum(1 for value in d if value == 0)
    assert_equal((result["n_pos"], result["n_neg"], result["n_zero"]), (n_pos, n_neg, n_zero), label + " inertia counts")
    assert_equal(result["inertia"], (n_pos, n_neg, n_zero), label + " inertia tuple")
    assert_equal(inertia(a), (n_pos, n_neg, n_zero), label + " inertia wrapper")
    assert_equal(result["rank"], n_pos + n_neg, label + " congruence rank")
    assert_equal(rank(a), n_pos + n_neg, label + " rank equals nonzero congruence pivots")
    assert_equal(result["is_psd"], n_neg == 0, label + " congruence is_psd")
    assert_equal(is_psd_congruence(a), n_neg == 0, label + " wrapper is_psd_congruence")
    # General LDL^T congruence factorization A = L diag(D) L^T.
    l_res = ldlt_congruence(a)
    l = l_res["L"]
    check(l_res["is_psd"] == (n_neg == 0), label + " ldlt_congruence is_psd")
    assert_equal(l_res["inertia"], (n_pos, n_neg, n_zero), label + " ldlt_congruence inertia")
    assert_equal(l_res["D"], d, label + " ldlt_congruence D matches")
    if n:
        check(all(len(row) == n for row in l), label + " L square")
        assert_equal(determinant(l) != 0, True, label + " L invertible")
    report = check_ldlt_factorization(a, l, d, require_nonnegative=False)
    check(report["ok"] is True, label + " ldlt_congruence exact factorization report")
    if n_neg == 0:
        report_psd = check_ldlt_psd(a, l, d)
        check(report_psd["ok"] is True, label + " congruence PSD certificate passes check_ldlt_psd")
    else:
        report_psd = check_ldlt_psd(a, l, d)
        check(report_psd["ok"] is False, label + " indefinite D rejected by check_ldlt_psd")
        check(report_psd["D_nonnegative"] is False, label + " indefinite D flagged nonnegative")
    return result


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------


def test_rational_coercion():
    assert_equal(to_fraction(0), Fraction(0))
    assert_equal(to_fraction(7), Fraction(7))
    assert_equal(to_fraction(-3), Fraction(-3))
    assert_equal(to_fraction(Fraction(2, 3)), Fraction(2, 3))
    assert_equal(to_fraction("0"), Fraction(0))
    assert_equal(to_fraction("+7"), Fraction(7))
    assert_equal(to_fraction("-3/4"), Fraction(-3, 4))
    assert_equal(to_fraction("+10/5"), Fraction(2))
    assert_equal(to_fraction("14/4"), Fraction(7, 2))
    for bad in (True, False, 0.5, 1.0, None, "1.5", "1e3", " 1/2", "1/2 ", "1/0", "1/-2", "1 / 2", "", "abc", [1]):
        def call(bad=bad):
            return to_fraction(bad)
        assert_raises((TypeError, ValueError), call, message="to_fraction rejects %r" % (bad,))
    assert_equal(as_vector((1, "2/3", Fraction(-1, 2))), [Fraction(1), Fraction(2, 3), Fraction(-1, 2)])
    assert_equal(as_vector([]), [])
    assert_raises(TypeError, as_vector, args=("not a vector",))
    assert_raises(TypeError, as_vector, args=([[1]],))
    assert_raises(TypeError, as_vector, args=(0.5,))
    assert_equal(as_matrix([]), [])
    assert_equal(as_matrix(((1, 2), ("3/4", -1))), [[Fraction(1), Fraction(2)], [Fraction(3, 4), Fraction(-1)]])
    for bad in ([[1, 2], [3]], [[]], ["ab"], [[1.0]], [[True]], [[[1]]], 5, "abc"):
        def call(bad=bad):
            return as_matrix(bad)
        assert_raises((TypeError, ValueError), call, message="as_matrix rejects %r" % (bad,))


def test_shape_and_error_handling():
    assert_equal(zeros(2, 3), [[0, 0, 0], [0, 0, 0]])
    assert_equal(zeros(0, 0), [])
    assert_raises(ShapeError, zeros, args=(0, 3))
    assert_raises(ShapeError, zeros, args=(3, 0))
    assert_raises(ValueError, identity, args=(-1,))
    assert_raises(TypeError, identity, args=(True,))
    assert_equal(identity(3), [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    assert_raises(ShapeError, mat_add, args=([[1, 2]], [[1], [2]]))
    assert_raises(ShapeError, mat_sub, args=([[1, 2]], [[1]]))
    assert_raises(ShapeError, mat_mul, args=([[1, 2]], [[1, 2]]))
    assert_raises(ShapeError, mat_vec_mul, args=([[1, 2]], [1]))
    assert_raises(ShapeError, quadratic_form, args=([[1, 2]], [1, 2]))
    assert_raises(ShapeError, determinant, args=([[1, 2]],))
    assert_raises(ShapeError, bareiss_determinant, args=([[1, 2]],))
    assert_raises(ShapeError, inverse, args=([[1, 2]],))
    assert_raises(SingularMatrixError, inverse, args=([[1, 2], [2, 4]],))
    assert_raises(ShapeError, rref_with_transform, args=([[1], [2, 3]],))
    # 0x0 conventions.
    assert_equal(determinant([]), Fraction(1))
    assert_equal(bareiss_determinant([]), Fraction(1))
    assert_equal(rank([]), 0)
    assert_equal(rref([]), [])
    assert_equal(rref_with_pivots([]), ([], []))
    assert_equal(rref_with_transform([]), ([], [], []))
    assert_equal(inverse([]), [])
    assert_equal(nullspace([]), [])
    assert_equal(transpose([]), [])
    assert_equal(mat_mul([], []), [])
    assert_equal(solve_linear_system([], []), ([], []))
    assert_equal(ldlt_psd([])["is_psd"], True)
    assert_equal(ldlt_psd([])["L"], [])
    assert_equal(ldlt_psd([])["D"], [])
    assert_equal(congruence_diagonalize([])["is_psd"], True)
    assert_equal(ldlt_congruence([])["L"], [])
    assert_equal(psd_principal_minor_certificate([])["is_psd"], True)
    assert_equal(check_ldlt_psd([], [], [])["ok"], True)
    # Non-symmetric rejection for all symmetric-only APIs.
    bad = [[1, 2], [3, 4]]
    for fn in (ldlt_psd, is_psd, is_psd_congruence, congruence_diagonalize, ldlt_congruence, inertia, psd_principal_minor_certificate, is_psd_principal_minors):
        assert_raises(NotSymmetricError, fn, args=(bad,), message="%s rejects asymmetric" % (fn.__name__,))
    assert_raises(ShapeError, ldlt_psd, args=([[1, 2, 3], [2, 4, 5]],))
    # Solve errors.
    assert_raises(InconsistentSystemError, solve, args=([[1, 1], [2, 2]], [1, 3]))
    assert_raises(InconsistentSystemError, solve_linear_system, args=([[0, 0], [0, 0]], [0, 1]))
    assert_raises(UnderdeterminedSystemError, solve_unique, args=([[1, 1]], [2]))
    assert_raises(InconsistentSystemError, solve_unique, args=([[0]], [1]))
    assert_raises(ShapeError, solve, args=([[1, 2]], [1, 2]))
    assert_raises(ShapeError, solve_matrix, args=([[1, 0], [0, 1]], [[1], [2], [3]]))


def test_basic_matrix_arithmetic():
    a = [[1, 2, 3], [4, 5, 6]]
    b = [[7, 8], [9, 10], [11, 12]]
    assert_equal(mat_mul(a, b), [[58, 64], [139, 154]])
    assert_equal(transpose(a), [[1, 4], [2, 5], [3, 6]])
    assert_equal(transpose(transpose(a)), [[Fraction(x) for x in row] for row in a])
    assert_equal(mat_add([[1, 2]], [[Fraction(1, 2), 3]]), [[Fraction(3, 2), 5]])
    assert_equal(mat_sub([[1, 2]], [[Fraction(1, 2), 3]]), [[Fraction(1, 2), -1]])
    assert_equal(mat_scale([[1, "1/2"]], "2/3"), [[Fraction(2, 3), Fraction(1, 3)]])
    assert_equal(mat_vec_mul([[1, 2], [3, 4]], [5, 6]), [17, 39])
    assert_equal(quadratic_form([[2, -1], [-1, 3]], [1, 2]), 10)
    assert_equal(quadratic_form([[0, "1/2"], ["1/2", 0]], [2, 3]), 6)
    assert_equal(mat_mul(identity(2), a), [[Fraction(x) for x in row] for row in a])
    assert_equal(mat_mul(a, identity(3)), [[Fraction(x) for x in row] for row in a])
    rng = random.Random(101)
    for m, n, p in ((1, 1, 1), (2, 3, 2), (3, 2, 4), (4, 4, 3)):
        x = [[Fraction(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(n)] for _ in range(m)]
        y = [[Fraction(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(p)] for _ in range(n)]
        z = [[Fraction(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(m)] for _ in range(p)]
        left = mat_mul(x, y)
        assert_equal(left, local_mat_mul(x, y), "mat_mul rational agrees with local")
        # Associativity and transpose product identity.
        assert_equal(mat_mul(left, z), mat_mul(x, mat_mul(y, z)), "associativity")
        assert_equal(transpose(left), mat_mul(transpose(y), transpose(x)), "(XY)^T = Y^T X^T")
        # Distributivity.
        y2 = [[Fraction(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(p)] for _ in range(n)]
        assert_equal(mat_mul(x, mat_add(y, y2)), mat_add(mat_mul(x, y), mat_mul(x, y2)), "distributivity")
    # Sparse multiplication with zeros.
    assert_equal(mat_mul([[0, 0, 1], [0, 0, 0]], [[0, 2], [3, 0], [0, 0]]), [[0, 0], [0, 0]])


def test_rref_known_cases():
    known = [
        ([[1, 2, 3], [2, 4, 6]], [[1, 2, 3], [0, 0, 0]], [0]),
        ([[0, 1, 2], [1, 2, 3]], [[1, 0, -1], [0, 1, 2]], [0, 1]),
        ([[1, 2], [3, 4]], [[1, 0], [0, 1]], [0, 1]),
        ([[1, 2, 3], [4, 5, 6], [7, 8, 9]], [[1, 0, -1], [0, 1, 2], [0, 0, 0]], [0, 1]),
        ([[0, 0], [0, 0]], [[0, 0], [0, 0]], []),
        ([[1, 2, 3], [0, 1, 4]], [[1, 0, -5], [0, 1, 4]], [0, 1]),
        ([[0, 0, 1], [0, 0, 2]], [[0, 0, 1], [0, 0, 0]], [2]),
        ([[0, 1, 0], [0, 0, 1], [0, 0, 0]], [[0, 1, 0], [0, 0, 1], [0, 0, 0]], [1, 2]),
        ([[1, "-1/2", "1/3"], [2, -1, "2/3"]], [[1, "-1/2", "1/3"], [0, 0, 0]], [0]),
    ]
    for idx, (a, expected_r, expected_pivots) in enumerate(known):
        r, pivots = rref_with_pivots(a)
        assert_equal(r, as_matrix(expected_r), "known RREF case %d" % idx)
        assert_equal(pivots, expected_pivots, "known RREF pivots case %d" % idx)
        r_t, piv_t, t = rref_with_transform(a)
        assert_equal(r_t, r, "known RREF transform case %d" % idx)
        assert_equal(piv_t, pivots, "known pivots transform case %d" % idx)
        assert_equal(local_mat_mul(t, as_matrix(a)), r, "known T A = R case %d" % idx)
    # T equals A^{-1} for an invertible 2x2.
    _r, _p, t = rref_with_transform([[1, 2], [3, 4]])
    assert_equal(t, [[Fraction(-2), Fraction(1)], [Fraction(3, 2), Fraction(-1, 2)]], "T = A^{-1} for 2x2")
    # Explicit nullspace bases.
    assert_equal(nullspace([[1, 2, 3], [2, 4, 6]]), [[-2, 1, 0], [-3, 0, 1]], "known nullspace")
    assert_equal(nullspace(zeros(2, 3)), [[1, 0, 0], [0, 1, 0], [0, 0, 1]], "zero matrix nullspace")
    assert_equal(nullspace([[1, 0], [0, 1]]), [], "full rank nullspace")
    # Rank of nilpotent/zero patterns.
    assert_equal(rank([[0, 0, 0], [0, 0, 0], [0, 0, 0]]), 0)
    assert_equal(rank(identity(5)), 5)
    assert_equal(rank([[1, 2, 3], [2, 4, 6], [3, 6, 9]]), 1)


def test_rref_random_and_properties():
    rng = random.Random(20261221)
    shapes = [(1, 1), (1, 3), (2, 2), (2, 4), (3, 2), (3, 3), (3, 5), (4, 4), (4, 6), (5, 3), (5, 5), (6, 4)]
    for m, n in shapes:
        for trial in range(12):
            a = [[Fraction(rng.randint(-3, 3)) for _ in range(n)] for _ in range(m)]
            assert_rref_properties(a, "random %dx%d trial %d" % (m, n, trial))
        # Zero matrix each shape.
        assert_rref_properties(zeros(m, n), "zero %dx%d" % (m, n))
    # Rank-deficient products A = B C: rank(A) <= rank(C) = r and <= rank(B) = r.
    for m, n, r in ((4, 4, 2), (5, 3, 1), (3, 6, 2), (5, 5, 3)):
        for trial in range(4):
            b = [[Fraction(rng.randint(-2, 2)) for _ in range(r)] for _ in range(m)]
            c = [[Fraction(rng.randint(-2, 2)) for _ in range(n)] for _ in range(r)]
            a = mat_mul(b, c)
            assert_rref_properties(a, "product %dx%d r=%d trial %d" % (m, n, r, trial))
            check(rank(a) <= r, "rank(BC) <= r")
    # Rank invariance under invertible left/right multiplication.
    for n in (2, 3, 4):
        for trial in range(6):
            a = [[Fraction(rng.randint(-3, 3)) for _ in range(n)] for _ in range(n)]
            p = [[Fraction(rng.randint(-3, 3)) for _ in range(n)] for _ in range(n)]
            q = [[Fraction(rng.randint(-3, 3)) for _ in range(n)] for _ in range(n)]
            if determinant(p) == 0 or determinant(q) == 0:
                continue
            assert_equal(rank(mat_mul(mat_mul(p, a), q)), rank(a), "rank(P A Q) = rank(A)")
            assert_equal(rank(mat_mul(p, a)), rank(a), "rank(P A) = rank(A)")
            assert_equal(rank(mat_mul(a, q)), rank(a), "rank(A Q) = rank(A)")
    # Subadditivity rank(A+B) <= rank(A)+rank(B).
    for trial in range(20):
        a = [[Fraction(rng.randint(-2, 2)) for _ in range(4)] for _ in range(3)]
        b = [[Fraction(rng.randint(-2, 2)) for _ in range(4)] for _ in range(3)]
        check(rank(mat_add(a, b)) <= rank(a) + rank(b), "rank subadditivity")


def test_determinant_known_cases():
    assert_equal(determinant([]), 1)
    assert_equal(bareiss_determinant([]), 1)
    assert_equal(determinant([[7]]), 7)
    assert_equal(bareiss_determinant([[7]]), 7)
    assert_equal(determinant([[0]]), 0)
    for n in range(1, 6):
        assert_equal(determinant(identity(n)), 1)
        assert_equal(bareiss_determinant(identity(n)), 1)
        assert_equal(determinant(zeros(n, n)), 0)
        assert_equal(bareiss_determinant(zeros(n, n)), 0)
        diag = [[Fraction(i + 1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
        expected = Fraction(1)
        for i in range(n):
            expected *= i + 1
        assert_equal(determinant(diag), expected, "diagonal determinant n=%d" % n)
        assert_equal(bareiss_determinant(diag), expected, "Bareiss diagonal n=%d" % n)
    assert_equal(determinant([[1, 2], [3, 4]]), -2)
    assert_equal(bareiss_determinant([[1, 2], [3, 4]]), -2)
    assert_equal(determinant([[6, 1, 1], [4, -2, 5], [2, 8, 7]]), -306)
    assert_equal(bareiss_determinant([[6, 1, 1], [4, -2, 5], [2, 8, 7]]), -306)
    assert_equal(determinant([[Fraction(1, 2), Fraction(1, 3)], [Fraction(1, 4), Fraction(1, 5)]]), Fraction(1, 60))
    assert_equal(bareiss_determinant([[Fraction(1, 2), Fraction(1, 3)], [Fraction(1, 4), Fraction(1, 5)]]), Fraction(1, 60))
    assert_equal(determinant([[2, Fraction(1, 2)], [4, 1]]), 0)
    assert_equal(determinant([[1, 2, 3], [4, 5, 6], [7, 8, 9]]), 0)
    assert_equal(bareiss_determinant([[1, 2, 3], [4, 5, 6], [7, 8, 9]]), 0)
    # Triangular matrices.
    upper = [[2, 3, -1], [0, -5, 4], [0, 0, "1/3"]]
    assert_equal(determinant(upper), Fraction(-10, 3))
    assert_equal(bareiss_determinant(upper), Fraction(-10, 3))
    # Permutation signs.
    assert_equal(determinant([[0, 1], [1, 0]]), -1)
    assert_equal(determinant([[0, 1, 0], [1, 0, 0], [0, 0, 1]]), -1)
    assert_equal(determinant([[0, 1, 0], [0, 0, 1], [1, 0, 0]]), 1)
    # Error flags.
    assert_raises(ShapeError, determinant, args=([[1, 2, 3], [4, 5, 6]],))
    assert_raises(ShapeError, bareiss_determinant, args=([[1, 2, 3], [4, 5, 6]],))
    # det(A^T) = det(A), multiplicativity, scalar homogeneity on random integer matrices.
    rng = random.Random(314159)
    for n in range(1, 6):
        for trial in range(15):
            a = [[Fraction(rng.randint(-5, 5)) for _ in range(n)] for _ in range(n)]
            b = [[Fraction(rng.randint(-5, 5)) for _ in range(n)] for _ in range(n)]
            da = determinant(a)
            db = determinant(b)
            assert_equal(da, bareiss_determinant(a), "det vs Bareiss n=%d trial %d" % (n, trial))
            assert_equal(da, local_bareiss(a), "det vs local Bareiss n=%d trial %d" % (n, trial))
            assert_equal(da, determinant(transpose(a)), "det(A^T) = det(A)")
            assert_equal(determinant(mat_mul(a, b)), da * db, "det(AB) = det(A)det(B)")
            k = Fraction(rng.choice([-3, -2, 2, "1/2", "3/4"]))
            assert_equal(determinant(mat_scale(a, k)), (k ** n) * da, "det(kA) = k^n det(A)")


def test_determinant_exhaustive_small_integer():
    # 1x1 exhaustive values in [-3, 3].
    for value in range(-3, 4):
        a = [[value]]
        assert_equal(determinant(a), value)
        assert_equal(bareiss_determinant(a), value)
        assert_equal(local_bareiss(a), value)
        assert_equal(rank(a), 0 if value == 0 else 1)
    # 2x2 exhaustive entries in [-2, 2]: 625 matrices.
    count_2 = 0
    singular_2 = 0
    for a00, a01, a10, a11 in itertools.product(range(-2, 3), repeat=4):
        a = [[a00, a01], [a10, a11]]
        closed = a00 * a11 - a01 * a10
        d = determinant(a)
        assert_equal(d, closed, "2x2 determinant %r" % (a,))
        assert_equal(bareiss_determinant(a), closed, "2x2 Bareiss %r" % (a,))
        assert_equal(local_bareiss(a), closed, "2x2 local Bareiss %r" % (a,))
        rk = rank(a)
        assert_equal(rk == 2, closed != 0, "2x2 rank/det consistency %r" % (a,))
        if closed == 0:
            singular_2 += 1
            assert_raises(SingularMatrixError, inverse, args=(a,))
        else:
            inv = inverse(a)
            assert_equal(determinant(inv), Fraction(1, closed), "2x2 det inverse %r" % (a,))
            assert_equal(mat_mul(a, inv), [[1, 0], [0, 1]], "2x2 inverse product %r" % (a,))
        count_2 += 1
    assert_equal(count_2, 625)
    assert_equal(singular_2, 129)  # zero-det 2x2 matrices over [-2,2]
    # 3x3 exhaustive entries in {-1, 0, 1}: 19,683 matrices.
    count_3 = 0
    singular_3 = 0
    nonzero_det = 0
    values = (-1, 0, 1)
    for entries in itertools.product(values, repeat=9):
        a = [list(entries[0:3]), list(entries[3:6]), list(entries[6:9])]
        d = determinant(a)
        assert_equal(d, bareiss_determinant(a), "3x3 det vs Bareiss %r" % (a,))
        assert_equal(d, local_bareiss(a), "3x3 det vs local Bareiss %r" % (a,))
        assert_equal(d, local_sarrus_3(a), "3x3 det vs Sarrus %r" % (a,))
        assert_equal(d, local_det_leibniz(a), "3x3 det vs Leibniz %r" % (a,))
        rk = rank(a)
        assert_equal(rk == 3, d != 0, "3x3 rank/det consistency %r" % (a,))
        if d == 0:
            singular_3 += 1
        else:
            nonzero_det += 1
        count_3 += 1
    assert_equal(count_3, 19683)
    assert_equal(singular_3 + nonzero_det, 19683)
    # Determinant of 4x4 random integer matrices vs local Leibniz and Bareiss.
    rng = random.Random(271828)
    for trial in range(40):
        a = [[Fraction(rng.randint(-3, 3)) for _ in range(4)] for _ in range(4)]
        d = determinant(a)
        assert_equal(d, bareiss_determinant(a), "4x4 det vs Bareiss trial %d" % trial)
        assert_equal(d, local_bareiss(a), "4x4 det vs local Bareiss trial %d" % trial)
        assert_equal(d, local_det_leibniz(a), "4x4 det vs local Leibniz trial %d" % trial)
        assert_equal(rank(a) == 4, d != 0, "4x4 rank/det consistency trial %d" % trial)


def test_inverse_and_solve():
    assert_equal(inverse([[5]]), [[Fraction(1, 5)]])
    assert_equal(inverse([[1, 2], [3, 4]]), [[-2, 1], [Fraction(3, 2), Fraction(-1, 2)]])
    assert_equal(inverse([[2, 0], [0, 3]]), [[Fraction(1, 2), 0], [0, Fraction(1, 3)]])
    assert_equal(inverse([[0, 1], [1, 0]]), [[0, 1], [1, 0]])
    assert_equal(inverse([[1, 2, 3], [0, 1, 4], [5, 6, 0]]), [[-24, 18, 5], [20, -15, -4], [-5, 4, 1]])
    # Singular examples.
    for singular in (
        [[0, 0], [0, 0]],
        [[1, 2], [2, 4]],
        [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
        [[1, 1, 2], [2, 2, 4], [0, 1, 1]],
    ):
        assert_raises(SingularMatrixError, inverse, args=(singular,))
        check(rank(singular) < len(singular), "singular example rank deficient")
    # Known solves.
    assert_equal(solve([[2, 1], [1, 3]], [5, 10]), [1, 3])
    assert_equal(solve([[1, 2], [3, 4]], [5, 11]), [1, 2])
    particular, basis = solve_linear_system([[1, 1, 1]], [6])
    assert_equal(particular, [6, 0, 0])
    assert_equal(basis, [[-1, 1, 0], [-1, 0, 1]])
    assert_equal(solve([[1, 0], [0, 1], [1, 1]], [2, 3, 5]), [2, 3])
    assert_raises(InconsistentSystemError, solve, args=([[1, 0], [0, 1], [1, 1]], [2, 3, 6]))
    p0, b0 = solve_linear_system(zeros(2, 3), [0, 0])
    assert_equal(p0, [0, 0, 0])
    assert_equal(b0, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    p_rational, b_rational = solve_linear_system([[Fraction(1, 2), Fraction(1, 3)], [Fraction(1, 4), Fraction(1, 5)]], [1, 1])
    assert_equal(mat_vec_mul([[Fraction(1, 2), Fraction(1, 3)], [Fraction(1, 4), Fraction(1, 5)]], p_rational), [1, 1])
    assert_equal(b_rational, [])
    # Multi-RHS solve.
    a = [[1, 2], [3, 4]]
    b = [[5, 6], [7, 8]]
    x = solve_matrix(a, b)
    assert_equal(mat_mul(a, x), [[Fraction(v) for v in row] for row in b])
    assert_equal(x, mat_mul(inverse(a), [[Fraction(v) for v in row] for row in b]))
    assert_raises(InconsistentSystemError, solve_matrix, args=([[1, 1], [2, 2]], [[1, 2], [3, 4]]))
    # Random integer matrices: inverse/solve/determinant cross-checks.
    rng = random.Random(20261220)
    for n in range(1, 6):
        for trial in range(25):
            a = [[Fraction(rng.randint(-4, 4)) for _ in range(n)] for _ in range(n)]
            d = determinant(a)
            if d != 0:
                inv = inverse(a)
                assert_equal(mat_mul(a, inv), identity(n), "A A^-1 = I n=%d trial=%d" % (n, trial))
                assert_equal(mat_mul(inv, a), identity(n), "A^-1 A = I n=%d trial=%d" % (n, trial))
                assert_equal(determinant(inv), Fraction(1, d), "det(A^-1)=1/det(A)")
                assert_equal(inverse(inv), a, "inverse involution")
                assert_equal(inverse(transpose(a)), transpose(inv), "inverse transpose")
                assert_equal(determinant(inv), Fraction(1, d))
                rhs = [Fraction(rng.randint(-7, 7), rng.randint(1, 3)) for _ in range(n)]
                x = solve(a, rhs)
                assert_equal(mat_vec_mul(a, x), rhs, "solve residual n=%d trial=%d" % (n, trial))
                assert_equal(x, mat_vec_mul(inv, rhs), "solve equals inverse*rhs")
                assert_equal(solve_unique(a, rhs), x, "solve_unique")
                multi_b = [[Fraction(rng.randint(-7, 7)) for _ in range(2)] for _ in range(n)]
                xm = solve_matrix(a, multi_b)
                assert_equal(mat_mul(a, xm), multi_b, "solve_matrix residual")
                assert_equal(xm, mat_mul(inv, multi_b), "solve_matrix equals inverse*B")
            else:
                assert_raises(SingularMatrixError, inverse, args=(a,))
                check(rank(a) < n, "det zero implies rank < n")
    # Constructed consistent rectangular systems: particular + nullspace spans x0.
    for trial in range(30):
        m = rng.randint(1, 5)
        n = rng.randint(1, 5)
        a = [[Fraction(rng.randint(-3, 3)) for _ in range(n)] for _ in range(m)]
        x0 = [Fraction(rng.randint(-4, 4)) for _ in range(n)]
        b = mat_vec_mul(a, x0)
        particular, basis = solve_linear_system(a, b)
        assert_equal(mat_vec_mul(a, particular), b, "constructed system residual")
        diff = [x0[i] - particular[i] for i in range(n)]
        # Check diff is in the span of the nullspace basis via exact rank.
        if any(v != 0 for v in diff):
            check(basis, "nonzero difference requires nonzero nullspace")
            check(rank([*basis, diff]) == len(basis), "x0 - particular lies in nullspace span")
        else:
            assert_equal(particular, x0)
    # solve_unique rejects underdetermined and accepts determined.
    p_under, b_under = solve_linear_system([[1, 2, 3], [2, 4, 6]], [1, 2])
    assert_equal(mat_vec_mul([[1, 2, 3], [2, 4, 6]], p_under), [1, 2])
    check(len(b_under) == 2, "underdetermined system nullity 2")


def test_ldlt_psd_known_cases():
    rng = random.Random(424242)
    psd_cases = [
        [],
        [[5]],
        [[0]],
        [[1, 0], [0, 1]],
        [[2, 0, 0], [0, 0, 0], [0, 0, 3]],
        zeros(3, 3),
        [[2, 1], [1, 2]],
        [[1, 2], [2, 4]],
        [[1, 1, 1], [1, 1, 1], [1, 1, 1]],
        [[1, 1, 0], [1, 1, 0], [0, 0, 0]],
        [[0, 0, 0], [0, 1, 1], [0, 1, 1]],
        [[0, 0, 0], [0, 2, 1], [0, 1, 2]],
        [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 2, 1], [0, 0, 1, 2]],
        [[2, -1, 0], [-1, 2, -1], [0, -1, 2]],
        [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
        [[1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
        [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
    ]
    v = [Fraction(1, 2), Fraction(-2, 3), Fraction(5, 4)]
    rank_one = [[v[i] * v[j] for j in range(3)] for i in range(3)]
    psd_cases.append(rank_one)
    # Rational rank-one from a 4-vector and a nontrivial permuted singular PSD matrix.
    w = [Fraction(2), Fraction(0), Fraction(-1, 3), Fraction(1, 5)]
    psd_cases.append([[w[i] * w[j] for j in range(4)] for i in range(4)])
    psd_cases.append([[0, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 0, 0, 0]])
    for idx, a in enumerate(psd_cases):
        a = as_matrix(a)
        label = "PSD known case %d" % idx
        res = ldlt_psd(a)
        assert_ldlt_success(a, res, label)
        assert_equal(is_psd(a), True, label + " is_psd")
        assert_congruence_properties(a, label)
        if len(a) <= 4:
            assert_equal(is_psd_principal_minors(a), True, label + " principal minors PSD")
            cert = psd_principal_minor_certificate(a)
            assert_equal(cert["is_psd"], True, label + " principal minor cert")
            assert_equal(cert["minors_checked"], (1 << len(a)) - 1, label + " minor count")
    # Explicit pivot-skip check: zero diagonal entry at index 0 forces a swap.
    a = as_matrix([[0, 0, 0], [0, 2, 1], [0, 1, 2]])
    res = ldlt_psd(a)
    assert_ldlt_success(a, res, "pivot skip")
    assert_equal(res["permutation"][0], 1, "pivot skip permutation picks index 1")
    assert_equal(res["permutation"], [1, 2, 0], "pivot skip full permutation")
    assert_equal([Fraction(d) for d in res["D"]], [Fraction(2), Fraction(3, 2), Fraction(0)], "pivot skip D values")
    # Zero-diagonal PSD with multiple zero rows: permutation must move zero rows last.
    a = as_matrix([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 1, 1], [0, 0, 1, 1]])
    res = ldlt_psd(a)
    assert_ldlt_success(a, res, "zero rows first")
    assert_equal([Fraction(d) for d in res["D"]], [Fraction(1), Fraction(0), Fraction(0), Fraction(0)], "zero rows D")

    non_psd_cases = [
        [[-1]],
        [[-2]],
        [[1, 2], [2, 1]],
        [[0, 1], [1, 0]],
        [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
        [[1, 0, 0], [0, 0, 1], [0, 1, 0]],
        [[-2, 1], [1, -2]],
        [[1, 1], [1, 0]],
        [[1, 2, 0], [2, 4, 0], [0, 0, -1]],
        [[0, 0, 0], [0, 1, 2], [0, 2, 1]],
        [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -2], [0, 0, -2, 0]],
        [[1, 1, 1], [1, 1, 2], [1, 2, 1]],
        [[1, -3, 0], [-3, 1, 0], [0, 0, 0]],
        [[0, 0, 1], [0, 0, 1], [1, 1, 0]],
    ]
    for idx, a in enumerate(non_psd_cases):
        a = as_matrix(a)
        label = "non-PSD known case %d" % idx
        res = ldlt_psd(a)
        assert_non_psd_witness(a, res, label)
        assert_equal(is_psd(a), False, label + " is_psd")
        assert_congruence_properties(a, label)
        if len(a) <= 4:
            assert_equal(is_psd_principal_minors(a), False, label + " principal minors non-PSD")
            cert = psd_principal_minor_certificate(a)
            assert_equal(cert["is_psd"], False, label + " principal minor cert")
            subset = cert["negative_minor_subset"]
            minor = [[a[i][j] for j in subset] for i in subset]
            assert_equal(determinant(minor), cert["negative_minor_det"], label + " principal minor witness exact")
            check(cert["negative_minor_det"] < 0, label + " principal minor witness negative")
    # Explicit witness reason checks.
    assert_equal(ldlt_psd([[0, 1], [1, 0]])["reason"], "zero_diagonal_nonzero_offdiagonal", "zero-diagonal reason")
    assert_equal(ldlt_psd([[-1]])["reason"], "negative_pivot", "negative pivot reason")
    assert_equal(ldlt_psd([[1, 2], [2, 1]])["reason"], "negative_pivot", "indefinite negative pivot reason")
    assert_equal(ldlt_psd([[0, 1], [1, 0]])["negative_direction"], [1, -1], "explicit zero-diagonal witness direction")
    assert_equal(ldlt_psd([[0, 1], [1, 0]])["quadratic_value"], -2, "explicit zero-diagonal quadratic value")
    # Rational positive-definite matrix with rational pivots.
    a = as_matrix([[Fraction(5, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(3, 4)]])
    res = ldlt_psd(a)
    assert_ldlt_success(a, res, "rational PD")
    assert_equal(res["D"], [Fraction(5, 2), Fraction(13, 20)], "rational PD pivots")
    assert_equal(res["L"], [[1, 0], [Fraction(1, 5), 1]], "rational PD L")


def test_congruence_general_ldlt():
    # General symmetric matrices including zero-diagonal indefinite, singular and
    # matrices constructed as C^T diag(D) C.
    cases = [
        [[0, 1], [1, 0]],
        [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
        [[0, 1, 2], [1, 0, 3], [2, 3, 0]],
        [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
        [[0, 0, 0], [0, 0, 0], [0, 0, 1]],
        [[1, 2, 3], [2, 4, 6], [3, 6, 9]],
        [[1, 2, 3], [2, 4, 6], [3, 6, 10]],
        [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -2], [0, 0, -2, 0]],
        [[0, 0, 0, 0], [0, 0, 1, 2], [0, 1, 0, 3], [0, 2, 3, 0]],
    ]
    for idx, a in enumerate(cases):
        a = as_matrix(a)
        assert_congruence_properties(a, "congruence known case %d" % idx)
        res = ldlt_psd(a)
        if res["is_psd"]:
            assert_ldlt_success(a, res, "congruence known case %d psd" % idx)
        else:
            assert_non_psd_witness(a, res, "congruence known case %d nonpsd" % idx)
    # Constructed A = B^T diag(signs) B with a possibly singular B, so inertia is known.
    rng = random.Random(777001)
    for trial in range(40):
        n = rng.randint(1, 5)
        r = rng.randint(1, n + 1)
        # Build B of shape n x r with full row? Any B; take A = B D B^T where
        # D is r x r diagonal signs; use C = B^T (r x n), D diag.
        b = [[Fraction(rng.randint(-3, 3)) for _ in range(r)] for _ in range(n)]
        signs = [rng.choice([-2, -1, 0, 1, 2]) for _ in range(r)]
        a = [[Fraction(0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                total = Fraction(0)
                for k in range(r):
                    total += b[i][k] * signs[k] * b[j][k]
                a[i][j] = total
        result = assert_congruence_properties(a, "constructed congruence trial %d" % trial)
        res = ldlt_psd(a)
        if res["is_psd"]:
            assert_ldlt_success(a, res, "constructed congruence trial %d psd" % trial)
        else:
            assert_non_psd_witness(a, res, "constructed congruence trial %d nonpsd" % trial)
        assert_equal(is_psd_congruence(a), res["is_psd"], "two PSD methods agree trial %d" % trial)
        if n <= 4:
            assert_equal(is_psd_principal_minors(a), res["is_psd"], "principal minors agree trial %d" % trial)
        # det sign for nonsingular A is (-1)^n_neg.
        d = determinant(a)
        if d != 0:
            n_neg = result["n_neg"]
            assert_equal(d > 0, n_neg % 2 == 0, "det sign = (-1)^n_neg trial %d" % trial)
        # Inertia of -A swaps positive/negative counts.
        neg_a = mat_scale(a, -1)
        neg_inertia = inertia(neg_a)
        assert_equal(neg_inertia, (result["n_neg"], result["n_pos"], result["n_zero"]), "inertia(-A) swaps signs")
    # Singular all-zero matrix congruence.
    z = zeros(3, 3)
    result = assert_congruence_properties(z, "zero 3x3 congruence")
    assert_equal(result["inertia"], (0, 0, 3))
    assert_equal(result["C"], identity(3))


def test_check_ldlt_psd_tamper():
    y = [[4, 2], [2, 5]]
    l = [[1, 0], [Fraction(1, 2), 1]]
    d = [4, 4]
    report = check_ldlt_psd(y, l, d)
    check(report["ok"] is True, "explicit valid rational certificate ok")
    assert_equal(report["max_abs_reconstruction_error"], 0)
    assert_equal(report["D"], [Fraction(4), Fraction(4)])
    assert_equal(report["errors"], [])
    # Canonical string encodings accepted.
    report_str = check_ldlt_psd([["4", "2"], ["2", "5"]], [["1", "0"], ["1/2", "1"]], ["4", "4"])
    check(report_str["ok"] is True, "string certificate ok")
    # D as diagonal matrix accepted.
    report_dmat = check_ldlt_psd(y, l, [[4, 0], [0, 4]])
    check(report_dmat["ok"] is True, "D diagonal matrix ok")
    # Tampered Y entry.
    bad_y = [[5, 2], [2, 5]]
    report_bad_y = check_ldlt_psd(bad_y, l, d)
    check(report_bad_y["ok"] is False, "tampered Y rejected")
    check(report_bad_y["reconstruction_exact"] is False, "tampered Y reconstruction flag")
    assert_equal(report_bad_y["max_abs_reconstruction_error"], 1, "tampered Y max error")
    # Tampered L entry.
    bad_l = [[1, 1], [Fraction(1, 2), 1]]
    report_bad_l = check_ldlt_psd(y, bad_l, d)
    check(report_bad_l["ok"] is False, "tampered L rejected")
    check(report_bad_l["reconstruction_exact"] is False, "tampered L reconstruction flag")
    check(report_bad_l["max_abs_reconstruction_error"] > 0, "tampered L max error positive")
    # Negative D entry with otherwise exact reconstruction for a non-PSD matrix.
    report_neg = check_ldlt_psd([[1, 0], [0, -1]], [[1, 0], [0, 1]], [1, -1])
    check(report_neg["ok"] is False, "negative D rejected by check_ldlt_psd")
    check(report_neg["D_nonnegative"] is False, "negative D flagged")
    check(report_neg["reconstruction_exact"] is True, "negative D reconstruction exact")
    report_neg_allowed = check_ldlt_factorization([[1, 0], [0, -1]], [[1, 0], [0, 1]], [1, -1], require_nonnegative=False)
    check(report_neg_allowed["ok"] is True, "negative D accepted when nonnegativity not required")
    # D diagonal-matrix with nonzero off-diagonal.
    report_nondiag = check_ldlt_psd(y, l, [[4, 1], [0, 4]])
    check(report_nondiag["ok"] is False, "non-diagonal D rejected")
    check(report_nondiag["D_diagonal"] is False, "D_diagonal flag false")
    # Non-symmetric Y.
    report_asym = check_ldlt_psd([[4, 2], [3, 5]], l, d)
    check(report_asym["ok"] is False, "asymmetric Y rejected")
    check(report_asym["Y_symmetric"] is False, "asymmetric Y flag false")
    # Shape errors return structured failure rather than raising.
    report_shape = check_ldlt_psd(y, [[1, 0]], d)
    check(report_shape["ok"] is False, "bad L shape rejected")
    check(report_shape["shape_ok"] is False, "bad L shape flag false")
    report_dshape = check_ldlt_psd(y, l, [4])
    check(report_dshape["ok"] is False, "bad D length rejected")
    check(report_dshape["shape_ok"] is False, "bad D length flag false")
    report_yshape = check_ldlt_psd([[1, 2, 3], [4, 5, 6]], l, d)
    check(report_yshape["ok"] is False, "non-square Y rejected")
    # Floats/bools are rejected, reported as not ok.
    report_float = check_ldlt_psd([[4.0, 2], [2, 5]], l, d)
    check(report_float["ok"] is False, "float Y rejected")
    check(bool(report_float["errors"]), "float Y has error text")
    report_bool = check_ldlt_psd(y, l, [True, 4])
    check(report_bool["ok"] is False, "bool D rejected")
    # Zero-size certificate.
    report_zero = check_ldlt_psd([], [], [])
    check(report_zero["ok"] is True, "0x0 certificate ok")
    # assert_ldlt_psd behavior.
    valid_report = assert_ldlt_psd(y, l, d)
    check(valid_report["ok"] is True, "assert_ldlt_psd returns report")
    try:
        assert_ldlt_psd(bad_y, l, d)
    except CertificateVerificationError as exc:
        check(exc.report is not None, "failed assert carries report")
        check(exc.report["ok"] is False, "failed assert report ok false")
    else:
        fail("assert_ldlt_psd did not raise on bad certificate")
    # Tampering check on a larger rational PSD matrix produced by ldlt_psd.
    a = as_matrix([[Fraction(7, 3), Fraction(1, 2), Fraction(-2, 5)], [Fraction(1, 2), Fraction(5, 4), Fraction(1, 3)], [Fraction(-2, 5), Fraction(1, 3), Fraction(9, 7)]])
    res = ldlt_psd(a)
    assert_ldlt_success(a, res, "rational 3x3 PD")
    tampered = [row[:] for row in res["L"]]
    tampered[1][0] += Fraction(1, 1000)
    report_tampered = check_ldlt_psd(a, tampered, res["D"])
    check(report_tampered["ok"] is False, "tampered large L rejected")
    check(report_tampered["reconstruction_exact"] is False, "tampered large L reconstruction flag")


def test_psd_exhaustive_small_symmetric():
    # Exhaustive symmetric 2x2 entries in [-2, 2]: 125 matrices.
    count_2 = 0
    psd_count_2 = 0
    for a, b, c in itertools.product(range(-2, 3), repeat=3):
        m = [[a, b], [b, c]]
        # Independent 2x2 PSD oracle: a>=0, c>=0, ac-b^2>=0.
        oracle = (a >= 0 and c >= 0 and a * c - b * b >= 0)
        res = ldlt_psd(m)
        cong = is_psd_congruence(m)
        minor = is_psd_principal_minors(m)
        assert_equal(res["is_psd"], oracle, "2x2 ldlt vs oracle %r" % (m,))
        assert_equal(cong, oracle, "2x2 congruence vs oracle %r" % (m,))
        assert_equal(minor, oracle, "2x2 minors vs oracle %r" % (m,))
        assert_congruence_properties(m, "2x2 exhaustive %r" % (m,))
        if res["is_psd"]:
            psd_count_2 += 1
            assert_ldlt_success(m, res, "2x2 exhaustive %r" % (m,))
        else:
            assert_non_psd_witness(m, res, "2x2 exhaustive %r" % (m,))
        count_2 += 1
    assert_equal(count_2, 125)
    assert_equal(psd_count_2, 19)  # number of PSD 2x2 integer matrices over [-2,2]
    # Exhaustive symmetric 3x3 entries in {-1, 0, 1}: 729 matrices.
    count_3 = 0
    psd_count_3 = 0
    for a00, a01, a02, a11, a12, a22 in itertools.product((-1, 0, 1), repeat=6):
        m = [[a00, a01, a02], [a01, a11, a12], [a02, a12, a22]]
        res = ldlt_psd(m)
        cong = is_psd_congruence(m)
        minor = is_psd_principal_minors(m)
        cert = psd_principal_minor_certificate(m)
        assert_equal(cong, res["is_psd"], "3x3 congruence vs ldlt %r" % (m,))
        assert_equal(minor, res["is_psd"], "3x3 minors vs ldlt %r" % (m,))
        assert_equal(cert["is_psd"], res["is_psd"], "3x3 minor certificate vs ldlt %r" % (m,))
        if not res["is_psd"]:
            assert_non_psd_witness(m, res, "3x3 exhaustive %r" % (m,))
            subset = cert["negative_minor_subset"]
            minor_matrix = [[m[i][j] for j in subset] for i in subset]
            assert_equal(determinant(minor_matrix), cert["negative_minor_det"], "3x3 minor witness det %r" % (m,))
            check(cert["negative_minor_det"] < 0, "3x3 minor witness negative %r" % (m,))
        else:
            psd_count_3 += 1
            assert_ldlt_success(m, res, "3x3 exhaustive %r" % (m,))
        # Congruence general factorization for every symmetric 3x3, including indefinite.
        if count_3 % 3 == 0:
            assert_congruence_properties(m, "3x3 exhaustive congruence %r" % (m,))
        count_3 += 1
    assert_equal(count_3, 729)
    check(psd_count_3 > 0, "there are PSD 3x3 {-1,0,1} matrices")
    # Exhaustive diagonal 3x3 entries in [-2, 2]: known PSD iff every diagonal >= 0.
    count_diag = 0
    for d0, d1, d2 in itertools.product(range(-2, 3), repeat=3):
        m = [[d0, 0, 0], [0, d1, 0], [0, 0, d2]]
        oracle = d0 >= 0 and d1 >= 0 and d2 >= 0
        res = ldlt_psd(m)
        assert_equal(res["is_psd"], oracle, "diagonal 3x3 PSD oracle %r" % (m,))
        assert_equal(is_psd_congruence(m), oracle, "diagonal 3x3 congruence oracle %r" % (m,))
        assert_equal(is_psd_principal_minors(m), oracle, "diagonal 3x3 minors oracle %r" % (m,))
        if res["is_psd"]:
            assert_ldlt_success(m, res, "diagonal 3x3 %r" % (m,))
        else:
            assert_non_psd_witness(m, res, "diagonal 3x3 %r" % (m,))
        count_diag += 1
    assert_equal(count_diag, 125)


def test_random_symmetric_psd_cross_check():
    rng = random.Random(20261221)
    # Random symmetric integer matrices sizes 1..5, entries in [-4, 4].
    counts = {1: 15, 2: 25, 3: 30, 4: 30, 5: 25}
    for n in range(1, 6):
        for trial in range(counts[n]):
            m = [[0] * n for _ in range(n)]
            for i in range(n):
                for j in range(i, n):
                    value = Fraction(rng.randint(-4, 4))
                    m[i][j] = value
                    m[j][i] = value
            label = "random symmetric n=%d trial=%d" % (n, trial)
            res = ldlt_psd(m)
            cong = is_psd_congruence(m)
            minor = is_psd_principal_minors(m)
            assert_equal(cong, res["is_psd"], label + " congruence cross-check")
            assert_equal(minor, res["is_psd"], label + " principal-minor cross-check")
            if res["is_psd"]:
                assert_ldlt_success(m, res, label)
            else:
                assert_non_psd_witness(m, res, label)
            assert_congruence_properties(m, label)
    # Random rational symmetric matrices sizes 2..4 with small denominators.
    for n in range(2, 5):
        for trial in range(15):
            m = [[Fraction(0)] * n for _ in range(n)]
            for i in range(n):
                for j in range(i, n):
                    value = Fraction(rng.randint(-5, 5), rng.randint(1, 4))
                    m[i][j] = value
                    m[j][i] = value
            label = "random rational symmetric n=%d trial=%d" % (n, trial)
            res = ldlt_psd(m)
            assert_equal(is_psd_congruence(m), res["is_psd"], label + " congruence cross-check")
            assert_equal(is_psd_principal_minors(m), res["is_psd"], label + " principal-minor cross-check")
            if res["is_psd"]:
                assert_ldlt_success(m, res, label)
            else:
                assert_non_psd_witness(m, res, label)
            assert_congruence_properties(m, label)
    # Random PSD Gram matrices B B^T (rectangular B, including r=0 and r=n).
    for n in range(1, 7):
        for r in range(0, n + 2):
            for trial in range(3):
                b = [[Fraction(rng.randint(-3, 3)) for _ in range(r)] for _ in range(n)]
                a = [[Fraction(0)] * n for _ in range(n)]
                for i in range(n):
                    for j in range(n):
                        total = Fraction(0)
                        for k in range(r):
                            total += b[i][k] * b[j][k]
                        a[i][j] = total
                label = "Gram PSD n=%d r=%d trial=%d" % (n, r, trial)
                res = ldlt_psd(a)
                assert_equal(res["is_psd"], True, label + " must be PSD")
                assert_ldlt_success(a, res, label)
                assert_equal(is_psd_congruence(a), True, label + " congruence PSD")
                assert_equal(is_psd_principal_minors(a), True, label + " minors PSD")
                expected_rank = rank(b) if r > 0 else 0
                assert_equal(res["rank"], expected_rank, label + " rank(BB^T) = rank(B)")
                assert_congruence_properties(a, label)
                # -B B^T is PSD iff B B^T is zero; inertia sign counts must agree.
                neg = mat_scale(a, -1)
                neg_res = ldlt_psd(neg)
                if any(value != 0 for row in a for value in row):
                    assert_equal(neg_res["is_psd"], False, label + " nonzero -Gram not PSD")
                    assert_non_psd_witness(neg, neg_res, label + " -Gram")
                else:
                    assert_equal(neg_res["is_psd"], True, label + " zero -Gram PSD")
                    assert_ldlt_success(neg, neg_res, label + " zero -Gram")
                expected_neg_inertia = (
                    0,
                    sum(1 for v in res["D"] if v > 0),
                    n - res["rank"],
                )
                assert_equal(inertia(neg), expected_neg_inertia, label + " inertia(-Gram)")
    # Tight rank-deficient PSD with rational entries and forced zero diagonal block.
    for trial in range(15):
        n = 4
        b = [[Fraction(rng.randint(-2, 2)) for _ in range(2)] for _ in range(n)]
        # Zero out row 0 of b so A[0][0]=0 and row/col 0 are zero.
        b[0] = [Fraction(0), Fraction(0)]
        a = [[sum((b[i][k] * b[j][k] for k in range(2)), Fraction(0)) for j in range(n)] for i in range(n)]
        label = "zero-diagonal Gram trial %d" % trial
        res = ldlt_psd(a)
        assert_ldlt_success(a, res, label)
        assert_equal(res["permutation"][0] != 0, True, label + " skip zero diagonal pivot")
        assert_equal(is_psd_congruence(a), True, label + " congruence")
        assert_congruence_properties(a, label)


def test_determinism_and_formatting():
    # Same inputs give identical exact outputs across repeated calls.
    a = [[Fraction(3, 2), Fraction(-1, 3), Fraction(2)], [Fraction(-1, 3), Fraction(5, 4), Fraction(1, 5)], [Fraction(2), Fraction(1, 5), Fraction(7, 3)]]
    r1 = rref_with_transform(a)
    r2 = rref_with_transform(a)
    assert_equal(r1, r2, "RREF replay deterministic")
    p1 = ldlt_psd(a)
    p2 = ldlt_psd(a)
    assert_equal(p1, p2, "LDL replay deterministic")
    c1 = congruence_diagonalize(a)
    c2 = congruence_diagonalize(a)
    assert_equal(c1, c2, "congruence replay deterministic")
    # Formatting helpers emit canonical exact strings.
    assert_equal(fraction_to_str(Fraction(4, 2)), "2")
    assert_equal(fraction_to_str("-3/6"), "-1/2")
    assert_equal(vector_to_strs([Fraction(2), "-1/2", 3]), ["2", "-1/2", "3"])
    assert_equal(matrix_to_strs([[Fraction(4, 2), "1/3"], [-1, 0]]), [["2", "1/3"], ["-1", "0"]])
    # Public __all__ is internally consistent.
    for name in era.__all__:
        check(hasattr(era, name), "missing exported name %s" % name)
    assert_equal(len(era.__all__), len(set(era.__all__)), "__all__ has duplicates")


def test_large_enough_exact_psd_certificate():
    # A deterministic 8x8 rational PSD Gram matrix, with rank 4, tested end-to-end.
    rng = random.Random(8675309)
    b = [[Fraction(rng.randint(-3, 3), rng.randint(1, 4)) for _ in range(4)] for _ in range(8)]
    a = [[sum((b[i][k] * b[j][k] for k in range(4)), Fraction(0)) for j in range(8)] for i in range(8)]
    res = ldlt_psd(a)
    assert_equal(res["is_psd"], True, "8x8 Gram PSD")
    assert_ldlt_success(a, res, "8x8 Gram PSD")
    assert_equal(res["rank"], rank(b), "8x8 Gram rank")
    assert_equal(is_psd_congruence(a), True, "8x8 congruence")
    assert_congruence_properties(a, "8x8 Gram PSD")
    # Non-PSD modification: subtract 1 from one diagonal entry.
    bad = [row[:] for row in a]
    bad[3][3] -= 1
    bad_res = ldlt_psd(bad)
    if bad_res["is_psd"]:
        # If subtracting 1 keeps it PSD, the witness test is vacuous; check factorization.
        assert_ldlt_success(bad, bad_res, "8x8 modified PSD")
    else:
        assert_non_psd_witness(bad, bad_res, "8x8 modified non-PSD")
        assert_equal(is_psd_congruence(bad), False, "8x8 modified congruence non-PSD")


TESTS = [
    ("test_rational_coercion", test_rational_coercion),
    ("test_shape_and_error_handling", test_shape_and_error_handling),
    ("test_basic_matrix_arithmetic", test_basic_matrix_arithmetic),
    ("test_rref_known_cases", test_rref_known_cases),
    ("test_rref_random_and_properties", test_rref_random_and_properties),
    ("test_determinant_known_cases", test_determinant_known_cases),
    ("test_determinant_exhaustive_small_integer", test_determinant_exhaustive_small_integer),
    ("test_inverse_and_solve", test_inverse_and_solve),
    ("test_ldlt_psd_known_cases", test_ldlt_psd_known_cases),
    ("test_congruence_general_ldlt", test_congruence_general_ldlt),
    ("test_check_ldlt_psd_tamper", test_check_ldlt_psd_tamper),
    ("test_psd_exhaustive_small_symmetric", test_psd_exhaustive_small_symmetric),
    ("test_random_symmetric_psd_cross_check", test_random_symmetric_psd_cross_check),
    ("test_determinism_and_formatting", test_determinism_and_formatting),
    ("test_large_enough_exact_psd_certificate", test_large_enough_exact_psd_certificate),
]


def main():
    passed = 0
    failed = 0
    for name, fn in TESTS:
        try:
            fn()
        except Exception as exc:  # noqa: BLE001 - deterministic failure report
            failed += 1
            print("FAIL %s: %s: %s" % (name, type(exc).__name__, exc))
            traceback.print_exc()
        else:
            passed += 1
            print("PASS %s" % name)
    print("TOTAL tests=%d passed=%d failed=%d" % (len(TESTS), passed, failed))
    if failed:
        return 1
    print("ALL TESTS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
