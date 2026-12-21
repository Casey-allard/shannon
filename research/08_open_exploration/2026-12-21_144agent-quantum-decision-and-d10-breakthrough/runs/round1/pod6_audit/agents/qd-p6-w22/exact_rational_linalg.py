"""Standalone exact rational linear algebra utilities for certificate auditing.

Only the Python standard library (``fractions.Fraction`` and ``re``) is used.
All arithmetic is exact: floats, booleans, decimals and scientific-notation
strings are rejected as rational inputs.  Accepted rational encodings match the
campaign's canonical rational format:

* ``int`` (not ``bool``),
* ``fractions.Fraction``,
* ``str`` matching ``^[+-]?[0-9]+(/[0-9]+)?$`` with a positive denominator.

Public API (all matrices are nested lists of ``Fraction``; vectors are lists of
``Fraction``; use ``[]`` for a 0x0 matrix):

Exact Gaussian elimination / RREF
    ``rref``, ``rref_with_pivots``, ``rref_with_transform``, ``rank``,
    ``nullspace``, ``row_space_basis``, ``column_space_basis``,
    ``quadratic_form``.

Determinants (two independent algorithms)
    ``determinant`` (exact Gaussian elimination) and
    ``bareiss_determinant`` (fraction-free Bareiss elimination).

Rational matrix arithmetic, inverse and linear solve
    ``mat_add``, ``mat_sub``, ``mat_scale``, ``mat_mul``, ``mat_vec_mul``,
    ``transpose``, ``identity``, ``zeros``, ``inverse``,
    ``solve_linear_system``, ``solve``, ``solve_unique``, ``solve_matrix``.

Symmetric indefinite/singular LDL^T via congruence
    ``congruence_diagonalize`` returns ``C`` and diagonal ``D`` with
    ``C^T A C = D`` (works for every symmetric rational matrix, including
    matrices with zero diagonal entries, indefinite matrices and singular
    matrices).  ``ldlt_congruence`` returns invertible ``L`` and diagonal ``D``
    with ``A = L D L^T``; ``inertia`` and ``is_psd_congruence`` use it.

Exact PSD decision
    ``ldlt_psd`` uses symmetric diagonal pivoting.  For PSD input it returns
    ``L``, nonnegative diagonal ``D`` and permutation with
    ``Y = L diag(D) L^T``.  For non-PSD input it returns an explicit exact
    rational vector ``v`` with ``v^T Y v < 0``.  ``is_psd`` is the boolean
    wrapper.  ``psd_principal_minor_certificate`` is an independent exact
    O(2^n) principal-minor decision for cross-checking small matrices.

Exact certificate checks
    ``check_ldlt_factorization(Y, L, D, require_nonnegative=False)`` and
    ``check_ldlt_psd(Y, L, D)`` recompute ``L diag(D) L^T`` entry by entry with
    Fractions and report a structured exact result.  ``D`` may be a length-n
    vector or an n x n diagonal matrix.  ``assert_ldlt_psd`` raises
    ``CertificateVerificationError`` on failure and returns the report on
    success.

Hygiene: this module never prints, never uses randomness, never reads the
filesystem, and defines no code or imports outside the standard library.
"""

from __future__ import annotations

from fractions import Fraction
import re

__all__ = [
    "ExactLinearAlgebraError",
    "ShapeError",
    "NotSymmetricError",
    "SingularMatrixError",
    "InconsistentSystemError",
    "UnderdeterminedSystemError",
    "CertificateVerificationError",
    "to_fraction",
    "as_vector",
    "as_matrix",
    "identity",
    "zeros",
    "transpose",
    "mat_add",
    "mat_sub",
    "mat_scale",
    "mat_mul",
    "mat_vec_mul",
    "quadratic_form",
    "rref",
    "rref_with_pivots",
    "rref_with_transform",
    "rank",
    "nullspace",
    "row_space_basis",
    "column_space_basis",
    "determinant",
    "bareiss_determinant",
    "inverse",
    "solve_linear_system",
    "solve",
    "solve_unique",
    "solve_matrix",
    "congruence_diagonalize",
    "inertia",
    "is_psd_congruence",
    "ldlt_congruence",
    "ldlt_psd",
    "is_psd",
    "psd_principal_minor_certificate",
    "is_psd_principal_minors",
    "check_ldlt_factorization",
    "check_ldlt_psd",
    "assert_ldlt_psd",
    "fraction_to_str",
    "vector_to_strs",
    "matrix_to_strs",
]


# ---------------------------------------------------------------------------
# Errors and strict rational coercion
# ---------------------------------------------------------------------------


class ExactLinearAlgebraError(ValueError):
    """Base class for exact linear algebra / certificate errors."""


class ShapeError(ExactLinearAlgebraError):
    """Matrix or vector dimensions are incompatible."""


class NotSymmetricError(ExactLinearAlgebraError):
    """A symmetric-matrix routine received a non-symmetric matrix."""


class SingularMatrixError(ExactLinearAlgebraError):
    """Matrix inverse requested for a singular matrix."""


class InconsistentSystemError(ExactLinearAlgebraError):
    """Linear system has no solution."""


class UnderdeterminedSystemError(ExactLinearAlgebraError):
    """A unique solution was requested but the system has free variables."""


class CertificateVerificationError(ExactLinearAlgebraError):
    """An exact PSD/LDL^T certificate check failed."""

    def __init__(self, message, report=None):
        super().__init__(message)
        self.report = report


_RATIONAL_RE = re.compile(r"[+-]?[0-9]+(?:/[0-9]+)?\Z")


def to_fraction(value):
    """Coerce an exact rational encoding to ``Fraction``; reject floats/bools."""
    if isinstance(value, bool):
        raise TypeError("bool is not an accepted rational encoding")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        if _RATIONAL_RE.fullmatch(value) is None:
            raise ValueError(
                "rational string must match ^[+-]?[0-9]+(/[0-9]+)?$: %r" % (value,)
            )
        if "/" in value:
            _num, den_s = value.split("/", 1)
            if int(den_s) <= 0:
                raise ValueError("rational string denominator must be positive: %r" % (value,))
        return Fraction(value)
    raise TypeError(
        "unsupported rational encoding %s; use int, Fraction, or 'p/q' string"
        % (type(value).__name__,)
    )


def as_vector(values):
    """Coerce a sequence of exact rationals to a list of ``Fraction``."""
    if isinstance(values, (str, bytes)):
        raise TypeError("a vector must be a sequence of rationals, not a string")
    try:
        raw = list(values)
    except TypeError:
        raise TypeError("a vector must be an iterable of rationals") from None
    out = []
    for index, value in enumerate(raw):
        if isinstance(value, (list, tuple)):
            raise TypeError("vector entry %d is nested; expected a scalar" % (index,))
        out.append(to_fraction(value))
    return out


def as_matrix(rows):
    """Coerce a nested sequence of exact rationals to a 2D list of Fractions.

    ``[]`` denotes the 0x0 matrix.  Every non-empty matrix must have a positive
    number of columns and equal-length rows.
    """
    if isinstance(rows, (str, bytes)):
        raise TypeError("a matrix must be a nested sequence of rationals, not a string")
    try:
        raw_rows = list(rows)
    except TypeError:
        raise TypeError("a matrix must be an iterable of rows") from None
    if len(raw_rows) == 0:
        return []
    materialized = []
    for r_index, row in enumerate(raw_rows):
        if isinstance(row, (str, bytes)):
            raise ShapeError("matrix row %d is a string, not a row of rationals" % (r_index,))
        try:
            entries = list(row)
        except TypeError:
            raise ShapeError("matrix row %d is not an iterable of rationals" % (r_index,)) from None
        materialized.append(entries)
    ncols = len(materialized[0])
    if ncols == 0:
        raise ShapeError("non-empty matrix must have at least one column; use [] for 0x0")
    for r_index, entries in enumerate(materialized):
        if len(entries) != ncols:
            raise ShapeError(
                "ragged matrix: row 0 has %d columns, row %d has %d"
                % (ncols, r_index, len(entries))
            )
    out = []
    for entries in materialized:
        out.append([to_fraction(value) for value in entries])
    return out


def _shape(matrix):
    return len(matrix), (len(matrix[0]) if matrix else 0)


def _require_square(matrix, name="matrix"):
    m, n = _shape(matrix)
    if m != n:
        raise ShapeError("%s must be square; got %d x %d" % (name, m, n))


def _require_symmetric(matrix):
    n = len(matrix)
    for i in range(n):
        for j in range(i + 1, n):
            if matrix[i][j] != matrix[j][i]:
                raise NotSymmetricError(
                    "matrix is not symmetric at (%d,%d): %s != %s"
                    % (i, j, matrix[i][j], matrix[j][i])
                )


def _require_nonnegative_int(value, name="n"):
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError("%s must be a non-negative int" % (name,))
    if value < 0:
        raise ValueError("%s must be non-negative" % (name,))
    return value


# ---------------------------------------------------------------------------
# Basic exact matrix/vector arithmetic
# ---------------------------------------------------------------------------


def zeros(rows, cols):
    """Return a rows x cols zero matrix of Fractions."""
    _require_nonnegative_int(rows, "rows")
    _require_nonnegative_int(cols, "cols")
    if rows == 0 and cols == 0:
        return []
    if rows == 0 or cols == 0:
        raise ShapeError("cannot represent a non-square empty matrix; only [] for 0x0")
    zero = Fraction(0)
    return [[zero for _ in range(cols)] for _ in range(rows)]


def identity(n):
    """Return the n x n identity matrix of Fractions."""
    _require_nonnegative_int(n, "n")
    if n == 0:
        return []
    zero = Fraction(0)
    one = Fraction(1)
    return [[one if i == j else zero for j in range(n)] for i in range(n)]


def transpose(matrix):
    """Return the exact transpose of a matrix."""
    a = as_matrix(matrix)
    m, n = _shape(a)
    if m == 0:
        return []
    return [[a[i][j] for i in range(m)] for j in range(n)]


def mat_add(left, right):
    left = as_matrix(left)
    right = as_matrix(right)
    if _shape(left) != _shape(right):
        raise ShapeError(
            "mat_add shape mismatch: %s vs %s" % (_shape(left), _shape(right))
        )
    m, n = _shape(left)
    if m == 0:
        return []
    return [[left[i][j] + right[i][j] for j in range(n)] for i in range(m)]


def mat_sub(left, right):
    left = as_matrix(left)
    right = as_matrix(right)
    if _shape(left) != _shape(right):
        raise ShapeError(
            "mat_sub shape mismatch: %s vs %s" % (_shape(left), _shape(right))
        )
    m, n = _shape(left)
    if m == 0:
        return []
    return [[left[i][j] - right[i][j] for j in range(n)] for i in range(m)]


def mat_scale(matrix, scalar):
    """Return scalar * matrix with exact rational scalar."""
    a = as_matrix(matrix)
    c = to_fraction(scalar)
    m, n = _shape(a)
    if m == 0:
        return []
    return [[c * a[i][j] for j in range(n)] for i in range(m)]


def mat_mul(left, right):
    """Exact rational matrix product left @ right."""
    a = as_matrix(left)
    b = as_matrix(right)
    m, n = _shape(a)
    p, q = _shape(b)
    if n != p:
        raise ShapeError(
            "mat_mul shape mismatch: (%d x %d) @ (%d x %d)" % (m, n, p, q)
        )
    if m == 0:
        return []
    zero = Fraction(0)
    result = [[zero for _ in range(q)] for _ in range(m)]
    for i in range(m):
        row_a = a[i]
        row_c = result[i]
        for k in range(n):
            aik = row_a[k]
            if aik != 0:
                row_b = b[k]
                for j in range(q):
                    bkj = row_b[j]
                    if bkj != 0:
                        row_c[j] += aik * bkj
    return result


def mat_vec_mul(matrix, vector):
    """Exact matrix-vector product matrix @ vector."""
    a = as_matrix(matrix)
    v = as_vector(vector)
    m, n = _shape(a)
    if len(v) != n:
        raise ShapeError(
            "mat_vec_mul dimension mismatch: (%d x %d) @ vector of length %d"
            % (m, n, len(v))
        )
    if m == 0:
        return []
    out = []
    for i in range(m):
        total = Fraction(0)
        row = a[i]
        for j in range(n):
            if row[j] != 0 and v[j] != 0:
                total += row[j] * v[j]
        out.append(total)
    return out


def quadratic_form(matrix, vector):
    """Return the exact rational scalar vector^T @ matrix @ vector."""
    a = as_matrix(matrix)
    v = as_vector(vector)
    m, n = _shape(a)
    if m != n:
        raise ShapeError("quadratic_form requires a square matrix; got %d x %d" % (m, n))
    if len(v) != n:
        raise ShapeError(
            "quadratic_form dimension mismatch: %d x %d matrix, vector of length %d"
            % (m, n, len(v))
        )
    total = Fraction(0)
    for i in range(n):
        if v[i] == 0:
            continue
        row = a[i]
        inner = Fraction(0)
        for j in range(n):
            if row[j] != 0 and v[j] != 0:
                inner += row[j] * v[j]
        total += v[i] * inner
    return total


# ---------------------------------------------------------------------------
# Exact RREF, rank, nullspace, determinant
# ---------------------------------------------------------------------------


def rref_with_transform(matrix):
    """Return ``(R, pivots, T)`` with ``T @ matrix = R``, R reduced row echelon.

    Pivots are the 0-based pivot column indices in strictly increasing order.
    T is an invertible exact rational m x m matrix.
    """
    a = as_matrix(matrix)
    m, n = _shape(a)
    r = [row[:] for row in a]
    t = identity(m)
    pivots = []
    pivot_row = 0
    one = Fraction(1)
    for col in range(n):
        found = None
        for candidate in range(pivot_row, m):
            if r[candidate][col] != 0:
                found = candidate
                break
        if found is None:
            continue
        if found != pivot_row:
            r[pivot_row], r[found] = r[found], r[pivot_row]
            t[pivot_row], t[found] = t[found], t[pivot_row]
        pivot_value = r[pivot_row][col]
        if pivot_value != 1:
            inv = one / pivot_value
            row_r = r[pivot_row]
            for j in range(n):
                row_r[j] *= inv
            row_t = t[pivot_row]
            for j in range(m):
                row_t[j] *= inv
        pivot_r = r[pivot_row]
        pivot_t = t[pivot_row]
        for i in range(m):
            if i == pivot_row:
                continue
            entry = r[i][col]
            if entry == 0:
                continue
            row_i = r[i]
            for j in range(n):
                value = pivot_r[j]
                if value != 0:
                    row_i[j] -= entry * value
            row_ti = t[i]
            for j in range(m):
                value = pivot_t[j]
                if value != 0:
                    row_ti[j] -= entry * value
        pivots.append(col)
        pivot_row += 1
        if pivot_row == m:
            break
    return r, pivots, t


def rref_with_pivots(matrix):
    """Return ``(R, pivots)`` for the exact reduced row echelon form of matrix."""
    r, pivots, _t = rref_with_transform(matrix)
    return r, pivots


def rref(matrix):
    """Return the exact reduced row echelon form of matrix."""
    r, _pivots, _t = rref_with_transform(matrix)
    return r


def rank(matrix):
    """Return the exact rank (number of RREF pivots)."""
    _r, pivots, _t = rref_with_transform(matrix)
    return len(pivots)


def _nullspace_from_rref(r, pivots, ncols):
    pivot_set = set(pivots)
    free = [c for c in range(ncols) if c not in pivot_set]
    basis = []
    for free_col in free:
        vector = [Fraction(0)] * ncols
        vector[free_col] = Fraction(1)
        for row_index, pivot_col in enumerate(pivots):
            vector[pivot_col] = -r[row_index][free_col]
        basis.append(vector)
    return basis


def nullspace(matrix):
    """Return a deterministic basis of the right nullspace {x : A x = 0}."""
    a = as_matrix(matrix)
    _m, n = _shape(a)
    r, pivots = rref_with_pivots(a)
    return _nullspace_from_rref(r, pivots, n)


def row_space_basis(matrix):
    """Return the nonzero rows of RREF (a basis of the row space)."""
    r, pivots = rref_with_pivots(matrix)
    return [r[i][:] for i in range(len(pivots))]


def column_space_basis(matrix):
    """Return the pivot columns of the original matrix (a column-space basis)."""
    a = as_matrix(matrix)
    _m, _n = _shape(a)
    _r, pivots = rref_with_pivots(a)
    m = len(a)
    return [[a[i][col] for i in range(m)] for col in pivots]


def determinant(matrix):
    """Exact determinant via Gaussian elimination without row scaling."""
    a = as_matrix(matrix)
    _require_square(a, "determinant matrix")
    n = len(a)
    if n == 0:
        return Fraction(1)
    m = [row[:] for row in a]
    det = Fraction(1)
    sign = 1
    for col in range(n):
        pivot = None
        for candidate in range(col, n):
            if m[candidate][col] != 0:
                pivot = candidate
                break
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            sign = -sign
        pivot_value = m[col][col]
        det *= pivot_value
        pivot_row = m[col]
        for i in range(col + 1, n):
            entry = m[i][col]
            if entry == 0:
                continue
            factor = entry / pivot_value
            row_i = m[i]
            row_i[col] = Fraction(0)
            for j in range(col + 1, n):
                value = pivot_row[j]
                if value != 0:
                    row_i[j] -= factor * value
    return det if sign == 1 else -det


def bareiss_determinant(matrix):
    """Exact determinant via fraction-free Bareiss elimination (pivoted rows).

    For integer input all intermediate divisions are exact in the integer
    sense; the implementation carries exact Fractions so it is valid for
    arbitrary rational matrices too.  Rows are swapped when a zero diagonal
    pivot is found; only row pivoting is needed for correctness over a field.
    """
    a = as_matrix(matrix)
    _require_square(a, "bareiss_determinant matrix")
    n = len(a)
    if n == 0:
        return Fraction(1)
    if n == 1:
        return a[0][0]
    m = [row[:] for row in a]
    sign = 1
    previous_pivot = Fraction(1)
    for k in range(n - 1):
        if m[k][k] == 0:
            swap_row = None
            for candidate in range(k + 1, n):
                if m[candidate][k] != 0:
                    swap_row = candidate
                    break
            if swap_row is None:
                return Fraction(0)
            m[k], m[swap_row] = m[swap_row], m[k]
            sign = -sign
        pivot_value = m[k][k]
        row_k = m[k]
        for i in range(k + 1, n):
            row_i = m[i]
            entry_ik = row_i[k]
            for j in range(k + 1, n):
                numerator = row_i[j] * pivot_value - entry_ik * row_k[j]
                row_i[j] = numerator / previous_pivot
            row_i[k] = Fraction(0)
        previous_pivot = pivot_value
    return sign * m[n - 1][n - 1]


# ---------------------------------------------------------------------------
# Inverse and linear solves
# ---------------------------------------------------------------------------


def inverse(matrix):
    """Exact inverse via Gauss-Jordan elimination; raise if singular."""
    a = as_matrix(matrix)
    _require_square(a, "inverse matrix")
    n = len(a)
    if n == 0:
        return []
    augmented = []
    for i in range(n):
        row = a[i][:]
        row.extend(Fraction(1) if i == j else Fraction(0) for j in range(n))
        augmented.append(row)
    two_n = 2 * n
    for col in range(n):
        pivot = None
        for candidate in range(col, n):
            if augmented[candidate][col] != 0:
                pivot = candidate
                break
        if pivot is None:
            raise SingularMatrixError("matrix is singular at column %d" % (col,))
        if pivot != col:
            augmented[col], augmented[pivot] = augmented[pivot], augmented[col]
        pivot_value = augmented[col][col]
        if pivot_value != 1:
            inv = Fraction(1) / pivot_value
            row = augmented[col]
            for j in range(two_n):
                row[j] *= inv
        pivot_row = augmented[col]
        for i in range(n):
            if i == col:
                continue
            entry = augmented[i][col]
            if entry == 0:
                continue
            row_i = augmented[i]
            for j in range(two_n):
                value = pivot_row[j]
                if value != 0:
                    row_i[j] -= entry * value
    return [row[n:] for row in augmented]


def solve_linear_system(matrix, rhs):
    """Solve A x = b exactly.

    Returns ``(particular, nullspace_basis)`` where ``particular`` is the
    solution with all free variables set to zero and ``nullspace_basis`` is the
    deterministic right-nullspace basis of A.  Raises
    ``InconsistentSystemError`` if A x = b has no solution.
    """
    a = as_matrix(matrix)
    b = as_vector(rhs)
    m, n = _shape(a)
    if len(b) != m:
        raise ShapeError(
            "solve_linear_system dimension mismatch: %d rows, rhs length %d"
            % (m, len(b))
        )
    if m == 0:
        return [], []
    augmented = [a[i] + [b[i]] for i in range(m)]
    r, pivots = rref_with_pivots(augmented)
    if pivots and pivots[-1] == n:
        raise InconsistentSystemError("linear system A x = b is inconsistent")
    particular = [Fraction(0)] * n
    for row_index, pivot_col in enumerate(pivots):
        particular[pivot_col] = r[row_index][n]
    basis = _nullspace_from_rref(r, pivots, n)
    return particular, basis


def solve(matrix, rhs):
    """Return one exact solution of A x = b (free variables set to zero)."""
    particular, _basis = solve_linear_system(matrix, rhs)
    return particular


def solve_unique(matrix, rhs):
    """Return the unique exact solution of A x = b.

    Raises ``InconsistentSystemError`` if there is no solution and
    ``UnderdeterminedSystemError`` if there is more than one solution.
    """
    particular, basis = solve_linear_system(matrix, rhs)
    if basis:
        raise UnderdeterminedSystemError(
            "linear system has %d free variables; solution is not unique" % (len(basis),)
        )
    return particular


def solve_matrix(matrix, rhs_matrix):
    """Solve A X = B for an exact rational matrix X (one solution).

    Free variables of each column are set to zero.  Raises
    ``InconsistentSystemError`` if any column of B is outside the column space
    of A.
    """
    a = as_matrix(matrix)
    b = as_matrix(rhs_matrix)
    m, n = _shape(a)
    mb, k = _shape(b)
    if mb != m:
        raise ShapeError(
            "solve_matrix row mismatch: A has %d rows, B has %d rows" % (m, mb)
        )
    if m == 0:
        return []
    augmented = [a[i] + b[i] for i in range(m)]
    r, pivots = rref_with_pivots(augmented)
    if any(col >= n for col in pivots):
        raise InconsistentSystemError("matrix equation A X = B is inconsistent")
    x = [[Fraction(0) for _ in range(k)] for _ in range(n)]
    for row_index, pivot_col in enumerate(pivots):
        for j in range(k):
            x[pivot_col][j] = r[row_index][n + j]
    return x


# ---------------------------------------------------------------------------
# Exact symmetric congruence: C^T A C = diagonal D, and A = L D L^T
# ---------------------------------------------------------------------------


def congruence_diagonalize(matrix):
    """Diagonalize a symmetric rational matrix by exact congruence.

    Returns a dict with:

    * ``C``: invertible rational n x n matrix,
    * ``D``: length-n diagonal entries with ``C^T A C = diag(D)``,
    * ``n_pos``, ``n_neg``, ``n_zero``: inertia counts,
    * ``inertia``: tuple ``(n_pos, n_neg, n_zero)``,
    * ``rank``: ``n_pos + n_neg``,
    * ``is_psd``: ``n_neg == 0``.

    Zero diagonal entries are handled without division by zero: if an active
    block has all-zero diagonal but a nonzero off-diagonal entry M[i][j], the
    congruence operation ``basis_i <- basis_i + basis_j`` (column/row i +=
    column/row j) creates diagonal entry ``2*M[i][j] != 0``.  Singular and
    indefinite matrices are therefore handled exactly.
    """
    a = as_matrix(matrix)
    _require_square(a, "congruence_diagonalize matrix")
    _require_symmetric(a)
    n = len(a)
    if n == 0:
        return {
            "C": [],
            "D": [],
            "n_pos": 0,
            "n_neg": 0,
            "n_zero": 0,
            "inertia": (0, 0, 0),
            "rank": 0,
            "is_psd": True,
        }
    m = [row[:] for row in a]
    c = identity(n)
    k = 0
    while k < n:
        pivot = None
        for i in range(k, n):
            if m[i][i] != 0:
                pivot = i
                break
        if pivot is None:
            off = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if m[i][j] != 0:
                        off = (i, j)
                        break
                if off is not None:
                    break
            if off is None:
                break  # active block is entirely zero
            i, j = off
            # Left multiply by E^T (row i += row j), then right multiply by E
            # (column i += column j), where E = I + e_j e_i^T.
            row_i = m[i]
            row_j = m[j]
            for col in range(n):
                row_i[col] += row_j[col]
            for row in range(n):
                m[row][i] += m[row][j]
            # C <- C E: column i += column j.
            for row in range(n):
                c[row][i] += c[row][j]
            continue
        if pivot != k:
            m[k], m[pivot] = m[pivot], m[k]
            for row in range(n):
                m[row][k], m[row][pivot] = m[row][pivot], m[row][k]
            for row in range(n):
                c[row][k], c[row][pivot] = c[row][pivot], c[row][k]
        pivot_value = m[k][k]
        # Eliminate entries below/right of the pivot by congruence operations
        # row_i -= factor*row_k and column_i -= factor*column_k.
        for i in range(k + 1, n):
            entry = m[i][k]
            if entry == 0:
                continue
            factor = entry / pivot_value
            row_i = m[i]
            row_k = m[k]
            for col in range(n):
                row_i[col] -= factor * row_k[col]
            for row in range(n):
                m[row][i] -= factor * m[row][k]
            for row in range(n):
                c[row][i] -= factor * c[row][k]
        k += 1
    # Sanity: the congruence must have produced an exact diagonal matrix.
    for i in range(n):
        for j in range(n):
            if i != j and m[i][j] != 0:
                raise ExactLinearAlgebraError(
                    "internal congruence failure: off-diagonal (%d,%d)=%s remains"
                    % (i, j, m[i][j])
                )
    d = [m[i][i] for i in range(n)]
    n_pos = sum(1 for value in d if value > 0)
    n_neg = sum(1 for value in d if value < 0)
    n_zero = n - n_pos - n_neg
    return {
        "C": c,
        "D": d,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "n_zero": n_zero,
        "inertia": (n_pos, n_neg, n_zero),
        "rank": n_pos + n_neg,
        "is_psd": n_neg == 0,
    }


def inertia(matrix):
    """Return the exact inertia tuple ``(n_pos, n_neg, n_zero)``."""
    result = congruence_diagonalize(matrix)
    return result["inertia"]


def is_psd_congruence(matrix):
    """Exact PSD decision by symmetric congruence diagonalization."""
    return congruence_diagonalize(matrix)["is_psd"]


def ldlt_congruence(matrix):
    """Return ``L`` and diagonal ``D`` with ``A = L diag(D) L^T``.

    Valid for every symmetric rational matrix (indefinite, singular, or with
    zero diagonal entries).  ``L`` is invertible but not necessarily triangular
    in the original coordinate order; the factorization is exact and
    deterministic.  The returned dict also carries ``C`` with
    ``C^T A C = diag(D)``, ``L = C^{-T}``, the inertia tuple and ``is_psd``.
    """
    result = congruence_diagonalize(matrix)
    c_inv = inverse(result["C"])
    l = [[c_inv[j][i] for j in range(len(c_inv))] for i in range(len(c_inv))] if c_inv else []
    return {
        "L": l,
        "D": result["D"],
        "C": result["C"],
        "n_pos": result["n_pos"],
        "n_neg": result["n_neg"],
        "n_zero": result["n_zero"],
        "inertia": result["inertia"],
        "rank": result["rank"],
        "is_psd": result["is_psd"],
    }


# ---------------------------------------------------------------------------
# Pivoted symmetric diagonal LDL^T with exact PSD decision and witness
# ---------------------------------------------------------------------------


def _solve_l_transpose(l, rhs):
    """Solve L^T w = rhs exactly for unit lower-triangular L."""
    n = len(l)
    w = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        total = rhs[i]
        for r in range(i + 1, n):
            coefficient = l[r][i]
            if coefficient != 0 and w[r] != 0:
                total -= coefficient * w[r]
        w[i] = total
    return w


def _permute_vector_from_permuted(perm, w):
    n = len(perm)
    v = [Fraction(0)] * n
    for idx in range(n):
        v[perm[idx]] = w[idx]
    return v


def ldlt_psd(matrix):
    """Exact PSD decision via symmetric diagonal-pivot LDL^T.

    For PSD input returns a dict containing ``is_psd=True``, ``L``, ``D`` and
    ``permutation`` such that ``matrix = L diag(D) L^T`` with every ``D[i] >= 0``,
    plus ``L_perm`` with ``matrix[p[i]][p[j]] = (L_perm diag(D) L_perm^T)[i][j]``.
    ``L_perm`` is unit lower triangular and ``permutation`` is the symmetric
    pivot order.  Singular PSD matrices are supported: the remaining all-zero
    active block yields zero diagonal entries.

    For non-PSD input returns ``is_psd=False`` together with an exact rational
    ``negative_direction`` vector ``v`` satisfying ``v^T matrix v < 0`` (the
    signed value is in ``quadratic_value``).  Two witness kinds are produced:

    * ``reason='negative_pivot'``: a pivot diagonal entry is negative;
    * ``reason='zero_diagonal_nonzero_offdiagonal'``: every remaining diagonal
      is zero but an off-diagonal entry is nonzero (e.g. [[0,1],[1,0]]).

    Zero diagonal entries in the active block are skipped by symmetric
    permutation pivoting; an all-zero active block terminates successfully.
    """
    a = as_matrix(matrix)
    _require_square(a, "ldlt_psd matrix")
    _require_symmetric(a)
    n = len(a)
    if n == 0:
        return {
            "is_psd": True,
            "certificate_kind": "ldlt_diagonal_nonnegative",
            "n": 0,
            "L": [],
            "D": [],
            "L_perm": [],
            "permutation": [],
            "rank": 0,
            "reason": None,
        }
    m = [row[:] for row in a]
    perm = list(range(n))
    l = identity(n)
    d = [Fraction(0)] * n
    for k in range(n):
        pivot = None
        for i in range(k, n):
            if m[i][i] != 0:
                pivot = i
                break
        if pivot is None:
            off = None
            for i in range(k, n):
                for j in range(i + 1, n):
                    if m[i][j] != 0:
                        off = (i, j)
                        break
                if off is not None:
                    break
            if off is None:
                break  # active block is zero; remaining D entries stay zero
            i, j = off
            a_ij = m[i][j]
            t = Fraction(-1) if a_ij > 0 else Fraction(1)
            u = [Fraction(0)] * n
            u[i] = Fraction(1)
            u[j] = t
            w = _solve_l_transpose(l, u)
            v = _permute_vector_from_permuted(perm, w)
            q = quadratic_form(a, v)
            expected = 2 * t * a_ij
            if q != expected or not (q < 0):
                raise ExactLinearAlgebraError(
                    "internal zero-diagonal witness check failed: got %s expected %s"
                    % (q, expected)
                )
            return {
                "is_psd": False,
                "certificate_kind": "negative_direction",
                "n": n,
                "reason": "zero_diagonal_nonzero_offdiagonal",
                "negative_direction": v,
                "quadratic_value": q,
                "pivot_index": k,
                "residual_value": a_ij,
                "witness_permuted": w,
            }
        if pivot != k:
            m[k], m[pivot] = m[pivot], m[k]
            for row in range(n):
                m[row][k], m[row][pivot] = m[row][pivot], m[row][k]
            # L <- P L P^T (rows and columns k,p swapped).
            l[k], l[pivot] = l[pivot], l[k]
            for row in range(n):
                l[row][k], l[row][pivot] = l[row][pivot], l[row][k]
            perm[k], perm[pivot] = perm[pivot], perm[k]
        pivot_value = m[k][k]
        if pivot_value < 0:
            d[k] = pivot_value
            w = [Fraction(0)] * n
            w[k] = Fraction(1)
            for j in range(k - 1, -1, -1):
                total = Fraction(0)
                for i in range(j + 1, k + 1):
                    if l[i][j] != 0 and w[i] != 0:
                        total += l[i][j] * w[i]
                w[j] = -total
            v = _permute_vector_from_permuted(perm, w)
            q = quadratic_form(a, v)
            if q != pivot_value or not (q < 0):
                raise ExactLinearAlgebraError(
                    "internal negative-pivot witness check failed: got %s expected %s"
                    % (q, pivot_value)
                )
            return {
                "is_psd": False,
                "certificate_kind": "negative_direction",
                "n": n,
                "reason": "negative_pivot",
                "negative_direction": v,
                "quadratic_value": q,
                "pivot_index": k,
                "residual_value": pivot_value,
                "witness_permuted": w,
            }
        d[k] = pivot_value
        row_k = m[k]
        for i in range(k + 1, n):
            entry = m[i][k]
            if entry == 0:
                continue
            multiplier = entry / pivot_value
            l[i][k] = multiplier
            row_i = m[i]
            for j in range(k + 1, n):
                value = row_k[j]
                if value != 0:
                    row_i[j] -= multiplier * value
        for i in range(k + 1, n):
            m[i][k] = Fraction(0)
            m[k][i] = Fraction(0)
    # Assemble L in the original coordinate order: Y = L diag(D) L^T.
    l_original = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        l_original[perm[i]] = l[i][:]
    rank_value = sum(1 for value in d if value != 0)
    return {
        "is_psd": True,
        "certificate_kind": "ldlt_diagonal_nonnegative",
        "n": n,
        "L": l_original,
        "D": d[:],
        "L_perm": l,
        "permutation": perm,
        "rank": rank_value,
        "reason": None,
    }


def is_psd(matrix):
    """Exact boolean PSD decision via pivoted diagonal LDL^T."""
    return ldlt_psd(matrix)["is_psd"]


def psd_principal_minor_certificate(matrix):
    """Exact PSD decision by all principal minors (small matrices only).

    A symmetric rational matrix is PSD iff every principal minor is >= 0.
    Subsets are checked in deterministic bitmask order; on failure the first
    negative principal minor is returned as a witness.  Complexity is
    O(2^n * n^3) determinants, intended as an independent cross-check for small
    matrices; use ``ldlt_psd`` for the O(n^3) decision on large matrices.
    """
    a = as_matrix(matrix)
    _require_square(a, "psd_principal_minor_certificate matrix")
    _require_symmetric(a)
    n = len(a)
    if n == 0:
        return {
            "is_psd": True,
            "n": 0,
            "negative_minor_subset": None,
            "negative_minor_det": None,
            "minors_checked": 0,
        }
    checked = 0
    for mask in range(1, 1 << n):
        subset = [i for i in range(n) if (mask >> i) & 1]
        minor = [[a[i][j] for j in subset] for i in subset]
        value = determinant(minor)
        checked += 1
        if value < 0:
            return {
                "is_psd": False,
                "n": n,
                "negative_minor_subset": subset,
                "negative_minor_det": value,
                "minors_checked": checked,
            }
    return {
        "is_psd": True,
        "n": n,
        "negative_minor_subset": None,
        "negative_minor_det": None,
        "minors_checked": checked,
    }


def is_psd_principal_minors(matrix):
    """Exact PSD decision by checking all principal minors are nonnegative."""
    return psd_principal_minor_certificate(matrix)["is_psd"]


# ---------------------------------------------------------------------------
# Exact check of Y = L D L^T with D diagonal nonnegative
# ---------------------------------------------------------------------------


def check_ldlt_factorization(y_matrix, l_matrix, d_input, require_nonnegative=False):
    """Exactly check ``Y = L diag(D) L^T`` with D diagonal.

    ``D`` may be a length-n vector of diagonal entries or an n x n diagonal
    matrix.  Returns a structured report with exact Fraction values:

    * ``ok``: all required checks passed;
    * ``n``: matrix order (or None if shapes were malformed);
    * ``shape_ok``, ``Y_symmetric``, ``D_diagonal``, ``D_nonnegative``,
      ``reconstruction_exact``: individual exact booleans;
    * ``max_abs_reconstruction_error``: exact max |(L diag(D) L^T)_ij - Y_ij|;
    * ``D``: extracted diagonal entries (or None if malformed);
    * ``errors``: deterministic list of failure descriptions.

    When ``require_nonnegative`` is True (as in ``check_ldlt_psd``), a negative
    diagonal entry makes ``ok`` False.  This function never accepts floats and
    never uses tolerances.
    """
    errors = []
    report = {
        "ok": False,
        "n": None,
        "shape_ok": False,
        "Y_symmetric": False,
        "D_diagonal": False,
        "D_nonnegative": False,
        "reconstruction_exact": False,
        "max_abs_reconstruction_error": None,
        "D": None,
        "require_nonnegative": bool(require_nonnegative),
        "errors": errors,
    }
    try:
        y = as_matrix(y_matrix)
    except (TypeError, ValueError) as exc:
        errors.append("invalid Y matrix: %s: %s" % (type(exc).__name__, exc))
        return report
    try:
        l = as_matrix(l_matrix)
    except (TypeError, ValueError) as exc:
        errors.append("invalid L matrix: %s: %s" % (type(exc).__name__, exc))
        return report
    n = len(y)
    report["n"] = n
    if n > 0 and len(y[0]) != n:
        errors.append("Y is not square: %d x %d" % (n, len(y[0])))
        return report
    if len(l) != n or any(len(row) != n for row in l):
        errors.append("L shape %s does not match %d x %d" % (_shape(l), n, n))
        return report
    # D: vector of length n, or n x n diagonal matrix.
    d_is_matrix = False
    if isinstance(d_input, (list, tuple)):
        if len(d_input) > 0 and isinstance(d_input[0], (list, tuple)):
            d_is_matrix = True
    else:
        # Possibly another sequence type; decide by attempting vector first.
        pass
    d_diag = None
    if d_is_matrix:
        try:
            d_matrix = as_matrix(d_input)
        except (TypeError, ValueError) as exc:
            errors.append("invalid D matrix: %s: %s" % (type(exc).__name__, exc))
            return report
        if len(d_matrix) != n or any(len(row) != n for row in d_matrix):
            errors.append("D shape %s does not match %d x %d" % (_shape(d_matrix), n, n))
            return report
        d_diag = [d_matrix[i][i] for i in range(n)]
        d_diagonal = True
        for i in range(n):
            for j in range(n):
                if i != j and d_matrix[i][j] != 0:
                    d_diagonal = False
        report["D_diagonal"] = d_diagonal
        if not d_diagonal:
            errors.append("D is not diagonal")
    else:
        try:
            d_vector = as_vector(d_input)
        except (TypeError, ValueError) as exc:
            errors.append("invalid D vector: %s: %s" % (type(exc).__name__, exc))
            return report
        if len(d_vector) != n:
            errors.append("D vector length %d does not match %d" % (len(d_vector), n))
            return report
        d_diag = d_vector
        d_diagonal = True
        report["D_diagonal"] = True
    if d_diag is None:
        return report
    report["shape_ok"] = True
    report["D"] = d_diag
    y_symmetric = True
    for i in range(n):
        for j in range(i + 1, n):
            if y[i][j] != y[j][i]:
                y_symmetric = False
    report["Y_symmetric"] = y_symmetric
    if not y_symmetric:
        errors.append("Y is not symmetric")
    d_nonnegative = all(value >= 0 for value in d_diag)
    report["D_nonnegative"] = d_nonnegative
    if not d_nonnegative:
        errors.append("D has a negative diagonal entry")
    # Recompute L diag(D) L^T exactly, all entries (no symmetry shortcut).
    nonzero = [k for k, value in enumerate(d_diag) if value != 0]
    max_error = Fraction(0)
    for i in range(n):
        row_l_i = l[i]
        for j in range(n):
            row_l_j = l[j]
            total = Fraction(0)
            for k in nonzero:
                left = row_l_i[k]
                right = row_l_j[k]
                if left != 0 and right != 0:
                    total += left * d_diag[k] * right
            diff = total - y[i][j]
            if diff < 0:
                diff = -diff
            if diff > max_error:
                max_error = diff
    report["max_abs_reconstruction_error"] = max_error
    reconstruction_exact = max_error == 0
    report["reconstruction_exact"] = reconstruction_exact
    if not reconstruction_exact:
        errors.append(
            "L diag(D) L^T differs from Y (max abs error %s)" % (max_error,)
        )
    ok = report["shape_ok"] and y_symmetric and d_diagonal and reconstruction_exact
    if require_nonnegative:
        ok = ok and d_nonnegative
    report["ok"] = bool(ok)
    return report


def check_ldlt_psd(y_matrix, l_matrix, d_input):
    """Exactly check ``Y = L diag(D) L^T`` with D diagonal nonnegative."""
    return check_ldlt_factorization(
        y_matrix, l_matrix, d_input, require_nonnegative=True
    )


def assert_ldlt_psd(y_matrix, l_matrix, d_input):
    """Raise ``CertificateVerificationError`` unless the PSD LDL^T check passes."""
    report = check_ldlt_psd(y_matrix, l_matrix, d_input)
    if not report["ok"]:
        raise CertificateVerificationError(
            "exact LDL^T PSD certificate check failed: " + "; ".join(report["errors"]),
            report=report,
        )
    return report


# ---------------------------------------------------------------------------
# Deterministic JSON-friendly exact formatting helpers
# ---------------------------------------------------------------------------


def fraction_to_str(value):
    """Return the canonical exact rational string ('p' or 'p/q', q > 0)."""
    return str(to_fraction(value))


def vector_to_strs(values):
    """Return a list of canonical rational strings."""
    return [fraction_to_str(value) for value in as_vector(values)]


def matrix_to_strs(matrix):
    """Return nested lists of canonical rational strings."""
    a = as_matrix(matrix)
    return [[fraction_to_str(value) for value in row] for row in a]
