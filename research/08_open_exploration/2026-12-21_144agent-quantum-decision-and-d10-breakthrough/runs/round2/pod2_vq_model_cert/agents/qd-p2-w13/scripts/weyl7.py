#!/usr/bin/env python3
"""Exact d=7 clock/shift Weyl operators over Z[zeta7] and stabilizer families.

Conventions
-----------
Z |j> = z^j |j>,  X |j> = |j+1 mod 7>,  D_{a,b} = Z^a X^b  (a,b in Z/7Z).

Exact identities verified in this module (all over K = Q(zeta7)):
    Z X = z X Z
    D_{a,b} D_{c,d} = z^{-c b} D_{a+c, b+d}
    D_{a,b}^m = z^{-a b m(m-1)/2} D_{m a, m b}
    D_{a,b}^H D_{a,b} = I,   D_{a,b}^7 = I
    Tr(D_{a,b}^H D_{c,d}) = 7 delta_{(a,b),(c,d)}

Stabilizer / character projectors
---------------------------------
For each of the 8 Lagrangians (lines) H = <(a,b)> in (Z/7Z)^2 and each
j in 0..6:
    P_{a,b;j} = (1/7) sum_{m=0}^6 z^{-j m} D_{a,b}^m.
These are rank-one Hermitian projectors, form an orthonormal basis of C^7
for each line, and the 8 bases are mutually unbiased: Tr(P Q) = 1/7 for
projectors from different lines.
"""
from __future__ import annotations

from zeta7 import (
    K, mat_zero, mat_identity, mat_add, mat_sub, mat_scale, mat_mul,
    mat_adjoint, mat_trace, mat_equal, mat_is_hermitian, mat_is_zero,
    mat_is_unitary, mat_pow, psd_check,
)

from fractions import Fraction

DIM = 7
_K0 = K.zero()
_K1 = K.one()
_INV7 = K(Fraction(1, 7))


def clock():
    """Diagonal clock matrix Z = diag(1,z,z^2,...,z^6)."""
    M = [[K.zero() for _ in range(DIM)] for _ in range(DIM)]
    for j in range(DIM):
        M[j][j] = K.zpow(j)
    return M


def shift():
    """Cyclic shift matrix X with X|j> = |j+1 mod 7>."""
    M = [[K.zero() for _ in range(DIM)] for _ in range(DIM)]
    for j in range(DIM):
        M[(j + 1) % DIM][j] = K.one()
    return M


def weyl_dense(a: int, b: int):
    """Dense 7x7 matrix of D_{a,b} = Z^a X^b over K."""
    a %= DIM
    b %= DIM
    M = [[K.zero() for _ in range(DIM)] for _ in range(DIM)]
    # D_{a,b} e_j = z^{a (j+b)} e_{j+b}
    for j in range(DIM):
        M[(j + b) % DIM][j] = K.zpow((a * (j + b)) % DIM)
    return M


def weyl_action(a: int, b: int, j: int):
    """Return (row, coefficient) of D_{a,b} e_j (monomial action)."""
    a %= DIM
    b %= DIM
    return (j + b) % DIM, K.zpow((a * (j + b)) % DIM)


def weyl_mul_rule(a, b, c, d):
    """Return (phase K, (a+c mod7, b+d mod7)) for D_{a,b} D_{c,d}."""
    phase = K.zpow((-c * b) % DIM)
    return phase, ((a + c) % DIM, (b + d) % DIM)


def weyl_power_rule(a, b, m):
    """Return (phase K, (ma mod7, mb mod7)) for D_{a,b}^m."""
    a %= DIM
    b %= DIM
    phase = K.zpow((-a * b * m * (m - 1) // 2) % DIM)
    return phase, ((m * a) % DIM, (m * b) % DIM)


def line_directions():
    """The 8 projective lines (Lagrangians) in F_7^2."""
    return [(1, k) for k in range(DIM)] + [(0, 1)]


def stabilizer_projector(a: int, b: int, j: int):
    """P_{a,b;j} = (1/7) sum_{m=0}^6 z^{-j m} D_{a,b}^m."""
    a %= DIM
    b %= DIM
    j %= DIM
    M = [[K.zero() for _ in range(DIM)] for _ in range(DIM)]
    for m in range(DIM):
        phase, (aa, bb) = weyl_power_rule(a, b, m)
        coeff = K.zpow((-j * m) % DIM) * phase * _INV7
        if coeff.is_zero():
            continue
        Dm = weyl_dense(aa, bb)
        for r in range(DIM):
            for c in range(DIM):
                if not Dm[r][c].is_zero():
                    M[r][c] = M[r][c] + coeff * Dm[r][c]
    return M


def all_stabilizer_projectors():
    """Return dict mapping (a,b,j) -> exact projector, 56 entries."""
    out = {}
    for (a, b) in line_directions():
        for j in range(DIM):
            out[(a, b, j)] = stabilizer_projector(a, b, j)
    return out


def _trace_product(A, B):
    """Exact trace of A*B without forming the full product."""
    n = len(A)
    s = K.zero()
    for i in range(n):
        for j in range(n):
            s = s + A[i][j] * B[j][i]
    return s


def check_weyl_relations(sample_dense_pairs=None):
    """Exact verification of the Weyl algebra relations.

    Returns a dictionary of Boolean flags and counts.  Dense matrix checks are
    performed for all 49 unitarities, the ZX relation, and for multiplication
    formula verification on a deterministic set of pairs (all pairs are also
    verified at the monomial-action level).
    """
    z = K.z()
    Z = clock()
    X = shift()

    res = {}
    res["Z_unitary"] = mat_is_unitary(Z)
    res["X_unitary"] = mat_is_unitary(X)
    res["ZX_eq_zXZ"] = mat_equal(mat_mul(Z, X), mat_scale(z, mat_mul(X, Z)))

    Ds = {(a, b): weyl_dense(a, b) for a in range(DIM) for b in range(DIM)}
    res["all_49_unitary_dense"] = all(mat_is_unitary(D) for D in Ds.values())
    res["D_0_0_identity"] = mat_equal(Ds[(0, 0)], mat_identity(DIM))

    # multiplication formula: monomial action check for all 49*49 pairs,
    # dense matrix check for a deterministic set of pairs (or all if requested).
    pairs = [(a, b, c, d) for a in range(DIM) for b in range(DIM)
             for c in range(DIM) for d in range(DIM)]
    monomial_ok = True
    for (a, b, c, d) in pairs:
        phase, (aa, bb) = weyl_mul_rule(a, b, c, d)
        for j in range(DIM):
            row1, coef1 = weyl_action(c, d, j)
            row2, coef2 = weyl_action(a, b, row1)
            row3, coef3 = weyl_action(aa, bb, j)
            if row2 != row3 or coef1 * coef2 != phase * coef3:
                monomial_ok = False
                break
        if not monomial_ok:
            break
    res["mul_formula_all_2401_monomial"] = monomial_ok
    if sample_dense_pairs is None:
        sample_dense_pairs = [(a, b, c, d) for (a, b) in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 5), (3, 4)]
                              for (c, d) in [(0, 0), (1, 0), (0, 1), (2, 3), (6, 5)]]
    dense_mul_ok = True
    for (a, b, c, d) in sample_dense_pairs:
        phase, (aa, bb) = weyl_mul_rule(a, b, c, d)
        if not mat_equal(mat_mul(Ds[(a, b)], Ds[(c, d)]), mat_scale(phase, Ds[(aa, bb)])):
            dense_mul_ok = False
            break
    res["mul_formula_dense_sample"] = dense_mul_ok

    # D^7 = I and power formula, dense check on all 49
    pow_ok = True
    for (a, b), D in Ds.items():
        if not mat_equal(mat_pow(D, DIM), mat_identity(DIM)):
            pow_ok = False
            break
        for m in range(1, 8):
            phase, (aa, bb) = weyl_power_rule(a, b, m)
            if not mat_equal(mat_pow(D, m), mat_scale(phase, Ds[(aa, bb)])):
                pow_ok = False
                break
        if not pow_ok:
            break
    res["power_formula_all_49"] = pow_ok

    # trace orthogonality all pairs, computed via the exact monomial action
    trace_ok = True
    for (a, b) in Ds:
        for (c, d) in Ds:
            tr = K.zero()
            for j in range(DIM):
                row1, coef1 = weyl_action(a, b, j)
                row2, coef2 = weyl_action(c, d, j)
                if row1 == row2:
                    tr = tr + coef1.conj() * coef2
            expected = K(7) if (a, b) == (c, d) else K.zero()
            if tr != expected:
                trace_ok = False
                break
        if not trace_ok:
            break
    res["trace_orthogonality_all_2401"] = trace_ok

    # a small dense cross-check of trace orthogonality
    sample_pairs = [((0, 0), (0, 0)), ((1, 0), (1, 0)), ((1, 0), (0, 1)),
                    ((2, 5), (2, 5)), ((3, 4), (1, 1)), ((0, 1), (6, 6))]
    dense_trace_ok = True
    for k1, k2 in sample_pairs:
        tr = mat_trace(mat_mul(mat_adjoint(Ds[k1]), Ds[k2]))
        expected = K(7) if k1 == k2 else K.zero()
        if tr != expected:
            dense_trace_ok = False
    res["trace_orthogonality_dense_sample"] = dense_trace_ok

    return res


def _monomial_entry(M, j):
    """Return (row, value) of the unique nonzero entry in column j."""
    for i in range(DIM):
        if not M[i][j].is_zero():
            return i, M[i][j]
    return None, K.zero()


def check_stabilizer_projectors():
    """Exact Boolean audit of all 56 rank-one stabilizer projectors."""
    P = all_stabilizer_projectors()
    lines = line_directions()
    res = {
        "n_projectors": len(P),
        "n_lines": len(lines),
        "all_hermitian": True,
        "all_idempotent": True,
        "all_trace_one": True,
        "all_psd_rank1": True,
        "within_line_orthonormal": True,
        "within_line_complete": True,
        "cross_line_unbiased_1_over_7": True,
        "first_failure": None,
    }
    I7 = mat_identity(DIM)
    inv7 = _INV7
    for key, M in P.items():
        if not mat_is_hermitian(M):
            res["all_hermitian"] = False; res["first_failure"] = ("hermitian", key); break
        if not mat_equal(mat_mul(M, M), M):
            res["all_idempotent"] = False; res["first_failure"] = ("idempotent", key); break
        if mat_trace(M) != K.one():
            res["all_trace_one"] = False; res["first_failure"] = ("trace", key); break
        pc = psd_check(M)
        if not (pc["psd"] and pc["rank"] == 1):
            res["all_psd_rank1"] = False; res["first_failure"] = ("psd_rank", key, pc); break
    if res["first_failure"] is None:
        for (a, b) in lines:
            Ps = [P[(a, b, j)] for j in range(DIM)]
            # pairwise trace orthogonality
            for j in range(DIM):
                for k in range(j + 1, DIM):
                    if _trace_product(Ps[j], Ps[k]) != K.zero():
                        res["within_line_orthonormal"] = False
                        res["first_failure"] = ("within_orth", (a, b, j, k)); break
                if not res["within_line_orthonormal"]:
                    break
            if not res["within_line_orthonormal"]:
                break
            S = mat_zero(DIM)
            for M in Ps:
                S = mat_add(S, M)
            if not mat_equal(S, I7):
                res["within_line_complete"] = False
                res["first_failure"] = ("within_complete", (a, b)); break
        if res["first_failure"] is None:
            for i, (a, b) in enumerate(lines):
                for (c, d) in lines[i + 1:]:
                    for j in range(DIM):
                        for k in range(DIM):
                            tr = _trace_product(P[(a, b, j)], P[(c, d, k)])
                            if tr != inv7:
                                res["cross_line_unbiased_1_over_7"] = False
                                res["first_failure"] = ("cross_unbiased", (a, b, j, c, d, k), tr.to_str())
                                break
                        if not res["cross_line_unbiased_1_over_7"]:
                            break
                    if not res["cross_line_unbiased_1_over_7"]:
                        break
                if not res["cross_line_unbiased_1_over_7"]:
                    break
    res["all_ok"] = all(res[k] for k in [
        "all_hermitian", "all_idempotent", "all_trace_one", "all_psd_rank1",
        "within_line_orthonormal", "within_line_complete",
        "cross_line_unbiased_1_over_7"])
    return res


__all__ = [
    "DIM", "clock", "shift", "weyl_dense", "weyl_action", "weyl_mul_rule",
    "weyl_power_rule", "line_directions", "stabilizer_projector",
    "all_stabilizer_projectors", "check_weyl_relations",
    "check_stabilizer_projectors",
]
