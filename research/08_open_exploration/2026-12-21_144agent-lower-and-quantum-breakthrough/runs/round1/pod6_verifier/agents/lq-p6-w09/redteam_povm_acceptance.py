#!/usr/bin/env python3
"""redteam_povm_acceptance.py -- exact/numerical acceptance criteria and
counterexamples for an m=11 entanglement-assisted zero-error POVM code on
C7 strong-square.

Run (mandated interpreter):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    redteam_povm_acceptance.py --out results.json

This script is an independent Pod-6 red-team artifact.  It implements:
  * the confusability graph C7 x_strong C7 (49 vertices, closed nbhd 9, 196 edges);
  * a strict numeric evaluator for general PSD message-indexed Bob effects
    beta_i^u (and the equal-frame/rank-one-vector description);
  * exact Fraction/Q(i) verification of rational fixtures (exact PSD via
    2r x 2r realification + symmetric-LDL pivoting, exact sums/products);
  * intentionally invalid non-code counterexamples which pass specific weak
    acceptance predicates but fail the exact conditions;
  * positive controls (valid classical m=10, non-projective POVM with
    within-message overlap, rank-2 effects, rank-one frame with multiplicity).
No positive m=11 code is constructed (that would settle alpha*(C7^2)=11);
the m=11 count check is tested by rejecting a valid m=10 code labelled 11.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

N7 = 7
NV = 49
VERT = [(a, b) for a in range(N7) for b in range(N7)]
VID = {v: i for i, v in enumerate(VERT)}
A = VID[(0, 0)]      # 0
B = VID[(2, 2)]      # 16
C = VID[(4, 4)]      # 32
D = VID[(0, 1)]      # 1 (adjacent to A)
E11 = VID[(1, 1)]    # 8 (diagonal neighbour of A)
CLASSICAL_IDS = [0, 2, 12, 15, 17, 26, 29, 31, 41, 46]


# --------------------------------------------------------------------------
# Graph C7 strong-square
# --------------------------------------------------------------------------
def cyclic_dist(a: int, b: int) -> int:
    d = (a - b) % 7
    return min(d, 7 - d)


def confusable_strong(u, v) -> bool:
    """Closed-neighbourhood confusability in C7 boxtimes C7."""
    return all(cyclic_dist(a, b) <= 1 for a, b in zip(u, v))


def confusable_cartesian(u, v) -> bool:
    """Closed-neighbourhood confusability in the WRONG graph C7 box C7."""
    if u == v:
        return True
    d = [cyclic_dist(a, b) for a, b in zip(u, v)]
    # Cartesian adjacency: exactly one coordinate is adjacent, the other equal.
    return (d[0] == 1 and d[1] == 0) or (d[0] == 0 and d[1] == 1)


def make_mask(conf_fn):
    return np.array([[1 if conf_fn(VERT[u], VERT[v]) else 0 for v in range(NV)]
                     for u in range(NV)], dtype=np.int8)


STRONG_MASK = make_mask(confusable_strong)
CARTESIAN_MASK = make_mask(confusable_cartesian)
IDS10 = [VID[VERT[i]] for i in CLASSICAL_IDS]
assert all(not confusable_strong(VERT[u], VERT[v])
           for u, v in itertools.combinations(CLASSICAL_IDS, 2))


# --------------------------------------------------------------------------
# Exact complex-rational arithmetic: entries are (Fraction re, Fraction im)
# --------------------------------------------------------------------------
def cf(re=0, im=0):
    if isinstance(re, tuple):
        return re
    return (Fraction(re), Fraction(im))


ZERO = cf(0)
ONE = cf(1)


def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def csub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cconj(x):
    return (x[0], -x[1])


def ciszero(x):
    return x[0] == 0 and x[1] == 0


def emat_zero(r):
    return [[ZERO for _ in range(r)] for _ in range(r)]


def emat_diag(vals):
    r = len(vals)
    M = emat_zero(r)
    for i in range(r):
        M[i][i] = cf(vals[i])
    return M


def emat_add(X, Y):
    r = len(X)
    return [[cadd(X[i][j], Y[i][j]) for j in range(r)] for i in range(r)]


def emat_sub(X, Y):
    r = len(X)
    return [[csub(X[i][j], Y[i][j]) for j in range(r)] for i in range(r)]


def emat_mul(X, Y):
    r = len(X)
    Z = emat_zero(r)
    for i in range(r):
        for k in range(r):
            xik = X[i][k]
            if ciszero(xik):
                continue
            for j in range(r):
                if not ciszero(Y[k][j]):
                    Z[i][j] = cadd(Z[i][j], cmul(xik, Y[k][j]))
    return Z


def emat_ct(X):
    r = len(X)
    return [[cconj(X[j][i]) for j in range(r)] for i in range(r)]


def emat_is_zero(X):
    return all(ciszero(x) for row in X for x in row)


def emat_eq(X, Y):
    r = len(X)
    return all(X[i][j] == Y[i][j] for i in range(r) for j in range(r))


def exact_hermitian(X):
    r = len(X)
    if any(len(row) != r for row in X):
        return False
    for i in range(r):
        if X[i][i][1] != 0:
            return False
        for j in range(i + 1, r):
            if X[i][j] != cconj(X[j][i]):
                return False
    return True


def exact_real_sym_psd(M) -> bool:
    """Exact PSD test for a real symmetric Fraction matrix.

    Symmetric-LDL with pivoting; zero diagonal with a nonzero active entry is
    the 2x2 indefinite minor [[0,a],[a,b]].
    """
    n = len(M)
    A = [row[:] for row in M]
    active = list(range(n))
    while active:
        piv = None
        for i in active:
            if A[i][i] < 0:
                return False
            if A[i][i] > 0 and piv is None:
                piv = i
        if piv is None:
            # all active diagonal entries are zero: PSD iff active block zero
            for i in active:
                for j in active:
                    if A[i][j] != 0:
                        return False
            return True
        p = A[piv][piv]
        rest = [i for i in active if i != piv]
        for j in rest:
            for k in rest:
                A[j][k] = A[j][k] - A[j][piv] * A[piv][k] / p
        active = rest
    return True


def exact_psd_hermitian(X) -> bool:
    """Hermitian A >= 0 over C iff realification [[Re,-Im],[Im,Re]] >= 0."""
    if not exact_hermitian(X):
        return False
    r = len(X)
    n = 2 * r
    R = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(r):
        for j in range(r):
            re, im = X[i][j]
            R[i][j] = re
            R[i][r + j] = -im
            R[r + i][j] = im
            R[r + i][r + j] = re
    # exact symmetry sanity
    for i in range(n):
        for j in range(n):
            if R[i][j] != R[j][i]:
                return False
    return exact_real_sym_psd(R)


def exact_verify(effects, H=None, m_expected=None, mask=STRONG_MASK):
    """Exact Fraction/Q(i) verification of the CLMW ensemble conditions.

    effects: list (messages) of list (NV) of r x r exact complex matrices.
    """
    errors = []
    m = len(effects)
    if m == 0:
        return {"passed": False, "errors": ["no messages"], "stats": {}}
    r = len(effects[0][0])
    if m_expected is not None and m != m_expected:
        errors.append("message count %d != expected %d" % (m, m_expected))
    if len(effects) != m:
        errors.append("ragged message count")
    for i in range(m):
        if len(effects[i]) != NV:
            errors.append("message %d has %d vertex effects (need %d)" %
                          (i, len(effects[i]), NV))
            continue
        for u in range(NV):
            X = effects[i][u]
            if len(X) != r or any(len(row) != r for row in X):
                errors.append("shape mismatch at (%d,%d)" % (i, u))
            elif not exact_hermitian(X):
                errors.append("non-Hermitian effect at (%d,%d)" % (i, u))
            elif not exact_psd_hermitian(X):
                errors.append("non-PSD effect at (%d,%d)" % (i, u))
    if errors:
        return {"passed": False, "errors": errors, "stats": {"m": m, "r": r}}

    if H is None:
        H = emat_zero(r)
        for u in range(NV):
            H = emat_add(H, effects[0][u])
    if not exact_hermitian(H):
        errors.append("H non-Hermitian")
    elif not exact_psd_hermitian(H):
        errors.append("H not PSD")

    trH = ZERO
    for k in range(r):
        trH = cadd(trH, H[k][k])
    if trH != cf(1):
        errors.append("Tr(H)=%s != 1" % (trH,))

    for i in range(m):
        S = emat_zero(r)
        for u in range(NV):
            S = emat_add(S, effects[i][u])
        if not emat_eq(S, H):
            errors.append("equal-completeness fails for message %d" % i)

    n_pairs = 0
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(NV):
                for v in range(NV):
                    if mask[u, v] and not emat_is_zero(
                            emat_mul(effects[i][u], effects[j][v])):
                        errors.append("forbidden product nonzero: i=%d j=%d u=%d v=%d" %
                                      (i, j, u, v))
                        n_pairs += 1
                        if n_pairs > 5:
                            break
                if n_pairs > 5:
                    break
            if n_pairs > 5:
                break
        if n_pairs > 5:
            break
    return {
        "passed": len(errors) == 0,
        "errors": errors[:12],
        "stats": {
            "m": m, "r": r, "trace_H": str(trH),
            "checked_pairs": (m * (m - 1) // 2) * int(mask.sum()),
        },
    }


# --------------------------------------------------------------------------
# Numeric evaluator (float64), with selectable weak conditions
# --------------------------------------------------------------------------
def np_effect_matrix(entries, r):
    """entries: dict (i,u)-> numpy matrix/scalar -> array (m,NV,r,r)."""
    if not entries:
        raise ValueError("empty")
    m = max(k[0] for k in entries) + 1
    arr = np.zeros((m, NV, r, r), dtype=np.complex128)
    for (i, u), val in entries.items():
        arr[i, u] = val
    return arr


def numeric_evaluate(effects, H=None, m_expected=None, mask=None,
                     check_self=True, check_other=True, pairs_mode="all",
                     completeness="operator", trace_norm=True,
                     psd_tol=1e-13, eq_tol=5e-14, trace_tol=5e-14,
                     orth_tol=1e-13, herm_tol=1e-13,
                     support_project=False):
    """Evaluate CLMW conditions; weak predicates are obtained by flags.

    All residuals are absolute Frobenius norms; Tr(H) is normalized to 1.
    `passed` uses strict '<' for every tolerance.
    """
    if mask is None:
        mask = STRONG_MASK
    effects = np.asarray(effects, dtype=np.complex128)
    if effects.ndim != 4:
        return {"passed": False, "failures": ["bad effects ndim"], "metrics": {}}
    m, nv, r, r2 = effects.shape
    if nv != NV or r != r2:
        return {"passed": False, "failures": ["bad effects shape"], "metrics": {}}
    failures = []
    if m_expected is not None and m != m_expected:
        failures.append("message count %d != expected %d" % (m, m_expected))
    if not np.all(np.isfinite(effects)):
        failures.append("non-finite effects")
    if H is None:
        H = np.sum(effects[0], axis=0)
    else:
        H = np.asarray(H, dtype=np.complex128)
        if H.shape != (r, r):
            return {"passed": False, "failures": ["bad H shape"], "metrics": {}}
    if not np.all(np.isfinite(H)):
        failures.append("non-finite H")

    if support_project:
        Hs = 0.5 * (H + H.conj().T)
        w, V = np.linalg.eigh(Hs)
        cut = 1e-9 * max(1.0, float(np.max(np.abs(w))))
        P = V[:, w > cut] @ V[:, w > cut].conj().T
        H = P @ H @ P
        effects = np.einsum("ab,ijbc,cd->ijad", P, effects, P, optimize=True)

    # Hermiticity
    herm = float(np.max(np.linalg.norm(effects - np.conj(np.transpose(effects, (0, 1, 3, 2))),
                                       axis=(-2, -1))))
    herm = max(herm, float(np.linalg.norm(H - H.conj().T)))
    if not (herm < herm_tol):
        failures.append("Hermiticity residual %.3e >= %.1e" % (herm, herm_tol))

    # PSD
    min_eig = float("inf")
    for i in range(m):
        for u in range(NV):
            e = np.linalg.eigvalsh(0.5 * (effects[i, u] + effects[i, u].conj().T)).min()
            min_eig = min(min_eig, float(e))
    min_eig = min(min_eig, float(np.linalg.eigvalsh(0.5 * (H + H.conj().T)).min()))
    if not (min_eig >= -psd_tol):
        failures.append("PSD margin %.3e < -%.1e" % (min_eig, psd_tol))

    # trace
    trH = float(np.real(np.trace(H)))
    if trace_norm and not (abs(trH - 1.0) < trace_tol):
        failures.append("Tr(H)-1 = %.3e >= %.1e" % (abs(trH - 1.0), trace_tol))

    # equal completeness
    sums = np.sum(effects, axis=1)
    eq_res = float(np.max(np.linalg.norm(sums - H[None, :, :], axis=(-2, -1))))
    if completeness == "operator":
        if not (eq_res < eq_tol):
            failures.append("equal-completeness residual %.3e >= %.1e" % (eq_res, eq_tol))
    elif completeness == "trace":
        tr_res = float(np.max(np.abs(np.trace(sums, axis1=-2, axis2=-1) - 1.0)))
        eq_res = tr_res
        if not (tr_res < eq_tol):
            failures.append("trace-only completeness residual %.3e >= %.1e" % (tr_res, eq_tol))
    elif completeness != "skip":
        raise ValueError("bad completeness mode")

    # vertex pairs
    vpairs = []
    for u in range(NV):
        for v in range(NV):
            if not mask[u, v]:
                continue
            if u == v and not check_self:
                continue
            if u != v and not check_other:
                continue
            vpairs.append((u, v))
    if pairs_mode == "all":
        mpairs = [(i, j) for i in range(m) for j in range(i + 1, m)]
    elif pairs_mode == "first":
        mpairs = [(0, j) for j in range(1, m)]
    else:
        raise ValueError("bad pairs mode")

    normsF = np.linalg.norm(effects, axis=(-2, -1))
    max_fro = 0.0
    max_op = 0.0
    max_rel = 0.0
    arg = None
    Fo_trace = 0.0
    Fo_fro = 0.0
    for (i, j) in mpairs:
        for (u, v) in vpairs:
            X = effects[i, u]
            Y = effects[j, v]
            P = X @ Y
            nf = float(np.linalg.norm(P, "fro"))
            no = float(np.linalg.norm(P, 2))
            if nf > max_fro:
                max_fro = nf
                arg = (i, j, u, v)
            max_op = max(max_op, no)
            denom = float(normsF[i, u] * normsF[j, v])
            if denom > 1e-12:
                max_rel = max(max_rel, nf / denom)
            Fo_trace += 2.0 * float(np.real(np.trace(X @ Y)))
            Fo_fro += 2.0 * nf * nf
    if not (max_fro < orth_tol):
        failures.append("orthogonality max||beta_i^u beta_j^v||_F %.3e >= %.1e" %
                        (max_fro, orth_tol))

    metrics = {
        "m": int(m), "r": int(r), "trace_H": trH,
        "hermiticity_residual": herm,
        "min_eigenvalue": min_eig,
        "equal_completeness_residual": eq_res,
        "orthogonality_max_fro": max_fro,
        "orthogonality_max_op": max_op,
        "orthogonality_argmax": list(arg) if arg else None,
        "orthogonality_max_relative": max_rel,
        "Fo_trace": Fo_trace,
        "Fo_fro": Fo_fro,
        "R_agg_trace": math.sqrt(max(0.0, Fo_trace)),
        "R_agg_fro": math.sqrt(max(0.0, Fo_fro)),
        "vertex_pairs_checked": len(vpairs),
        "message_pairs_checked": len(mpairs),
        "tolerances": {
            "psd_tol": psd_tol, "eq_tol": eq_tol, "trace_tol": trace_tol,
            "orth_tol": orth_tol, "herm_tol": herm_tol,
        },
    }
    return {"passed": len(failures) == 0, "failures": failures, "metrics": metrics}


# --------------------------------------------------------------------------
# Fixture builders
# --------------------------------------------------------------------------
def ex_from_defs(defs, r, m=None):
    """defs: dict (i,u)-> exact r x r matrix; returns m-length list of NV."""
    if m is None:
        m = max(k[0] for k in defs) + 1
    out = [[emat_zero(r) for _ in range(NV)] for _ in range(m)]
    for (i, u), X in defs.items():
        out[i][u] = X
    return out


def ex_diag(d):
    return emat_diag([Fraction(x) for x in d])


def to_np_exact(effects):
    m = len(effects)
    r = len(effects[0][0])
    arr = np.zeros((m, NV, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(NV):
            for k in range(r):
                for l in range(r):
                    re, im = effects[i][u][k][l]
                    arr[i, u, k, l] = float(re) + 1j * float(im)
    return arr


def to_np_H_exact(H):
    r = len(H)
    arr = np.zeros((r, r), dtype=np.complex128)
    for k in range(r):
        for l in range(r):
            re, im = H[k][l]
            arr[k, l] = float(re) + 1j * float(im)
    return arr


def frame_to_effects(frame, r):
    """frame[i][u] = list of exact column vectors w in Q(i)^r."""
    m = len(frame)
    out = [[emat_zero(r) for _ in range(NV)] for _ in range(m)]
    for i in range(m):
        for u in range(NV):
            X = emat_zero(r)
            for w in frame[i][u]:
                for a in range(r):
                    for b in range(r):
                        X[a][b] = cadd(X[a][b], cmul(w[a], cconj(w[b])))
            out[i][u] = X
    return out


# --------------------------------------------------------------------------
# Positive controls
# --------------------------------------------------------------------------
def positive_controls():
    tests = []

    # P1: classical m=10 code, H=[1], scalar effects at an independent set.
    H1 = emat_diag([Fraction(1)])
    defs = {(i, CLASSICAL_IDS[i]): emat_diag([Fraction(1)]) for i in range(10)}
    E1 = ex_from_defs(defs, 1, m=10)
    r1 = exact_verify(E1, H1, m_expected=10)
    n1 = numeric_evaluate(to_np_exact(E1), to_np_H_exact(H1), m_expected=10)
    tests.append({"name": "P1_classical_m10_exact", "kind": "positive",
                  "exact": r1, "numeric_strict": n1,
                  "expected": "both pass; exercises exact PSD/products/sums at m=10"})

    # P2: valid m=2 non-projective scalar POVM with within-message overlap on
    # adjacent vertices A=(0,0), D=(0,1); the other message uses B=(2,2).
    H1b = emat_diag([Fraction(1)])
    defs = {(0, A): emat_diag([Fraction(1, 2)]),
            (0, D): emat_diag([Fraction(1, 2)]),
            (1, B): emat_diag([Fraction(1)])}
    E2 = ex_from_defs(defs, 1)
    r2 = exact_verify(E2, H1b, m_expected=2)
    n2 = numeric_evaluate(to_np_exact(E2), to_np_H_exact(H1b), m_expected=2)
    tests.append({"name": "P2_within_message_adjacent_overlap", "kind": "positive",
                  "exact": r2, "numeric_strict": n2,
                  "expected": "both pass; do NOT impose same-message orthogonality"})

    # P3: general rank-2 PSD effects: H=I_2/2; message 0 at A = H, message 1
    # at B = H (A,B nonconfusable). Not representable by one rank-1 vector per
    # vertex in r=2.
    H2 = ex_diag([Fraction(1, 2), Fraction(1, 2)])
    defs = {(0, A): H2, (1, B): H2}
    E3 = ex_from_defs(defs, 2)
    r3 = exact_verify(E3, H2, m_expected=2)
    n3 = numeric_evaluate(to_np_exact(E3), to_np_H_exact(H2), m_expected=2)
    tests.append({"name": "P3_rank2_effects_general_PSD", "kind": "positive",
                  "exact": r3, "numeric_strict": n3,
                  "expected": "both pass; rank-one single-vector-per-vertex is NOT necessary"})

    # P4: rank-one frame data with TWO vectors at the same vertex for H=I_2/2:
    # w1=(1/2,1/2), w2=(1/2,-1/2), sum ww* = I_2/2. Message 0 at A, message 1 at B.
    half = cf(Fraction(1, 2))
    vecs = [
        [half, half],
        [half, cf(-Fraction(1, 2))],
    ]
    frame = [[[] for _ in range(NV)] for _ in range(2)]
    frame[0][A] = vecs
    frame[1][B] = vecs
    E4 = frame_to_effects(frame, 2)
    r4 = exact_verify(E4, H2, m_expected=2)
    n4 = numeric_evaluate(to_np_exact(E4), to_np_H_exact(H2), m_expected=2)
    tests.append({"name": "P4_rank_one_frame_multiplicity", "kind": "positive",
                  "exact": r4, "numeric_strict": n4,
                  "expected": "both pass; general PSD effects admit multiple rank-one summands per vertex"})

    return tests, {"P1": E1, "P2": E2, "P3": E3, "P4": E4}, H1


# --------------------------------------------------------------------------
# Counterexamples (weak acceptance can pass a non-code)
# --------------------------------------------------------------------------
def counterexamples():
    tests = []
    eps = Fraction(1, 2 * 10 ** 12)        # 5e-13 exact rational
    epsf = 5e-13
    H1 = ex_diag([Fraction(1)])

    # CE1: only checking pairs involving message 0.
    H = ex_diag([Fraction(1, 2), Fraction(1, 2)])
    defs = {
        (0, A): ex_diag([Fraction(1, 2), 0]),
        (0, B): ex_diag([0, Fraction(1, 2)]),
        (1, A): ex_diag([0, Fraction(1, 2)]),
        (1, B): ex_diag([Fraction(1, 2), 0]),
        (2, A): ex_diag([0, Fraction(1, 2)]),
        (2, B): ex_diag([Fraction(1, 2), 0]),
    }
    E = ex_from_defs(defs, 2)
    ex = exact_verify(E, H, m_expected=3)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=3, pairs_mode="first")
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=3)
    tests.append({"name": "CE1_only_one_message_pairwise", "kind": "counterexample",
                  "weak_condition": "check orthogonality only for (message 0, message j)",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "r=2,H=I/2,A=(0,0),B=(2,2); msgs 1 and 2 share e2 at A and e1 at B; msg0 is orthogonal to both."})

    # CE2: open-neighborhood mask (self-confusability omitted).
    H = H1
    E = ex_from_defs({(0, A): ex_diag([Fraction(1)]),
                      (1, A): ex_diag([Fraction(1)])}, 1)
    ex = exact_verify(E, H, m_expected=2)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2, check_self=False)
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2)
    tests.append({"name": "CE2_open_neighborhood_missing_self", "kind": "counterexample",
                  "weak_condition": "check only distinct adjacent u!=v, omit u=v",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=1,H=1; both messages put beta=1 at the same vertex A=(0,0)."})

    # CE3: wrong confusability graph C7 box C7 (Cartesian).
    E = ex_from_defs({(0, A): ex_diag([Fraction(1)]),
                      (1, E11): ex_diag([Fraction(1)])}, 1)
    ex = exact_verify(E, H, m_expected=2)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2, mask=CARTESIAN_MASK)
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2)
    tests.append({"name": "CE3_wrong_cartesian_confusability", "kind": "counterexample",
                  "weak_condition": "use C7 box C7 (degree 4) adjacency instead of strong square",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=1,H=1; messages at A=(0,0) and E=(1,1), nonadjacent in Cartesian, adjacent in strong."})

    # CE4: trace not normalized (H trace 2), otherwise feasible;
    # allowed only if verifier skips normalization.
    Htr = ex_diag([Fraction(2)])
    E = ex_from_defs({(0, A): ex_diag([Fraction(2)]),
                      (1, B): ex_diag([Fraction(2)])}, 1)
    ex = exact_verify(E, Htr, m_expected=2)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(Htr), m_expected=2, trace_norm=False)
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(Htr), m_expected=2)
    tests.append({"name": "CE4_trace_not_normalized", "kind": "counterexample",
                  "weak_condition": "skip Tr(H)=1 normalization",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=1,H=[2]; beta=2 at A for msg0 and at B for msg1 (A,B nonconfusable)."})

    # CE5: equal trace per message, different operators H_i.
    H = ex_diag([Fraction(1, 2), Fraction(1, 2)])
    H_other = ex_diag([Fraction(3, 4), Fraction(1, 4)])
    E = ex_from_defs({(0, A): H, (1, B): H_other}, 2)
    ex = exact_verify(E, H, m_expected=2)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2, completeness="trace")
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2)
    tests.append({"name": "CE5_trace_only_completeness", "kind": "counterexample",
                  "weak_condition": "check Tr(sum_u beta_i^u)=1 per message only, not operator equality",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=2,H=diag(1/2,1/2); msg0 at A sums to H, msg1 at B sums to diag(3/4,1/4); both traces 1."})

    # CE6: approximate orthogonality (residual 5e-13 < 1e-12) but non-code.
    E6f = np.zeros((2, NV, 1, 1), dtype=np.complex128)
    E6f[0, A, 0, 0] = epsf
    E6f[0, B, 0, 0] = 1.0 - epsf
    E6f[1, A, 0, 0] = 1.0
    Hf = np.array([[1.0]], dtype=np.complex128)
    weak = numeric_evaluate(E6f, Hf, m_expected=2, orth_tol=1e-12)
    strict_small = numeric_evaluate(E6f, Hf, m_expected=2, orth_tol=1e-13)
    E6e = ex_from_defs({(0, A): ex_diag([eps]),
                        (0, B): ex_diag([1 - eps]),
                        (1, A): ex_diag([1])}, 1)
    ex = exact_verify(E6e, H1, m_expected=2)
    tests.append({"name": "CE6_loose_orthogonality_tolerance", "kind": "counterexample",
                  "weak_condition": "accept max residual < 1e-12 (literal gate)",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict_small["passed"],
                  "strict_numeric_failures": strict_small["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=1,H=1; msg0 has eps=5e-13 at A and 1-eps at B; msg1 has 1 at A. Product at A = eps."})

    # CE7: PSD tolerance: one negative eigenvalue -5e-13.
    H = ex_diag([Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)])
    defs = {
        (0, A): ex_diag([Fraction(1, 3), -eps, 0]),
        (0, B): ex_diag([0, Fraction(1, 3) + eps, Fraction(1, 3)]),
        (1, A): ex_diag([0, 0, Fraction(1, 3)]),
        (1, B): ex_diag([Fraction(1, 3), 0, 0]),
        (1, C): ex_diag([0, Fraction(1, 3), 0]),
    }
    E = ex_from_defs(defs, 3)
    ex = exact_verify(E, H, m_expected=2)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2, psd_tol=1e-12)
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2, psd_tol=1e-13)
    tests.append({"name": "CE7_loose_PSD_tolerance", "kind": "counterexample",
                  "weak_condition": "accept min eigenvalue >= -1e-12",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=3,H=I/3; msg0 at A has eigenvalue -5e-13 in coord 2, completed by B; all sums and products exact."})

    # CE8: valid m=10 code mislabelled m=11 (schema/count check).
    _, pos, _ = positive_controls()
    E10 = pos["P1"]
    ex = exact_verify(E10, H1, m_expected=11)
    weak = numeric_evaluate(to_np_exact(E10), to_np_H_exact(H1), m_expected=None)
    strict = numeric_evaluate(to_np_exact(E10), to_np_H_exact(H1), m_expected=11)
    tests.append({"name": "CE8_missing_m11_message", "kind": "counterexample",
                  "weak_condition": "do not enforce exactly 11 messages / claimed_m==len",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "the valid 10-message classical code passed with m_expected=11; it has only 10 messages."})

    # CE9: only same-vertex pairs checked (u=v), omitting distinct adjacent pairs.
    H = ex_diag([Fraction(1, 2), Fraction(1, 2)])
    defs = {
        (0, A): ex_diag([Fraction(1, 2), 0]),
        (0, D): ex_diag([0, Fraction(1, 2)]),
        (1, A): ex_diag([0, Fraction(1, 2)]),
        (1, D): ex_diag([Fraction(1, 2), 0]),
    }
    E = ex_from_defs(defs, 2)
    ex = exact_verify(E, H, m_expected=2)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2, check_other=False)
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2)
    tests.append({"name": "CE9_only_same_vertex_check", "kind": "counterexample",
                  "weak_condition": "check u=v products only, omit distinct confusable vertices",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=2,H=I/2; A=(0,0),D=(0,1) adjacent; msg0 e1 at A,e2 at D; msg1 e2 at A,e1 at D; same-vertex products 0, cross products 1/4."})

    # CE10: approximate equal-completeness (residual 5e-13).
    E10f = np.zeros((2, NV, 1, 1), dtype=np.complex128)
    E10f[0, A, 0, 0] = 1.0
    E10f[1, B, 0, 0] = 1.0 - epsf
    Hf = np.array([[1.0]], dtype=np.complex128)
    weak = numeric_evaluate(E10f, Hf, m_expected=2, eq_tol=1e-12)
    strict = numeric_evaluate(E10f, Hf, m_expected=2, eq_tol=5e-14)
    E10e = ex_from_defs({(0, A): ex_diag([1]), (1, B): ex_diag([1 - eps])}, 1)
    ex = exact_verify(E10e, H1, m_expected=2)
    tests.append({"name": "CE10_loose_completeness_tolerance", "kind": "counterexample",
                  "weak_condition": "accept ||sum_u beta_i^u - H||_F < 1e-12",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "m=2,r=1,H=1; msg0 at A=1, msg1 at B=1-5e-13; products zero because A,B nonconfusable; completeness residual 5e-13."})

    # CE11: rank-deficient H; projecting to supp(H) before PSD hides an
    # indefinite effect in the orthogonal nullspace.
    H = ex_diag([Fraction(1), 0])
    defs = {
        (0, A): ex_diag([Fraction(1), -eps]),
        (0, B): ex_diag([0, eps]),
        (1, C): ex_diag([Fraction(1), 0]),
    }
    E = ex_from_defs(defs, 2)
    ex = exact_verify(E, H, m_expected=2)
    weak = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2, support_project=True)
    strict = numeric_evaluate(to_np_exact(E), to_np_H_exact(H), m_expected=2)
    tests.append({"name": "CE11_rank_deficient_support_projection", "kind": "counterexample",
                  "weak_condition": "compress to supp(H) before checking PSD (discard nullspace block)",
                  "weak_passed": weak["passed"], "weak_metrics": weak["metrics"],
                  "strict_numeric_passed": strict["passed"],
                  "strict_numeric_failures": strict["failures"],
                  "exact_passed": ex["passed"],
                  "math": "H=diag(1,0), A,B,C pairwise nonconfusable; msg0 A=diag(1,-5e-13),B=diag(0,5e-13); msg1 C=diag(1,0). Compressed to supp(H): valid rank-1 classical code; full matrix non-PSD."})

    return tests


# --------------------------------------------------------------------------
# Graph invariants and boundary tests
# --------------------------------------------------------------------------
def graph_invariants():
    deg = STRONG_MASK.sum(axis=1) - 1
    edges = int((STRONG_MASK.sum() - NV) // 2)
    # alpha via HiGHS MILP on the strong square
    edges_list = [(u, v) for u in range(NV) for v in range(u + 1, NV) if STRONG_MASK[u, v]]
    Cmat = np.zeros((len(edges_list), NV))
    for k, (u, v) in enumerate(edges_list):
        Cmat[k, u] = Cmat[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(Cmat, -np.inf, 1.0))
    ind = sorted(int(i) for i in np.where(np.round(res.x) > 0)[0])
    alpha = int(round(-res.fun))
    ok_ind = all(not confusable_strong(VERT[u], VERT[v])
                 for u, v in itertools.combinations(ind, 2))
    return {
        "vertices": NV,
        "degree_strong": sorted(set(int(x) for x in deg)),
        "closed_neighborhood_sizes_strong": sorted(set(int(x) for x in STRONG_MASK.sum(axis=1))),
        "unordered_edges_strong": edges,
        "ordered_closed_confusable_pairs_strong": int(STRONG_MASK.sum()),
        "symmetric_mask": bool(np.array_equal(STRONG_MASK, STRONG_MASK.T)),
        "diagonal_ones": int(np.trace(STRONG_MASK)),
        "closed_neighborhood_5dt": sorted(set(int(x) for x in CARTESIAN_MASK.sum(axis=1))),
        "edges_cartesian": int((CARTESIAN_MASK.sum() - NV) // 2),
        "alpha_C7_sq": alpha,
        "milp_status": int(res.status),
        "independent_set_ids": ind,
        "independent_set_vertices": [list(VERT[i]) for i in ind],
        "independent_set_valid": bool(ok_ind),
    }


def boundary_tests():
    out = []
    # Residual exactly 1e-12 must FAIL strict '<'.
    E = np.zeros((2, NV, 1, 1), dtype=np.complex128)
    E[0, A, 0, 0] = 1e-12
    E[0, B, 0, 0] = 1.0 - 1e-12
    E[1, A, 0, 0] = 1.0
    H = np.array([[1.0]], dtype=np.complex128)
    strict = numeric_evaluate(E, H, m_expected=2, orth_tol=1e-12)
    out.append({"name": "B1_residual_exactly_1e-12",
                "expected": "fails strict '< 1e-12'",
                "passed": strict["passed"], "metrics": strict["metrics"],
                "failures": strict["failures"]})
    # Residual 5e-13 passes literal 1e-12 but fails recommended 1e-13 margin.
    E[0, A, 0, 0] = 5e-13
    E[0, B, 0, 0] = 1.0 - 5e-13
    lit = numeric_evaluate(E, H, m_expected=2, orth_tol=1e-12)
    margin = numeric_evaluate(E, H, m_expected=2, orth_tol=1e-13)
    out.append({"name": "B2_residual_5e-13",
                "expected": "passes literal <1e-12, fails 1e-13 safety margin",
                "literal_passed": lit["passed"], "margin_passed": margin["passed"],
                "metrics": margin["metrics"]})
    return out


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json"))
    args = ap.parse_args()
    t0 = time.time()
    pos, pos_effects, _ = positive_controls()
    ces = counterexamples()
    graphs = graph_invariants()
    bounds = boundary_tests()
    results = {
        "agent": "lq-pod6/lq-p6-w09",
        "pod": "pod6_verifier",
        "purpose": "Mathematical red-team of POVM verifier acceptance for m=11 on C7 strong-square; exact/numerical criteria and non-code counterexamples.",
        "graph_invariants": graphs,
        "positive_controls": pos,
        "counterexamples": ces,
        "boundary_tests": bounds,
        "runtime_sec": None,
    }
    # Assertions: controls must pass, every weak predicate must pass, every
    # strict/exact checks on a CE must fail.
    problems = []
    for t in pos:
        if not t["exact"]["passed"]:
            problems.append(t["name"] + ": exact positive failed")
        if not t["numeric_strict"]["passed"]:
            problems.append(t["name"] + ": numeric positive failed")
    for t in ces:
        if not t["weak_passed"]:
            problems.append(t["name"] + ": weak predicate unexpectedly failed")
        if t["strict_numeric_passed"]:
            problems.append(t["name"] + ": strict numeric unexpectedly passed")
        if t["exact_passed"]:
            problems.append(t["name"] + ": exact unexpectedly passed")
    if not bounds[0]["passed"]:
        pass
    else:
        problems.append("B1: exact-1e-12 should fail strict gate")
    if not bounds[1]["literal_passed"]:
        problems.append("B2: 5e-13 should pass literal 1e-12 gate")
    if bounds[1]["margin_passed"]:
        problems.append("B2: 5e-13 should fail 1e-13 margin")
    results["assertion_problems"] = problems
    results["all_assertions_pass"] = (len(problems) == 0)
    results["runtime_sec"] = round(time.time() - t0, 3)
    outpath = args.out
    with open(outpath, "w") as fh:
        json.dump(results, fh, indent=2)
    print("graph:", json.dumps(graphs, sort_keys=True))
    print("positive_controls:")
    for t in pos:
        print("  %-42s exact=%s numeric=%s" %
              (t["name"], t["exact"]["passed"], t["numeric_strict"]["passed"]))
    print("counterexamples:")
    for t in ces:
        m = t["weak_metrics"]
        print("  %-42s weak=%s strict_numeric=%s exact=%s  residual_F=%.3e min_eig=%.3e" %
              (t["name"], t["weak_passed"], t["strict_numeric_passed"], t["exact_passed"],
               m["orthogonality_max_fro"], m["min_eigenvalue"]))
    print("boundary:", json.dumps(bounds, sort_keys=True))
    print("all_assertions_pass:", results["all_assertions_pass"])
    if problems:
        print("PROBLEMS:", problems)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
