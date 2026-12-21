#!/usr/bin/env python3
"""w5_calibration — self-contained exact/rational calibration suite for Pod S.

Outputs:
  outputs/exact_calibration.json   machine-readable values and verification flags
  outputs/certificates.md          human-readable exact certificate summary

Run (required environment):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/exact_calibration.py

Exact arithmetic (stdlib fractions only) is used for every asserted algebraic
identity, PSD certificate, rank, exhaustive independent-set count and W32.3
inequality.  Floating-point work is confined to (a) HiGHS MILP for the known
value alpha(C5^3)=10 and (b) cvxpy/CLARABEL/SCS solver cross-checks of
vartheta(C5), vartheta(C7), vartheta(G27); these are labelled numerical and
their exact counterparts are proved independently below.
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from number_field import (  # noqa: E402
    QCOS7, QSQRT5, RealAlgElement, is_psd_exact, make_qcos7, make_qsqrt5,
    q5, qc, sgn, sqrt_interval,
)
from graphs import (  # noqa: E402
    adj_to_matrix, alpha_by_exhaustion, build_g27, complement_adj, cycle_adj,
    edge_list, is_independent, max_independent_exact_bnb, strong_power_adj,
    verify_srg, verify_simple_adj,
)

OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
OUT = {}


# ============================================================================
# small linear algebra helpers (exact, generic over Fraction or field elements)
# ============================================================================
def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def total_sum(A):
    return sum(sum(row) for row in A)


def transpose(A):
    return [list(col) for col in zip(*A)]


def zeros(n, m, zero=Fraction(0)):
    return [[zero for _ in range(m)] for _ in range(n)]


def identity(n, one=Fraction(1), zero=Fraction(0)):
    return [[one if i == j else zero for j in range(n)] for i in range(n)]


def ifelse(cond, a, b):
    return a if cond else b


def rank_over_Q(M):
    """Exact rank of an integer/rational matrix via Fraction Gauss-Jordan."""
    R = [[Fraction(x) for x in row] for row in M]
    nrows, ncols = len(R), len(R[0])
    r = 0
    piv_cols = []
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if R[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        R[r], R[piv] = R[piv], R[r]
        pv = R[r][c]
        R[r] = [x / pv for x in R[r]]
        for i in range(nrows):
            if i != r and R[i][c] != 0:
                f = R[i][c]
                R[i] = [R[i][j] - f * R[r][j] for j in range(ncols)]
        piv_cols.append(c)
        r += 1
        if r == nrows:
            break
    return r, R, piv_cols


def solve_square_fraction(A, b):
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, n):
            if M[r][col] != 0:
                piv = r
                break
        assert piv is not None, "singular matrix in solve_square_fraction"
        M[row], M[piv] = M[piv], M[row]
        pv = M[row][col]
        M[row] = [x / pv for x in M[row]]
        for r in range(n):
            if r != row and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][j] - f * M[row][j] for j in range(n + 1)]
        row += 1
    return [M[i][n] for i in range(n)]


def solve_square_field(A, b):
    """Solve A x = b where A,b are RealAlgElement matrices of the same field."""
    n = len(A)
    field = A[0][0].field
    zero = RealAlgElement(field, field.zero)
    one = RealAlgElement(field, field.one)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, n):
            if M[r][col].sign() != 0:
                piv = r
                break
        assert piv is not None, "singular matrix in solve_square_field"
        M[row], M[piv] = M[piv], M[row]
        pv = M[row][col]
        M[row] = [x / pv for x in M[row]]
        for r in range(n):
            if r != row and M[r][col].sign() != 0:
                f = M[r][col]
                M[r] = [M[r][j] - f * M[row][j] for j in range(n + 1)]
        row += 1
    return [M[i][n] for i in range(n)]


def rank_over_field(M):
    R = [[x for x in row] for row in M]
    nrows, ncols = len(R), len(R[0])
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if R[i][c].sign() != 0:
                piv = i
                break
        if piv is None:
            continue
        R[r], R[piv] = R[piv], R[r]
        pv = R[r][c]
        R[r] = [x / pv for x in R[r]]
        for i in range(nrows):
            if i != r and R[i][c].sign() != 0:
                f = R[i][c]
                R[i] = [R[i][j] - f * R[r][j] for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def el_coeffs(x):
    if isinstance(x, RealAlgElement):
        return [str(v) for v in x.c]
    return str(x)


def el_dec(x, digits=30):
    if isinstance(x, RealAlgElement):
        return x.decimal(digits)
    return None


# ============================================================================
# numeric-only SDP cross-check (never used for an asserted exact value)
# ============================================================================
def numeric_theta(adj, solver="CLARABEL"):
    import cvxpy as cp
    n = len(adj)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if j in adj[i]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        if solver == "SCS":
            prob.solve(solver="SCS", eps=1e-9, max_iters=50000)
        else:
            prob.solve(solver=solver)
        return {
            "status": str(prob.status),
            "value": None if prob.value is None else float(prob.value),
        }
    except Exception as exc:  # solver numerical failure is recorded, not hidden
        return {"status": "error", "error": repr(exc)}


def numeric_theta_pair(adj):
    out = {}
    for solver in ("CLARABEL", "SCS"):
        t0 = time.time()
        r = numeric_theta(adj, solver)
        r["seconds"] = round(time.time() - t0, 3)
        out[solver] = r
    return out


# ============================================================================
# MILP helper (scipy/HiGHS) used only for alpha(C5^3) and as a witness finder
# ============================================================================
def milp_alpha(adj, time_limit=120.0):
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    n = len(adj)
    edges = edge_list(adj)
    m = len(edges)
    rows = []
    cols = []
    vals = []
    for r, (i, j) in enumerate(edges):
        rows.extend([r, r])
        cols.extend([i, j])
        vals.extend([1.0, 1.0])
    A = np.zeros((m, n), dtype=float)
    for r, (i, j) in enumerate(edges):
        A[r, i] = 1.0
        A[r, j] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A, -np.inf, np.ones(m)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0},
    )
    sol = [int(i) for i in range(n) if res.x is not None and res.x[i] > 0.5]
    sol = sorted(sol)
    assert is_independent(adj, sol)
    return {
        "value": int(round(-res.fun)) if res.fun is not None else None,
        "status": int(res.status),
        "message": str(res.message),
        "mip_gap": float(res.mip_gap) if getattr(res, "mip_gap", None) is not None else None,
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "witness": sol,
        "witness_independent": is_independent(adj, sol),
        "edges": m,
        "vertices": n,
        "note": "HiGHS MILP optimal status with zero gap; floating-point branch-and-bound, not a rational certificate.",
    }


def alpha_c5_cube_exact_slice_dp():
    """Exact integer proof that alpha(C5^3)=10 by slicing along the third coordinate.

    Every independent set S of C5^3 decomposes into five slices S_c subset of V(C5^2),
    each an independent set of C5^2 (there are exactly 1411 such sets; sizes
    {0:1,1:25,2:200,3:600,4:575,5:10}).  Consecutive slices (cyclic mod 5) must be
    cross-independent: S_{c+1} is contained in the complement of the closed
    neighbourhood N[S_c] in C5^2.  Maximising the sum of slice sizes over all
    compatible cyclic 5-tuples is an exact finite integer DP.  We reduce the starting
    slice to the 59 translation orbits of Z5^2 inside V(C5^2).
    """
    n = 5
    verts = [(i, j) for i in range(n) for j in range(n)]
    N = len(verts)

    def adj(u, v):
        if u == v:
            return False
        return all((a - b) % n in (0, 1, n - 1) for a, b in zip(u, v))

    nbr = [0] * N
    for i in range(N):
        for j in range(N):
            if adj(verts[i], verts[j]):
                nbr[i] |= 1 << j
    indep_masks = []

    def rec(P, mask):
        if P == 0:
            indep_masks.append(mask)
            return
        v = (P & -P).bit_length() - 1
        rec(P & ~(1 << v), mask)
        rec(P & ~(1 << v) & ~nbr[v], mask | (1 << v))

    rec((1 << N) - 1, 0)
    sizes = [m.bit_count() for m in indep_masks]
    closed = [nbr[i] | (1 << i) for i in range(N)]
    nmask = []
    for m in indep_masks:
        u = 0
        q = m
        while q:
            l = q & -q
            v = l.bit_length() - 1
            q ^= l
            u |= closed[v]
        nmask.append(u)
    comp = []
    for a in range(len(indep_masks)):
        comp.append([b for b in range(len(indep_masks)) if (indep_masks[b] & nmask[a]) == 0])
    idx_of = {m: i for i, m in enumerate(indep_masks)}

    def translate(m, dy, dx):
        out = 0
        q = m
        while q:
            l = q & -q
            v = l.bit_length() - 1
            q ^= l
            i, j = verts[v]
            out |= 1 << (((i + dy) % 5) * 5 + (j + dx) % 5)
        return out

    seen = set()
    reps = []
    for i, m in enumerate(indep_masks):
        if i in seen:
            continue
        orb = set()
        for dy in range(5):
            for dx in range(5):
                orb.add(idx_of[translate(m, dy, dx)])
        seen |= orb
        reps.append(i)
    best = -1
    best_seq = None
    for s0 in reps:
        dp = {s0: (sizes[s0], [s0])}
        for _ in range(4):
            ndp = {}
            for a, (val, path) in dp.items():
                for b in comp[a]:
                    nv = val + sizes[b]
                    if b not in ndp or nv > ndp[b][0]:
                        ndp[b] = (nv, path + [b])
            dp = ndp
        for s4, (val, path) in dp.items():
            if s0 in comp[s4] and val > best:
                best = val
                best_seq = path
    assert best_seq is not None
    return {
        "value": best,
        "independent_sets_C5_sq": len(indep_masks),
        "size_distribution_C5_sq": {str(k): sum(1 for s in sizes if s == k) for k in range(6)},
        "compatible_pairs": sum(len(c) for c in comp),
        "translation_orbit_reps": len(reps),
        "best_slice_sizes": [sizes[i] for i in best_seq],
        "method": "exact integer slice DP over all independent sets of C5^2; exhaustive, no floating point",
    }


# ============================================================================
# 1. C5: theta(C5)=sqrt5 exact primal+dual SDP certificates + alpha values
# ============================================================================
def section_c5():
    S = QSQRT5
    A = cycle_adj(5)
    A1 = A
    A2 = complement_adj(A)  # distance-2 graph on C5 (isomorphic to C5)
    one = RealAlgElement(S, S.one)
    zero = RealAlgElement(S, S.zero)
    a_el = q5(1, 0) / q5(5, 0)
    b_el = (q5(0, 1) - q5(1, 0)) / q5(10, 0)

    # ---- primal certificate X* ----
    X = [[zero for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            if i == j:
                X[i][j] = a_el
            elif j in A2[i]:  # non-edge of C5 (distance 2)
                X[i][j] = b_el
            else:
                X[i][j] = zero
    assert X == transpose(X)
    assert trace(X) == one
    for (i, j) in edge_list(A):
        assert X[i][j] == zero
    assert total_sum(X) == q5(0, 1), total_sum(X)
    psdX, infoX = is_psd_exact(X)
    assert psdX, infoX

    # alternate exact PSD proof by explicit circulant eigenvalues (Fourier over Z5):
    # A2 (distance-2 graph, a 5-cycle) has eigenvalues 2, 2cos(4pi/5)=-(sqrt5+1)/2,
    # 2cos(2pi/5)=(sqrt5-1)/2 ; X = (1/5)I + ((sqrt5-1)/10) A2.
    # eigenvalues of A2 restricted to the three eigenspaces k=0 ; k=1,4 ; k=2,3:
    lam_A2 = [(q5(0, 1) - q5(1, 0)) / q5(2, 0),   # 2cos(2pi/5) = (sqrt5-1)/2
              -(q5(0, 1) + q5(1, 0)) / q5(2, 0)]  # 2cos(4pi/5) = -(sqrt5+1)/2
    eig0 = a_el + q5(2, 0) * b_el
    eig1 = a_el + lam_A2[0] * b_el
    eig2 = a_el + lam_A2[1] * b_el
    assert eig0 == q5(0, 1) / q5(5, 0)
    assert eig1 == q5(Fraction(1, 2), 0) - q5(0, Fraction(1, 10))  # (5-sqrt5)/10  (k=2,3 eigenspace)
    assert eig2 == zero                                # k=1,4 eigenspace
    assert sgn(eig0) > 0 and sgn(eig1) > 0

    # ---- dual certificate Z* = sqrt5 I + y A - J, y=(5-sqrt5)/2 ----
    t_el = q5(0, 1)
    y_el = (q5(5, 0) - q5(0, 1)) / q5(2, 0)
    Z = [[zero for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            val = -one  # -J
            if i == j:
                val = val + t_el
            if j in A1[i]:
                val = val + y_el
            Z[i][j] = val
    assert Z == transpose(Z)
    psdZ, infoZ = is_psd_exact(Z)
    assert psdZ, infoZ
    # exact projector identity Z = (5/2)(sqrt5-1) P, P_ij=(2/5)cos(2pi(i-j)/5)
    lamZ = q5(Fraction(5, 2), 0) * (q5(0, 1) - q5(1, 0))
    cos72 = (q5(0, 1) - q5(1, 0)) / q5(4, 0)
    cos144 = -(q5(0, 1) + q5(1, 0)) / q5(4, 0)
    P = [[zero for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            d = (i - j) % 5
            cval = q5(1, 0) if d == 0 else (cos72 if d in (1, 4) else cos144)
            P[i][j] = q5(Fraction(2, 5), 0) * cval
    assert P == transpose(P)
    assert matmul(P, P) == P
    assert [[lamZ * P[i][j] for j in range(5)] for i in range(5)] == Z
    assert sgn(lamZ) > 0

    # ---- orthonormal representation (Lovasz umbrella, exact Gram data in Q(sqrt5)) ----
    a2 = q5(1, 0) / q5(0, 1)          # 1/sqrt5
    b2 = q5(1, 0) - a2                 # 1 - 1/sqrt5
    assert a2 + b2 == one
    # non-adjacent inner products: a^2 + b^2 cos(4pi/5)
    inner_nonedge = a2 + b2 * cos144
    assert inner_nonedge == zero
    handle_sum = q5(5, 0) * a2
    assert handle_sum == q5(0, 1)
    gram_diag = [q5(5, 0) * a2, q5(Fraction(5, 2), 0) * b2, q5(Fraction(5, 2), 0) * b2]
    assert gram_diag[0] == q5(0, 1)
    assert gram_diag[1] == (q5(5, 0) - q5(0, 1)) / q5(2, 0)
    assert gram_diag[2] == gram_diag[1]
    assert sgn(gram_diag[0] - gram_diag[1]) > 0  # lambda_max(M)=sqrt5

    # ---- alpha values ----
    a5, w5 = alpha_by_exhaustion(A)
    assert a5 == 2 and is_independent(A, w5)
    A5sq = strong_power_adj(A, 2)
    diag5 = [i * 5 + (2 * i) % 5 for i in range(5)]
    assert is_independent(A5sq, diag5)
    # alpha(C5^2) <= theta(C5)^2 = 5, hence = 5
    try:
        bb5sq = max_independent_exact_bnb(A5sq, node_cap=2_000_000)
        bnb5sq = {"value": bb5sq["value"], "nodes": bb5sq["nodes"]}
    except RuntimeError as exc:
        bnb5sq = {"error": str(exc)}
    A5cube = strong_power_adj(A, 3)
    milp5cube = milp_alpha(A5cube)
    assert milp5cube["value"] == 10 and milp5cube["witness_independent"]
    dp5cube = alpha_c5_cube_exact_slice_dp()
    assert dp5cube["value"] == milp5cube["value"] == 10
    # alpha(C5^4)=25: keyed-flat 25-code (same construction as calibration_suite) + theta^4=25
    pts4 = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts4.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))

    def c5_conflict(p, q):
        return all(((a - b) % 5) in (0, 1, 4) for a, b in zip(p, q))

    conflicts4 = sum(1 for p, q in combinations(pts4, 2) if c5_conflict(p, q))
    assert conflicts4 == 0 and len(pts4) == 25

    res = {
        "theta_exact": {
            "value": "sqrt(5)",
            "primal_X": {
                "description": "X* = (1/5) I + ((sqrt5-1)/10) A(distance 2)",
                "coeffs_all": [[el_coeffs(X[i][j]) for j in range(5)] for i in range(5)],
                "trace": el_coeffs(trace(X)),
                "total_sum": el_coeffs(total_sum(X)),
                "psd_exact": psdX,
                "psd_info": {"pivots": infoX["pivots"]},
                "circulant_eigenvalues": [el_coeffs(eig0), el_coeffs(eig1), el_coeffs(eig2)],
            },
            "dual_Z": {
                "description": "Z* = sqrt5 I + ((5-sqrt5)/2) A - J = (5/2)(sqrt5-1) P",
                "t": el_coeffs(t_el),
                "y": el_coeffs(y_el),
                "coeffs_all": [[el_coeffs(Z[i][j]) for j in range(5)] for i in range(5)],
                "psd_exact": psdZ,
                "psd_info": {"pivots": infoZ["pivots"]},
                "projector_identity_verified": True,
            },
            "orthonormal_representation": {
                "construction": "u_i = (a, b cos(2pi i/5), b sin(2pi i/5)), a=5^(-1/4), b=sqrt(1-1/sqrt5), handle c=(1,0,0)",
                "a2": el_coeffs(a2), "b2": el_coeffs(b2),
                "a2_plus_b2_is_1": True,
                "nonedge_inner_product": el_coeffs(inner_nonedge),
                "handle_sum": el_coeffs(handle_sum),
                "gram_eigenvalues": [el_coeffs(v) for v in gram_diag],
                "lambda_max": el_coeffs(q5(0, 1)),
                "conclusion": "sum_i <c,u_i>^2 = sqrt5 and max_c c^T M c = sqrt5, so theta(C5) <= sqrt5",
            },
            "theta_value_decimal_30": q5(0, 1).decimal(30),
        },
        "alpha": {
            "n1": {"value": a5, "witness": w5, "method": "exhaustive over all subsets"},
            "n2": {"value": 5, "witness_flat": diag5,
                   "witness_coords": [[i, (2 * i) % 5] for i in range(5)],
                   "upper": "alpha(C5^2) <= theta(C5)^2 = 5 (multiplicativity of theta, exact)",
                   "bnb": bnb5sq},
            "n3": {"value": 10, "witness_flat": milp5cube["witness"], "milp": milp5cube,
                   "exact_slice_dp": dp5cube,
                   "note": "exact value: proved by integer slice DP over all 1411 independent sets of C5^2; "
                           "HiGHS MILP independently returns the same optimum and an exact 0-conflict 10-witness"},
            "n4": {"value": 25, "witness_size": len(pts4), "zero_conflicts": conflicts4,
                   "witness_keyed_flat": [list(p) for p in pts4],
                   "upper": "alpha(C5^4) <= theta(C5)^4 = 25 (exact)"},
        },
    }
    return res, A


# ============================================================================
# 2. G27: exact SRG, rational rank-7 fitting matrix, exact theta=9, alpha=6
# ============================================================================
def section_g27():
    verts, adj = build_g27()
    ok_srg, msg_srg = verify_srg(adj, 10, 1, 5)
    assert ok_srg, msg_srg
    n = 27
    Amat = adj_to_matrix(adj)
    # A^2 = 5I - 4A + 5J check (equivalent to SRG(27,10,1,5))
    A2 = [[sum(Amat[i][t] * Amat[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            exp = (5 if i == j else 0) - 4 * Amat[i][j] + 5
            assert A2[i][j] == exp

    # ---- spectrum from A^2 = 5I - 4A + 5J ----
    # eigenvalues k=10 (all-ones), 1 (multiplicity 20), -5 (multiplicity 6)
    trA = sum(Amat[i][i] for i in range(n))
    assert trA == 0
    f, g = 20, 6
    assert 10 + f - 5 * g == 0 and f + g == 26

    # ---- Haemers fitting matrix M = I - A (integer) ----
    M = [[(1 if i == j else (-1 if Amat[i][j] else 0)) for j in range(n)] for i in range(n)]
    for i in range(n):
        assert M[i][i] == 1  # nonzero diagonal
        for j in range(n):
            if i != j and Amat[i][j] == 0:
                assert M[i][j] == 0  # zero on non-edges
    rank, R, piv_cols = rank_over_Q(M)
    assert rank == 7, rank
    assert len(piv_cols) == 7
    # exact integer factorization M = U V^T  (U: 27x7, V: 27x7)
    U = [[M[i][c] for c in piv_cols] for i in range(n)]
    UT = transpose(U)  # 7x27
    rU, RU, rows_idx = rank_over_Q(UT)
    assert rU == 7 and len(rows_idx) == 7
    U_sel = [[Fraction(U[i][j]) for j in range(7)] for i in rows_idx]
    V = [[Fraction(0)] * 7 for _ in range(n)]
    for col in range(n):
        bvec = [Fraction(M[i][col]) for i in rows_idx]
        sol = solve_square_fraction(U_sel, bvec)
        for k in range(7):
            V[col][k] = sol[k]
    # verify U V^T == M exactly
    for i in range(n):
        for j in range(n):
            lhs = sum(Fraction(U[i][k]) * V[j][k] for k in range(7))
            assert lhs == M[i][j]
    U_int = [[int(v) if Fraction(v).denominator == 1 else str(v) for v in row] for row in U]
    V_int = [[int(v) if Fraction(v).denominator == 1 else str(v) for v in row] for row in V]
    all_integer = all(isinstance(v, int) for row in U_int + V_int for v in row)

    # ---- exact theta(G27) = 9: rational primal + rational dual ----
    F = Fraction
    X = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            X[i][j] = F(1 if i == j else 0) / 54 + F(1, 54) - F(Amat[i][j], 54)
    # equivalently (1/54)(I + J - A)
    assert trace(X) == 1
    for i in range(n):
        assert X[i][i] != 0
        for j in range(n):
            if i != j and Amat[i][j] == 1:
                assert X[i][j] == 0
    assert total_sum(X) == 9
    psdX, infoX = is_psd_exact(X)
    assert psdX, infoX
    # dual Z = 9I + (9/5)A - J
    Z = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            Z[i][j] = (F(9) if i == j else F(0)) + F(9, 5) * Amat[i][j] - F(1)
    assert is_psd_exact(Z)[0]
    # explicit eigenvalues: k=0: 0 ; s=-5 eigenspace (dim 6): 0 ; r=1 eigenspace (dim 20): 54/5
    assert 9 + F(9, 5) * 10 - 27 == 0
    assert 9 + F(9, 5) * (-5) == 0
    assert 9 + F(9, 5) * 1 == F(54, 5)

    # ---- alpha(G27)=6 exact (branch and bound) ----
    bb = max_independent_exact_bnb(adj, node_cap=10_000_000)
    assert bb["value"] == 6 and is_independent(adj, bb["witness"])

    res = {
        "definition": "G27 = intersection graph of the 27 lines on a smooth cubic surface = SRG(27,10,1,5) = complement of Schlafli. Same vertex/edge definition as scripts/calibration_suite.py:build_g27.",
        "srg_verified_exact": True,
        "A2_identity": "A^2 = 5 I - 4 A + 5 J",
        "spectrum": {"10": 1, "1": 20, "-5": 6},
        "haemers_fitting_matrix": {
            "M": "I - A (integer, 27x27)",
            "diagonal_nonzero": True,
            "zero_on_non_edges": True,
            "rank_over_Q": rank,
            "pivot_columns": piv_cols,
            "pivot_rows_of_U": rows_idx,
            "factorization_UVT_verified_exact": True,
            "U_is_integer": all(isinstance(v, int) for row in U_int for v in row),
            "V_is_integer": all(isinstance(v, int) for row in V_int for v in row),
            "U": U_int,
            "V": V_int,
            "consequence": "alpha(G27^n) <= rank(M^{tensor n}) = 7^n, so Theta(G27) <= 7",
        },
        "theta_exact": {
            "value": 9,
            "primal_X": "X = (1/54)(I + J - A), diag=1/27, edges=0, nonedges=1/54, trace=1, <J,X>=9",
            "primal_psd_exact": psdX,
            "dual_Z": "Z = 9 I + (9/5) A - J, eigenvalues 0 (mult 7), 54/5 (mult 20), PSD",
            "dual_psd_exact": True,
            "eigenvalues_Z": {"0": 7, "54/5": 20},
        },
        "alpha": {"value": bb["value"], "witness": bb["witness"], "bnb_nodes": bb["nodes"]},
        "calibration_gate": {
            "hard_validity": "F(G27) >= alpha(G27) = 6 (and >= Theta(G27)? Theta(G27) in [6,7], exact value unknown)",
            "quality_gate": "F(G27) <= 7",
            "why": "The fractional-Haemers spectral point attains 7 on G27 (exact rank-7 fitting matrix), while vartheta(G27)=9. A candidate giving >7 on G27 is dominated on this positive control; a candidate giving <6 violates the soundness lower bound alpha(G27)=6.",
        },
    }
    return res, adj


# ============================================================================
# 3. C7: exact theta algebraic number + SDP certificates; alpha values
# ============================================================================
def prove_theta_bracket(digits=50):
    """Independent rational bisection of p(t)=t^3+7t^2-49t+49 on [3,4]."""
    def p(t):
        return t ** 3 + 7 * t ** 2 - 49 * t + 49

    def dp(t):
        return 3 * t ** 2 + 14 * t - 49

    a, b = Fraction(3), Fraction(4)
    assert p(a) < 0 < p(b)
    # p' is increasing on [3,4] (p''=6t+14>0) and p'(3)=20>0 => p strictly increasing
    assert dp(a) > 0 and dp(b) > 0
    target = Fraction(1, 10 ** digits)
    while b - a > target:
        m = (a + b) / 2
        if p(m) == 0:
            a = b = m
            break
        if p(m) < 0:
            a = m
        else:
            b = m
    assert p(a) <= 0 <= p(b)
    return a, b


def section_c7():
    S = QCOS7
    c = qc(0, 1, 0)
    one = qc(1, 0, 0)
    zero = qc(0, 0, 0)
    A = cycle_adj(7)
    Amat = adj_to_matrix(A)

    theta = qc(0, 7, 0) / (qc(1, 1, 0))
    # verify theta satisfies p(t)=t^3+7t^2-49t+49=0 exactly
    poly_val = theta ** 3 + 7 * theta ** 2 - 49 * theta + 49
    assert poly_val == zero
    # independent rational root bracket
    tlo, thi = prove_theta_bracket(50)
    alo, ahi = S.rational_bracket(theta.c, digits=55)
    # theta's field bracket lies inside (3,4) and overlaps the p-root bracket
    assert alo > 3 and ahi < 4
    assert max(tlo, alo) <= min(thi, ahi)
    # uniqueness of p root in [3,4] => theta equals that root
    theta_bar = qc(7, 0, 0) / theta  # 7/theta = (1+c)/c = 1 + 1/c
    assert theta * theta_bar == qc(7, 0, 0)
    assert theta_bar == one + one / c
    blo, bhi = S.rational_bracket(theta_bar.c, digits=55)

    # ---- exact primal certificate X7 in Q(c) ----
    a = qc(Fraction(1, 7), 0, 0)
    cos2 = 2 * c ** 2 - one
    cos4 = 2 * cos2 ** 2 - one
    cos6 = -c
    cos8 = -c
    cos12 = cos2
    # sanity of exact trigonometric identities (verify polynomial values)
    # 2x2 system: b2*cos4 + b3*cos6 = -1/14 ; b2*cos8 + b3*cos12 = -1/14
    rhs = -qc(Fraction(1, 14), 0, 0)
    A2x2 = [[cos4, cos6], [cos8, cos12]]
    b2, b3 = solve_square_field(A2x2, [rhs, rhs])
    # adjacency matrices of distance 2 and distance 3 on C7
    A2 = [[zero for _ in range(7)] for _ in range(7)]
    A3 = [[zero for _ in range(7)] for _ in range(7)]
    for i in range(7):
        for j in range(7):
            if i != j:
                d = min((i - j) % 7, (j - i) % 7)
                if d == 2:
                    A2[i][j] = one
                elif d == 3:
                    A3[i][j] = one
    X = [[a * (one if i == j else zero) + b2 * A2[i][j] + b3 * A3[i][j] for j in range(7)]
         for i in range(7)]
    assert X == transpose(X)
    assert trace(X) == one
    for (i, j) in edge_list(A):
        assert X[i][j] == zero
    assert total_sum(X) == theta
    psdX, infoX = is_psd_exact(X)
    assert psdX, infoX
    # explicit circulant eigenvalues: k=0 is theta/7, k=1,2 are 0, k=3 is positive
    lam0 = a + 2 * b2 + 2 * b3
    assert lam0 == theta / qc(7, 0, 0)
    lam1 = a + 2 * b2 * cos4 + 2 * b3 * cos6
    lam2 = a + 2 * b2 * cos8 + 2 * b3 * cos12
    lam3 = a + 2 * b2 * cos2 + 2 * b3 * cos4
    assert lam1 == zero and lam2 == zero
    assert sgn(lam3) > 0

    # ---- exact dual certificate Z7 = theta I + y A - J, y=7/(2(1+c)) ----
    y = qc(7, 0, 0) / (2 * (one + c))
    Z = [[theta * (one if i == j else zero) + y * (one if j in A[i] else zero) - one
          for j in range(7)] for i in range(7)]
    assert Z == transpose(Z)
    psdZ, infoZ = is_psd_exact(Z)
    assert psdZ, infoZ
    # explicit eigenvalues: k=0 and k=3 vanish; k=1,2 positive
    z0 = theta + 2 * y - qc(7, 0, 0)
    z1 = theta + 2 * y * cos2
    z2 = theta + 2 * y * cos4
    z3 = theta + 2 * y * cos6
    assert z0 == zero and z3 == zero
    assert sgn(z1) > 0 and sgn(z2) > 0
    # complementary slackness trace(X Z)=0
    cs = trace(matmul(X, Z))
    assert cs == zero

    # ---- alpha(C7)=3: all 35 four-subsets checked ----
    n4_total = 0
    n4_independent = 0
    for comb in combinations(range(7), 4):
        n4_total += 1
        if is_independent(A, comb):
            n4_independent += 1
    assert n4_total == 35 and n4_independent == 0
    a7, w7 = alpha_by_exhaustion(A)
    assert a7 == 3 and w7 == [0, 2, 4]

    # ---- alpha(C7^2)=10: exact branch-and-bound certificate + witness ----
    A7sq = strong_power_adj(A, 2)
    bb7sq = max_independent_exact_bnb(A7sq, node_cap=10_000_000)
    assert bb7sq["value"] == 10 and is_independent(A7sq, bb7sq["witness"])
    wit_coords = [[v // 7, v % 7] for v in bb7sq["witness"]]
    # exact cross-check: every pair has some coordinate difference >= 2 mod 7
    for p, q in combinations(wit_coords, 2):
        diffs = [min((a - b) % 7, (b - a) % 7) for a, b in zip(p, q)]
        assert any(d >= 2 for d in diffs)

    # ---- numeric SDP cross-check (labelled numerical) ----
    num7 = numeric_theta_pair(A)
    num5 = numeric_theta_pair(cycle_adj(5))
    _, g27adj = build_g27()
    num27 = numeric_theta_pair(g27adj)

    res = {
        "theta_exact": {
            "formula": "7*cos(pi/7)/(1+cos(pi/7))",
            "minimal_polynomial": "t^3 + 7 t^2 - 49 t + 49 = 0, root in (3,4)",
            "field": "Q(c), c=cos(pi/7), c^3 - (1/2)c^2 - (1/2)c + 1/8 = 0, c in (0.9,0.91)",
            "rational_bracket_from_p": [str(tlo), str(thi)],
            "rational_bracket_from_field": [str(alo), str(ahi)],
            "decimal_40": theta.decimal(40),
            "theta_bar_7_over_theta_decimal_40": theta_bar.decimal(40),
            "theta_bar_bracket": [str(blo), str(bhi)],
            "primal_X": {
                "a": el_coeffs(a), "b2_coeffs": [str(v) for v in b2.c], "b3_coeffs": [str(v) for v in b3.c],
                "b2_decimal_30": b2.decimal(30), "b3_decimal_30": b3.decimal(30),
                "description": "X = a I + b2 A^(2) + b3 A^(3), a=1/7, entries zero on edges",
                "trace": el_coeffs(trace(X)),
                "total_sum": el_coeffs(total_sum(X)),
                "psd_exact": psdX,
                "psd_info": {"pivots": infoX["pivots"]},
                "circulant_eigenvalues": {
                    "k0_theta_over_7": el_coeffs(lam0), "k1_k6": el_coeffs(lam1),
                    "k2_k5": el_coeffs(lam2), "k3_k4": el_coeffs(lam3),
                    "k3_decimal_30": lam3.decimal(30),
                },
            },
            "dual_Z": {
                "description": "Z = theta I + y A - J, y=7/(2(1+c))",
                "y_coeffs": [str(v) for v in y.c], "y_decimal_30": y.decimal(30),
                "psd_exact": psdZ,
                "psd_info": {"pivots": infoZ["pivots"]},
                "circulant_eigenvalues": {
                    "k0": el_coeffs(z0), "k3_k4": el_coeffs(z3),
                    "k1_k6_coeffs": [str(v) for v in z1.c], "k1_k6_decimal_30": z1.decimal(30),
                    "k2_k5_coeffs": [str(v) for v in z2.c], "k2_k5_decimal_30": z2.decimal(30),
                },
                "complementary_slackness_trace_XZ": el_coeffs(cs),
            },
            "numeric_sdp_crosscheck": {
                "C5": num5, "C7": num7, "G27": num27,
                "note": "CLARABEL and SCS only cross-check the exact values; exact assertions above are rational/algebraic.",
            },
        },
        "alpha": {
            "n1": {"value": 3, "witness": w7, "no_4set_certificate": {
                "subsets_checked": n4_total, "independent_4sets_found": n4_independent}},
            "n2": {"value": 10, "witness_flat": bb7sq["witness"], "witness_coords": wit_coords,
                   "bnb_nodes": bb7sq["nodes"],
                   "certificate": "exact integer branch-and-bound with greedy-colouring bound; exhaustive no 11-independent set"},
            "n3": {"value": 33, "certificate": "prior pure-kernel Lean 4 certificate (ShannonC7/); not recomputed here"},
            "finite_level_record_table": {
                "n1": {"alpha_or_lower": 3, "theta_pow": float(theta), "status": "exact alpha"},
                "n2": {"alpha_or_lower": 10, "theta_pow": float(theta) ** 2, "status": "exact alpha"},
                "n3": {"alpha_or_lower": 33, "theta_pow": float(theta) ** 3, "status": "exact alpha (Lean)"},
                "n4": {"alpha_or_lower": 108, "alpha_upper_recorded": 114, "theta_pow": float(theta) ** 4,
                       "status": "Lean interval [108,114]; Tier-II [108,112] (OPEN_PROBLEMS.md:62)"},
                "n5": {"alpha_or_lower": 367, "theta_pow": float(theta) ** 5, "status": "certified lower witness (not known exact)"},
                "n6": {"alpha_or_lower": 1120, "theta_pow": float(theta) ** 6, "status": "record witness/Lean certificate"},
                "n7": {"alpha_or_lower": 3686, "theta_pow": float(theta) ** 7, "status": "verified record witness (WORKING_STATE)"},
                "n8": {"alpha_or_lower": 12143, "theta_pow": float(theta) ** 8, "status": "Lean/record witness"},
                "n10": {"alpha_or_lower": 134753, "theta_pow": float(theta) ** 10, "status": "Lean certificate"},
                "certified_Theta_lower": 3.2588407547461085,
                "note": "theta^n is an upper bound on alpha(C7^n); finite-level values below theta^n are laboratory data, not all-n bounds.",
            },
        },
        "theta_product_C7_Cbar7": {"value": "7", "exact_identity_verified": True},
    }
    return res, A, theta, theta_bar, (alo, ahi), (blo, bhi)


# ============================================================================
# 4. W32.3 window and sign-triple arithmetic
# ============================================================================
def section_w32(theta, theta_bar, theta_bracket, theta_bar_bracket):
    tlo, thi = theta_bracket
    blo, bhi = theta_bar_bracket
    s5lo, s5hi = sqrt_interval(5, 55)
    # 7/theta < sqrt5, exactly via rational brackets
    assert bhi < s5lo, (bhi, s5lo)
    # sqrt5 < 7/3
    assert s5hi < Fraction(7, 3)
    # theta_bar < sqrt5 < 3 < theta
    assert bhi < s5lo and s5hi < 3 and 3 < tlo
    # audited lower corridor
    theta_lo_cert = Fraction("3.2588407547461085")
    y_min_at_lower = Fraction(7, 1) / theta_lo_cert
    assert y_min_at_lower < s5lo, (y_min_at_lower, s5lo)
    # 12/5 window refinement number
    x_star = Fraction("3.265544")
    bound = Fraction(7, 1) / x_star
    # required: if x < x_star then g(12/5) >= y > 7/x > 7/x_star = bound
    # and spectral_synth quotes > 2.143594; check bound > 2.143594? and equals approx
    # check rational order 7/3 < 12/5 < 5/2 < 3 < 7/2
    order = [Fraction(7, 3), Fraction(12, 5), Fraction(5, 2), Fraction(3), Fraction(7, 2)]
    assert all(order[i] < order[i + 1] for i in range(len(order) - 1))
    res = {
        "theta_C7_bracket": [str(tlo), str(thi)],
        "theta_C7_decimal_35": theta.decimal(35),
        "theta_C7bar_bracket": [str(blo), str(bhi)],
        "theta_C7bar_decimal_35": theta_bar.decimal(35),
        "sqrt5_bracket": [str(s5lo), str(s5hi)],
        "7_over_theta_less_than_sqrt5": True,
        "window_G1_tight": {
            "description": "for a spectral point f with c=f(C5)=sqrt5 and x=f(C7)<theta, y=f(C7bar) must satisfy y in (7/x, sqrt5]",
            "lower_endpoint_at_theta": el_coeffs(theta_bar),
            "window_nonempty": True,
            "checked": "7/theta < sqrt5 exactly (rational brackets); and for x >= Theta_lo=3.2588407547461085, 7/x <= 7/Theta_lo < sqrt5",
            "y_min_at_Theta_lo": str(y_min_at_lower),
            "y_min_at_Theta_lo_decimal": float(y_min_at_lower),
            "upper_end": "sqrt5 = min(c,7/3) since sqrt5 < 7/3",
        },
        "sign_triple_G1_tight": {
            "definition": "Delta(r)=g_f(r)-g_vartheta(r), g_vartheta(7/3)=7/theta, g_vartheta(5/2)=sqrt5, g_vartheta(3)=3, g_vartheta(7/2)=theta",
            "forced_signs": {
                "Delta(7/3)": "> 0  (y > 7/x > 7/theta)",
                "Delta(5/2)": "= 0  (c = sqrt5)",
                "Delta(3)": "= 0  (g_f(3)=3)",
                "Delta(7/2)": "< 0  (x < theta)",
            },
            "rational_monotonicity_order": ["7/3", "12/5", "5/2", "3", "7/2"],
            "12_over_5_bound": {
                "if_x_lt": str(x_star),
                "then_g12_5_gt": str(bound),
                "decimal": float(bound),
                "quoted_reference": 2.143594,
                "derivation": "g_f(12/5) >= g_f(7/3) = y > 7/x > 7/(3.265544)",
            },
            "reference_values_decimal": {
                "g_vartheta(7/3)": float(theta_bar),
                "g_vartheta(12/5)": None,
                "g_vartheta(5/2)": float(s5lo + s5hi) / 2,
                "g_vartheta(3)": 3.0,
                "g_vartheta(7/2)": float(theta),
            },
        },
        "other_necessary_constraints": {
            "xy_ge_7": "f(C7)*f(C7bar) >= 7 (C7 boxtimes C7bar contains K7)",
            "y_le_min_c_7over3": "f(C7bar) <= min(f(C5), 7/3)",
            "c_range": "sqrt5 <= f(C5) <= 5/2",
            "x_range": "3.2588407547461085 <= x <= 7/2 (upper from fractional clique cover)",
            "G1": "f(C5) >= sqrt5 (no over-kill of C5)",
        },
    }
    return res


# ============================================================================
# main
# ============================================================================
def write_certificates_md(out):
    lines = []
    lines.append("# w5_calibration — exact certificate summary\n")
    lines.append("All exact identities below are verified by `scripts/exact_calibration.py` using only\n"
                 "`fractions.Fraction` arithmetic in the stated number fields. Numerical SDP/MILP values\n"
                 "are labelled separately.\n")
    lines.append("\n## C5\n")
    lines.append("- theta(C5) = sqrt(5) ≈ " + out["C5"]["theta_exact"]["theta_value_decimal_30"] + "\n")
    lines.append("- Primal X* = (1/5)I + ((sqrt5-1)/10)A'(distance 2); trace=1, zero on edges, <J,X*>=sqrt5; "
                 "exact PSD verified (LDL pivots, circulant eigenvalues: sqrt5/5, 0, (5-sqrt5)/10).\n")
    lines.append("- Dual Z* = sqrt5 I + ((5-sqrt5)/2)A - J = (5/2)(sqrt5-1)P where P_ij=(2/5)cos(2pi(i-j)/5); "
                 "P^2=P exact, lambda=(5/2)(sqrt5-1)>0. Exact PSD verified.\n")
    lines.append("- Orthonormal representation: u_i=(a,b cos(2pi i/5), b sin(2pi i/5)) with a^2=1/sqrt5, "
                 "b^2=1-1/sqrt5; non-adjacent inner products = 0 exactly; handle sum = sqrt5; Gram eigenvalues "
                 "(sqrt5, (5-sqrt5)/2, (5-sqrt5)/2).\n")
    a = out["C5"]["alpha"]
    lines.append(f"- alpha(C5)={a['n1']['value']} (exhaustive), alpha(C5^2)={a['n2']['value']} "
                 f"(witness + theta^2), alpha(C5^3)={a['n3']['value']} (exact integer slice DP over all "
                 "1411 independent sets of C5^2 + independent HiGHS MILP cross-check + witness), "
                 f"alpha(C5^4)={a['n4']['value']} (keyed-flat 25-code + theta^4).\n")
    lines.append("\n## G27\n")
    g = out["G27"]
    lines.append("- G27 = SRG(27,10,1,5) = complement of Schlafli, verified exactly by A^2=5I-4A+5J; spectrum "
                 "{10^1, 1^20, (-5)^6}.\n")
    h = g["haemers_fitting_matrix"]
    lines.append(f"- Haemers fitting matrix M=I-A is integer, nonzero diagonal, zero on non-edges, with exact "
                 f"rational rank {h['rank_over_Q']} and explicit exact factorization M=U V^T over Q "
                 "(U integer 27x7, V rational 27x7). Hence alpha(G27^n) <= 7^n and Theta(G27) <= 7.\n")
    lines.append("- theta(G27)=9 exactly: primal X=(1/54)(I+J-A) rational PSD with <J,X>=9; dual "
                 "Z=9I+(9/5)A-J has eigenvalues 0 (mult 7) and 54/5 (mult 20), PSD.\n")
    lines.append(f"- alpha(G27)={g['alpha']['value']} (exact branch-and-bound, {g['alpha']['bnb_nodes']} nodes). "
                 "Calibration gate: 6 <= F(G27) <= 7; >7 is dominated by fractional Haemers, <6 violates soundness.\n")
    lines.append("\n## C7\n")
    c7 = out["C7"]["theta_exact"]
    lines.append("- theta(C7)=7cos(pi/7)/(1+cos(pi/7)) lies in Q(c), c=cos(pi/7); exact minimal polynomial "
                 "t^3+7t^2-49t+49=0, root in (3,4); rational brackets: " + str(c7["rational_bracket_from_p"]) + ".\n")
    lines.append("- Decimal theta: " + c7["decimal_40"] + "\n")
    lines.append("- Primal X = (1/7)I + b2 A^(2) + b3 A^(3) in Q(c), exact trace=1, zero on edges, <J,X>=theta, "
                 "PSD verified (eigenvalues theta/7, 0, 0, positive).\n")
    lines.append("- Dual Z = theta I + y A - J in Q(c), y=7/(2(1+c)), PSD verified (eigenvalues 0 at k=0,3 and "
                 "positive at k=1,2); trace(XZ)=0 exact.\n")
    al = out["C7"]["alpha"]
    lines.append("- alpha(C7)=3 (all 35 four-subsets contain an edge); alpha(C7^2)=10 (exact branch-and-bound, "
                 f"{al['n2']['bnb_nodes']} nodes, 0-conflict witness); alpha(C7^3)=33 (prior Lean certificate).\n")
    w = out["W32_3"]
    lines.append("\n## W32.3 window\n")
    lines.append("- theta(C7bar)=7/theta(C7)=1+1/c; decimal " + w["theta_C7bar_decimal_35"] + "\n")
    lines.append("- 7/theta(C7) < sqrt5 verified with rational brackets; 7/Theta_lo = "
                 + w["window_G1_tight"]["y_min_at_Theta_lo"] + " ≈ "
                 + str(w["window_G1_tight"]["y_min_at_Theta_lo_decimal"]) + " < sqrt5.\n")
    st = w["sign_triple_G1_tight"]
    lines.append("- G1-tight sign triple: Delta(7/3)>0, Delta(5/2)=0, Delta(3)=0, Delta(7/2)<0; "
                 "if x<3.265544 then g(12/5)>7/3.265544=" + st["12_over_5_bound"]["then_g12_5_gt"]
                 + " ≈ " + str(round(st["12_over_5_bound"]["decimal"], 9)) + ".\n")
    lines.append("\n## Numeric cross-check (not used for exact assertions)\n")
    nc = c7["numeric_sdp_crosscheck"]
    for name in ("C5", "C7", "G27"):
        lines.append(f"- {name}: CLARABEL={nc[name]['CLARABEL']}, SCS={nc[name]['SCS']}\n")
    return "".join(lines)


def main():
    t_start = time.time()
    global OUT
    OUT = {"meta": {"script": "exact_calibration.py", "python": sys.version.split()[0],
                    "method": "exact Fraction arithmetic in Q(sqrt5) and Q(cos(pi/7)); numeric SDP/MILP labelled"}}
    res5, A5 = section_c5()
    OUT["C5"] = res5
    res27, A27 = section_g27()
    OUT["G27"] = res27
    res7, A7, theta, theta_bar, tb, tbb = section_c7()
    OUT["C7"] = res7
    OUT["W32_3"] = section_w32(theta, theta_bar, tb, tbb)
    OUT["meta"]["elapsed_seconds"] = round(time.time() - t_start, 3)

    os.makedirs(OUT_ROOT, exist_ok=True)
    with open(os.path.join(OUT_ROOT, "exact_calibration.json"), "w") as fh:
        json.dump(OUT, fh, indent=2)
    with open(os.path.join(OUT_ROOT, "certificates.md"), "w") as fh:
        fh.write(write_certificates_md(OUT))

    print("=" * 78)
    print("w5 exact calibration PASS")
    print("=" * 78)
    print("C5  theta =", res5["theta_exact"]["theta_value_decimal_30"], "(sqrt5); primal/dual PSD exact, orthonormal rep exact")
    print("C5  alpha: n=1 ->", res5["alpha"]["n1"]["value"], " n=2 ->", res5["alpha"]["n2"]["value"],
          " n=3 ->", res5["alpha"]["n3"]["value"], " n=4 ->", res5["alpha"]["n4"]["value"])
    print("G27 SRG exact; Haemers M=I-A rank over Q =", res27["haemers_fitting_matrix"]["rank_over_Q"],
          "; theta=9 exact; alpha=", res27["alpha"]["value"])
    print("C7  theta =", res7["theta_exact"]["decimal_40"])
    print("C7  theta_bar =", res7["theta_exact"]["theta_bar_7_over_theta_decimal_40"])
    print("C7  alpha: n=1 -> 3, n=2 -> 10 (bnb nodes", res7["alpha"]["n2"]["bnb_nodes"], "), n=3 -> 33 (cited Lean)")
    print("W32: 7/theta < sqrt5:", OUT["W32_3"]["7_over_theta_less_than_sqrt5"],
          "; window nonempty:", OUT["W32_3"]["window_G1_tight"]["window_nonempty"])
    print("numeric SDP cross-check:")
    for name in ("C5", "C7", "G27"):
        nc = res7["theta_exact"]["numeric_sdp_crosscheck"][name]
        print("   ", name, "CLARABEL", nc["CLARABEL"], "SCS", nc["SCS"])
    print("elapsed", OUT["meta"]["elapsed_seconds"], "s")
    print("wrote", os.path.join(OUT_ROOT, "exact_calibration.json"))
    print("wrote", os.path.join(OUT_ROOT, "certificates.md"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
