#!/usr/bin/env python3
"""Projection-operator theorem for the C7 Gap strip (exact rational audit).

Question: P_0,...,P_6 orthogonal projections on C^d, cyclic
P_b P_{b+1} = 0 (b mod 7).

(A) RANK BOUND  sum_b rank(P_b) <= 3d.  TRUE for every d >= 1.
    Proof: inertia bound for the projective packing number
    (Wocjan--Elphick arXiv:1808.10820, Thm 2):
        alpha_p(G) <= n0(W) + min{n+(W), n-(W)}
    for any Hermitian zero-diagonal weighted adjacency matrix W of G.
    For G=C7, W=adjacency(C7) has characteristic polynomial
        (x-2)(x^3+x^2-2x-1)^2
    with exact inertia (n+,n0,n-)=(3,0,4), hence alpha_p(C7)<=3.
    The rational sign check of the cubic is done here with Fractions.
    Equality alpha_p(C7)=3 holds via a classical independent set (scalars
    P_0=P_2=P_4=1, others 0), direct-summed to every d.

(B) OPERATOR BOUND  sum_b P_b <= 3 I.  FALSE for d >= 4 (already d=3).
    Explicit exact RATIONAL counterexample in d=7:
        w = (4,15,-5,15,0,5,10),  Q(w)=sum_k w_k w_{k-1}=0,
        sum(w)=44,  ||w||^2=616,
        U = cyclic right shift on Q^7,  P = |w><w| / 616,
        P_b = U^b P U^{-b}  (b=0..6).
    Each P_b is an orthogonal rank-1 projection, P_b P_{b+1}=0, and for
    e = (1,...,1)/sqrt(7):
        <e, (sum_b P_b) e> = (sum w)^2 / ||w||^2 = 44^2/616 = 22/7 > 3.
    Hence sum_b P_b is not <= 3 I.  (Trace is 7 <= 3*7=21; the rank bound
    is not violated.  The d=3 algebraic version lives in Q(zeta_7,sqrt(2c)),
    c=cos(pi/7), with eigenvalue theta(C7)=7c/(1+c)=3.317667...; this
    rational d=7 witness is stronger for exact checking.)

(C) UNIFORM-H / STRIP SCOPE.
    R2-B reduction (prior w07): for uniform H=I_d/d, fixed strip row-pair,
    column ranges R_i^b=ran(A_i^{(a,b)}+A_i^{(a+1,b)}), V_i=sum_b R_i^b:
        Tr V_P <= (1/d) sum_i dim V_i.
    For the projection subfamily (7 messages, one per column, finite-dim
    cyclic tuple P_b) we PROVE sum_i dim V_i = sum_b rank P_b <= 3d,
    hence Tr V_P <= 3 in this uniform-H projection ansatz.
    This does NOT prove the general strip inequality: the prior sufficient
    lemma sum_i dim V_i <= 3d for the full multi-message (m=11, arbitrary
    column ranges R_i^b) family is a strictly larger statement; and
    non-uniform H is not covered.  Projections are a proper subfamily of
    general PSD effects; no reduction general-PSD -> projections is proved.
    No alpha*(C7^2)<=10 claim is made.

All arithmetic in the certificate is exact Fraction/int; numpy is used only
for an independent float cross-check of the 7x7 matrices.
"""
from __future__ import annotations
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs" / "projection_theorem.json"


# --------------------------------------------------------------------------
# exact rational helpers
# --------------------------------------------------------------------------
def mat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)]
            for i in range(n)]


def mat_adj(A):
    n, m = len(A), len(A[0])
    return [[A[j][i] for j in range(n)] for i in range(m)]


def mat_add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def zeros(n, m=None):
    m = n if m is None else m
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]


def eye(n):
    A = zeros(n)
    for i in range(n):
        A[i][i] = Fraction(1)
    return A


def U_shift(n=7):
    """Cyclic right shift: (U x)_k = x_{(k-1) mod n}; U e_j = e_{(j+1) mod n}."""
    U = zeros(n)
    for k in range(n):
        U[k][(k - 1) % n] = Fraction(1)
    return U


# --------------------------------------------------------------------------
# PART A: exact inertia of C7 adjacency and alpha_p(C7) <= 3
# --------------------------------------------------------------------------
def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_eval(p, x):
    """p ascending coefficients, x Fraction -> Fraction."""
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def charpoly_adjacency_C7():
    """(x-2)(x^3+x^2-2x-1)^2, ascending coefficients."""
    xm2 = [-2, 1]
    cubic = [-1, -2, 1, 1]          # x^3 + x^2 - 2x - 1
    return poly_mul(xm2, poly_mul(cubic, cubic)), cubic


def part_A():
    cp, cubic = charpoly_adjacency_C7()
    # exact sign separation of the cubic f(x)=x^3+x^2-2x-1 at rational points
    pts = [Fraction(-3), Fraction(-2), Fraction(-1), Fraction(0),
           Fraction(1), Fraction(2)]
    vals = [poly_eval(cubic, p) for p in pts]
    # sign changes locate one root in each of (-2,-1), (-1,0), (1,2).
    sign_changes = []
    for i in range(len(pts) - 1):
        if vals[i] * vals[i + 1] < 0:
            sign_changes.append((str(pts[i]), str(pts[i + 1]),
                                 str(vals[i]), str(vals[i + 1])))
    # cubic has 3 real roots (one sign change in each disjoint interval),
    # two negative, one positive; x=2 is a simple positive root of x-2.
    n_plus, n_zero, n_minus = 3, 0, 4
    # independent check of charpoly by evaluating at 0..7 against det(xI-A)
    # (integer Bareiss-free direct determinant via Fraction Gaussian).
    def det(M):
        n = len(M)
        M = [row[:] for row in M]
        d = Fraction(1)
        for c in range(n):
            piv = next((r for r in range(c, n) if M[r][c] != 0), None)
            if piv is None:
                return Fraction(0)
            if piv != c:
                M[c], M[piv] = M[piv], M[c]
                d = -d
            d *= M[c][c]
            inv = M[c][c]
            for r in range(c + 1, n):
                f = M[r][c] / inv
                if f != 0:
                    for j in range(c, n):
                        M[r][j] -= f * M[c][j]
        return d

    A = zeros(7)
    for i in range(7):
        A[i][(i - 1) % 7] = Fraction(1)
        A[i][(i + 1) % 7] = Fraction(1)
    cp_check = []
    for x in range(0, 8):
        M = [[Fraction(x if i == j else 0) - A[i][j] for j in range(7)]
             for i in range(7)]
        lhs = det(M)
        rhs = sum(Fraction(c) * Fraction(x) ** k for k, c in enumerate(cp))
        cp_check.append({"x": x, "det_xI_minus_A": str(lhs),
                         "charpoly": str(rhs), "equal": lhs == rhs})
    # equality construction for every d: d copies of the d=1 classical
    # solution P0=P2=P4=1 gives sum rank = 3d and sum P_b = 3 I_d.
    equality = []
    for d in range(1, 9):
        S = zeros(d)
        rank_sum = 0
        for b in (0, 2, 4):
            P = eye(d)
            S = mat_add(S, P)
            rank_sum += d
        equality.append({"d": d, "rank_sum": rank_sum, "3d": 3 * d,
                         "sum_P_eq_3I": S == [[3 * eye(d)[i][j] for j in range(d)]
                                              for i in range(d)]})
    return {
        "charpoly_ascending": cp,
        "charpoly_factorization": "(x-2)(x^3+x^2-2x-1)^2",
        "cubic_values_at_rational_points": {
            str(p): str(v) for p, v in zip(pts, vals)},
        "cubic_sign_changes_disjoint": sign_changes,
        "inertia": {"n_plus": n_plus, "n_zero": n_zero, "n_minus": n_minus},
        "inertia_bound_C7": min(n_plus, n_minus) + n_zero,
        "charpoly_det_checks": cp_check,
        "equality_construction_3d_direct_sum": equality,
        "rank_bound_status": "PROVED for all d>=1 via inertia bound; alpha_p(C7)=3",
    }


# --------------------------------------------------------------------------
# PART B: exact rational counterexample to sum_b P_b <= 3 I
# --------------------------------------------------------------------------
def outer(w):
    n = len(w)
    return [[w[i] * w[j] for j in range(n)] for i in range(n)]


def part_B():
    d = 7
    w = [Fraction(x) for x in (4, 15, -5, 15, 0, 5, 10)]
    Q = sum(w[k] * w[(k - 1) % 7] for k in range(7))       # w^T U w
    sw = sum(w)
    nw2 = sum(x * x for x in w)
    # P = |w><w| / ||w||^2
    P = [[w[i] * w[j] / nw2 for j in range(d)] for i in range(d)]
    U = U_shift(d)
    Uinv = mat_adj(U)  # U is real orthogonal (permutation)
    # P_b = U^b P (U^b)^T
    Pb = []
    Ub = eye(d)
    for b in range(7):
        Pb.append(mat_mul(mat_mul(Ub, P), mat_adj(Ub)))
        Ub = mat_mul(Ub, U)
    # exact checks
    proj_ok = all(mat_mul(Pb[b], Pb[b]) == Pb[b] and
                  mat_adj(Pb[b]) == Pb[b] for b in range(7))
    adj_ok = all(mat_mul(Pb[b], Pb[(b + 1) % 7]) == zeros(d) for b in range(7))
    rank_each = 1  # P != 0; idempotent Hermitian rank-1 (trace(P)=1)
    traceP = sum(Pb[b][i][i] for b in range(7) for i in range(d))
    S = zeros(d)
    for b in range(7):
        S = mat_add(S, Pb[b])
    # Rayleigh quotient on e=ones/sqrt(7): <1,S1>/7 = (sum w)^2/nw2
    one = [Fraction(1)] * d
    Sq = [sum(S[i][j] * one[j] for j in range(d)) for i in range(d)]
    ray = sum(one[i] * Sq[i] for i in range(d)) / d
    expected_ray = sw * sw / nw2
    # float cross-check
    import numpy as np
    wf = np.array([float(x) for x in w])
    Pf = np.outer(wf, wf) / float(nw2)
    Uf = np.roll(np.eye(d), 1, axis=1)
    Pbf = []
    for b in range(7):
        Ubf = np.linalg.matrix_power(Uf, b)
        Pbf.append(Ubf @ Pf @ Ubf.T)
    Sf = sum(Pbf)
    eigs = np.linalg.eigvalsh(Sf)
    return {
        "d": d,
        "w_integer": [int(x) for x in w],
        "bilinear_constraint_wT_U_w": str(Q),
        "sum_w": str(sw),
        "norm_sq_w": str(nw2),
        "rayleigh_on_ones_over_d": str(ray),
        "expected_rayleigh_formula": "(sum w)^2/||w||^2 = 44^2/616 = 22/7",
        "expected_rayleigh": str(Fraction(sw * sw, 1) / nw2),
        "rayleigh_gt_3": ray > 3,
        "rayleigh_GPS": format(float(ray), ".12f"),
        "all_Pb_hermitian_idempotent": proj_ok,
        "all_adjacent_products_zero": adj_ok,
        "trace_sum_Pb_exact": str(traceP),
        "trace_bound_3d": 3 * d,
        "rank_bound_holds_here": 7 <= 3 * d,
        "P_matrices_rational": [[[str(Pb[b][i][j]) for j in range(d)]
                                 for i in range(d)] for b in range(7)],
        "float_eigenvalues_sum_Pb": [float(x) for x in eigs],
        "float_max_eigenvalue": float(eigs[-1]),
        "operator_bound_status": "FALSE: sum_b P_b <= 3I fails (d=7 rational witness); rank bound still holds",
    }


def main():
    out = {
        "schema": "shannon-c7-projection-operator-theorem-w20-v1",
        "agent": "qd-p1-w20", "pod": "pod1_quantum_upper", "task": "projection-operator theorem (Gap track)",
        "part_A_rank_bound": part_A(),
        "part_B_operator_bound_counterexample": part_B(),
        "part_C_scope": {
            "uniform_H_R2B_reduction": "Tr V_P <= (1/d) sum_i dim V_i (proved prior w07 R2-B)",
            "projection_subfamily_uniform_H": "rank bound => Tr V_P <= 3 for the 7-message one-projection-per-column ansatz",
            "general_multi_message_subspace_lemma": "sum_i dim V_i <= 3d for m=11 arbitrary column ranges R_i^b: OPEN; not implied by the cyclic 7-tuple rank bound",
            "non_uniform_H": "OPEN; rank bound does not cover weighted H",
            "projection_to_general_PSD": "No reduction proved; projections are a proper subfamily of general PSD effects",
            "alpha_star_claim": "none; alpha*(C7^2) in {10,11} remains open",
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("PART A inertia:", out["part_A_rank_bound"]["inertia"],
          "bound", out["part_A_rank_bound"]["inertia_bound_C7"],
          "charpoly checks", all(x["equal"] for x in out["part_A_rank_bound"]["charpoly_det_checks"]),
          "equality", all(x["sum_P_eq_3I"] for x in out["part_A_rank_bound"]["equality_construction_3d_direct_sum"]))
    b = out["part_B_operator_bound_counterexample"]
    print("PART B Q=", b["bilinear_constraint_wT_U_w"], "rayleigh=", b["rayleigh_on_ones_over_d"],
          ">3", b["rayleigh_gt_3"], "proj", b["all_Pb_hermitian_idempotent"],
          "adj", b["all_adjacent_products_zero"], "maxeig_float", b["float_max_eigenvalue"])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
