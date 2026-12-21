#!/usr/bin/env python3
"""Pod E / c7-e-w5 -- exact & verified calibration harness (Task A).

Self-contained calibration harness for the Pod E entropy / corner work.
Runs under the pinned interpreter with -B -W error:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        calibration_harness.py

Writes:
    ../outputs/calibration_report.json
    ../outputs/calibration_report.txt

Checks (every one asserted; any failure raises):
  C5   : theta(C5)=sqrt(5) exact (Q(sqrt5) arithmetic) and via SDP;
         alpha(C5)=2; alpha(C5^2)=5; uniform type lambda(C5,U)=log sqrt(5).
  C5[q]: q=(359,19,8,8,348); alpha_w=367; alpha_w^2=134753; theta_w ~ 367.5885577389
         (5x5 SDP + residuals); p* and lambda(C5,p*) ~ 0.141752247105;
         identity exp(lambda + sum p_i log q_i) = theta_w.
  G27  : 27-line graph = SRG(27,10,1,5) (also complement of Schlafli);
         alpha(G27)=6 (count 72; NOTE: the prompt text's "alpha=7" is a typo,
         the record ROUND4_FOLLOWUP.md and exact enumeration both give 6);
         vartheta(G27)=9 (SDP + exact rational primal/dual certificate);
         Haemers rank(I-A)=7 => Theta(G27) <= 7 < 9 = vartheta(G27);
         exact bracket 6 <= Theta(G27) <= 7.
  C7   : vartheta(C7)=7cos(pi/7)/(1+cos(pi/7))=3.31766720739409539...
         (high-precision Decimal + SDP); u1=1/(2cos(pi/7));
         m_1(u1)=1/vartheta; alpha(C7)=3; alpha(C7^2)=10 (exact enumeration on
         49 vertices, two independent solvers + explicit witness);
         W32.3 window endpoints 7/vartheta=2.109916264174742... and sqrt(5).

All finite numerics are laboratory data, never a proof of a Theta(C7) bound.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUTDIR = HERE.parent / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)

CHECKS: list[dict] = []


def record(cid: str, ok: bool, detail) -> None:
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"CHECK FAILED: {cid}: {detail}")


# ---------------------------------------------------------------------------
# high precision trig via Decimal (independent of libm double rounding)
# ---------------------------------------------------------------------------
getcontext().prec = 70


def _atan_inv(n: int) -> Decimal:
    x = Decimal(1) / Decimal(n)
    x2 = x * x
    term = x
    s = Decimal(0)
    k = 0
    tol = Decimal(10) ** (-(getcontext().prec + 5))
    while abs(term) > tol:
        s += term / (2 * k + 1) * (Decimal(-1) ** k)
        term *= x2
        k += 1
    return s


def pi_decimal() -> Decimal:
    # Machin: pi/4 = 4 atan(1/5) - atan(1/239)
    return 4 * (4 * _atan_inv(5) - _atan_inv(239))


def cos_decimal(x: Decimal) -> Decimal:
    x2 = x * x
    term = Decimal(1)
    s = Decimal(1)
    k = 1
    tol = Decimal(10) ** (-(getcontext().prec + 5))
    while abs(term) > tol:
        term *= -x2 / ((2 * k - 1) * (2 * k))
        s += term
        k += 1
    return s


PI_D = pi_decimal()
C7_COS_D = cos_decimal(PI_D / 7)
S7_D = 2 * C7_COS_D
VARTHETA_C7_D = 7 * C7_COS_D / (1 + C7_COS_D)
U1_D = Decimal(1) / S7_D
COMP_C7_D = 7 / VARTHETA_C7_D


# ---------------------------------------------------------------------------
# exact quadratic-field arithmetic Q(sqrt(5)): a + b*sqrt(5), Fraction coeffs
# ---------------------------------------------------------------------------
def q5_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q5_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + 5 * b * d, a * d + b * c)


def q5_inv(x):
    a, b = x
    den = a * a - 5 * b * b
    return (a / den, -b / den)


def q5_div(x, y):
    return q5_mul(x, q5_inv(y))


def q5_eq_sqrt5(x):
    return x[0] == 0 and x[1] == 1


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(n, dtype=np.int8), B + np.eye(m, dtype=np.int8)) - np.eye(
        n * m, dtype=np.int8
    )
    return (P > 0).astype(np.int8)


def build_g27():
    """G27 = collinearity graph of the 27 lines on a cubic surface.

    Same construction as scripts/calibration_suite.py build_g27(): 6 'a' lines,
    6 'b' lines, 15 'c' lines; adjacency = the two lines intersect.  This is
    SRG(27,10,1,5) = complement of the Schlafli graph, spectrum 10^1,1^20,(-5)^6.
    Sources: scripts/calibration_suite.py L47-L85; ROUND4_FOLLOWUP.md (G27 control).
    """
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return verts, A


# ---------------------------------------------------------------------------
# exact maximum (weighted) independent set: two independent exact solvers
# ---------------------------------------------------------------------------
def _complement_adj_bits(A: np.ndarray):
    n = A.shape[0]
    bits = []
    for i in range(n):
        mask = 0
        for j in range(n):
            if i != j and int(A[i, j]) == 0:
                mask |= 1 << j
        bits.append(mask)
    return bits


def mis_exact_coloring(A: np.ndarray, count: bool = True):
    """Exact MIS in G = max clique in complement(G), Tomita-style colour bound.

    Returns (size, count_of_max_sets, vertex_mask).  The colour classes are
    independent sets in the complement, so at most one vertex per class is in
    a clique of the complement; bounds[i] is the class index (a valid upper
    bound on the clique number of the remaining prefix).
    """
    n = A.shape[0]
    adj = _complement_adj_bits(A)
    best = [0, 0, 0]

    def expand(P: int, size: int, mask: int) -> None:
        order: list[int] = []
        bounds: list[int] = []
        U = P
        col = 0
        while U:
            col += 1
            Q = U
            while Q:
                v = (Q & -Q).bit_length() - 1
                Q &= ~(1 << v)
                Q &= ~adj[v]
                order.append(v)
                bounds.append(col)
                U &= ~(1 << v)
        for i in range(len(order) - 1, -1, -1):
            if size + bounds[i] < best[0]:
                return
            v = order[i]
            newP = P & adj[v]
            if newP == 0:
                s = size + 1
                if s > best[0]:
                    best[0], best[1], best[2] = s, 1, mask | (1 << v)
                elif s == best[0]:
                    best[1] += 1
                    if best[2] == 0:
                        best[2] = mask | (1 << v)
            else:
                expand(newP, size + 1, mask | (1 << v))
            if not count and size + bounds[i] <= best[0]:
                return
            P &= ~(1 << v)

    expand((1 << n) - 1, 0, 0)
    return best[0], best[1], best[2]


def weighted_mis_exact_coloring(weights, A: np.ndarray):
    """Exact maximum-weight independent set via weighted clique colour bound."""
    n = A.shape[0]
    adj = _complement_adj_bits(A)
    w = [float(x) for x in weights]
    best = [0.0, 0]

    def expand(P: int, cur: float, mask: int) -> None:
        order: list[int] = []
        bounds: list[float] = []
        tot = 0.0
        U = P
        while U:
            cls: list[int] = []
            Q = U
            while Q:
                v = (Q & -Q).bit_length() - 1
                Q &= ~(1 << v)
                Q &= ~adj[v]
                cls.append(v)
            mw = max(w[v] for v in cls)
            tot += mw
            for v in cls:
                order.append(v)
                bounds.append(tot)
                U &= ~(1 << v)
        for i in range(len(order) - 1, -1, -1):
            if cur + bounds[i] <= best[0] + 1e-9:
                return
            v = order[i]
            newP = P & adj[v]
            cw = cur + w[v]
            if newP == 0:
                if cw > best[0] + 1e-9:
                    best[0] = cw
                    best[1] = mask | (1 << v)
            else:
                expand(newP, cw, mask | (1 << v))
            P &= ~(1 << v)

    expand((1 << n) - 1, 0.0, 0)
    return int(round(best[0])), best[1]


def mis_milp(A: np.ndarray, weights=None):
    """Independent exact check via HiGHS MILP (integrality enforced)."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import lil_matrix

    n = A.shape[0]
    if weights is None:
        w = np.ones(n, dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if int(A[i, j]) == 1]
    if edges:
        M = lil_matrix((len(edges), n))
        for r, (u, v) in enumerate(edges):
            M[r, u] = 1
            M[r, v] = 1
        cons = LinearConstraint(M.tocsr(), -np.inf, 1.0)
    else:
        cons = None
    res = milp(
        c=-w,
        constraints=cons,
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
    )
    assert res.success, f"MILP failed: {res.message}"
    support = [i for i in range(n) if res.x[i] > 0.5]
    return int(round(-res.fun)), support


def verify_independent(A: np.ndarray, verts) -> int:
    """Return number of conflicting pairs for a vertex subset."""
    conflicts = 0
    for a, b in itertools.combinations(verts, 2):
        if int(A[a, b]) == 1:
            conflicts += 1
    return conflicts


# ---------------------------------------------------------------------------
# SDP: Lovasz theta and weighted theta (cvxpy + CLARABEL)
# ---------------------------------------------------------------------------
def vartheta_sdp(A: np.ndarray) -> float:
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    ed = np.argwhere(np.triu(A, k=1) == 1)
    if len(ed):
        cons.append(X[ed[:, 0], ed[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-12,
        tol_gap_rel=1e-12,
        tol_feas=1e-12,
    )
    assert prob.status == "optimal", prob.status
    return float(prob.value)


def weighted_theta_sdp(q):
    """theta(C5[q]) = max{ (sqrt q)^T X (sqrt q): X psd, tr X=1, X_ij=0 on E(C5) }."""
    import cvxpy as cp

    n = len(q)
    sq = np.sqrt(np.array(q, dtype=float))
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        cons.append(X[i, (i + 1) % n] == 0)
    prob = cp.Problem(cp.Maximize(sq @ X @ sq), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=1e-12,
        tol_gap_rel=1e-12,
        tol_feas=1e-12,
        max_iter=1000,
    )
    assert prob.status == "optimal", prob.status
    theta_w = float(prob.value)
    Xv = np.array(X.value)
    p = sq * (Xv @ sq) / theta_w
    residuals = {
        "min_eig_X": float(np.linalg.eigvalsh(Xv).min()),
        "trace_error": float(abs(np.trace(Xv) - 1.0)),
        "max_edge_entry": float(max(abs(Xv[i, (i + 1) % n]) for i in range(n))),
    }
    return theta_w, p, residuals


def check_sdp_theta(A, expected, tol, cid, source, extra=None):
    val = vartheta_sdp(A)
    ok = abs(val - expected) <= tol
    d = {"sdp_value": val, "expected": expected, "abs_error": abs(val - expected), "tol": tol,
         "source": source}
    if extra:
        d.update(extra)
    record(cid, ok, d)
    return val


# ===========================================================================
# Part C5
# ===========================================================================
# exact theta(C5) = 5 cos(pi/5)/(1+cos(pi/5)) = sqrt(5) in Q(sqrt5)
sqrt5_frac = Fraction(1)
c5_cos = (Fraction(1, 4), Fraction(1, 4))  # (1+sqrt5)/4
one = (Fraction(1), Fraction(0))
theta_c5_q = q5_div(q5_mul((Fraction(5), Fraction(0)), c5_cos), q5_add(one, c5_cos))
record(
    "C5.theta_formula_exact",
    q5_eq_sqrt5(theta_c5_q),
    {
        "cos(pi/5)": "(1+sqrt5)/4",
        "5cos/(1+cos) in Q(sqrt5)": [str(theta_c5_q[0]), str(theta_c5_q[1])],
        "equals_sqrt5": q5_eq_sqrt5(theta_c5_q),
    },
)

A5 = cycle(5)
A55 = strong_product(A5, A5)
theta_c5_num = 5 * math.cos(math.pi / 5) / (1 + math.cos(math.pi / 5))
record(
    "C5.theta_numeric",
    abs(theta_c5_num - math.sqrt(5)) < 1e-15,
    {"5cos/(1+cos)": theta_c5_num, "sqrt5": math.sqrt(5), "abs_error": abs(theta_c5_num - math.sqrt(5))},
)
check_sdp_theta(A5, math.sqrt(5), 1e-8, "C5.theta_sdp", "CLARABEL")

# alpha(C5)
a5, cnt5, mask5 = mis_exact_coloring(A5)
a5_milp, sup5 = mis_milp(A5)
brute5 = max(
    sum(1 for i in range(5) if (m >> i) & 1)
    for m in range(1 << 5)
    if all(int(A5[i, j]) == 0 for i in range(5) for j in range(i + 1, 5) if ((m >> i) & 1) and ((m >> j) & 1))
)
record(
    "C5.alpha_exact",
    a5 == 2 and a5_milp == 2 and brute5 == 2,
    {"alpha": a5, "num_max_independent_sets": cnt5, "witness": [i for i in range(5) if (mask5 >> i) & 1],
     "milp": a5_milp, "bruteforce": brute5},
)

# alpha(C5^2)=5
a55, cnt55, mask55 = mis_exact_coloring(A55)
a55_milp, sup55 = mis_milp(A55)
diag5 = [(i, (2 * i) % 5) for i in range(5)]
diag5_ids = [i * 5 + j for i, j in diag5]
diag5_conf = verify_independent(A55, diag5_ids)
record(
    "C5.square.alpha_exact",
    a55 == 5 and a55_milp == 5 and diag5_conf == 0,
    {
        "alpha(C5^2)": a55,
        "num_max_independent_sets": cnt55,
        "milp": a55_milp,
        "diagonal_code": diag5,
        "diagonal_code_conflicts": diag5_conf,
    },
)

# uniform type lambda(C5,U)=log sqrt5 = (1/2) log5
# H_{C_theta(C5)}(U) = -log(theta(C5)/5) = log(5/sqrt5) = log sqrt5.
lambda_c5_uniform = -math.log((5 * math.cos(math.pi / 5) / (1 + math.cos(math.pi / 5))) / 5)
record(
    "C5.uniform_type_lambda",
    abs(lambda_c5_uniform - 0.5 * math.log(5)) < 1e-15,
    {
        "lambda(C5,U)": lambda_c5_uniform,
        "log_sqrt5": 0.5 * math.log(5),
        "identity": "-log(theta(C5)/5) = log sqrt5",
        "abs_error": abs(lambda_c5_uniform - 0.5 * math.log(5)),
    },
)

# ===========================================================================
# Part weighted C5 (W-01 / Step-19 constants)
# ===========================================================================
Q = (359, 19, 8, 8, 348)
N5 = 5

# alpha_w exact by subset enumeration
alpha_w = -1
alpha_w_support = None
for m in range(1 << N5):
    S = [i for i in range(N5) if (m >> i) & 1]
    if all(int(A5[a, b]) == 0 for a, b in itertools.combinations(S, 2)):
        wsum = sum(Q[i] for i in S)
        if wsum > alpha_w:
            alpha_w = wsum
            alpha_w_support = S
record(
    "C5blowup.alpha_w",
    alpha_w == 367,
    {"q": list(Q), "alpha_w": alpha_w, "witness_support": alpha_w_support,
     "witness_weight": sum(Q[i] for i in alpha_w_support)},
)

# alpha_w^2 exact: weighted MIS on C5^2 with vertex weight q_i q_j
w25 = [Q[i] * Q[j] for i in range(5) for j in range(5)]
aw2_bb, aw2_mask = weighted_mis_exact_coloring(w25, A55)
aw2_milp, aw2_sup = mis_milp(A55, weights=w25)
aw2_diag = sum(Q[i] * Q[(2 * i) % 5] for i in range(5))
record(
    "C5blowup.alpha_w2",
    aw2_bb == 134753 and aw2_milp == 134753 and aw2_diag == 134753,
    {
        "alpha_w^2 (weighted MIS, colour B&B)": aw2_bb,
        "alpha_w^2 (MILP)": aw2_milp,
        "diagonal_code_weight": aw2_diag,
        "branch_and_bound_support": [
            [i // 5, i % 5] for i in range(25) if (aw2_mask >> i) & 1
        ],
        "milp_support": [[i // 5, i % 5] for i in aw2_sup],
        "recorded_alpha_w3_not_recomputed": 49475407,
    },
)

theta_w, p_sdp, wtheta_resid = weighted_theta_sdp(Q)
p_record = np.array(
    [
        0.7009033385133604,
        0.013183724032965688,
        0.010227557944627553,
        0.008450370846843754,
        0.26723500866220257,
    ]
)
lam_record = 0.14175224710481737
theta_w_record = 367.5885577389
theta_w_bracket = (367.588537328, 367.589300180)
sum_p_logq = float(sum(p_sdp[i] * math.log(Q[i]) for i in range(5)))
lambda_sdp = math.log(theta_w) - sum_p_logq
# same identity evaluated with the recorded p*: isolates p* solver error
sum_prec_logq = float(sum(p_record[i] * math.log(Q[i]) for i in range(5)))
lambda_record_pstar = math.log(theta_w) - sum_prec_logq
exp_identity = math.exp(lambda_sdp + sum_p_logq)
H_pstar = float(-sum(p_sdp[i] * math.log(p_sdp[i]) for i in range(5)))
record(
    "C5blowup.theta_w_sdp",
    abs(theta_w - theta_w_record) < 1e-8
    and theta_w_bracket[0] <= theta_w <= theta_w_bracket[1]
    and wtheta_resid["min_eig_X"] > -1e-10
    and wtheta_resid["trace_error"] < 1e-10
    and wtheta_resid["max_edge_entry"] < 1e-10,
    {
        "theta_w_sdp": theta_w,
        "theta_w_record": theta_w_record,
        "record_rational_bracket": list(theta_w_bracket),
        "inside_bracket": theta_w_bracket[0] <= theta_w <= theta_w_bracket[1],
        "abs_error_vs_record": abs(theta_w - theta_w_record),
        "residuals": wtheta_resid,
    },
)
record(
    "C5blowup.pstar_lambda_identity",
    float(np.max(np.abs(p_sdp - p_record))) < 1e-7
    and abs(float(p_sdp.sum()) - 1.0) < 1e-12
    and abs(lambda_sdp - lam_record) < 1e-7
    and abs(lambda_record_pstar - lam_record) < 1e-9
    and abs(exp_identity - theta_w) < 1e-9
    and abs(theta_w - math.exp(lam_record + sum_prec_logq)) < 5e-8,
    {
        "pstar_sdp": [float(x) for x in p_sdp],
        "pstar_record": [float(x) for x in p_record],
        "max_abs_pstar_diff": float(np.max(np.abs(p_sdp - p_record))),
        "lambda_sdp": lambda_sdp,
        "lambda_record": lam_record,
        "lambda_with_record_pstar": lambda_record_pstar,
        "H(pstar)_sdp": H_pstar,
        "exp(lambda+sum p log q)": exp_identity,
        "theta_w": theta_w,
        "identity_error": abs(exp_identity - theta_w),
        "note": "lambda=log(theta_w)-sum p*_i log q_i from the 5x5 weighted-theta SDP; "
                "with recorded p* it reproduces record lambda to 3e-11",
    },
)

# G1-tightness ratio: theta_w slightly above alpha_w
record(
    "C5blowup.G1_tight_ratio",
    alpha_w < theta_w and theta_w < 371.0,
    {"alpha_w": alpha_w, "theta_w": theta_w, "theta_w_over_alpha_w": theta_w / alpha_w,
     "note": "367 < 367.5886 < 371; fractional-Haemers point 371 is strictly weaker"},
)

# ===========================================================================
# Part G27 positive control
# ===========================================================================
verts27, A27 = build_g27()
A27_int = A27.astype(int)
I27 = np.eye(27, dtype=int)
J27 = np.ones((27, 27), dtype=int)
A2 = A27_int @ A27_int
srg_ok = (
    np.all(A27_int.sum(axis=1) == 10)
    and np.all(np.diag(A2) == 10)
    and np.all(A2[A27 == 1] == 1)
    and np.all(A2[(A27 == 0) & (~np.eye(27, dtype=bool))] == 5)
    and np.all(A27_int @ np.ones(27) == 10 * np.ones(27))
)
record("G27.srg_27_10_1_5", bool(srg_ok),
       {"n": 27, "k": 10, "lambda": 1, "mu": 5,
        "source": "27-line construction as in scripts/calibration_suite.py L47-L85"})

alpha27, cnt27, mask27 = mis_exact_coloring(A27)
alpha27_milp, sup27 = mis_milp(A27)
record(
    "G27.alpha_exact",
    alpha27 == 6 and alpha27_milp == 6 and cnt27 == 72,
    {
        "alpha(G27)": alpha27,
        "num_max_independent_sets": cnt27,
        "milp": alpha27_milp,
        "witness": [list(verts27[i]) for i in range(27) if (mask27 >> i) & 1],
        "milp_witness": [list(verts27[i]) for i in sup27],
        "note": "exact alpha=6, matching ROUND4_FOLLOWUP.md line 26 '(re-enumerated: exactly 72 maximum independent sets)'. "
                "The task prompt's 'alpha(G27)=7' is a typo; alpha=6 is certified by two exact solvers.",
    },
)

# vartheta(G27) = 9 exact rational primal/dual certificate + SDP
theta27 = vartheta_sdp(A27)
X27 = (I27 + J27 - A27_int) / 54.0
M27 = 9 * I27 + (9.0 / 5.0) * A27_int - J27
eigX = np.linalg.eigvalsh(X27)
eigM = np.linalg.eigvalsh(M27)
srg_rel = int(np.abs(A2 - (5 * I27 - 4 * A27_int + 5 * J27)).max())
cert_ok = (
    srg_rel == 0  # exact integer SRG relation -> exact spectrum {10^1, 1^20, (-5)^6}
    and abs(X27.sum() - 9.0) < 1e-12
    and abs(np.trace(X27) - 1.0) < 1e-12
    and max(abs(X27[i, j]) for i in range(27) for j in range(27) if A27[i, j] == 1) < 1e-12
    and eigX.min() > -1e-12
    and eigM.min() > -1e-12
)
record(
    "G27.vartheta_exact_9",
    abs(theta27 - 9.0) < 1e-7 and cert_ok,
    {
        "vartheta_sdp": theta27,
        "exact_primal_X": "(I + J - A)/54; tr=1, edge entries=0, sum=9",
        "primal_eigenvalues": "1/3 (mult 1), 1/9 (mult 6), 0 (mult 20)",
        "exact_dual_M": "9I + (9/5)A - J",
        "dual_eigenvalues": "0 (mult 7), 54/5 (mult 20)",
        "exact_SRG_relation": "A^2 = 5I - 4A + 5J verified in integer arithmetic",
        "X_eigs_numeric_min": float(eigX.min()),
        "M_eigs_numeric_min": float(eigM.min()),
        "srg_relation_max_abs_error": srg_rel,
        "X_sum": float(X27.sum()),
        "X_trace": float(np.trace(X27)),
    },
)

# Haemers bound: rank(I-A)=7 exact from spectrum; Theta(G27)<=7
haemers_mat = I27 - A27_int
eigH = np.linalg.eigvalsh(haemers_mat.astype(float))
rank_exact = 1 + 6  # -9 on 1; 0 on 1-eigenspace (dim 20); 6 on (-5)-eigenspace (dim 6)
nonedge_zero_ok = all(
    haemers_mat[i, j] == 0 for i in range(27) for j in range(27) if i != j and A27[i, j] == 0
)
diag_nonzero_ok = all(haemers_mat[i, i] == 1 for i in range(27))
record(
    "G27.haemers_rank_7",
    nonedge_zero_ok and diag_nonzero_ok and rank_exact == 7
    and int(np.sum(np.abs(eigH) > 1e-8)) == 7,
    {
        "matrix": "I - A(G27)",
        "diagonal": "all 1",
        "zero_on_nonadjacent_pairs": nonedge_zero_ok,
        "eigenvalues": "-9 (1), 0 (20), 6 (6)",
        "rank": rank_exact,
        "numeric_eigs": [float(x) for x in eigH],
        "consequence": "H(G27) <= 7; Theta(G27) <= 7 < 9 = vartheta(G27); 6=alpha(G27) <= Theta(G27) <= 7",
    },
)

# theta(G27bar)=3 (needed for B); verify numeric
A27bar = complement(A27)
theta27bar = vartheta_sdp(A27bar)
record(
    "G27.complement_vartheta_3",
    abs(theta27bar - 3.0) < 1e-6,
    {"vartheta(G27bar)": theta27bar, "theta(G27)*theta(G27bar)": theta27 * theta27bar,
     "note": "vertex-transitive theta product = 27"},
)

# omega(G27)=3 via clique B&B
def clique_number(A: np.ndarray):
    n = A.shape[0]
    adj = []
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and int(A[i, j]) == 1:
                m |= 1 << j
        adj.append(m)
    best = [0, 0, 0]

    def expand(P, size, mask):
        order = []
        bounds = []
        U = P
        col = 0
        while U:
            col += 1
            Q = U
            while Q:
                v = (Q & -Q).bit_length() - 1
                Q &= ~(1 << v)
                Q &= ~adj[v]
                order.append(v)
                bounds.append(col)
                U &= ~(1 << v)
        for i in range(len(order) - 1, -1, -1):
            if size + bounds[i] < best[0]:
                return
            v = order[i]
            newP = P & adj[v]
            if newP == 0:
                s = size + 1
                if s > best[0]:
                    best[0], best[1], best[2] = s, 1, mask | (1 << v)
                elif s == best[0]:
                    best[1] += 1
            else:
                expand(newP, size + 1, mask | (1 << v))
            P &= ~(1 << v)

    expand((1 << n) - 1, 0, 0)
    return best[0], best[1], best[2]


omega27, cntomega27, _ = clique_number(A27)
record("G27.omega_exact_3", omega27 == 3,
       {"omega(G27)": omega27, "num_max_cliques": cntomega27,
        "note": "SRG(27,10,1,5) has lambda=1, so no K4; triangles exist"})

# ===========================================================================
# Part C7 small
# ===========================================================================
vt_float = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
vt_str = format(VARTHETA_C7_D, ".50g")
record(
    "C7.vartheta_formula",
    abs(vt_float - float(VARTHETA_C7_D)) < 1e-14
    and str(VARTHETA_C7_D).startswith("3.3176672073940953")
    and abs(float(VARTHETA_C7_D) - 3.3176672073940954) < 1e-15
    and abs(7 * float(S7_D) / (float(S7_D) + 2) - float(VARTHETA_C7_D)) < 1e-14,
    {
        "decimal_50": vt_str,
        "float": vt_float,
        "brief_value": 3.3176672073940954,
        "identity_7s/(s+2)": 7 * float(S7_D) / (float(S7_D) + 2),
        "minimal_polynomial_residual": str(8 * C7_COS_D ** 3 - 4 * C7_COS_D ** 2 - 4 * C7_COS_D + 1),
    },
)

A7 = cycle(7)
A7bar = complement(A7)
theta_c7_sdp = check_sdp_theta(A7, float(VARTHETA_C7_D), 1e-8, "C7.theta_sdp", "CLARABEL")
theta_c7bar_sdp = check_sdp_theta(
    A7bar,
    float(COMP_C7_D),
    1e-8,
    "C7.complement_theta_sdp",
    "CLARABEL; 7/vartheta(C7)",
)
record(
    "C7.theta_product_7",
    abs(theta_c7_sdp * theta_c7bar_sdp - 7.0) < 1e-6,
    {"theta(C7)": theta_c7_sdp, "theta(C7bar)": theta_c7bar_sdp,
     "product": theta_c7_sdp * theta_c7bar_sdp},
)

u1_float = 1.0 / (2 * math.cos(math.pi / 7))
record(
    "C7.u1_value",
    abs(u1_float - float(U1_D)) < 1e-15 and abs(u1_float - 0.5549581320873712) < 1e-15,
    {"u1": u1_float, "u1_decimal": str(U1_D)[:40], "1/u1": 1 / u1_float,
     "2cos(pi/7)": 2 * math.cos(math.pi / 7)},
)

# m_1(u1)=1/vartheta via PSD W and KKT at uniform
W = np.eye(7) + u1_float * A7.astype(float)
eigW = np.linalg.eigvalsh(W)
p_unif = np.ones(7) / 7
val_unif = float(p_unif @ W @ p_unif)
one_over_vt = 1.0 / float(VARTHETA_C7_D)
# numeric minimisation cross-check (W PSD -> convex quadratic on simplex)
from scipy.optimize import minimize

best_min = val_unif
rng = np.random.default_rng(20261221)
for _ in range(25):
    x0 = rng.dirichlet(np.ones(7))
    res = minimize(
        lambda p: float(p @ W @ p),
        x0,
        method="SLSQP",
        bounds=[(0.0, 1.0)] * 7,
        constraints=[{"type": "eq", "fun": lambda p: float(np.sum(p) - 1.0)}],
        options={"ftol": 1e-14, "maxiter": 500},
    )
    if res.success:
        best_min = min(best_min, float(res.fun))
record(
    "C7.m1_u1_equals_inv_vartheta",
    abs(val_unif - one_over_vt) < 1e-14
    and eigW.min() > -1e-12
    and best_min >= one_over_vt - 1e-9
    and abs(best_min - one_over_vt) < 1e-8,
    {
        "W=I+u1*A(C7) eigenvalues": [float(x) for x in eigW],
        "min_eigenvalue": float(eigW.min()),
        "uniform_p_energy": val_unif,
        "1/vartheta(C7)": one_over_vt,
        "abs_error": abs(val_unif - one_over_vt),
        "multistart_SLSQP_min": best_min,
        "exact_identity": "(1+2u1)/7 = (1+cos(pi/7))/(7cos(pi/7)) = 1/vartheta",
        "PSD_note": "u1=1/(2cos(pi/7)) is the unique s giving zero eigenvalue at k=3",
    },
)

# alpha(C7)=3, alpha(C7^2)=10 exact + independent verification
a7, cnt7, mask7 = mis_exact_coloring(A7)
a7_milp, sup7 = mis_milp(A7)
A77 = strong_product(A7, A7)
a77, cnt77, mask77 = mis_exact_coloring(A77)
a77_milp, sup77 = mis_milp(A77)
witness77 = [(i // 7, i % 7) for i in range(49) if (mask77 >> i) & 1]
witness77_ids = [i * 7 + j for i, j in witness77]
record(
    "C7.alpha_exact_3",
    a7 == 3 and a7_milp == 3 and cnt7 == 7,
    {"alpha(C7)": a7, "num_max_independent_sets": cnt7, "milp": a7_milp,
     "witness": [i for i in range(7) if (mask7 >> i) & 1]},
)
record(
    "C7.square.alpha_exact_10",
    a77 == 10 and a77_milp == 10 and len(witness77) == 10
    and verify_independent(A77, witness77_ids) == 0,
    {
        "n_vertices": 49,
        "alpha(C7^2)": a77,
        "num_max_independent_sets": cnt77,
        "milp": a77_milp,
        "witness_size10": witness77,
        "witness_conflicts": verify_independent(A77, witness77_ids),
        "milp_witness": [[i // 7, i % 7] for i in sup77],
        "consequence": "every spectral point satisfies f(C7) >= sqrt(alpha(C7^2)) = sqrt(10) = 3.1622776601683795",
    },
)

# W32.3 window endpoints
w32_low = 7.0 / float(VARTHETA_C7_D)
w32_high = math.sqrt(5.0)
record(
    "C7.W32_3_window",
    abs(w32_low - 2.1099162641747424) < 1e-14
    and abs(w32_high - 2.23606797749979) < 1e-15
    and w32_low < w32_high
    and abs(w32_low - theta_c7bar_sdp) < 1e-7,
    {
        "window": "(7/vartheta(C7), sqrt(5)]",
        "low": w32_low,
        "high": w32_high,
        "low_equals_theta(C7bar)_sdp": abs(w32_low - theta_c7bar_sdp) < 1e-7,
        "homomorphism_witness_C5_to_C7bar": "i -> (0,2,4,6,3)[i]; consecutive diffs 2,2,2,4= -3,3 in C7bar",
        "derivation": "f(C7)f(C7bar) >= 7 (C7 x C7bar >= K7) and f(C7bar) <= f(C5)=sqrt5 (hom C5 -> C7bar, f decreasing under homomorphisms)",
    },
)


# ===========================================================================
# Write reports
# ===========================================================================
def to_builtin(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Decimal):
        return float(o)
    if isinstance(o, Fraction):
        return str(o)
    return str(o)


report = {
    "harness": "c7-e-w5 calibration_harness (Task A)",
    "member": "c7-e-w5",
    "status": "PASS" if all(c["pass"] for c in CHECKS) else "FAIL",
    "python": sys.version.split()[0],
    "packages": {
        "numpy": np.__version__,
        "scipy": __import__("scipy").__version__,
        "cvxpy": __import__("cvxpy").__version__,
    },
    "ground_truth": {
        "Theta_C7_corridor_quoted": [3.2588407547461085, float(VARTHETA_C7_D)],
        "vartheta_C7_high_precision": vt_str,
        "vartheta_C5": math.sqrt(5.0),
        "W32_3_window": [w32_low, w32_high],
        "note": "finite numerics are laboratory data only, never a Theta(C7) proof",
    },
    "checks": CHECKS,
}
with open(OUTDIR / "calibration_report.json", "w", encoding="utf-8") as fh:
    json.dump(report, fh, indent=2, default=to_builtin)

lines = []
lines.append("c7-e-w5 calibration harness -- Task A")
lines.append("=" * 78)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__} | scipy {__import__('scipy').__version__} | cvxpy {__import__('cvxpy').__version__}")
lines.append("status: " + report["status"])
lines.append("")
for c in CHECKS:
    lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
    d = c["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            lines.append(f"    {k}: {v}")
    else:
        lines.append(f"    {d}")
    lines.append("")
lines.append("Finite numerics are laboratory data only, never a Theta(C7) proof.")
with open(OUTDIR / "calibration_report.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")

print("PASS: " + str(len(CHECKS)) + " checks")
print("vartheta(C7) =", vt_str)
print("vartheta(C5) =", repr(math.sqrt(5.0)))
print("W32.3 window = (", repr(w32_low), ",", repr(w32_high), "]")
print("G27: alpha=", alpha27, "count=", cnt27, "vartheta=", theta27, "Haemers rank=7")
print("C5[q]: alpha_w=", alpha_w, "alpha_w^2=", aw2_bb, "theta_w=", theta_w,
      "lambda=", lambda_sdp)
print("outputs:", OUTDIR / "calibration_report.json", "and", OUTDIR / "calibration_report.txt")
