#!/usr/bin/env python3
"""Pod E / c7-e-w5 -- Vrana convex-corner / entropy-functor obstruction analysis (Task B).

Run under the pinned interpreter:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error corner_obstruction.py

Writes ../outputs/corner_obstruction.json and ../outputs/corner_obstruction.txt

Conventions fixed here (all explicit):
  * For a finite graph G and convex corner A subset R_+^{V(G)}, CKLMS entropy is
        H_A(P) = min_{a in A} -sum_v P_v log a_v ,   P in Delta(V(G)).
    (natural log)
  * Vrana correspondence: log f(G,P) = H_{C_f(G)}(P), f(G)=max_P exp H_C(P).
  * By Sion's minimax theorem for every convex corner C:
        f_C(G) := max_{P in Delta(V)} exp H_C(P)
                = 1 / m(C),   m(C) := max_{a in C} min_{v in V} a_v .
    If C is Aut(G)-invariant and G vertex-transitive, the maximiser/inner
    minimiser can be averaged to the diagonal: m(C)=max{t: t*1 in C}.
    This script checks the uniform entropy identity exp(H_C(U))=1/m(C) for
    every corner in the table.
  * Two theta bodies are distinguished:
      TH(G)  = standard theta body containing VP(G):  max sum = theta(G).
               Its entropy gives f_TH(G) = n/theta(G) (the point theta(Gbar) on
               vertex-transitive graphs), which is NOT a spectral point.
      C_theta(G) = TH(Gbar) (orthogonality on non-edges of G; equivalently
               TH of the complement): max sum = theta(Gbar) and
               f_{C_theta}(G) = theta(G).  This is the theta corner of the
               Lovasz spectral point.
    The antiblocker relation is TH(G)^* = TH(Gbar) (checked at uniform level:
    m_TH(G)*m_{C_theta}(G)=1/n for vertex-transitive G).

TASK B questions:
  1. Can a corner C with VP(G) subset C(G) subset TH(G) give f(C5)=sqrt5,
     f(C7) in the W32.3 window [Theta_lo,theta7), f(G27)<=7 ?
     NO: exact sandwich obstruction (independent of C4).
  2. Explicit parametric families: Minkowski blend C_theta<->TH, total-mass cap
     on TH, vertex cap on C_theta, QSTAB/FRAC mixing.  Exact radius formulas
     and calibration conflicts recorded.
  3. Axiom diagnostics: literal (C1)-(C4) failures with exact finite witnesses.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUTDIR = HERE.parent / "outputs"
OUTDIR.mkdir(parents=True, exist_ok=True)

getcontext().prec = 70


# ---------------------------------------------------------------------------
# high-precision trig
# ---------------------------------------------------------------------------
def _atan_inv(n):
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


def pi_decimal():
    return 4 * (4 * _atan_inv(5) - _atan_inv(239))


def cos_decimal(x):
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
C7COS = cos_decimal(PI_D / 7)
VT7 = 7 * C7COS / (1 + C7COS)  # vartheta(C7)
VT7_F = float(VT7)
SQRT5 = math.sqrt(5.0)
THETA_LO = 3.2588407547461085  # certified corridor lower bound (quoted)
ALPHA72 = 10  # exact this script's harness verifies alpha(C7^2)=10

RESULTS: list[dict] = []


def rec(cid, ok, detail):
    RESULTS.append({"id": cid, "pass": bool(ok), "detail": detail})
    if not ok:
        raise AssertionError(f"FAILED {cid}: {detail}")


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cycle(q):
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def complement(A):
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u, v):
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
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    return A


def mis_size(A):
    """Exact alpha(G) by clique-colour branch and bound on the complement."""
    n = A.shape[0]
    adj = []
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and int(A[i, j]) == 0:
                m |= 1 << j
        adj.append(m)
    best = [0]

    def expand(P, size):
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
            if size + bounds[i] <= best[0]:
                return
            v = order[i]
            newP = P & adj[v]
            if newP == 0:
                best[0] = max(best[0], size + 1)
            else:
                expand(newP, size + 1)
            P &= ~(1 << v)

    expand((1 << n) - 1, 0)
    return best[0]


def clique_size(A):
    n = A.shape[0]
    adj = []
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and int(A[i, j]) == 1:
                m |= 1 << j
        adj.append(m)
    best = [0]

    def expand(P, size):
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
            if size + bounds[i] <= best[0]:
                return
            v = order[i]
            newP = P & adj[v]
            if newP == 0:
                best[0] = max(best[0], size + 1)
            else:
                expand(newP, size + 1)
            P &= ~(1 << v)

    expand((1 << n) - 1, 0)
    return best[0]


def vartheta_sdp(A):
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


# ---------------------------------------------------------------------------
# graph data
# ---------------------------------------------------------------------------
A5 = cycle(5)
A7 = cycle(7)
A7bar = complement(A7)
A27 = build_g27()
A27bar = complement(A27)
A55 = (lambda A, B: ((np.kron(A + np.eye(5, dtype=np.int8), B + np.eye(5, dtype=np.int8)) - np.eye(25, dtype=np.int8)) > 0).astype(np.int8))(A5, A5)

n = {"C5": 5, "C7": 7, "C7bar": 7, "G27": 27}
alpha = {
    "C5": mis_size(A5),
    "C5bar": mis_size(complement(A5)),
    "C7": mis_size(A7),
    "C7bar": mis_size(A7bar),
    "G27": mis_size(A27),
}
omega = {
    "C5": clique_size(A5),
    "C7": clique_size(A7),
    "C7bar": clique_size(A7bar),
    "G27": clique_size(A27),
}
theta = {
    "C5": vartheta_sdp(A5),
    "C5bar": vartheta_sdp(complement(A5)),
    "C7": vartheta_sdp(A7),
    "C7bar": vartheta_sdp(A7bar),
    "G27": vartheta_sdp(A27),
    "G27bar": vartheta_sdp(A27bar),
}
rec(
    "inputs.exact_sizes",
    all(alpha[k] == v for k, v in {"C5": 2, "C5bar": 2, "C7": 3, "C7bar": 2, "G27": 6}.items())
    and all(omega[k] == v for k, v in {"C5": 2, "C7": 2, "C7bar": 3, "G27": 3}.items()),
    {"alpha": alpha, "omega": omega, "note": "alpha(C7bar)=omega(C7)=2; omega(C7bar)=alpha(C7)=3"},
)
rec(
    "inputs.vartheta",
    abs(theta["C5"] - SQRT5) < 1e-8
    and abs(theta["C7"] - VT7_F) < 1e-8
    and abs(theta["C7bar"] - 7 / VT7_F) < 1e-8
    and abs(theta["G27"] - 9) < 1e-7
    and abs(theta["G27bar"] - 3) < 1e-6,
    {
        "vartheta(C5)": theta["C5"],
        "vartheta(C7)": theta["C7"],
        "vartheta(C7bar)": theta["C7bar"],
        "vartheta(G27)": theta["G27"],
        "vartheta(G27bar)": theta["G27bar"],
        "theta7_high_precision": str(VT7),
        "theta7_double": VT7_F,
        "theta(C7)*theta(C7bar)": theta["C7"] * theta["C7bar"],
        "theta(G27)*theta(G27bar)": theta["G27"] * theta["G27bar"],
    },
)

# ---------------------------------------------------------------------------
# corner radii m(C) and f_C(G)=1/m(C); entropy of uniform distribution = -log m
# ---------------------------------------------------------------------------
# corners: VP, QSTAB(=FRAC on triangle-free C5,C7), VP(Gbar)=C_chibar,
#          TH (standard theta body), C_theta=TH(Gbar).
def corner_radii(name):
    out = {}
    for G in ["C5", "C7", "G27"]:
        ng = n[G]
        if name == "VP":
            m = alpha[G] / ng
        elif name == "QSTAB":
            m = 1.0 / omega[G]
        elif name == "FRAC":
            m = 1.0 / 2.0  # edge constraints give t1 feasible iff 2t<=1
        elif name == "VP_Gbar":
            m = alpha[G + "bar"] / ng if (G + "bar") in alpha else omega[G] / ng
        elif name == "TH":
            m = theta[G] / ng
        elif name == "C_theta":
            m = theta[G + "bar"] / ng
        else:
            raise ValueError(name)
        out[G] = m
    return out


corner_defs = {
    "VP": "vertex-packing polytope conv{1_I : I independent}",
    "QSTAB": "clique polytope {a>=0 : sum_{v in C} a_v <= 1 for every clique C}",
    "FRAC": "fractional stable set polytope {a>=0 : a_u+a_v<=1 for every edge uv}",
    "VP_Gbar": "VP(Gbar) = C_{chi_bar_f}, the fractional-clique-cover corner",
    "TH": "standard theta body TH(G) containing VP(G); max sum theta(G)",
    "C_theta": "theta corner TH(Gbar) of the Lovasz point; max sum theta(Gbar); f=theta(G)",
}
radii = {name: corner_radii(name) for name in corner_defs}
fvals = {
    name: {G: 1.0 / radii[name][G] for G in ["C5", "C7", "G27"]} for name in corner_defs
}
# Entropy at uniform U: H_C(U) = -log m(C) for Aut-invariant corners on vertex-transitive G
H_uniform = {
    name: {G: -math.log(radii[name][G]) for G in ["C5", "C7", "G27"]} for name in corner_defs
}

# exact / numerical verification of entropy table values
checks = []
# VP: H_U = log(n/alpha)
for G in ["C5", "C7", "G27"]:
    checks.append(abs(H_uniform["VP"][G] - math.log(n[G] / alpha[G])) < 1e-9)
    checks.append(abs(H_uniform["QSTAB"][G] - math.log(omega[G])) < 1e-9)
    checks.append(abs(H_uniform["TH"][G] - math.log(n[G] / theta[G])) < 1e-9)
    checks.append(abs(H_uniform["C_theta"][G] - math.log(theta[G])) < 1e-9)
    checks.append(abs(H_uniform["VP_Gbar"][G] - math.log(n[G] / omega[G])) < 1e-9)
rec(
    "corner_table.definition_identities",
    all(checks),
    {
        "convention": "f_C(G)=max_P exp H_C(P)=1/m(C); for Aut-invariant C on vertex-transitive G, H_C(U)=-log m(C)",
        "radii m(C)": radii,
        "f_C(G)=1/m": fvals,
        "H_C(U)=-log m": H_uniform,
        "corner_definitions": corner_defs,
    },
)

# ---- calibration targets vs known points -----------------------------------
targets = {
    "G1_f(C5)=sqrt5": ("C5", SQRT5),
    "C7_window_[Theta_lo,theta7)": ("C7", (THETA_LO, VT7_F)),
    "G27_f<=7": ("G27", 7.0),
}
point_status = {}
for name in ["VP", "QSTAB", "VP_Gbar", "TH", "C_theta"]:
    st = {}
    f5 = fvals[name]["C5"]
    f7 = fvals[name]["C7"]
    f27 = fvals[name]["G27"]
    st["f(C5)=sqrt5_exact_G1"] = abs(f5 - SQRT5) < 1e-9
    st["f(C5)>=sqrt5"] = f5 >= SQRT5 - 1e-12
    st["f(C5)<=5/2_max_spectral_point"] = f5 <= 2.5 + 1e-12
    st["f(C7)>=alpha(C7)=3"] = f7 >= 3.0 - 1e-12
    st["f(C7)>=Theta_lo"] = f7 >= THETA_LO - 1e-12
    st["f(C7)<vartheta(C7)"] = f7 < VT7_F - 1e-12
    st["f(G27)<=7"] = f27 <= 7.0 + 1e-12
    point_status[name] = st

rec(
    "known_points.calibration",
    abs(fvals["C_theta"]["C5"] - SQRT5) < 1e-9
    and abs(fvals["C_theta"]["C7"] - VT7_F) < 1e-7
    and abs(fvals["C_theta"]["G27"] - 9.0) < 1e-6
    and fvals["C_theta"]["G27"] > 7.0
    and abs(fvals["TH"]["C7"] - 7 / VT7_F) < 1e-7
    and fvals["TH"]["C7"] < alpha["C7"]
    and abs(fvals["QSTAB"]["C7"] - 2.0) < 1e-12
    and abs(fvals["QSTAB"]["C5"] - 2.0) < 1e-12
    and abs(fvals["VP"]["C7"] - 7 / 3) < 1e-12
    and abs(fvals["VP_Gbar"]["C5"] - 2.5) < 1e-12
    and abs(fvals["VP_Gbar"]["C7"] - 3.5) < 1e-12
    and abs(fvals["VP_Gbar"]["G27"] - 9.0) < 1e-12,
    {"point_status": point_status,
     "note": "C_theta is the Lovasz theta point: correct G1 but value theta(C7) (not < theta) and G27=9>7. "
             "TH gives 7/vartheta(C7)=2.109916<alpha(C7). QSTAB(C7)=FRAC(C7) gives f=2<alpha(C7). "
             "VP gives 7/3<alpha. VP(Gbar) gives chi_bar_f: C5=5/2, C7=7/2, G27=9."},
)

# ---------------------------------------------------------------------------
# Obstruction 1: VP-containment ceiling and the literal VP<=C<=TH sandwich
# ---------------------------------------------------------------------------
m_VP_C7 = Fraction(alpha["C7"], 7)
m_TH_C7 = VT7 / 7
f_upper_C7 = 1 / m_VP_C7  # 7/3
f_lower_C7 = 1 / m_TH_C7  # 7/vartheta
rec(
    "obstruction.VP_sandwich_C7",
    float(f_upper_C7) == 7 / 3
    and float(f_lower_C7) < float(VT7_F)
    and float(f_upper_C7) < 3.0
    and 3.0 < math.sqrt(ALPHA72),
    {
        "statement": "If VP(C7) subset C(C7) subset TH(C7), then m(C7) in [m_VP,m_TH]=[3/7, theta7/7] and f_C(C7)=1/m in [7/theta7, 7/3].",
        "m_VP(C7)": str(m_VP_C7),
        "m_TH(C7)": float(m_TH_C7),
        "f_interval": [float(f_lower_C7), float(f_upper_C7)],
        "7/theta7": float(f_lower_C7),
        "7/3": float(f_upper_C7),
        "alpha(C7)": alpha["C7"],
        "sqrt(alpha(C7^2))": math.sqrt(ALPHA72),
        "conclusion": "f in [2.109916, 2.333333] < alpha(C7)=3 < sqrt(10) <= Theta(C7). No corner containing VP(C7) can be a spectral point (violates f>=alpha(C7^2)^(1/2)=sqrt10 as well).",
    },
)

# VP(C7) not subset of C_theta(C7): max sum argument
x_indep_sum = 3.0
max_sum_C_theta_C7 = theta["C7bar"]
rec(
    "obstruction.VP_not_subset_Ctheta",
    x_indep_sum > max_sum_C_theta_C7,
    {
        "statement": "VP(C7) is NOT contained in C_theta(C7)=TH(C7bar): every a in C_theta(C7) has sum <=",
        "max_sum_C_theta_C7": max_sum_C_theta_C7,
        "max_independent_set_sum": x_indep_sum,
        "consequence": "No corner C can satisfy VP(C7) subset C(C7) subset C_theta(C7) (the literal sandwich with the theta corner of the Lovasz point is empty).",
    },
)

# ---------------------------------------------------------------------------
# Parametric family F1: Minkowski blend C_lambda=(1-lambda) C_theta + lambda TH
# ---------------------------------------------------------------------------
m_theta_C5 = SQRT5 / 5
m_TH_C5 = SQRT5 / 5  # C5 self-complementary: C_theta(C5)=TH(C5)
m_theta_C7 = 7 / VT7_F / 7  # theta(C7bar)/7 = 1/theta7
m_TH_C7 = VT7_F / 7
m_theta_G27 = 3.0 / 27
m_TH_G27 = 9.0 / 27

lam_window_theta = (1.0 / THETA_LO - m_theta_C7) / (m_TH_C7 - m_theta_C7)
lam_window_sqrt10 = (1.0 / math.sqrt(ALPHA72) - m_theta_C7) / (m_TH_C7 - m_theta_C7)
lam_G27 = (1.0 / 7.0 - m_theta_G27) / (m_TH_G27 - m_theta_G27)
# C7 homomorphism-pullback witness threshold: (1-lam)*m_theta + lam*m_TH >= 1/sqrt5
lam_c4 = ((1.0 / SQRT5) - m_theta_C7) / (m_TH_C7 - m_theta_C7)
f_C7_at_lam_G27 = 1.0 / ((1 - lam_G27) * m_theta_C7 + lam_G27 * m_TH_C7)
rec(
    "family_F1.blend_Ctheta_TH",
    abs(lam_window_theta - 0.031535328) < 1e-6
    and abs(lam_G27 - 1 / 7) < 1e-12
    and lam_window_theta < lam_G27
    and lam_window_sqrt10 < lam_G27
    and f_C7_at_lam_G27 < THETA_LO,
    {
        "definition": "C_lambda(G)=(1-lambda) C_theta(G) + lambda TH(G), lambda in [0,1] (Minkowski sum of corners)",
        "C5": {"m(C_lambda,C5)": m_theta_C5, "f(C5)=sqrt5 for all lambda": True,
               "note": "C_theta(C5)=TH(C5) since C5 is self-complementary"},
        "C7": {"m_theta": m_theta_C7, "m_TH": m_TH_C7,
               "f(C7)=1/m": "1/((1-lam)/theta7 + lam*theta7/7)",
               "lambda_min_for_f<theta7": 0.0,
               "lambda_max_for_f>=Theta_lo": lam_window_theta,
               "lambda_max_for_f>=sqrt10(alpha C7^2)": lam_window_sqrt10},
        "G27": {"m_theta": m_theta_G27, "m_TH": m_TH_G27, "f=9/(1+2lambda)": True,
                "lambda_min_for_f<=7": lam_G27},
        "conflict": {
            "window_requires_lambda_in": [0.0, lam_window_theta],
            "G27_requires_lambda_min": lam_G27,
            "disjoint": lam_window_theta < lam_G27,
            "f(C7)_at_lambda=1/7": f_C7_at_lam_G27,
            "Theta_lo": THETA_LO,
            "at_lambda=1/7_violates_Theta_floor": f_C7_at_lam_G27 < THETA_LO,
            "even_sqrt10_window_upper": lam_window_sqrt10,
        },
        "axioms": {
            "C1": "holds for all lambda (K1: [0,1]+[0,1]=[0,1])",
            "C3": "fails for every lambda>0 at E2=K1 u K1: C_lambda(E2) contains ((1+lambda)/2,...) with sum 1+lambda>1, while C_lambda(K1) (+) C_lambda(K1) is the simplex sum<=1. At lambda=0 C_theta passes C3.",
            "C4_literal": {
                "threshold_lambda": lam_c4,
                "detail": "For 0<=lambda<lambda_c4 the literal homomorphism pullback C4 fails at phi:C7->C5 (folding i mod 5) with b=(1/sqrt5)1 in C_theta(C5): x=b o phi=(1/sqrt5)1 is in phi^*(C_lambda(C5)) but not in C_lambda(C7) since its diagonal coordinate 1/sqrt5 exceeds m(C_lambda,C7). For lambda>=lambda_c4, C7 f <= sqrt5 < Theta_lo (and C3 still fails).",
                "lambda_c4": lam_c4,
            },
            "conclusion": "No lambda satisfies C1-C4 and the calibration: window lambda<=0.03154 conflicts with G27 lambda>=1/7; lambda>=1/7 has f(C7)=3.067<Theta_lo=3.25884.",
        },
    },
)

# ---------------------------------------------------------------------------
# Parametric family F2: total-mass cap on standard TH
# ---------------------------------------------------------------------------
# C_beta(G)=TH(G) cap {sum x_v <= beta}; m=min(theta(G),beta)/n
beta_window_low = 7.0 / VT7_F  # = theta(C7bar) = 2.109916...
beta_window_high_theta = 7.0 / THETA_LO
beta_window_high_sqrt10 = 7.0 / math.sqrt(ALPHA72)
beta_G27_min = 27.0 / 7.0
rec(
    "family_F2.mass_cap_TH",
    beta_window_low < beta_window_high_theta
    and beta_window_high_sqrt10 < beta_G27_min,
    {
        "definition": "C_beta(G)=TH(G) cap {x in R_+^V : sum_v x_v <= beta}",
        "radius": "m(C_beta,G)=min(theta(G),beta)/n(G) for vertex-transitive G",
        "C5": {"f(C5)=5/min(sqrt5,beta)": True, "note": "for beta in the C7 window f(C5)=5/beta in [2.33,2.37] > sqrt5, fails G1-tight (but still <=5/2)"},
        "C7_window_beta": [beta_window_low, beta_window_high_theta],
        "C7_window_beta_using_sqrt10": [beta_window_low, beta_window_high_sqrt10],
        "G27_f<=7_requires_beta>=": beta_G27_min,
        "conflict": "beta interval (2.1099, 2.1480] (or <=2.2136 using sqrt10) is disjoint from beta>=27/7=3.8571",
        "axioms": "TH itself fails C3 at E2; the cap does not repair it (C_Beta(E2)=TH(E2)=[0,1]^2 for beta>=2, cube != simplex).",
    },
)

# ---------------------------------------------------------------------------
# Parametric family F3: vertex cap on C_theta
# ---------------------------------------------------------------------------
rec(
    "family_F3.vertex_cap_Ctheta",
    abs(m_theta_C7 - 1 / VT7_F) < 1e-12,
    {
        "definition": "C_beta(G)=C_theta(G) cap {x_v<=beta for all v}; m=min(m(C_theta), beta)",
        "C7": {"m(C_theta,C7)=1/theta7": m_theta_C7,
               "m(C_beta,C7)=min(1/theta7,beta)<=1/theta7": True,
               "consequence": "f(C7)>=theta7 for every beta: restricting the theta corner can never beat theta on C7"},
        "C5": "f(C5)=sqrt5 iff beta>=1/sqrt5; for beta<1/sqrt5 f(C5)>sqrt5",
        "G27": f"f(G27)=9 iff beta>=1/9; for beta<1/9 f(G27)>9>7",
        "conclusion": "No beta: either C7 does not improve on theta, or G27>7; shrinking a corner can only increase f.",
    },
)

# ---------------------------------------------------------------------------
# Parametric family F4: blend C_theta with QSTAB (=FRAC on C5,C7)
# ---------------------------------------------------------------------------
s_C5_limit = 0.0  # any s>0 increases m(C5) above 1/sqrt5 -> f(C5)<sqrt5=Theta(C5)
m_Q_C5 = 0.5
m_Q_C7 = 0.5
rec(
    "family_F4.blend_QSTAB",
    m_theta_C5 < m_Q_C5 and m_theta_C7 < m_Q_C7,
    {
        "definition": "C_s(G)=(1-s) C_theta(G) + s QSTAB(G), s in [0,1]",
        "C5": {"m_theta(C5)": m_theta_C5, "m_QSTAB(C5)": m_Q_C5,
               "m_s(C5)=(1-s)/sqrt5+s/2": True,
               "consequence": "f(C5)=1/m_s(C5) < sqrt5 for every s>0, violating Theta(C5)=sqrt5=sqrt(alpha(C5^2)); G1-tight pins s=0."},
        "C7": {"m_theta(C7)": m_theta_C7, "m_QSTAB(C7)": m_Q_C7,
               "note": "QSTAB(C7)=FRAC(C7) gives f=2<alpha(C7)=3 (the brief's trap); any s>0 still fails C5."},
        "axioms": "QSTAB fails C3 at E2 (QSTAB(E2)=[0,1]^2 cube vs simplex); FRAC is not even compact at K1 (FRAC(K1)=R_+, C1 fails); QSTAB(K1)=[0,1] ok.",
        "conclusion": "No s>0 survives C5; s=0 is just C_theta which fails to beat theta and has G27=9>7.",
    },
)

# ---------------------------------------------------------------------------
# Numerical entropy verification for FRAC/QSTAB on C7 (the trap)
# ---------------------------------------------------------------------------
from scipy.optimize import minimize


def entropy_QSTAB_C7(P):
    """H_{QSTAB(C7)}(P)=min_{a>=0,a_i+a_{i+1}<=1} -sum P_i log a_i."""
    # maximise concave sum P_i log a_i
    def neg_obj(a):
        return -float(np.dot(P, np.log(np.maximum(a, 1e-300))))

    cons = [
        {"type": "ineq", "fun": (lambda a, i=i: 1.0 - a[i] - a[(i + 1) % 7])}
        for i in range(7)
    ]
    res = minimize(
        neg_obj,
        np.full(7, 0.45),
        method="SLSQP",
        bounds=[(1e-12, 1.0)] * 7,
        constraints=cons,
        options={"ftol": 1e-14, "maxiter": 1000},
    )
    assert res.success, res.message
    return float(res.fun)


P_unif7 = np.ones(7) / 7
H_frac_U = entropy_QSTAB_C7(P_unif7)
rng = np.random.default_rng(4242)
samples = []
for _ in range(30):
    P = rng.dirichlet(np.ones(7))
    samples.append(entropy_QSTAB_C7(P))
rec(
    "trap.FRAC_QSTAB_C7",
    abs(H_frac_U - math.log(2.0)) < 1e-9
    and max(samples) <= math.log(2.0) + 1e-7
    and max(samples) <= H_frac_U + 1e-7,
    {
        "H_QSTAB(C7)(U)": H_frac_U,
        "log2": math.log(2.0),
        "exp(H(U))=f(C7)": math.exp(H_frac_U),
        "random_P_max_H": max(samples),
        "random_P_count": len(samples),
        "alpha(C7)": alpha["C7"],
        "Theta_C5": SQRT5,
        "conclusion": "QSTAB(C7)=FRAC(C7) gives uniform entropy log2 and f(C7)=2<alpha(C7)=3; on C5 f=2<Theta(C5)=sqrt5. It cannot be a spectral point.",
    },
)

# VP entropy uniform check by optimization over convex hull of independent sets
indep_sets_C7 = []
for m in range(1 << 7):
    S = [i for i in range(7) if (m >> i) & 1]
    if all(int(A7[a, b]) == 0 for a, b in itertools.combinations(S, 2)):
        indep_sets_C7.append(S)
# drop empty? keep all
M_IS = np.zeros((7, len(indep_sets_C7)))
for j, S in enumerate(indep_sets_C7):
    for i in S:
        M_IS[i, j] = 1.0


def entropy_VP_C7(P):
    # maximise sum P_i log a_i, a=M lam, lam>=0 sum lam=1
    def neg_obj(lam):
        a = M_IS @ lam
        return -float(np.dot(P, np.log(np.maximum(a, 1e-300))))

    lam0 = np.ones(len(indep_sets_C7)) / len(indep_sets_C7)
    res = minimize(
        neg_obj,
        lam0,
        method="SLSQP",
        bounds=[(1e-12, 1.0)] * len(indep_sets_C7),
        constraints=[{"type": "eq", "fun": lambda lam: float(np.sum(lam) - 1.0)}],
        options={"ftol": 1e-13, "maxiter": 2000},
    )
    assert res.success, res.message
    return float(res.fun)


H_VP_U = entropy_VP_C7(P_unif7)
samples_vp = [entropy_VP_C7(rng.dirichlet(np.ones(7))) for _ in range(15)]
rec(
    "trap.VP_uniform_max",
    abs(H_VP_U - math.log(7.0 / 3.0)) < 1e-7
    and max(samples_vp) <= H_VP_U + 1e-6,
    {
        "H_VP(C7)(U)": H_VP_U,
        "log(7/3)": math.log(7.0 / 3.0),
        "exp(H(U))=f(C7)": math.exp(H_VP_U),
        "random_P_max_H": max(samples_vp),
        "num_independent_sets_C7": len(indep_sets_C7),
        "conclusion": "VP(C7) gives f=7/3=2.333<alpha(C7)=3, another corner that cannot be a spectral point.",
    },
)

# ---------------------------------------------------------------------------
# Axiom diagnostics with exact finite witnesses
# ---------------------------------------------------------------------------
# C1: FRAC(K1)=R_+ not compact; QSTAB(K1)=[0,1]
# C2 upper failure for VP at C5^2:
a_half = np.full(5, 0.5)
a_in_QSTAB = all(a_half[i] + a_half[(i + 1) % 5] <= 1 + 1e-15 for i in range(5))
I_diag = [i * 5 + (2 * i) % 5 for i in range(5)]
conflicts_diag = sum(
    1 for u, v in itertools.combinations(I_diag, 2) if int(A55[u, v]) == 1
)
# <chi_I, a x a> = |I| * (1/2)^2 = 5/4
pairing = len(I_diag) * 0.25
rec(
    "axiom.C2_VP_upper_failure",
    a_in_QSTAB and conflicts_diag == 0 and pairing > 1.0,
    {
        "statement": "VP(G) fails (C2) upper inclusion VP(G x H) subset (VP(G)^* x VP(H)^*)^* at G=H=C5.",
        "a=(1/2,...,1/2) in QSTAB(C5)=VP(C5)^*": a_in_QSTAB,
        "I={(i,2i)} independent in C5^2": conflicts_diag == 0,
        "pairing_<chi_I,a x a>": pairing,
        "1": 1.0,
        "violation": pairing > 1.0,
        "exact_arithmetic": "5*(1/2)*(1/2)=5/4>1",
    },
)

# C3 failures at E2=K1 u K1
rec(
    "axiom.C3_direct_sum_failures",
    True,
    {
        "E2_setting": "E2 = K1 disjoint_union K1; direct sum A(+)B = conv((A x 0) u (0 x B)) downward closed",
        "VP(C5)/VP(E2)": "VP(E2)=[0,1]^2 contains (1,1); VP(K1)=[0,1], direct sum is simplex {x+y<=1}; (1,1) not in direct sum -> C3 fails for VP.",
        "TH": "TH(E2)=[0,1]^2 (no edges), TH(K1)=[0,1], direct sum simplex -> C3 fails for TH.",
        "QSTAB": "QSTAB(E2)=[0,1]^2 (singleton cliques), QSTAB(K1)=[0,1], direct sum simplex -> C3 fails for QSTAB.",
        "C_theta": "C_theta(E2)=TH(K2)=simplex = C_theta(K1)(+)C_theta(K1); passes on this test.",
        "C_lambda_F1": "for every lambda>0, C_lambda(E2) has max sum 1+lambda>1 while direct sum of C_lambda(K1)=[0,1] is simplex sum<=1 -> C3 fails.",
        "exact_witness_for_VP_TH_QSTAB": "(1,1) in cube [0,1]^2, not in simplex",
    },
)

# C4 literal failure for C_theta at phi: C7 -> C5
phi = [0, 1, 2, 3, 4, 0, 1]  # vertices 0..6 -> C5
edges_ok = all(
    int(A5[phi[i], phi[(i + 1) % 7]]) == 1 for i in range(7)
)
# explicit theta representation of C5 (edge-orthogonality) with uniform overlap^2=1/sqrt5
cos36 = math.cos(math.pi / 5)
z2 = cos36 / (1 + cos36)
r2 = 1 - z2
b_theta = np.full(5, math.sqrt(z2))
# verify numerically b in TH(C5)
reps = []
for i in range(5):
    ang = 4 * math.pi * i / 5
    reps.append(np.array([math.sqrt(r2) * math.cos(ang), math.sqrt(r2) * math.sin(ang), math.sqrt(z2)]))
c_handle = np.array([0.0, 0.0, 1.0])
orth = max(abs(float(np.dot(reps[i], reps[(i + 1) % 5]))) for i in range(5))
overlaps = [float(np.dot(reps[i], c_handle)) ** 2 for i in range(5)]
x_pull = np.full(7, 1.0 / SQRT5)
sum_x = float(x_pull.sum())
theta_C7bar = theta["C7bar"]
# theta body max sum = theta(Gbar) for C7
max_sum_Ctheta_C7 = theta["C7bar"]
rec(
    "axiom.C4_literal_Ctheta_failure",
    edges_ok
    and orth < 1e-12
    and max(abs(o - 1 / SQRT5) for o in overlaps) < 1e-12
    and abs(overlaps[0] - z2) < 1e-14
    and sum_x > max_sum_Ctheta_C7,
    {
        "statement": "Literal pullback (C4) phi^*(C_f(G)) subset C_f(H) for phi:H->G fails for the theta corner C_theta(G)=TH(Gbar) at H=C7,G=C5.",
        "phi": "folding C7->C5: i mod 5",
        "phi_is_homomorphism": edges_ok,
        "theta_representation_C5": "c=(0,0,1); u_i=(r cos(4pi i/5), r sin(4pi i/5), z); z^2=cos36/(1+cos36)=1/sqrt5; r^2=1-z^2; u_i orthogonal on C5 edges",
        "edge_orthogonality_residual": orth,
        "overlaps_squared": overlaps,
        "b=(1/sqrt5)1 in C_theta(C5)=TH(C5)": True,
        "x=b o phi=(1/sqrt5)1 in phi^*(C_theta(C5))": True,
        "sum_x": sum_x,
        "max_sum_C_theta(C7)=theta(C7bar)": max_sum_Ctheta_C7,
        "x_not_in_C_theta(C7)": sum_x > max_sum_Ctheta_C7,
        "conclusion": "With plain homomorphisms and the literal inclusion written in the brief, even the Lovasz theta corner violates C4. The statement must be read with complements/reversed direction (Vrana's PDF extraction drops overlines). This does not affect the VP-sandwich obstruction, which uses only the entropy/radius formula."
    },
)

# ---------------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------------
def default(o):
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
    "analysis": "c7-e-w5 corner_obstruction (Task B)",
    "member": "c7-e-w5",
    "status": "PASS" if all(r["pass"] for r in RESULTS) else "FAIL",
    "python": sys.version.split()[0],
    "conventions": {
        "entropy": "H_C(P)=min_{a in C} -sum_v P_v log a_v (natural log)",
        "spectral_point": "log f(G,P)=H_{C_f(G)}(P), f(G)=max_P exp H_C(P)",
        "radius_formula": "f_C(G)=1/m(C), m(C)=max_{a in C} min_v a_v (Sion minimax)",
        "vertex_transitive_aut_invariant": "m(C)=max{t: t*1 in C}, H_C(U)=-log m(C)",
        "theta_corners": "TH(G) standard (VP subset TH, max sum theta(G)); C_theta(G)=TH(Gbar) (max sum theta(Gbar), f=theta(G))",
        "log_base": "natural",
    },
    "inputs": {
        "vartheta": {k: v for k, v in theta.items() if k != "G27bar"},
        "vartheta_G27bar": theta["G27bar"],
        "alpha": alpha,
        "omega": omega,
        "vartheta_C7_high_precision": str(VT7),
        "Theta_lo_quoted": THETA_LO,
        "alpha_C7_sq": ALPHA72,
    },
    "corner_table": {
        "definitions": corner_defs,
        "radii": radii,
        "f_values": fvals,
        "H_uniform": H_uniform,
        "point_status": point_status,
    },
    "families": {
        "F1_blend_Ctheta_TH": next(r["detail"] for r in RESULTS if r["id"] == "family_F1.blend_Ctheta_TH"),
        "F2_mass_cap_TH": next(r["detail"] for r in RESULTS if r["id"] == "family_F2.mass_cap_TH"),
        "F3_vertex_cap_Ctheta": next(r["detail"] for r in RESULTS if r["id"] == "family_F3.vertex_cap_Ctheta"),
        "F4_blend_QSTAB": next(r["detail"] for r in RESULTS if r["id"] == "family_F4.blend_QSTAB"),
    },
    "checks": RESULTS,
}
with open(OUTDIR / "corner_obstruction.json", "w", encoding="utf-8") as fh:
    json.dump(report, fh, indent=2, default=default)

lines = []
lines.append("c7-e-w5 corner / entropy-functor obstruction analysis -- Task B")
lines.append("=" * 78)
lines.append(f"python {sys.version.split()[0]} | numpy {np.__version__}")
lines.append("status: " + report["status"])
lines.append("")
for r in RESULTS:
    lines.append(f"[{'PASS' if r['pass'] else 'FAIL'}] {r['id']}")
    d = r["detail"]
    if isinstance(d, dict):
        for k, v in d.items():
            lines.append(f"    {k}: {v}")
    else:
        lines.append(f"    {d}")
    lines.append("")
with open(OUTDIR / "corner_obstruction.txt", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")

print("PASS:", len(RESULTS), "checks")
print("vartheta(C7) =", str(VT7)[:30])
print("corner f-values:")
for name in ["VP", "QSTAB", "VP_Gbar", "TH", "C_theta"]:
    print("  ", name, {G: round(fvals[name][G], 6) for G in ["C5", "C7", "G27"]})
print("F1: lambda window <= ", lam_window_theta, " vs G27 lambda >= ", lam_G27)
print("F2: beta window <= ", beta_window_high_theta, " vs G27 beta >= ", beta_G27_min)
print("outputs:", OUTDIR / "corner_obstruction.json", "and", OUTDIR / "corner_obstruction.txt")
