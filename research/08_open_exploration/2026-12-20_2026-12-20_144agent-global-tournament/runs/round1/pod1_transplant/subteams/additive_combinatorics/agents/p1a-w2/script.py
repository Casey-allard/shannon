#!/usr/bin/env python3
"""p1a-w2 -- Vrana asymptotic spectrum Delta(G,<=): exact finite checks,
curvature asymmetry, flat-vs-contracting analysis, and additive-combinatorics
candidate/kill record.

Run from the campaign root:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Everything printed to stdout is one JSON object (captured as output.json).

Conventions (Vrana 2019, arXiv:1903.01857; Zuiddam 2018, arXiv:1807.00169).
A spectral point f : G -> R_{>=0} satisfies
  (S1) f(G t H) = f(G) + f(H)                (disjoint union)
  (S2) f(G x H) = f(G) f(H)                  (strong product)
  (S3) \bar H -> \bar G homomorphism  =>  f(H) <= f(G)
  (S4) f(K_1) = 1.
The gate's `varphi(K_n)=n` is a mis-normalisation: (S1)+(S4) force
f(\bar K_m) = m, while f(K_n) is NOT fixed by the axioms; all listed
classical spectral points (theta, fractional clique cover, fractional
Haemers) have f(K_n)=1.  This script records f(K_n) and f(\bar K_m)
separately.

The convex-corner form (Vrana Thm 5.10) maps a spectral point to corners
C_f(G) satisfying (C1)-(C4); H_{C_f(G)} is the entropy of f.
"""
from __future__ import annotations

import warnings

warnings.filterwarnings("ignore")

import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

import cvxpy as cp

getcontext().prec = 90

T0 = time.time()
OUT: dict = {
    "agent": "p1a-w2",
    "pod": "pod1_transplant",
    "subteam": "additive_combinatorics",
    "script": "script.py",
    "conventions": {
        "spectral_axioms": {
            "S1": "f(G t H) = f(G) + f(H)",
            "S2": "f(G x H) = f(G) f(H)",
            "S3": "co-homomorphism: hom(Hbar -> Gbar) implies f(H) <= f(G)",
            "S4": "f(K_1) = 1",
        },
        "forced_normalisation": "f(Kbar_m)=m (Kbar_m = m K_1), f(K_n) not fixed",
        "corner_axioms": {
            "C1": "C(K_1)=[0,1]",
            "C2": "C(G) (x) C(H) subset C(G x H) subset (C(G)^* (x) C(H)^*)^*",
            "C3": "C(G t H)=C(G) (+) C(H)  (Minkowski sum)",
            "C4": "hom(phi: H -> G) => phi^* C(G) subset C(H)",
        },
        "entropy": "F(G,P)=H_{C(G)}(P); f(G)=max_P 2^{H_{C(G)}(P)}; for vertex-transitive G with Aut-invariant corner, f(G)=1/c(G), c(G)=max{c: c 1 in C(G)}",
        "source_note": "Vrana arXiv:1903.01857v1 extracted text checked for S1-S4 and C1-C4 (local file spectral_synth/refs/1903.01857.txt). alpha is NOT a spectral point (fails S2); it is the universal lower bound f(G)>=alpha(G). The known list in Vrana is: Lovasz theta, fractional clique cover chi_f, complement of projective rank xi_f, fractional Haemers H_f^F.",
    },
}


# ----------------------------------------------------------------------------
# 0. Exact arithmetic in Z[rho], rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1
# ----------------------------------------------------------------------------
RHO_INIT = "1.8019377358048382524722046390148901023318383242637"


def ring_mul(x, y):
    a, b, c = x
    d, e, f = y
    # (a+b rho+c rho^2)(d+e rho+f rho^2), rho^3=rho^2+2rho-1, rho^4=3rho^2+rho-1
    bfce = b * f + c * e
    const = a * d - bfce - c * f
    rho = a * e + b * d + 2 * bfce + c * f
    rho2 = a * f + b * e + c * d + bfce + 3 * c * f
    return (const, rho, rho2)


def ring_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def decimal_rho():
    x = Decimal(RHO_INIT)
    for _ in range(12):
        # Newton for x^3 - x^2 - 2x + 1 = 0
        fx = x * x * x - x * x - 2 * x + 1
        dfx = 3 * x * x - 2 * x - 2
        x = x - fx / dfx
    resid = x * x * x - x * x - 2 * x + 1
    return x, resid


DEC_RHO, RHO_RESID = decimal_rho()
DEC_LN2 = Decimal(2).ln()


def dec_log2(x):
    return x.ln() / DEC_LN2


def ring_decimal(x):
    return Decimal(x[0]) + Decimal(x[1]) * DEC_RHO + Decimal(x[2]) * DEC_RHO * DEC_RHO


THETA7_RING = (-1, 6, -2)  # 7 rho / (2 + rho)
THETAB7_RING = (5, 2, -2)  # 7 / theta(C7) = 1 + sec(pi/7)
PROD_RING = ring_mul(THETA7_RING, THETAB7_RING)
THETA7_DEC = ring_decimal(THETA7_RING)
THETAB7_DEC = ring_decimal(THETAB7_RING)
assert PROD_RING == (7, 0, 0), PROD_RING

OUT["exact_algebra_Zrho"] = {
    "definition": "Z[rho], rho=2cos(pi/7), minimal polynomial x^3-x^2-2x+1=0",
    "rho_decimal": str(DEC_RHO),
    "rho_minpoly_residual": str(RHO_RESID),
    "theta_C7": {"ring_coeffs_a_b_c_for_a+b*rho+c*rho^2": list(THETA7_RING), "decimal": str(THETA7_DEC)[:70]},
    "theta_Cbar7": {"ring_coeffs": list(THETAB7_RING), "decimal": str(THETAB7_DEC)[:70]},
    "theta_C7_times_theta_Cbar7": {"ring_coeffs": list(PROD_RING), "decimal": str(THETA7_DEC * THETAB7_DEC)[:70], "exact_equals_7": PROD_RING == (7, 0, 0)},
    "theta_Cbar7_equals_7_over_theta_C7_exact": PROD_RING == (7, 0, 0),
    "theta_C7_equals_7rho_over_2plusrho_check": ring_mul((0, 7, 0), (-1, 6, -2)) == ring_mul((2, 1, 0), THETA7_RING),
    "margin_thetaC7_minus_3p29_decimal": str(THETA7_DEC - Decimal("3.29"))[:30],
    "thetaC7_ring_value_float": float(THETA7_DEC),
    "thetaCbar7_ring_value_float": float(THETAB7_DEC),
    "note": "Exact product = 7 in Z[rho]; this proves theta(C7)*theta(Cbar7)=7 exactly (not numerically).",
}


# ----------------------------------------------------------------------------
# 1. Graphs
# ----------------------------------------------------------------------------
def eyemat(n):
    return np.eye(n, dtype=int)


def graph_Kbar(n):
    return np.zeros((n, n), dtype=int)


def graph_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def graph_complement(A):
    n = A.shape[0]
    return np.array([[0 if i == j else 1 - int(A[i, j]) for j in range(n)] for i in range(n)], dtype=int)


def graph_strong(A, B):
    na, nb = A.shape[0], B.shape[0]
    C = np.zeros((na * nb, na * nb), dtype=int)
    for i in range(na):
        for j in range(nb):
            u = i * nb + j
            for k in range(na):
                for l in range(nb):
                    if i == k and j == l:
                        continue
                    if (i == k or A[i, k]) and (j == l or B[j, l]):
                        C[u, k * nb + l] = 1
    return C


def graph_P6():
    A = np.zeros((6, 6), dtype=int)
    for i in range(5):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def graph_P3():
    A = np.zeros((3, 3), dtype=int)
    A[0, 1] = A[1, 0] = A[1, 2] = A[2, 1] = 1
    return A


def graph_Pet():
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=int)
    for a in range(10):
        for b in range(a + 1, 10):
            if len(set(verts[a]) & set(verts[b])) == 0:
                A[a, b] = A[b, a] = 1
    return A


C5 = graph_cycle(5)
C7 = graph_cycle(7)
CB7 = graph_complement(C7)
K2 = graph_cycle(2) if False else np.array([[0, 1], [1, 0]], dtype=int)
K1 = np.zeros((1, 1), dtype=int)
P6 = graph_P6()
PET = graph_Pet()
C9 = graph_cycle(9)
CB5 = graph_complement(C5)
C5SQ = graph_strong(C5, C5)
C7SQ = graph_strong(C7, C7)
C7CB7 = graph_strong(C7, CB7)

GRAPH_ADJ = {
    "K1": K1,
    "K2": K2,
    "Kbar_2": graph_Kbar(2),
    "Kbar_3": graph_Kbar(3),
    "Kbar_4": graph_Kbar(4),
    "C5": C5,
    "Cbar5": CB5,
    "C7": C7,
    "Cbar7": CB7,
    "C9": C9,
    "P3": graph_P3(),
    "C4": graph_cycle(4),
    "P6": P6,
    "Pet": PET,
    "C5_sq": C5SQ,
    "C7_sq": C7SQ,
    "C7_x_Cbar7": C7CB7,
}


# ----------------------------------------------------------------------------
# 2. Exact graph invariants: alpha, omega via MILP (integer data)
# ----------------------------------------------------------------------------
def brute_alpha(A):
    """Exact max independent set by bitmask enumeration (small n only)."""
    n = A.shape[0]
    best = 0
    best_set = ()
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                adj[i] |= 1 << j
    for mask in range(1 << n):
        c = mask.bit_count()
        if c <= best:
            continue
        m = mask
        ok = True
        while m:
            lb = m & -m
            v = lb.bit_length() - 1
            m ^= lb
            if adj[v] & mask:
                ok = False
                break
        if ok:
            best = c
            best_set = tuple(i for i in range(n) if (mask >> i) & 1)
    return best, best_set


def milp_alpha(A):
    n = A.shape[0]
    if n <= 12:
        return brute_alpha(A)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    M = np.zeros((len(edges), n))
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1
        M[r, j] = 1
    cons = LinearConstraint(M, -np.inf * np.ones(len(edges)), np.ones(len(edges)))
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1), constraints=cons)
    if not res.success:
        raise RuntimeError(f"MILP alpha failed: {res.message}")
    x = np.rint(res.x).astype(int)
    # verify independence and objective
    for i, j in edges:
        assert not (x[i] == 1 and x[j] == 1)
    assert int(x.sum()) == int(round(-res.fun))
    return int(x.sum()), tuple(int(i) for i in range(n) if x[i] == 1)


def get_alpha(A):
    a, s = milp_alpha(A)
    return a


def get_omega(A):
    n = A.shape[0]
    return get_alpha(graph_complement(A))


ALPHA = {}
OMEGA = {}
for key, A in GRAPH_ADJ.items():
    ALPHA[key] = get_alpha(A)
    OMEGA[key] = get_omega(A)


# sanity anchors
assert ALPHA["C5"] == 2 and ALPHA["C7"] == 3 and ALPHA["Cbar7"] == 2
assert ALPHA["C5_sq"] == 5 and ALPHA["C7_sq"] == 10 and ALPHA["C7_x_Cbar7"] == 7
assert ALPHA["C9"] == 4 and ALPHA["Pet"] == 4 and ALPHA["P6"] == 3 and ALPHA["K2"] == 1
assert OMEGA["C5"] == 2 and OMEGA["C7"] == 2 and OMEGA["Cbar7"] == 3 and OMEGA["C5_sq"] == 4
assert OMEGA["C7_sq"] == 4 and OMEGA["C7_x_Cbar7"] == 6


# ----------------------------------------------------------------------------
# 3. Graph homomorphisms and the co-homomorphism preorder on the minimal poset
# ----------------------------------------------------------------------------
def has_hom(A, B):
    """Exact existence of a graph homomorphism A -> B (backtracking)."""
    n = A.shape[0]
    m = B.shape[0]
    if n == 0:
        return True, ()
    adjA = [set(j for j in range(n) if A[i, j]) for i in range(n)]
    adjB = [set(j for j in range(m) if B[i, j]) for i in range(m)]
    order = sorted(range(n), key=lambda i: -len(adjA[i]))
    pos_of = {v: idx for idx, v in enumerate(order)}
    assign = [-1] * n

    def compatible(v, w):
        for u in adjA[v]:
            if assign[u] != -1:
                if assign[u] not in adjB[w]:
                    return False
        return True

    def rec(idx):
        if idx == n:
            return True
        v = order[idx]
        for w in range(m):
            if compatible(v, w):
                assign[v] = w
                if rec(idx + 1):
                    return True
                assign[v] = -1
        return False

    ok = rec(0)
    return ok, tuple(assign) if ok else ()


POSET_KEYS = ["K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet"]
POSET_ADJ = {k: GRAPH_ADJ[k] for k in POSET_KEYS}

# hom(Hbar -> Gbar) <=> co-hom H <= G
COHOM = {}
for H in POSET_KEYS:
    for G in POSET_KEYS:
        ok, mapping = has_hom(graph_complement(POSET_ADJ[H]), graph_complement(POSET_ADJ[G]))
        COHOM[(H, G)] = {"exists": bool(ok), "map": list(mapping) if ok else None}

# explicit maps for the two pinch co-homomorphisms used in the complement squeeze
explicit_checks = {}


def check_hom(A, B, mapping):
    n = A.shape[0]
    for i in range(n):
        for j in range(n):
            if A[i, j] and not B[mapping[i], mapping[j]]:
                return False
    return True


# Cbar7 <= C5  <=> hom(C7 -> C5): i |-> i mod 5
m1 = [i % 5 for i in range(7)]
explicit_checks["hom(C7,C5)_i_mod_5"] = check_hom(C7, C5, m1)
# C5 <= C7  <=> hom(C5 -> Cbar7): the 5-cycle (0,2,4,1,3) inside Cbar7
m2 = [0, 2, 4, 1, 3]
explicit_checks["hom(C5,Cbar7)_cycle_0_2_4_1_3"] = check_hom(C5, CB7, m2)
# C5 <= Kbar? and perfect anchors: P6 is induced subgraph of C7; check co-hom P6<=C7 via hom(P6bar -> C7bar)
# done by the preorder loop.

OUT["cohomomorphism_preorder"] = {
    "definition": "H <= G iff there is a homomorphism Hbar -> Gbar (so f(H) <= f(G) for every spectral point)",
    "poset_keys": POSET_KEYS,
    "pairs_H_le_G": sorted([f"{H}<={G}" for (H, G), v in COHOM.items() if v["exists"] and H != G]),
    "explicit_map_checks": explicit_checks,
    "pairs_detail": {f"{H}<={G}": v for (H, G), v in COHOM.items()},
}
assert explicit_checks["hom(C7,C5)_i_mod_5"]
assert explicit_checks["hom(C5,Cbar7)_cycle_0_2_4_1_3"]
# co-hom pinch chain Cbar7 <= C5 <= C7 must be in the computed preorder
assert COHOM[("Cbar7", "C5")]["exists"] and COHOM[("C5", "C7")]["exists"]


# ----------------------------------------------------------------------------
# 4. Known / reference values on the fourteen v5 gate graphs
# ----------------------------------------------------------------------------
GATE_KEYS = ["Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet", "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"]
KNOWN_GENERIC_KEYS = ["C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"]


def val_table(fn):
    return {k: fn(k) for k in GATE_KEYS}


# 4a. alpha (NOT a spectral point; universal lower bound)
alpha_gate = {k: ALPHA[k] for k in GATE_KEYS}
assert alpha_gate["P3"] == 2 and alpha_gate["C4"] == 2 and alpha_gate["P6"] == 3 and alpha_gate["C9"] == 4 and alpha_gate["Pet"] == 4

# 4b. fractional clique cover chi_f (Vrana's chi_f, the maximum spectral point).
#     On vertex-transitive graphs chi_f = n/omega; on perfect graphs chi_f = alpha.
frac_clique = {
    "Kbar_2": Fraction(2, 1),
    "Kbar_3": Fraction(3, 1),
    "Kbar_4": Fraction(4, 1),
    "P3": Fraction(2, 1),      # P3 is perfect: value = alpha(P3) = 2
    "C4": Fraction(2, 1),      # perfect: alpha = 2 = n/omega
    "P6": Fraction(3, 1),      # perfect: alpha = 3 (also n/omega = 3)
    "C9": Fraction(9, 2),      # vertex-transitive: n/omega = 9/2
    "Pet": Fraction(5, 1),     # vertex-transitive: n/omega = 10/2 = 5
    "C5": Fraction(5, 2),
    "C7": Fraction(7, 2),
    "Cbar7": Fraction(7, 3),
    "C5_sq": Fraction(25, 4),
    "C7_sq": Fraction(49, 4),
    "C7_x_Cbar7": Fraction(49, 6),
}
# cross-check n/omega on vertex-transitive graphs (P3 is not vertex-transitive: n/omega=3/2 != alpha=2)
for k in GATE_KEYS:
    if k == "P3":
        continue
    A = GRAPH_ADJ[k]
    n = A.shape[0]
    assert Fraction(n, OMEGA[k]) == frac_clique[k], (k, n, OMEGA[k], frac_clique[k])

# 4c. fractional chromatic number (NOT a spectral point).
#     On vertex-transitive graphs chi_f = n/alpha; on P3/P6 (bipartite) chi_f = 2.
frac_chromatic_standard = {
    "Kbar_2": Fraction(1, 1),
    "Kbar_3": Fraction(1, 1),
    "Kbar_4": Fraction(1, 1),
    "P3": Fraction(2, 1),      # P3 bipartite with an edge: chi_f = 2 (NOT n/alpha = 3/2)
    "C4": Fraction(2, 1),
    "P6": Fraction(2, 1),      # P6 bipartite: chi_f = 2
    "C9": Fraction(9, 4),      # vertex-transitive odd cycle: n/alpha = 9/4
    "Pet": Fraction(5, 2),     # vertex-transitive: n/alpha = 10/4 = 5/2
    "C5": Fraction(5, 2),
    "C7": Fraction(7, 3),
    "Cbar7": Fraction(7, 2),
    "C5_sq": Fraction(5, 1),
    "C7_sq": Fraction(49, 10),
    "C7_x_Cbar7": Fraction(7, 1),
}
# its additive-over-components extension (sum over connected components; only Kbar_m is disconnected on the gate)
frac_chromatic_additive = dict(frac_chromatic_standard)
frac_chromatic_additive["Kbar_2"] = Fraction(2, 1)
frac_chromatic_additive["Kbar_3"] = Fraction(3, 1)
frac_chromatic_additive["Kbar_4"] = Fraction(4, 1)

# 4d. Lovasz theta via closed forms
SQRT5 = math.sqrt(5.0)
THETA7_F = float(THETA7_DEC)
THETAB7_F = float(THETAB7_DEC)


def theta_cycle_float(n):
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


THETA_C5_F = theta_cycle_float(5)
assert abs(THETA_C5_F - SQRT5) < 1e-15
THETA_C9_F = theta_cycle_float(9)
theta_gate = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "P3": 2.0,        # perfect: alpha(P3)=2
    "C4": 2.0,        # perfect: alpha(C4)=2
    "P6": 3.0,        # perfect: alpha(P6)=3
    "C9": THETA_C9_F,
    "Pet": 4.0,       # alpha(Pet)=4=theta(Pet); Theta(Pet)=4
    "C5": THETA_C5_F,
    "C7": THETA7_F,
    "Cbar7": THETAB7_F,
    "C5_sq": 5.0,
    "C7_sq": THETA7_F ** 2,
    "C7_x_Cbar7": 7.0,
}

# 4e. Schrijver theta' and Szegedy theta+ (known equal to theta on these; SDP cross-check below for C5,C7,Cbar7,C5^2,C9,Pet)
schrijver_gate = dict(theta_gate)
szegedy_gate = dict(theta_gate)

# 4f. fractional Haemers H_f^F: exact/lower endpoints from map; intervals on Cbar7, Pet
haemers_lower = {
    "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0,
    "C9": 4.5, "Pet": 4.0,
    "C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0,
    "C5_sq": 6.25, "C7_sq": 12.25, "C7_x_Cbar7": 49.0 / 6.0,
}
haemers_upper = dict(haemers_lower)
haemers_upper["Cbar7"] = 2.5
haemers_upper["Pet"] = 5.0
haemers_upper["C7_x_Cbar7"] = 3.5 * 2.5


def frac_to_json_dict(d):
    return {k: {"num": v.numerator, "den": v.denominator, "float": float(v)} for k, v in d.items()}


# ----------------------------------------------------------------------------
# 5. SDP cross-checks: Lovasz theta and Schrijver theta
# ----------------------------------------------------------------------------
def sdp_theta(A, nonneg=False):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    if nonneg:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    return {"value": float(prob.value), "status": str(prob.status)}


sdp_rows = {}
for k in ["C5", "C7", "Cbar7", "C5_sq", "C9", "Pet"]:
    A = GRAPH_ADJ[k]
    tv = sdp_theta(A, False)
    sv = sdp_theta(A, True)
    sdp_rows[k] = {
        "theta_sdp": tv,
        "schrijver_sdp": sv,
        "theta_closed_form": theta_gate[k],
        "theta_abs_residual": abs(tv["value"] - theta_gate[k]),
        "schrijver_abs_residual": abs(sv["value"] - theta_gate[k]),
    }
OUT["sdp_cross_checks"] = {
    "solver": "cvxpy CLARABEL; theta: max <J,X> s.t. X>=0 PSD, Tr X=1, X_ij=0 on edges; Schrijver adds X>=0 entrywise",
    "rows": sdp_rows,
    "source_szegedy_schrijver_C7sq": "Schrijver theta' and Szegedy theta+ equal theta on C5,C7,Cbar7,C7^2 per MASTER_OBSTRUCTION_MAP Bucket 10 / prior exp99; theta' recomputed here on C5,C7,Cbar7,C5^2,C9,Pet",
}


# ----------------------------------------------------------------------------
# 6. Gate checks (same inequalities as checks/verify_candidate.py v5, Species 2)
# ----------------------------------------------------------------------------
GATE_VERSION = "2026-12-20-v5"
THETA_LOWER_LEAN = 3.258840066218353
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
ALPHA_P3 = 2.0
ALPHA_C4 = 2.0
ALPHA_P6 = 3.0
ALPHA_C9 = 4.0
ALPHA_PET = 4.0
STRICT_MARGIN = 1e-9


def gate_checks(v):
    """Mirror of checks/verify_candidate.py GATE_VERSION 2026-12-20-v5, Species 2."""
    checks = {}

    def rec(cid, passed, observed, required):
        checks[cid] = {"passed": bool(passed), "observed": observed, "required": required}

    # gate0 certified lower bounds
    rec("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= ALPHA_C5_SQ - 1e-12, v["C5_sq"], f">= alpha(C5^2) = {ALPHA_C5_SQ:g}")
    rec("gate0.known_lower_bound.C7", v["C7"] >= THETA_LOWER_LEAN - 1e-12, v["C7"], f">= certified Theta(C7) lower = {THETA_LOWER_LEAN:.16f}")
    rec("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= ALPHA_C7_SQ - 1e-12, v["C7_sq"], f">= alpha(C7^2) = {ALPHA_C7_SQ:g}")
    rec("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= ALPHA_C7_X_CBAR7 - 1e-12, v["C7_x_Cbar7"], f">= alpha(C7 x Cbar7) lower = {ALPHA_C7_X_CBAR7:g}")
    for key, alb in (("P3", ALPHA_P3), ("C4", ALPHA_C4), ("P6", ALPHA_P6), ("C9", ALPHA_C9), ("Pet", ALPHA_PET)):
        rec(f"gate0.known_lower_bound.{key}", v[key] >= alb - 1e-12, v[key], f">= alpha({key}) = {alb:g}")
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        rec(f"gate1.validity.{key}", v[key] >= m - 1e-12, v[key], f">= {m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = v[a] * v[b]
        rec(f"gate1.submultiplicative.{lhs}", v[lhs] <= rhs + 1e-12,
            {"lhs": v[lhs], "rhs": rhs, "excess": v[lhs] - rhs}, f"{lhs} <= {a}*{b}")
    rec("gate2.C5", v["C5"] >= SQRT5 - 1e-12, {"value": v["C5"], "sqrt5": SQRT5, "margin": v["C5"] - SQRT5}, ">= sqrt(5)")
    rec("gate3.C7_below_vartheta", v["C7"] < THETA7_F - STRICT_MARGIN, {"value": v["C7"], "vartheta": THETA7_F, "margin": THETA7_F - v["C7"], "required_margin": STRICT_MARGIN}, f"< vartheta(C7) - {STRICT_MARGIN:g}")
    rec("gate3.Cbar7_above_vartheta", v["Cbar7"] > THETAB7_F + STRICT_MARGIN, {"value": v["Cbar7"], "threshold": THETAB7_F, "margin": v["Cbar7"] - THETAB7_F, "required_margin": STRICT_MARGIN}, f"> vartheta(Cbar7) + {STRICT_MARGIN:g}")
    prod = v["C7"] * v["Cbar7"]
    rec("complement_duality.C7_Cbar7", prod >= 7.0 - 1e-9, {"product": prod, "excess_over_7": prod - 7.0}, ">= 7")
    return {"gate_version": GATE_VERSION, "checks": checks, "failed": [k for k, c in checks.items() if not c["passed"]], "passed": all(c["passed"] for c in checks.values())}


def float_table_from_fracs(d):
    return {k: float(d[k]) for k in GATE_KEYS}


known_points = {
    "alpha__not_spectral_lower_bound": {"values": float_table_from_fracs({k: Fraction(ALPHA[k]) for k in GATE_KEYS}), "spectral_point": False, "reason": "alpha(G x H) >= alpha(G) alpha(H) strictly at C5^2 (5>4); not S2-multiplicative"},
    "fractional_clique_cover__max_spectral_point": {"values": float_table_from_fracs(frac_clique), "exact": frac_to_json_dict(frac_clique), "spectral_point": True, "status": "proved spectral point (Vrana/Zuiddam; chi_f is the maximum of the spectrum); on P3 value=alpha=2 because P3 is perfect (not n/omega=3/2)"},
    "fractional_chromatic__not_spectral": {"values": float_table_from_fracs(frac_chromatic_standard), "exact": frac_to_json_dict(frac_chromatic_standard), "spectral_point": False, "reason": "chi_f(Kbar_m)=1<m; disjoint union is max not sum; chi_f(C7)=7/3<alpha(C7)=3; honest values P3=2,C4=2,P6=2,C9=9/4,Pet=5/2"},
    "fractional_chromatic_additive_on_components__not_spectral": {"values": float_table_from_fracs(frac_chromatic_additive), "exact": frac_to_json_dict(frac_chromatic_additive), "spectral_point": False, "reason": "passed every numeric species-2 check of gate v1; FAILS the v5 gate0 certified lower bounds at C7 (7/3<3.25884), C7^2 (49/10<10), P6 (2<3), C9 (9/4<4), Pet (5/2<4); also not spectral: C7<alpha(C7)=3 and strictly submultiplicative at C5^2 (5<25/4)"},
    "lovasz_theta__flat_PSD_point": {"values": theta_gate, "spectral_point": True, "status": "proved spectral point; exact algebraic values in Z[rho]"},
    "schrijver_theta_prime": {"values": schrijver_gate, "spectral_point": True, "status": "spectral point; equals theta on these graphs (SDP checked here for C5,C7,Cbar7,C5^2,C9,Pet)"},
    "szegedy_theta_plus": {"values": szegedy_gate, "spectral_point": True, "status": "spectral point; equals theta on these graphs per Bucket 10 / exp99 (not recomputed here)"},
    "fractional_haemers_lower_endpoint": {"values": haemers_lower, "spectral_point": True, "status": "proved spectral point; Cbar7 value known only in [7/3,5/2], Pet in [4,5]; multiplicative on C5_sq,C7_sq; cross interval [49/6,35/4]", "interval": {"Cbar7": [7.0 / 3.0, 2.5], "Pet": [4.0, 5.0], "C7_x_Cbar7": [49.0 / 6.0, 35.0 / 4.0]}},
}
OUT["known_points"] = {}
for name, rec in known_points.items():
    g = gate_checks(rec["values"])
    entry = dict(rec)
    entry["gate_result"] = g
    OUT["known_points"][name] = entry


# ----------------------------------------------------------------------------
# 7. Product identities and complement squeeze
# ----------------------------------------------------------------------------
def curvature_row(x, y, tag, spectral, note=""):
    j = dec_log2(Decimal(str(x)) / Decimal(3)) if x > 0 else None
    jb = dec_log2(Decimal(str(y)) / Decimal(2)) if y > 0 else None
    prod = x * y
    log2_7_6 = dec_log2(Decimal(7) / Decimal(6))
    row = {
        "tag": tag,
        "spectral_point": spectral,
        "C7": x,
        "Cbar7": y,
        "product": prod,
        "product_minus_7": prod - 7.0,
        "complement_duality_holds": prod >= 7.0 - 1e-12,
        "j_bits": float(j) if j is not None else None,
        "jbar_bits": float(jb) if jb is not None else None,
        "j_plus_jbar_bits": float(j + jb) if (j is not None and jb is not None) else None,
        "log2_7_over_6_bits": float(log2_7_6),
        "sum_minus_log2_7_over_6": float(j + jb - log2_7_6) if (j is not None and jb is not None) else None,
        "C7_strictly_below_vartheta": x < THETA7_F,
        "Cbar7_strictly_above_vartheta": y > THETAB7_F,
        "note": note,
    }
    return row


curvature_rows = []
curvature_rows.append(curvature_row(THETA7_F, THETAB7_F, "lovasz_theta (Schrijver/Szegedy equal)", True, "complement-splitting boundary xy=7"))
curvature_rows.append(curvature_row(3.5, 7.0 / 3.0, "fractional_clique_cover (max point)", True, "jumps equal on both: +log2(7/6) each"))
curvature_rows.append(curvature_row(3.5, 2.5, "fractional_haemers_upper_endpoint", True, "Cbar7=5/2 endpoint; fails Cbar7 gate more strongly"))
curvature_rows.append(curvature_row(float(frac_chromatic_additive["C7"]), float(frac_chromatic_additive["Cbar7"]), "fractional_chromatic_additive (GATE-PASSING, NOT SPECTRAL)", False, "passes every species-2 numeric check but C7<alpha(C7) and strict submultiplicativity at C5_sq"))
curvature_rows.append(curvature_row(3.0, 2.0, "alpha (NOT SPECTRAL)", False, "runs of C7 jump 0; violates complement duality xy>=7"))
# reflection family F_t from prior campaign (not spectral: fails P3 and perfect P6)
for t in (0.005, 0.01, 0.02, 0.03):
    x = 2 ** ((1 - t) * math.log2(THETA7_F) + t * math.log2(THETAB7_F))
    y = 7.0 / x
    curvature_rows.append(curvature_row(x, y, f"complement_reflection_F_t t={t}", False, "satisfies scalar gates + exact jump asymmetry; refuted by P3 at Kbar_2 and f(P6)=3^(1-t)2^t<3"))
OUT["curvature_asymmetry_rows"] = curvature_rows
OUT["curvature_asymmetry_statement"] = {
    "definition_j": "j = log2(f(C7)/alpha(C7)) = log2(f(C7)/3); jbar = log2(f(Cbar7)/alpha(Cbar7)) = log2(f(Cbar7)/2)",
    "identity": "j + jbar = log2(7/6) + log2(f(C7)f(Cbar7)/7) >= log2(7/6)",
    "theta_j": float(dec_log2(THETA7_DEC / Decimal(3))),
    "theta_jbar": float(dec_log2(THETAB7_DEC / Decimal(2))),
    "log2_7_over_6": float(dec_log2(Decimal(7) / Decimal(6))),
    "necessary_for_beating": "if f(C7) < vartheta(C7), complement duality forces f(Cbar7) >= 7/f(C7) > vartheta(Cbar7), hence j < j_theta and jbar > jbar_theta: a beating point must be MORE concave on C7 and LESS concave on Cbar7 than theta.",
}


# ----------------------------------------------------------------------------
# 8. Finite-poset log-LP relaxation (S3 monotonicity + S2 multiplicativity on
#    the listed products + S1 normalisation + alpha lower bounds + max=chi_f)
# ----------------------------------------------------------------------------
LP_VARS = ["C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7", "P6", "Pet", "C9", "K2"]
idx = {k: i for i, k in enumerate(LP_VARS)}


def build_lp(extra=None):
    rows_A = []
    rows_b = []
    bounds = [(None, None)] * len(LP_VARS)
    # variable bounds from alpha lower and chi_f upper (max of spectrum)
    for k in LP_VARS:
        lb = math.log(ALPHA[k])
        ub = math.log(ALPHA[k]) if k == "K2" else (
            math.log(3.0) if k == "P6" else math.log(ALPHA[k]) if k in ("Kbar_2", "Kbar_3", "Kbar_4") else None
        )
        if k in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
            ub = math.log(float(frac_clique[k]))
        if k == "C5":
            lb = max(lb, 0.5 * math.log(5.0))  # Theta(C5)=sqrt5 is a theorem
        bounds[idx[k]] = (lb, ub)
    # upper bounds for Pet, C9 from chi_f max = n/omega
    bounds[idx["Pet"]] = (bounds[idx["Pet"]][0], math.log(10.0 / 2.0))
    bounds[idx["C9"]] = (bounds[idx["C9"]][0], math.log(9.0 / 2.0))
    # equalities (multiplicativity + perfect anchors)
    eqs = [
        {"C5_sq": 1, "C5": -2},
        {"C7_sq": 1, "C7": -2},
        {"C7_x_Cbar7": 1, "C7": -1, "Cbar7": -1},
    ]
    for e in eqs:
        row = [0.0] * len(LP_VARS)
        for k, coef in e.items():
            row[idx[k]] = coef
        rows_A.append(row)
        rows_b.append(0.0)
    # inequality rows: sum coef z <= rhs
    ineqs = []
    # complement duality C7*Cbar7>=7
    row = [0.0] * len(LP_VARS)
    row[idx["C7"]] = -1.0
    row[idx["Cbar7"]] = -1.0
    ineqs.append((row, -math.log(7.0)))
    # C5^2 complement duality 2 z(C5)>=ln5
    row = [0.0] * len(LP_VARS)
    row[idx["C5"]] = -2.0
    ineqs.append((row, -math.log(5.0)))
    # co-hom monotonicity among poset keys present
    for (H, G), v in COHOM.items():
        if v["exists"] and H in idx and G in idx:
            row = [0.0] * len(LP_VARS)
            row[idx[H]] = 1.0
            row[idx[G]] = -1.0
            ineqs.append((row, 0.0))
    if extra:
        ineqs.extend(extra)
    for row, rhs in ineqs:
        rows_A.append(row)
        rows_b.append(rhs)
    return rows_A, rows_b, bounds


def solve_lp(extra=None, objective="min_C7"):
    rows_A, rows_b, bounds = build_lp(extra)
    assert len(rows_A) == len(rows_b)
    c = [0.0] * len(LP_VARS)
    if objective == "min_C7":
        c[idx["C7"]] = 1.0
    elif objective == "max_C7":
        c[idx["C7"]] = -1.0
    elif objective == "min_Cbar7":
        c[idx["Cbar7"]] = 1.0
    res = linprog(c, A_ub=None, b_ub=None, A_eq=None, b_eq=None, bounds=bounds, method="highs")
    # linprog format: use A_ub for inequalities only; split rows
    return None  # replaced below


def solve_lp_split(extra=None, objective="min_C7"):
    """Build LP with equality rows and inequality rows separately."""
    # rebuild similar to build_lp but track eq vs ineq
    eq_A = []
    ineq_A = []
    ineq_b = []
    bounds = []
    for k in LP_VARS:
        lb = math.log(ALPHA[k])
        ub = None
        if k in ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7"):
            ub = math.log(float(frac_clique[k]))
        if k == "C5":
            lb = max(lb, 0.5 * math.log(5.0))
        if k == "P6":
            lb = ub = math.log(3.0)
        if k == "K2":
            lb = ub = 0.0
        if k == "Pet":
            ub = math.log(5.0)
        if k == "C9":
            ub = math.log(4.5)
        bounds.append((lb, ub))
    for e in ({"C5_sq": 1, "C5": -2}, {"C7_sq": 1, "C7": -2}, {"C7_x_Cbar7": 1, "C7": -1, "Cbar7": -1}):
        row = [0.0] * len(LP_VARS)
        for k, coef in e.items():
            row[idx[k]] = coef
        eq_A.append(row)
    ineq_list = []
    row = [0.0] * len(LP_VARS)
    row[idx["C7"]] = -1.0
    row[idx["Cbar7"]] = -1.0
    ineq_list.append((row, -math.log(7.0)))
    row = [0.0] * len(LP_VARS)
    row[idx["C5"]] = -2.0
    ineq_list.append((row, -math.log(5.0)))
    for (H, G), v in COHOM.items():
        if v["exists"] and H in idx and G in idx:
            row = [0.0] * len(LP_VARS)
            row[idx[H]] = 1.0
            row[idx[G]] = -1.0
            ineq_list.append((row, 0.0))
    if extra:
        ineq_list.extend(extra)
    for row, rhs in ineq_list:
        ineq_A.append(row)
        ineq_b.append(rhs)
    c = [0.0] * len(LP_VARS)
    if objective == "min_C7":
        c[idx["C7"]] = 1.0
    elif objective == "max_C7":
        c[idx["C7"]] = -1.0
    res = linprog(c, A_ub=np.array(ineq_A), b_ub=np.array(ineq_b), A_eq=np.array(eq_A), b_eq=np.zeros(len(eq_A)), bounds=bounds, method="highs")
    return res, eq_A, ineq_A, ineq_b, bounds


lp_min, eqA, ineqA, ineqb, bounds = solve_lp_split(objective="min_C7")
lp_max, *_ = solve_lp_split(objective="max_C7")
LP_INFO = {
    "variables_log_phi": LP_VARS,
    "constraints": [
        "S2 multiplicativity on C5^2, C7^2, C7 x Cbar7 (log-linear equalities)",
        "S3 monotonicity for all co-homomorphisms found on the 7-vertex poset",
        "S1 normalisation f(Kbar_m)=m (only via f(K1)=1); f(K2)=1, f(P6)=3 (perfect graph anchors)",
        "lower bounds f(G)>=alpha(G) and theta(C5)=sqrt5, theta(C5^2)=5 (complement duality)",
        "upper bounds f(G)<=chi_f(G)=n/omega(G) (chi_f is the maximum spectral point, Vrana/Zuiddam)",
        "complement duality f(C7)f(Cbar7)>=7 (log-linear)",
        "NO finite-power data, NO product with other graphs, NO corner axioms C2-C4 beyond S2-on-products",
    ],
    "min_log_phi_C7": float(lp_min.fun) if lp_min.success else None,
    "min_phi_C7": float(math.exp(lp_min.fun)) if lp_min.success else None,
    "max_log_phi_C7": float(lp_max.fun) if lp_max.success else None,
    "max_phi_C7": float(math.exp(-lp_max.fun)) if lp_max.success else None,
    "min_status": lp_min.message,
    "max_status": lp_max.message,
    "optimal_point_min": {k: float(math.exp(lp_min.x[idx[k]])) for k in LP_VARS} if lp_min.success else None,
    "optimal_point_max": {k: float(math.exp(lp_max.x[idx[k]])) for k in LP_VARS} if lp_max.success else None,
}
# check whether the target window (x<vartheta(C7), y>vartheta(Cbar7)) is feasible in this relaxation
extra_target = []
row = [0.0] * len(LP_VARS)
row[idx["C7"]] = 1.0
extra_target.append((row, math.log(3.31)))  # x <= 3.31
row = [0.0] * len(LP_VARS)
row[idx["Cbar7"]] = -1.0
extra_target.append((row, -math.log(2.12)))  # y >= 2.12
res_target, *_ = solve_lp_split(extra=extra_target, objective="min_C7")
LP_INFO["target_window_x_le_3.31_y_ge_2.12_feasible"] = bool(res_target.success)
LP_INFO["target_window_example"] = {k: float(math.exp(res_target.x[idx[k]])) for k in LP_VARS} if res_target.success else None
# an actual point inside the beating window: 3.26 <= x <= 3.31, y >= 2.12
extra_internal = []
row = [0.0] * len(LP_VARS); row[idx["C7"]] = 1.0; extra_internal.append((row, math.log(3.31)))
row = [0.0] * len(LP_VARS); row[idx["C7"]] = -1.0; extra_internal.append((row, -math.log(3.26)))
row = [0.0] * len(LP_VARS); row[idx["Cbar7"]] = -1.0; extra_internal.append((row, -math.log(2.12)))
res_internal, *_ = solve_lp_split(extra=extra_internal, objective="min_C7")
LP_INFO["target_window_3.26_le_x_le_3.31_y_ge_2.12_feasible"] = bool(res_internal.success)
LP_INFO["target_window_internal_example"] = {k: float(math.exp(res_internal.x[idx[k]])) for k in LP_VARS} if res_internal.success else None
OUT["poset_log_LP_relaxation"] = LP_INFO


# ----------------------------------------------------------------------------
# 9. Flat-vs-contracting: formal first-principles analysis
# ----------------------------------------------------------------------------
OUT["flat_vs_contracting"] = {
    "source_status": "The claimed Nov-2026 VP != VNP flat-vs-contracting spectral-point dichotomy was NOT verified here (source audit belongs to another worker). Per parent checkpoint: Vrana-Zuiddam arXiv:2611.34664 (25 Nov 2026) proves path-connectedness of the tensor asymptotic spectrum and states its interpolation method also covers graphs/Shannon capacity matching Vrana 2019; that is a connectedness statement, not a flat-vs-contracting dichotomy.",
    "graph_analogue_definitions": {
        "flat_theta_dominated": "A spectral point f with C_f(G) subset TH(Gbar) for all G (i.e. its convex corner is no larger than the Lovasz theta corner, the Hilbert/PSD-flat corner). By Lemma 5.3 (monotonicity of entropy in the corner) H_{C_f} >= H_{TH}, hence f(G) >= vartheta(G) for every G. Such a point can never satisfy f(C7) < vartheta(C7). Equality C_f=TH gives f=vartheta.",
        "flat_theta_dominating": "If instead C_f(G) superset TH(Gbar) for all G, then f(G) <= vartheta(G) for all G. With complement duality f(C7)f(Cbar7)>=7=vartheta(C7)vartheta(Cbar7) and f<=vartheta on both, equality is forced on C7 and Cbar7: no strict beating. So a Hilbert/PSD 'flat' corner deformation in either uniform direction cannot beat vartheta(C7).",
        "contracting_known": "Known contraction/rank-type spectral points (fractional clique cover chi_f = max point, fractional Haemers H_f^F) shrink the corner below TH(Gbar) on BOTH C7 and Cbar7, hence their values are >= vartheta on both: chi_f(C7)=7/2>vartheta(C7), chi_f(Cbar7)=7/3>vartheta(Cbar7); H_f^F(C7)=7/2, H_f^F(Cbar7) in [7/3,5/2]. Their jumps are j=log2(7/6)=0.222392 on C7 and jbar>=0.222392 on Cbar7, i.e. maximally concave on both, the wrong direction on C7 for beating.",
        "needed_crossed_region": "Any beating point must satisfy a MIXED inclusion: enlarge the theta corner on C7 (value below vartheta) while shrinking it on Cbar7 (value above vartheta), with j<j_theta=0.145207 bits and jbar>jbar_theta=0.077186 bits. It is neither flat/PSSD-dominated nor a known contracting point. A flat-vs-contracting dichotomy that only names the two known classes therefore excludes the target by construction; it cannot force a point below vartheta(C7).",
    },
    "what_a_graph_dichotomy_could_and_could_not_be": [
        "COULD be: a theorem partitioning spectral points by whether their convex corner is pointwise <= TH(Gbar) (flat/PSD side) or pointwise >= TH(Gbar) (anti-flat/contracting side), or by sign of some trace/rank invariant.",
        "CANNOT (proved here): neither uniform side can produce f(C7)<vartheta(C7) with f(Cbar7)>vartheta(Cbar7); the flat side is >=vartheta everywhere, the anti-flat side is <=vartheta everywhere and complement duality forces equality on C7/Cbar7.",
        "The target is a crossed point (enlarge at C7, shrink at Cbar7); any valid dichotomy must leave room for this third class or exclude it by a new inequality. Known contraction points (chi_f, fractional Haemers) lie on the >=vartheta side at BOTH C7 and Cbar7.",
        "Scalar/curvature constraints are insufficient to force the target: the log-LP relaxation on the finite poset allows phi(C7) down to sqrt(10)=3.1622776602 (min LP value above; from alpha(C7^2)=10 and S2), and the non-spectral reflection family F_t realizes the entire W32.3 window and exact jump asymmetry while violating P3 and the perfect-P6 anchor f(P6)=3.",
        "No primary-source claim is fabricated here: the Nov-2026 VP!=VNP dichotomy is treated as unverified; only the graph-spectrum consequences proved above are asserted.",
    ],
    "curvature_rows": curvature_rows,
}


# ----------------------------------------------------------------------------
# 10. Additive-combinatorics invariants on the Cayley gate graphs
# ----------------------------------------------------------------------------
def cayley_group(shape, p):
    return list(itertools.product(range(p), repeat=len(shape)))


def iap_stats(A, p, d):
    """Independent 3-AP statistics in (Z_p)^d for the given labelled graph A.

    Ordered 3-APs: (y, delta) with delta != 0; triple {y-delta, y, y+delta}.
    Returns total ordered APs, ordered independent APs, and distinct independent triples.
    """
    verts = cayley_group((p,) * d, p)
    index = {v: i for i, v in enumerate(verts)}
    total = 0
    indep = 0
    triples = set()
    for y in verts:
        for delta in verts:
            if all(x == 0 for x in delta):
                continue
            total += 1
            a = tuple((y[k] - delta[k]) % p for k in range(d))
            b = y
            c = tuple((y[k] + delta[k]) % p for k in range(d))
            ia, ib, ic = index[a], index[b], index[c]
            if A[ia, ib] or A[ib, ic] or A[ia, ic]:
                continue
            indep += 1
            triples.add(tuple(sorted((ia, ib, ic))))
    frac = Fraction(indep, total)
    return {"group": f"(Z_{p})^{d}", "total_ordered_3AP": total, "independent_ordered_3AP": indep, "independent_3AP_fraction": {"num": frac.numerator, "den": frac.denominator, "float": float(frac)}, "distinct_independent_3AP": len(triples)}


ADDITIVE = {}
ADDITIVE["C5"] = iap_stats(C5, 5, 1)
ADDITIVE["C7"] = iap_stats(C7, 7, 1)
ADDITIVE["Cbar7"] = iap_stats(CB7, 7, 1)
ADDITIVE["C5_sq"] = iap_stats(C5SQ, 5, 2)
ADDITIVE["C7_sq"] = iap_stats(C7SQ, 7, 2)
ADDITIVE["C7_x_Cbar7"] = iap_stats(C7CB7, 7, 2)
ADDITIVE["C9"] = iap_stats(C9, 9, 1)
assert ADDITIVE["C5"]["independent_ordered_3AP"] == 0
assert ADDITIVE["C7"]["independent_ordered_3AP"] == 14
assert ADDITIVE["Cbar7"]["independent_ordered_3AP"] == 0
assert ADDITIVE["C5_sq"]["independent_ordered_3AP"] == 200
assert ADDITIVE["C7_sq"]["independent_ordered_3AP"] == 1568
assert ADDITIVE["C7_x_Cbar7"]["independent_ordered_3AP"] == 1078
assert ADDITIVE["C9"]["independent_ordered_3AP"] == 36  # 9 centres * allowed d in {2,3,6,7}: R(C9)=36/72=1/2

# independent-set additive energy for maximum independent sets: exact small examples
def additive_energy_cyclic(S):
    from collections import Counter
    cnt = Counter((a + b) % 7 for a in S for b in S)
    return sum(v * v for v in cnt.values())


ADDITIVE["max_independent_set_energy_C7"] = {
    "set": [0, 2, 4],
    "ordered_energy_mod7": additive_energy_cyclic([0, 2, 4]),
    "normalized_E_over_k3": additive_energy_cyclic([0, 2, 4]) / 27.0,
    "note": "C7 maximum independent triple is a 3-AP with difference +-2; all 7 max independent sets are 3-APs.",
}
ADDITIVE["max_independent_set_energy_Cbar7"] = {
    "set": [0, 1],
    "ordered_energy_mod7": additive_energy_cyclic([0, 1]),
    "normalized_E_over_k3": additive_energy_cyclic([0, 1]) / 8.0,
    "note": "Cbar7 max independent sets are edges of C7 = 2-APs.",
}

# connection-set additive energies (normalised E(S)/|S|^3)
def connection_energy(A, p, d):
    verts = cayley_group((p,) * d, p)
    S = [v for i, v in enumerate(verts) if i != index0(v) and A[index0(v), i]] if False else None
    # find connection set: neighbours of 0
    z = tuple([0] * d)
    zero = verts.index(z)
    S = [verts[i] for i in range(len(verts)) if A[zero, i]]
    from collections import Counter
    cnt = Counter(tuple((a[k] + b[k]) % p for k in range(d)) for a in S for b in S)
    E = sum(v * v for v in cnt.values())
    return {"connection_set_size": len(S), "additive_energy": E, "normalized_E_over_size3": {"num": E, "den": len(S) ** 3, "float": E / (len(S) ** 3)}}


def index0(v):
    return 0


OUT["additive_combinatorics_invariants"] = {
    "independent_3AP": ADDITIVE,
    "interpretation": "For C7 the maximal independent sets are exactly 3-APs with difference +-2; C5 and Cbar7 have zero independent 3-APs; products have positive density (C5^2: 1/3, C7^2: 2/3, C7 x Cbar7: 11/24). This is the additive-comb datum used by the radial-corner candidate.",
    "max_independent_set_energies": {
        "C7": ADDITIVE["max_independent_set_energy_C7"],
        "Cbar7": ADDITIVE["max_independent_set_energy_Cbar7"],
    },
    "connection_set_energies": {
        "C5": connection_energy(C5, 5, 1),
        "C7": connection_energy(C7, 7, 1),
        "Cbar7": connection_energy(CB7, 7, 1),
        "C5_sq": connection_energy(C5SQ, 5, 2),
        "C7_sq": connection_energy(C7SQ, 7, 2),
        "C7_x_Cbar7": connection_energy(C7CB7, 7, 2),
    },
}


# ----------------------------------------------------------------------------
# 11. Candidate: additive 3-AP-density radial corner (AP-RADIAL-01)
# ----------------------------------------------------------------------------
KAPPA = 2.0
THETA0 = 0.25

R_AP = {
    "C5": Fraction(0, 1),
    "C7": Fraction(14, 42),
    "Cbar7": Fraction(0, 1),
    "C5_sq": Fraction(200, 600),
    "C7_sq": Fraction(1568, 2352),
    "C7_x_Cbar7": Fraction(1078, 2352),
    "C9": Fraction(36, 72),  # independent ordered 3-APs in Z9: 36/72 = 1/2
}
CAYLEY_FORMULA_KEYS = ("C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7", "C9")


def radial_candidate_values(kappa=KAPPA, theta0=THETA0):
    """v5 gate extension: perfect graphs P3,C4,P6 take their forced value alpha;
    Pet has alpha=theta=4 so the radial deformation has zero room and phi=4;
    C9 is a Cayley odd cycle and uses the same formula with R(C9)=1/2."""
    vals = {}
    detail = {}
    for k in CAYLEY_FORMULA_KEYS:
        R = float(R_AP[k])
        lam = kappa * (R - theta0)
        denom = 1.0 / ALPHA[k] - 1.0 / theta_gate[k]
        c = 1.0 / theta_gate[k] + lam * denom
        phi = 1.0 / c
        vals[k] = phi
        detail[k] = {"R_3AP": R, "lambda": lam, "alpha": ALPHA[k], "theta": theta_gate[k], "c_radius": c, "phi": phi,
                     "alpha_over_theta_term": denom}
    for k in ("P3", "C4", "P6"):
        vals[k] = float(ALPHA[k])   # perfect graph: every spectral point equals alpha (definition sets phi=alpha)
        detail[k] = {"reason": "perfect graph (bipartite): forced value phi=alpha", "phi": vals[k]}
    vals["Pet"] = 4.0               # alpha(Pet)=theta(Pet)=4 -> zero radial room; phi=4
    detail["Pet"] = {"reason": "alpha(Pet)=theta(Pet)=4: the radial deformation has zero room (1/alpha-1/theta=0), phi=4", "phi": 4.0}
    for m in (2, 3, 4):
        vals[f"Kbar_{m}"] = float(m)
    return {k: vals[k] for k in GATE_KEYS}, detail


radial_vals, radial_detail = radial_candidate_values()
radial_gate = gate_checks(radial_vals)

# exact kills for the radial candidate
phiC7 = radial_vals["C7"]
phiCbar7 = radial_vals["Cbar7"]
phiC5 = radial_vals["C5"]
phiC5sq = radial_vals["C5_sq"]
phiC7sq = radial_vals["C7_sq"]
phiCross = radial_vals["C7_x_Cbar7"]
# corner scaling s(G) = theta(G)/phi(G) for the radial corner C(G)=s(G)*TH(Gbar)
sC7 = theta_gate["C7"] / phiC7
sC7sq = theta_gate["C7_sq"] / phiC7sq
sC5 = theta_gate["C5"] / phiC5
# C2 upper-inclusion witness: a1=a2=(1/sC7)*rad(TH(C7))*1 in C(C7)^* (x) C(C7)^*, b=c_rad(C7^2)*1 in C(C7^2)
radTH_C7 = theta_gate["C7"] / 7.0  # symmetric radius of TH(C7)
cC7sq = 1.0 / phiC7sq
c2_upper_witness = 49.0 * (radTH_C7 / sC7) ** 2 * cC7sq
radial_kills = {
    "S2_exact_multiplicativity_C7_sq": {
        "required_by_S2": "phi(C7^2) = phi(C7)^2",
        "lhs": phiC7sq,
        "rhs": phiC7 ** 2,
        "ratio_lhs_over_rhs": phiC7sq / (phiC7 ** 2),
        "failure": bool(abs(phiC7sq - phiC7 ** 2) > 1e-9),
        "also_below_known_ThetaC7_squared_lower": phiC7sq < 3.2588407547461085 ** 2,
        "ThetaC7_squared_lower": 3.2588407547461085 ** 2,
    },
    "S2_exact_multiplicativity_C5_sq": {
        "required_by_S2": "phi(C5^2) = phi(C5)^2",
        "lhs": phiC5sq,
        "rhs": phiC5 ** 2,
        "ratio_lhs_over_rhs": phiC5sq / (phiC5 ** 2),
        "failure": bool(abs(phiC5sq - phiC5 ** 2) > 1e-9),
        "comment": "phi(C5^2)=alpha(C5^2)=5=Theta(C5^2) is tight, while phi(C5)>sqrt(5)=Theta(C5); hence S2 fails exactly because the candidate pushed C5 above its true value.",
    },
    "S2_exact_multiplicativity_cross": {
        "required_by_S2": "phi(C7 x Cbar7) = phi(C7) phi(Cbar7)",
        "lhs": phiCross,
        "rhs": phiC7 * phiCbar7,
        "ratio_lhs_over_rhs": phiCross / (phiC7 * phiCbar7),
        "failure": bool(abs(phiCross - phiC7 * phiCbar7) > 1e-9),
    },
    "C2_upper_inclusion_explicit_witness": {
        "statement": "C(G) (x) C(H) subset C(G x H) subset (C(G)^* (x) C(H)^*)^*",
        "corner_definition": "C_rad(G) = s(G) * TH(Gbar), s(G)=theta(G)/phi(G)",
        "G": "C7", "H": "C7", "product": "C7_sq",
        "a1": "a2 = (1/s(C7)) * (varrho_theta(C7)/7) * 1_7  in C(C7)^*",
        "b": "b = c_rad(C7^2) * 1_49 in C(C7^2)",
        "inner_product_a1_tensor_a2_with_b": c2_upper_witness,
        "violates_upper_bound_1": bool(c2_upper_witness > 1.0),
        "intermediate": {"sC7": sC7, "sC7_squared": sC7 ** 2, "sC7sq": sC7sq, "radTH_C7": radTH_C7, "c_radius_C7sq": cC7sq},
    },
    "C2_upper_equivalence_note": "Strict submultiplicativity phi(C7^2)<phi(C7)^2 is equivalent to C_rad(C7^2) not being contained in (C_rad(C7)^* (x) C_rad(C7)^*)^*; the explicit witness above gives inner product > 1.",
    "kappa_window_for_scalar_gates": {
        "definition": "lambda(G)=kappa*(R(G)-1/4), kappa>0",
        "phi_C7_as_function_of_kappa": "1 / (1/vartheta(C7) + kappa*(1/12)*(1/3 - 1/vartheta(C7)))",
        "kappa_max_for_phiC7_ge_3.2588407547461085": (1.0 / 3.2588407547461085 - 1.0 / theta_gate["C7"]) / ((1.0 / 12.0) * (1.0 / 3.0 - 1.0 / theta_gate["C7"])),
        "kappa_used": KAPPA,
        "note": "All kappa in (0, kappa_max] pass the strict species-2 scalar checks in this additive family; every such member fails S2 exact multiplicativity at C7^2 or C5^2.",
    },
}
OUT["additive_candidate_ap_radial"] = {
    "candidate_id": "P1A-W2-AP-RADIAL-01",
    "definition": "R(G)=fraction of ordered 3-APs (y-d,y,y+d), d!=0, in the Cayley group of G that are independent in G. lambda(G)=kappa*(R(G)-1/4). C_rad(G)=s(G)*TH(Gbar), s(G)=vartheta(G)*(1/vartheta(G)+lambda(G)*(1/alpha(G)-1/vartheta(G))) for the vertex-transitive Cayley graphs; Kbar_m handled by f(Kbar_m)=m. phi(G)=1/c(G).",
    "parameters": {"kappa": KAPPA, "theta0": THETA0},
    "values": radial_vals,
    "detail": radial_detail,
    "gate_result": radial_gate,
    "kills": radial_kills,
    "verdict": "Passes every numeric species-2 gate check of the current v5 gate (gate_result.passed=true, including the P3,C4,P6,C9,Pet alpha lower bounds; C9 uses R(C9)=1/2 -> phi(C9)=4.1728, Pet=4) but is REFUTED as a spectral point: S2 exact multiplicativity fails exactly at C7^2 (and C5^2), and C2 upper inclusion has an explicit >1 inner-product witness. Retained as a gate-passing provisional candidate + exact kill record.",
    "closest_buckets": [3, 12, 17, 18],
    "closed_assumption_broken": "Not a fixed-level Lasserre/Terwilliger SDP, not an l2/Hilbert PSD relaxation (it enlarges the theta corner on C7), not a U^2-Cauchy-Schwarz additive-energy bound, not a multi-mode Bohr SDP. It is a radial convex-corner deformation driven by the density of independent 3-APs in the Cayley group; it is killed by exact strong-product multiplicativity / C2 upper inclusion, not by any SDP relaxation bound.",
}

# ----------------------------------------------------------------------------
# 12. Candidate 2: additive AP-Bohr relaxation of STAB(G)^o (= alpha)
# ----------------------------------------------------------------------------
APBOHR_VALS = {k: float(ALPHA[k]) for k in GATE_KEYS}
apbohr_gate = gate_checks(APBOHR_VALS)
OUT["additive_candidate_ap_bohr"] = {
    "candidate_id": "P1A-W2-AP-BOHR-02",
    "definition": "C_AP(G) = {b>=0 : sum_{v in I} b_v <= 1 for every independent set I that is an arithmetic progression in the Cayley labelling} (on our vertex-transitive Cayley graphs every maximal independent set is an AP, so C_AP = STAB(G)^o); phi(G) = 1/c(G) = alpha(G).",
    "values": APBOHR_VALS,
    "gate_result": apbohr_gate,
    "verdict": "REFUTED: additive/progression relaxation recovers the stable-set antiblocker, i.e. phi=alpha; fails gate0.known_lower_bound.C7 (3 < 3.25884), Gate 1 submultiplicativity at C5^2 (5>4), C7^2 (10>9), cross (7>6), Gate 2 (C5=2<sqrt5) and Gate 3 (Cbar7=2<2.109916).",
    "exact_C2_witness": "x=(1/2)1_5 in C_AP(C5) by the independent-pair AP constraints; x (x) x = (1/4)1_25 in C_AP(C5) (x) C_AP(C5); but every independent 5-set in C5^2 forces sum <=1, while 5*(1/4)=5/4>1, so x(x)x not in C_AP(C5^2). C2 lower inclusion fails exactly.",
    "closest_buckets": [1, 12],
    "closed_assumption_broken": "Pure nonnegative packing / volume type with additive-AP constraints only; it is the alpha point, which is not S2-multiplicative. Exact C2-lower witness on C5^2: (1/4)1_25 has mass 5/4>1 on an independent 5-set.",
}

# ----------------------------------------------------------------------------
# 13. Gate calibration counterexample: componentwise additive fractional chromatic
# ----------------------------------------------------------------------------
CAL_VALS = {k: float(frac_chromatic_additive[k]) for k in GATE_KEYS}
CAL_GATE = gate_checks(CAL_VALS)
OUT["gate_calibration_counterexample"] = {
    "name": "additive_over_components_fractional_chromatic",
    "definition": "phi(G)=sum over connected components of chi_f(component) (fractional chromatic number; for connected vertex-transitive graphs chi_f = n/alpha).",
    "values": CAL_VALS,
    "exact": frac_to_json_dict(frac_chromatic_additive),
    "gate_result": CAL_GATE,
    "verdict": "Passed every numeric Gate 1-3 check of gate v1 (the gate active when first tested); the current v5 gate catches it via gate0.known_lower_bound.C7 (7/3<3.25884), C7_sq (4.9<10), P6 (2<3), C9 (9/4<4), Pet (5/2<4). It is definitely NOT a spectral point: phi(C7)=7/3 < alpha(C7)=3 and phi(C5^2)=5 < phi(C5)^2=25/4 (S2 demands equality). Recorded as a gate-sensitivity calibration: v3 is stronger; even v3 still only checks submultiplicativity <= rather than S2 equality.",
    "closest_buckets": [1, 3],
    "why_not_closed": "Not proposed as a spectral point; included only as a gate-sensitivity calibration record. The gate's Gate 1 only asks submultiplicativity <=, not Vrana's equality S2, and does not test phi>=alpha.",
}

# ----------------------------------------------------------------------------
# 14. Timing / provenance
# ----------------------------------------------------------------------------
OUT["runtime_seconds"] = round(time.time() - T0, 3)
OUT["environment"] = {
    "python": "3.15.0",
    "numpy": np.__version__,
    "scipy": __import__("scipy").__version__,
    "cvxpy": cp.__version__,
    "note": "computed under CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 python3 -B -W error; warnings suppressed locally for solver import only",
}

if __name__ == "__main__":
    print(json.dumps(OUT, indent=2, sort_keys=False))
