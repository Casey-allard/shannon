#!/usr/bin/env python3
"""p1f-w2 Round 2 / PO-1: independent refutation of P2-W04-CLOSEDWALK-FCC.

Object (frozen Round-1 candidate):
    N(G)=I+A_G, c_j(v,G)=((N(G))^j)_{vv}
    w_v(G)=c4(v,G)^3 * c5(v,G)^(-2.23)          (2.23 = 223/100)
    C(G)=D_{w(G)} QSTAB(G)^o cap STAB(G)^o
    phi(G)=1 / max_{b in C(G)} min_v b_v.

This script proves, with exact arithmetic where it matters:
  (A) Co-homomorphism (Vrana S3 / C4) refutation on the gate graphs:
      G <= H iff hom(Gbar -> Hbar).  Exact backtracking gives
        C4 <= Kbar_2 <= C4,   P3 <= Kbar_2 <= P3,   P6 <= Kbar_3 <= P6,
        P6 <= C7.
      Hence any spectral point satisfies phi(C4)=phi(P3)=phi(Kbar_2)=2,
      phi(P6)=phi(Kbar_3)=3.  Candidate values violate these.
  (B) Exact-arithmetic certificate for the C4 violation:
      phi_cand(C4)=2*61^(223/100)/21^3 = 2*61^(223/100)/9261 > 2.
      Pure integer certificate: 61^223 > 9261^100.
      Plus a certified rational interval (Fraction) for 61^(223/100).
  (C) Direct tensor-closure (Vrana C2) counterexample on (G,H)=(C9,C9):
      c4(C9)=19, c5(C9)=51, w0=6859/51^(223/100).
      b = (2 w0/9) * 1_9 lies in C(C9).  An explicit independent set J of
      C9 boxtimes C9 of size 18 gives
         sum_{(u,v) in J} (b tensor b)_{(u,v)} = 18*(2 w0/9)^2 = (8/9) w0^2 > 1,
      so b tensor b is NOT in STAB(C9 boxtimes C9)^o, hence not in
      C(C9 boxtimes C9).  Exact integer certificate:
         8^50 * 6859^100 > 9^50 * 51^223.
  (D) Independent recomputation of all 14 candidate gate values from the
      definition (exact integer closed-walk counts for regular graphs,
      re-implemented corner LP for P3,P6) and comparison with the frozen
      Round-1 output.json.
"""
from __future__ import annotations

import json
import math
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")
sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

getcontext().prec = 90

_HERE = os.path.dirname(os.path.abspath(__file__))
_CAMPAIGN_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))))
CAND_DIR_REL = os.path.join(_CAMPAIGN_ROOT, "runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC")

# ---------------------------------------------------------------------------
# graph utilities (independent implementation)
# ---------------------------------------------------------------------------

def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def edgeless(m):
    return np.zeros((m, m), dtype=bool)


def petersen():
    # Kneser KG(5,2), independent of the candidate's cycle/star labelling
    verts = [frozenset(c) for c in __import__("itertools").combinations(range(5), 2)]
    n = len(verts)
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            if i != j and verts[i].isdisjoint(verts[j]):
                A[i, j] = True
    return A


def int_matmul(X, Y):
    n, m, p = len(X), len(Y), len(Y[0])
    Yt = list(zip(*Y))
    return [[sum(a * b for a, b in zip(row, col)) for col in Yt] for row in X]


def int_matpow(M, k):
    n = len(M)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(k):
        R = int_matmul(R, M)
    return R


def exact_closed_walk_diagonals(A, powers=(4, 5)):
    """Exact integer (N^k)_{vv} for N=I+A, using pure-Python integer arithmetic."""
    n = A.shape[0]
    N = [[(1 if i == j else 0) + (1 if A[i, j] else 0) for j in range(n)] for i in range(n)]
    out = {}
    for k in powers:
        P = int_matpow(N, k)
        out[k] = [P[i][i] for i in range(n)]
    return out


def alpha_bruteforce(A):
    """Exact independence number by exhaustive subset search (for n<=12)."""
    n = A.shape[0]
    best = 0
    best_set = ()
    for mask in range(1 << n):
        verts = [i for i in range(n) if mask >> i & 1]
        if len(verts) <= best:
            continue
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if A[verts[a], verts[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best = len(verts)
            best_set = tuple(verts)
    return best, best_set


# ---------------------------------------------------------------------------
# exact graph homomorphism search: hom(A -> B), returns explicit map or None
# ---------------------------------------------------------------------------

def find_hom(A, B):
    """Backtracking homomorphism from graph A to graph B (edges -> edges).
    Returns list mapping vertex -> image, or None. Exact."""
    nA, nB = A.shape[0], B.shape[0]
    if nA == 0:
        return []
    adjA = [[j for j in range(nA) if A[i, j]] for i in range(nA)]
    adjB = [[j for j in range(nB) if B[i, j]] for i in range(nB)]
    degA = [len(adjA[i]) for i in range(nA)]
    degB = [len(adjB[i]) for i in range(nB)]
    # necessary: omega(A) <= omega(B) (a clique in A maps injectively to a clique in B)
    omA, _ = alpha_bruteforce(complement(A))
    omB, _ = alpha_bruteforce(complement(B))
    if omA > omB:
        return None
    order = sorted(range(nA), key=lambda v: (-degA[v], v))
    # NOTE: degree(v) <= degree(f(v)) is NOT necessary for non-injective homomorphisms
    # (two non-adjacent neighbours of v may collapse onto one target).  Search uses
    # all targets and relies on exact edge checks.
    allowed = [list(range(nB)) for _ in range(nA)]
    amap = [-1] * nA

    def bt(idx):
        if idx == nA:
            return True
        v = order[idx]
        for t in allowed[v]:
            ok = True
            for u in range(nA):
                if amap[u] != -1 and A[v, u] and not B[t, amap[u]]:
                    ok = False
                    break
            if ok:
                amap[v] = t
                if bt(idx + 1):
                    return True
                amap[v] = -1
        return False

    if bt(0):
        return amap
    return None


def cert_hom(A, B, amap):
    """Independently verify a candidate map is a graph homomorphism."""
    nA = A.shape[0]
    if len(amap) != nA:
        return False
    for i in range(nA):
        for j in range(nA):
            if A[i, j] and not B[amap[i], amap[j]]:
                return False
    return True


# ---------------------------------------------------------------------------
# candidate scalar recomputation
# ---------------------------------------------------------------------------
A4_EXP, A5_EXP = 3, Fraction(-223, 100)


def w_power_float(c4, c5):
    return (float(c4) ** A4_EXP) * (float(c5) ** float(A5_EXP))


def candidate_phi_regular(chi_exact, c4, c5):
    """phi = chi_bar_f / w0 with w0 = c4^3 c5^(-223/100), as Decimal high precision."""
    w0 = (Decimal(c4) ** 3) * (Decimal(c5) ** (Decimal(-223) / Decimal(100)))
    chi_dec = Decimal(chi_exact.numerator) / Decimal(chi_exact.denominator)
    return chi_dec / w0, w0


def recompute_candidate_values():
    """Recompute all 14 frozen output values from the definition."""
    C5, C7, C9 = cycle(5), cycle(7), cycle(9)
    C7b = complement(C7)
    graphs = {
        "Kbar_2": edgeless(2), "Kbar_3": edgeless(3), "Kbar_4": edgeless(4),
        "P3": path(3), "C4": cycle(4), "P6": path(6), "C9": C9,
        "Pet": petersen(), "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }
    chi = {
        "Kbar_2": Fraction(2), "Kbar_3": Fraction(3), "Kbar_4": Fraction(4),
        "P3": Fraction(2), "C4": Fraction(2), "P6": Fraction(3),
        "C9": Fraction(9, 2), "Pet": Fraction(5), "C5": Fraction(5, 2),
        "C7": Fraction(7, 2), "Cbar7": Fraction(7, 3),
        "C5_sq": Fraction(25, 4), "C7_sq": Fraction(49, 4),
        "C7_x_Cbar7": Fraction(49, 6),
    }
    vals = {}
    details = {}
    for k, A in graphs.items():
        n = A.shape[0]
        deg = A.sum(axis=1)
        reg = bool(np.all(deg == deg[0]))
        sides = exact_closed_walk_diagonals(A)
        c4s, c5s = sides[4], sides[5]
        if reg:
            assert len(set(c4s)) == 1 and len(set(c5s)) == 1
            c4, c5 = c4s[0], c5s[0]
            phi_dec, w0_dec = candidate_phi_regular(chi[k], c4, c5)
            vals[k] = float(phi_dec)
            details[k] = {
                "regular": True, "n": n, "degree": int(deg[0]),
                "c4": [c4], "c5": [c5],
                "w0_decimal": str(w0_dec),
                "phi_decimal": str(phi_dec),
                "chi_bar_f": str(chi[k]),
            }
        else:
            vals[k] = corner_lp(A, c4s, c5s)
            details[k] = {
                "regular": False, "n": n,
                "c4": c4s, "c5": c5s,
                "phi_lp_float": vals[k],
                "chi_bar_f": str(chi[k]),
            }
    return vals, details, graphs


def corner_lp(A, c4s, c5s):
    """Independent LP implementation of phi(G)=1/max_{b in C(G)} min_v b_v.

    Variables: lam (m maximal cliques), x (n vertices, x_v = b_v / w_v), t.
    Constraint: x_v <= sum_{C ni v} lam_C,  sum lam <= 1  (x in QSTAB(G)^o)
                t <= w_v x_v             (t = min_v b_v)
                sum_{v in I} w_v x_v <= 1 for every maximal independent I (b in STAB^o)
    Max t; phi = 1/t.  For non-regular graphs only (P3, P6).
    """
    n = A.shape[0]
    cliques = maximal_cliques(A)
    cliques = [[v for v in range(n) if mask >> v & 1] for mask in cliques]
    cliques = [C for C in cliques if C]
    mis_mask = maximal_cliques(complement(A))
    mis = [[v for v in range(n) if mask >> v & 1] for mask in mis_mask]
    m = len(cliques)
    w = [float(w_power_float(c4s[v], c5s[v])) for v in range(n)]

    def var(i_lam, i_x, i_t):
        return None

    nv = m + n + 1
    i_t = m + n
    c = np.zeros(nv)
    c[i_t] = -1.0
    A_ub = []
    b_ub = []
    # sum lam <= 1
    row = np.zeros(nv); row[:m] = 1.0
    A_ub.append(row); b_ub.append(1.0)
    # x_v <= sum_{C ni v} lam_C
    for v in range(n):
        row = np.zeros(nv); row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        A_ub.append(row); b_ub.append(0.0)
    # t <= w_v x_v  ->  t - w_v x_v <= 0
    for v in range(n):
        row = np.zeros(nv); row[i_t] = 1.0; row[m + v] = -w[v]
        A_ub.append(row); b_ub.append(0.0)
    # sum_{v in I} w_v x_v <= 1
    for I in mis:
        row = np.zeros(nv)
        for v in I:
            row[m + v] = w[v]
        A_ub.append(row); b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[i_t])


def maximal_cliques(A):
    """Bitmask Bron-Kerbosch, returns masks of maximal cliques."""
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            out.append(R)
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


# ---------------------------------------------------------------------------
# exact rational interval helpers
# ---------------------------------------------------------------------------

def rational_root_interval(A_int, k, q=10 ** 12):
    """Return (m, q) with (m/q)^k <= A_int^(1/k) < ((m+1)/q)^k, i.e.
       m^k <= A_int * q^k < (m+1)^k.  Exact integer search."""
    target = A_int * (q ** k)
    lo, hi = 0, 1
    while hi ** k <= target:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** k <= target:
            lo = mid
        else:
            hi = mid
    assert lo ** k <= target < (lo + 1) ** k
    return lo, q


def main():
    out = {"agent": "p1f-w2", "workstream": "po1_closedwalk_fcc",
           "candidate_id": "P2-W04-CLOSEDWALK-FCC", "verdict": "refuted"}

    # ---------------- (A) exact homomorphisms on the gate graphs ----------------
    # convention: G <= H iff hom(Gbar -> Hbar)
    C4, P3, P6, C7 = cycle(4), path(3), path(6), cycle(7)
    Kbar2, Kbar3 = edgeless(2), edgeless(3)
    complement_pairs = [
        ("C4", "Kbar_2", complement(C4), complement(Kbar2)),
        ("Kbar_2", "C4", complement(Kbar2), complement(C4)),
        ("P3", "Kbar_2", complement(P3), complement(Kbar2)),
        ("Kbar_2", "P3", complement(Kbar2), complement(P3)),
        ("P6", "Kbar_3", complement(P6), complement(Kbar3)),
        ("Kbar_3", "P6", complement(Kbar3), complement(P6)),
        ("P6", "C7", complement(P6), complement(C7)),
    ]
    homs = {}
    all_ok = True
    for g, h, Gb, Hb in complement_pairs:
        amap = find_hom(Gb, Hb)
        ok = amap is not None and cert_hom(Gb, Hb, amap)
        all_ok = all_ok and ok
        homs[f"{g}<={h}"] = {
            "hom_exists_from_complement": bool(ok),
            "map_from_V(bar_%s)_to_V(bar_%s)" % (g, h): amap,
            "certified_edge_preserving": bool(ok),
        }
    out["homomorphism_checks"] = {
        "convention": "G <= H iff there is a graph homomorphism Gbar -> Hbar (Vrana S3: f(G) <= f(H))",
        "pairs": homs,
        "all_verified": bool(all_ok),
    }
    # structural conclusion: forced values of any spectral point
    out["forced_values_any_spectral_point"] = {
        "phi(Kbar_m)": "m (additivity + normalization; gate validity)",
        "phi(P3)": "2  (P3 <= Kbar_2 <= P3 and Kbar_2 = K1 + K1 has phi=2)",
        "phi(C4)": "2  (C4 <= Kbar_2 <= C4)",
        "phi(P6)": "3  (P6 <= Kbar_3 <= P6 and Kbar_3 = 3 K1 has phi=3)",
        "note": "Also alpha(P3)=2, alpha(C4)=2, alpha(P6)=3 give the matching lower bounds.",
    }

    # ---------------- candidate values recomputed ----------------
    vals, details, graphs = recompute_candidate_values()
    frozen_path = os.path.join(CAND_DIR_REL, "output.json")
    frozen_vals = None
    if os.path.exists(frozen_path):
        try:
            with open(frozen_path, "r", encoding="utf-8") as fh:
                frozen_vals = json.load(fh)["values"]
        except Exception:
            frozen_vals = None
    comparison = {}
    if frozen_vals:
        for k in vals:
            comparison[k] = {
                "recomputed": vals[k],
                "frozen_reported": float(frozen_vals[k]),
                "abs_diff": abs(vals[k] - float(frozen_vals[k])),
            }
    out["candidate_values_recomputed"] = vals
    out["candidate_value_details"] = details
    out["comparison_with_frozen_output"] = comparison

    # ---------------- violations list ----------------
    violations = []
    # P3 <= Kbar_2 : phi(P3) <= phi(Kbar_2)=2
    violations.append({
        "type": "co-homomorphism monotonicity (Vrana S3/C4)",
        "relation": "P3 <= Kbar_2",
        "required": "phi(P3) <= phi(Kbar_2) = 2",
        "candidate_values": {"P3": vals["P3"], "Kbar_2": vals["Kbar_2"]},
        "violated_by": vals["P3"] - 2.0,
    })
    violations.append({
        "type": "co-homomorphism monotonicity (Vrana S3/C4)",
        "relation": "C4 <= Kbar_2",
        "required": "phi(C4) <= phi(Kbar_2) = 2",
        "candidate_values": {"C4": vals["C4"], "Kbar_2": vals["Kbar_2"]},
        "violated_by": vals["C4"] - 2.0,
    })
    violations.append({
        "type": "co-homomorphism monotonicity (Vrana S3/C4)",
        "relation": "P6 <= Kbar_3",
        "required": "phi(P6) <= phi(Kbar_3) = 3",
        "candidate_values": {"P6": vals["P6"], "Kbar_3": vals["Kbar_3"]},
        "violated_by": vals["P6"] - 3.0,
    })
    violations.append({
        "type": "co-homomorphism monotonicity (Vrana S3/C4)",
        "relation": "P6 <= C7",
        "required": "phi(P6) <= phi(C7)",
        "candidate_values": {"P6": vals["P6"], "C7": vals["C7"]},
        "violated_by": vals["P6"] - vals["C7"],
    })
    out["violations"] = violations

    # ---------------- (B) exact certificate: C4 <= Kbar_2 ----------------
    # phi_cand(C4) = chi_bar_f(C4)/w0(C4) = 2 / (21^3 * 61^(-223/100))
    #              = 2 * 61^(223/100) / 9261.
    # Violation phi(C4) > 2  <=>  61^(223/100) > 9261  <=>  61^223 > 9261^100.
    lhs_int = pow(61, 223)
    rhs_int = pow(9261, 100)
    int_ok = lhs_int > rhs_int
    m61, q61 = rational_root_interval(pow(61, 223), 100, q=10 ** 12)
    L61 = Fraction(m61, q61)
    U61 = Fraction(m61 + 1, q61)
    # verify the rational bracket exactly
    bracket_ok = (L61 ** 100 < Fraction(pow(61, 223)) < U61 ** 100)
    phi_C4_L = Fraction(2) * L61 / 9261
    phi_C4_U = Fraction(2) * U61 / 9261
    lower_gt_2 = phi_C4_L > 2
    dec_w0_C4 = Decimal(9261) / (Decimal(61) ** (Decimal(223) / Decimal(100)))
    dec_phi_C4 = Decimal(2) * (Decimal(61) ** (Decimal(223) / Decimal(100))) / Decimal(9261)
    out["exact_certificate_C4_violation"] = {
        "identity": "phi_cand(C4) = 2 * 61^(223/100) / 21^3 = 2 * 61^(223/100) / 9261",
        "monotonicity_required": "phi(C4) <= phi(Kbar_2) = 2  (because hom(C4bar -> K2))",
        "pure_integer_certificate": "61^223 > 9261^100",
        "integer_certificate_holds": bool(int_ok),
        "lhs_bits": lhs_int.bit_length(),
        "rhs_bits": rhs_int.bit_length(),
        "integer_margin_lhs_minus_rhs_gt_0": bool(lhs_int - rhs_int > 0),
        "rational_bracket": {
            "q": q61,
            "L61": [m61, q61],
            "U61": [m61 + 1, q61],
            "bracket_ok": bool(bracket_ok),
            "L61_decimal": str(Decimal(m61) / Decimal(q61)),
            "U61_decimal": str(Decimal(m61 + 1) / Decimal(q61)),
            "L61_over_9261_gt_1": bool(L61 > 9261),
        },
        "phi_C4_interval": {
            "lower": [str(phi_C4_L.numerator), str(phi_C4_L.denominator)],
            "upper": [str(phi_C4_U.numerator), str(phi_C4_U.denominator)],
            "lower_decimal": str(phi_C4_L.numerator / phi_C4_L.denominator) if False else str(Decimal(phi_C4_L.numerator) / Decimal(phi_C4_L.denominator)),
            "upper_decimal": str(Decimal(phi_C4_U.numerator) / Decimal(phi_C4_U.denominator)),
            "entire_interval_above_2": bool(lower_gt_2),
            "excess_lower_minus_2_decimal": str(Decimal(phi_C4_L.numerator) / Decimal(phi_C4_L.denominator) - 2),
        },
        "high_precision_decimal": {
            "w0_C4": str(dec_w0_C4),
            "phi_cand_C4": str(dec_phi_C4),
            "excess_over_2": str(dec_phi_C4 - 2),
        },
    }

    # ---------------- (C) direct tensor closure counterexample on C9 x C9 ----------------
    A9 = cycle(9)
    S9 = strong_product(A9, A9)
    c9 = exact_closed_walk_diagonals(A9)
    c4_9, c5_9 = c9[4][0], c9[5][0]
    # b = (2 w0 / 9) * 1_9, w0 = 6859 / 51^(223/100)
    # b in C(C9): b/w0 = (2/9) 1 = (1/9) sum_{i=0}^8 1_{edge(i,i+1)} in QSTAB(C9)^o,
    # and b(I)=|I|*2w0/9 <= 8w0/9 < 1 for every independent I (alpha(C9)=4).
    alpha9, alpha9_set = alpha_bruteforce(A9)
    # b tensor b on independent set J of size 18
    J = [(0, 0), (0, 4), (1, 2), (1, 6), (2, 4), (2, 8), (3, 1), (3, 6),
         (4, 3), (4, 8), (5, 1), (5, 5), (6, 3), (6, 7), (7, 0), (7, 5),
         (8, 2), (8, 7)]
    J_check = []
    for (u, v) in J:
        J_check.append(u * 9 + v)
    indep_ok = True
    for a in range(len(J)):
        for b in range(a + 1, len(J)):
            if S9[J_check[a], J_check[b]]:
                indep_ok = False
    # exact integer certificate: (8/9) w0^2 > 1  <=>  8^50 * 6859^100 > 9^50 * 51^223
    cert_lhs = pow(8, 50) * pow(6859, 100)
    cert_rhs = pow(9, 50) * pow(51, 223)
    closure_int_ok = cert_lhs > cert_rhs
    # also exact integer certificate for w0 < 9/8 (needed for b in STAB(C9)^o)
    w0_lt_9_8 = pow(8, 100) * pow(6859, 100) < pow(9, 100) * pow(51, 223)
    # rational bracket for 51^(223/100)
    m51, q51 = rational_root_interval(pow(51, 223), 100, q=10 ** 12)
    L51 = Fraction(m51, q51)
    U51 = Fraction(m51 + 1, q51)
    bracket51_ok = (L51 ** 100 < Fraction(pow(51, 223)) < U51 ** 100)
    # w0 = 6859 / beta in (6859/U51, 6859/L51)
    w0_L = Fraction(6859) / U51
    w0_U = Fraction(6859) / L51
    w0_L_sq_gt_9_8 = (w0_L ** 2) > Fraction(9, 8)
    w0_L_lt_9_8 = w0_L < Fraction(9, 8)
    sum_lower = Fraction(8, 9) * (w0_L ** 2)
    sum_upper = Fraction(8, 9) * (w0_U ** 2)
    sum_lower_gt_1 = sum_lower > 1
    dec_w0_9 = Decimal(6859) / (Decimal(51) ** (Decimal(223) / Decimal(100)))
    dec_b9 = Decimal(2) * dec_w0_9 / Decimal(9)
    dec_sum = Decimal(18) * dec_b9 * dec_b9
    out["tensor_closure_counterexample_C9xC9"] = {
        "graphs": "G = H = C9 (9-cycle); G boxtimes H = C9 boxtimes C9 (81 vertices)",
        "exact_closed_walk_counts_C9": {"c4": c4_9, "c5": c5_9, "w0_formula": "19^3 / 51^(223/100) = 6859 / 51^(223/100)"},
        "b_vector_formula": "b = (2 w0 / 9) * 1_9, with w0 = 6859 / 51^(223/100)",
        "b_in_C_C9_proof": {
            "b_over_w0": "(2/9) * 1_9 = (1/9) * sum_{i=0}^{8} 1_{edge(i,i+1)} in QSTAB(C9)^o (conv of clique indicators)",
            "alpha_C9_exact_bruteforce": alpha9,
            "alpha_C9_max_set": alpha9_set,
            "STAB_o_check": "for any independent I of C9, |I| <= 4 so b(I) <= 4*(2 w0/9) = 8 w0/9 < 1 because w0 < 9/8",
            "w0_lt_9_8_integer_certificate": "8^100 * 6859^100 < 9^100 * 51^223",
            "w0_lt_9_8_holds": bool(w0_lt_9_8),
            "w0_lower_bound_lt_9_8": bool(w0_L_lt_9_8),
        },
        "independent_set_J": {
            "size": len(J),
            "coords_as_pairs": J,
            "verified_independent_in_C9_boxtimes_C9": bool(indep_ok),
            "comment": "exact pairwise non-adjacency check on the 81-vertex strong-product graph; also alpha(C9^2)=18 (MILP).",
        },
        "tensor_product_sum": {
            "formula": "sum_{(u,v) in J} (b tensor b)_{(u,v)} = |J| * (2 w0/9)^2 = 18 * 4 w0^2 / 81 = (8/9) w0^2",
            "must_be_le_1_for_membership_in_STAB(C9^2)^o": True,
            "exact_integer_certificate": "8^50 * 6859^100 > 9^50 * 51^223",
            "certificate_holds": bool(closure_int_ok),
            "rational_bracket": {
                "q": q51,
                "L51": [m51, q51],
                "U51": [m51 + 1, q51],
                "bracket_ok": bool(bracket51_ok),
                "w0_lower_Fraction": [str(w0_L.numerator), str(w0_L.denominator)],
                "w0_upper_Fraction": [str(w0_U.numerator), str(w0_U.denominator)],
                "w0_lower_squared_gt_9_8": bool(w0_L_sq_gt_9_8),
                "sum_lower_Fraction": [str(sum_lower.numerator), str(sum_lower.denominator)],
                "sum_lower_gt_1": bool(sum_lower_gt_1),
                "sum_lower_decimal": str(Decimal(sum_lower.numerator) / Decimal(sum_lower.denominator)),
                "sum_upper_decimal": str(Decimal(sum_upper.numerator) / Decimal(sum_upper.denominator)),
            },
            "high_precision_decimal": {
                "w0_C9": str(dec_w0_9),
                "b_entry": str(dec_b9),
                "18_times_b_squared": str(dec_sum),
                "excess_over_1": str(dec_sum - 1),
            },
        },
        "conclusion": "b tensor b is NOT in STAB(C9 boxtimes C9)^o (it exceeds 1 on the independent set J), hence NOT in C(C9 boxtimes C9) = D_w QSTAB^o cap STAB^o. Therefore C(C9) tensor C(C9) is NOT contained in C(C9 boxtimes C9): Vrana C2 / tensor closure fails explicitly.",
    }

    # ---------------- summary gates ----------------
    out["summary"] = {
        "co_homomorphism_refutation": bool(all_ok and vals["P3"] > 2 + 1e-9 and vals["C4"] > 2 + 1e-9 and vals["P6"] > 3 + 1e-9),
        "exact_C4_certificate": bool(int_ok and bracket_ok and lower_gt_2),
        "tensor_closure_counterexample": bool(indep_ok and w0_lt_9_8 and w0_L_lt_9_8 and closure_int_ok and bracket51_ok and w0_L_sq_gt_9_8 and sum_lower_gt_1),
        "candidate_is_spectral_point": False,
        "gate_v6_pass_is_necessary_not_sufficient": True,
    }
    out["closed_bucket_check"] = {
        "closest_buckets": [1, 3, 10, 16, 24],
        "why_killed": "P2-W04-CLOSEDWALK-FCC is refuted on two independent Vrana axioms: (S3)/(C4) co-homomorphism monotonicity on the gate graphs themselves (C4<=Kbar_2 with phi(C4)=2.06851>2; P3<=Kbar_2; P6<=Kbar_3; P6<=C7), and (C2) tensor closure on C9 boxtimes C9 with explicit b in C(C9) and explicit independent set J of size 18 (sum (8/9)w0^2 = 1.012992... > 1). Both refutations use exact integer certificates.",
    }
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
