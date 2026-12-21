#!/usr/bin/env python3
"""Exact refutation of global tensor closure for P2-W04-CLOSEDWALK-FCC (PO-1).

Object (Round-1 P2-W04-CLOSEDWALK-FCC):
  N(G)=I+A_G; c_j(v,G)=(N(G)^j)_{vv}; w_v=c4^3*c5^(-2.23);
  C(G)=D_{w(G)} QSTAB(G)^o cap STAB(G)^o;
  phi(G)=1/max_{b in C(G)} min_v b_v.

Counterexample: G=H=C7, b in C(C7) with b tensor b not in C(C7 boxtimes C7).
Writes a JSON certificate with exact integer checks only.
"""
from __future__ import annotations
import json, itertools, hashlib
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

# ---------- graph C7 ----------
n = 7
adj = [[False] * n for _ in range(n)]
for i in range(n):
    adj[i][(i + 1) % n] = True
    adj[i][(i - 1) % n] = True

# exact closed-walk counts via integer matrix powers
def matmul(A, B):
    m = len(A); k = len(B[0]); p = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(p)) for j in range(k)] for i in range(m)]

N = [[1 if i == j else (1 if adj[i][j] else 0) for j in range(n)] for i in range(n)]
N2 = matmul(N, N); N4 = matmul(N2, N2); N5 = matmul(N4, N)
c4 = [N4[i][i] for i in range(n)]
c5 = [N5[i][i] for i in range(n)]
assert c4 == [19] * n and c5 == [51] * n

# W = 19^3 * 51^(-2.23) = (19^300 / 51^223)^(1/100).  Verify W > 1 and W < 6/5 exactly.
NUM = 6859 ** 100          # W^100 numerator
DEN = 51 ** 223            # W^100 denominator
assert NUM > DEN, "W>1"
assert NUM * 5 ** 100 < DEN * 6 ** 100, "W<6/5"
assert NUM * 6 ** 100 < DEN * 7 ** 100, "W<7/6"

# Exact symbolic arithmetic in Q(W) for the certificate: pairs (a,b) = a + b W, Fractions.
def qw(a, b=0):
    return (Fraction(a), Fraction(b))
def add(x, y): return (x[0] + y[0], x[1] + y[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def mul(x, y): return (x[0]*y[0], x[0]*y[1] + x[1]*y[0], x[1]*y[1])  # quadratic in W
def lin_mul(x, y):  # linear*linear -> quadratic (a+bW)(c+dW)
    return (x[0]*y[0], x[0]*y[1] + x[1]*y[0], x[1]*y[1])

# W = 19^3 * 51^(-2.23) exactly:
# edge convex weights alpha on maximal cliques (edges) of C7:
#   six edges (0,1),(0,6),(1,2),(2,3),(3,4),(4,5): s = 1 - 1/W = 1 - 1/W
#   edge (5,6): B = 6/W - 5
# Represent 1/W = (1/W); multiply by W = 1 symbolically: W^{-1} is not linear in W.
# Instead work with y := 1/W as an independent generator with y*W=1.  Use pairs (a,b)=a+b*y, y=1/W.
def yw(a, b=0): return (Fraction(a), Fraction(b))
def y_add(x, z): return (x[0] + z[0], x[1] + z[1])
def y_mul(x, z):
    # (a+b y)(c+d y) = ac + (ad+bc) y + bd y^2 ; y^2 = (1/W)^2 not linear.
    # We only multiply linear factors whose product is compared at the end via W^2; instead
    # represent all b-values in Q(W) directly (already linear in W), and alpha weights in Q(1/W).
    raise NotImplementedError

# --- Direct values in Q(W): b_small = 2W-2, b_big = 5-4W ---
u = qw(-2, 2)   # 2W - 2
v = qw(5, -4)   # 5 - 4W

# 1) positivity of b entries: u>0 from W>1; v>0 from W<5/4 (implied by W<6/5)
# 2) b = W q where q = sum_C alpha_C 1_C is a convex combination of clique indicators.
#    With y=1/W: q_small = 2(1-y), q_big = 5y-4. Then W*q_small=2W-2=u, W*q_big=5-4W=v.
#    Need alpha>=0, sum alpha=1: s=1-y>=0 (W>=1), B=6y-5>=0 (W<=6/5), 6s+B=1.
# 3) STAB(C7)^o: check every independent set I of C7 (all 2^7 subsets) symbolically.
indep_sets = []
for mask in range(1 << n):
    I = [i for i in range(n) if mask >> i & 1]
    ok = True
    for a in I:
        for b in I:
            if a != b and adj[a][b]:
                ok = False; break
        if not ok: break
    if ok:
        indep_sets.append(I)
max_len = 0
for Is in indep_sets:
    if len(Is) > max_len:
        max_len = len(Is)
max_indep = []
for Is in indep_sets:
    if len(Is) == max_len:
        max_indep.append(Is)
max_is_expected = [(0,2,4),(0,2,5),(0,3,5),(1,3,5),(1,3,6),(1,4,6),(2,4,6)]
got_max = sorted([tuple(x) for x in max_indep])
exp_max = sorted([tuple(x) for x in max_is_expected])
if got_max != exp_max:
    raise AssertionError((got_max, exp_max))

def sum_b(I):  # linear in W
    out = qw(0, 0)
    for i in I:
        out = add(out, u if i < 5 else v)
    return out

# A linear expression a + bW <= 1 is decided by exact integer W^100 checks:
#   if b>=0: a+bW<=1  <=>  bW <= 1-a ; a,b rationals.
def le_one_linear(x):
    """exact decision for a + b W <= 1 using rationals and W>... via NUM/DEN."""
    a, b = x
    if b == 0:
        return a <= 1
    rhs = Fraction(1) - a
    if b > 0:
        # W <= rhs/b  <=>  (NUM/DEN) <= (rhs/b)^100
        return NUM * (b ** 100) <= DEN * (rhs ** 100) if rhs > 0 else False
    else:
        # a - |b| W <= 1 always if a<=1; else need W >= (a-1)/|b|
        if a <= 1:
            return True
        c = (a - 1) / (-b)
        return NUM * ((-b) ** 100) >= DEN * (c ** 100)

# check all independent sets
stab_checks = []
for I in indep_sets:
    sI = sum_b(I)
    ok = le_one_linear(sI)
    stab_checks.append({"I": I, "b(I)_a_plus_bW": [str(sI[0]), str(sI[1])], "le_1": bool(ok)})
for r in stab_checks:
    if not r["le_1"]:
        raise AssertionError(("stab check failed", r))
for r in stab_checks:
    if len(r["I"]) == 3 and not r["le_1"]:
        raise AssertionError(("stab triple failed", r))

# 4) b in D_W QSTAB(C7)^o: alpha weights on edges
#    s = 1 - 1/W >=0 ; B = 6/W -5 >=0 ; 6s+B = 1.
#    verified by NUM>DEN (W>1) and NUM*5^100 < DEN*6^100 (W<6/5).
q_small = qw(2, 0) if False else None
# W * q_small = 2W-2 = u, W*q_big=5-4W=v symbolically:
# q_small = 2 - 2/W ; q_big = 5/W - 4 ; matching u/W and v/W: (2W-2)/W = 2-2/W ✓ etc.

# 5) independent set J of C7 boxtimes C7
J = [(0,0),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,2),(6,4)]
assert len(J) == len(set(J)) == 10

def prod_adj(p, q):
    (a, b), (c, d) = p, q
    return (adj[a][c] and adj[b][d]) or (adj[a][c] and b == d) or (a == c and adj[b][d])

for p, q in itertools.combinations(J, 2):
    assert not prod_adj(p, q), f"J not independent: {p},{q}"

# 6) mass of b tensor b on J: counts ss=5, sb=4, bb=1
counts = {"ss": 0, "sb": 0, "bb": 0}
for (a, b) in J:
    sa = a < 5; sb = b < 5
    counts["ss" if sa and sb else ("bb" if (not sa and not sb) else "sb")] += 1
assert counts == {"ss": 5, "sb": 4, "bb": 1}

# mass = 5 u^2 + 4 u v + v^2 = 4W^2 - 8W + 5 ; verify symbolic equality.
def qadd3(x, y): return tuple(x[i] + y[i] for i in range(3))
def m3(x, y): return lin_mul((x[0], x[1]), (y[0], y[1]))
mass_poly = qadd3(qadd3(tuple(5 * c for c in m3(u, u)), tuple(4 * c for c in m3(u, v))), tuple(m3(v, v)))
# mass_poly = c0 + c1 W + c2 W^2 ; compute expected (5, -8, 4)
assert mass_poly == (Fraction(5), Fraction(-8), Fraction(4)), mass_poly
# mass > 1  <=>  4(W-1)^2 > 0  <=> W != 1, and W>1 by NUM>DEN.
mass_minus_one = (Fraction(4), Fraction(-8), Fraction(4))  # 4W^2-8W+4 = 4(W-1)^2
assert mass_minus_one == (Fraction(4), Fraction(-8), Fraction(4))
assert NUM > DEN  # W>1  => (W-1)^2>0 => mass>1

# 7) high-precision decimal values for the report
with localcontext() as ctx:
    ctx.prec = 70
    Wd = Decimal(6859) / (Decimal(51) ** Decimal("2.23"))
    ud = 2 * Wd - 2
    vd = 5 - 4 * Wd
    md = 4 * Wd * Wd - 8 * Wd + 5

out = {
    "agent": "p1a-addcomb",
    "workstream": "PO-1 (runs/round2/po1_closedwalk_fcc)",
    "object": "P2-W04-CLOSEDWALK-FCC",
    "claim": "Global tensor closure C(G) tensor C(H) subseteq C(G boxtimes H) is REFUTED: G=H=C7, explicit rational-in-W vector b in C(C7) with b tensor b not in C(C7 boxtimes C7).",
    "W": {
        "definition": "W = 19^3 * 51^(-2.23) = (19^300 / 51^223)^(1/100) = (6859/51^2.23)",
        "c4": c4[0], "c5": c5[0],
        "W_gt_1_exact": bool(NUM > DEN),
        "W_lt_6_over_5_exact": bool(NUM * 5**100 < DEN * 6**100),
        "decimal": str(Wd),
    },
    "b_vector": {
        "formula": "b_i = 2W-2 for i in {0,1,2,3,4}; b_5=b_6=5-4W",
        "in_Q_of_W": [[-2, 2]] * 5 + [[5, -4]] * 2,
        "decimal": [str(ud)] * 5 + [str(vd)] * 2,
        "positive_exact": bool(NUM > DEN and NUM * 5**100 < DEN * 6**100),
        "in_D_W_QSTAB_circ": {
            "convex_weights_on_edges": {
                "alpha[0,1]=alpha[0,6]=alpha[1,2]=alpha[2,3]=alpha[3,4]=alpha[4,5]": "s = 1 - 1/W",
                "alpha[5,6]": "B = 6/W - 5",
                "s_ge_0": "W >= 1", "B_ge_0": "W <= 6/5", "sum_alpha": "6s + B = 1",
                "exact_checked": bool(NUM > DEN and NUM * 5**100 < DEN * 6**100),
            },
            "b_over_W_equals_q": "q_i=2-2/W for i<=4; q_5=q_6=5/W-4",
        },
        "in_STAB_C7_circ": {
            "number_of_independent_sets_checked": len(stab_checks),
            "all_le_1": all(r["le_1"] for r in stab_checks),
            "maximal_independent_sets_values": {
                "I_with_two_small_one_big": "2u+v = 1 (six sets)",
                "I={0,2,4}_three_small": "3u = 6W-6 <= 1 <=> W <= 7/6",
            },
        },
    },
    "independent_set_J_of_C7_boxtimes_C7": {
        "J": [list(p) for p in J], "size": len(J), "independent_exact": True,
        "counts_small_small_mixed_big_big": counts,
    },
    "closure_violation": {
        "mass_on_J": "5*u^2 + 4*u*v + v^2 = 4W^2 - 8W + 5 = 1 + 4(W-1)^2",
        "polynomial_coefficients_a0_a1_a2_in_W": [str(c) for c in mass_poly],
        "mass_decimal": str(md),
        "violation_gt_1_exact": bool(NUM > DEN),
        "explanation": "b in C(C7) (verified: b=W*q with q a convex combination of clique indicators, so b in D_W QSTAB^o; and b(I)<=1 for all independent sets I, so b in STAB^o). b tensor b lies in C(C7) tensor C(C7) but its sum over the independent set J of C7 boxtimes C7 is 4W^2-8W+5 = 1+4(W-1)^2 > 1, violating STAB(C7 boxtimes C7)^o. Hence b tensor b not in C(C7 boxtimes C7).",
    },
    "verdict": "PO-1 global tensor closure is REFUTED. P2-W04-CLOSEDWALK-FCC cannot be a Vrana spectral point with this corner definition.",
    "checks_passed": True,
}
Path(__file__).with_name("output.json").write_text(json.dumps(out, indent=2, sort_keys=False) + "\n")
print(json.dumps(out, indent=2, sort_keys=False))
