#!/usr/bin/env python3
"""Exact rational/algebraic certification of the PO-1 tensor-closure counterexample.

Graph: G = H = C7.  N = I + A_C7 has c4(v)=19, c5(v)=51, so
    w = c4^3 * c5^(-2.23) = 6859 * 51^(-223/100),   w^100 = 6859^100 / 51^223.

Counterexample vectors (symmetric over the edge {0,6}):
    b = c = (H, L, L, L, L, L, H),   L = 2(w-1),  H = 5-4w = 1-2L.
Exact identities: H+2L = 1, H + (5/2)L = w, 0<L<H.

Claim: b in C(C7) (and b is an extreme vertex), but b (x) b is NOT in
C(C7 boxtimes C7) because the explicit independent set
    J = {(0,2),(0,5),(1,0),(2,2),(2,4),(3,6),(4,1),(5,3),(5,5),(6,0)}
of C7 boxtimes C7 has
    sum_{(i,j) in J} b_i b_j = H^2 + 4HL + 5L^2 = 4w^2 - 8w + 5 = 1 + 4(w-1)^2 > 1.

All comparisons are done with exact Python integers / Fractions; no floating
point is used in any certification step.
"""
from __future__ import annotations
import itertools, json, math
from fractions import Fraction
import numpy as np

# ---------------------------------------------------------------------------
# 1. Exact closed-walk counts for C7 (integer matrix powers)
# ---------------------------------------------------------------------------
def cycle_adj(n):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = 1
        A[i][(i - 1) % n] = 1
    return A

def matmul_int(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]

def matpow_int(A, e):
    n = len(A)
    R = [[int(i == j) for j in range(n)] for i in range(n)]
    B = A
    while e:
        if e & 1:
            R = matmul_int(R, B)
        B = matmul_int(B, B)
        e >>= 1
    return R

C7 = cycle_adj(7)
N7 = [[C7[i][j] + (1 if i == j else 0) for j in range(7)] for i in range(7)]
N4 = matpow_int(N7, 4)
N5 = matpow_int(N7, 5)
c4 = [N4[i][i] for i in range(7)]
c5 = [N5[i][i] for i in range(7)]
assert all(x == 19 for x in c4) and all(x == 51 for x in c5), (c4, c5)

# w^100 = 6859^100 / 51^223
W_NUM = 6859 ** 100          # 19^300
W_DEN = 51 ** 223

def cmp_w_rational(p: int, q: int) -> int:
    """Return -1,0,+1 according as w <,=,> p/q (p,q positive integers)."""
    assert p > 0 and q > 0
    lhs = W_NUM * (q ** 100)       # w^100 * q^100
    rhs = (p ** 100) * W_DEN       # (p/q)^100 * q^100 * W_DEN ... careful
    # w^100 = W_NUM/W_DEN. w < p/q  <=> W_NUM/W_DEN < (p/q)^100
    # <=> W_NUM * q^100 < p^100 * W_DEN.
    if lhs < rhs:
        return -1
    if lhs > rhs:
        return 1
    return 0

# Exact rational bracket 1067528/10^6 < w < 1067529/10^6
LO = Fraction(1067528, 1000000)
HI = Fraction(1067529, 1000000)
assert cmp_w_rational(LO.numerator, LO.denominator) == 1, "w > LO failed"
assert cmp_w_rational(HI.numerator, HI.denominator) == -1, "w < HI failed"
# w > 1 and w < 6/5 (both used below)
assert cmp_w_rational(1, 1) == 1
assert cmp_w_rational(6, 5) == -1
assert cmp_w_rational(7, 6) == -1

# ---------------------------------------------------------------------------
# 2. Exact interval arithmetic helper using the rational bracket [LO, HI]
# ---------------------------------------------------------------------------
def lin_interval(const: Fraction, coeff: Fraction):
    """Exact [min,max] of const + coeff*w over w in [LO,HI] (coeff*w monotone)."""
    a = const + coeff * LO
    b = const + coeff * HI
    return (min(a, b), max(a, b))

# ---------------------------------------------------------------------------
# 3. Membership b in C(C7)
# ---------------------------------------------------------------------------
# H = 5-4w, L = 2w-2
def eval_H(w): return 5 - 4 * w
def eval_L(w): return 2 * w - 2

Hlo, Hhi = lin_interval(Fraction(5), Fraction(-4))
Llo, Lhi = lin_interval(Fraction(-2), Fraction(2))
assert Hlo > 0 and Llo > 0, (Hlo, Llo)
b = [Fraction(0)] * 7
wlo, whi = LO, HI
# symbolic value representation: pair (const, coeff) for const + coeff*w
H_sym = (Fraction(5), Fraction(-4))
L_sym = (Fraction(-2), Fraction(2))
b_sym = [H_sym if i in (0, 6) else L_sym for i in range(7)]

def add_sym(p, q): return (p[0] + q[0], p[1] + q[1])
def scale_sym(p, c): return (p[0] * c, p[1] * c)
def sym_upper(p): return p[0] + p[1] * (HI if p[1] >= 0 else LO)

# 3a. STAB(C7)^circ: every independent set I of C7 has sum_{i in I} b_i <= 1.
independent_sets = []
for mask in range(1 << 7):
    verts = [i for i in range(7) if (mask >> i) & 1]
    ok = True
    for a in range(len(verts)):
        for c in range(a + 1, len(verts)):
            i, j = verts[a], verts[c]
            if (i - j) % 7 in (1, 6):
                ok = False
    if ok:
        independent_sets.append(verts)
stab_max = None
stab_worst = None
for I in independent_sets:
    s = (Fraction(0), Fraction(0))
    for i in I:
        s = add_sym(s, b_sym[i])
    up = sym_upper(s)
    assert up <= 1, (I, s, up)
    if stab_max is None or up > stab_max:
        stab_max = up
        stab_worst = I
# exact tight independent triples with one high vertex give sum = 1
# e.g. {0,2,4}: H + 2L = (5-4w) + (4w-4) = 1
trip = (Fraction(5), Fraction(-4))
trip = add_sym(trip, scale_sym(L_sym, 2))
assert trip == (Fraction(1), Fraction(0)), trip

# 3b. QSTAB(C7)^circ: y=b/w has explicit edge-cover certificate lambda_e >=0,
# sum lambda_e = 1, and y_i = sum_{e ni i} lambda_e for every vertex i.
# Multiply through by w:  w*lambda_{0,6} = H - L/2 = 6 - 5w ;
# w*lambda_e = L/2 = w - 1 for the six other edges.
# Symbolic polynomials in w: pair (const, coeff).
wl_e0 = (Fraction(6), Fraction(-5))           # w * lambda_{0,6}
wl_other = (Fraction(-1), Fraction(1))         # w * lambda_other
# positivity: lambda_{0,6}>0 iff w<6/5 (exact check above); lambda_other>0 iff w>1
assert wl_other[0] + wl_other[1] * LO > 0
assert wl_e0[0] + wl_e0[1] * HI > 0
# sum_e lambda_e = 1  <=> w*sum_e lambda_e = w
total = add_sym(wl_e0, scale_sym(wl_other, 6))
assert total == (Fraction(0), Fraction(1)), total  # equals w
# incident sums equal w*y_i = b_i (and y_i=b_i/w)
edge_list = [(i, (i + 1) % 7) for i in range(7)]
# assign lambda: edge (6,0) is {0,6} high lambda_e0; all others lambda_other
lam_w = {}
for (i, j) in edge_list:
    lam_w[(i, j)] = wl_e0 if {i, j} == {0, 6} else wl_other
for v in range(7):
    inc = (Fraction(0), Fraction(0))
    for (i, j), val in lam_w.items():
        if v in (i, j):
            inc = add_sym(inc, val)
    assert inc == b_sym[v], (v, inc, b_sym[v])
# all lambda >=0 via interval bounds
for key, val in lam_w.items():
    lo, hi = lin_interval(val[0], val[1])
    assert lo > 0, (key, lo)

# ---------------------------------------------------------------------------
# 4. The independent set J of C7 boxtimes C7 and exact weight
# ---------------------------------------------------------------------------
J = [(0, 2), (0, 5), (1, 0), (2, 2), (2, 4), (3, 6), (4, 1), (5, 3), (5, 5), (6, 0)]
assert len(J) == len(set(J)) == 10
for a in range(len(J)):
    for c in range(a + 1, len(J)):
        i, j = J[a]
        ip, jp = J[c]
        assert (i, j) != (ip, jp)
        adj = ((i == ip or C7[i][ip] == 1) and (j == jp or C7[j][jp] == 1))
        assert not adj, (J[a], J[c])

high = {0, 6}
counts = {"HH": 0, "HL": 0, "LH": 0, "LL": 0}
for i, j in J:
    counts[("H" if i in high else "L") + ("H" if j in high else "L")] += 1
assert counts == {"HH": 1, "HL": 2, "LH": 2, "LL": 5}, counts

# symbolic polynomial arithmetic in w: list of Fraction coefficients low->high
def pmul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out
def padd(p, q):
    n = max(len(p), len(q)); out = [Fraction(0)] * n
    for i, a in enumerate(p): out[i] += a
    for i, b in enumerate(q): out[i] += b
    return out
def pscale(p, c): return [c * x for x in p]
def peval(p, x):
    s = Fraction(0)
    for c in reversed(p):
        s = s * x + c
    return s

Hp = [Fraction(5), Fraction(-4)]
Lp = [Fraction(-2), Fraction(2)]
P = padd(
    padd(pscale(pmul(Hp, Hp), counts["HH"]),
         pscale(pmul(Hp, Lp), counts["HL"] + counts["LH"])),
    pscale(pmul(Lp, Lp), counts["LL"]),
)
assert P == [Fraction(5), Fraction(-8), Fraction(4)], P
# P(w) = 1 + 4(w-1)^2 ; w > LO > 1  =>  P(w) > 1
assert P[0] - 1 == 4 and P[1] == -8 and P[2] == 4
wgt_lo = peval(P, LO)
wgt_hi = peval(P, HI)
delta_lo = wgt_lo - 1
assert delta_lo == 4 * (LO - 1) ** 2 and delta_lo > 0
assert wgt_lo > 1 and wgt_hi > 1

# ---------------------------------------------------------------------------
# 5. Optional extremality check: rank of active constraints in (b,lambda)
# ---------------------------------------------------------------------------
# variables [b_0..b_6, lam_0..lam_6] where lam_i is the weight of edge (i,i+1)
# active constraints at the point:
#   sum lam = 1 ; b_i = w*(lam_{i-1}+lam_i) for all i (7) ;
#   six independent triples STAB^o with one high vertex sum to 1.
# We evaluate the rank numerically at w0 (high precision float) as supporting
# evidence only; the membership and weight certifications above are exact.
w_float = 6859.0 * (51.0 ** (-2.23))
active_rows = []
row = [Fraction(0)] * 14
for j in range(7, 14):
    row[j] = Fraction(1)
active_rows.append(row)
# b_i - w*(lam_{i-1}+lam_i)=0 -> at a fixed rational w0? These coefficients are
# affine in w; evaluate at high-precision float for rank only.
# triples: independent sets with one of {0,6} and two lows, sum b =1
triples = []
for I in independent_sets:
    if len(I) == 3 and len(set(I) & {0, 6}) == 1:
        triples.append(I)
assert len(triples) == 6, triples
# Build numeric matrix rows
M = []
M.append(np.array([0.0] * 7 + [1.0] * 7))
for i in range(7):
    r = np.zeros(14); r[i] = 1.0; r[7 + ((i - 1) % 7)] = -w_float; r[7 + i] = -w_float
    M.append(r)
for I in triples:
    r = np.zeros(14)
    for i in I: r[i] = 1.0
    M.append(r)
M = np.array(M)
rank = int(np.linalg.matrix_rank(M))
print(json.dumps({
    "c4": c4, "c5": c5,
    "w_definition": "w = 19^3 * 51^(-2.23) = 6859 * 51^(-223/100), w^100 = 6859^100/51^223",
    "w_bracket": [str(LO), str(HI)],
    "w_gt_1_exact": True,
    "w_lt_6_over_5_exact": True,
    "b": {"H": "5-4w", "L": "2w-2", "H_plus_2L": "1", "H_plus_5over2_L": "w"},
    "STAB_o_all_128_subsets_checked": True,
    "STAB_o_max_upper_bound": str(stab_max),
    "QSTAB_o_lambda_certificate": {
        "w_lambda_0_6": "6-5w", "w_lambda_other": "w-1",
        "sum_lambda": "1", "all_nonnegative": True,
    },
    "J": J, "J_independent": True, "J_counts": counts,
    "weight_polynomial_in_w": [str(c) for c in P],
    "weight_identity": "4w^2-8w+5 = 1 + 4(w-1)^2",
    "weight_lower_bound_at_LO": str(wgt_lo),
    "weight_margin_lower_bound": str(delta_lo),
    "violation_proved": True,
    "active_constraint_rank_numeric": rank,
}, indent=2, sort_keys=True))
