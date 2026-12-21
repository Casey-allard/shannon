"""Exact arithmetic in Q(sqrt5) for the uniform-C5 collective calibration.

Elements of Q(sqrt5) are pairs (a,b) of Fractions representing a + b*sqrt(5).
We verify, with no floating point:
  * the circulant Gram matrix G of the uniform-optimal orthonormal
    representation of C5bar: G_ii=1, G_{i,i+-1}=a=(sqrt5-1)/2, G_{i,i+-2}=0
    has exact eigenvalues sqrt5, (5-sqrt5)/2 (twice), 0 (twice); hence PSD
    of rank 3;
  * the handle c = w/||w||, w=sum_i u_i, has <u_i,c>^2 = 1/sqrt5 for every i;
    therefore lambda_U(U) = log(sqrt5) exactly;
  * consequently f_coll(C5)=exp(log sqrt5)=sqrt5 exactly (not 5/2).
Also records the W-01 logical distinction: H_f(C5)=5/2 is an exact rational
different from sqrt5, so it is calibration failure, not a gap refutation.
"""
import json, os
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "outputs")
os.makedirs(OUT, exist_ok=True)

def add(x, y): return (x[0] + y[0], x[1] + y[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def mul(x, y):
    a, b = x; c, d = y
    return (a * c + 5 * b * d, a * d + b * c)
def div(x, y):
    a, b = x; c, d = y
    den = c * c - 5 * d * d
    return ((a * c - 5 * b * d) / den, (b * c - a * d) / den)
def is_zero(x): return x[0] == 0 and x[1] == 0
def sign(x):
    """Exact sign of a + b sqrt5."""
    a, b = x
    if a == 0 and b == 0: return 0
    if a >= 0 and b >= 0: return 1
    if a <= 0 and b <= 0: return -1
    # opposite signs: compare a^2 vs 5 b^2
    lhs = a * a; rhs = 5 * b * b
    if a > 0:  # b<0
        return 1 if lhs > rhs else (-1 if lhs < rhs else 0)
    else:      # a<0, b>0
        return 1 if rhs > lhs else (-1 if rhs < lhs else 0)
def tostr(x):
    return f"{x[0]} + ({x[1]})*sqrt(5)"
def tofloat(x):
    return float(x[0]) + float(x[1]) * (5 ** 0.5)

Z = (F(0), F(0)); ONE = (F(1), F(0)); SQ5 = (F(0), F(1))
a = (F(-1, 2), F(1, 2))  # (sqrt5-1)/2

# Gram matrix of the circulant representation
G = [[Z for _ in range(5)] for _ in range(5)]
for i in range(5):
    G[i][i] = ONE
    G[i][(i + 1) % 5] = add(G[i][(i + 1) % 5], a)
    G[i][(i - 1) % 5] = add(G[i][(i - 1) % 5], a)

# exact eigenvalues of the circulant: 1 + 2a cos(2 pi k/5)
cos0 = ONE
cos1 = (F(-1, 4), F(1, 4))    # (sqrt5-1)/4 = cos(2pi/5)
cos2 = (F(-1, 4), F(-1, 4))   # -(sqrt5+1)/4 = cos(4pi/5)
twice_a = mul((F(2), F(0)), a)
lam = []
for c in [cos0, cos1, cos2]:
    lam.append(add(ONE, mul(twice_a, c)))
# expected: k=0 -> sqrt5 ; k=1 (double) -> (5-sqrt5)/2 ; k=2 (double) -> 0
expected_lam0 = SQ5
expected_lam1 = (F(5, 2), F(-1, 2))
assert lam[0] == expected_lam0, (lam[0], expected_lam0)
assert lam[1] == expected_lam1
assert is_zero(lam[2])
assert sign(lam[0]) > 0 and sign(lam[1]) > 0
# eigenvalue multiplicities and rank
eigs = [("sqrt5", lam[0], 1), ("(5-sqrt5)/2", lam[1], 2), ("0", lam[2], 2)]
rank = sum(mult for _, ev, mult in eigs if not is_zero(ev))
assert rank == 3
# quick exact checks of the circulant eigenvalue identities by multiplying G by
# the Fourier-vector check is omitted; instead verify G*1 = (1+2a)*1 exactly.
rowsum = add(ONE, twice_a)
assert rowsum == SQ5
for i in range(5):
    acc = Z
    for j in range(5):
        acc = add(acc, G[i][j])
    assert acc == rowsum, (i, acc, rowsum)

# handle c = w/||w|| with w = sum_i u_i
# <u_i,w> = rowsum = sqrt5 ; ||w||^2 = 5*rowsum = 5 sqrt5
inner_c_sq = div(mul(rowsum, rowsum), (F(5) * rowsum[0], F(5) * rowsum[1]))
one_over_sqrt5 = (F(0), F(1, 5))  # sqrt5/5
assert inner_c_sq == one_over_sqrt5
# hence -sum_i (1/5) log <u_i,c>^2 = -log(1/sqrt5) = log sqrt5 exactly
# numerical display
result = {
    "ring": "Q(sqrt5), pairs (a,b)=a+b*sqrt5 with Fraction entries",
    "a_adjacent_Gram_entry": tostr(a),
    "a_float": tofloat(a),
    "Gram_rows": [[tostr(x) for x in row] for row in G],
    "eigenvalues": [{"label": lab, "value": tostr(ev), "float": tofloat(ev), "multiplicity": m}
                    for lab, ev, m in eigs],
    "Gram_rank_exact": rank,
    "row_sum": tostr(rowsum),
    "row_sum_float": tofloat(rowsum),
    "handle_inner_product_squared": tostr(inner_c_sq),
    "handle_inner_product_squared_float": tofloat(inner_c_sq),
    "one_over_sqrt5": tostr(one_over_sqrt5),
    "exact_assertions_passed": True,
    "lambda_U_uniform": "log(sqrt5) = (1/2) log 5",
    "lambda_U_uniform_float": 0.5 * float(__import__("math").log(5)),
    "f_coll_C5": "sqrt5",
    "f_coll_C5_float": 5 ** 0.5,
    "W01_distinction": {
        "H_f_C5_exact": "5/2",
        "H_f_C5_float": 2.5,
        "sqrt5_float": 5 ** 0.5,
        "equal": False,
        "meaning": "W-01 recorded a uniform-C5 calibration failure (5/2 != sqrt5), not a proof that the type-refined fractional-Haemers refinement cannot lie below lambda at some non-uniform type."
    }
}
with open(os.path.join(OUT, "02_exact_calibration.json"), "w") as f:
    json.dump(result, f, indent=2)
print("exact Q(sqrt5) calibration: PASS")
print("eigenvalues:", [(lab, tostr(ev), m) for lab, ev, m in eigs])
print("<u_i,c>^2 =", tostr(inner_c_sq), "= 1/sqrt5 exact")
print("lambda_U(uniform) = log(sqrt5) =", result["lambda_U_uniform_float"])
print("wrote", os.path.join(OUT, "02_exact_calibration.json"))
