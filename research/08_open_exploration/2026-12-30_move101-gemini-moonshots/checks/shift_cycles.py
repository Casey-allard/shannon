from fractions import Fraction as F

def f(u):
    return u**3 - 2*u**2 - u + 1

def df(u):
    return 3*u**2 - 4*u - 1

assert f(F(0)) > 0 and f(F(1)) < 0
assert df(F(0)) < 0 and df(F(1)) < 0 and df(F(2, 3)) < 0

lo, hi = F(0), F(1)
for _ in range(40):
    mid = (lo + hi) / 2
    if f(mid) > 0:
        lo = mid
    else:
        hi = mid
assert f(lo) > 0 and f(hi) < 0

b_hi = (1 + hi) / 2
a2_lo = (1 + 6 * lo**2) / (1 + 2 * hi)**2
assert b_hi**2 < a2_lo

vol7_500 = F(3000) * F(500, 499)**499
assert vol7_500**2 * (b_hi**2)**500 < a2_lo**500

vol2_500 = F(500) * F(500, 499)**499
assert vol2_500**2 * F(1, 4)**500 < a2_lo**500

def make_P(u):
    return [[F(1) if i == j else (u if (i - j) % 7 in (1, 6) else F(0))
             for j in range(7)] for i in range(7)]

def is_psd(M):
    n = len(M)
    A = [row[:] for row in M]
    for i in range(n):
        piv = A[i][i]
        if piv < 0:
            return False
        if piv == 0:
            if any(A[i][j] != 0 or A[j][i] != 0 for j in range(i, n)):
                return False
            continue
        for r in range(i + 1, n):
            fac = A[r][i] / piv
            for c in range(i, n):
                A[r][c] -= fac * A[i][c]
    return True

u_try = F(555, 1000)
u_ex = u_try if is_psd(make_P(u_try)) else F(554, 1000)
P = make_P(u_ex)
assert is_psd(P)

S = [0, 2, 4]
M = len(S)
pairs = [(x, s) for x in S for s in (0, 1)]
n = len(pairs)
B = [[P[(x + s) % 7][(y + t) % 7] / 2 for y, t in pairs] for x, s in pairs]

def matmul(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

B2 = matmul(B, B)
B3 = matmul(B2, B)
tr_B2 = sum(B2[i][i] for i in range(n))
tr_B3 = sum(B3[i][i] for i in range(n))

assert tr_B3 >= F(M**3, 49) * (1 + 6 * u_ex**2)

rep_x = sum(B[i][j] * B2[j][i] for i in range(n) for j in range(n) if pairs[i][0] == pairs[j][0])
rep_s = sum(B[i][j] * B2[j][i] for i in range(n) for j in range(n) if pairs[i][1] == pairs[j][1])
b_ex = (1 + u_ex) / 2
assert rep_x <= b_ex * tr_B2
assert rep_s <= tr_B2 / 2

assert hi < F(555, 1000) and not is_psd(make_P(u_try))

from fractions import Fraction
from math import factorial

# Exact parameters: u = 0.555, r = 200, eps = 1/q = 1/1000, deficit delta = 1/1000.
# Wrap every step on C7, including returns after seven steps.
u = Fraction(555, 1000)
r = 200
q = 1000
delta = Fraction(1, 1000)


def exp_upper(x, n=20):
    # Rigorous rational upper bound on exp(x) for rational x >= 0 with x < n + 1.
    # Truncated Taylor series plus geometric bound on the remainder tail:
    # sum_{k>=n} x^k/k! <= (x^n/n!) / (1 - x/(n+1)).
    assert 0 <= x < n + 1
    s = sum((x**k) / factorial(k) for k in range(n))
    rem = (x**n) / factorial(n) / (1 - x / (n + 1))
    return s + rem


def root_upper(val, deg, scale=10**6):
    # Rigorous rational upper bound b >= val^(1/deg) for val >= 1,
    # certified directly by exact Fraction power b**deg >= val.
    lo = scale
    hi = scale
    while Fraction(hi, scale) ** deg < val:
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if Fraction(mid, scale) ** deg >= val:
            hi = mid
        else:
            lo = mid + 1
    b = Fraction(hi, scale)
    assert b**deg >= val
    return b


# Exact q-th power of exp(h(1/q)) where h(eps) = -eps*ln(eps) - (1-eps)*ln(1-eps):
# exp(h(1/q))^q = q^q / (q - 1)^(q - 1).
H_q = Fraction(q**q, (q - 1) ** (q - 1))

# Compute row 0 of P^l for l = 1..8 exactly.
row = {0: Fraction(1)}
rows = {}
for l in range(1, 9):
    nxt = {}
    for k, v in row.items():
        nxt[k] = nxt.get(k, Fraction(0)) + v
        nxt[(k - 1) % 7] = nxt.get((k - 1) % 7, Fraction(0)) + u * v
        nxt[(k + 1) % 7] = nxt.get((k + 1) % 7, Fraction(0)) + u * v
    row = nxt
    rows[l] = row

# Base and strengthened checks for 2 <= l < 8:
# Base: f_l^199 * 4^l < 1, with f_l = (P^l[0,0] + 2*P^l[0,1]) / 2^l.
# Strengthened: replace f_l by f_l * exp(h(eps)) * (2^l)^eps, and include
# per-factor loss exp(r * delta * l / (r - 1)) whose (r - 1)-th power is exp(r * delta * l).
for l in range(2, 8):
    f_l = (rows[l][0] + 2 * rows[l][1]) / (2**l)
    assert f_l * (lo / u)**l > F(1, 2)
    base_val = (f_l ** (r - 1)) * (4**l)
    assert base_val < 1, f"base failed at l={l}"

    # b_l >= exp(h(1/q)) * (2^l)^(1/q), certified by b_l^q >= H_q * 2^l.
    b_l = root_upper(H_q * (2**l), q)
    loss_l = exp_upper(r * delta * l)
    strong_val = ((f_l * b_l) ** (r - 1)) * (4**l) * loss_l
    assert strong_val < 1, f"strengthened failed at l={l}"

# Base and strengthened checks for l = 8:
# Base: 3^192 * c^200 * 8^8 < 1, with c = P^8[0,0] / 256.
# Strengthened: replace 3 by 3 * exp(h(eps)) * 7^eps, and include
# per-factor loss exp(8 * r * delta / (r - 8)) whose (r - 8)-th power is exp(8 * r * delta).
c = rows[8][0] / 256
assert c * (lo / u)**8 > F(1, 8)
base_c = (3 ** (r - 8)) * (c**r) * (8**8)
assert base_c < 1, "base c check failed"

# b_c >= exp(h(1/q)) * 7^(1/q), certified by b_c^q >= H_q * 7.
b_c = root_upper(H_q * 7, q)
loss_c = exp_upper(8 * r * delta)
strong_c = ((3 * b_c) ** (r - 8)) * (c**r) * (8**8) * loss_c
assert strong_c < 1, "strengthened c check failed"

print("ALL CHECKS PASSED")
