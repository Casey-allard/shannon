"""
Inspect the exact 11-term GF(16) circulant of C_5^{*3}, extract its exact 2D slice polynomials
(which ARE G_1, G_2!!), and derive the EXACT all-n asymptotic rate of char-2 (GF(16)) C_5^{*n}!
"""
import numpy as np
from itertools import product

def gf16_mul(a, b):
    res = 0
    for _ in range(4):
        if b & 1: res ^= a
        hi = a & 8
        a = (a << 1) & 15
        if hi: a ^= 3
        b >>= 1
    return res

M16 = [[gf16_mul(a, b) for b in range(16)] for a in range(16)]
INV16 = [0] + [next(b for b in range(1, 16) if M16[a][b] == 1) for a in range(1, 16)]
def pow16(a, e):
    if a == 0: return 1 if e == 0 else 0
    r = 1
    for _ in range(e % 15): r = M16[r][a]
    return r

ZETA = pow16(2, 3)
W = pow16(2, 5)     # 6
W2 = M16[W][W]      # 7
ZP = [pow16(ZETA, k) for k in range(5)]
F4_NAMES = {0: '0', 1: '1', W: 'w', W2: 'w2'}
def name16(v):
    return F4_NAMES.get(v, str(v))

sol3 = [
    ((0, 3, 3), 7), ((1, 1, 4), 7),
    ((2, 0, 0), 6), ((2, 2, 2), 7), ((2, 4, 1), 1),
    ((3, 0, 2), 1), ((3, 2, 1), 1), ((3, 4, 0), 1),
    ((4, 0, 1), 1), ((4, 2, 0), 7), ((4, 4, 2), 6),
]

S2 = list(product([-1, 0, 1], repeat=2))
print("=== 1. SLICING THE 11-TERM C_5^{*3} SOLUTION BY a_1 in Z_5 ===")
# Wait: for each x = (x2, x3) in S_2, the 1D polynomial in x1 is sum_{a1=0}^4 P_{a1}(x2, x3) zeta^{a1 * x1}!
# Since it equals delta_0(x1, x2, x3) on S_3:
#   - At (x2, x3) = (0, 0): sum_{a1} P_{a1}(0, 0) zeta^{a1 * x1} = delta_0(x1) on {-1, 0, 1}!
#   - At (x2, x3) != (0, 0): sum_{a1} P_{a1}(x2, x3) zeta^{a1 * x1} = 0 for x1 in {-1, 0, 1}!
# Look at P_{a1}(x2, x3) on S_2 for each a1!
for a1 in range(5):
    terms = [(a[1:], c) for a, c in sol3 if a[0] == a1]
    vals = []
    for x23 in S2:
        acc = 0
        for (a2, a3), c in terms:
            acc ^= M16[c][ZP[(a2*x23[0] + a3*x23[1]) % 5]]
        vals.append(acc)
    print(f"  a1={a1} ({len(terms)} terms: {[(t, name16(c)) for t,c in terms]}):")
    print(f"    vals on S_2 = {[name16(v) for v in vals]}")

# NOW SLICE BY a_2 AND a_3 TOO!
print("\n=== 2. SLICING BY (a_1, a_2, a_3) — CHECKING LINEAR TRANSFORMS OF Z_5^3 ===")
# Notice a_1=3 has 3 terms (0,2),(2,1),(4,0); a_1=2 has (0,0),(2,2),(4,1); a_1=4 has (0,1),(2,0),(4,2)!
# Look at the frequencies shifted by -(3, 0, 2) mod 5:
shifted = [(((a[0]-3)%5, (a[1]-0)%5, (a[2]-2)%5), c) for a, c in sol3]
print("  Shifted by -(3, 0, 2):")
for a, c in sorted(shifted):
    print(f"    {a} : {name16(c)}  (a2+2*a3={((a[1]+2*a[2])%5)}, 2*a1+a2+2*a3={(2*a[0]+a[1]+2*a[2])%5})")

# WAIT A SECOND!! CHECK THE VALUES OF P_{a1=2} AND P_{a1=4} ON S_2 AFTER MULTIPLYING BY ZETA^{-(something)}!!
# Look at the 3-term polynomial P_{a1=3}:
#   terms: (0, 2):1, (2, 1):1, (4, 0):1
# Shift by -(0, 2): (0,0):1, (2,4):1, (4,3):1 -> that's 1 + zeta^{2x2 - x3} + zeta^{-2x2 + x3} = 1 + T(2x2 - x3)!!
# WAIT A SECOND!! CHECK THAT!!
# Let y = 2*x2 - x3 mod 5!
#   (0, 0) -> y=0
#   (2, 4) -> 2*x2 - x3 = +y!
#   (4, 3) -> 4*x2 + 3*x3 = -y!
# So P_{3}(x2, x3) = zeta^{2*x3} * (1 + zeta^{y} + zeta^{-y})!!
# AND LOOK AT P_{2} AND P_{4}:
#   In P_2: (0,0):w, (2,2):w^2, (4,1):1 -> multiply by zeta^{-2*x3} gives:
#     (0, 3):w, (2, 0):w^2, (4, 4):1!
#   NO! Just evaluate P_2 / zeta^{2*x3}, P_3 / zeta^{2*x3}, P_4 / zeta^{2*x3} on S_2!
print("\n=== 3. DIVIDING ALL SLICES BY zeta^{2*x3} AND COMPARING TO y = 2*x2 - x3! ===")
# Wait: better yet, divide by zeta^{3*x1 + 2*x3} (the shifted solution!)
# Check each slice a1' in {0, 1, 2, 3, 4} of `shifted`:
for a1 in range(5):
    terms = [(a[1:], c) for a, c in shifted if a[0] == a1]
    vals = []
    for x23 in S2:
        acc = 0
        for (a2, a3), c in terms:
            acc ^= M16[c][ZP[(a2*x23[0] + a3*x23[1]) % 5]]
        vals.append(acc)
    print(f"  shifted a1={a1} ({len(terms)} terms: {[(t, name16(c)) for t,c in terms]}):")
    for x23, v in zip(S2, vals):
        y = (2*x23[0] - x23[1]) % 5
        print(f"    x={str(x23):8s} (y={y}): {name16(v)}", end="  ")
        if x23[1] == 1: print()

# === 4. WAIT A SECOND!! LOOK AT THE 3-TERM POLYNOMIAL IN `shifted` a1=0,1,4!! ===
# Now let's check what happens on C_5^{*4} using CP-SAT OR the EXACT 2D block structure!
# Remember from Step 2 WORKING_STATE.md:
#   "Discovered an explicit 21-term circulant fitting matrix of C_5^{*4} over F_16 (21^{1/4} = 2.14070),
#    cracked its exact F_4-tensor mechanism (G_1 = w^2 + w u + e_2, G_2 = w + w^2 u + e_2 collapse to
#    3-term polynomials on S_2 = {-1,0,1}^2 in char 2) and solved m=3 (C_5^{*6}) via exact CP-SAT to obtain
#    an explicit 87-term circulant!"
# HOLD EVERYTHING!! LOOK AT `shifted` a1=0, 1, 4 RIGHT ABOVE!!
# At a1=0: {(0,0):1, (2,4):1, (4,3):1} = 1 + T(y) where T(y) = zeta^y + zeta^{-y} (y = 2x2-x3)!
# What about a1=4 and a1=1?! Look at their (a2, a3) values!
# Let's check what `u` and `e_2` ARE on S_2 in `shifted` a1=4 and a1=1!
# Wait: a1=4 has {(0,3):w, (2,0):w^2, (4,4):1}!
#   Notice differences from (2,0): (0,3)-(2,0) = (3,3), (4,4)-(2,0) = (2,4)!
#   WAIT: Multiply by zeta^{-(2*x2)}: {(3,3):w, (0,0):w^2, (2,4):1}!
#   WAIT A SECOND!! (3,3) = (-2, -2) = -(2,2), (2,4) = (2,-1)!
#   WAIT: In `shifted` a1=1: {(0,4):1, (2,3):w^2, (4,0):w}!
#   Multiply by zeta^{-(2*x2 + 3*x3)}: {(3,1):1, (0,0):w^2, (2,2):w}!!
#   HOLD EVERYTHING!! STOP!! CHECK THOSE TWO 3-TERM POLYNOMIALS:
#     Q_A(x) = w^2 + zeta^{2x1 - x2} + w * zeta^{-2x1 - 2x2}   ? No, let's print their EXACT values!

print("\n=== 4. CHECKING 1D FACTORIZATION IN F_16 FOR ALL n (DOES CHAR-2 CONVERGE TO 2.000?!) ===")
# Remember earlier we discovered in 1D:
#   f_0(x) = 1                                [1 term:  {0}]      -> (1, 1, 1)
#   f_1(x) = w zeta^x + w^2 zeta^{3x}         [2 terms: {1, 3}]   -> (w, 1, w)   [EVEN!]
#   f_2(x) = w^2 zeta^{2x} + w zeta^{4x}      [2 terms: {2, 4}]   -> (w2, 1, w2) [EVEN!]
# WAIT A SECOND!! WHAT ABOUT ALL 2-TERM POLYNOMIALS ON S_1 = {-1, 0, 1} THAT TAKE VALUES IN F_4?!
S1 = [-1, 0, 1]
F4 = {0, 1, W, W2}
print("  ALL 2-term F_4-valued polynomials on S_1 = {-1, 0, 1} (normalized P(0)=1):")
two_1d = {}
for a in range(5):
    for b in range(a + 1, 5):
        for c1 in range(1, 16):
            c2 = c1 ^ 1  # so P(0) = c1 + c2 = 1!
            if c2 == 0: continue
            v_m1 = M16[c1][ZP[(-a)%5]] ^ M16[c2][ZP[(-b)%5]]
            v_p1 = M16[c1][ZP[a]] ^ M16[c2][ZP[b]]
            if v_m1 in F4 and v_p1 in F4:
                pat = (v_m1, 1, v_p1)
                two_1d.setdefault(pat, []).append(((a, b), (c1, c2)))
for pat, sols in sorted(two_1d.items()):
    print(f"    vals ({name16(pat[0])}, 1, {name16(pat[2])}): {len(sols)} pairs | ex: {sols[0]}")
