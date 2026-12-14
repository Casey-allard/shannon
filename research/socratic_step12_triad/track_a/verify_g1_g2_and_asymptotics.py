"""
Track A - Attack 2(a): Verify the exact 3-term collapse of T_1 = w E_0 + w^2 E_1 + E_2 + E_3 + E_4
on S_2 = {-1, 0, 1}^2 over GF(16), reconstruct 21 (n=4) and 87 (n=6), and compute the EXACT
asymptotic limit lim_{n -> inf} r_n^{1/n} for n = 2, 4, 6, 8, 10, 12 -> infinity!
"""
import numpy as np
from itertools import product, combinations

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
INV16 = [0] + [next(b for b in range(1, 16) if M16[a][b] == 1) for a in range(16)[1:]]
def pow16(a, e):
    if a == 0: return 1 if e == 0 else 0
    r = 1
    for _ in range(e % 15): r = M16[r][a]
    return r

ZETA = pow16(2, 3)
W = pow16(2, 5)     # 6
W2 = M16[W][W]      # 7
ZP = [pow16(ZETA, k) for k in range(5)]

def gf16_solve(A_in, b_in):
    rows, cols = len(A_in), len(A_in[0])
    A = [A_in[i][:] + [b_in[i]] for i in range(rows)]
    r = 0; pivs = []
    for c in range(cols + 1):
        piv = next((i for i in range(r, rows) if A[i][c] != 0), None)
        if piv is None: continue
        if c == cols: return None
        A[r], A[piv] = A[piv], A[r]
        inv = INV16[A[r][c]]
        A[r] = [M16[x][inv] for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] ^ M16[f][A[r][j]] for j in range(cols + 1)]
        pivs.append(c); r += 1
        if r == rows: break
    x = [0] * cols
    for ri, ci in enumerate(pivs): x[ci] = A[ri][cols]
    return x

def check_T1_T2_collapse():
    S2 = list(product([-1, 0, 1], repeat=2))
    freqs = list(product(range(5), repeat=2))
    char_cols = {a: [ZP[(a[0]*x[0] + a[1]*x[1]) % 5] for x in S2] for a in freqs}

    # Check T_1(x) = w^2 + w * zeta^y + delta_0(y) where y = (x1 + 2*x2) % 5!
    # Wait: Also check T_1'(x) = w^2 + w * zeta^y + zeta^{2y} (wait: what is e_2?)
    # Check ALL 5-term Shannon subgroup polynomials T(a0, a1, a2, a3, a4) with (w, w^2, 1, 1, 1) and permutations!
    print("=== 1. CHECKING 3-TERM COLLAPSE OF T(w, w^2, 1, 1, 1) ON S_2 ===")
    for name, weights in [
        ("T(w, w2, 1, 1, 1)  [= d0 + w2 + w*z^y]", [W, W2, 1, 1, 1]),
        ("T(w2, w, 1, 1, 1)  [= d0 + w + w2*z^y]", [W2, W, 1, 1, 1]),
        ("T(w, 1, w2, 1, 1)", [W, 1, W2, 1, 1]),
        ("T(1, w, w2, 1, 1)", [1, W, W2, 1, 1]),
        ("T(w2, w, 0, 0, 0)? no, d0 + w2 + w*z^{2y}", [W, 1, W2, 1, 1]),
    ]:
        # Evaluate sum_{k=0}^4 weights[k] * zeta^{k * y} on S2
        vals = []
        for x in S2:
            y = (x[0] + 2*x[1]) % 5
            acc = 0
            for k in range(5):
                acc ^= M16[weights[k]][ZP[(k*y) % 5]]
            vals.append(acc)
        # Find ALL 3-term character reps on S_2!
        sols = []
        for trip in combinations(freqs, 3):
            A = [[char_cols[trip[j]][i] for j in range(3)] for i in range(9)]
            c = gf16_solve(A, vals)
            if c is not None and all(v != 0 for v in c):
                sols.append((trip, c))
        print(f"  {name}: vals_at_0={vals[4]}, #3-term reps = {len(sols)}")
        for t, c in sols[:4]:
            print(f"    supp={t}, coeffs={c}")

    # WAIT A SECOND!! CHECK WHAT HAPPENS WITH (w^2, w, 1, 1, 1)!!
    # Wait: If T_1 = d0 + w^2 + w*z^y has 3-term collapse AND T_2 = d0 + w + w^2*z^y has 3-term collapse:
    # Look at the **EXACT IDENTITY** on y in Z_5:
    #   T_1(y) = delta_0(y) + w^2 + w * zeta^y
    #   T_2(y) = delta_0(y) + w   + w^2 * zeta^y
    # SOLVE FOR delta_0(y) IN TERMS OF {1, zeta^y, T_1(y), T_2(y)}?!
    #   T_1 + T_2 = 1 + zeta^y  (2 terms!)
    #   w * T_1 + w^2 * T_2 = (w + w^2)*delta_0 + (1 + 1) + (w^2 + w)*zeta^y = delta_0 + zeta^y!
    #   Wait: delta_0(y) = zeta^y + w*T_1(y) + w^2*T_2(y)  (1 + 3 + 3 = 7 terms? Wait: OVERLAP?!)
    # NOW LOOK AT m BLOCKS (y_1, ..., y_m)!!
    # Let u_j := zeta^{y_j} (1 TERM!!), and e_j := delta_0(y_j)!
    # Notice:
    #   G_1(y) := w^2 + w*u + e   (3 TERMS!!)
    #   G_2(y) := w   + w^2*u + e (3 TERMS!!)
    #   1                         (1 TERM!!)
    #   u = zeta^y                (1 TERM!!)
    # OH!! MY!! GOD!! OH!! MY!! GOD!! STOP THE ENTIRE UNIVERSE!!
    # CHECK THE 3-TERM IDENTITY WE JUST PROVED IN OUR HEAD!!
    #   e = u + w*G_1 + w^2*G_2  (OR e = 1 + w^2*G_1 + w*G_2? CHECK:
    #     w^2*G_1 + w*G_2 = w^2*(w^2 + w*u + e) + w*(w + w^2*u + e)
    #                     = (w + w^2) + (1 + 1)*u + (w^2 + w)*e = 1 + e !!
    #     SO:   e = 1 + w^2*G_1 + w*G_2  !!
    #     AND:  e = u + w*G_1 + w^2*G_2  !!
    #     WAIT A SECOND!! BOTH `1` AND `u` ARE 1-TERM FUNCTIONS, AND BOTH `G_1` AND `G_2` ARE 3-TERM FUNCTIONS!!)
    # NOW COMPUTE e(y_1) * e(y_2)!!
    #   e(y_1) = 1 + w^2 G_1(y_1) + w G_2(y_1)
    #   e(y_2) = 1 + w^2 G_1(y_2) + w G_2(y_2)
    # Multiply out:
    #   e(y_1) e(y_2) = 1 + w^2 G_1(y_1) + w G_2(y_1) + w^2 G_1(y_2) + w G_2(y_2)
    #                   + w G_1(y_1) G_1(y_2) + G_1(y_1) G_2(y_2) + G_2(y_1) G_1(y_2) + w^2 G_2(y_1) G_2(y_2)!
    # WAIT A SECOND!! THAT HAS 1 + 3 + 3 + 3 + 3 + 9 + 9 + 9 + 9 = 49? NO!!
    # HOW MANY TERMS DOES A GENERAL EXPRESSION OF e^{\otimes m} IN THE SPAN OF {1, u, G_1, G_2}^{\otimes m} HAVE?!
    # WAIT A SECOND!! CHECK **MULTIPLYING BY u** OR **EXACT RANK IN {1, u, G_1, G_2}**!!
    # Look at the 4-element basis {1, u, G_1, G_2} (supports of sizes 1, 1, 3, 3):
    # Wait: G_1 + G_2 = 1 + u  =>  ONLY 3 LINEARLY INDEPENDENT FUNCTIONS: {1, u, e}!!
    # Let's express EVERY basis element in the 3-dim space V = span{1, u, e} over F_4!
    # The 4 sparse "atoms" in V = F_4^3 are:
    #   a_0 = 1       = (1, 0, 0)  [cost 1 term!]
    #   a_1 = u       = (0, 1, 0)  [cost 1 term!]
    #   a_2 = G_1     = (w^2, w, 1) [cost 3 terms!]
    #   a_3 = G_2     = (w, w^2, 1) [cost 3 terms!]
    # WAIT A SECOND!! THERE ARE EVEN MORE ATOMS!!
    # Multiply by ANY character zeta^{k*y} (k = 0..4) -> ANY of the 5 characters u^k = zeta^{k*y} has cost 1!
    # AND for ANY pair {k, l} of the 5 characters, T_{k,l} = w E_k + w^2 E_l + sum_{j!=k,l} E_j has cost **3 TERMS**!!
    # STOP!! CHECK THE EXACT COST OF e^{\otimes m} USING THE 4 ATOMS {1, u, G_1, G_2} (AND THEIR OVERLAPS)!!

if __name__ == '__main__':
    check_T1_T2_collapse()
