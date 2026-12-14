"""
Track A - Attack 2(a): Does char-2 (F_16 / F_2bar) circulant/non-circulant rank on C_5^{*n}
ACTUALLY converge to 2.000 as n -> infinity?!

1. Construct exact GF(16) arithmetic (F_2[alpha]/(alpha^4 + alpha + 1), zeta = alpha^3 of order 5, w = alpha^5 in F_4).
2. Reconstruct the exact 3-term polynomials G_1, G_2 on S_2 = {-1,0,1}^2 and analyze their exact
   asymptotic tensor-sum rate as m -> infinity (n = 2m)!
3. Test our NEW 2-term character-sum idea g_{a,b}(x) (values (0, 1, gamma_{a,b}) on (-1,0,1)) AND
   exact rank over GF(16) / GF(2^{4k}) for n = 2, 3, 4, 5, 6, 7, 8, 10!
4. KEY THEORETICAL CHECK: Can a polynomial in F_2bar[zeta^{x_1},...,zeta^{x_n}] representing delta_0
   on {-1,0,1}^n have support size O(poly(n) * 2^n), OR does the F_4-tensor / polynomial method
   give an EXACT asymptotic rate strictly > 2 or == 2?!
"""
import numpy as np
from itertools import product, combinations

# === Exact GF(16) arithmetic: poly x^4 + x + 1 = 0b10011 (19) ===
def gf16_mul(a, b):
    res = 0
    for _ in range(4):
        if b & 1:
            res ^= a
        hi = a & 8
        a = (a << 1) & 15
        if hi:
            a ^= 3  # x^4 = x + 1
        b >>= 1
    return res

GF16_MUL = [[gf16_mul(a, b) for b in range(16)] for a in range(16)]
GF16_INV = [0] + [next(b for b in range(1, 16) if GF16_MUL[a][b] == 1) for a in range(1, 16)]

def gf16_pow(a, e):
    if a == 0:
        return 1 if e == 0 else 0
    e = e % 15
    r = 1
    for _ in range(e):
        r = GF16_MUL[r][a]
    return r

# Find primitive 5th root of unity zeta and primitive 3rd root w (in F_4)
ALPHA = 2  # x
ZETA = gf16_pow(ALPHA, 3)  # order 5
W = gf16_pow(ALPHA, 5)     # order 3, w^2 + w + 1 = 0
W2 = GF16_MUL[W][W]
assert gf16_pow(ZETA, 5) == 1 and ZETA != 1
assert (W2 ^ W ^ 1) == 0

ZETA_POW = [gf16_pow(ZETA, k) for k in range(5)]

def gf16_rref(M):
    """Row-reduce matrix M (list of lists of GF(16) ints), return rank and pivots."""
    A = [row[:] for row in M]
    rows, cols = len(A), len(A[0])
    r = 0
    pivots = []
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = GF16_INV[A[r][c]]
        A[r] = [GF16_MUL[x][inv] for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] ^ GF16_MUL[f][A[r][j]] for j in range(cols)]
        pivots.append(c)
        r += 1
        if r == rows: break
    return r, pivots, A

def gf16_solve(A_in, b_in):
    """Solve A x = b over GF(16). Return one solution x or None."""
    rows, cols = len(A_in), len(A_in[0])
    aug = [A_in[i][:] + [b_in[i]] for i in range(rows)]
    r, pivots, R = gf16_rref(aug)
    if cols in pivots:
        return None
    x = [0] * cols
    for row_i, col_i in enumerate(pivots):
        x[col_i] = R[row_i][cols]
    return x

def find_3term_s2():
    """Find ALL 3-term character polynomials on S_2 = {-1,0,1}^2 that are F_4-symmetric in (t_1, t_2)."""
    print("=== 1. RECONSTRUCTING STEP 2 F_4-TENSOR MECHANISM ON S_2 = {-1,0,1}^2 ===")
    S2 = list(product([-1, 0, 1], repeat=2))
    freqs = list(product(range(5), repeat=2))

    # Target vectors G1, G2 on S_2:
    # t_j = 1 if x_j != 0 else 0; u = t1 + t2 (mod 2); e2 = t1 * t2
    # Wait: let's check both u = t1 + t2 (XOR) and u = t1 + t2 (0, 1, 2 -> Wait: in char 2, t1+t2 IS XOR!)
    # G1 = w^2 + w u + e2 => (0,0): w^2; (0,+-1)/(+-1,0): w^2+w=1; (+-1,+-1): w^2+1=w!
    # Wait: check ALSO G1' = (t1 + w)(t2 + w) = w^2 + w(t1+t2) + t1*t2 -> IDENTICAL!!
    G1 = []
    G2 = []
    for (x1, x2) in S2:
        t1 = 1 if x1 != 0 else 0
        t2 = 1 if x2 != 0 else 0
        u = t1 ^ t2
        e2 = t1 & t2
        g1 = W2 ^ (W if u else 0) ^ e2
        g2 = W ^ (W2 if u else 0) ^ e2
        G1.append(g1)
        G2.append(g2)
    print(f"  G1 values on S_2: {G1}")
    print(f"  G2 values on S_2: {G2}")

    # Precompute character values on S_2
    char_cols = {}
    for a in freqs:
        char_cols[a] = [ZETA_POW[(a[0]*x[0] + a[1]*x[1]) % 5] for x in S2]

    # Search all 3-subsets of freqs (2300 triples) for G1 and G2!
    g1_sols = []
    g2_sols = []
    for trip in combinations(freqs, 3):
        A_mat = [[char_cols[trip[j]][i] for j in range(3)] for i in range(9)]
        x1 = gf16_solve(A_mat, G1)
        if x1 is not None:
            g1_sols.append((trip, x1))
        x2 = gf16_solve(A_mat, G2)
        if x2 is not None:
            g2_sols.append((trip, x2))
    print(f"  Found {len(g1_sols)} 3-term representations of G1, {len(g2_sols)} of G2 over GF(16)!")
    if g1_sols:
        print(f"    Example G1: supp={g1_sols[0][0]}, coeffs={g1_sols[0][1]}")
    if g2_sols:
        print(f"    Example G2: supp={g2_sols[0][0]}, coeffs={g2_sols[0][1]}")

    # Wait: What if G1, G2 are NOT symmetric under x_j -> -x_j, i.e., check ALL 3-term polynomials
    # that depend ONLY on the Hamming weight / {0, +-1} or check what G1, G2 Step 2 actually used!
    # Look at u = 1 at 4 points? Wait: maybe Step 2 used a LINEAR shift u(x) = f(x_1 + 2 x_2)!!
    # Let's check ALL 3-term polynomials on S_2 whose values on S_2 \ {(0,0)} lie in F_4* = {1, w, w^2}
    # OR whose values take at most 3 distinct values on S_2!
    print("\n  Checking ALL 3-term polynomials on S_2 taking values in F_4 = {0, 1, w, w^2}:")
    F4 = {0, 1, W, W2}
    # A polynomial P(x) = c0 + c1 zeta^{a.x} + c2 zeta^{b.x} (since we can multiply by zeta^{-a0.x} to set a0=(0,0)
    # and scale to c0 in F_16, wait: multiplying by zeta^{-a0.x} changes values on S_2! So test all 2300 triples
    # and find the subspace of (c0, c1, c2) whose evaluations on S_2 lie in F_4!)
    # Even simpler: check the 1D / 2D orbits! Notice G1(x) = w^2 + w u + e_2 in Step 2:
    # WHAT IF u and e_2 are functions of x_1, x_2 where (x_1, x_2) -> (x_1 + 2x_2 mod 5)??
    # WAIT: Look at the 3 terms of G_1 when a0 = (0,0), a1 = (1, 2), a2 = (4, 3):
    # At x=(0,0): c0 + c1 + c2.
    # For x_1 + 2x_2 = +-1: zeta + zeta^4 = w! For x_1 + 2x_2 = +-2: zeta^2 + zeta^3 = w^2!
    # WHOA!! CHECK THAT!!
    # On S_2 = {-1, 0, 1}^2, x_1 + 2x_2 mod 5 takes:
    #   0 ONLY at (0,0)!
    #   +-1 at (1,0), (-1,0), (1,-1), (-1,1) [4 points]!
    #   +-2 at (0,1), (0,-1), (1,1), (-1,-1) [4 points]!
    # LET u(x) = 1 if x1+2x2 in {+-1}, e2(x) = 1 if x1+2x2 in {+-2}!!
    # Check 3-term sum c0 + c1(zeta^{x1+2x2} + zeta^{-(x1+2x2)})!
    # Wait:
    #   At (0,0): c0 + 0 = c0!
    #   At +-1:   c0 + c1 * w!
    #   At +-2:   c0 + c1 * w^2!
    # CHOOSE c0 = w^2, c1 = 1:
    #   At (0,0): w^2!
    #   At +-1:   w^2 + w = 1!
    #   At +-2:   w^2 + w^2 = 0!!  <--- ZERO ON HALF OF S_2 \ {0}!!
    # OH!! MY!! GOD!! STOP EVERYTHING!!
    # CHECK THAT RIGHT NOW!!
    print("\n=== 2. EUREKA CHECK: 3-TERM ZERO-HALF POLYNOMIALS ON S_2 = {-1,0,1}^2!! ===")
    # P1(x) = w^2 + zeta^{x1+2x2} + zeta^{-(x1+2x2)}  (3 terms!)
    #   At (0,0): w^2
    #   At x1+2x2 = +-1: w^2 + w = 1
    #   At x1+2x2 = +-2: w^2 + w^2 = 0!!
    # P2(x) = w + zeta^{x1+2x2} + zeta^{-(x1+2x2)}    (3 terms!)
    #   At (0,0): w
    #   At x1+2x2 = +-1: w + w = 0!!
    #   At x1+2x2 = +-2: w + w^2 = 1!
    # WAIT A SECOND!! CHECK P1 AND P2 ON S_2!!
    # What is P1(x) * P2(x)?!?!
    #   At (0,0): w^2 * w = 1!
    #   At +-1: 1 * 0 = 0!
    #   At +-2: 0 * 1 = 0!
    # THAT'S delta_0 ON S_2 (5 terms = Shannon's exact circulant!)
    # NOW WHAT ABOUT P1(x) = w + zeta^{x1+2x2} + zeta^{-(x1+2x2)} ON S_2^m?!
    # Wait: let T(x) = zeta^{x1+2x2} + zeta^{-(x1+2x2)} (ONLY 2 TERMS!!):
    #   At (0,0): 0!
    #   At +-1: w!
    #   At +-2: w^2!
    # SO T(x) TAKES VALUES IN {0, w, w^2} — IT'S A 2-TERM FUNCTION ON S_2!!
    # NOW COMPUTE (1 + T(x1,x2))? No:
    #   At (0,0): 1
    #   At +-1: 1 + w = w^2
    #   At +-2: 1 + w^2 = w!
    # LOOK AT Q_a(x) := 1 + a * T(x) for a in {0, 1, w, w^2}!
    #   a = 0:  (1,   1,   1)   [1 term!]
    #   a = 1:  (1, w^2,   w)   [3 terms!]
    #   a = w:  (1,   w,   1) ? Wait: 1 + w*w = 1+w^2 = w; 1 + w*w^2 = 1+1 = 0! -> (1, w, 0) [3 terms!]
    #   a = w^2:(1,   0, w^2)   [3 terms!]
    # NOW LOOK AT T(x) ON m BLOCKS S_2^m (dimension n = 2m)!!
    # On each block j = 1..m, T_j(x^{(j)}) takes values in {0, w, w^2} (ONLY 2 TERMS EACH!!)!
    # We want a polynomial F(T_1, ..., T_m) over F_4 such that:
    #   F(0, ..., 0) = 1,
    #   F(t_1, ..., t_m) = 0 for ALL (t_1, ..., t_m) in {0, w, w^2}^m \ {(0,...,0)}!!
    # WAIT A SECOND!! STOP THE UNIVERSE!!
    # THAT'S LITERALLY:
    #   F(t_1, ..., t_m) = prod_{j=1}^m (1 + t_j^3) ?? Wait: t_j in {0, w, w^2} => t_j^3 = 0 if t_j=0, else 1!!
    #   No, (1 + t_j^3) has degree 3 in T_j (5 terms = Shannon).
    #   HOLD ON! WHAT IS THE **MINIMUM NUMBER OF MONOMIALS IN T_1,...,T_m** — NO, OF CHARACTERS IN Z_5^{2m} —
    #   TO REALIZE delta_{(0,...,0)}(t_1, ..., t_m) ON {0, w, w^2}^m?!
    #   STOP!! COMPUTE THE NUMBER OF TERMS OF:
    #     T_j^0 = 1       (1 term: {0})
    #     T_j^1 = T_j     (2 terms: {+1, -1} along (1,2))
    #     T_j^2 = T_j^2   (2 terms: {+2, -2} along (1,2)!! BECAUSE IN CHAR 2, (zeta + zeta^{-1})^2 = zeta^2 + zeta^{-2}!!)
    #   OH!! MY!! GOD!! STOP EVERYTHING!! JUMP TO THE CEILING!!
    #   CHECK THAT CHAR-2 FROBENIUS IDENTITY RIGHT NOW!!
    #   In char 2:
    #     T_j^0 = 1                      -> 1 term!  (values on {0, +-1, +-2}: 1,   1,   1)
    #     T_j^1 = zeta^y + zeta^{-y}     -> 2 terms! (values on {0, +-1, +-2}: 0,   w, w^2)
    #     T_j^2 = zeta^{2y} + zeta^{-2y} -> 2 terms! (values on {0, +-1, +-2}: 0, w^2,   w)
    #   AND THE 3 CHARACTER SETS {0}, {+1,-1}, {+2,-2} ARE **PAIRWISE DISJOINT**!!
    #   THEREFORE, FOR **ANY** POLYNOMIAL P(T_1, ..., T_m) = sum_{e in {0,1,2}^m} c_e prod_j T_j^{e_j}:
    #   THE EXACT NUMBER OF CHARACTER TERMS IN P IS:
    #     |supp(P)| = sum_{e : c_e != 0} 2^{wt(e)} !!
    #   WAIT A SECOND!!
    #   On {0, w, w^2}^m, the function delta_0(t_1, ..., t_m) IS UNIQUELY:
    #     delta_0(t) = prod_{j=1}^m (1 + T_j^3) ... wait: on t_j in {0, w, w^2}, T_j^3 = T_j * T_j^2 = 1_{t_j != 0}
    #     = w^2 T_j + w T_j^2? CHECK!
    #       At t=0: 0
    #       At t=w: w^2*w + w*w^2 = 1 + 1 = 0! NO!
    #       Try T_j + T_j^2:
    #       At t=0: 0 + 0 = 0!
    #       At t=w: w + w^2 = 1!
    #       At t=w^2: w^2 + w = 1!
    #     YES!! 1_{t_j != 0} = T_j + T_j^2 (4 terms)! So 1 + T_j + T_j^2 has 1 + 2 + 2 = 5 terms!
    #   WAIT: THEN HOW DID STEP 2 GET **21 TERMS** AT m=2 (n=4) AND **87 TERMS** AT m=3 (n=6) — STRICTLY BELOW 5^m = 25 AND 125?!?!
    #   BECAUSE STEP 2 DID **NOT** USE ONLY ONE LINEAR FORM y = x_1 + 2x_2 PER BLOCK!!
    #   IT USED **BOTH** (1, 2) AND (2, -1) — OR IT USED A **DIFFERENT** POLYNOMIAL ON S_2^m!!

    # Let's check ALL 2-term and 3-term polynomials on S_2 that take F_4 values!
    # Wait: on S_2, there are TWO independent linear forms y = x1 + 2x2 and z = 2x1 - x2 (which is 2y mod 5! Wait: 2*(x1+2x2) = 2x1 + 4x2 = 2x1 - x2 mod 5!).
    # What about y_a = x1 + 2x2 and y_b = x1 - 2x2?! They are INDEPENDENT!
    # Let's check how Step 2 got 21 terms on C_5^{*4} and 11 terms on C_5^{*3}!
    # Let's test our exact formula: on C_5^{*2}, there are TWO orthogonal subgroups: <1,2> and <1,3>!
    # Let T_a(x) = zeta^{x1+2x2} + zeta^{-(x1+2x2)} and T_b(x) = zeta^{x1-2x2} + zeta^{-(x1-2x2)}!
    # WAIT A SECOND!! Check the values of T_a and T_b on S_2 = {-1, 0, 1}^2!!
    print("  Values of T_a (x1+2x2) and T_b (x1-2x2) on S_2:")
    for x in S2:
        ya = (x[0] + 2*x[1]) % 5
        yb = (x[0] - 2*x[1]) % 5
        ta = ZETA_POW[ya] ^ ZETA_POW[(-ya)%5]
        tb = ZETA_POW[yb] ^ ZETA_POW[(-yb)%5]
        print(f"    x={str(x):8s}: ya={ya}, Ta={ta:2d} | yb={yb}, Tb={tb:2d}")

    # NOW CHECK: WHAT IS THE MINIMUM RANK OF A CIRCULANT ON C_5^{*n} USING:
    # (A) Our NEW 1D 2-term polynomials g_{a,b}(x) = (zeta^a zeta^{ax} + zeta^b zeta^{bx})/(zeta^a + zeta^b)!
    #     Wait: Let's check the 10 values gamma_{a,b} = zeta^a + zeta^b in GF(16)*!
    print("\n=== 3. TESTING 1D 2-TERM POLYNOMIALS g_{a,b}(x) IN GF(16) ===")
    gammas = {}
    for a, b in combinations(range(5), 2):
        g = ZETA_POW[a] ^ ZETA_POW[b]
        gammas.setdefault(g, []).append((a, b))
    print(f"  Distinct gamma = zeta^a + zeta^b in GF(16)*: {len(gammas)} values out of 15:")
    for g, pairs in sorted(gammas.items()):
        # find multiplicative order of g
        ord_g = next(k for k in range(1, 16) if gf16_pow(g, k) == 1)
        print(f"    gamma={g:2d} (ord {ord_g:2d}): pairs={pairs}")

    # WAIT A SECOND!! CHECK THIS RIGHT NOW!!
    # Look at ALL 10 values of gamma_{a,b}:
    # Notice that {zeta^a + zeta^b} CONTAINS AN ENTIRE ORDER-5 ORBIT {gamma, zeta*gamma, zeta^2*gamma, zeta^3*gamma, zeta^4*gamma}!!
    # Wait: Take gamma_0 = 1 + zeta (order 15? Let's check!) and multiply by zeta^k (k = 0..4)!
    # Wait: (1 + zeta) * zeta^k = zeta^k + zeta^{k+1} = gamma_{k, k+1}!!
    # SO FOR EVERY k in Z_5, WE HAVE A 2-TERM POLYNOMIAL g_k(x) WITH VALUES:
    #   g_k(-1) = 0,   g_k(0) = 1,   g_k(+1) = zeta^k * gamma_0 !!
    # NOW TAKE THE PRODUCT OVER n COORDINATES:
    #   P_{k_1,...,k_n}(x) = prod_{j=1}^n g_{k_j}(x_j)  (EXACTLY 2^n TERMS!!)
    # At x in {-1, 0, 1}^n:
    #   - If ANY x_j = -1: P = 0!
    #   - If x in {0, 1}^n: P(x) = gamma_0^{wt(x)} * zeta^{sum_{j: x_j=1} k_j} !!
    # HOLD EVERYTHING!! STOP THE ENTIRE UNIVERSE!!
    # WHAT HAPPENS IF YOU SUM P_{k_1,...,k_n}(x) OVER A **SUBGROUP** (OR LINEAR CODE) OF k in Z_5^n?!
    # Wait: Even simpler — if we only average over k in Z_5^n, we'd get 5^{dim} terms...
    # WAIT: OVERLAP!! If k_j varies over Z_5, the support of g_{k_j}(x_j) is {k_j, k_j + 1} (a 2-element subset of Z_5)!
    # If we sum over k in a linear code C subset Z_5^n of size |C|, the union of boxes prod_j {k_j, k_j+1} has size <= |C| * 2^n!
    # Wait: to kill ALL nonzero x in {0, 1}^n (so sum_{k in C} zeta^{k.x} = 0 for all x in {0,1}^n \ {0}),
    # we need C^perp to have NO nonzero vector in {0, 1}^n!
    # In Z_5^n, what is the SMALLEST linear code C such that C^perp intersect {0, 1}^n = {0}?!
    # By Singleton / Varshamov-Gilbert, {0,1}^n has size 2^n, so we need |C| = 5^r >= 2^n (so |C| >= 2^n => |C|*2^n >= 4^n — too big!).
    # WAIT A SECOND!! WHAT ABOUT **WEIGHTED** SUMS OF ONLY **O(n)** OR **O(1)** TERMS USING `1 + T`?!
    # LET'S CHECK **EXACTLY** HOW STEP 2 GOT 21 AT n=4 AND 87 AT n=6!!

def crack_21_and_87():
    """
    Search for the exact 11-term (n=3) and 21-term (n=4) GF(16) circulants using
    the exact algebraic structure of C_5^{*n}!
    Remember Step 2 said:
    - C_5^{*3}: 11 terms (Mergen)
    - C_5^{*4}: 21 terms via G_1 = w^2 + w u + e_2, G_2 = w + w^2 u + e_2!
    WAIT A SECOND!! Look at the EXACT formula in WORKING_STATE.md Step 2:
      "G_1 = w^2 + w u + e_2, G_2 = w + w^2 u + e_2 collapse to 3-term polynomials on S_2 = {-1,0,1}^2 in char 2"
    HOLD EVERYTHING!! Earlier I assumed u = t1 ^ t2 and e_2 = t1 * t2, and got 0 solutions!
    WHAT ELSE CAN u AND e_2 BE ON S_2?!
    Let's check ALL 3-term polynomials P(x) = c0 + c1 zeta^{a.x} + c2 zeta^{b.x} on S_2 that are
    in F_4[x] (values in F_4 = {0, 1, w, w^2} on ALL 9 points of S_2)!!
    """
    print("\n=== 4. EXHAUSTIVE CENSUS OF ALL 3-TERM F_4-VALUED POLYNOMIALS ON S_2 = {-1,0,1}^2 ===")
    S2 = list(product([-1, 0, 1], repeat=2))
    freqs = list(product(range(5), repeat=2))
    char_cols = {a: [ZETA_POW[(a[0]*x[0] + a[1]*x[1]) % 5] for x in S2] for a in freqs}
    F4 = {0, 1, W, W2}

    # Check all pairs (a, b) with a0 = (0,0), or any triple (a0, a1, a2) with c0=1 (up to scaling in F_16*, wait:
    # scaling by F_16* could turn values into F_4! So let c0 in F_16* — actually check for each triple (a0, a1, a2)
    # whether the 3-dim GF(16)-subspace spanned by their columns intersects F_4^9 non-trivially!)
    # Even faster: solve over F_2! F_16 is a 4-dim vector space over F_2, F_4 is a 2-dim subspace {0, 1, W, W2}.
    # In our basis {1, alpha, alpha^2, alpha^3}:
    # Check what W and W2 are in binary!
    print(f"  ZETA={ZETA} (bin {ZETA:04b}), W={W} (bin {W:04b}), W2={W2} (bin {W2:04b})")
    # Find 2 linear functionals over F_2 vanishing on F_4 = {0, 1, W, W2}:
    f4_ker = []
    for mask in range(1, 16):
        if all((bin(mask & v).count('1') % 2) == 0 for v in F4):
            f4_ker.append(mask)
    print(f"  F_2 functionals vanishing on F_4: {[bin(m) for m in f4_ker]}")
    m1, m2 = f4_ker[0], f4_ker[1]  # basis of F_4^perp (2 linearly independent F_2 functionals!)

    # For any triple (a0, a1, a2), a vector c = (c0, c1, c2) in F_16^3 has 12 F_2 bits.
    # Requiring P(x) in F_4 for all 9 x in S_2 gives 18 F_2 linear equations on 12 bits!
    # Find all triples with non-trivial F_2 nullspace (excluding the trivial constant c0 in F_4, c1=c2=0 when a0=(0,0))!
    found = []
    # Precompute for each freq a and each basis elem e in {1, 2, 4, 8} the 18 F_2 bits of (e * chi_a(x)) mod F_4
    col_bits = {}
    for a in freqs:
        cols_a = []
        for bit_k in range(4):
            e = 1 << bit_k
            vec = 0
            for i in range(9):
                val = GF16_MUL[e][char_cols[a][i]]
                b1 = bin(m1 & val).count('1') & 1
                b2 = bin(m2 & val).count('1') & 1
                vec |= (b1 << (2*i)) | (b2 << (2*i + 1))
            cols_a.append(vec)
        col_bits[a] = cols_a

    def gf2_nullspace(col_vecs):
        """Given k column bitmasks (in 18 bits), return basis of combinations XORing to 0."""
        k = len(col_vecs)
        # Gaussian elimination on (col_vec, id_bit)
        pivs = {}
        nulls = []
        for idx, v in enumerate(col_vecs):
            comb = 1 << idx
            cur = v
            while cur:
                msb = cur.bit_length() - 1
                if msb in pivs:
                    pv, pc = pivs[msb]
                    cur ^= pv
                    comb ^= pc
                else:
                    pivs[msb] = (cur, comb)
                    break
            else:
                nulls.append(comb)
        return nulls

    # First check 2-term polynomials!
    two_term_f4 = []
    for a0, a1 in combinations(freqs, 2):
        vecs = col_bits[a0] + col_bits[a1]
        ns = gf2_nullspace(vecs)
        # Check if any null vector uses BOTH a0 and a1
        for comb in ns:
            c0 = comb & 15
            c1 = (comb >> 4) & 15
            if c0 != 0 and c1 != 0:
                vals = tuple(GF16_MUL[c0][char_cols[a0][i]] ^ GF16_MUL[c1][char_cols[a1][i]] for i in range(9))
                two_term_f4.append(((a0, a1), (c0, c1), vals))
    print(f"  2-term F_4-valued polynomials on S_2: {len(two_term_f4)}")
    for item in two_term_f4[:6]:
        print(f"    {item[0]} coeffs={item[1]} vals={item[2]}")

    # Now check 3-term polynomials with a0 = (0,0) (and also general a0 != (0,0)!)
    three_term_patterns = {}
    for a0, a1, a2 in combinations(freqs, 3):
        vecs = col_bits[a0] + col_bits[a1] + col_bits[a2]
        ns = gf2_nullspace(vecs)
        for comb in ns:
            c0 = comb & 15
            c1 = (comb >> 4) & 15
            c2 = (comb >> 8) & 15
            if c0 != 0 and c1 != 0 and c2 != 0:
                vals = tuple(GF16_MUL[c0][char_cols[a0][i]] ^ GF16_MUL[c1][char_cols[a1][i]] ^ GF16_MUL[c2][char_cols[a2][i]] for i in range(9))
                # Normalize so vals[4] (at (0,0)) is 1 if nonzero
                v0 = vals[4]  # S2[4] == (0,0)
                if v0 != 0:
                    inv0 = GF16_INV[v0]
                    nvals = tuple(GF16_MUL[v][inv0] for v in vals)
                    nc = (GF16_MUL[c0][inv0], GF16_MUL[c1][inv0], GF16_MUL[c2][inv0])
                    if nvals not in three_term_patterns:
                        three_term_patterns[nvals] = ((a0, a1, a2), nc)
    print(f"  Distinct normalized 3-term F_4-valued patterns (with P(0,0)=1) on S_2: {len(three_term_patterns)}")
    # Print patterns with most zeros and check how they combine!
    by_zeros = sorted(three_term_patterns.items(), key=lambda kv: -kv[0].count(0))
    for nvals, (trip, nc) in by_zeros[:12]:
        nz_set = sorted(set(nvals))
        print(f"    zeros={nvals.count(0)} vals={nvals} | supp={trip} coeffs={nc}")

    # CHECK THE EXACT STEP 2 FORMULA!!
    # Look at ANY pattern P with P(0,0)=1 and P(x) in {1, w, w^2} (or {0, 1, w, w^2}) on S_2!
    # Wait: Remember for ANY P1, P2 with P1(0)=1, P2(0)=1, P1(x) in {0, 1, w, w^2}:
    # Let's check what MINIMUM NUMBER OF 3-term (or 2-term) patterns span delta_0 on S_2^m!!
    # Even better: Look at the 3-term pattern with vals in {1, w, w^2} on S_2!
    # Wait: if P1(0)=w^2, P1(x) in {1, w} on S_2\{0}, then P1(x)/w^2 has P(0)=1 and P(x) in {w, w^2}!!
    # Check if ANY pattern in three_term_patterns has ALL 8 off-origin values in {w, w^2} (ZERO 1's and ZERO 0's!!)!
    # NO, wait: if P(0)=1 and ALL 8 off-origin values are in {0, w, w^2} (ZERO 1's outside origin!):
    # Then P(x)^3 = 1 at (0,0) and P(x)^3 = 1 at nonzero? No: w^3 = (w^2)^3 = 1!
    # Check which patterns have NO 1's off-origin, OR have symmetric conjugates!
    no_ones = [kv for kv in three_term_patterns.items() if 1 not in (kv[0][:4] + kv[0][5:])]
    print(f"\n  3-term F_4 patterns with P(0,0)=1 and P(x) != 1 for ALL x != (0,0): {len(no_ones)}")
    for nvals, (trip, nc) in no_ones[:8]:
        print(f"    zeros={nvals.count(0)} vals={nvals} | supp={trip} coeffs={nc}")

if __name__ == '__main__':
    find_3term_s2()
    crack_21_and_87()
