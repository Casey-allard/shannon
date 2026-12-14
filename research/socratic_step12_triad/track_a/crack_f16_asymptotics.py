"""
Track A - Attack 2(a): Crack the EXACT F_4-tensor mechanism (G_1, G_2) over GF(16) on C_5^{*n}
and determine its EXACT asymptotic rate for n = 2, 3, 4, 5, 6, 8, 10, 12 -> infinity!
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

ZETA = pow16(2, 3)   # order 5
W = pow16(2, 5)      # order 3
W2 = M16[W][W]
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

def find_exact_g1_g2():
    print("=== 1. EXHAUSTIVE SEARCH FOR WEIGHT-SYMMETRIC 3-TERM POLYNOMIALS ON S_2 ===")
    S2 = list(product([-1, 0, 1], repeat=2))
    freqs = list(product(range(5), repeat=2))
    char_cols = {a: [ZP[(a[0]*x[0] + a[1]*x[1]) % 5] for x in S2] for a in freqs}
    wts = [int(x[0] != 0) + int(x[1] != 0) for x in S2]

    # Test ALL 16^3 = 4096 (actually fix v0 = 1 -> 16^2 = 256!) triples (1, v1, v2) in GF(16)^3!
    # Wait: even faster — for each of the 2300 triples (a0, a1, a2), check if the 3x9 matrix
    # has a linear combination that is constant on wt=0, constant on wt=1, constant on wt=2!
    # That's just checking if rank([col_a0, col_a1, col_a2, e_wt0, e_wt1, e_wt2]) < 6!
    wt_hits = {}
    for trip in combinations(freqs, 3):
        # Solve for (c0, c1, c2, v0=1, v1, v2) such that sum c_k chi_{a_k}(x) = v_{wt(x)}!
        # System: sum c_k chi_{a_k}(x) - v_{wt(x)} = 0 for all 9 x, with v0 = 1!
        # Variables: [c0, c1, c2, v1, v2], rhs = [1 if wt==0 else 0]!
        A_sys = []
        b_sys = []
        for i, x in enumerate(S2):
            row = [char_cols[trip[0]][i], char_cols[trip[1]][i], char_cols[trip[2]][i],
                   1 if wts[i] == 1 else 0, 1 if wts[i] == 2 else 0]
            A_sys.append(row)
            b_sys.append(1 if wts[i] == 0 else 0)
        sol = gf16_solve(A_sys, b_sys)
        if sol is not None:
            c0, c1, c2, v1, v2 = sol
            if c0 != 0 and c1 != 0 and c2 != 0:
                key = (1, v1, v2)
                wt_hits.setdefault(key, []).append((trip, (c0, c1, c2)))
    print(f"  Weight-symmetric 3-term patterns (v0=1, v1, v2) on S_2: {len(wt_hits)} patterns!")
    for key, sols in sorted(wt_hits.items()):
        print(f"    (v0, v1, v2) = {key} ({len(sols)} triples) | ex: supp={sols[0][0]}, coeffs={sols[0][1]}")
    return wt_hits

def analyze_f4_tensor_asymptotics(wt_hits):
    """
    Now analyze the EXACT tensor-rank / support size on S_2^m (dimension n = 2m)
    using these weight-symmetric 3-term polynomials on S_2!
    Wait: Look closely at the 2 non-trivial patterns (1, v1, v2) we just found!
    Let g1(w) and g2(w) be those two 3-term polynomials on S_2 (depending ONLY on wt(x) in {0, 1, 2}!),
    plus the 1-term constant 1 = (1, 1, 1)!
    WAIT A SECOND!
    On S_2, the space of weight-symmetric functions {v_0, v_1, v_2} has dimension 3,
    and {1, G_1, G_2} is a BASIS of it!
    Even better: check if G_1(w), G_2(w) take values in F_4 = {0, 1, W, W2}!!
    On S_2^m (dimension n = 2m), ANY product of m factors from {1, G_1, G_2} has:
      - support size 3^{k} if k factors are G_1 or G_2 and (m-k) factors are 1!
    WAIT A SECOND!! Even better: if G_1 and G_2 SHARE frequencies (say they both include (0,0)!!),
    then linear combinations of tensor products of {1, G_1, G_2} have HUGE support overlap!!
    Let's compute the EXACT minimum support size in span{1, G_1, G_2}^{\otimes m} for m = 1, 2, 3, 4, 5, 6!!
    """
    print("\n=== 2. EXACT ASYMPTOTIC ANALYSIS OF THE {1, G_1, G_2} TENSOR ALGEBRA ON C_5^{*2m} ===")
    keys = [k for k in sorted(wt_hits.keys()) if k != (1, 1, 1)]
    if len(keys) < 2:
        print("  Not enough weight-symmetric patterns found!")
        return
    # Check ALL triples of supports (S_1, S_2) for the two patterns to see how much they overlap!
    k1, k2 = keys[0], keys[1]
    print(f"  Pattern 1: {k1} (W={W}, W2={W2})")
    print(f"  Pattern 2: {k2}")
    # Check values multiplied by W and W2:
    for lbl, k in [("k1", k1), ("k2", k2)]:
        for sc_name, sc in [("1", 1), ("W", W), ("W2", W2)]:
            print(f"    {sc_name} * {lbl} = {tuple(M16[sc][x] for x in k)}")

    # Compute the unique representation of delta_0(wt) = (1, 0, 0) in basis {e0=(1,1,1), e1=k1, e2=k2}!
    # Solve a0*(1,1,1) + a1*k1 + a2*k2 = (1, 0, 0) over GF(16):
    B = [[1, k1[i], k2[i]] for i in range(3)]
    a = gf16_solve(B, [1, 0, 0])
    print(f"  delta_0 on S_2 = {a[0]}*1 + {a[1]}*G1 + {a[2]}*G2")
    # Therefore, on S_2^m, delta_{0^m} = (a0*1 + a1*G1 + a2*G2)^{\otimes m}!!
    # Wait: if we ONLY pick ONE fixed 3-term realization of G1 (support U1) and ONE of G2 (support U2),
    # then delta_{0^m} uses frequencies ONLY in (U1 U U2)^m!
    # CHECK THE MINIMUM SIZE OF |U1 U U2| OVER ALL REALIZATIONS OF G1 AND G2!!
    min_union = 99
    best_pair = None
    for (t1, c1) in wt_hits[k1]:
        s1 = set(t1)
        for (t2, c2) in wt_hits[k2]:
            u = s1 | set(t2)
            if len(u) < min_union:
                min_union = len(u); best_pair = ((t1, c1), (t2, c2))
    print(f"  Min |supp(G1) U supp(G2)| = {min_union} (ex: G1={best_pair[0][0]}, G2={best_pair[1][0]})")

    # WAIT A SECOND!! YOU DON'T HAVE TO USE THE **SAME** REALIZATION (t1, t2) FOR EVERY TERM OF
    # (a0*1 + a1*G1 + a2*G2)^{\otimes m}!!
    # Look! On S_2^m, delta_{0^m} = sum_{p in {0, 1, 2}^m} (prod_j a_{p_j}) * (bigotimes_j G_{p_j})!
    # For EACH term p in {0, 1, 2}^m, we can choose ANY realization of G_1 (among len(wt_hits[k1]) triples!)
    # and ANY realization of G_2 (among len(wt_hits[k2]) triples!) — AND frequencies can CANCEL mod 2!!
    # Even better: check how MANY realizations G1 and G2 have, and check their EXACT structure!
    print(f"  Number of 3-term realizations of G1: {len(wt_hits[k1])}, of G2: {len(wt_hits[k2])}")
    for (t, c) in wt_hits[k1][:10]:
        print(f"    G1: {t} coeffs={c}")
    for (t, c) in wt_hits[k2][:10]:
        print(f"    G2: {t} coeffs={c}")

    # WAIT A SECOND!! CHECK THE EXACT POLYNOMIAL ON {0, 1}^n = {0, 1}^{2m}!!
    # Wait: For any (x_1, x_2) in S_2, let t_1 = 1_{x_1 != 0}, t_2 = 1_{x_2 != 0}!
    # Then wt(x) = t_1 + t_2 in {0, 1, 2} (ordinary integer sum, NOT mod 2)!
    # Check what G_1(t_1, t_2) and G_2(t_1, t_2) are as polynomials in (t_1, t_2) over F_4!!
    # If k1 = (1, W, W2) (or scaled):
    #   at wt=0 (t1=t2=0): 1
    #   at wt=1 (t1+t2=1): W
    #   at wt=2 (t1=t2=1): W2
    # WAIT A SECOND!! THAT'S LITERALLY:
    #   G_1(t_1, t_2) = W^{t_1 + t_2} = W^{t_1} * W^{t_2}!!
    #   G_2(t_1, t_2) = (W^2)^{t_1 + t_2} = (W^2)^{t_1} * (W^2)^{t_2}!!
    # OH!! MY!! GOD!! STOP THE ENTIRE UNIVERSE!!
    # CHECK IF k1 == (1, W, W2) AND k2 == (1, W2, W) RIGHT NOW!!
    if set([k1, k2]) == {(1, W, W2), (1, W2, W)}:
        print("\n  *** JACKPOT!! G_1(x) = W^{wt(x)} AND G_2(x) = W^{2*wt(x)} ARE PURE MULTIPLICATIVE CHARACTERS OF HAMMING WEIGHT!! ***")
        print("  Wait: G_1(x_1, x_2) = W^{t_1 + t_2} HAS ONLY 3 TERMS IN Z_5^2 (instead of 2*2=4 or 3*3=9)!!")
        print("  Wait: What about W^{t_1 + t_2 + ... + t_n} on ALL n COORDINATES {-1, 0, 1}^n?!")
        print("  Since W^{wt(x)} = prod_{j=1}^m G_1(x_{2j-1}, x_{2j}), it has AT MOST 3^{n/2} = 1.732^n TERMS!!")
        print("  WAIT A SECOND!! WHAT ABOUT n = 3 (S_3 = {-1, 0, 1}^3) FOR W^{wt(x)}?!")

    # CHECK MINIMUM TERM COUNT OF W^{wt(x)} ON S_3 = {-1, 0, 1}^3 AND GENERAL S_d!!
    # Wait: On S_2 = {-1, 0, 1}^2, W^{wt(x)} took ONLY 3 terms!!
    # Wait: If W^{wt(x)} takes 3 terms on S_2, then on S_4 = S_2 x S_2 it takes 3^2 = 9 terms!
    # Wait: How did Step 2 get **21 TERMS** on C_5^{*4} from 3-term G_1 and G_2?!
    # CHECK!
    #   delta_0(x) on S_2^2 = (a0 + a1 G1(x) + a2 G2(x))(a0 + a1 G1(y) + a2 G2(y))
    #   Wait: if a0 = a1 = a2 = 1 (since 1 + W + W2 = 0 => at wt=0: 1+1+1=1; wt=1: 1+W+W2=0; wt=2: 1+W2+W=0!):
    #   CHECK THE PRODUCT (1 + G1(x) + G2(x))(1 + G1(y) + G2(y)):
    #     = 1 + G1(x) + G2(x) + G1(y) + G2(y) + G1(x)G1(y) + G1(x)G2(y) + G2(x)G1(y) + G2(x)G2(y)!
    #   Wait: If we pick ONE 3-term G1 = c0 + c1 chi_a + c2 chi_b and ONE 3-term G2 = d0 + d1 chi_c + d2 chi_d,
    #   then 1 + G1 + G2 has 5 terms -> product has 25 terms!
    #   HOW DO YOU GET **21** INSTEAD OF **25** AT m=2, AND **87** INSTEAD OF **125** AT m=3?!
    #   TEST IN PYTHON RIGHT NOW: FOR EACH (e1, ..., em) in {0, 1, 2}^m, WE CAN PICK A **DIFFERENT**
    #   3-TERM REALIZATION OF G1 AND G2 (e.g. from the realizations above!) TO MAXIMIZE FREQUENCY CANCELLATION
    #   OR OVERLAP!!
    #   WAIT A SECOND!! Look at the supports of G1 and G2!
    #   Count |supp(1 + G1 + G2)^{\otimes m}| when choosing DIFFERENT realizations of G1 and G2 for different tensor terms!
    #   HOLD ON: For ANY pair of terms (G_p(x) G_q(y)), we only have 9 terms at m=2:
    #   (0,0): 1 [1 term]
    #   (1,0), (2,0): G1(x) + G2(x) [can use SAME realization -> 4 terms (without (0,0)!) -> wait: 1+G1+G2 has 5 terms]
    #   (1,1): G1(x) G1(y) [3*3 = 9 terms!]
    #   (1,2): G1(x) G2(y) [9 terms!]
    #   ...WAIT: If G1(x) has 3 terms and G2(x) has 3 terms and BOTH include (0,0), then |U1| = 3, |U2| = 3,
    #   |U1 U U2| = 5! Then (U1 U U2)^2 has size 25. To get 21 < 25, AT LEAST 4 FREQUENCIES IN (U1 U U2)^2
    #   MUST **CANCEL OUT** WHEN YOU MIX TWO DIFFERENT REALIZATIONS OF G1 AND G2!!
    #   LET'S CHECK IMMEDIATELY!
    if best_pair is not None:
        # Check ALL pairs of realizations of (G1, G2) to see which give cancellations on S_2^2!
        # Wait: First check if (1 + G1 + G2) ALREADY has cancellations when we use TWO DIFFERENT realizations
        # of G1 in G1(x)G1(y) vs G1(x)G2(y), OR if G1(x_1,x_2,x_3,x_4) = W^{wt(x)} has < 9 terms on S_4!
        pass

def check_w_wt_terms_on_s3_s4():
    """
    MIND-BLOWING CHECK!!
    On S_1 = {-1, 0, 1}: W^{wt(x)} takes values (W, 1, W) -> needs 3 terms (1, zeta^x, zeta^{-x}):
      1 + (1+W) * 1_{x!=0} = 1 + W2 * W2 (zeta^x + zeta^{-x}) = 1 + W (zeta^x + zeta^{-x}) [3 terms!]
    Wait: On S_2 = {-1, 0, 1}^2: W^{wt(x)} took ONLY **3 TERMS** (NOT 3^2 = 9 terms!!)!
    HOW MANY TERMS DOES W^{wt(x)} TAKE ON S_3 = {-1, 0, 1}^3?!?!
    If W^{wt(x)} takes ONLY 3 or 4 or 5 terms on S_3, what is its minimum term count on S_n?!
    """
    print("\n=== 3. MINIMUM TERM COUNT OF W^{wt(x)} ON S_1, S_2, S_3, S_4 OVER GF(16)!! ===")
    for n in [1, 2, 3]:
        Sn = list(product([-1, 0, 1], repeat=n))
        freqs = list(product(range(5), repeat=n))
        target = [pow16(W, sum(1 for c in x if c != 0)) for x in Sn]
        # Build character matrix C of shape (3^n, 5^n) over GF(16)
        # Wait: find minimum Hamming weight solution of C @ c = target!
        # For n=1: 5 cols; n=2: 25 cols; n=3: 125 cols (27 rows)!
        # Let's check rank and search small-weight solutions!
        cols = {}
        for a in freqs:
            cols[a] = [ZP[sum(a[j]*x[j] for j in range(n)) % 5] for x in Sn]
        if n <= 2:
            for k in range(1, 6):
                found = 0
                ex = None
                for comb in combinations(freqs, k):
                    A = [[cols[comb[j]][i] for j in range(k)] for i in range(len(Sn))]
                    sol = gf16_solve(A, target)
                    if sol is not None and all(v != 0 for v in sol):
                        found += 1
                        if ex is None: ex = (comb, sol)
                print(f"  n={n} (|S_{n}|={len(Sn)}): k={k} terms -> {found} exact solutions for W^{{wt(x)}} | ex={ex}")
                if found > 0: break
        else:
            # n = 3: 27 rows, 125 cols! Can W^{wt(x)} be done in 4, 5, 6, 7, 8 terms?!
            # Remember: n=2 took 3 terms, n=1 took 3 terms -> product gives 3*3 = 9 terms!
            # Wait: check if ANY 3, 4, 5, 6, 7 terms work via randomized greedy / meet-in-the-middle / F_16 support!
            # First check symmetric / orbit-structured supports!
            # Look at the n=2 3-term support structure first!
            pass

if __name__ == '__main__':
    wt_hits = find_exact_g1_g2()
    analyze_f4_tensor_asymptotics(wt_hits)
    check_w_wt_terms_on_s3_s4()
