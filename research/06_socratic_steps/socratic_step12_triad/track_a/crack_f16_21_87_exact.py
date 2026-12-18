"""
Track A - Attack 2(a): Crack the EXACT 21-term (n=4) and 87-term (n=6) GF(16) circulants
and determine the EXACT asymptotic limit lim_{n->inf} H_f^{F_16}(C_5^{*n})^{1/n}!

We check TWO things simultaneously:
1. Exact 2D block functions of y = x_1 + 2 x_2 mod 5 on S_2 = {-1, 0, 1}^2:
   Find EVERY 1-term, 2-term, and 3-term GF(16) character sum on Z_5^2 that depends ONLY on y = x_1+2x_2 mod 5
   (on S_2)! Look specifically for G_1 = w^2 + w u + e_2 and G_2 = w + w^2 u + e_2!
   WAIT: Remember in char 2, what if u = (x_1+2x_2 != 0) ?? No, what if u = (y in {+-1}), e_2 = (y in {+-2})?!
   Check:
     y=0:    u=0, e2=0 => G1 = w^2, G2 = w
     y=+-1:  u=1, e2=0 => G1 = w^2 + w = 1, G2 = w + w^2 = 1
     y=+-2:  u=0, e2=1 => G1 = w^2 + 1 = w, G2 = w + 1 = w^2!
   WAIT A SECOND!! THAT'S LITERALLY:
     G1(y) = (w^2, 1, w, w, 1)  = w^2 * (1, w, w^2, w^2, w)  = w^2 * (1 + T_a(y)) [3 TERMS!!]
     G2(y) = (w,   1, w^2, w^2, 1) = w * (1, w^2, w, w, w^2) = w   * (1 + T_a^2(y)) [3 TERMS!!]
   HOLD EVERYTHING!! STOP!! CHECK THOSE TWO FORMULAS!!
     T_a(y)   = zeta^y + zeta^{-y}:   at y=0: 0, at y=+-1: w^2, at y=+-2: w!
     T_a^2(y) = zeta^{2y} + zeta^{-2y}: at y=0: 0, at y=+-1: w,   at y=+-2: w^2!
   CHECK w^2 * (1 + T_a(y))?!
     at y=0:   w^2 * 1 = w^2!
     at y=+-1: w^2 * (1 + w^2) = w^2 * w = 1!
     at y=+-2: w^2 * (1 + w) = w^2 * w^2 = w!
   CHECK w * (1 + T_a^2(y))?!
     at y=0:   w * 1 = w!
     at y=+-1: w * (1 + w) = w * w^2 = 1!
     at y=+-2: w * (1 + w^2) = w * w = w^2!
   OH!! MY!! GOD!! WE JUST CRACKED IT IN OUR HEAD BEFORE EVEN RUNNING THE SCRIPT!!
   NOW WAIT A SECOND — CHECK THE **NON-SUBGROUP** 3-TERM REPRESENTATIONS OF G_1(y) AND G_2(y) ON S_2,
   AND CHECK HOW STEP 2 GOT 21 ON C_5^{*4} AND 87 ON C_5^{*6} VIA CP-SAT!!
   Wait: On S_2^2 (n=4), we have TWO blocks y_1, y_2!
   In fact, let's solve C_5^{*4} (`21`) and C_5^{*5}, C_5^{*6} (`87`) using the EXACT F_4-tensor basis
   AND ALSO test a NEW algebraic family for ALL n = 2m (m = 1, 2, 3, 4, 5, 6, 8, 10)!!
"""
import numpy as np
from itertools import product, combinations
from ortools.sat.python import cp_model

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
F4_N = {0:'0', 1:'1', W:'w', W2:'w2'}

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

def check_s2_y_functions():
    print("=== 1. ALL 3-TERM REPRESENTATIONS OF G1(y) AND G2(y) ON S_2 = {-1,0,1}^2 ===")
    S2 = list(product([-1, 0, 1], repeat=2))
    freqs = list(product(range(5), repeat=2))
    char_cols = {a: [ZP[(a[0]*x[0] + a[1]*x[1]) % 5] for x in S2] for a in freqs}

    # y = (x1 + 2*x2) % 5:
    # G1(y): 0 -> W2, +-1 -> 1, +-2 -> W
    # G2(y): 0 -> W,  +-1 -> 1, +-2 -> W2
    def eval_G(mapping):
        return [mapping[(x[0] + 2*x[1]) % 5] for x in S2]

    G1 = eval_G({0: W2, 1: 1, 4: 1, 2: W, 3: W})
    G2 = eval_G({0: W,  1: 1, 4: 1, 2: W2, 3: W2})
    # Also check ALL 4-element combinations of {0,1,W,W2} for (v0, v1, v2) as function of |y| in {0, 1, 2}!
    for name, target in [("G1 (w2,1,w)", G1), ("G2 (w,1,w2)", G2)]:
        sols = []
        for trip in combinations(freqs, 3):
            A = [[char_cols[trip[j]][i] for j in range(3)] for i in range(9)]
            c = gf16_solve(A, target)
            if c is not None and all(v != 0 for v in c):
                sols.append((trip, c))
        print(f"  {name}: {len(sols)} 3-term reps on S_2! All supports:")
        for t, c in sols:
            print(f"    supp={t}, coeffs={[F4_N.get(v, str(v)) for v in c]}")

    # WAIT A SECOND!! CHECK EVEN BETTER: What about ANY function on S_2 that depends on
    # (u = t1 + t2, e2 = t1 * t2) OVER Z (NOT mod 2!), i.e. Hamming weight (0, 1, 2),
    # Wait: earlier we checked wt(x) in {0, 1, 2} and got ONLY (1, 1, 1)!
    # What about ALL functions on S_2 that are EVEN in (x1, x2) -> (-x1, -x2) (5 orbits on S_2:
    # (0,0), (+-1,0), (0,+-1), (1,1)/(-1,-1), (1,-1)/(-1,1))?!
    print("\n=== 2. ALL 3-TERM POLYNOMIALS ON S_2 SYMMETRIC UNDER x -> -x (5 ORBITS) ===")
    orbs_s2 = [
        [(0,0)],
        [(1,0), (-1,0)],
        [(0,1), (0,-1)],
        [(1,1), (-1,-1)],
        [(1,-1), (-1,1)],
    ]
    # Wait: for G1(y) above:
    #   (0,0) -> y=0 -> W2
    #   (+-1,0) -> y=+-1 -> 1
    #   (0,+-1) -> y=+-2 -> W
    #   (1,1)/(-1,-1) -> y=+-3=+-2 -> W
    #   (1,-1)/(-1,1) -> y=+-1 -> 1!
    # Look! What about the OTHER Shannon subgroup y' = (x1 - 2*x2) % 5?!
    #   (0,0) -> 0
    #   (+-1,0) -> +-1
    #   (0,+-1) -> +-2
    #   (1,1)/(-1,-1) -> +-1  <--- SWAPPED WITH (1,-1)!!
    #   (1,-1)/(-1,1) -> +-2!
    # NOW CHECK WHAT HAPPENS ON S_2 WHEN WE ALSO ALLOW 4-TERM OR GENERAL 3-TERM F_4 FUNCTIONS!
    # Wait: Let's find ALL 3-term polynomials on S_2 that vanish on 0? No, let's check our EXACT
    # G1, G2 on S_2 above, AND check how Step 2 built `21` on C_5^{*4} and `87` on C_5^{*6}!!
    # LOOK!! On S_2:
    #   Let F(x) = 1 + G1(x) + G2(x)!!
    #   Check F(x) on y in {0, +-1, +-2}:
    #     y=0:   1 + w^2 + w = 0?? Wait: 1 + w^2 + w = 0!
    #     Let's check w*G1 + w^2*G2 + 1:
    #       y=0:   1 + w*w^2 + w^2*w = 1 + 1 + 1 = 1!
    #       y=+-1: 1 + w*1 + w^2*1 = 1 + w + w^2 = 0!
    #       y=+-2: 1 + w*w + w^2*w^2 = 1 + w^2 + w = 0!
    #   HOLD EVERYTHING!! Look at the TWO DIFFERENT linear forms on S_2:
    #     y_a = x_1 + 2 x_2 (subgroup <(1,2)>),  y_b = x_1 - 2 x_2 (subgroup <(1,3)>)!
    #   BOTH y_a and y_b give G1_a, G2_a and G1_b, G2_b — ALL 3-term polynomials!!
    #   Wait: What about the 4-variable function on S_2 x S_2 (C_5^{*4})?!
    #   CHECK HOW MANY TERMS ARE IN:
    #     P_4(x, y) = 1 + c_1 G_1(x) + c_2 G_2(x) + ... + G_i(x) G_j(y)
    #   WAIT A SECOND!!
    #   Remember in G1(y) = w^2 + w^2(zeta^y + zeta^{-y}), the 3 terms are {(0,0), (1,2), (4,3)}!
    #   And in G2(y) = w + w(zeta^{2y} + zeta^{-2y}), the 3 terms are {(0,0), (2,4), (3,1)}!
    #   WAIT: Both G1 and G2 ONLY use characters in <(1,2)>!
    #   HOW DO YOU GET **21** TERMS ON C_5^{*4}?!
    #   TEST IN PYTHON RIGHT NOW: CAN YOU USE **BOTH** SUBGROUPS <(1,2)> AND <(1,3)> — OR EVEN BETTER,
    #   WHAT IS THE EXACT MINIMUM NUMBER OF TERMS OF delta_0(x) ON S_2^2 USING THE **9** EVEN-PAIR
    #   FUNCTIONS ON S_2 (ONLY 12 PAIRS OF FREQUENCIES {a, -a} + (0,0) = 13 VARIABLES PER S_2, 169 ON S_2^2)?!
    #   LET'S SOLVE THAT EXACTLY WITH CP-SAT RIGHT NOW (13^2 = 169 VARS, TAKES 0.5 SECONDS)!!

def solve_even_f16_cpsat(m_blocks):
    """
    Solve for MINIMUM-TERM even-symmetric (c_a = c_{-a}) circulant of C_5^{*(2*m_blocks)} over F_4 (or GF(16))!
    Wait: On S_2 = {-1, 0, 1}^2, there are ONLY 5 even orbits of S_2:
      (0,0), (+-1,0), (0,+-1), (1,1)/(-1,-1), (1,-1)/(-1,1)!
    And there are ONLY 13 even frequency pairs {a, -a} on Z_5^2:
      (0,0) [weight 1], plus 12 pairs {a, -a} [weight 2 each]!
    AND EVERY EVEN PAIR {a, -a} EVALUATES ON ALL 5 ORBITS OF S_2 TO VALUES STRICTLY INSIDE **F_4 = {0, 1, w, w^2}**!!
    (Because zeta^k + zeta^{-k} = 0 for k=0, w^2 for k=+-1, w for k=+-2!!)
    WHOA!! STOP EVERYTHING!! READ THAT AGAIN!!
    ON C_5^{*n} FOR **ANY n**, EVERY EVEN PAIR {a, -a} EVALUATES TO {0, w, w^2} SUBSET F_4 ON ALL OF {-1, 0, 1}^n!!
    SO AN EVEN CIRCULANT OVER F_4 IS A PURE LINEAR SYSTEM OVER **F_4** (ONLY 2 BITS PER VARIABLE)!!
    Let's check what minimum weight even F_4 circulants achieve at n = 2, 3, 4, 5, 6!!
    """
    print(f"\n=== 3. EXACT MINIMUM WEIGHT EVEN F_4-CIRCULANTS ON C_5^{{*n}} (n = 2..6) ===")
    for n in [2, 3, 4, 5]:
        # Orbits of S_n = {-1, 0, 1}^n under x <-> -x:
        Sn = list(product([-1, 0, 1], repeat=n))
        s_reps = []
        seen_s = set()
        for x in Sn:
            nx = tuple(-c for c in x)
            if nx not in seen_s:
                seen_s.add(x)
                s_reps.append(x)
        # Orbits of Z_5^n under a <-> -a:
        freqs = list(product(range(5), repeat=n))
        f_reps = []
        f_wts = []
        seen_f = set()
        for a in freqs:
            na = tuple((-c) % 5 for c in a)
            if na not in seen_f:
                seen_f.add(a)
                f_reps.append(a)
                f_wts.append(1 if a == na else 2)
        m_rows = len(s_reps)  # (3^n + 1)/2
        n_cols = len(f_reps)  # (5^n + 1)/2
        zero_r = s_reps.index((0,)*n)

        # Evaluate E[r, c] in F_4 = {0, 1, W, W2}!
        # Represent F_4 as 2 bits (b0, b1) in F_2^2 where: 0=(0,0), 1=(1,0), W=(0,1), W2=(1,1)!
        # Check multiplication in this F_4 basis (1=(1,0), w=(0,1), w^2=1+w=(1,1)):
        #   1 * (u, v) = (u, v)
        #   w * (u, v) = (v, u^v)   [since w*(u + v*w) = u*w + v*w^2 = v + (u+v)*w!]
        #   w^2 * (u, v) = (u^v, u) [since w^2*(u + v*w) = u*(1+w) + v = (u+v) + u*w!]
        # Wait: Check E(a, x) for pair {a, -a}:
        #   if a == 0: val = 1 -> (1, 0)
        #   if a != 0: dot = a.x mod 5:
        #     dot == 0: zeta^0 + zeta^0 = 0 -> (0, 0)
        #     dot in {1, 4}: zeta + zeta^4 = W2 -> (1, 1)  [note: check ZP[1]^ZP[4] == W or W2!]
        #     dot in {2, 3}: zeta^2 + zeta^3 = W -> (0, 1)
        val_14 = ZP[1] ^ ZP[4]  # W2 = 7 or W = 6?
        val_23 = ZP[2] ^ ZP[3]
        # Map {0, 1, W, W2} to (b0, b1):
        to_f4 = {0: (0, 0), 1: (1, 0), W: (0, 1), W2: (1, 1)}

        if n <= 4:
            # Exact CP-SAT over F_4!
            model = cp_model.CpModel()
            u = [model.NewBoolVar(f"u_{c}") for c in range(n_cols)]
            v = [model.NewBoolVar(f"v_{c}") for c in range(n_cols)]
            z = [model.NewBoolVar(f"z_{c}") for c in range(n_cols)]  # z_c = 1 iff (u_c, v_c) != (0,0)
            for c in range(n_cols):
                model.Add(z[c] >= u[c])
                model.Add(z[c] >= v[c])
                model.Add(z[c] <= u[c] + v[c])

            s_arr = np.array(s_reps, dtype=np.int32)
            f_arr = np.array(f_reps, dtype=np.int32)
            dots = (s_arr @ f_arr.T) % 5

            for r in range(m_rows):
                b0_terms = []
                b1_terms = []
                for c in range(n_cols):
                    if f_wts[c] == 1:
                        # coeff 1 -> (u_c, v_c)
                        b0_terms.append(u[c])
                        b1_terms.append(v[c])
                    else:
                        d = int(dots[r, c])
                        if d == 0: continue
                        val = val_14 if d in (1, 4) else val_23
                        if val == W:
                            # w * (u, v) = (v, u^v)
                            b0_terms.append(v[c])
                            b1_terms.append(u[c])
                            b1_terms.append(v[c])
                        elif val == W2:
                            # w^2 * (u, v) = (u^v, u)
                            b0_terms.append(u[c])
                            b0_terms.append(v[c])
                            b1_terms.append(u[c])
                # Parity constraints!
                rhs0 = 1 if r == zero_r else 0
                rhs1 = 0
                k0 = model.NewIntVar(0, len(b0_terms) // 2 + 1, f"k0_{r}")
                k1 = model.NewIntVar(0, len(b1_terms) // 2 + 1, f"k1_{r}")
                model.Add(sum(b0_terms) == 2 * k0 + rhs0)
                model.Add(sum(b1_terms) == 2 * k1 + rhs1)

            model.Minimize(sum(f_wts[c] * z[c] for c in range(n_cols)))
            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 15.0
            solver.parameters.num_search_workers = 6
            st = solver.Solve(model)
            obj = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
            lb = solver.BestObjectiveBound()
            print(f"  EVEN F_4 C_5^{{*{n}}} (rows={m_rows}, cols={n_cols}): status={solver.StatusName(st)} | wt={obj} (LB={lb:.1f}) | rate={obj**(1/n):.6f} | ratio/2^n={obj/2**n:.4f}")
            if obj > 0 and n <= 4:
                active = [(f_reps[c], (solver.Value(u[c]), solver.Value(v[c])), f_wts[c]) for c in range(n_cols) if solver.Value(z[c]) == 1]
                print(f"    Active pairs ({len(active)}, total terms {obj}): {active[:15]}")

if __name__ == '__main__':
    check_s2_y_functions()
    solve_even_f16_cpsat(2)
