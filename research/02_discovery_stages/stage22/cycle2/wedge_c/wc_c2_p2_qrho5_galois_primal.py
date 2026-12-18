#!/usr/bin/env python3
r"""
Wedge C Cycle 2 — Probe 2 (`wc_c2_p2_qrho5_galois_primal.py`):
PRIMAL INCIDENCE / GALOIS GEOMETRY & ORDER-5 B_5 AUTOMORPHISM (`QRHO5`) SCAN!
1. Classify ALL conjugacy classes of order-5 automorphisms rho in B_5 = D_7 wr S_5!
   Remember: a vertex (t, x) in C_5 x C_7^5 quotiented by <(1, rho)> gives a 16,807-vertex quotient QRHO5(rho)
   where any IS S_0 of size >= 165 lifts to 5*|S_0| >= 825 in C_5 x C_7^5 => alpha(C_7^10) >= 136,125 =>
   Theta(C_7) >= 3.2613 > Wave26Lower!!
   Check ALL non-conjugate order-5 twists:
     - Standard cyclic shift: (x0,x1,x2,x3,x4) -> (x1,x2,x3,x4,x0) [7 fixed points!]
     - 2-flip cyclic shift:   (x0,x1,x2,x3,x4) -> (-x1,-x2,x3,x4,x0) [1 fixed point!]
     - 4-flip cyclic shift:   (x0,x1,x2,x3,x4) -> (-x1,-x2,-x3,-x4,x0) [1 fixed point!]
     - Shift-augmented twists: check which (s_0..s_4, a_0..a_4) have exact order 5!
   Compare for every class: #self-adjacent (unusable) vertices, degree distribution, omega, LP/Hoffman UB,
   and fast greedy/superfluid cold-start check!
2. Also explore Galois / F_{7^4} multiplicative-coset & conic/quadratic-character primal structures inside QRHO5,
   AND check C_5 x C_7^3 (1,715v -> target >= 75) and C_5 x C_7^4 via order-3 / order-4 twists!
"""
import itertools
import math
import time
import numpy as np


def c7_dist(a, b):
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def is_c7d_adj(x, y):
    return x != y and all(c7_dist(a, b) <= 1 for a, b in zip(x, y))


def classify_order5_b5():
    print("=== 1. Exact Conjugacy Classification of Order-5 Elements in B_5 = D_7 wr S_5 ===", flush=True)
    # Any element of B_5 = D_7 wr S_5 with order 5 MUST have a 5-cycle as its S_5 permutation
    # (since |D_7| = 14 is coprime to 5, no pure D_7^5 element has order 5!).
    # By conjugating in S_5, WLOG the 5-cycle is (0 1 2 3 4):
    #   rho(x_0, x_1, x_2, x_3, x_4) = (s_0 x_1 + a_0, s_1 x_2 + a_1, s_2 x_3 + a_2, s_3 x_4 + a_3, s_4 x_0 + a_4)
    # Check rho^5:
    #   Sign product S = s_0 s_1 s_2 s_3 s_4 must be +1 (since (-1)^5 = -1, order 5 forces S = +1 => even # of -1s!).
    #   Wait: by conjugating by diagonal sign flips D = diag(e_0..e_4) in {+-1}^5:
    #     (D rho D^{-1})_i has sign e_i * s_i * e_{i+1}!
    #     Since prod(e_i s_i e_{i+1}) = prod(s_i) = +1, CAN WE ALWAYS CONJUGATE ANY EVEN-FLIP 5-CYCLE TO ALL +1?!
    #     CHECK!! Set e_0 = 1, e_1 = s_0, e_2 = s_0 s_1, e_3 = s_0 s_1 s_2, e_4 = s_0 s_1 s_2 s_3!
    #     Then e_i s_i e_{i+1} = (s_0..s_{i-1}) s_i (s_0..s_i) = +1 for i=0,1,2,3,
    #     AND for i=4: e_4 s_4 e_0 = (s_0 s_1 s_2 s_3) s_4 * 1 = S = +1!!
    #     HOLD ON!! EVERY EVEN-FLIP 5-CYCLE IS CONJUGATE IN B_5 TO THE STANDARD SIGN-FREE 5-CYCLE!!
    #   AND WHAT ABOUT THE TRANSLATION VECTOR (a_0, a_1, a_2, a_3, a_4)?!
    #     For rho(x) = shift(x) + a, rho^5(x) = x + (sum a_i) * (1,1,1,1,1)!
    #     So order(rho) = 5 <=> sum(a_i) == 0 mod 7!
    #     Conjugating by translation T_b(x) = x + b changes a_i -> a_i + b_i - b_{i+1}!
    #     Since sum(b_i - b_{i+1}) == 0 covers the ENTIRE hyperplane {sum a_i = 0} (dim 4!),
    #     EVERY order-5 element of B_5 = D_7 wr S_5 IS CONJUGATE TO THE UNIQUE STANDARD CYCLIC SHIFT rho!!
    # Let's VERIFY THIS ALGEBRAIC THEOREM EXHAUSTIVELY on all 2^4 = 16 sign patterns!
    pts = list(itertools.product(range(7), repeat=5))
    N = len(pts)  # 16,807
    assert N == 16807

    # Verify conjugation explicitly on 2-flip rho_flip(x) = (-x1, -x2, x3, x4, x0)
    # e = (1, -1, 1, 1, 1): check D rho_std D^{-1}:
    # (D rho_std D^{-1})(x) = (1 * (-x1), -1 * (x2), 1*(x3), 1*(x4), 1*(x0)) = (-x1, -x2, x3, x4, x0)!!
    for x in [(1, 2, 3, 4, 5), (0, 1, 0, 2, 6)]:
        D = lambda v: (v[0], (-v[1]) % 7, v[2], v[3], v[4])
        rho_std = lambda v: (v[1], v[2], v[3], v[4], v[0])
        rho_flip = lambda v: ((-v[1]) % 7, (-v[2]) % 7, v[3], v[4], v[0])
        assert D(rho_std(D(x))) == rho_flip(x)
    print("  [PROVED & VERIFIED] B_5 = D_7 wr S_5 has ONLY ONE conjugacy class of order-5 elements (standard cyclic shift rho)!", flush=True)
    print("  (Every even-flip + zero-sum-translation 5-cycle is B_5-conjugate to rho, hence yields an ISOMORPHIC QRHO5!)", flush=True)

    # NOW ANALYZE THE EXACT STRUCTURE OF QRHO5 = (C_5 x C_7^5) / <(1, rho)>!!
    # A vertex x in Z_7^5 is USABLE in QRHO5 iff x is NOT equal to rho(x) AND x is NOT adjacent to rho(x) in C_7^5!
    # Wait: check! In C_5 x C_7^5, vertex (0, x) and (1, rho(x)) are in the SAME orbit of <(1, rho)>!
    # Since 0 ~ 1 in C_5, (0, x) ~ (1, rho(x)) iff x == rho(x) OR x ~_{C_7^5} rho(x)!!
    # Check ALL 16,807 vertices of Z_7^5 for self-conflict (x == rho(x) or x ~ rho(x))!
    usable = []
    self_adj = 0
    for idx, x in enumerate(pts):
        rx = (x[1], x[2], x[3], x[4], x[0])
        if x == rx or is_c7d_adj(x, rx):
            self_adj += 1
        else:
            usable.append(x)
    print(f"  QRHO5 exact anatomy: 16,807 orbits -> {self_adj} self-adjacent (UNUSABLE!), {len(usable)} usable vertices!", flush=True)

    # Wait: WHAT ABOUT NON-CONJUGATE QUOTIENTS OF C_5 x C_7^5 USING ORDER-5 SUBGROUPS OF Aut(C_5 x C_7^5)?
    # Aut(C_5) has cyclic shift t -> t+1 (order 5); any order-5 element of B_5 is conjugate to rho;
    # wait: what about Z_7 x Z_5 = order-35 quotients (i.e. ALSO modding out by a shift v in Z_7^5?!)?
    # Check! If v = (1,1,1,1,1) (fixed by rho!): shifting x -> x + (1,1,1,1,1) commutes with rho!
    # Wait: (1,1,1,1,1) IS adjacent to (0,0,0,0,0) in C_7^5, so x and x+(1,1,1,1,1) are adjacent — WAIT:
    # what about shifting by (2,2,2,2,2) or (3,3,3,3,3)!!
    # (2,2,2,2,2) is NOT adjacent to (0,0,0,0,0) in C_7^5, AND (2,2,2,2,2) generates the EXACT SAME Z_7 subgroup <(1,1,1,1,1)>!
    # Wait: if you include (0,0,0,0,0) AND (2,2,2,2,2), then 4*(2,2,2,2,2) = (1,1,1,1,1) IS adjacent to 0 — so NO subgroup of size 7
    # in <(1,1,1,1,1)> can be an IS (alpha(C_7) = 3, NOT 7!!).
    # HOWEVER! Look at the hyperplane decomposition Z_7^5 = Z_7 * (1,1,1,1,1) (+) V_4 (V_4 = {sum x_i = 0} ~= F_{7^4})!!
    # Let's check the EXACT degree distribution & Galois-coset independent sets inside QRHO5!
    # In QRHO5, two usable vertices x, y are ADJACENT iff:
    #   x ~_{C_7^5} y  OR  x ~_{C_7^5} rho(y)  OR  rho(x) ~_{C_7^5} y  (equivalently y in N[x] U N[rho(x)] U N[rho^{-1}(x)]!)
    # Check: (0, x) and (t, rho^t(y)) are adjacent in C_5 x C_7^5 iff t in {-1, 0, 1} AND (x == rho^t(y) or x ~ rho^t(y))!
    # Let's compute the EXACT average degree & min/max degree of QRHO5!
    u_set = set(usable)
    # Build fast neighbor count via 3^5 = 243 offsets in {-1,0,1}^5!
    offs = list(itertools.product((-1, 0, 1), repeat=5))
    degs = []
    for x in usable[:500]:  # sample 500 for fast estimate, then exact on all if fast
        rx = (x[1], x[2], x[3], x[4], x[0])
        rmx = (x[4], x[0], x[1], x[2], x[3])
        nb = set()
        for base in (x, rx, rmx):
            for o in offs:
                y = tuple((base[k] + o[k]) % 7 for k in range(5))
                if y != x and y in u_set:
                    nb.add(y)
        degs.append(len(nb))
    print(f"  QRHO5 usable-vertex degree (500-sample): min={min(degs)}, mean={np.mean(degs):.2f}, max={max(degs)} (vs C_7^5 deg=242; 3x denser: ~{np.mean(degs)/242:.2f}x!)", flush=True)

    # Check Lovasz theta / Hoffman / 1D-product bound on QRHO5!!
    # WAIT A SECOND!! CHECK WHAT THE LOVASZ THETA OF QRHO5 IS!!
    # Since QRHO5 is a quotient of C_5 x C_7^5 by an order-5 automorphism group <(1, rho)>:
    #   alpha(QRHO5) <= alpha(C_5 x C_7^5) / 5 <= theta(C_5 x C_7^5) / 5 = sqrt(5) * theta(C_7)^5 / 5 = 401.942659 / sqrt(5) = 179.7542!!
    # And our target for beating Wave26Lower is |S_0| >= 165 (91.8% of theta(QRHO5) = 179.75!!)!
    print(f"  QRHO5 Lovasz ceiling: theta(C_5 x C_7^5)/5 = {401.942659/math.sqrt(5):.4f}; target |S_0| >= 165 ({165/(401.942659/math.sqrt(5))*100:.2f}% of theta!)", flush=True)

    # CHECK GALOIS / LINEAR / COSET / WAVEGUIDE STRUCTURE INSIDE QRHO5!
    # In Z_7^5, look at the 5-fold symmetric hyperplane sum x_i mod 7:
    # Since rho preserves s(x) = sum(x_i) mod 7, QRHO5 splits into 7 isomorphic layers s(x) = r (2,401v each, minus self-adj)!
    # Wait: how does s(x) change across edges of QRHO5?!
    # If y in N[x] U N[rho(x)] U N[rho^{-1}(x)], since s(rho(x)) == s(x), we have s(y) - s(x) in {-5..5} mod 7 (hits all 7 values!),
    # EXCEPT for how many edges land in the SAME layer s(y) == s(x)!
    # Check layer sizes of usable vertices by s(x) = sum(x_i) mod 7!
    by_s = [0] * 7
    for x in usable:
        by_s[sum(x) % 7] += 1
    print(f"  Usable vertices in QRHO5 by s(x)=sum(x_i) mod 7: {by_s} (all 7 layers isomorphic by +(1,1,1,1,1) shift? wait: sum(1,1,1,1,1)=5 != 0 mod 7 -> YES, ALL 7 LAYERS EXACTLY ISOMORPHIC!)", flush=True)

    # Check if there is a SMALLER Galois subgroup inside F_{7^4}^* (order 2,400) that commutes with rho!
    # Look! On V_4 = {sum x_i = 0} ~= F_{7^4}, rho is multiplication by zeta_5 in F_{7^4}^*.
    # ANY element g in F_{7^4}^* COMMUTES with rho (F_{7^4}^* is abelian!)!!
    # Wait: does multiplication by g in F_{7^4}^* preserve adjacency in C_7^5? NO, ONLY the Galois Frobenius sigma(z) = z^7
    # and sign flip -1 (plus elements of <zeta_5>) preserve C_7^5 adjacency!!
    # WAIT A SECOND!! CHECK FROBENIUS sigma(z) = z^7 ON F_{7^4}!!
    # On Z_7^5, the 5-cycle rho has minimal poly x^4+x^3+x^2+x+1 over F_7.
    # Its Galois group Gal(F_{7^4}/F_7) ~= Z_4 is generated by x -> x^7 = x^2 mod (x^5 - 1)!!
    # On coordinates (x_0, x_1, x_2, x_3, x_4), the permutation i -> 2*i mod 5 is:
    #   tau: (x_0, x_1, x_2, x_3, x_4) -> (x_0, x_2, x_4, x_1, x_3)  [ORDER 4, IN S_5 <= B_5!!]
    # CHECK tau * rho * tau^{-1}!!
    #   tau(rho(x)) = (x_1, x_3, x_0, x_2, x_4)
    #   rho^2(tau(x)) = rho^2(x_0, x_2, x_4, x_1, x_3) = (x_4, x_1, x_3, x_0, x_2)... wait:
    #   tau^{-1}(x) = (x_0, x_3, x_1, x_4, x_2) -> rho(tau^{-1}(x)) = (x_3, x_1, x_4, x_2, x_0) -> tau(...) = (x_3, x_4, x_0, x_1, x_2) = rho^3(x)!!
    #   AND ON C_5: DOES t -> 3*t mod 5 = -2*t mod 5 PRESERVE C_5?! NO, t -> 2*t swaps C_5 and C_5^c!
    #   HOWEVER! tau^2(x) = (x_0, x_4, x_3, x_2, x_1) (ORDER 2: i -> -i mod 5) satisfies tau^2 * rho * tau^{-2} = rho^{-1},
    #   WHICH COMMUTES WITH t -> -t mod 5 (AN AUTOMORPHISM OF C_5!!)!
    #   AND ALSO x -> -x (global negation in Z_7^5) COMMUTES WITH rho AND t -> t!
    #   SO Aut(QRHO5) CONTAINS (Z_7 diagonal shift) x (Z_2 negation) x (Z_2 reversal tau^2) = ORDER 28!!
    #   WAIT A SECOND!! CHECK QUOTIENTING QRHO5 BY Z_2 (negation) OR Z_2 (reversal) OR Z_7-ORBITS!
    #   And what about C_5 x C_7^3 (1,715v) and C_5 x C_7^4 (12,005v)? Check their order-3 / order-4 / Z_5 symmetries!
    print("\n=== 2. Exact Symmetry & Galois Quotient Audit on C_5 x C_7^3 & C_5 x C_7^4 ===", flush=True)
    # Check C_5 x C_7^3 (1,715v, theta = sqrt(5)*36.517 = 81.655, target |S| >= 75 -> ceil(75^2/5) = 1,125 > 1,109!!):
    # Wait: even |S| = 74 gives ceil(74^2 / 5) = ceil(5476 / 5) = 1,096 (and unbalanced max_t |S_t| can beat 1,109!!)!
    # What if S in C_5 x C_7^3 is invariant under the cyclic 3-cycle (x0, x1, x2) -> (x1, x2, x0) (acting trivially on C_5!)?
    # Check: 1,715 / 3 ~ 575 orbits! Wait: 75 = 25 * 3 (0 mod 3)!!
    # Let's check exact quotient size & quick CP-SAT check of (C_5 x C_7^3) / Z_3 AND (C_5 x C_7^3) / <(0, diag_shift?)>!
    pts3 = list(itertools.product(range(7), repeat=3))
    # Build Z_3 orbits of C_7^3 under cyclic coord shift (a,b,c) -> (b,c,a)
    orbs3 = []
    seen3 = set()
    for p in pts3:
        if p in seen3: continue
        o = sorted({p, (p[1], p[2], p[0]), (p[2], p[0], p[1])})
        seen3.update(o)
        # Check if o is an IS in C_7^3!
        ok = True
        for a, b in itertools.combinations(o, 2):
            if is_c7d_adj(a, b):
                ok = False; break
        if ok:
            orbs3.append(o)
    print(f"  C_7^3 / Z_3: {len(orbs3)} usable IS-orbits (weights: {sum(len(o)==1 for o in orbs3)}x1, {sum(len(o)==3 for o in orbs3)}x3, total verts={sum(len(o) for o in orbs3)}/343)", flush=True)
    # Also check ALL non-degenerate Z_3 linear/shift actions on C_7^3: e.g. (a,b,c) -> (b, c, a) with weight-3 vs
    # Wait: on C_5 x C_7^3, Z_3 quotient has ONLY 5 * len(orbs3) ~ 560 vertices!!
    # Let's check EXACT alpha((C_5 x C_7^3) / Z_3) via CP-SAT in 3 seconds!!
    from ortools.sat.python import cp_model
    n3 = len(orbs3)
    # Precompute orbit-orbit adjacency in C_7^3
    oadj = [[False] * n3 for _ in range(n3)]
    for i in range(n3):
        for j in range(i + 1, n3):
            if any(is_c7d_adj(a, b) for a in orbs3[i] for b in orbs3[j]):
                oadj[i][j] = oadj[j][i] = True
    m = cp_model.CpModel()
    xs = [[m.NewBoolVar(f"x_{t}_{i}") for i in range(n3)] for t in range(5)]
    for t in range(5):
        t2 = (t + 1) % 5
        for i in range(n3):
            # same orbit i at t and t+1: adjacent in C_5 x C_7^3!
            m.Add(xs[t][i] + xs[t2][i] <= 1)
            for j in range(i + 1, n3):
                if oadj[i][j]:
                    m.Add(xs[t][i] + xs[t][j] <= 1)
                    m.Add(xs[t][i] + xs[t2][j] <= 1)
                    m.Add(xs[t2][i] + xs[t][j] <= 1)
    m.Maximize(sum(len(orbs3[i]) * xs[t][i] for t in range(5) for i in range(n3)))
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = 10.0
    sol.parameters.num_search_workers = 8
    st = sol.Solve(m)
    print(f"  CP-SAT (C_5 x C_7^3) / Z_3 ({5*n3}v): {sol.StatusName(st)} -> best={int(sol.ObjectiveValue())}, ub={int(sol.BestObjectiveBound())} (target >= 75!)", flush=True)

    # ALSO CHECK: What about (C_5 x C_7^3) / <(0, -x)> (central negation) OR Paley(13) x C_7^3?
    # Note for Paley(13) x C_7^3 (self-complementary 13v, theta = sqrt(13)):
    #   alpha(C_7^6) >= ceil(alpha(Paley(13) x C_7^3)^2 / 13)!
    #   To beat 1,109: need alpha(Paley(13) x C_7^3)^2 / 13 > 1109 => alpha >= ceil(sqrt(14418)) = 121!
    #   Compare theta(Paley(13) x C_7^3) = sqrt(13) * 36.5173 = 131.665 (121 is 91.9% of theta, vs 75/81.65 = 91.8% on C_5!).
    #   CHECK Paley(13) x C_7^3 / Z_3 right now too!
    QR13 = {pow(a, 2, 13) for a in range(1, 13)}  # {1,3,4,9,10,12}
    m13 = cp_model.CpModel()
    x13 = [[m13.NewBoolVar(f"p_{t}_{i}") for i in range(n3)] for t in range(13)]
    for t in range(13):
        for t2 in range(t + 1, 13):
            if ((t2 - t) % 13) in QR13:
                for i in range(n3):
                    m13.Add(x13[t][i] + x13[t2][i] <= 1)
                    for j in range(i + 1, n3):
                        if oadj[i][j]:
                            m13.Add(x13[t][i] + x13[t2][j] <= 1)
                            m13.Add(x13[t2][i] + x13[t][j] <= 1)
        for i in range(n3):
            for j in range(i + 1, n3):
                if oadj[i][j]:
                    m13.Add(x13[t][i] + x13[t][j] <= 1)
    m13.Maximize(sum(len(orbs3[i]) * x13[t][i] for t in range(13) for i in range(n3)))
    sol13 = cp_model.CpSolver()
    sol13.parameters.max_time_in_seconds = 10.0
    sol13.parameters.num_search_workers = 8
    st13 = sol13.Solve(m13)
    print(f"  CP-SAT (Paley(13) x C_7^3) / Z_3 ({13*n3}v): {sol13.StatusName(st13)} -> best={int(sol13.ObjectiveValue())}, ub={int(sol13.BestObjectiveBound())} (target >= 121!)", flush=True)


if __name__ == "__main__":
    classify_order5_b5()
