#!/usr/bin/env python3
"""COMPUTE THE EXACT MINIMUM DEGREE of a polynomial P in F_7[x_1, ..., x_n] such that:
  1. P(0) != 0,
  2. P(v) = 0 for EVERY v in F_7^n \ S_lin^{(n)},
where S_lin^{(n)} = {0,+-1}^n U {0,+-2}^n U {0,+-3}^n is the EXACT union of all forbidden vectors
for LINEAR independent sets V <= F_7^n of C_7^{boxtimes n}!

By Chevalley-Warning / Alon-Furedi:
  dim(V) <= floor(deg(P) / 6),  and  Theta_lin(C_7) <= 7^{deg(P) / (6*n)}!
Recall:
  - S5_lin achieves k/n = 3/5 = 0.600000  ==>  deg(P) / (6*n) MUST BE >= 0.600000 (deg >= 3.6 * n)!
  - Lovasz theta(C_7) is 7^{0.616299}     ==>  IF deg(P) < 3.69779 * n, THIS PROVES Theta_lin(C_7) < theta(C_7)!!
  - Note: By F_7^* symmetry of S_lin^{(n)}, WLOG P is even (only even degrees in each variable? Wait:
    NO! Under x -> c*x, P(c*x) has the SAME degree, and averaging over c in F_7^* kills all monomials
    whose total degree is NOT divisible by 6!!
    HOLD EVERYTHING!! Under x -> c*x (c in F_7^*), S_lin^{(n)} is INVARIANT!
    So averaging P_avg(x) = (1/6) sum_{c in F_7^*} P(c*x) keeps P_avg(0) = P(0) != 0,
    vanishes on F_7^n \ S_lin^{(n)}, has deg(P_avg) <= deg(P), AND ONLY USES MONOMIALS OF DEGREE == 0 (mod 6)!!)
"""
import itertools
import numpy as np

def min_deg_linear_poly(n, max_deg=None):
    # Compute exact minimum degree D (divisible by 6, or also check general D!) by checking whether
    # the indicator of 0 is in the span of evaluations of degree-<=D monomials on S_lin^{(n)},
    # EQUIVALENTLY: check if there exists Q supported on S_lin^{(n)} with Q(0) = 1? No!
    # Dual (linear algebra over F_7!):
    # There exists P of deg <= D with P(0) = 1 and P(v) = 0 on v not in S_lin^{(n)}
    # <==> There is NO vector w supported on {0} union (F_7^n \ S_lin^{(n)})?
    # Better: directly! P = sum_{e: sum e_i <= D} c_e x^e.
    # Even better: P(x) = sum_{v in S_lin^{(n)}} a_v * delta_v(x) has deg <= D
    # <==> For EVERY monomial x^f with sum(f_i) < 6n - D (wait: delta_v has coeff of x^e equal to ...):
    # Over F_7^n, a function f : F_7^n -> F_7 has total degree <= D  <==>
    # For EVERY monomial x^u with total degree sum(u_i) < 6n - D (and 0 <= u_i <= 6),
    # wait: sum_{x in F_7^n} f(x) * x^u = 0 whenever deg(f) + deg(u) < 6n!!
    # EXACT DUALITY OVER F_7^n:
    #   deg(f) <= D  <==>  sum_{x in S_lin^{(n)}} f(x) * x^u = 0  for ALL u in {0..6}^n with sum(u) < 6n - D!
    # CHECK THAT!!
    # Wait: if f(x) = sum_e c_e x^e (0 <= e_i <= 6), then sum_{x in F_7^n} f(x) x^u = (-1)^n c_{6-u}
    # (for u_i in {1..6}, and for u_i=0: x_i^0 summed gives 0 unless e_i=6; wait: sum_{x in F_7} x^k = -1 if k=6, else 0 (for 0<=k<=6, note 0^0=1 so sum x^0 = 7 = 0 mod 7, sum x^6 = 6 = -1 mod 7)!!
    # WAIT: What if e_i = 6 and u_i = 6? Then e_i + u_i = 12 = 6 (mod 6) -> sum x^12 = -1 too!
    # Cleanest exact check: for each e with 0 <= e_i <= 6 and sum e_i <= D, evaluate x^e on F_7^n?
    # No, let's check BOTH ways cleanly on n = 2, 3, 4!
    pts = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
    # S_lin^{(n)} = {0,1,6}^n U {0,2,5}^n U {0,3,4}^n
    m1 = np.all((pts == 0) | (pts == 1) | (pts == 6), axis=1)
    m2 = np.all((pts == 0) | (pts == 2) | (pts == 5), axis=1)
    m3 = np.all((pts == 0) | (pts == 3) | (pts == 4), axis=1)
    in_S = m1 | m2 | m3
    S_pts = pts[in_S]
    # Note index 0 of S_pts is (0, ..., 0)!
    assert np.all(S_pts[0] == 0)
    print(f"\n=== n = {n}: |F_7^n| = {7**n}, |S_lin| = {len(S_pts)} ===")

    # Exact dual characterization:
    # A function f : F_7^n -> F_7 supported on S_lin has deg(f) <= D
    # <==> f is orthogonal (over F_7) to ALL monomials x^u with u in {0..6}^n such that sum(u) < 6n - D?
    # WAIT: Let's verify that!
    # Over F_7, the basis of all functions on F_7^n is {x^e : e in {0..6}^n}.
    # For any f = sum_e c_e x^e, what is sum_{x in F_7^n} f(x) * prod_i (x_i^{6 - e_i} - [e_i==0])?
    # Specifically, for 1 variable x in F_7:
    #   sum_{x in F_7} x^k = -1 if k in {6, 12}, else 0 (for 0 <= k <= 12)!
    # Notice: if 0 <= e_i <= 6 and 0 <= u_i <= 6, then e_i + u_i in {6, 12} ONLY IF:
    #   - e_i + u_i = 6 (so u_i = 6 - e_i), OR
    #   - e_i = 6 AND u_i = 6!
    # Therefore, if sum(e_i) <= D and sum(u_i) < 6n - D, then sum(e_i + u_i) < 6n, so we CANNOT have
    # e_i + u_i >= 6 for ALL i! Hence sum_{x} x^{e+u} = 0 ALWAYS!!
    # CONVERSELY, if deg(f) > D, pick a MAXIMAL-degree monomial e* with c_{e*} != 0 (sum(e*) = deg(f) > D).
    # Set u* = (6 - e*_1, ..., 6 - e*_n): then sum(u*) = 6n - deg(f) < 6n - D!
    # For ANY other monomial e in f with sum(e) <= deg(f): can e_i + u*_i in {6, 12} for ALL i?
    # That requires e_i >= 6 - u*_i = e*_i for ALL i! Since sum(e) <= sum(e*), that forces e = e*!!
    # Therefore sum_{x} f(x) x^{u*} = (-1)^n c_{e*} != 0!!
    # Q.E.D.!! EXACT IF-AND-ONLY-IF CHARACTERIZATION OVER F_7!!
    #
    # AND WE CAN EXPLOIT SYMMETRY: S_lin^{(n)} is invariant under:
    #   - sign flips x_i -> -x_i (so f can be taken EVEN in every variable: only even e_i -> u_i even!),
    #   - coordinate permutations S_n,
    #   - global scaling x -> c*x (c in F_7^*: only sum(e_i) = 0 mod 6 -> sum(u_i) = 0 mod 6!).
    # Wait: let's check EVEN-ONLY first vs FULL (since averaging over {+-1}^n keeps f(0) and support in S_lin^{(n)}
    # and never increases deg(f)!!)!
    # YES!! Averaging f over ALL 2^n sign flips x_i -> +-x_i preserves f(0) (since 2^n != 0 mod 7!),
    # preserves support in S_lin^{(n)}, never increases deg(f), and kills EVERY monomial with ANY odd e_i!!
    # AND averaging over c in F_7^* (6 != 0 mod 7!) kills EVERY monomial with sum(e_i) != 0 (mod 6)!!
    # AND averaging over S_n (if n < 7, n! != 0 mod 7!) makes f SYMMETRIC in x_1^2, ..., x_n^2!!
    # WAIT A SECOND!! STOP!!
    # ONLY MONOMIALS x_1^{2a_1} ... x_n^{2a_n} WITH a_i in {0, 1, 2, 3} EXIST!!
    # And in S_lin^{(n)}, every point up to {+-1}^n and S_n is ONLY characterized by:
    #   - (0, ..., 0)
    #   - k nonzero entries all equal to c (for k = 1..n, c in {1, 2, 3})!
    # WAIT A SECOND!! THERE ARE ONLY 1 + 3*n ORBITS OF S_lin^{(n)} UNDER ({+-1}^n \rtimes S_n)!!
    # AND UNDER F_7^* SCALING TOO, ONLY 1 + n ORBITS!! (Wait: (1,1,0) -> (2,2,0) -> (3,3,0) are in the SAME orbit!!)
    # HOLD EVERYTHING!! LET'S SOLVE THIS FOR n = 2, 3, 4, 5, 6 IN 0.01 SECONDS!!

    # Build the exact orbit representatives of S_lin^{(n)} under ({+-1}^n x F_7^*) \rtimes S_n:
    # Orbit 0: weight 0 -> (0, ..., 0), size 1
    # Orbit w (w = 1..n): weight w, all nonzero entries in {+-c} for some c in {1,2,3},
    #   size = C(n, w) * 3 * 2^w (for w >= 1).
    # Wait: for a function f constant on these n+1 orbits, f(x) = f_w for wt(x)=w (x in S_lin)!
    # Check orthogonality against ALL monomials x^u with u_i in {0, 2, 4, 6} (even!) and sum(u_i) = 0 mod 6,
    # up to S_n permutation of u!
    # Wait: sum_{x in orbit w} x^u = C(n, w) * ... let's compute exact sum mod 7 for each sorted partition u!
    # Notice: for u = (u_1, ..., u_n) with u_i in {0, 2, 4, 6}:
    # Let k_nz(u) = number of nonzero u_i.
    # For x in orbit w (support T of size w, all entries +-c):
    #   x^u != 0  iff  supp(u) subset T!
    # And when supp(u) subset T, x^u = c^{sum(u_i)} = c^0 = 1 (since sum(u_i) = 0 mod 6 and c in F_7^*!!)!
    # WAIT A SECOND!! STOP EVERYTHING!! READ THAT LINE AGAIN!!
    # When sum(u_i) == 0 (mod 6) and u_i are all EVEN and supp(u) subset T:
    #   EVERY SIGN (+-1)^{u_i} = +1!
    #   EVERY SCALAR c^{sum u_i} = c^0 = +1 (mod 7)!
    # So sum_{x in orbit w} x^u = 3 * 2^w * C(n - k_nz(u), w - k_nz(u)) (mod 7)!!
    # WAIT A SECOND!! IT DEPENDS *ONLY* ON k_nz(u) (THE NUMBER OF NONZERO COORDINATES OF u)!!
    # CHECK THAT RIGHT NOW!!
    # What is the MAXIMUM possible k_nz(u) for a given total degree sum(u_i) = U (even, divisible by 6)?!
    # Since each nonzero u_i >= 2, we have k_nz(u) <= U / 2!!
    # And EVERY k_nz in {0, 1, ..., min(n, U // 2)} is achievable (when U = 6m >= 2*k_nz, wait:
    # for k_nz <= min(n, U//2), can we write U = sum_{j=1}^{k_nz} u_j with u_j in {2, 4, 6}?
    # YES iff 2*k_nz <= U <= 6*k_nz!!)!
    # WAIT A SECOND!! Let's verify this BOTH directly (brute force on n=2, 3) AND via the formula for n=2..10!!
    if n <= 3:
        # Brute-force check over ALL monomials u in {0..6}^n!
        # Group S_pts into the n+1 orbits by weight!
        wts_S = np.count_nonzero(S_pts, axis=1)
        # Test each D from 0 to 6*n:
        for D in range(0, 6 * n + 1):
            # Build matrix M of all u in {0..6}^n with sum(u) < 6*n - D:
            # Row u, col w (0..n): sum_{x in S_pts, wt=w} x^u mod 7
            # Check if there exists f = (1, f_1, ..., f_n) in F_7^{n+1} with M @ f = 0 mod 7!
            # Better: check WITHOUT assuming orbit symmetry too (on n=2, |S_lin|=25 is tiny!)
            if n == 2:
                rows = []
                for u in itertools.product(range(7), repeat=n):
                    if sum(u) < 6 * n - D:
                        vals = np.prod((S_pts ** np.array(u)) % 7, axis=1) % 7
                        rows.append(vals)
                if not rows:
                    print(f"  [brute n=2] D={D}: feasible (no constraints)")
                    break
                M = np.array(rows, dtype=int) % 7
                # Check if M[:, 1:] @ f_nz = -M[:, 0] has a solution mod 7!
                # Gaussian elimination mod 7 on augmented [M[:, 1:] | -M[:, 0]]
                A = np.hstack([M[:, 1:], (-M[:, :1]) % 7])
                nr, nc = A.shape
                rk = 0
                inconsistent = False
                for col in range(nc - 1):
                    piv = None
                    for r_i in range(rk, nr):
                        if A[r_i, col] != 0:
                            piv = r_i; break
                    if piv is None: continue
                    A[[rk, piv]] = A[[piv, rk]]
                    inv = pow(int(A[rk, col]), 5, 7)
                    A[rk] = (A[rk] * inv) % 7
                    for r_i in range(nr):
                        if r_i != rk and A[r_i, col] != 0:
                            A[r_i] = (A[r_i] - A[r_i, col] * A[rk]) % 7
                    rk += 1
                if np.any(A[rk:, -1] != 0):
                    continue
                print(f"  [EXACT BRUTE n=2] MINIMUM DEGREE D_min = {D} (D/(6n) = {D/(6*n):.6f}, 7^(D/6n) = {7**(D/(6*n)):.6f})")
                break

    # Now use the EXACT orbit formula (valid for ALL n >= 1, since ({+-1}^n x F_7^*) has order 6*2^n coprime to 7!!
    # Wait: for S_n, n! is divisible by 7 for n >= 7, so let's NOT assume S_n for n >= 7; for n <= 6, n! is coprime to 7!)
    # Check exact symmetric orbit reduction for n = 2..6:
    if n <= 6:
        for D in range(0, 6 * n + 1, 6):
            # Constraints: all u in {0,2,4,6}^n with sum(u) < 6n - D and sum(u) = 0 mod 6!
            # Let k_set be all k_nz achievable by such u:
            # U = sum(u) in {0, 6, 12, ..., 6n - D - 6}.
            # For each such U, achievable k_nz are all k with 2k <= U <= 6k and k <= n!
            k_set = set()
            for U in range(0, 6 * n - D, 6):
                for k in range(0, n + 1):
                    if 2 * k <= U <= 6 * k:
                        k_set.add(k)
            # Build constraint matrix over F_7 on variables (f_0=1, f_1, ..., f_n):
            rows = []
            for k in sorted(k_set):
                row = []
                for w in range(n + 1):
                    if w == 0:
                        val = 1 if k == 0 else 0
                    else:
                        if w < k:
                            val = 0
                        else:
                            val = (3 * pow(2, w, 7) * math.comb(n - k, w - k)) % 7
                    row.append(val)
                rows.append(row)
            M = np.array(rows, dtype=int) % 7
            A = np.hstack([M[:, 1:], (-M[:, :1]) % 7])
            nr, nc = A.shape
            rk = 0
            for col in range(nc - 1):
                piv = None
                for r_i in range(rk, nr):
                    if A[r_i, col] != 0:
                        piv = r_i; break
                if piv is None: continue
                A[[rk, piv]] = A[[piv, rk]]
                inv = pow(int(A[rk, col]), 5, 7)
                A[rk] = (A[rk] * inv) % 7
                for r_i in range(nr):
                    if r_i != rk and A[r_i, col] != 0:
                        A[r_i] = (A[r_i] - A[r_i, col] * A[rk]) % 7
                rk += 1
            if np.any(A[rk:, -1] != 0):
                continue
            print(f"  [EXACT SYM n={n}] MINIMUM DEGREE D_min = {D} (k_set={sorted(k_set)} -> |k_set|={len(k_set)}, "
                  f"D/(6n) = {D/(6*n):.6f}, floor(D/6) = {D//6}, 7^(D/6n) = {7**(D/(6*n)):.6f})")
            break

import math
for n in [2, 3, 4, 5, 6]:
    min_deg_linear_poly(n)
