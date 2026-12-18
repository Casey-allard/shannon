#!/usr/bin/env python3
r"""
Wedge C Cycle 2 — Probe 10 (`wc_c2_p10_flag4_poly_and_galois.py`):
1. Nonlinear F_7-Polynomial Method & Hilbert-Function / Combinatorial Nullstellensatz Calibration on C_7, C_7^c, C_7^2:
   - Computes exact minimum total degree D over F_7 of an asymmetric/nonlinear polynomial P(x, y) in F_7[x, y]
     (or P(x, y, z) in F_7[x, y, z]) that is nonzero on diagonal and vanishes on independent sets of size >= 2!
   - Checks the exact Ellenberg-Gijswijt / Hilbert-function slice-rank bound implied by degree D!
2. Exact 4-Vertex Flag-Algebra / Level-2 Lasserre (Las_2) Calibration on C_5, C_7, C_7^c, C_5^2 (checking W32.3!).
3. Galois F_{7^3} / PG(2, 7) Primal Construction Probe on C_7^6:
   - Tests whether the finite-field multiplicative coset / quadratic-residue / conic / Hermitian-unital incidence
     structures inside F_{7^3} x F_{7^3} ~= Z_7^6 yield dense non-product independent sets in C_7^6!
"""
import itertools
import math
import time
import numpy as np
import cvxpy as cp

from wc_c2_p3_c7sq_completion_and_4tensor import build_cycle_pow


def test_1_nonlinear_f7_polynomial_degree():
    print("=== 1. Exact Minimum-Degree Nonlinear F_7 Polynomials on C_7 & C_7^c (Bivariate & Trivariate) ===", flush=True)
    # Over F_7, every function f: F_7^k -> F_7 is uniquely a polynomial of individual degree <= 6!
    # Find min total degree D of P(x, y) (or P(x, y, z)) in F_7[x, y] (or F_7[x, y, z]) with:
    #   P(x, x) != 0 (in fact P(x, x) == 1) and P(x, y) == 0 on all non-edges x !~ y!
    #   (And for 3-var: P(x,x,x) == 1 and P(x,y,z) == 0 on all IS of size >= 2, FREE on cherries & edges!)
    def gf7_rank_and_solvable(A, b):
        # Solve A x = b mod 7 via exact Gaussian elimination
        M = np.hstack([A % 7, (b % 7).reshape(-1, 1)]).astype(int)
        m, n = A.shape
        inv7 = {1: 1, 2: 4, 3: 5, 4: 2, 5: 3, 6: 6}
        row = 0
        for col in range(n):
            pr = None
            for r in range(row, m):
                if M[r, col] != 0:
                    pr = r; break
            if pr is None: continue
            M[[row, pr]] = M[[pr, row]]
            iv = inv7[int(M[row, col])]
            M[row] = (M[row] * iv) % 7
            for r in range(m):
                if r != row and M[r, col] != 0:
                    M[r] = (M[r] - M[r, col] * M[row]) % 7
            row += 1
        for r in range(row, m):
            if M[r, n] != 0:
                return False, row
        return True, row

    _, adj_c7 = build_cycle_pow(7, 1)
    _, adj_c7c = build_cycle_pow(7, 1, comp=True)

    # 1a. Bivariate P(x, y) mod 7
    for gname, adj in [("C_7", adj_c7), ("C_7^c", adj_c7c)]:
        pts_eq = [(x, y) for x in range(7) for y in range(7) if x == y or not adj[x][y]]
        rhs = np.array([1 if x == y else 0 for x, y in pts_eq], dtype=int)
        for D in range(1, 13):
            monos = [(i, j) for i in range(7) for j in range(7) if i + j <= D]
            A = np.array([[ (pow(x, i, 7) * pow(y, j, 7)) % 7 for i, j in monos ] for x, y in pts_eq], dtype=int)
            ok, rk = gf7_rank_and_solvable(A, rhs)
            if ok:
                # Also compute EG asymptotic base from degree D (in 2 vars, each <= 6 -> cut at D/2):
                # EG rate for 2-var degree D = inf_{t>0} t^{-D/2} sum_{e=0}^6 t^e
                best_eg = min((t ** (-D / 2.0)) * sum(t ** e for e in range(7)) for t in np.linspace(0.05, 0.999, 500))
                print(f"  [Bivariate F_7] {gname:6s}: EXACT min total degree D = {D:2d} (n_monos={len(monos):2d}, EG_rate={best_eg:.4f})", flush=True)
                break

    # 1b. Trivariate P(x, y, z) mod 7 (indep_zero — FREE on cherries & edges!!):
    for gname, adj in [("C_7", adj_c7), ("C_7^c", adj_c7c)]:
        pts3 = []
        for x in range(7):
            for y in range(7):
                if x != y and adj[x][y]: continue
                for z in range(7):
                    if (x != z and adj[x][z]) or (y != z and adj[y][z]): continue
                    pts3.append((x, y, z))
        rhs = np.array([1 if (x == y == z) else 0 for x, y, z in pts3], dtype=int)
        for D in range(1, 19):
            monos = [(i, j, k) for i in range(7) for j in range(7) for k in range(7) if i + j + k <= D]
            A = np.array([[ (pow(x, i, 7) * pow(y, j, 7) * pow(z, k, 7)) % 7 for i, j, k in monos ] for x, y, z in pts3], dtype=int)
            ok, rk = gf7_rank_and_solvable(A, rhs)
            if ok:
                best_eg = min((t ** (-D / 3.0)) * sum(t ** e for e in range(7)) for t in np.linspace(0.05, 0.999, 500))
                print(f"  [Trivariate F_7 indep_zero] {gname:6s}: EXACT min total degree D = {D:2d} (n_monos={len(monos):3d}, EG_rate={best_eg:.4f})", flush=True)
                break


def test_2_las2_exact_calibration():
    print("\n=== 2. Exact Level-2 Lasserre (4-Point Flag-4 / Las_2) Calibration on C_5, C_7, C_7^c ===", flush=True)
    # On N <= 7 vertices, the FULL Lasserre Level-2 moment matrix M_2(y) is indexed by all independent sets of size <= 2:
    #   I_0 = {empty}, I_1 = {{v}}, I_2 = {{u, v} : u !~ v}!
    #   Size of M_2:
    #     C_5:   1 + 5 + 5  = 11 x 11!
    #     C_7^c: 1 + 7 + 7  = 15 x 15!
    #     C_7:   1 + 7 + 14 = 22 x 22!
    #   Entries: M_2[A, B] = y_{A U B} if A U B is an independent set, else 0! (Exact 4-point variables y_S for |S| <= 4!)
    for gname, n, comp in [("C_5", 5, False), ("C_7", 7, False), ("C_7^c", 7, True)]:
        _, adj = build_cycle_pow(n, 1, comp=comp)
        basis = [frozenset()] + [frozenset([v]) for v in range(n)] + \
                [frozenset([u, v]) for u in range(n) for v in range(u + 1, n) if not adj[u][v]]
        nb = len(basis)
        # Collect all independent sets of size <= 4 appearing as A U B
        def is_indep(S):
            sl = list(S)
            return all(not adj[sl[i]][sl[j]] for i in range(len(sl)) for j in range(i + 1, len(sl)))
        all_is = set()
        for A in basis:
            for B in basis:
                U = A | B
                if is_indep(U):
                    all_is.add(U)
        is_list = sorted(all_is, key=lambda s: (len(s), sorted(s)))
        is_idx = {s: i for i, s in enumerate(is_list)}
        y = cp.Variable(len(is_list), nonneg=True)
        cons = [y[is_idx[frozenset()]] == 1.0]
        # Build M_2 (nb x nb)
        M_rows = []
        for A in basis:
            row = []
            for B in basis:
                U = A | B
                if U in is_idx:
                    row.append(y[is_idx[U]])
                else:
                    row.append(0.0)
            M_rows.append(row)
        M2 = cp.bmat(M_rows)
        cons.append(M2 >> 0)
        obj = sum(y[is_idx[frozenset([v])]] for v in range(n))
        prob = cp.Problem(cp.Maximize(obj), cons)
        prob.solve(solver=cp.CLARABEL, verbose=False)
        print(f"  [Exact Las_2 / Flag-4] {gname:6s} (mat {nb:2d}x{nb:2d}, {len(is_list):2d} vars): {prob.value:.6f} (status={prob.status})", flush=True)


def test_3_galois_f7pow3_primal_probe():
    print("\n=== 3. Galois F_{7^3} x F_{7^3} / PG(2, 7) Primal Construction Probe on C_7^6 ===", flush=True)
    # In F_{7^3} = F_7[x]/(x^3 - 2) (check x^3 - 2 irreducible mod 7: cubes mod 7 are {0, 1, 6}, so 2 is NOT a cube mod 7 -> IRREDUCIBLE!!):
    # Elements of F_{7^3} correspond to Z_7^3 (343 elements).
    # Multiplication by a generator g of F_{7^3}^* (order 342 = 2 * 9 * 19!) acts linearly on Z_7^3!
    # Look at the multiplicative subgroup H_k of F_{7^3}^* of order k | 342 (e.g., k = 19, 38, 57, 114, 171):
    # Question: Can a union of cosets of a Galois subgroup / graph of a nonlinear Galois map y = f(x) = a * x^e
    # inside F_{7^3} x F_{7^3} ~= Z_7^6 (size 343, or union of 3-4 shifted graphs -> size ~1,029..1,372!)
    # produce a large independent set in C_7^6?!
    # Wait: for a graph {(x, f(x)) : x in S_0 subseteq F_{7^3}}, any two distinct points (x, y) and (x', y')
    # are NON-ADJACENT in C_7^6 iff (x - x') !~ 0 in C_7^3 OR (y - y') !~ 0 in C_7^3!
    # So we want a bijection f : F_{7^3} -> F_{7^3} (e.g. f(x) = a * x^e for gcd(e, 342) = 1, or inversion f(x) = a * x^{-1},
    # or Frobenius power!) such that whenever x - x' in {-1,0,1}^3 \ {0}, f(x) - f(x') NOT in {-1,0,1}^3!
    # WAIT A SECOND!! CHECK THAT!!
    # If f(x) = a * x (LINEAR!): then f(x) - f(x') = a * (x - x'), so {(x, a*x)} is an IS of size 343 in C_7^6 iff
    # a * ({-1,0,1}^3 \ {0}) is DISJOINT from {-1,0,1}^3!
    # And if we take a LINEAR 3-SHIFT UNION {(x, a*x + b_j) : j = 0,1,2} (size 3 * 343 = 1,029!) OR 4-SHIFT UNION!
    # Better yet: test ALL 342 nonzero multipliers a in F_{7^3}^* AND ALL nonlinear power maps f(x) = a * x^e (e in {1, 2, 3, 5, 7, 11, 341=-1})!
    def mul_f343(u, v):
        # mod (t^3 - 2) over F_7: t^3 = 2, t^4 = 2t
        c0 = (u[0]*v[0] + 2*(u[1]*v[2] + u[2]*v[1])) % 7
        c1 = (u[0]*v[1] + u[1]*v[0] + 2*u[2]*v[2]) % 7
        c2 = (u[0]*v[2] + u[1]*v[1] + u[2]*v[0]) % 7
        return (c0, c1, c2)

    def pow_f343(u, e):
        res = (1, 0, 0)
        base = u
        while e > 0:
            if e & 1: res = mul_f343(res, base)
            base = mul_f343(base, base)
            e >>= 1
        return res

    pts3 = list(itertools.product(range(7), repeat=3))
    box3 = {p for p in itertools.product((-1, 0, 1), repeat=3) if p != (0, 0, 0)}
    box3_mod7 = {tuple(c % 7 for c in p) for p in box3}
    box3_closed = box3_mod7 | {(0, 0, 0)}

    # 3a. Linear multipliers a in F_{7^3}^*: count how many a have a * box3 disjoint from box3_closed!
    good_lin = []
    for a in pts3:
        if a == (0, 0, 0): continue
        if all(mul_f343(a, d) not in box3_closed for d in box3_mod7):
            good_lin.append(a)
    print(f"  F_{{7^3}}^* linear multipliers a with {{(x, a*x)}} a 343-IS in C_7^6: {len(good_lin)}/342!", flush=True)
    # For the best linear multiplier a, what is the max independent set in the quotient C_7^6 / <(x, a*x)> (343v quotient!)?
    # Note: a coset shift (0, b) conflicts with (0, 0) iff exists x in Z_7^3 with x in box3_closed AND a*x + b in box3_closed!
    # So b is forbidden iff b in box3_closed - a * box3_closed!
    best_q_alpha = 0
    best_a = None
    best_forb_sz = 343
    for a in good_lin:
        forb = set()
        for d1 in box3_closed:
            ad1 = mul_f343(a, d1)
            for d2 in box3_closed:
                forb.add(((d2[0] - ad1[0]) % 7, (d2[1] - ad1[1]) % 7, (d2[2] - ad1[2]) % 7))
        if len(forb) < best_forb_sz:
            best_forb_sz = len(forb)
            best_a = a
    if best_a is not None:
        print(f"  Best F_{{7^3}}^* linear quotient a={best_a}: forbidden shift-neighborhood size = {best_forb_sz}/343 (deg={best_forb_sz-1}, max possible cosets <= {343//(best_forb_sz//20+1)} -> checked below)", flush=True)
        # Check exact alpha of the 343v quotient graph Cay(F_{7^3}, forb \ {0}) via quick CP-SAT!
        from ortools.sat.python import cp_model
        forb = set()
        for d1 in box3_closed:
            ad1 = mul_f343(best_a, d1)
            for d2 in box3_closed:
                forb.add(((d2[0] - ad1[0]) % 7, (d2[1] - ad1[1]) % 7, (d2[2] - ad1[2]) % 7))
        # Notice: any IS of size k in this 343v quotient gives an IS of size 343*k in C_7^6 (k=3 => 1,029; k=4 => 1,372 impossible since alpha<=1333)!
        # Check if k=3 is feasible (1,029)!
        p2i = {p: i for i, p in enumerate(pts3)}
        # Fix 0 in IS, find pair (b1, b2) not in forb with b1-b2 not in forb!
        avail = [p for p in pts3 if p not in forb]
        has_k3 = False
        for i in range(len(avail)):
            b1 = avail[i]
            for j in range(i + 1, len(avail)):
                b2 = avail[j]
                diff = ((b1[0]-b2[0])%7, (b1[1]-b2[1])%7, (b1[2]-b2[2])%7)
                if diff not in forb:
                    has_k3 = True; break
            if has_k3: break
        print(f"  F_{{7^3}}^* linear 343-coset packing: |avail(0)|={len(avail)}, achieves 3*343 = 1,029? {has_k3} (vs max alpha(C_7^6) >= 1,109)", flush=True)

    # 3b. Nonlinear Galois power maps f(x) = a * x^e (e in {-1 (341), 5, 11, 25}): check min conflicts on 343-graph!
    for e in [341, 5, 11]:
        best_conf = 999999
        # sample 20 multipliers a
        for a in good_lin[:20] if good_lin else pts3[1:21]:
            fvals = {x: ((0,0,0) if x == (0,0,0) else mul_f343(a, pow_f343(x, e))) for x in pts3}
            conf = 0
            for x in pts3:
                fx = fvals[x]
                for d in box3_mod7:
                    y = ((x[0]+d[0])%7, (x[1]+d[1])%7, (x[2]+d[2])%7)
                    fy = fvals[y]
                    df = ((fx[0]-fy[0])%7, (fx[1]-fy[1])%7, (fx[2]-fy[2])%7)
                    if df in box3_closed:
                        conf += 1
            best_conf = min(best_conf, conf // 2)
        print(f"  Nonlinear Galois graph {{(x, a*x^{e})}} in F_{{7^3}}^2 (343v): min internal edges = {best_conf} (linear e=1 has 0)", flush=True)


if __name__ == "__main__":
    test_1_nonlinear_f7_polynomial_degree()
    test_2_las2_exact_calibration()
    test_3_galois_f7pow3_primal_probe()
